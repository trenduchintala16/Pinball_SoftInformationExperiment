// Phase 10: Promatch predecoder core (compiled per-shot loop, called from Python through ctypes).
//
// Two routines share one graph description:
//   pm_run           Promatch as specified by Algorithm 1 / Section 4 of the paper (arXiv 2404.03136) and
//                    the phase 10 prompt: Step 1 clears isolated pairs, Steps 2.1, 2.2, 3, 4.1, 4.2 make one
//                    match and rescan, everything stops as soon as the flag count is at or below the cap.
//                    Variants for Part B, per-shot extra edges for Parts E and F, weight jitter for K2.
//   pm_run_upstream  a transliteration of the control flow of the upstream simulator
//                    (PromatchPredecoder/src/predecoder.cpp, Predecoder::adaptively_decode_error), including
//                    its ordering of ties (std::sort on the same sequence), its "feature" test, its multi-match
//                    Step 3 and its adaptive cap. Used for the shot-by-shot comparison (A3) and gate A4.
//
// Vertices of a block: the flagged nodes in ascending node order, plus (boundary_mode 1, as upstream does)
// one boundary vertex when the flag count is odd. Node N is the boundary.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

namespace {

struct Graph {
    int32_t N;
    const int32_t* nptr;   // N+1
    const int32_t* nidx;   // neighbours, ascending
    const double* nw;      // weight
    const double* np;      // probability
    const uint8_t* npar;   // observable parity
    const double* bw;      // N  boundary edge weight (inf = none)
    const double* bp;      // N  boundary edge probability
    const uint8_t* bpar;   // N
    const float* pw;       // (N+1)^2 shortest path weight (paths may pass through the boundary)
    const uint8_t* ppar;   // (N+1)^2 its observable parity
    const float* pkey;     // (N+1)^2 Step 3 ordering key (exact weight, 2-bit group, or computed estimate)
    const uint8_t* phop;   // (N+1)^2 number of vertices on the stored path (upstream ordering key)
    const double* feat;    // N+1 upstream vertex "feature" (mean probability of incident edges)
};

struct Opts {
    int32_t cap;
    int32_t boundary_mode;   // 0 boundary matches left to the exact matcher, 1 upstream
    int32_t variant;         // 0 full, 1 no stranded-flag rule, 2 no rescan, 3 no early stop
    int32_t xmode;           // extra edges per shot: 0 ignore, 1 probe only, 2 add / override
    int32_t adaptive_cap;    // upstream routine only: 10 -> 8 -> 6 on the upstream parallel clock
    int32_t use_feature;     // upstream routine only
    int32_t step3_multi;     // upstream routine only
    int32_t max_scans;
    double jitter_eps;
    uint64_t jitter_seed;
};

struct VEdge {
    int a, b;        // vertex indices, a < b; b == n means the boundary vertex
    double w, sel, p;
    uint8_t par;
};

inline uint64_t splitmix(uint64_t x) {
    x += 0x9E3779B97F4A7C15ull;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
    return x ^ (x >> 31);
}

inline double jit(const Opts* o, int N, int u, int v) {
    if (o->jitter_eps == 0.0) return 1.0;
    if (u > v) std::swap(u, v);
    uint64_t h = splitmix(((uint64_t)u * (uint64_t)(N + 1) + (uint64_t)v) ^ splitmix(o->jitter_seed));
    double r = (double)(h >> 11) * (1.0 / 9007199254740992.0);   // [0, 1)
    return 1.0 + o->jitter_eps * (2.0 * r - 1.0);
}

enum { ST_SING0 = 0, ST_SING0_H, ST_S4NEW, ST_S4NEW_H, ST_S3_H, ST_S4_H, ST_BLOCK_H, ST_STUCK, ST_CAP,
       ST_FLAGS_H, ST_DEEPEST, ST_EDGES0, NSTAT };

struct Work {
    std::vector<int> act, pos, deg, dep, order;
    std::vector<uint8_t> hflag, gone;
    std::vector<VEdge> edges;
};

// Build the subgraph of the active flags. Edge order: (lower vertex, higher vertex) lexicographic, the
// boundary vertex last; this is the order in which upstream builds its edge list.
void build(const Graph* g, const Opts* o, Work& W, bool bpres, const int32_t* xu, const int32_t* xv,
           const double* xw, const uint8_t* xpar, int64_t nx) {
    const int n = (int)W.act.size();
    const int nv = n + (bpres ? 1 : 0);
    const int N = g->N;
    for (int i = 0; i < n; i++) W.pos[W.act[i]] = i;
    W.edges.clear();
    for (int i = 0; i < n; i++) {
        int u = W.act[i];
        for (int k = g->nptr[u]; k < g->nptr[u + 1]; k++) {
            int v = g->nidx[k];
            int j = W.pos[v];
            if (j > i) {
                double w = g->nw[k];
                W.edges.push_back({i, j, w, w * jit(o, N, u, v), g->np[k], g->npar[k]});
            }
        }
        if (bpres && std::isfinite(g->bw[u])) {
            double w = g->bw[u];
            W.edges.push_back({i, n, w, w * jit(o, N, u, N), g->bp[u], g->bpar[u]});
        }
    }
    W.hflag.assign(nv, 0);
    if (o->xmode >= 1 && nx > 0) {
        for (int64_t k = 0; k < nx; k++) {
            int i = W.pos[xu[k]], j = W.pos[xv[k]];
            if (i < 0 || j < 0 || i == j) continue;
            if (i > j) std::swap(i, j);
            bool found = false;
            for (auto& e : W.edges) {
                if (e.a == i && e.b == j) {
                    found = true;
                    if (o->xmode == 2) {
                        e.w = xw[k];
                        e.sel = xw[k] * jit(o, N, W.act[i], W.act[j]);
                        e.par = xpar[k];
                        e.p = 1.0 / (1.0 + std::exp(xw[k]));
                    }
                    break;
                }
            }
            if (!found) {
                W.hflag[i] = 1;
                W.hflag[j] = 1;
                if (o->xmode == 2)
                    W.edges.push_back({i, j, xw[k], xw[k] * jit(o, N, W.act[i], W.act[j]),
                                       1.0 / (1.0 + std::exp(xw[k])), xpar[k]});
            }
        }
    }
    for (int i = 0; i < n; i++) W.pos[W.act[i]] = -1;
    W.deg.assign(nv, 0);
    W.dep.assign(nv, 0);
    for (auto& e : W.edges) {
        W.deg[e.a]++;
        W.deg[e.b]++;
    }
    for (auto& e : W.edges) {
        if (W.deg[e.b] == 1) W.dep[e.a]++;
        if (W.deg[e.a] == 1) W.dep[e.b]++;
    }
}

struct Out {
    int32_t* flags_after;
    int64_t* cycles;
    int64_t* cyc_up;
    int64_t* cyc_par;
    int32_t* scans;
    uint16_t* steps;     // nshots x 6
    uint8_t* pre_par;
    double* pre_w;
    uint8_t* b_used;
    int32_t* stats;      // nshots x NSTAT
    int64_t* rptr;
    int32_t* ridx;
    int64_t* mptr;
    int32_t* mu;
    int32_t* mv;
    uint8_t* mstep;
};

struct ShotState {
    double pre_w = 0;
    uint8_t pre_par = 0;
    bool b_used = false;
    int64_t nm = 0;      // matches written so far for this shot
};

}  // namespace

extern "C" {

int pm_nstat() { return NSTAT; }

void* pm_graph_new(int32_t N, const int32_t* nptr, const int32_t* nidx, const double* nw, const double* np,
                   const uint8_t* npar, const double* bw, const double* bp, const uint8_t* bpar,
                   const float* pw, const uint8_t* ppar, const float* pkey, const uint8_t* phop,
                   const double* feat) {
    Graph* g = new Graph{N, nptr, nidx, nw, np, npar, bw, bp, bpar, pw, ppar, pkey, phop, feat};
    return g;
}

void pm_graph_set_key(void* gv, const float* pkey) { ((Graph*)gv)->pkey = pkey; }

void pm_graph_free(void* g) { delete (Graph*)g; }

// ---------------------------------------------------------------------------------------------------------
// Promatch, Algorithm 1.
// ---------------------------------------------------------------------------------------------------------
int pm_run(const void* gv, const Opts* o, int64_t nshots, const int64_t* fptr, const int32_t* fidx,
           const int64_t* xptr, const int32_t* xu, const int32_t* xv, const double* xw, const uint8_t* xpar,
           int32_t* flags_after, int64_t* cycles, int64_t* cyc_up, int64_t* cyc_par, int32_t* scans,
           uint16_t* steps, uint8_t* pre_par, double* pre_w, uint8_t* b_used, int32_t* stats,
           int64_t* rptr, int32_t* ridx, int64_t* mptr, int32_t* mu, int32_t* mv, uint8_t* mstep) {
    const Graph* g = (const Graph*)gv;
    const int N = g->N;
    const int64_t NP = N + 1;
    Work W;
    W.pos.assign(N + 1, -1);
    int64_t rn = 0, mn = 0;
    rptr[0] = 0;
    mptr[0] = 0;
    std::vector<int> iso, cand;
    for (int64_t s = 0; s < nshots; s++) {
        W.act.assign(fidx + fptr[s], fidx + fptr[s + 1]);
        const int32_t* sxu = nullptr;
        const int32_t* sxv = nullptr;
        const double* sxw = nullptr;
        const uint8_t* sxp = nullptr;
        int64_t nx = 0;
        if (xptr && o->xmode >= 1) {
            nx = xptr[s + 1] - xptr[s];
            sxu = xu + xptr[s];
            sxv = xv + xptr[s];
            sxw = xw + xptr[s];
            sxp = xpar + xptr[s];
        }
        double pw_ = 0;
        uint8_t par = 0;
        bool bused = false;
        int64_t cyc = 0, cu = 0, cp = 0;
        int nsc = 0;
        uint16_t* st = steps + 6 * s;
        for (int k = 0; k < 6; k++) st[k] = 0;
        int32_t* sx = stats + (int64_t)NSTAT * s;
        for (int k = 0; k < NSTAT; k++) sx[k] = 0;
        sx[ST_CAP] = o->cap;
        sx[ST_DEEPEST] = -1;
        const int cap = o->cap;

        auto do_match = [&](int a, int b, double w, uint8_t p, int step) {
            // a, b are vertex indices into W.act (b may be the boundary index n)
            const int n = (int)W.act.size();
            mu[mn] = W.act[a];
            mv[mn] = (b == n) ? N : W.act[b];
            mstep[mn] = (uint8_t)step;
            mn++;
            pw_ += w;
            par ^= p;
            st[step]++;
            if (step > sx[ST_DEEPEST]) sx[ST_DEEPEST] = step;
            W.gone[a] = 1;
            if (b == n) bused = true; else W.gone[b] = 1;
        };
        auto compact = [&]() {
            int k = 0;
            const int n = (int)W.act.size();
            for (int i = 0; i < n; i++)
                if (!W.gone[i]) W.act[k++] = W.act[i];
            W.act.resize(k);
        };

        while (true) {
            const int n = (int)W.act.size();
            if (o->variant != 3 && n <= cap) break;
            if (n == 0) break;
            if (nsc >= o->max_scans) { sx[ST_STUCK] = 2; break; }
            const bool bpres = (o->boundary_mode == 1) && !bused && (n & 1);
            const int nv = n + (bpres ? 1 : 0);
            build(g, o, W, bpres, sxu, sxv, sxw, sxp, nx);
            const int E = (int)W.edges.size();
            if (o->variant == 3 && E == 0) break;
            W.gone.assign(nv, 0);
            cyc += E;
            cu += 3 + E + (nsc > 0 ? 3 : 0);
            cp += 4 + (E + 3) / 4 + (nsc > 0 ? 3 : 0);
            if (nsc == 0) {
                sx[ST_EDGES0] = E;
                for (int i = 0; i < n; i++) {
                    if (W.hflag[i]) { sx[ST_FLAGS_H]++; sx[ST_BLOCK_H] = 1; }
                    if (W.deg[i] == 0) { sx[ST_SING0]++; if (W.hflag[i]) sx[ST_SING0_H]++; }
                }
            }
            nsc++;
            int left = n;
            bool matched = false;

            if (o->variant == 1) {
                // no stranded-flag rule: always the most likely neighbouring pair
                int best = -1;
                for (int k = 0; k < E; k++)
                    if (best < 0 || W.edges[k].sel < W.edges[best].sel) best = k;
                if (best >= 0) {
                    const VEdge& e = W.edges[best];
                    int step = (W.deg[e.a] == 1 && W.deg[e.b] == 1) ? 0 : (std::min(W.deg[e.a], W.deg[e.b]) == 1 ? 4 : 5);
                    do_match(e.a, e.b, e.w, e.par, step);
                    matched = true;
                }
            } else {
                // Step 1: isolated pairs, most likely first, until the cap is reached
                iso.clear();
                for (int k = 0; k < E; k++)
                    if (W.deg[W.edges[k].a] == 1 && W.deg[W.edges[k].b] == 1) iso.push_back(k);
                if (!iso.empty()) {
                    std::stable_sort(iso.begin(), iso.end(),
                                     [&](int x, int y) { return W.edges[x].sel < W.edges[y].sel; });
                    for (int k : iso) {
                        if (o->variant != 3 && left <= cap) break;
                        const VEdge& e = W.edges[k];
                        do_match(e.a, e.b, e.w, e.par, 0);
                        left -= (e.b == n) ? 1 : 2;
                        matched = true;
                    }
                }
                if (o->variant != 3 && left <= cap) { compact(); break; }
                // Step 2 on the same scan (isolated pairs are disconnected from everything else)
                if (o->variant == 2) {
                    // no rescan: apply every Step 2 candidate of this scan at once
                    cand.clear();
                    for (int pass = 0; pass < 2; pass++) {
                        size_t start = cand.size();
                        for (int k = 0; k < E; k++) {
                            const VEdge& e = W.edges[k];
                            int da = W.deg[e.a], db = W.deg[e.b];
                            if (da == 1 && db == 1) continue;
                            int md = std::min(da, db), ds = W.dep[e.a] + W.dep[e.b];
                            if (pass == 0 && md == 1 && ds == 1) cand.push_back(k);
                            if (pass == 1 && md > 1 && ds == 0) cand.push_back(k);
                        }
                        std::stable_sort(cand.begin() + start, cand.end(),
                                         [&](int x, int y) { return W.edges[x].sel < W.edges[y].sel; });
                    }
                    bool any2 = false;
                    for (int k : cand) {
                        if (left <= cap) break;
                        const VEdge& e = W.edges[k];
                        if (W.gone[e.a] || (e.b < n && W.gone[e.b]) || (e.b == n && bused)) continue;
                        int step = std::min(W.deg[e.a], W.deg[e.b]) == 1 ? 1 : 2;
                        do_match(e.a, e.b, e.w, e.par, step);
                        left -= (e.b == n) ? 1 : 2;
                        any2 = true;
                    }
                    if (any2) matched = true;
                    if (any2) { compact(); continue; }
                } else {
                    int b21 = -1, b22 = -1;
                    for (int k = 0; k < E; k++) {
                        const VEdge& e = W.edges[k];
                        int da = W.deg[e.a], db = W.deg[e.b];
                        if (da == 1 && db == 1) continue;
                        int md = std::min(da, db), ds = W.dep[e.a] + W.dep[e.b];
                        if (md == 1) {
                            if (ds == 1 && (b21 < 0 || e.sel < W.edges[b21].sel)) b21 = k;
                        } else {
                            if (ds == 0 && (b22 < 0 || e.sel < W.edges[b22].sel)) b22 = k;
                        }
                    }
                    int pick = b21 >= 0 ? b21 : b22;
                    if (pick >= 0) {
                        const VEdge& e = W.edges[pick];
                        do_match(e.a, e.b, e.w, e.par, b21 >= 0 ? 1 : 2);
                        compact();
                        continue;
                    }
                }
                if (matched && o->variant != 3) {
                    // isolated pairs were cleared but the cap is not reached and Step 2 has no candidate:
                    // rescan before taking a riskier step (the scan's degrees are still valid, so go on)
                }
            }

            if (o->variant == 1 && matched) { compact(); continue; }

            // Step 3: a stranded flag (degree 0) with the flag (or the boundary) on the shortest path
            bool s3done = false;
            if (o->variant != 3) {
                int nsing = 0;
                for (int i = 0; i < n; i++)
                    if (W.deg[i] == 0 && !W.gone[i]) nsing++;
                // vertices still present in this scan
                int npres = 0;
                for (int i = 0; i < n; i++)
                    if (!W.gone[i]) npres++;
                int nvp = npres + ((bpres && !bused) ? 1 : 0);
                if (nsing > 0 && (o->variant == 1 ? E == 0 : true)) {
                    int64_t npaths = (int64_t)nsing * (nvp - 1);
                    if (npaths > E) { cyc += npaths - E; cu += npaths - E; cp += npaths - E; }
                    int bs = -1, bj = -1;
                    double bk = std::numeric_limits<double>::infinity();
                    for (int i = 0; i < n; i++) {
                        if (W.deg[i] != 0 || W.gone[i]) continue;
                        int u = W.act[i];
                        for (int j = 0; j < nv; j++) {
                            if (j == i) continue;
                            if (j < n && W.gone[j]) continue;
                            if (j == n && bused) continue;
                            if (o->variant != 1 && W.dep[j] != 0) continue;
                            int v = (j == n) ? N : W.act[j];
                            double key = (double)g->pkey[(int64_t)u * NP + v];
                            if (!std::isfinite(key)) continue;
                            key *= jit(o, N, u, v);
                            if (key < bk) { bk = key; bs = i; bj = j; }
                        }
                    }
                    if (bs >= 0) {
                        int u = W.act[bs];
                        int v = (bj == n) ? N : W.act[bj];
                        if (W.hflag[bs]) sx[ST_S3_H]++;
                        do_match(bs, bj, (double)g->pw[(int64_t)u * NP + v], g->ppar[(int64_t)u * NP + v], 3);
                        s3done = true;
                    }
                }
            }
            if (s3done) { compact(); continue; }
            if (o->variant == 1) {
                if (matched) { compact(); continue; }
                sx[ST_STUCK] = 1;
                compact();
                break;
            }

            // Step 4: accept stranding. 4.1 an edge with a degree-1 end, 4.2 any edge; most likely first.
            int b41 = -1, b42 = -1;
            for (int k = 0; k < E; k++) {
                const VEdge& e = W.edges[k];
                if (W.gone[e.a] || (e.b < n && W.gone[e.b]) || (e.b == n && bused)) continue;
                int md = std::min(W.deg[e.a], W.deg[e.b]);
                if (md == 1) { if (b41 < 0 || e.sel < W.edges[b41].sel) b41 = k; }
                else { if (b42 < 0 || e.sel < W.edges[b42].sel) b42 = k; }
            }
            int pick = b41 >= 0 ? b41 : b42;
            if (pick >= 0) {
                const VEdge e = W.edges[pick];
                if (W.hflag[e.a] || W.hflag[e.b]) sx[ST_S4_H]++;
                // flags stranded by this match
                for (int k = 0; k < E; k++) {
                    const VEdge& f = W.edges[k];
                    int other = -1;
                    if (f.a == e.a || f.a == e.b) other = f.b;
                    else if (f.b == e.a || f.b == e.b) other = f.a;
                    if (other < 0 || other == e.a || other == e.b || other >= n) continue;
                    // count edges of `other` that survive
                    int surv = 0;
                    for (int q = 0; q < E; q++) {
                        const VEdge& h = W.edges[q];
                        if (h.a != other && h.b != other) continue;
                        int oth = (h.a == other) ? h.b : h.a;
                        if (oth == e.a || oth == e.b) continue;
                        surv++;
                    }
                    if (surv == 0 && !(W.gone[other] & 2)) {
                        W.gone[other] |= 2;   // marker: counted once
                        sx[ST_S4NEW]++;
                        if (W.hflag[other]) sx[ST_S4NEW_H]++;
                    }
                }
                for (int i = 0; i < nv; i++) W.gone[i] &= 1;
                do_match(e.a, e.b, e.w, e.par, b41 >= 0 ? 4 : 5);
                compact();
                continue;
            }
            if (matched) { compact(); continue; }
            sx[ST_STUCK] = 1;   // nothing can be matched (for example one flag left and no boundary vertex)
            compact();
            break;
        }

        flags_after[s] = (int32_t)W.act.size();
        cycles[s] = cyc;
        cyc_up[s] = cu;
        cyc_par[s] = cp;
        scans[s] = nsc;
        pre_par[s] = par;
        pre_w[s] = pw_;
        b_used[s] = bused ? 1 : 0;
        for (int v : W.act) ridx[rn++] = v;
        rptr[s + 1] = rn;
        mptr[s + 1] = mn;
    }
    return 0;
}

// ---------------------------------------------------------------------------------------------------------
// Upstream control flow (Predecoder::adaptively_decode_error), transliterated.
// reached[] follows upstream's reached_stage: S1, S2_1, S2_2, S3, S4_1, S4_2 (the deepest stage invoked).
// ---------------------------------------------------------------------------------------------------------
int pm_run_upstream(const void* gv, const Opts* o, int64_t nshots, const int64_t* fptr, const int32_t* fidx,
                    int32_t* flags_after, int64_t* cyc_up, int64_t* cyc_par, int32_t* rounds,
                    uint8_t* reached /* nshots x 6 */, uint8_t* pre_par, double* pre_w, uint8_t* b_used,
                    int32_t* final_cap, int64_t* rptr, int32_t* ridx, int64_t* mptr, int32_t* mu,
                    int32_t* mv, uint8_t* mstep) {
    const Graph* g = (const Graph*)gv;
    const int N = g->N;
    const int64_t NP = N + 1;
    Work W;
    W.pos.assign(N + 1, -1);
    Opts ob = *o;
    ob.xmode = 0;
    ob.jitter_eps = 0;
    int64_t rn = 0, mn = 0;
    rptr[0] = 0;
    mptr[0] = 0;
    std::vector<int> ord, pf[3];
    std::vector<std::pair<int, int>> q;
    for (int64_t s = 0; s < nshots; s++) {
        W.act.assign(fidx + fptr[s], fidx + fptr[s + 1]);
        double pw_ = 0;
        uint8_t par = 0;
        bool bused = false;
        int64_t cu = 0, cp = 0;
        int round = 0;
        int cap = o->cap;
        uint8_t* rs = reached + 6 * s;
        for (int k = 0; k < 6; k++) rs[k] = 0;
        bool ready = (int)W.act.size() <= cap;
        int hw = (int)W.act.size();
        while (!ready) {
            if (round >= o->max_scans) break;
            round++;
            const int n = (int)W.act.size();
            const bool bpres = (n & 1);   // upstream: the boundary vertex is added whenever the weight is odd
            const int nv = n + (bpres ? 1 : 0);
            build(g, &ob, W, bpres, nullptr, nullptr, nullptr, nullptr, 0);
            if (bpres && bused) {
                // upstream keeps the boundary in adaptive_predecoding_map once matched; cannot recur
                // because the weight stays even after a boundary match
            }
            const int E = (int)W.edges.size();
            W.gone.assign(nv, 0);   // "in adaptive_predecoding_map" for vertices of this round
            // sorted_predecoding_edges: std::sort by probability (descending), then upstream's custom_sort,
            // a stable bubble sort on (isolated pair first, smaller minimum degree first, more likely first)
            ord.resize(E);
            for (int k = 0; k < E; k++) ord[k] = k;
            std::sort(ord.begin(), ord.end(), [&](int x, int y) { return W.edges[x].p > W.edges[y].p; });
            auto isiso = [&](int k) { return W.deg[W.edges[k].a] == 1 && W.deg[W.edges[k].b] == 1; };
            auto mind = [&](int k) { return std::min(W.deg[W.edges[k].a], W.deg[W.edges[k].b]); };
            for (int i = 0; i < E - 1; i++) {
                bool swapped = false;
                for (int j = 0; j < E - i - 1; j++) {
                    int e1 = ord[j], e2 = ord[j + 1];
                    bool i1 = isiso(e1), i2 = isiso(e2);
                    if (!i1 && i2) {
                        std::swap(ord[j], ord[j + 1]);
                        swapped = true;
                    } else if ((!i1 && !i2) || (i1 && i2)) {
                        int m1 = mind(e1), m2 = mind(e2);
                        if (m1 > m2 || (m1 == m2 && W.edges[e1].p < W.edges[e2].p)) {
                            std::swap(ord[j], ord[j + 1]);
                            swapped = true;
                        }
                    }
                }
                if (!swapped) break;
            }
            pf[0].clear(); pf[1].clear(); pf[2].clear();
            bool ex1 = false, exm = false;
            for (int k : ord) {
                const VEdge& e = W.edges[k];
                if (isiso(k)) pf[0].push_back(k);
                else if (mind(k) == 1) { pf[1].push_back(k); if (W.dep[e.a] + W.dep[e.b] == 1) ex1 = true; }
                else { pf[2].push_back(k); if (W.dep[e.a] + W.dep[e.b] == 0) exm = true; }
            }
            if (round != 1) { cu += 3; cp += 3; }
            cu += 3 + E;
            cp += 4 + (E + 3) / 4;
            if (o->adaptive_cap) {
                if (cp > 126) cap = 8;
                if (cp > 220) cap = 6;
            }
            auto featok = [&](const VEdge& e, double cparam) {
                if (!o->use_feature) return true;
                int u = W.act[e.a];
                int v = (e.b == n) ? N : W.act[e.b];
                return (g->feat[u] * cparam <= e.p) || (g->feat[v] * cparam <= e.p);
            };
            auto inmap = [&](const VEdge& e) {
                return W.gone[e.a] || (e.b < n ? W.gone[e.b] : (uint8_t)bused);
            };
            auto apply = [&](const VEdge& e, int step) {
                mu[mn] = W.act[e.a];
                mv[mn] = (e.b == n) ? N : W.act[e.b];
                mstep[mn] = (uint8_t)step;
                mn++;
                pw_ += e.w;
                par ^= e.par;
                W.gone[e.a] = 1;
                if (e.b == n) { bused = true; hw -= 1; } else { W.gone[e.b] = 1; hw -= 2; }
            };
            auto stage = [&](std::vector<int>& list, double c0, int need_dep, bool one, int step) {
                double cparam = c0 / round;
                for (int k : list) {
                    const VEdge& e = W.edges[k];
                    if (inmap(e)) continue;
                    if (need_dep >= 0 && W.dep[e.a] + W.dep[e.b] != need_dep) continue;
                    if (featok(e, cparam)) {
                        apply(e, step);
                        if (hw <= cap) ready = true;
                        if (one || ready) break;
                    }
                }
            };
            auto compact = [&]() {
                int k = 0;
                for (int i = 0; i < n; i++)
                    if (!W.gone[i]) W.act[k++] = W.act[i];
                W.act.resize(k);
            };
            // stage 1
            stage(pf[0], 0.1, -1, false, 0);
            if (!rs[1] && !rs[2] && !rs[3] && !rs[4] && !rs[5]) rs[0] = 1;
            if (ready) { compact(); break; }
            if (ex1) {
                stage(pf[1], 0.5, 1, true, 1);
                if (!rs[2] && !rs[3] && !rs[4] && !rs[5]) { rs[0] = 0; rs[1] = 1; }
                compact();
                continue;
            }
            if (exm) {
                stage(pf[2], 0.5, 0, true, 2);
                if (!rs[3] && !rs[4] && !rs[5]) { rs[0] = 0; rs[1] = 0; rs[2] = 1; }
                compact();
                continue;
            }
            // stage 0 (Step 3 of the paper): stranded flags
            bool anysing = false;
            for (int i = 0; i < nv; i++)
                if (W.deg[i] == 0) { anysing = true; break; }
            if (anysing) {
                q.clear();
                for (int i = 0; i < nv; i++) {
                    if (W.deg[i] != 0) continue;
                    for (int j = 0; j < nv; j++) {
                        bool jin = (j < n) ? (bool)W.gone[j] : bused;
                        if (jin || j == i) continue;
                        q.push_back({i, j});
                    }
                }
                auto node = [&](int i) { return (i == n) ? N : W.act[i]; };
                auto hop = [&](const std::pair<int, int>& x) {
                    return (int)g->phop[(int64_t)node(x.first) * NP + node(x.second)];
                };
                std::sort(q.begin(), q.end(), [&](const std::pair<int, int>& l, const std::pair<int, int>& r) {
                    int hl = hop(l), hr = hop(r);
                    if (hl < hr) return true;
                    if (hl == hr) {
                        int dl = W.dep[l.first] + W.dep[l.second], dr = W.dep[r.first] + W.dep[r.second];
                        if (dl < dr) return true;
                        if (dl == dr) {
                            int gl = W.deg[l.first] + W.deg[l.second], gr = W.deg[r.first] + W.deg[r.second];
                            if (gl < gr) return true;
                        }
                    }
                    return false;
                });
                int64_t npaths = (int64_t)q.size();
                int before = (int)mn;
                for (size_t it = 0; it < q.size();) {
                    if (hw <= cap) { ready = true; break; }
                    int i = q[it].first, j = q[it].second;
                    if (W.dep[i] + W.dep[j] != 0) { ++it; continue; }
                    bool iin = (i < n) ? (bool)W.gone[i] : bused;
                    bool jin = (j < n) ? (bool)W.gone[j] : bused;
                    if (iin || jin) { ++it; continue; }
                    int u = node(i), v = node(j);
                    mu[mn] = u; mv[mn] = v; mstep[mn] = 3; mn++;
                    pw_ += (double)g->pw[(int64_t)u * NP + v];
                    par ^= g->ppar[(int64_t)u * NP + v];
                    if (i < n) { W.gone[i] = 1; hw--; } else bused = true;
                    if (j < n) { W.gone[j] = 1; hw--; } else bused = true;
                    if (!o->step3_multi) { if (hw <= cap) ready = true; break; }
                }
                if (npaths > E) { cu += npaths - E; cp += npaths - E; }
                if (!rs[4] && !rs[5]) { rs[0] = 0; rs[1] = 0; rs[2] = 0; rs[3] = 1; }
                if ((int)mn != before) { compact(); continue; }
            }
            if (!pf[1].empty()) {
                stage(pf[1], 0.5, -1, true, 4);
                if (!rs[5]) { rs[0] = 0; rs[1] = 0; rs[2] = 0; rs[3] = 0; rs[4] = 1; }
                compact();
                continue;
            }
            stage(pf[2], 0.5, -1, true, 5);
            rs[0] = 0; rs[1] = 0; rs[2] = 0; rs[3] = 0; rs[4] = 0; rs[5] = 1;
            compact();
        }
        flags_after[s] = (int32_t)W.act.size();
        cyc_up[s] = cu;
        cyc_par[s] = cp;
        rounds[s] = round;
        pre_par[s] = par;
        pre_w[s] = pw_;
        b_used[s] = bused ? 1 : 0;
        final_cap[s] = cap;
        for (int v : W.act) ridx[rn++] = v;
        rptr[s + 1] = rn;
        mptr[s + 1] = mn;
    }
    return 0;
}

}  // extern "C"
