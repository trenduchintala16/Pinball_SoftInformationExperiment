// Phase 12: union-find decoder written the way a mesh would run it (called from Python through ctypes).
//
// State. Vertex: flag, occupied, cluster membership. Edge: growth counter 0 .. length. Every boundary edge
// ends in its own boundary vertex, so clusters never join through the boundary.
//
// One synchronous step: every edge gains 1 unit for each of its ends that is occupied and lies in a growing
// cluster (odd number of flags, not at the boundary). After the step every edge that reached its length is
// fused: its two clusters are joined, an empty end becomes occupied, a fused boundary edge puts its cluster
// "at the boundary". Parities are recomputed, and the next step starts. Nothing is sorted.
//
// The simulation skips steps in which no edge completes (dt below is the number of unit steps taken at
// once); `steps` counts unit steps, skipped ones included, so it is the number a mesh would need.
//
//   mode 0  all growing clusters grow in every step (a spreading front)
//   mode 1  only the growing cluster with the fewest vertices grows (ties: lowest vertex number), re-chosen
//           after every step (the order of the original algorithm; reference only)
//   mode 2  all growing clusters that share the fewest vertices grow together, re-chosen after every step
//           (smallest first with ties served together, as a bucket implementation does; reference only)
//
// Edge lengths are integers handed in by the caller (equal lengths: 2 for every edge, so a step is half an
// edge; weights rounded to b bits: 2 * q).
//
// Correction (a), peeling: breadth-first spanning forest over the fused edges of each cluster, started from
// all of the cluster's fused boundary edges at once (from its lowest-numbered vertex if there is none);
// vertices are peeled in reverse order, an edge is in the correction when the subtree below it holds an odd
// number of flags. Every correction is replayed and compared with the block's flags (count returned).
//
// Correction (b), exact matching inside the cluster, is done by the caller with PyMatching: clusters of one or
// two flags are answered from tables that PyMatching filled (T1, T2); larger clusters are returned as rows.

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <vector>

namespace {

struct Graph {
    int32_t N, NB, E, EI;
    std::vector<int32_t> aptr, aedge, aoth;     // adjacency of the real vertices: edge id, other end
    std::vector<int32_t> eu, ev;                // ev >= N for a boundary edge
    std::vector<uint8_t> epar;
};

inline uint64_t mix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

inline double pairings(int k) {            // (k - 1)!! for even k, k!! for odd k (phases 10 and 11)
    if (k <= 0) return 0.0;
    int m = (k % 2 == 0) ? k : k + 1;
    double v = 1.0;
    for (int q = m - 1; q > 0; q -= 2) v *= q;
    return v;
}

}  // namespace

extern "C" {

enum { HS = 4096, HC = 256, HF = 512, HD = 256, HV = 2048, NCNT = 24 };

int uf_hist_sizes(int32_t* out) {
    out[0] = HS; out[1] = HC; out[2] = HF; out[3] = HD; out[4] = HV; out[5] = NCNT;
    return 6;
}

void* uf_graph_new(int32_t N, int32_t EI, const int32_t* eu, const int32_t* ev, const uint8_t* epar,
                   int32_t NB, const int32_t* bu, const uint8_t* bpar) {
    Graph* g = new Graph();
    g->N = N; g->NB = NB; g->EI = EI; g->E = EI + NB;
    g->eu.resize(g->E); g->ev.resize(g->E); g->epar.resize(g->E);
    std::vector<int32_t> deg(N + 1, 0);
    for (int e = 0; e < EI; e++) { g->eu[e] = eu[e]; g->ev[e] = ev[e]; g->epar[e] = epar[e]; deg[eu[e]]++; deg[ev[e]]++; }
    for (int j = 0; j < NB; j++) { int e = EI + j; g->eu[e] = bu[j]; g->ev[e] = N + j; g->epar[e] = bpar[j]; deg[bu[j]]++; }
    g->aptr.assign(N + 1, 0);
    for (int v = 0; v < N; v++) g->aptr[v + 1] = g->aptr[v] + deg[v];
    g->aedge.resize(g->aptr[N]); g->aoth.resize(g->aptr[N]);
    std::vector<int32_t> pos(g->aptr.begin(), g->aptr.end() - 1);
    for (int e = 0; e < g->E; e++) {
        int u = g->eu[e], v = g->ev[e];
        g->aedge[pos[u]] = e; g->aoth[pos[u]++] = v;
        if (v < N) { g->aedge[pos[v]] = e; g->aoth[pos[v]++] = u; }
    }
    return g;
}

void uf_graph_free(void* h) { delete (Graph*)h; }

// Returns the number of blocks whose peeling correction does not reproduce the flags (must be 0).
//   opts bit 0: collect Part B statistics;  bit 1: produce the matching outputs (pred_match, rows)
//   T1 (N), T2 (N * N): PyMatching's answer for a syndrome of one / two flags; if null, every cluster is a row
//   rows: clusters handed to the caller: row_block, row_ptr (CSR into row_flags), row_hash (same flags in the
//         same block give the same hash, whatever the configuration), row_peel (the peeling answer of that
//         cluster alone, for a matcher that is capped: clusters above the cap keep the peeling answer)
//   pair_block (n, double): sum over the block's clusters of pairings(flags in the cluster)
//   fmax_block (n): flags in the block's largest cluster;  steps_block (n): unit steps
int64_t uf_decode(void* h, const int32_t* len, int32_t mode, int32_t opts, int64_t n, const int64_t* fptr,
                  const int32_t* fidx, uint8_t* pred_peel, uint8_t* pred_match, const uint8_t* T1,
                  const uint8_t* T2, int64_t* row_block, int64_t* row_ptr, int32_t* row_flags,
                  uint64_t* row_hash, int64_t* nrows_out, int64_t* h_steps, int64_t* h_ncl, int64_t* h_fpc,
                  int64_t* h_diam, int64_t* h_vpc, int64_t* cnt_out, double* pair_block, int32_t* fmax_block,
                  int32_t* steps_block, uint8_t* row_peel) {
    const Graph& g = *(Graph*)h;
    const int N = g.N, E = g.E;
    const bool stats = opts & 1, domatch = opts & 2;
    std::vector<int32_t> parent(N), sz(N), minv(N), head(N), tail(N), nxt(N), nflag(N), bedge(N, -1);
    std::vector<uint8_t> occ(N, 0), isflag(N, 0), par(N, 0), bnd(N, 0), fused(E, 0), res(N, 0), chk(N, 0);
    std::vector<int32_t> grow(E, 0), cnt(E, 0), pe(N), pv(N), dist(N);
    std::vector<int64_t> vstamp(N, -1), kstamp(N, -1), cstamp(N, -1), astamp(N, -1), dstamp(N, -1);
    std::vector<int32_t> prek(N, 0), arr1(N), arr2(N), narr(N);
    std::vector<int32_t> tv, te, roots, act, tedges, comp, q, corr, sroots, cflags, cru, crv, atouch;
    int64_t stamp = 0, invalid = 0, nrows = 0, rowpos = 0, dcount = 0;
    int64_t c[NCNT];
    std::memset(c, 0, sizeof(c));
    if (domatch) row_ptr[0] = 0;

    auto find = [&](int a) {
        while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; }
        return a;
    };
    auto newvertex = [&](int v, int flag) {
        occ[v] = 1; parent[v] = v; sz[v] = 1; minv[v] = v; head[v] = tail[v] = v; nxt[v] = -1;
        par[v] = flag; nflag[v] = flag; bnd[v] = 0; isflag[v] = flag; res[v] = flag; bedge[v] = -1;
        tv.push_back(v);
    };

    for (int64_t b = 0; b < n; b++) {
        for (int v : tv) { occ[v] = 0; isflag[v] = 0; }
        for (int e : te) { grow[e] = 0; fused[e] = 0; }
        tv.clear(); te.clear(); roots.clear();
        for (int64_t i = fptr[b]; i < fptr[b + 1]; i++) { newvertex(fidx[i], 1); roots.push_back(fidx[i]); }
        int64_t steps = 0;
        bool b_race = false, b_three = false, b_multi = false;
        while (true) {
            // clusters that grow in this step
            act.clear();
            stamp++;
            size_t w = 0;
            for (size_t i = 0; i < roots.size(); i++) {
                int r = find(roots[i]);
                if (cstamp[r] == stamp) continue;
                cstamp[r] = stamp;
                roots[w++] = r;
                if (par[r] && !bnd[r]) act.push_back(r);
            }
            roots.resize(w);
            if (act.empty()) break;
            if (mode == 1) {
                int best = act[0];
                for (int r : act)
                    if (sz[r] < sz[best] || (sz[r] == sz[best] && minv[r] < minv[best])) best = r;
                act.clear();
                act.push_back(best);
            } else if (mode == 2) {
                int smin = INT32_MAX;
                for (int r : act) if (sz[r] < smin) smin = sz[r];
                size_t k2 = 0;
                for (size_t i = 0; i < act.size(); i++) if (sz[act[i]] == smin) act[k2++] = act[i];
                act.resize(k2);
            }
            // how many growing ends each edge has
            tedges.clear();
            for (int r : act)
                for (int v = head[r]; v >= 0; v = nxt[v])
                    for (int k = g.aptr[v]; k < g.aptr[v + 1]; k++) {
                        int e = g.aedge[k];
                        if (fused[e]) continue;
                        if (cnt[e] == 0) tedges.push_back(e);
                        cnt[e]++;
                    }
            if (tedges.empty()) { invalid++; break; }          // cannot happen on a connected graph
            int32_t dt = INT32_MAX;
            for (int e : tedges) {
                int32_t s = (len[e] - grow[e] + cnt[e] - 1) / cnt[e];
                if (s < dt) dt = s;
            }
            steps += dt;
            comp.clear();
            for (int e : tedges) {
                if (grow[e] == 0) te.push_back(e);
                grow[e] += dt * cnt[e];
                cnt[e] = 0;
                if (grow[e] >= len[e]) { fused[e] = 1; comp.push_back(e); }
            }
            c[9]++;                                     // steps in which something completes
            c[13] += (int64_t)comp.size();
            // who meets whom in this step (before any cluster is joined)
            if (stats) {
                stamp++;
                atouch.clear();
                cru.resize(comp.size()); crv.resize(comp.size());
                for (size_t i = 0; i < comp.size(); i++) {
                    int e = comp[i], u = g.eu[e], v = g.ev[e];
                    cru[i] = occ[u] ? find(u) : -1;
                    crv[i] = (v < N) ? (occ[v] ? find(v) : -1) : -2;
                }
                auto arrive = [&](int v, int r) {      // cluster r arrives at vertex v
                    if (astamp[v] != stamp) { astamp[v] = stamp; narr[v] = 0; atouch.push_back(v); }
                    if (narr[v] >= 1 && arr1[v] == r) return;
                    if (narr[v] >= 2 && arr2[v] == r) return;
                    if (narr[v] == 0) arr1[v] = r; else if (narr[v] == 1) arr2[v] = r;
                    narr[v]++;
                };
                for (size_t i = 0; i < comp.size(); i++) {
                    int e = comp[i], u = g.eu[e], v = g.ev[e];
                    if (v >= N) continue;
                    if (cru[i] >= 0 && crv[i] >= 0 && cru[i] != crv[i]) c[8]++;     // two fronts meet inside a link
                    if (cru[i] >= 0 && cru[i] != crv[i]) arrive(v, cru[i]);
                    if (crv[i] >= 0 && crv[i] != cru[i]) arrive(u, crv[i]);
                }
                for (int v : atouch) {
                    int k = narr[v] + (occ[v] ? 1 : 0);
                    if (!occ[v] && narr[v] >= 2) { c[2]++; b_race = true; }
                    if (k >= 3) { c[3]++; b_three = true; }
                }
            }
            // fuse
            stamp++;
            sroots.clear();
            for (int e : comp) {
                int u = g.eu[e], v = g.ev[e];
                if (v >= N) { int r = find(u); bnd[r] = 1; bedge[u] = e; continue; }
                if (!occ[u]) { newvertex(u, 0); kstamp[u] = stamp; prek[u] = 0; c[1]++; }
                if (!occ[v]) { newvertex(v, 0); kstamp[v] = stamp; prek[v] = 0; c[1]++; }
                int a = find(u), d = find(v);
                if (a == d) continue;
                int ka = kstamp[a] == stamp ? prek[a] : 1, kd = kstamp[d] == stamp ? prek[d] : 1;
                if (sz[a] < sz[d]) std::swap(a, d);
                parent[d] = a;
                sz[a] += sz[d];
                par[a] ^= par[d];
                nflag[a] += nflag[d];
                bnd[a] |= bnd[d];
                if (minv[d] < minv[a]) minv[a] = minv[d];
                nxt[tail[a]] = head[d];
                tail[a] = tail[d];
                kstamp[a] = stamp;
                prek[a] = ka + kd;
                sroots.push_back(a);
            }
            for (int r : sroots) {
                if (parent[r] != r || kstamp[r] != stamp) continue;
                kstamp[r] = -1;                          // count once
                if (prek[r] >= 2) c[0] += prek[r] - 1;   // clusters joined
                if (prek[r] >= 3) { c[4]++; b_multi = true; }
            }
        }
        // final clusters
        stamp++;
        int ncl = 0, fmax = 0;
        uint8_t pp = 0, pm = 0;
        double pairs = 0.0;
        corr.clear();
        bool bad = false;
        for (size_t i = 0; i < roots.size(); i++) {
            int r = find(roots[i]);
            if (cstamp[r] == stamp) continue;
            cstamp[r] = stamp;
            ncl++;
            const int k = nflag[r];
            if (k > fmax) fmax = k;
            pairs += pairings(k);
            // (a) peeling
            q.clear();
            dcount++;
            int nb = 0;
            for (int v = head[r]; v >= 0; v = nxt[v])
                if (bedge[v] >= 0) { q.push_back(v); pe[v] = bedge[v]; pv[v] = -1; vstamp[v] = dcount; nb++; }
            if (q.empty()) { int s = minv[r]; q.push_back(s); pe[s] = -1; pv[s] = -1; vstamp[s] = dcount; }
            for (size_t qi = 0; qi < q.size(); qi++) {
                int v = q[qi];
                for (int kk = g.aptr[v]; kk < g.aptr[v + 1]; kk++) {
                    int e = g.aedge[kk], o = g.aoth[kk];
                    if (!fused[e] || o >= N || vstamp[o] == dcount) continue;
                    vstamp[o] = dcount; pe[o] = e; pv[o] = v; q.push_back(o);
                }
            }
            if ((int)q.size() != sz[r]) bad = true;
            uint8_t cp = 0;                              // this cluster's peeling answer
            for (int qi = (int)q.size() - 1; qi >= 0; qi--) {
                int v = q[qi];
                if (!res[v]) continue;
                res[v] = 0;
                if (pe[v] < 0) { bad = true; continue; }
                cp ^= g.epar[pe[v]];
                corr.push_back(pe[v]);
                if (pv[v] >= 0) res[pv[v]] ^= 1;
            }
            pp ^= cp;
            // (b) exact matching inside the cluster: tables for one and two flags, otherwise a row
            if (domatch) {
                cflags.clear();
                for (int v = head[r]; v >= 0; v = nxt[v]) if (isflag[v]) cflags.push_back(v);
                if (T1 && k == 1) pm ^= T1[cflags[0]];
                else if (T2 && k == 2) pm ^= T2[(int64_t)cflags[0] * N + cflags[1]];
                else {
                    uint64_t hh = 0;
                    for (int v : cflags) { row_flags[rowpos++] = v; hh += mix64((uint64_t)b * 65536ULL + (uint64_t)v); }
                    row_block[nrows] = b;
                    row_hash[nrows] = hh;
                    if (row_peel) row_peel[nrows] = cp;
                    row_ptr[++nrows] = rowpos;
                }
            }
            if (stats) {
                h_fpc[std::min(k, (int)HF - 1)]++;
                h_vpc[std::min(sz[r], (int)HV - 1)]++;
                if (bnd[r]) c[11]++;
                if (nb >= 2) c[12]++;
                // diameter in links over the fused edges (exact: a search from every vertex)
                int diam = 0;
                if (sz[r] == 2) diam = 1;
                else if (sz[r] > 2) {
                    for (int s = head[r]; s >= 0; s = nxt[s]) {
                        dcount++;
                        q.clear(); q.push_back(s); dstamp[s] = dcount; dist[s] = 0;
                        for (size_t qi = 0; qi < q.size(); qi++) {
                            int v = q[qi];
                            for (int kk = g.aptr[v]; kk < g.aptr[v + 1]; kk++) {
                                int e = g.aedge[kk], o = g.aoth[kk];
                                if (!fused[e] || o >= N || dstamp[o] == dcount) continue;
                                dstamp[o] = dcount; dist[o] = dist[v] + 1; q.push_back(o);
                            }
                        }
                        int far = dist[q.back()];
                        if (far > diam) diam = far;
                    }
                }
                h_diam[std::min(diam, (int)HD - 1)]++;
            }
        }
        // replay the correction and compare with the flags
        for (int e : corr) { chk[g.eu[e]] ^= 1; if (g.ev[e] < N) chk[g.ev[e]] ^= 1; }
        for (int v : tv) { if (chk[v] != isflag[v]) bad = true; chk[v] = 0; }
        if (bad) invalid++;
        pred_peel[b] = pp;
        if (domatch) pred_match[b] = pm;
        if (pair_block) pair_block[b] = pairs;
        if (fmax_block) fmax_block[b] = fmax;
        if (steps_block) steps_block[b] = (int32_t)std::min<int64_t>(steps, INT32_MAX);
        if (stats) {
            h_steps[std::min<int64_t>(steps, HS - 1)]++;
            h_ncl[std::min(ncl, (int)HC - 1)]++;
            c[5] += b_race; c[6] += b_three; c[7] += b_multi;
            c[10] += ncl;
            if (steps > c[15]) c[15] = steps;
            c[16] += steps;
        }
    }
    if (nrows_out) *nrows_out = nrows;
    if (cnt_out) for (int i = 0; i < NCNT; i++) cnt_out[i] = c[i];
    return invalid;
}

// Dense syndromes for a list of rows (CSR), for PyMatching.
void uf_rows_dense(int64_t nrows, const int64_t* row_ptr, const int32_t* row_flags, int32_t N, uint8_t* out) {
    std::memset(out, 0, (size_t)nrows * N);
    for (int64_t r = 0; r < nrows; r++)
        for (int64_t i = row_ptr[r]; i < row_ptr[r + 1]; i++) out[r * N + row_flags[i]] = 1;
}

}  // extern "C"
