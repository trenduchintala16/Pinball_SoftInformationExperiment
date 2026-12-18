// Phase 10, A3: a small driver around the UNMODIFIED upstream Promatch code (third_party/Promatch).
// It only calls upstream functions and writes what they return, so that promatch_study/a3_compare.py can
// replay the same blocks through our implementation.
//
//   driver dump   <d> <p> <outdir>
//       circuit text, decoding graph (edges, probabilities, vertex features), path table
//   driver bucket <d> <p> <outdir> <kmin> <kmax> <shots_per_k> <seed>
//       upstream's own bucket sampler (k random graph edges per block); every block is decoded with
//       Predecoder::adaptively_decode_error and with upstream's MWPM; blocks with more than 10 flags are
//       written with upstream's decisions
//   driver file   <d> <p> <infile> <outfile>
//       decode blocks read from a text file (one block per line: obs then flagged detector ids)

#include <mpi.h>

#include <cstdio>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "benchmark.h"
#include "bucket_based_simulation.h"
#include "decoding_graph.h"
#include "mwpm_decoder.h"
#include "predecoder.h"

class P2 : public qpd::Predecoder {
   public:
    using qpd::Predecoder::Predecoder;
    qrc::graph::PathTable<qrc::DecodingGraph::Vertex>& pt() { return path_table; }
};

static stim::Circuit make_circuit(uint d, fp_t p) {
    // same call as upstream testing_all(): memory Z, rotated, detectors of one check type, uniform p
    return qrc::build_circuit(d, 0, 0, true, true, false, 0, d, p, 0, 0, 0, -1, -1, -1, p);
}

static void write_shot(FILE* f, P2* pre, qrc::Decoder* mw, const std::vector<uint8_t>& syn, uint k, uint nd,
                       uint nobs) {
    uint hw = std::accumulate(syn.begin(), syn.begin() + nd, 0);
    qrc::DecoderShotResult res = pre->adaptively_decode_error(syn);
    uint cyc = pre->total_cycles, cycp = pre->total_cycles_parallel_updating, rounds = pre->number_of_rounds;
    uint maxbf = pre->MAX_BF_HW;
    std::array<bool, 6> rs = pre->reached_stage;
    std::map<uint, uint> pm = pre->adaptive_predecoding_map;
    qrc::DecoderShotResult mres = mw->decode_error(syn);
    fp_t wm = pre->calc_matching_weight(mres.matching);
    fp_t wp = pre->calc_matching_weight(res.matching);
    uint obs = 0;
    for (uint i = 0; i < nobs; i++) obs |= ((uint)syn[nd + i]) << i;
    fprintf(f, "%u %u %u %u %u %u %u %d %d %.10g %.10g %d%d%d%d%d%d |", k, hw, obs, cyc, cycp, rounds, maxbf,
            (int)res.is_logical_error, (int)mres.is_logical_error, (double)wp, (double)wm, (int)rs[0],
            (int)rs[1], (int)rs[2], (int)rs[3], (int)rs[4], (int)rs[5]);
    for (uint i = 0; i < nd; i++)
        if (syn[i]) fprintf(f, " %u", i);
    fprintf(f, " |");
    for (auto& kv : pm)
        if (kv.first < kv.second) fprintf(f, " %d:%d", (int)kv.first, (int)(kv.second == BOUNDARY_INDEX ? -1 : (int)kv.second));
    fprintf(f, "\n");
}

int main(int argc, char** argv) {
    MPI_Init(NULL, NULL);
    if (argc < 5) {
        std::cerr << "usage: driver dump|bucket|file d p ...\n";
        return 2;
    }
    std::string mode = argv[1];
    uint d = std::atoi(argv[2]);
    fp_t p = std::atof(argv[3]);
    const stim::Circuit circ = make_circuit(d, p);
    uint nd = circ.count_detectors(), nobs = circ.count_observables();

    if (mode == "dump") {
        std::string out = argv[4];
        {
            std::ofstream f(out + "/circuit.stim");
            f << circ << "\n";
        }
        P2* pre = new P2(circ, false);
        auto& g = pre->decoding_graph;
        std::vector<qrc::DecodingGraph::Vertex*> vs;
        for (uint i = 0; i < nd; i++) vs.push_back(g.get_vertex(i));
        vs.push_back(g.get_vertex(BOUNDARY_INDEX));
        FILE* f = fopen((out + "/graph.txt").c_str(), "w");
        fprintf(f, "%u %u\n", nd, nobs);
        for (uint i = 0; i <= nd; i++)
            fprintf(f, "V %d %.17g %g %g %g\n", (int)(i == nd ? -1 : (int)i), (double)vs[i]->feature,
                    (double)vs[i]->coord[0], (double)vs[i]->coord[1], (double)vs[i]->coord[2]);
        for (uint i = 0; i <= nd; i++)
            for (uint j = i + 1; j <= nd; j++) {
                auto e = g.get_edge(vs[i], vs[j]);
                if (e == nullptr) continue;
                int par = e->frames.count(0) ? 1 : 0;
                fprintf(f, "E %d %d %.17g %.17g %d %d\n", (int)i, (int)(j == nd ? -1 : (int)j),
                        (double)e->error_probability, (double)e->edge_weight, par, (int)e->frames.size());
            }
        fclose(f);
        FILE* fh = fopen((out + "/path_hops.u8").c_str(), "wb");
        FILE* fd = fopen((out + "/path_dist.f64").c_str(), "wb");
        std::vector<uint8_t> hrow(nd + 1);
        std::vector<double> drow(nd + 1);
        auto& pt = pre->pt();
        for (uint i = 0; i <= nd; i++) {
            for (uint j = 0; j <= nd; j++) {
                if (i == j) { hrow[j] = 0; drow[j] = 0; continue; }
                auto key = std::make_pair(vs[i], vs[j]);
                auto it = pt.find(key);
                if (it == pt.end()) { hrow[j] = 255; drow[j] = -1; continue; }
                size_t sz = it->second.path.size();
                hrow[j] = (uint8_t)(sz > 254 ? 254 : sz);
                drow[j] = (double)it->second.distance;
            }
            fwrite(hrow.data(), 1, nd + 1, fh);
            fwrite(drow.data(), sizeof(double), nd + 1, fd);
        }
        fclose(fh);
        fclose(fd);
        std::cout << "dumped d=" << d << " p=" << p << " detectors=" << nd << "\n";
    } else if (mode == "bucket") {
        std::string out = argv[4];
        uint kmin = std::atoi(argv[5]), kmax = std::atoi(argv[6]);
        uint64_t shots = std::strtoull(argv[7], nullptr, 10);
        uint64_t seed = std::strtoull(argv[8], nullptr, 10);
        bbsim::BucketBasedSim sim(circ, std::max<uint>(kmax, 35));
        qrc::Decoder* mw = new qrc::MWPMDecoder(circ);
        P2* pre = new P2(circ, false);
        pre->set_decoder(mw);
        std::mt19937_64 rng(seed);
        FILE* f = fopen((out + "/shots_seed" + std::to_string(seed) + ".txt").c_str(), "w");
        FILE* fk = fopen((out + "/buckets_seed" + std::to_string(seed) + ".txt").c_str(), "w");
        for (uint k = kmin; k <= kmax; k++) {
            auto buffer = sim.create_syndromes_simd(k, shots, rng, false);
            uint64_t nlow = 0, sumc = 0, sumcp = 0;
            for (uint64_t s = 0; s < shots; s++) {
                std::vector<uint8_t> syn = qrc::_to_vector(buffer[s], sim.n_detectors, sim.n_observables);
                uint hw = std::accumulate(syn.begin(), syn.begin() + nd, 0);
                if (hw <= 10) { nlow++; continue; }
                write_shot(f, pre, mw, syn, k, nd, nobs);
                sumc += pre->total_cycles;
                sumcp += pre->total_cycles_parallel_updating;
            }
            fprintf(fk, "%u %.17g %llu %llu %llu %llu\n", k, (double)sim.prob_k[k], (unsigned long long)shots,
                    (unsigned long long)nlow, (unsigned long long)sumc, (unsigned long long)sumcp);
            fflush(fk);
        }
        fclose(f);
        fclose(fk);
    } else if (mode == "file") {
        std::ifstream in(argv[4]);
        FILE* f = fopen(argv[5], "w");
        qrc::Decoder* mw = new qrc::MWPMDecoder(circ);
        P2* pre = new P2(circ, false);
        pre->set_decoder(mw);
        std::string line;
        while (std::getline(in, line)) {
            std::istringstream ss(line);
            std::vector<uint8_t> syn(nd + nobs, 0);
            uint obs, x;
            ss >> obs;
            for (uint i = 0; i < nobs; i++) syn[nd + i] = (obs >> i) & 1;
            while (ss >> x) syn[x] = 1;
            write_shot(f, pre, mw, syn, 0, nd, nobs);
        }
        fclose(f);
    }
    MPI_Finalize();
    return 0;
}
