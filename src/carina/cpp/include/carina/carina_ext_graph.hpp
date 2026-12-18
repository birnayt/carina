#pragma once

#include "carina/common.hpp"
#include "carina/string_graph.hpp"
#include "carina/carina_ext_store.hpp"
#include "carina/carina_ext_index.hpp"
#include "carina/carina_ext_ec_ovl.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <queue>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#include <omp.h>

namespace carina_ext {

// =============================================================================
// 1. Exact Base-Space Overlap Stitching & Unitig Spelling from PackedReadStore
// =============================================================================
static inline int find_exact_base_overlap(const std::string& a, const std::string& b, int approx_rle_ovl) {
    if (a.empty() || b.empty() || approx_rle_ovl <= 0) return 0;
    int la = (int)a.size(), lb = (int)b.size();
    // Compute exact raw-bp span of approx_rle_ovl RLE tokens from end of a and start of b
    auto rle_prefix_bp = [](const std::string& s, int n_tok) -> int {
        int bp = 0, tok = 0, n = (int)s.size();
        char prev = 0;
        while (bp < n) {
            char c = s[bp];
            if (c != prev) {
                if (tok >= n_tok) break;
                prev = c; ++tok;
            }
            ++bp;
        }
        return bp;
    };
    auto rle_suffix_bp = [](const std::string& s, int n_tok) -> int {
        int n = (int)s.size(), bp = 0, tok = 0;
        char prev = 0;
        while (bp < n) {
            char c = s[n - 1 - bp];
            if (c != prev) {
                if (tok >= n_tok) break;
                prev = c; ++tok;
            }
            ++bp;
        }
        return bp;
    };
    int ra = rle_suffix_bp(a, approx_rle_ovl);
    int rb = rle_prefix_bp(b, approx_rle_ovl);
    int max_win = std::min(la, lb);
    int approx_bp = std::clamp((ra + rb) / 2, std::min(50, max_win), max_win);
    // Search for an exact 31-mer anchored near the splice point with dense stride
    const int K = 31;
    if (max_win < K) return std::min(approx_bp, max_win);

    int search_tol = std::max(600, approx_bp / 4);
    int stride = std::max(80, approx_bp / 32);
    for (int a_from_end = 40; a_from_end <= std::min(la, approx_bp); a_from_end += stride) {
        if (a_from_end < K || a_from_end > la || a_from_end > approx_bp) continue;
        int a_pos = la - a_from_end;
        int exp_b = approx_bp - a_from_end;
        int lo = std::max(0, exp_b - search_tol);
        int hi = std::min(lb - K, exp_b + search_tol);
        if (lo > hi) continue;
        const char* probe = a.data() + a_pos;
        const char* p = b.data() + lo;
        const char* end = b.data() + hi + 1;
        int best_b = -1, best_d = 1000000000;
        while (p < end) {
            const char* hit = (const char*)std::memchr(p, probe[0], (size_t)(end - p));
            if (!hit) break;
            if (std::memcmp(hit, probe, K) == 0) {
                int pos_b = (int)(hit - b.data());
                int d = std::abs(pos_b - exp_b);
                if (d < best_d) { best_d = d; best_b = pos_b; }
            }
            p = hit + 1;
        }
        if (best_b >= 0) {
            int ovl = best_b + a_from_end;
            if (ovl >= K && ovl <= std::min(la, lb)) return ovl;
        }
    }
    for (int b_off : {60, 200, 500, 1000, approx_bp / 2}) {
        if (b_off + K > lb) continue;
        int exp_a = la - approx_bp + b_off;
        int lo = std::max(0, exp_a - search_tol);
        int hi = std::min(la - K, exp_a + search_tol);
        if (lo > hi) continue;
        const char* probe = b.data() + b_off;
        // Fast memchr on first byte + memcmp
        const char* p = a.data() + lo;
        const char* end = a.data() + hi + 1;
        int best_a = -1, best_d = 1000000000;
        while (p < end) {
            const char* hit = (const char*)std::memchr(p, probe[0], (size_t)(end - p));
            if (!hit) break;
            if (std::memcmp(hit, probe, K) == 0) {
                int pos_a = (int)(hit - a.data());
                int d = std::abs(pos_a - exp_a);
                if (d < best_d) { best_d = d; best_a = pos_a; }
            }
            p = hit + 1;
        }
        if (best_a >= 0) {
            int ovl = la - best_a + b_off;
            if (ovl >= K && ovl <= std::min(la, lb)) return ovl;
        }
    }
    // Fallback: shorter 19-mer anchor near the splice point with dense stride
    const int K2 = 19;
    for (int a_from_end = 30; a_from_end <= std::min(la, approx_bp); a_from_end += std::max(60, approx_bp / 40)) {
        if (a_from_end < K2 || a_from_end > la) continue;
        int a_pos = la - a_from_end;
        int exp_b = approx_bp - a_from_end;
        int lo = std::max(0, exp_b - search_tol);
        int hi = std::min(lb - K2, exp_b + search_tol);
        if (lo > hi) continue;
        const char* probe = a.data() + a_pos;
        const char* p = b.data() + lo;
        const char* end = b.data() + hi + 1;
        int best_b = -1, best_d = 1000000000;
        while (p < end) {
            const char* hit = (const char*)std::memchr(p, probe[0], (size_t)(end - p));
            if (!hit) break;
            if (std::memcmp(hit, probe, K2) == 0) {
                int pos_b = (int)(hit - b.data());
                int d = std::abs(pos_b - exp_b);
                if (d < best_d) { best_d = d; best_b = pos_b; }
            }
            p = hit + 1;
        }
        if (best_b >= 0) {
            int ovl = best_b + a_from_end;
            if (ovl >= K2 && ovl <= max_win) return ovl;
        }
    }
    for (int b_off : {40, 150, approx_bp / 3}) {
        if (b_off + K2 > lb) continue;
        int exp_a = la - approx_bp + b_off;
        int lo = std::max(0, exp_a - search_tol);
        int hi = std::min(la - K2, exp_a + search_tol);
        if (lo > hi) continue;
        const char* probe = b.data() + b_off;
        const char* p = a.data() + lo;
        const char* end = a.data() + hi + 1;
        while (p < end) {
            const char* hit = (const char*)std::memchr(p, probe[0], (size_t)(end - p));
            if (!hit) break;
            if (std::memcmp(hit, probe, K2) == 0) {
                int pos_a = (int)(hit - a.data());
                int ovl = la - pos_a + b_off;
                if (ovl >= K2 && ovl <= std::min(la, lb)) return ovl;
            }
            p = hit + 1;
        }
    }
    return std::clamp(approx_bp, 0, std::min(la, lb));
}

static inline void stitch_base_pair(std::string& dst, const std::string& add, int approx_rle_ovl) {
    if (add.empty()) return;
    if (dst.empty()) { dst = add; return; }
    int ovl = find_exact_base_overlap(dst, add, approx_rle_ovl);
    if (ovl < (int)add.size()) {
        dst.append(add.data() + ovl, add.size() - (size_t)ovl);
    }
}

static inline void trim_circular_base_seq(std::string& s, int approx_rle_ovl) {
    if (s.size() < 400) return;
    int ovl = find_exact_base_overlap(s, s, approx_rle_ovl);
    if (ovl > 0 && (size_t)ovl + 200 < s.size()) {
        s.resize(s.size() - (size_t)ovl);
    }
}

// =============================================================================
// 2. Scalable Parallel Bidirected Myers String Graph + Diploid Dual Assembly
// =============================================================================
struct ExtAssemblyOut {
    std::vector<carina::ContigOut> all_contigs;
    std::vector<carina::ContigOut> primary_contigs;
    std::vector<carina::ContigOut> hap1_contigs;
    std::vector<carina::ContigOut> hap2_contigs;

    // Real bidirected unitig GFA records (S + L links)
    struct GfaSeg { std::string name; std::string seq; float depth = 1.0f; };
    struct GfaLink { std::string from; char f_ori; std::string to; char t_ori; int ovl_bp = 0; };
    std::vector<GfaSeg> gfa_segs;
    std::vector<GfaLink> gfa_links;

    uint64_t n_non_contained = 0;
    uint64_t n_dovetail_edges = 0;
    uint64_t n_irred_edges = 0;
    uint64_t n_raw_unitigs = 0;
    uint64_t n_tips_pruned = 0;
    uint64_t n_err_bubbles_popped = 0;
    uint64_t n_dip_bubbles_unzipped = 0;
    uint64_t n_circular = 0;
};

static inline ExtAssemblyOut ext_assemble_string_graph(
    const PackedReadStore& store,
    const ExtOvlResult& ovl_res,
    const TrioYakFilter& trio,
    int n_threads
) {
    ExtAssemblyOut out;
    auto t0 = std::chrono::steady_clock::now();
    const uint32_t N = (uint32_t)store.size();
    if (N == 0) return out;

    // Step 1: Compact non-contained active reads to dense local IDs 0 .. M-1
    std::vector<int32_t> global2local(N, -1);
    std::vector<uint32_t> local2global;
    local2global.reserve(N / 4 + 64);
    for (uint32_t u = 0; u < N; ++u) {
        if (!ovl_res.is_contained[u] && !ovl_res.is_chimeric[u] && store.meta[u].rle_len >= 250) {
            global2local[u] = (int32_t)local2global.size();
            local2global.push_back(u);
        }
    }
    const int32_t M = (int32_t)local2global.size();
    out.n_non_contained = (uint64_t)M;
    if (M == 0) return out;

    // Median active read length
    int med_read_bp = 12000;
    {
        std::vector<uint32_t> lens(M);
        for (int32_t i = 0; i < M; ++i) lens[i] = store.meta[local2global[i]].len;
        std::nth_element(lens.begin(), lens.begin() + M / 2, lens.end());
        med_read_bp = std::max(1000, (int)lens[M / 2]);
    }

    // Step 2: Build compact bidirected dovetail graph on V = 2*M oriented vertices
    struct Edge {
        int32_t to;
        int32_t ext;
        int32_t shift;
        int32_t ovl;
        float score;
        uint8_t trans;
    };
    const int32_t V = 2 * M;
    std::vector<std::vector<Edge>> adj(V);

    auto add_bidir = [&](int32_t a, int32_t b, int32_t ext_f, int32_t sh_f, int32_t ovl, float sc) {
        if (a == b || a == (b ^ 1) || ext_f <= 0 || sh_f <= 0) return;
        adj[a].push_back({b, ext_f, sh_f, ovl, sc, 0});
        adj[b ^ 1].push_back({a ^ 1, sh_f, ext_f, ovl, sc, 0});
        out.n_dovetail_edges++;
    };

    for (const auto& co : ovl_res.dovetails) {
        int32_t lu = global2local[co.u];
        int32_t lv = global2local[co.v];
        if (lu < 0 || lv < 0) continue;
        int32_t Lu = (int32_t)store.meta[co.u].rle_len;
        int32_t Lv = (int32_t)store.meta[co.v].rle_len;
        int32_t ovl_len = ((co.u_end - co.u_beg) + (co.v_end - co.v_beg)) / 2;
        if (co.u_suffix()) {
            int32_t a = 2 * lu;
            int32_t b = 2 * lv + (co.rc() ? 1 : 0);
            int32_t sh_f = co.u_beg - co.v_beg;
            int32_t ex_f = (Lv - co.v_end) - (Lu - co.u_end);
            add_bidir(a, b, ex_f, sh_f, ovl_len, co.score);
        } else {
            int32_t a = 2 * lv + (co.rc() ? 1 : 0);
            int32_t b = 2 * lu;
            int32_t sh_f = co.v_beg - co.u_beg;
            int32_t ex_f = (Lu - co.u_end) - (Lv - co.v_end);
            add_bidir(a, b, ex_f, sh_f, ovl_len, co.score);
        }
    }

    // Parallel deduplicate & sort each adjacency list by (ext ascending, to ascending)
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024)
    for (int32_t x = 0; x < V; ++x) {
        auto& ex = adj[x];
        if (ex.size() <= 1) continue;
        std::sort(ex.begin(), ex.end(), [](const Edge& a, const Edge& b) {
            if (a.to != b.to) return a.to < b.to;
            if (a.ovl != b.ovl) return a.ovl > b.ovl;
            return a.ext < b.ext;
        });
        size_t w = 0;
        for (size_t i = 0; i < ex.size(); ++i) {
            if (w == 0 || ex[w - 1].to != ex[i].to) ex[w++] = ex[i];
        }
        ex.resize(w);
        std::sort(ex.begin(), ex.end(), [](const Edge& a, const Edge& b) {
            if (a.ext != b.ext) return a.ext < b.ext;
            return a.to < b.to;
        });
    }

    // Step 3: Parallel Exact Myers Transitive Reduction (zero unordered_set, O(1) L1-cached per-node map!)
    #pragma omp parallel num_threads(n_threads)
    {
        // Tiny flat sorted-neighbor lookup (degree <= 64 -> < 4 KB per thread!)
        struct NbInfo { int32_t to; int32_t ext; int32_t ovl; uint8_t state; };
        std::vector<NbInfo> nb;
        nb.reserve(128);

        auto find_nb = [&](int32_t target) -> NbInfo* {
            size_t lo = 0, hi = nb.size();
            while (lo < hi) {
                size_t mid = lo + ((hi - lo) >> 1);
                if (nb[mid].to < target) lo = mid + 1;
                else hi = mid;
            }
            if (lo < nb.size() && nb[lo].to == target) return &nb[lo];
            return nullptr;
        };

        #pragma omp for schedule(dynamic, 512)
        for (int32_t v = 0; v < V; ++v) {
            auto& ev = adj[v];
            if (ev.size() < 2) continue;
            int32_t max_ext = ev.back().ext;
            int32_t base_fuzz = std::clamp(std::max(150, max_ext / 10), 150, 1200);
            int32_t longest = max_ext + base_fuzz;

            nb.clear();
            for (const auto& e : ev) nb.push_back({e.to, e.ext, e.ovl, 1});
            std::sort(nb.begin(), nb.end(), [](const NbInfo& a, const NbInfo& b) { return a.to < b.to; });

            // Pass 1: standard Myers reduction
            for (const auto& ew : ev) {
                auto* nw = find_nb(ew.to);
                if (!nw || nw->state != 1) continue;
                int32_t ext_vw = ew.ext;
                for (const auto& ex : adj[ew.to]) {
                    int32_t tot_ext = ext_vw + ex.ext;
                    if (tot_ext > longest) break;
                    auto* nx = find_nb(ex.to);
                    if (nx && nx->state == 1) {
                        int32_t fuzz_vx = std::max(150, (int32_t)(0.10 * std::max(nx->ext, nx->ovl)));
                        if (std::abs(tot_ext - nx->ext) <= fuzz_vx) nx->state = 2;
                    }
                }
            }
            // Pass 2: Myers short-edge fuzz pass
            for (const auto& ew : ev) {
                int32_t ext_vw = ew.ext;
                const auto& aw = adj[ew.to];
                for (size_t k = 0; k < aw.size(); ++k) {
                    const auto& ex = aw[k];
                    if (k > 0 && ex.ext >= base_fuzz) break;
                    auto* nx = find_nb(ex.to);
                    if (nx && nx->state == 1) {
                        int32_t fuzz_vx = std::max(150, (int32_t)(0.10 * std::max(nx->ext, nx->ovl)));
                        if (std::abs((ext_vw + ex.ext) - nx->ext) <= fuzz_vx) nx->state = 2;
                    }
                }
            }
            for (auto& e : ev) {
                auto* nx = find_nb(e.to);
                if (nx && nx->state == 2) e.trans = 1;
            }
        }
    }

    // Twin-symmetric irreducible graph extraction (zero unordered_set!)
    std::vector<std::vector<Edge>> irred(V);
    #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 1024)
    for (int32_t x = 0; x < V; ++x) {
        for (const auto& e : adj[x]) {
            if (e.trans) continue;
            // Check twin edge (e.to^1 -> x^1)
            bool twin_trans = false;
            for (const auto& te : adj[e.to ^ 1]) {
                if (te.to == (x ^ 1)) { twin_trans = (te.trans != 0); break; }
            }
            if (!twin_trans) irred[x].push_back(e);
        }
    }
    adj.clear(); adj.shrink_to_fit();

    // Gentle bidirected dominated-chord pruning (twin-symmetric, up to 2 passes)
    for (int iter = 0; iter < 2; ++iter) {
        std::vector<int32_t> best_out(V, 0), out_deg(V, 0);
        for (int32_t x = 0; x < V; ++x) {
            out_deg[x] = (int32_t)irred[x].size();
            for (const auto& e : irred[x]) if (e.ovl > best_out[x]) best_out[x] = e.ovl;
        }
        uint64_t n_pruned = 0;
        std::vector<std::vector<Edge>> next_irred(V);
        #pragma omp parallel for num_threads(n_threads) reduction(+:n_pruned) schedule(dynamic, 1024)
        for (int32_t x = 0; x < V; ++x) {
            for (const auto& e : irred[x]) {
                int32_t y = e.to;
                bool dom = (out_deg[x] >= 2 && out_deg[y ^ 1] >= 2 &&
                            (double)e.ovl < 0.65 * (double)std::min(best_out[x], best_out[y ^ 1]));
                if (!dom) next_irred[x].push_back(e);
                else ++n_pruned;
            }
        }
        irred.swap(next_irred);
        if (n_pruned == 0) break;
    }

    for (int32_t x = 0; x < V; ++x) out.n_irred_edges += irred[x].size();
    out.n_irred_edges /= 2;

    // Step 4: Compact Maximal Non-Branching Bidirected Unitigs
    struct Unitig {
        int32_t id = 0;
        std::vector<int32_t> onodes; // oriented local vertices (2*local_id + strand)
        std::vector<int32_t> ovls;   // RLE overlap between onodes[i] and onodes[i+1]
        bool is_circular = false;
        int32_t wrap_ovl = 0;
        float mean_depth = 1.0f;
        float mean_tot_depth = 1.0f;
        float phased_frac = 0.0f;
        int32_t est_bp = 0;
        int32_t read_trio1 = 0, read_trio2 = 0; // read-level Trio votes (available immediately!)
        int32_t trio_c1 = 0, trio_c2 = 0;       // exact sequence-level Trio hap-mer counts
        float bp_belief = 0.0f;                 // global signed-edge Ising BP marginal log-odds
        std::string seq;
        bool alive = true;
        bool duplicated = false;
    };

    struct UEdge { int32_t to; int32_t ovl_rle; };
    std::vector<Unitig> unitigs;
    std::vector<uint8_t> visited(V, 0);

    auto out_deg = [&](int32_t x) -> int { return (int)irred[x].size(); };
    auto in_deg  = [&](int32_t x) -> int { return (int)irred[x ^ 1].size(); };

    auto emit_unitig = [&](std::vector<int32_t>&& nodes, std::vector<int32_t>&& ovls, bool circ, int32_t wovl) {
        if (nodes.empty()) return;
        Unitig U;
        U.id = (int32_t)unitigs.size();
        U.onodes = std::move(nodes);
        U.ovls = std::move(ovls);
        U.is_circular = circ;
        U.wrap_ovl = wovl;
        double dsum = 0.0, tsum = 0.0;
        int ph = 0, rt1 = 0, rt2 = 0;
        int64_t est = (int64_t)store.meta[local2global[U.onodes[0] >> 1]].len;
        for (size_t i = 0; i < U.onodes.size(); ++i) {
            uint32_t gid = local2global[U.onodes[i] >> 1];
            dsum += ovl_res.hap_depth[gid];
            tsum += ovl_res.tot_depth[gid];
            if (ovl_res.k_loc[gid] >= 2) ++ph;
            if (store.meta[gid].trio_hap == 1) ++rt1;
            else if (store.meta[gid].trio_hap == 2) ++rt2;
            if (i > 0) {
                int add_bp = (int)store.meta[gid].len - (int)(U.ovls[i - 1] * 1.33);
                est += std::max(1, add_bp);
            }
        }
        U.mean_depth = (float)(dsum / (double)U.onodes.size());
        U.mean_tot_depth = (float)(tsum / (double)U.onodes.size());
        U.phased_frac = (float)ph / (float)U.onodes.size();
        U.est_bp = (int32_t)std::min<int64_t>(est, 2000000000LL);
        U.read_trio1 = rt1;
        U.read_trio2 = rt2;
        unitigs.push_back(std::move(U));
    };

    // Pass A: Start from branching / dead-end vertices
    for (int32_t v = 0; v < V; ++v) {
        if (visited[v]) continue;
        if (in_deg(v) == 1 && out_deg(v) == 1) continue;
        if (in_deg(v) != 1) {
            visited[v] = visited[v ^ 1] = 1;
            if (out_deg(v) != 1) {
                emit_unitig({v}, {}, false, 0);
            } else {
                std::vector<int32_t> path = {v};
                std::vector<int32_t> ovls;
                int32_t cur = v;
                while (out_deg(cur) == 1) {
                    int32_t nxt = irred[cur][0].to;
                    int32_t ovl = irred[cur][0].ovl;
                    if (in_deg(nxt) != 1 || visited[nxt]) break;
                    visited[nxt] = visited[nxt ^ 1] = 1;
                    path.push_back(nxt);
                    ovls.push_back(ovl);
                    cur = nxt;
                }
                emit_unitig(std::move(path), std::move(ovls), false, 0);
            }
        }
    }
    // Pass B: Remaining pure cycles / unvisited chains
    for (int32_t v = 0; v < V; ++v) {
        if (visited[v]) continue;
        std::vector<int32_t> path = {v};
        std::vector<int32_t> ovls;
        visited[v] = visited[v ^ 1] = 1;
        int32_t cur = v;
        bool circ = false;
        int32_t wovl = 0;
        while (out_deg(cur) == 1) {
            int32_t nxt = irred[cur][0].to;
            int32_t ovl = irred[cur][0].ovl;
            if (nxt == v && in_deg(v) == 1) { circ = true; wovl = ovl; break; }
            if (in_deg(nxt) != 1 || visited[nxt]) break;
            visited[nxt] = visited[nxt ^ 1] = 1;
            path.push_back(nxt);
            ovls.push_back(ovl);
            cur = nxt;
        }
        emit_unitig(std::move(path), std::move(ovls), circ, wovl);
    }

    int32_t Nu = (int32_t)unitigs.size();
    out.n_raw_unitigs = (uint64_t)Nu;

    // Estimate 1n haploid depth across phased unitigs
    double est_1n_depth = 15.0;
    {
        std::vector<double> ph_d;
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (unitigs[uid].est_bp >= 20000 && unitigs[uid].phased_frac >= 0.30f) {
                ph_d.push_back((double)unitigs[uid].mean_depth);
            }
        }
        if (ph_d.size() >= 4) {
            std::sort(ph_d.begin(), ph_d.end());
            est_1n_depth = std::max(3.0, ph_d[ph_d.size() / 2]);
        } else {
            std::vector<double> all_d;
            for (int32_t uid = 0; uid < Nu; ++uid) if (unitigs[uid].est_bp >= 5000) all_d.push_back((double)unitigs[uid].mean_depth);
            if (!all_d.empty()) {
                std::sort(all_d.begin(), all_d.end());
                est_1n_depth = std::max(3.0, all_d[all_d.size() / 2]);
            }
        }
    }

    // Build unitig-level bidirected adjacency graph u_adj (2*Nu oriented unitigs)
    std::vector<int32_t> end_to_ou(V, -1);
    for (int32_t uid = 0; uid < Nu; ++uid) {
        end_to_ou[unitigs[uid].onodes.front()] = 2 * uid;
        end_to_ou[unitigs[uid].onodes.back() ^ 1] = 2 * uid + 1;
    }

    std::vector<std::vector<UEdge>> u_adj(2 * Nu);
    for (int32_t uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].is_circular) continue;
        int32_t tail_fwd = unitigs[uid].onodes.back();
        int32_t tail_rev = unitigs[uid].onodes.front() ^ 1;
        for (const auto& e : irred[tail_fwd]) {
            int32_t dst_ou = end_to_ou[e.to];
            if (dst_ou >= 0) u_adj[2 * uid].push_back({dst_ou, e.ovl});
        }
        for (const auto& e : irred[tail_rev]) {
            int32_t dst_ou = end_to_ou[e.to];
            if (dst_ou >= 0) u_adj[2 * uid + 1].push_back({dst_ou, e.ovl});
        }
    }

    auto dedup_u_adj = [&]() {
        for (auto& vec : u_adj) {
            std::sort(vec.begin(), vec.end(), [](const UEdge& a, const UEdge& b) {
                if (a.to != b.to) return a.to < b.to;
                return a.ovl_rle > b.ovl_rle;
            });
            vec.erase(std::unique(vec.begin(), vec.end(), [](const UEdge& a, const UEdge& b) {
                return a.to == b.to;
            }), vec.end());
        }
    };
    dedup_u_adj();

    auto remove_u_edge = [&](int32_t a, int32_t b) {
        auto rm = [](std::vector<UEdge>& vec, int32_t target) {
            vec.erase(std::remove_if(vec.begin(), vec.end(),
                      [&](const UEdge& e) { return e.to == target; }), vec.end());
        };
        rm(u_adj[a], b);
        rm(u_adj[b ^ 1], a ^ 1);
    };

    auto kill_unitig = [&](int32_t uid) {
        if (!unitigs[uid].alive) return;
        unitigs[uid].alive = false;
        int32_t o0 = 2 * uid, o1 = 2 * uid + 1;
        auto outs0 = u_adj[o0];
        auto outs1 = u_adj[o1];
        for (const auto& e : outs0) remove_u_edge(o0, e.to);
        for (const auto& e : outs1) remove_u_edge(o1, e.to);
    };

    auto compact_unitig_chains = [&]() {
        bool merged_any = true;
        while (merged_any) {
            merged_any = false;
            for (int32_t uid = 0; uid < Nu; ++uid) {
                if (!unitigs[uid].alive || unitigs[uid].is_circular) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int32_t ou = 2 * uid + dir;
                    if (u_adj[ou].size() != 1) continue;
                    int32_t nxt = u_adj[ou][0].to;
                    int32_t ovl = u_adj[ou][0].ovl_rle;
                    int32_t nuid = nxt >> 1;
                    if (nuid == uid) {
                        if (u_adj[ou ^ 1].size() == 1 && u_adj[ou ^ 1][0].to == (ou ^ 1)) {
                            unitigs[uid].is_circular = true;
                            unitigs[uid].wrap_ovl = ovl;
                            remove_u_edge(ou, nxt);
                            merged_any = true;
                        }
                        continue;
                    }
                    if (!unitigs[nuid].alive || unitigs[nuid].is_circular) continue;
                    if (u_adj[nxt ^ 1].size() != 1 || u_adj[nxt ^ 1][0].to != (ou ^ 1)) continue;

                    if (dir == 1) {
                        std::reverse(unitigs[uid].onodes.begin(), unitigs[uid].onodes.end());
                        for (int32_t& nd : unitigs[uid].onodes) nd ^= 1;
                        std::reverse(unitigs[uid].ovls.begin(), unitigs[uid].ovls.end());
                        std::vector<UEdge> e_fwd = u_adj[2 * uid];
                        std::vector<UEdge> e_rev = u_adj[2 * uid + 1];
                        for (const auto& e : e_fwd) remove_u_edge(2 * uid, e.to);
                        for (const auto& e : e_rev) remove_u_edge(2 * uid + 1, e.to);
                        for (const auto& e : e_fwd) {
                            u_adj[2 * uid + 1].push_back(e);
                            u_adj[e.to ^ 1].push_back({2 * uid, e.ovl_rle});
                        }
                        for (const auto& e : e_rev) {
                            u_adj[2 * uid].push_back(e);
                            u_adj[e.to ^ 1].push_back({2 * uid + 1, e.ovl_rle});
                        }
                        ou = 2 * uid;
                    }

                    remove_u_edge(ou, nxt);
                    unitigs[uid].ovls.push_back(ovl);
                    const auto& n_nodes = unitigs[nuid].onodes;
                    const auto& n_ovls  = unitigs[nuid].ovls;
                    if ((nxt & 1) == 0) {
                        for (int32_t nd : n_nodes) unitigs[uid].onodes.push_back(nd);
                        for (int32_t ov : n_ovls)  unitigs[uid].ovls.push_back(ov);
                    } else {
                        for (int k = (int)n_nodes.size() - 1; k >= 0; --k) unitigs[uid].onodes.push_back(n_nodes[k] ^ 1);
                        for (int k = (int)n_ovls.size() - 1; k >= 0; --k)  unitigs[uid].ovls.push_back(n_ovls[k]);
                    }
                    double w1 = (double)unitigs[uid].est_bp, w2 = (double)unitigs[nuid].est_bp;
                    unitigs[uid].mean_depth = (float)((unitigs[uid].mean_depth * w1 + unitigs[nuid].mean_depth * w2) / std::max(1.0, w1 + w2));
                    unitigs[uid].mean_tot_depth = (float)((unitigs[uid].mean_tot_depth * w1 + unitigs[nuid].mean_tot_depth * w2) / std::max(1.0, w1 + w2));
                    unitigs[uid].phased_frac = (float)((unitigs[uid].phased_frac * w1 + unitigs[nuid].phased_frac * w2) / std::max(1.0, w1 + w2));
                    unitigs[uid].est_bp = (int32_t)std::min<int64_t>((int64_t)unitigs[uid].est_bp + std::max(1, unitigs[nuid].est_bp - (int)(ovl * 1.33)), 2000000000LL);
                    unitigs[uid].read_trio1 += unitigs[nuid].read_trio1;
                    unitigs[uid].read_trio2 += unitigs[nuid].read_trio2;
                    // Note: 2n bridge depth drops to 1n upon duplication, preventing re-duplication without blocking multi-bridge chains!

                    auto nxt_outs = u_adj[nxt];
                    for (const auto& e : nxt_outs) {
                        remove_u_edge(nxt, e.to);
                        int32_t dst = (e.to == (nxt ^ 1)) ? (ou ^ 1) : e.to;
                        u_adj[ou].push_back({dst, e.ovl_rle});
                        u_adj[dst ^ 1].push_back({ou ^ 1, e.ovl_rle});
                    }
                    unitigs[nuid].alive = false;
                    merged_any = true;
                    break;
                }
            }
        }
        dedup_u_adj();
    };

    auto run_unitig_ising_bp = [&](bool use_seq_trio) {
        if (!trio.active) return;
        std::vector<int32_t> read2uid(N, -1);
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive) continue;
            for (int32_t nd : unitigs[uid].onodes) {
                uint32_t gid = local2global[nd >> 1];
                if (gid < N && read2uid[gid] < 0) read2uid[gid] = uid;
            }
        }
        std::vector<double> h(Nu, 0.0);
        for (int32_t uid = 0; uid < Nu; ++uid) {
            if (!unitigs[uid].alive) continue;
            int c1 = use_seq_trio ? unitigs[uid].trio_c1 : unitigs[uid].read_trio1;
            int c2 = use_seq_trio ? unitigs[uid].trio_c2 : unitigs[uid].read_trio2;
            double scale = use_seq_trio ? 0.5 : 1.0;
            h[uid] = std::clamp((double)(c1 - c2) * scale, -20.0, 20.0);
        }
        // Aggregate signed read-pair coalescent LLRs onto unitig pairs (0-SNP edges carry J = 0!)
        struct UE { int32_t a, b; float j; };
        std::vector<UE> raw_e;
        raw_e.reserve(ovl_res.repulsive_pairs.size() / 4 + 1024);
        for (const auto& co : ovl_res.dovetails) {
            if (std::abs(co.j_llr) < 1e-3f) continue;
            int32_t ua = (co.u < N) ? read2uid[co.u] : -1;
            int32_t ub = (co.v < N) ? read2uid[co.v] : -1;
            if (ua >= 0 && ub >= 0 && ua != ub) {
                if (ua > ub) std::swap(ua, ub);
                raw_e.push_back({ua, ub, co.j_llr});
            }
        }
        for (const auto& re : ovl_res.repulsive_pairs) {
            if (re.u < 0 || re.v < 0) continue;
            int32_t ua = ((uint32_t)re.u < N) ? read2uid[(uint32_t)re.u] : -1;
            int32_t ub = ((uint32_t)re.v < N) ? read2uid[(uint32_t)re.v] : -1;
            if (ua >= 0 && ub >= 0 && ua != ub) {
                if (ua > ub) std::swap(ua, ub);
                raw_e.push_back({ua, ub, re.J});
            }
        }
        std::sort(raw_e.begin(), raw_e.end(), [](const UE& x, const UE& y) {
            if (x.a != y.a) return x.a < y.a;
            return x.b < y.b;
        });
        std::vector<carina::IsingEdge> iedges;
        iedges.reserve(raw_e.size() / 2 + 64);
        for (size_t i = 0; i < raw_e.size(); ) {
            size_t j = i + 1;
            double js = (double)raw_e[i].j;
            while (j < raw_e.size() && raw_e[j].a == raw_e[i].a && raw_e[j].b == raw_e[i].b) {
                js += (double)raw_e[j].j;
                ++j;
            }
            if (std::abs(js) >= 1.0) {
                iedges.push_back({raw_e[i].a, raw_e[i].b, (float)std::clamp(js * 0.25, -10.0, 10.0)});
            }
            i = j;
        }
        auto bel = carina::solve_ising_bp(Nu, h, iedges, 40, 0.5, 1e-4);
        for (int32_t uid = 0; uid < Nu; ++uid) unitigs[uid].bp_belief = (float)bel[uid];
    };

    auto trio_polarity = [&](int32_t uid) -> int {
        if (!trio.active) return 0;
        int c1 = unitigs[uid].read_trio1, c2 = unitigs[uid].read_trio2;
        if (c1 >= 1 && c1 >= 2 * c2 + 1) return +1;
        if (c2 >= 1 && c2 >= 2 * c1 + 1) return -1;
        if (unitigs[uid].bp_belief >= 3.0f) return +1;
        if (unitigs[uid].bp_belief <= -3.0f) return -1;
        return 0;
    };

    // Compact any split non-branching chains created during initial unitig extraction (B2-1)
    compact_unitig_chains();
    run_unitig_ising_bp(false);

    // Step 5: Iterative String-Graph Simplification:
    //   5.0 Trio cross-parental edge pruning (when parental yak filter is active)
    //   5a. Dead-end tip clipping
    //   5b. Bounded-size superbubble & error/same-haplotype bubble popping
    //   5c. Trio-evidenced 2-in -> H -> 2-out homozygous bridge unzipping
    //   5d. Terminal diploid fork duplication
    for (int round = 0; round < 20; ++round) {
        int changes = 0;

        // 5.0 (Trio mode): Prune impossible direct cross-parental edges (PAT <-> MAT)
        //     where both unitigs carry strong opposite parental hap-mer polarity!
        if (trio.active) {
            int xcut = 0;
            for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
                int32_t u = ou >> 1;
                if (!unitigs[u].alive) continue;
                int pu = trio_polarity(u);
                if (pu == 0) continue;
                // Require >= 2 supporting Trio reads on strong parental unitig u
                int cu = (pu > 0) ? unitigs[u].read_trio1 : unitigs[u].read_trio2;
                if (cu < 2) continue;
                auto outs = u_adj[ou];
                for (const auto& e : outs) {
                    int32_t v = e.to >> 1;
                    if (!unitigs[v].alive) continue;
                    int pv = trio_polarity(v);
                    int cv = (pv > 0) ? unitigs[v].read_trio1 : unitigs[v].read_trio2;
                    if (pv != 0 && pu * pv < 0 && cv >= 2) {
                        remove_u_edge(ou, e.to);
                        xcut++;
                    }
                }
            }
            if (xcut > 0) {
                changes += xcut;
                compact_unitig_chains();
            }
        }

        // 5a. Dead-end tip clipping (<= 4 unitigs and < 2.5 * med_read_bp)
        for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
            if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
            if (u_adj[ou].size() < 2) continue;
            struct TipBr { std::vector<int32_t> uids; int32_t bp = 0; bool dead = false; };
            std::vector<TipBr> brs(u_adj[ou].size());
            bool any_live = false;
            int32_t max_bp = 0;
            for (size_t i = 0; i < u_adj[ou].size(); ++i) {
                int32_t cur = u_adj[ou][i].to;
                for (int step = 0; step < 4; ++step) {
                    int32_t cu = cur >> 1;
                    if (!unitigs[cu].alive) { brs[i].dead = true; break; }
                    brs[i].uids.push_back(cu);
                    brs[i].bp += unitigs[cu].est_bp;
                    if (step > 0 && u_adj[cur ^ 1].size() > 1) break;
                    if (u_adj[cur].empty()) { brs[i].dead = true; break; }
                    if (u_adj[cur].size() > 1) break;
                    cur = u_adj[cur][0].to;
                }
                if (!brs[i].dead) any_live = true;
                max_bp = std::max(max_bp, brs[i].bp);
            }
            for (const auto& tb : brs) {
                if (tb.dead && tb.bp < (int32_t)(2.5 * med_read_bp) &&
                    (any_live || max_bp > tb.bp + med_read_bp / 2)) {
                    for (int32_t u_kill : tb.uids) {
                        if (unitigs[u_kill].alive) {
                            kill_unitig(u_kill);
                            out.n_tips_pruned++;
                            changes++;
                        }
                    }
                }
            }
        }
        if (changes > 0) compact_unitig_chains();

        // 5b. Bounded-size superbubble & error/same-haplotype bubble popping (<= 32 interior nodes)
        int bub_pop = 0;
        for (int32_t ou = 0; ou < 2 * Nu; ++ou) {
            if (!unitigs[ou >> 1].alive || unitigs[ou >> 1].is_circular) continue;
            if (u_adj[ou].size() < 2) continue;

            std::unordered_map<int32_t, int> seen_in;
            std::vector<int32_t> ready;
            std::vector<int32_t> visited_sb;
            auto is_in_sb = [&](int32_t x) {
                return std::find(visited_sb.begin(), visited_sb.end(), x) != visited_sb.end();
            };

            int32_t sink = -1;
            bool ok = true;
            for (const auto& e : u_adj[ou]) {
                int32_t w = e.to;
                if ((w >> 1) == (ou >> 1)) { ok = false; break; }
                seen_in[w]++;
                if (seen_in[w] == (int)u_adj[w ^ 1].size()) ready.push_back(w);
            }
            while (ok && !ready.empty()) {
                if (ready.size() == 1 && seen_in.size() == visited_sb.size() + 1) {
                    int32_t cand = ready.back();
                    bool back_loop = false;
                    for (const auto& e : u_adj[cand]) if (e.to == ou || is_in_sb(e.to)) { back_loop = true; break; }
                    if (!back_loop && !visited_sb.empty()) { sink = cand; break; }
                }
                int32_t v = ready.back();
                ready.pop_back();
                if ((v >> 1) == (ou >> 1) || is_in_sb(v) || is_in_sb(v ^ 1)) { ok = false; break; }
                visited_sb.push_back(v);
                if (visited_sb.size() > 32) { ok = false; break; }
                if (u_adj[v].empty()) { ok = false; break; }
                for (const auto& e : u_adj[v]) {
                    int32_t w = e.to;
                    if (w == ou || is_in_sb(w)) { ok = false; break; }
                    seen_in[w]++;
                    if (seen_in[w] == (int)u_adj[w ^ 1].size()) ready.push_back(w);
                }
            }

            if (!ok || sink < 0 || visited_sb.empty()) continue;
            int32_t max_int_bp = 0;
            for (int32_t v : visited_sb) {
                if (!unitigs[v >> 1].alive || (v >> 1) == (sink >> 1)) { ok = false; break; }
                max_int_bp = std::max(max_int_bp, unitigs[v >> 1].est_bp);
            }
            if (!ok) continue;

            // Case 1: Clean 2-arm symmetric bubble ou -> {a, b} -> sink
            if (visited_sb.size() == 2 && u_adj[ou].size() == 2) {
                int32_t a = u_adj[ou][0].to, b = u_adj[ou][1].to;
                int32_t ua = a >> 1, ub = b >> 1;
                if (u_adj[a].size() == 1 && u_adj[b].size() == 1 &&
                    u_adj[a][0].to == sink && u_adj[b][0].to == sink) {
                    int pa = trio_polarity(ua), pb = trio_polarity(ub);
                    bool same_trio = (trio.active && pa != 0 && pb != 0 && pa == pb);
                    size_t na = unitigs[ua].onodes.size(), nb = unitigs[ub].onodes.size();
                    float da = unitigs[ua].mean_depth, db = unitigs[ub].mean_depth;
                    bool tiny_err = (std::min(na, nb) <= 2 && std::max(unitigs[ua].est_bp, unitigs[ub].est_bp) < (int32_t)(2.2 * med_read_bp) &&
                                     (std::max(na, nb) >= std::min(na, nb) * 2 || std::min(da, db) < 0.35f * std::max(da, db)));
                    if (same_trio || tiny_err) {
                        bool kill_a = (na != nb) ? (na < nb) :
                                      (unitigs[ua].est_bp != unitigs[ub].est_bp ? unitigs[ua].est_bp < unitigs[ub].est_bp : da < db);
                        kill_unitig(kill_a ? ua : ub);
                        bub_pop++;
                        out.n_err_bubbles_popped++;
                    }
                    continue;
                }
            }

            // Case 2: Triangle detour ou -> {a, sink} with a -> sink
            if (visited_sb.size() == 1 && u_adj[ou].size() == 2) {
                int32_t uarm = visited_sb[0] >> 1;
                if (unitigs[uarm].est_bp < (int32_t)(2.5 * med_read_bp) && unitigs[uarm].onodes.size() <= 3) {
                    kill_unitig(uarm);
                    bub_pop++;
                    out.n_err_bubbles_popped++;
                    continue;
                }
            }

            // Case 3: Multi-node short superbubble (<= 32 nodes)
            bool pop_multi = false;
            if (trio.active) {
                bool has_p = false, has_m = false;
                for (int32_t v : visited_sb) {
                    int p = trio_polarity(v >> 1);
                    if (p > 0) has_p = true;
                    if (p < 0) has_m = true;
                }
                if (!(has_p && has_m) && max_int_bp < (int32_t)(3.0 * med_read_bp)) pop_multi = true;
            } else if (max_int_bp < (int32_t)(2.2 * med_read_bp)) {
                pop_multi = true;
            }

            if (pop_multi) {
                std::unordered_map<int32_t, int64_t> best_sc;
                std::unordered_map<int32_t, int32_t> prev_nd;
                best_sc[ou] = 0;
                std::vector<int32_t> order_sb = {ou};
                for (int32_t v : visited_sb) order_sb.push_back(v);
                for (int32_t u_sb : order_sb) {
                    auto it = best_sc.find(u_sb);
                    if (it == best_sc.end()) continue;
                    for (const auto& e : u_adj[u_sb]) {
                        int32_t w = e.to;
                        if (w != sink && !is_in_sb(w)) continue;
                        int64_t add = (w == sink) ? 0 : (int64_t)unitigs[w >> 1].onodes.size() * 1000LL + (int64_t)unitigs[w >> 1].est_bp / 100LL;
                        int64_t cand = it->second + add;
                        if (!best_sc.count(w) || cand > best_sc[w]) {
                            best_sc[w] = cand;
                            prev_nd[w] = u_sb;
                        }
                    }
                }
                if (prev_nd.count(sink)) {
                    std::vector<uint8_t> keep_sb(visited_sb.size(), 0);
                    int32_t cur = prev_nd[sink];
                    while (cur != ou) {
                        for (size_t i = 0; i < visited_sb.size(); ++i) if (visited_sb[i] == cur) keep_sb[i] = 1;
                        if (!prev_nd.count(cur)) break;
                        cur = prev_nd[cur];
                    }
                    bool best_uses_int = (prev_nd[sink] != ou);
                    if (best_uses_int) remove_u_edge(ou, sink);
                    for (size_t i = 0; i < visited_sb.size(); ++i) {
                        if (!keep_sb[i] && unitigs[visited_sb[i] >> 1].alive) {
                            kill_unitig(visited_sb[i] >> 1);
                            bub_pop++;
                            out.n_err_bubbles_popped++;
                        }
                    }
                }
            }
        }
        if (bub_pop > 0) {
            changes += bub_pop;
            compact_unitig_chains();
        }

        // 5c. General 2-in -> H -> 2-out Homozygous Bridge Duplication & Phased Unzipping!
        int hb_ops = 0;
        if (changes == 0) {
            run_unitig_ising_bp(false);
            struct HomBridge {
                int32_t h_uid;
                int32_t i0, i1, o0, o1;
                int32_t ovl_i1, ovl_o1;
            };
            std::vector<HomBridge> bridges;
            std::vector<uint8_t> touched(Nu, 0);

            for (int32_t h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || unitigs[h_uid].duplicated) continue;
                if (touched[h_uid]) continue;
                int32_t H = 2 * h_uid;
                if (u_adj[H].size() != 2 || u_adj[H ^ 1].size() != 2) continue;

                int32_t i0 = u_adj[H ^ 1][0].to ^ 1;
                int32_t i1 = u_adj[H ^ 1][1].to ^ 1;
                int32_t ovl_i1 = u_adj[H ^ 1][1].ovl_rle;
                int32_t o0 = u_adj[H][0].to;
                int32_t o1 = u_adj[H][1].to;
                int32_t ovl_o0 = u_adj[H][0].ovl_rle;
                int32_t ovl_o1 = u_adj[H][1].ovl_rle;

                int32_t ui0 = i0 >> 1, ui1 = i1 >> 1, uo0 = o0 >> 1, uo1 = o1 >> 1;
                if (ui0 == h_uid || ui1 == h_uid || uo0 == h_uid || uo1 == h_uid) continue;
                if (ui0 == ui1 || uo0 == uo1) continue;
                if (touched[ui0] || touched[ui1] || touched[uo0] || touched[uo1]) continue;

                // Bridge H must be a shared 2n homozygous segment (not a 1n arm or >=4n repeat),
                // and is unzipped ONLY with direct parental Trio phasing evidence (never evidence-free guessing).
                if (!trio.active) continue;
                if (unitigs[h_uid].mean_tot_depth > (float)(3.6 * est_1n_depth)) continue;
                bool h_is_2n = (unitigs[h_uid].mean_depth >= (float)(1.30 * est_1n_depth) &&
                                unitigs[h_uid].mean_depth <= (float)(3.4 * est_1n_depth));
                if (!h_is_2n) continue;

                bool ok_bridge = false;
                bool swap_out = false;
                int pi0 = trio_polarity(ui0), pi1 = trio_polarity(ui1);
                int po0 = trio_polarity(uo0), po1 = trio_polarity(uo1);
                // Strictly forbid any PAT(+1) <-> MAT(-1) switch across homozygous bridge H
                bool cis_valid   = (pi0 * po0 >= 0 && pi1 * po1 >= 0);
                bool trans_valid = (pi0 * po1 >= 0 && pi1 * po0 >= 0);
                int cis_score    = pi0 * po0 + pi1 * po1;
                int trans_score  = pi0 * po1 + pi1 * po0;
                if (cis_valid && cis_score >= 1 && (!trans_valid || cis_score > trans_score)) {
                    ok_bridge = true; swap_out = false;
                } else if (trans_valid && trans_score >= 1 && (!cis_valid || trans_score > cis_score)) {
                    ok_bridge = true; swap_out = true;
                }

                if (ok_bridge) {
                    int32_t t_o0 = swap_out ? o1 : o0;
                    int32_t t_o1 = swap_out ? o0 : o1;
                    int32_t t_ovl_o1 = swap_out ? ovl_o0 : ovl_o1;
                    bridges.push_back({h_uid, i0, i1, t_o0, t_o1, ovl_i1, t_ovl_o1});
                    touched[h_uid] = touched[ui0] = touched[ui1] = touched[uo0] = touched[uo1] = 1;
                }
            }

            for (const auto& br : bridges) {
                int32_t copy_uid = (int32_t)unitigs.size();
                Unitig cu = unitigs[br.h_uid];
                cu.id = copy_uid; cu.duplicated = true; cu.mean_depth *= 0.5f;
                unitigs[br.h_uid].duplicated = true; unitigs[br.h_uid].mean_depth *= 0.5f;
                unitigs.push_back(std::move(cu));
                u_adj.resize(unitigs.size() * 2);
                Nu = (int32_t)unitigs.size();

                int32_t H  = 2 * br.h_uid;
                int32_t H2 = 2 * copy_uid;
                remove_u_edge(br.i1, H);
                remove_u_edge(H, br.o1);
                u_adj[br.i1].push_back({H2, br.ovl_i1});
                u_adj[H2 ^ 1].push_back({br.i1 ^ 1, br.ovl_i1});
                u_adj[H2].push_back({br.o1, br.ovl_o1});
                u_adj[br.o1 ^ 1].push_back({H2 ^ 1, br.ovl_o1});
                hb_ops++;
                out.n_dip_bubbles_unzipped++;
            }
            if (hb_ops > 0) {
                changes += hb_ops;
                compact_unitig_chains();
            }
        }

        // 5d. Terminal Diploid Fork Duplication: dead-end homozygous flank H -> {o0, o1}
        if (changes == 0) {
            struct TermFork { int32_t h_ou; int32_t o1; int32_t ovl1; };
            std::vector<TermFork> tfs;
            std::vector<uint8_t> touched(Nu, 0);
            for (int32_t h_uid = 0; h_uid < Nu; ++h_uid) {
                if (!unitigs[h_uid].alive || unitigs[h_uid].is_circular || unitigs[h_uid].duplicated || touched[h_uid]) continue;
                if (unitigs[h_uid].mean_tot_depth > (float)(3.6 * est_1n_depth)) continue;
                if (unitigs[h_uid].mean_depth < (float)(1.32 * est_1n_depth)) continue;
                for (int dir = 0; dir < 2; ++dir) {
                    int32_t H = 2 * h_uid + dir;
                    if (u_adj[H ^ 1].empty() && u_adj[H].size() == 2) {
                        int32_t o0 = u_adj[H][0].to, o1 = u_adj[H][1].to;
                        int32_t uo0 = o0 >> 1, uo1 = o1 >> 1;
                        if (uo0 == h_uid || uo1 == h_uid || uo0 == uo1 || touched[uo0] || touched[uo1]) continue;
                        bool is_dip_fork = false;
                        if (trio.active) {
                            int p0 = trio_polarity(uo0), p1 = trio_polarity(uo1);
                            if (p0 * p1 < 0) is_dip_fork = true;
                        } else if (unitigs[uo0].est_bp >= med_read_bp * 2 && unitigs[uo1].est_bp >= med_read_bp * 2) {
                            is_dip_fork = true;
                        }
                        if (is_dip_fork) {
                            tfs.push_back({H, o1, u_adj[H][1].ovl_rle});
                            touched[h_uid] = touched[uo0] = touched[uo1] = 1;
                            break;
                        }
                    }
                }
            }
            for (const auto& tf : tfs) {
                int32_t h_uid = tf.h_ou >> 1;
                int dir = tf.h_ou & 1;
                int32_t copy_uid = (int32_t)unitigs.size();
                Unitig cu = unitigs[h_uid];
                cu.id = copy_uid; cu.duplicated = true; cu.mean_depth *= 0.5f;
                unitigs[h_uid].duplicated = true; unitigs[h_uid].mean_depth *= 0.5f;
                unitigs.push_back(std::move(cu));
                u_adj.resize(unitigs.size() * 2);
                Nu = (int32_t)unitigs.size();
                int32_t H2 = 2 * copy_uid + dir;
                remove_u_edge(tf.h_ou, tf.o1);
                u_adj[H2].push_back({tf.o1, tf.ovl1});
                u_adj[tf.o1 ^ 1].push_back({H2 ^ 1, tf.ovl1});
                changes++;
                out.n_dip_bubbles_unzipped++;
            }
            if (changes > 0) compact_unitig_chains();
        }

        if (changes == 0) break;
    }

    // Step 6: Parallel Streaming Sequence Spelling for ALL Alive Unitigs
    std::vector<int32_t> alive_uids;
    alive_uids.reserve(Nu);
    for (int32_t uid = 0; uid < Nu; ++uid) {
        if (unitigs[uid].alive && !unitigs[uid].onodes.empty()) alive_uids.push_back(uid);
    }

    #pragma omp parallel num_threads(n_threads)
    {
        std::string rseq;
        #pragma omp for schedule(dynamic, 16)
        for (size_t i = 0; i < alive_uids.size(); ++i) {
            int32_t uid = alive_uids[i];
            auto& U = unitigs[uid];
            U.seq.clear();
            U.seq.reserve((size_t)U.est_bp + 1024);
            for (size_t k = 0; k < U.onodes.size(); ++k) {
                int32_t nd = U.onodes[k];
                uint32_t gid = local2global[nd >> 1];
                if (nd & 1) store.decode_seq_rc(gid, rseq);
                else store.decode_seq(gid, rseq);
                if (k == 0) U.seq = rseq;
                else stitch_base_pair(U.seq, rseq, U.ovls[k - 1]);
            }
            if (U.is_circular && U.wrap_ovl > 0) trim_circular_base_seq(U.seq, U.wrap_ovl);
            if (trio.active && !U.seq.empty()) {
                auto [c1, c2] = trio.count_seq(U.seq, 4);
                U.trio_c1 = c1;
                U.trio_c2 = c2;
            }
        }
    }

    // Emit real bidirected unitig GFA records (S + L links)
    {
        std::vector<int32_t> uid2gfa(Nu, -1);
        int32_t gidx = 0;
        for (int32_t uid : alive_uids) {
            if (unitigs[uid].seq.size() < 250) continue;
            uid2gfa[uid] = ++gidx;
            out.gfa_segs.push_back({"utg" + std::to_string(gidx), unitigs[uid].seq, unitigs[uid].mean_depth});
        }
        for (int32_t uid : alive_uids) {
            if (uid2gfa[uid] < 0) continue;
            for (int dir = 0; dir < 2; ++dir) {
                int32_t ou = 2 * uid + dir;
                for (const auto& e : u_adj[ou]) {
                    int32_t duid = e.to >> 1;
                    if (uid2gfa[duid] < 0) continue;
                    if (ou <= (e.to ^ 1)) {
                        int ovl_bp = std::max(1, (int)(e.ovl_rle * 1.33));
                        out.gfa_links.push_back({
                            "utg" + std::to_string(uid2gfa[uid]), (dir == 0 ? '+' : '-'),
                            "utg" + std::to_string(uid2gfa[duid]), ((e.to & 1) == 0 ? '+' : '-'),
                            ovl_bp
                        });
                    }
                }
            }
        }
    }

    // Step 7: Final Phased Diploid Bubble-Chain Unzipping & Primary/Hap1/Hap2 Partitioning
    auto get_ou_seq = [&](int32_t ou) -> std::string {
        const auto& s = unitigs[ou >> 1].seq;
        return ((ou & 1) == 0) ? s : carina::revcomp(s);
    };

    struct DipBub {
        int32_t ou, oa, ob, ow;
        int32_t ovl_ua, ovl_ub, ovl_aw, ovl_bw;
        bool is_dip;
    };
    std::unordered_map<int32_t, DipBub> bub_from;
    std::vector<uint8_t> is_bub_sink(2 * Nu, 0);
    std::vector<uint8_t> is_bub_arm(Nu, 0);

    for (int32_t uid : alive_uids) {
        if (unitigs[uid].is_circular) continue;
        for (int dir = 0; dir < 2; ++dir) {
            int32_t ou = 2 * uid + dir;
            if (u_adj[ou].size() != 2) continue;
            int32_t e0 = u_adj[ou][0].to, ov0 = u_adj[ou][0].ovl_rle;
            int32_t e1 = u_adj[ou][1].to, ov1 = u_adj[ou][1].ovl_rle;
            int32_t u0 = e0 >> 1, u1 = e1 >> 1;
            if (u0 == u1 || u0 == uid || u1 == uid) continue;
            if (!unitigs[u0].alive || !unitigs[u1].alive) continue;

            if (u_adj[e0].size() == 1 && u_adj[e1].size() == 1 &&
                u_adj[e0 ^ 1].size() == 1 && u_adj[e1 ^ 1].size() == 1 &&
                u_adj[e0][0].to == u_adj[e1][0].to &&
                u_adj[e0 ^ 1][0].to == (ou ^ 1) && u_adj[e1 ^ 1][0].to == (ou ^ 1))
            {
                int32_t ow = u_adj[e0][0].to;
                int32_t ut = ow >> 1;
                if (ut != uid && ut != u0 && ut != u1 && u_adj[ow ^ 1].size() == 2) {
                    float da = unitigs[u0].mean_depth, db = unitigs[u1].mean_depth;
                    bool is_dip = (std::min(da, db) >= 2.5f && std::min(da, db) >= 0.25f * std::max(da, db));
                    int32_t oa = e0, ob = e1, oua = ov0, oub = ov1;
                    int32_t oaw = u_adj[e0][0].ovl_rle, obw = u_adj[e1][0].ovl_rle;
                    if (trio.active) {
                        int d0 = unitigs[u0].trio_c1 - unitigs[u0].trio_c2;
                        int d1 = unitigs[u1].trio_c1 - unitigs[u1].trio_c2;
                        if (d1 > d0) { std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw); }
                    } else if (unitigs[u1].seq.size() > unitigs[u0].seq.size() ||
                              (unitigs[u1].seq.size() == unitigs[u0].seq.size() && unitigs[u1].mean_depth > unitigs[u0].mean_depth)) {
                        std::swap(oa, ob); std::swap(oua, oub); std::swap(oaw, obw);
                    }
                    bub_from[ou] = {ou, oa, ob, ow, oua, oub, oaw, obw, is_dip};
                    is_bub_sink[ow] = 1;
                    is_bub_arm[oa >> 1] = 1;
                    is_bub_arm[ob >> 1] = 1;
                }
            }
        }
    }

    std::vector<uint8_t> used_u(Nu, 0);
    auto make_ctg = [](std::string&& s, bool circ, float depth, int dosage, int n_t) {
        carina::ContigOut c;
        c.seq = carina::canonicalize_contig(s, circ);
        c.is_circular = circ;
        c.mean_depth = depth;
        c.dosage = dosage;
        c.n_templates = n_t;
        return c;
    };

    auto walk_chain = [&](int32_t start_ou) {
        std::string h1 = get_ou_seq(start_ou);
        std::string h2 = h1;
        bool chain_dip = false, chain_circ = false;
        int32_t wovl1 = 0, wovl2 = 0;
        used_u[start_ou >> 1] = 1;
        float d1 = unitigs[start_ou >> 1].mean_depth, d2 = d1;
        int n_nodes = (int)unitigs[start_ou >> 1].onodes.size();
        int cnt = 1;
        int32_t cur = start_ou;

        while (true) {
            auto it = bub_from.find(cur);
            if (it != bub_from.end()) {
                const auto& B = it->second;
                bool closes = (B.ow == start_ou);
                if (used_u[B.oa >> 1] || used_u[B.ob >> 1] || (!closes && used_u[B.ow >> 1])) break;
                used_u[B.oa >> 1] = 1;
                used_u[B.ob >> 1] = 1;
                if (!closes) used_u[B.ow >> 1] = 1;

                if (B.is_dip) {
                    chain_dip = true;
                    stitch_base_pair(h1, get_ou_seq(B.oa), B.ovl_ua);
                    stitch_base_pair(h2, get_ou_seq(B.ob), B.ovl_ub);
                    d1 += unitigs[B.oa >> 1].mean_depth;
                    d2 += unitigs[B.ob >> 1].mean_depth;
                    n_nodes += (int)unitigs[B.oa >> 1].onodes.size();
                    out.n_dip_bubbles_unzipped++;
                    if (closes) { chain_circ = true; wovl1 = B.ovl_aw; wovl2 = B.ovl_bw; break; }
                    std::string ws = get_ou_seq(B.ow);
                    stitch_base_pair(h1, ws, B.ovl_aw);
                    stitch_base_pair(h2, ws, B.ovl_bw);
                } else {
                    std::string as = get_ou_seq(B.oa);
                    stitch_base_pair(h1, as, B.ovl_ua);
                    stitch_base_pair(h2, as, B.ovl_ua);
                    if (closes) { chain_circ = true; wovl1 = B.ovl_aw; wovl2 = B.ovl_aw; break; }
                    std::string ws = get_ou_seq(B.ow);
                    stitch_base_pair(h1, ws, B.ovl_aw);
                    stitch_base_pair(h2, ws, B.ovl_aw);
                }
                ++cnt;
                cur = B.ow;
            } else if (u_adj[cur].size() == 1) {
                int32_t nxt = u_adj[cur][0].to;
                int32_t ovl = u_adj[cur][0].ovl_rle;
                if (nxt == start_ou && u_adj[start_ou ^ 1].size() == 1) {
                    chain_circ = true; wovl1 = wovl2 = ovl; break;
                }
                if (used_u[nxt >> 1] || is_bub_arm[nxt >> 1] || u_adj[nxt ^ 1].size() != 1) break;
                used_u[nxt >> 1] = 1;
                std::string ns = get_ou_seq(nxt);
                stitch_base_pair(h1, ns, ovl);
                stitch_base_pair(h2, ns, ovl);
                cur = nxt;
            } else {
                break;
            }
        }
        if (chain_circ) {
            trim_circular_base_seq(h1, wovl1);
            if (chain_dip) trim_circular_base_seq(h2, wovl2);
        }
        if (h1.size() >= 250) {
            auto c1 = make_ctg(std::string(h1), chain_circ, d1 / cnt, chain_dip ? 1 : 2, n_nodes);
            out.primary_contigs.push_back(c1);
            out.hap1_contigs.push_back(c1);
            out.all_contigs.push_back(c1);
            if (chain_dip && h2.size() >= 250) {
                auto c2 = make_ctg(std::string(h2), chain_circ, d2 / cnt, 1, n_nodes);
                out.hap2_contigs.push_back(c2);
                out.all_contigs.push_back(c2);
            } else if (!chain_dip) {
                out.hap2_contigs.push_back(c1);
            }
        }
    };

    for (int32_t uid : alive_uids) {
        if (used_u[uid] || is_bub_arm[uid]) continue;
        for (int dir = 0; dir < 2; ++dir) {
            int32_t ou = 2 * uid + dir;
            if (bub_from.count(ou) && !is_bub_sink[ou]) { walk_chain(ou); break; }
        }
    }
    for (int32_t uid : alive_uids) {
        if (used_u[uid] || is_bub_arm[uid]) continue;
        for (int dir = 0; dir < 2; ++dir) {
            int32_t ou = 2 * uid + dir;
            if (bub_from.count(ou)) { walk_chain(ou); break; }
        }
    }

    // Pass 3: Standalone unitigs (fully phased chromosome arms & homozygous blocks!)
    std::vector<int32_t> rem_uids;
    for (int32_t uid : alive_uids) {
        if (used_u[uid]) continue;
        const auto& U = unitigs[uid];
        if (U.seq.size() < 250) continue;
        if (U.onodes.size() == 1 && U.mean_tot_depth < 2.5f) continue;
        rem_uids.push_back(uid);
    }

    if (trio.active) {
        run_unitig_ising_bp(true);
        for (int32_t uid : rem_uids) {
            auto& U = unitigs[uid];
            int c1 = U.trio_c1, c2 = U.trio_c2;
            bool depth_hom = ((c1 + c2 < 10) && (U.mean_depth >= (float)(1.30 * est_1n_depth)));
            bool is_hom = depth_hom || (c1 == c2 && std::abs(U.bp_belief) < 3.0f);
            bool is_h1 = !is_hom && (c1 > c2 || (c1 == c2 && U.bp_belief >= 3.0f));
            bool is_h2 = !is_hom && (c2 > c1 || (c1 == c2 && U.bp_belief <= -3.0f));
            auto co = make_ctg(std::string(U.seq), U.is_circular, U.mean_depth, is_hom ? 2 : 1, (int)U.onodes.size());
            out.all_contigs.push_back(co);
            if (is_h1) { out.hap1_contigs.push_back(co); out.primary_contigs.push_back(co); }
            else if (is_h2) { out.hap2_contigs.push_back(co); }
            else { out.hap1_contigs.push_back(co); out.hap2_contigs.push_back(co); out.primary_contigs.push_back(co); }
        }
    } else {
        const size_t R = rem_uids.size();
        std::sort(rem_uids.begin(), rem_uids.end(), [&](int32_t a, int32_t b) {
            if (unitigs[a].seq.size() != unitigs[b].seq.size()) return unitigs[a].seq.size() > unitigs[b].seq.size();
            return unitigs[a].seq < unitigs[b].seq;
        });

        std::vector<std::string> rle_rem(R);
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 4)
        for (size_t i = 0; i < R; ++i) {
            rle_rem[i] = carina::rle_encode(unitigs[rem_uids[i]].seq).bases;
        }
        ShardedRleIndex cidx;
        if (R >= 2) cidx.build_from_contigs(rle_rem, 23, 81, n_threads, 8);

        std::vector<uint8_t> assign(R, 0); // 0=hom(both), 1=hap1+pri, 2=hap2
        std::vector<uint8_t> decided(R, 0);
        std::vector<RleMin> mins;
        std::vector<uint32_t> hit_ids;

        for (size_t i = 0; i < R; ++i) {
            if (decided[i]) continue;
            const auto& U = unitigs[rem_uids[i]];
            bool likely_hom = (U.phased_frac < 0.12f && U.mean_depth >= (float)(1.45 * est_1n_depth));
            if (likely_hom || R < 2) {
                assign[i] = 0; decided[i] = 1;
                continue;
            }
            extract_rle_minimizers(rle_rem[i], 23, 81, mins);
            hit_ids.clear();
            for (const auto& m : mins) {
                const auto* ke = cidx.find_span(m.key);
                if (!ke) continue;
                for (uint32_t j = 0; j < ke->len; ++j) {
                    uint32_t cid = ShardedRleIndex::unpack_rid(cidx.postings[ke->beg + j]);
                    if (cid > i && !decided[cid]) hit_ids.push_back(cid);
                }
            }
            std::sort(hit_ids.begin(), hit_ids.end());
            bool found_partner = false;
            for (size_t hi = 0; hi < hit_ids.size(); ) {
                size_t hj = hi + 1;
                while (hj < hit_ids.size() && hit_ids[hj] == hit_ids[hi]) ++hj;
                uint32_t partner = hit_ids[hi];
                size_t nh = hj - hi;
                size_t est_partner_mins = std::max<size_t>(10, rle_rem[partner].size() / 42);
                if (nh >= 4 && nh * 4 >= est_partner_mins) {
                    assign[partner] = 2;
                    decided[partner] = 1;
                    found_partner = true;
                }
                hi = hj;
            }
            assign[i] = (found_partner || U.phased_frac >= 0.25f) ? 1 : 0;
            decided[i] = 1;
        }

        for (size_t i = 0; i < R; ++i) {
            const auto& U = unitigs[rem_uids[i]];
            auto co = make_ctg(std::string(U.seq), U.is_circular, U.mean_depth, assign[i] == 0 ? 2 : 1, (int)U.onodes.size());
            out.all_contigs.push_back(co);
            if (assign[i] == 1) { out.hap1_contigs.push_back(co); out.primary_contigs.push_back(co); }
            else if (assign[i] == 2) { out.hap2_contigs.push_back(co); }
            else { out.hap1_contigs.push_back(co); out.hap2_contigs.push_back(co); out.primary_contigs.push_back(co); }
        }
    }

    auto finalize_list = [](std::vector<carina::ContigOut>& vec, const std::string& pfx) {
        std::sort(vec.begin(), vec.end(), [](const carina::ContigOut& a, const carina::ContigOut& b) {
            if (a.seq.size() != b.seq.size()) return a.seq.size() > b.seq.size();
            return a.seq < b.seq;
        });
        for (size_t i = 0; i < vec.size(); ++i) {
            std::ostringstream oss;
            oss << pfx << (i + 1) << (vec[i].is_circular ? "_circ" : "_lin") << "_c" << vec[i].dosage;
            vec[i].name = oss.str();
        }
    };
    finalize_list(out.all_contigs, "ctg_");
    finalize_list(out.primary_contigs, "pri_");
    finalize_list(out.hap1_contigs, "h1_");
    finalize_list(out.hap2_contigs, "h2_");
    for (const auto& c : out.all_contigs) if (c.is_circular) out.n_circular++;

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[CARINA-EXT-SG] Assembled in " << dt << "s | non_cont=" << out.n_non_contained
              << " irred=" << out.n_irred_edges << " raw_utgs=" << out.n_raw_unitigs
              << " tips=" << out.n_tips_pruned << " err_bub=" << out.n_err_bubbles_popped
              << " dip_bub=" << out.n_dip_bubbles_unzipped
              << " | all=" << out.all_contigs.size()
              << " pri=" << out.primary_contigs.size()
              << " h1=" << out.hap1_contigs.size()
              << " h2=" << out.hap2_contigs.size()
              << " circ=" << out.n_circular << "\n";
    return out;
}

// =============================================================================
// 3. Chunked Strand-Concordant Contig Polishing (Run-Length Histogram Median)
// =============================================================================
static inline uint64_t ext_polish_contigs_stream(
    std::vector<carina::ContigOut>& contigs,
    const PackedReadStore& raw_store,
    int n_threads,
    double emp_eps_rle = 0.005,
    const std::vector<uint8_t>* contig_hap = nullptr
) {
    if (contigs.empty() || raw_store.empty()) return 0;
    auto t0 = std::chrono::steady_clock::now();
    const int C = (int)contigs.size();

    std::vector<carina::RLESeq> c_rle(C);
    std::vector<std::string> c_rle_bases(C);
    uint64_t tot_c_rle = 0;
    #pragma omp parallel for num_threads(n_threads) reduction(+:tot_c_rle) schedule(dynamic, 4)
    for (int cid = 0; cid < C; ++cid) {
        c_rle[cid] = carina::rle_encode(contigs[cid].seq);
        c_rle_bases[cid] = c_rle[cid].bases;
        tot_c_rle += c_rle[cid].bases.size();
    }

    RleSeedParams sp = calibrate_rle_seed(tot_c_rle * 20ULL, emp_eps_rle);
    ShardedRleIndex cidx;
    cidx.build_from_contigs(c_rle_bases, sp.K, sp.W, n_threads, 64);

    const uint64_t CHUNK_MAX_RLE = 450000000ULL;
    uint64_t total_bases_changed = 0, pol_ins_bp = 0, pol_del_bp = 0, pol_sub_bp = 0, pol_hp_bp = 0;

    int c_start = 0;
    while (c_start < C) {
        int c_end = c_start;
        uint64_t chunk_rle = 0;
        while (c_end < C && (c_end == c_start || chunk_rle + c_rle[c_end].bases.size() <= CHUNK_MAX_RLE)) {
            chunk_rle += c_rle[c_end].bases.size();
            ++c_end;
        }
        int Nc = c_end - c_start;
        std::vector<uint64_t> c_off(Nc + 1, 0);
        for (int i = 0; i < Nc; ++i) c_off[i + 1] = c_off[i] + c_rle[c_start + i].bases.size();

        struct ColVote {
            uint16_t bp[4], bn[4];
            uint16_t del_p, del_n;
            uint16_t rhp[12], rhn[12];
            uint16_t long_cnt;
            uint32_t long_sum;
        };
        constexpr uint32_t W_UNIT = 16u;
        std::vector<ColVote> votes(chunk_rle);
        std::memset(votes.data(), 0, votes.size() * sizeof(ColVote));

        struct InsObs {
            uint64_t pos_key;
            uint8_t len;
            uint8_t b[4];
            uint8_t pneg;
            uint8_t wq;
            uint8_t _pad;
            uint16_t r[4];
        };
        struct LongRunObs {
            uint64_t pos_key;
            uint16_t rl;
            uint8_t pneg;
            uint8_t wq;
        };
        std::vector<std::vector<InsObs>> tl_ins((size_t)n_threads);
        std::vector<std::vector<LongRunObs>> tl_lrun((size_t)n_threads);

        const uint32_t N = (uint32_t)raw_store.size();
        #pragma omp parallel num_threads(n_threads)
        {
            const int tid = omp_get_thread_num();
            carina::RLESeq R_fwd, R_rc;
            std::vector<RleMin> mins;
            struct CHit { uint32_t cid; uint8_t rc; int32_t diag; int32_t cp; int32_t rp; };
            std::vector<CHit> chits;
            struct CCand { int nh; uint32_t cid; uint8_t rc; size_t beg, end; };
            std::vector<CCand> ccands;
            std::vector<std::pair<int32_t, int32_t>> anc;
            AlnScratch sc;

            #pragma omp for schedule(dynamic, 64)
            for (uint32_t rid = 0; rid < N; ++rid) {
                if (raw_store.meta[rid].rle_len < 200) continue;
                raw_store.decode_rle(rid, R_fwd);
                int Lr = (int)R_fwd.bases.size();
                extract_rle_minimizers(R_fwd.bases, sp.K, sp.W, mins);
                if (mins.empty()) continue;

                chits.clear();
                for (const auto& m : mins) {
                    const auto* ke = cidx.find_span(m.key);
                    if (!ke) continue;
                    for (uint32_t j = 0; j < ke->len; ++j) {
                        uint64_t val = cidx.postings[ke->beg + j];
                        uint32_t cid = ShardedRleIndex::unpack_rid(val);
                        uint8_t cori = ShardedRleIndex::unpack_ori(val);
                        uint8_t rc = (m.ori != cori) ? 1u : 0u;
                        int32_t cp = (int32_t)ShardedRleIndex::unpack_pos(val);
                        int32_t rp = rc ? (Lr - (int32_t)m.pos - sp.K) : (int32_t)m.pos;
                        chits.push_back({cid, rc, cp - rp, cp, rp});
                    }
                }
                if (chits.empty()) continue;
                std::sort(chits.begin(), chits.end(), [](const CHit& a, const CHit& b) {
                    if (a.cid != b.cid) return a.cid < b.cid;
                    if (a.rc != b.rc) return a.rc < b.rc;
                    if (a.diag != b.diag) return a.diag < b.diag;
                    return a.cp < b.cp;
                });

                ccands.clear();
                int32_t max_dg = std::max<int32_t>(1500, (int32_t)(0.12 * Lr));
                for (size_t i = 0; i < chits.size(); ) {
                    size_t j = i + 1;
                    while (j < chits.size() && chits[j].cid == chits[i].cid && chits[j].rc == chits[i].rc &&
                           chits[j].diag - chits[j - 1].diag <= max_dg) ++j;
                    if (j - i >= 4) ccands.push_back({(int)(j - i), chits[i].cid, chits[i].rc, i, j});
                    i = j;
                }
                if (ccands.empty()) continue;
                std::sort(ccands.begin(), ccands.end(), [](const CCand& a, const CCand& b) {
                    if (a.nh != b.nh) return a.nh > b.nh;
                    if (a.cid != b.cid) return a.cid < b.cid;
                    return a.rc < b.rc;
                });

                size_t top_k = std::min<size_t>(4, ccands.size());
                bool touches_chunk = false;
                for (size_t k = 0; k < top_k; ++k) {
                    if ((int)ccands[k].cid >= c_start && (int)ccands[k].cid < c_end) { touches_chunk = true; break; }
                }
                if (!touches_chunk) continue;

                struct ScoredAln { double ll; int32_t n_match; int k; FastAln aln; };
                std::vector<ScoredAln> salns;
                salns.reserve(top_k);
                bool rc_decoded = false;
                int32_t max_match = 0;
                const uint8_t r_thap = raw_store.meta[rid].trio_hap;

                for (size_t k = 0; k < top_k; ++k) {
                    const auto& cc = ccands[k];
                    if (cc.rc && !rc_decoded) { raw_store.decode_rle_rc(rid, R_rc); rc_decoded = true; }
                    const auto& RR = cc.rc ? R_rc : R_fwd;
                    anc.clear();
                    for (size_t p = cc.beg; p < cc.end; ++p) anc.emplace_back(chits[p].cp, chits[p].rp);
                    FastAln aln;
                    if (!fast_align_rle_pair(c_rle[cc.cid], RR, anc, sp.K, 300, std::max(0.025, emp_eps_rle * 4.0), aln, sc)) continue;

                    double ll = -(5.0 * (double)aln.n_sub + 5.5 * (double)aln.n_indel + 1.0 * (double)aln.int_hp2);
                    if (contig_hap && r_thap != 0 && cc.cid < contig_hap->size()) {
                        uint8_t ch = (*contig_hap)[cc.cid];
                        if (ch != 0) ll += (ch == r_thap) ? 4.0 : -4.0;
                    }
                    if (aln.n_match > max_match) max_match = aln.n_match;
                    salns.push_back({ll, aln.n_match, (int)k, std::move(aln)});
                }
                if (salns.empty()) continue;

                // Single E-step continuous log-odds softmax responsibility over candidate placements
                // (eliminates the diploid n_near > 0 polishing deadlock on near-tied copies)
                double max_ll = -1e300;
                for (auto& sa : salns) {
                    sa.ll += 0.02 * (double)(sa.n_match - max_match);
                    if (sa.ll > max_ll) max_ll = sa.ll;
                }
                double sum_exp = 0.0;
                for (const auto& sa : salns) {
                    double d = sa.ll - max_ll;
                    if (d > -30.0) sum_exp += std::exp(d);
                }
                if (sum_exp <= 0.0) continue;

                auto& my_ins = tl_ins[(size_t)tid];
                auto& my_lrun = tl_lrun[(size_t)tid];

                for (const auto& sa : salns) {
                    double d = sa.ll - max_ll;
                    if (d <= -30.0) continue;
                    double resp = std::exp(d) / sum_exp;
                    uint16_t wq = (uint16_t)std::clamp((int)std::llround(resp * (double)W_UNIT), 0, (int)W_UNIT);
                    if (wq == 0) continue;
                    uint32_t win_cid = ccands[sa.k].cid;
                    if ((int)win_cid < c_start || (int)win_cid >= c_end) continue;
                    const auto& RR = ccands[sa.k].rc ? R_rc : R_fwd;
                    const bool pneg = ((ccands[sa.k].rc != 0) ^ raw_store.is_flipped(rid));
                    int Lrr = (int)RR.bases.size();
                    uint64_t base_off = c_off[(int)win_cid - c_start];
                    int Lc = (int)c_rle[win_cid].bases.size();
                    int cc_p = sa.aln.u_beg, rr_p = sa.aln.v_beg;
                    for (uint32_t cop : sa.aln.cigar) {
                        uint32_t op = cop & 3u, len = cop >> 2;
                        if (op == 0) {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (cc_p >= 0 && cc_p < Lc && rr_p >= 2 && rr_p + 2 < Lrr) {
                                    uint8_t b = carina::base2code(RR.bases[rr_p]);
                                    auto& v = votes[base_off + (uint64_t)cc_p];
                                    if (pneg) {
                                        if (__atomic_load_n(&v.bn[b], __ATOMIC_RELAXED) <= 60000u) {
                                            #pragma omp atomic
                                            v.bn[b] += wq;
                                        }
                                    } else {
                                        if (__atomic_load_n(&v.bp[b], __ATOMIC_RELAXED) <= 60000u) {
                                            #pragma omp atomic
                                            v.bp[b] += wq;
                                        }
                                    }
                                    if (RR.bases[rr_p] == c_rle[win_cid].bases[cc_p]) {
                                        uint32_t rl = (uint32_t)RR.runs[rr_p];
                                        uint32_t bin = (rl < 11u) ? rl : 11u;
                                        if (pneg) {
                                            if (__atomic_load_n(&v.rhn[bin], __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.rhn[bin] += wq;
                                            }
                                        } else {
                                            if (__atomic_load_n(&v.rhp[bin], __ATOMIC_RELAXED) <= 60000u) {
                                                #pragma omp atomic
                                                v.rhp[bin] += wq;
                                            }
                                        }
                                        if (rl >= 11u) {
                                            my_lrun.push_back({
                                                base_off + (uint64_t)cc_p,
                                                (uint16_t)std::min<uint32_t>(rl, 65000u),
                                                (uint8_t)(pneg ? 1u : 0u),
                                                (uint8_t)wq
                                            });
                                        }
                                    }
                                }
                                ++cc_p; ++rr_p;
                            }
                        } else if (op == 1) {
                            if (len >= 1 && len <= 4 && cc_p > 0 && cc_p < Lc &&
                                rr_p >= 2 && rr_p + (int)len + 2 <= Lrr) {
                                InsObs io{};
                                io.pos_key = base_off + (uint64_t)cc_p;
                                io.len = (uint8_t)len;
                                io.pneg = (uint8_t)(pneg ? 1u : 0u);
                                io.wq = (uint8_t)wq;
                                for (uint32_t k = 0; k < len; ++k) {
                                    io.b[k] = carina::base2code(RR.bases[rr_p + (int)k]);
                                    io.r[k] = RR.runs[rr_p + (int)k];
                                }
                                my_ins.push_back(io);
                            }
                            rr_p += (int)len;
                        } else {
                            for (uint32_t k = 0; k < len; ++k) {
                                if (cc_p >= 0 && cc_p < Lc) {
                                    auto& v = votes[base_off + (uint64_t)cc_p];
                                    if (pneg) {
                                        if (__atomic_load_n(&v.del_n, __ATOMIC_RELAXED) <= 60000u) {
                                            #pragma omp atomic
                                            v.del_n += wq;
                                        }
                                    } else {
                                        if (__atomic_load_n(&v.del_p, __ATOMIC_RELAXED) <= 60000u) {
                                            #pragma omp atomic
                                            v.del_p += wq;
                                        }
                                    }
                                }
                                ++cc_p;
                            }
                        }
                    }
                }
            }
        }

        // Deterministic merge & sort of sparse insertion and long-run observations
        std::vector<InsObs> all_ins;
        std::vector<LongRunObs> all_lrun;
        {
            size_t ni = 0, nl = 0;
            for (int t = 0; t < n_threads; ++t) { ni += tl_ins[(size_t)t].size(); nl += tl_lrun[(size_t)t].size(); }
            all_ins.reserve(ni);
            all_lrun.reserve(nl);
            for (int t = 0; t < n_threads; ++t) {
                all_ins.insert(all_ins.end(), tl_ins[(size_t)t].begin(), tl_ins[(size_t)t].end());
                tl_ins[(size_t)t].clear(); tl_ins[(size_t)t].shrink_to_fit();
                all_lrun.insert(all_lrun.end(), tl_lrun[(size_t)t].begin(), tl_lrun[(size_t)t].end());
                tl_lrun[(size_t)t].clear(); tl_lrun[(size_t)t].shrink_to_fit();
            }
            std::sort(all_ins.begin(), all_ins.end(), [](const InsObs& a, const InsObs& b) {
                if (a.pos_key != b.pos_key) return a.pos_key < b.pos_key;
                if (a.len != b.len) return a.len < b.len;
                for (int k = 0; k < a.len; ++k) if (a.b[k] != b.b[k]) return a.b[k] < b.b[k];
                if (a.pneg != b.pneg) return a.pneg < b.pneg;
                return a.wq < b.wq;
            });
            std::sort(all_lrun.begin(), all_lrun.end(), [](const LongRunObs& a, const LongRunObs& b) {
                if (a.pos_key != b.pos_key) return a.pos_key < b.pos_key;
                if (a.rl != b.rl) return a.rl < b.rl;
                return a.pneg < b.pneg;
            });
        }

        auto weighted_med_u16 = [](std::vector<std::pair<uint16_t, uint32_t>>& obs) -> int {
            if (obs.empty()) return 1;
            std::sort(obs.begin(), obs.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
            uint64_t tot = 0;
            for (const auto& o : obs) tot += o.second;
            uint64_t acc = 0, half = (tot + 1) / 2;
            for (const auto& o : obs) { acc += o.second; if (acc >= half) return (int)o.first; }
            return (int)obs.back().first;
        };

        #pragma omp parallel for num_threads(n_threads) reduction(+:total_bases_changed,pol_ins_bp,pol_del_bp,pol_sub_bp,pol_hp_bp) schedule(dynamic, 4)
        for (int i = 0; i < Nc; ++i) {
            int cid = c_start + i;
            const auto& CR = c_rle[cid];
            uint64_t bo = c_off[i];
            std::string pol;
            pol.reserve(contigs[cid].seq.size() + 64);
            uint64_t chg = 0;
            size_t ins_ptr = (size_t)(std::lower_bound(all_ins.begin(), all_ins.end(), bo,
                [](const InsObs& o, uint64_t key) { return o.pos_key < key; }) - all_ins.begin());
            size_t lr_ptr = (size_t)(std::lower_bound(all_lrun.begin(), all_lrun.end(), bo,
                [](const LongRunObs& o, uint64_t key) { return o.pos_key < key; }) - all_lrun.begin());
            std::vector<std::pair<uint16_t, uint32_t>> r_obs;

            for (size_t p = 0; p < CR.bases.size(); ++p) {
                const uint64_t pkey = bo + p;
                const auto& v = votes[pkey];
                uint8_t cur_b = carina::base2code(CR.bases[p]);
                uint32_t btot_p = (uint32_t)v.bp[0] + v.bp[1] + v.bp[2] + v.bp[3];
                uint32_t btot_n = (uint32_t)v.bn[0] + v.bn[1] + v.bn[2] + v.bn[3];
                uint32_t btot = btot_p + btot_n;
                uint32_t del_tot = (uint32_t)v.del_p + v.del_n;
                uint32_t tot = btot + del_tot;

                // 1. Strand-concordant consensus insertion before column p (>=60% total AND >=3 on both strands)
                while (ins_ptr < all_ins.size() && all_ins[ins_ptr].pos_key < pkey) ++ins_ptr;
                size_t ins_end = ins_ptr;
                while (ins_end < all_ins.size() && all_ins[ins_end].pos_key == pkey) ++ins_end;
                if (ins_end > ins_ptr && tot >= 8u * W_UNIT) {
                    size_t best_gb = ins_ptr, best_ge = ins_ptr;
                    uint32_t best_w = 0, best_wp = 0, best_wn = 0;
                    for (size_t gb = ins_ptr; gb < ins_end; ) {
                        size_t ge = gb + 1;
                        uint32_t wp = 0, wn = 0;
                        auto same_al = [&](const InsObs& x, const InsObs& y) {
                            if (x.len != y.len) return false;
                            for (int k = 0; k < x.len; ++k) if (x.b[k] != y.b[k]) return false;
                            return true;
                        };
                        while (ge < ins_end && same_al(all_ins[gb], all_ins[ge])) ++ge;
                        for (size_t q = gb; q < ge; ++q) {
                            if (all_ins[q].pneg) wn += all_ins[q].wq; else wp += all_ins[q].wq;
                        }
                        if (wp + wn > best_w) {
                            best_w = wp + wn; best_wp = wp; best_wn = wn; best_gb = gb; best_ge = ge;
                        }
                        gb = ge;
                    }
                    if (best_wp >= 3u * W_UNIT && best_wn >= 3u * W_UNIT && best_w * 5u >= tot * 3u) {
                        uint8_t ilen = all_ins[best_gb].len;
                        for (uint8_t k = 0; k < ilen; ++k) {
                            r_obs.clear();
                            for (size_t q = best_gb; q < best_ge; ++q) {
                                r_obs.emplace_back(std::max<uint16_t>(1, all_ins[q].r[k]), (uint32_t)all_ins[q].wq);
                            }
                            int rl_k = std::clamp(weighted_med_u16(r_obs), 1, 65000);
                            pol.append((size_t)rl_k, carina::code2base(all_ins[best_gb].b[k]));
                            chg += (uint64_t)rl_k;
                            pol_ins_bp += (uint64_t)rl_k;
                        }
                    }
                }
                ins_ptr = ins_end;

                // 2. Strict strand-concordant deletion (>=80% total AND >=3 on both strands)
                if (tot >= 8u * W_UNIT && v.del_p >= 3u * W_UNIT && v.del_n >= 3u * W_UNIT && del_tot * 5u >= tot * 4u) {
                    chg += CR.runs[p];
                    pol_del_bp += CR.runs[p];
                    continue;
                }
                // 3. Strict strand-concordant substitution
                uint8_t call_b = cur_b;
                if (btot >= 8u * W_UNIT && btot_p >= 3u * W_UNIT && btot_n >= 3u * W_UNIT) {
                    uint8_t best_a = cur_b;
                    uint32_t best_c = (uint32_t)v.bp[cur_b] + v.bn[cur_b];
                    for (uint8_t a = 0; a < 4; ++a) {
                        uint32_t ca = (uint32_t)v.bp[a] + v.bn[a];
                        if (ca > best_c) { best_c = ca; best_a = a; }
                    }
                    uint32_t cur_c = (uint32_t)v.bp[cur_b] + v.bn[cur_b];
                    if (best_a != cur_b && v.bp[best_a] >= 3u * W_UNIT && v.bn[best_a] >= 3u * W_UNIT &&
                        best_c * 5u >= 4u * btot && cur_c * 10u <= btot) {
                        call_b = best_a;
                        chg++;
                        pol_sub_bp++;
                    }
                }
                // 4. Strand-concordant homopolymer run-length median (exact median for rl >= 11)
                uint16_t call_run = CR.runs[p];
                if (call_b == cur_b) {
                    uint32_t rtp = 0, rtn = 0;
                    for (int r = 1; r <= 11; ++r) { rtp += v.rhp[r]; rtn += v.rhn[r]; }
                    if (rtp >= 3u * W_UNIT && rtn >= 3u * W_UNIT) {
                        auto hist_med = [](const uint16_t h[12], uint32_t n) -> int {
                            uint32_t acc = 0, half = (n + 1) / 2;
                            for (int r = 1; r <= 11; ++r) { acc += h[r]; if (acc >= half) return r; }
                            return 1;
                        };
                        int mp = hist_med(v.rhp, rtp);
                        int mn = hist_med(v.rhn, rtn);
                        if (mp == mn && (mp != (int)call_run || mp == 11)) {
                            int target_r = mp;
                            bool can_edit_run = true;
                            if (target_r == 11) {
                                while (lr_ptr < all_lrun.size() && all_lrun[lr_ptr].pos_key < pkey) ++lr_ptr;
                                size_t lr_end = lr_ptr;
                                uint32_t lw = 0;
                                r_obs.clear();
                                while (lr_end < all_lrun.size() && all_lrun[lr_end].pos_key == pkey) {
                                    r_obs.emplace_back(all_lrun[lr_end].rl, (uint32_t)all_lrun[lr_end].wq);
                                    lw += all_lrun[lr_end].wq;
                                    ++lr_end;
                                }
                                lr_ptr = lr_end;
                                uint32_t below11 = 0;
                                for (int r = 1; r <= 10; ++r) below11 += (uint32_t)v.rhp[r] + v.rhn[r];
                                uint64_t full_tot = (uint64_t)below11 + (uint64_t)lw;
                                if (lw >= 6u * W_UNIT && !r_obs.empty()) {
                                    std::sort(r_obs.begin(), r_obs.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
                                    uint64_t acc = below11, half = (full_tot + 1) / 2;
                                    target_r = (int)r_obs.back().first;
                                    for (const auto& o : r_obs) { acc += o.second; if (acc >= half) { target_r = (int)o.first; break; } }
                                } else {
                                    can_edit_run = false;
                                }
                            }
                            uint32_t cur_sup = 0;
                            if (call_run < 11u) {
                                cur_sup = (uint32_t)v.rhp[call_run] + v.rhn[call_run];
                            } else if (target_r >= 11) {
                                for (const auto& o : r_obs) if (o.first == call_run) cur_sup += o.second;
                            } else {
                                cur_sup = (uint32_t)v.rhp[11] + v.rhn[11];
                            }
                            if (can_edit_run && target_r >= 1 && target_r != (int)call_run &&
                                cur_sup * 4u < (rtp + rtn)) {
                                uint64_t dhp = (uint64_t)std::abs(target_r - (int)call_run);
                                chg += dhp;
                                pol_hp_bp += dhp;
                                call_run = (uint16_t)target_r;
                            }
                        }
                    }
                }
                pol.append(call_run, carina::code2base(call_b));
            }
            if (chg > 0 && !pol.empty()) {
                contigs[cid].seq = carina::canonicalize_contig(pol, contigs[cid].is_circular);
                total_bases_changed += chg;
            }
        }
        c_start = c_end;
    }

    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[CARINA-EXT-POL] Chunked strand-concordant polish in " << dt << "s | bases_changed=" << total_bases_changed << " (ins=" << pol_ins_bp << " del=" << pol_del_bp << " sub=" << pol_sub_bp << " hp=" << pol_hp_bp << ")\n";
    return total_bases_changed;
}

// =============================================================================
// 4. Write FASTA & Real Bidirected GFA v1.0 Helpers
// =============================================================================
static inline bool write_fasta_contigs(const std::string& path, const std::vector<carina::ContigOut>& contigs) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    for (const auto& c : contigs) {
        ofs << ">" << c.name << " len=" << c.seq.size()
            << " circ=" << (c.is_circular ? 1 : 0)
            << " dosage=" << c.dosage
            << " depth=" << std::fixed << std::setprecision(1) << c.mean_depth << "\n";
        const size_t W = 80;
        for (size_t p = 0; p < c.seq.size(); p += W) {
            ofs.write(c.seq.data() + p, (std::streamsize)std::min(W, c.seq.size() - p));
            ofs << "\n";
        }
    }
    ofs.flush();
    return ofs.good();
}

static inline bool write_ext_gfa1(const std::string& path, const ExtAssemblyOut& asm_out) {
    std::ofstream ofs(path);
    if (!ofs.is_open()) return false;
    ofs << "H\tVN:Z:1.0\n";
    for (const auto& s : asm_out.gfa_segs) {
        ofs << "S\t" << s.name << "\t" << s.seq << "\tLN:i:" << s.seq.size()
            << "\tRD:i:" << (int)std::llround(s.depth) << "\n";
    }
    for (const auto& l : asm_out.gfa_links) {
        ofs << "L\t" << l.from << "\t" << l.f_ori << "\t" << l.to << "\t" << l.t_ori
            << "\t" << l.ovl_bp << "M\n";
    }
    ofs.flush();
    return ofs.good();
}

} // namespace carina_ext

