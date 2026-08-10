// ============================================================================
// Experiment 58 -- version B in simulation: the schedule, not the silicon
// ============================================================================
// Experiment 57 froze version A: one sequential engine, proven bit-for-bit
// equal to clockRunInt. Version B (research queue item Q-J) wants many node
// engines in parallel -- and parallel update is NOT the same algorithm as the
// sequential sweep. A node updated simultaneously with its neighbor sees the
// neighbor's OLD state; the sequential sweep sees the new one. Before any RTL
// is written, three questions are answerable in simulation, on the same
// integer cell the RTL implements:
//
//  1. SCHEDULE (--schedulers). Four update schedules, identical frozen cell
//     (CELL_SPEC.md: q = 8, cbits = 4, midpoint acceptance ROM, +-1 proposals,
//     strict index readout), on the exp-45 cascade instance:
//       seq-shared   the reference: one RNG stream, node order 0..n-1
//                    (= clockRunInt = version A, anchored bit-for-bit below)
//       seq-pernode  same order, one RNG stream PER NODE -- every hardware
//                    lane owns its stream, so this isolates the RNG
//                    partitioning from the ordering
//       chromatic    color the graph (exact at the clique bound where the
//                    DSatur backtracking proves it; greedy fallback); update
//                    color classes in fixed order, all nodes of a class
//                    simultaneously. Nodes of one class are mutually
//                    non-adjacent, so the simultaneous class update equals a
//                    sequential update in color-major order: a valid
//                    Metropolis chain of the same family. This is the
//                    schedule that PRESERVES the dynamics.
//       synchronous  all n nodes at once from a double-buffered old state:
//                    the maximum-parallelism fabric, and a genuinely
//                    different dynamics. Whether it still solves is the
//                    measured question, not an assumption.
//     Measured per the standard's rule 1: P_solve at a ladder of schedule
//     lengths, failures visible, and derived TTS(p) -- schedule length times
//     expected restarts ln(1-p)/ln(1-P), minimized over the ladder, with the
//     Wilson 95% band carried along.
//
//  2. CEILING (--ceiling). The parallelism a landscape ALLOWS is a graph
//     property, not a silicon property: under a chromatic schedule the fabric
//     needs sum_k ceil(|class_k|/P) node-update slots per sweep at P lanes,
//     against n for the sequential engine. For the cascade family the clique
//     number is 8 (complete-8 clusters), so no proper coloring beats 8
//     classes and the chromatic per-sweep ceiling is n/8 = 8x, NOT n x.
//     Dense cluster interiors are parallelism-poor; only the synchronous
//     schedule can pass 8x, and only if it still solves.
//
//  3. PREDICTION. A_hw(P) = (node-update slots per solve, sequential) /
//     (lane slots per solve, scheduled at P lanes), both at equal success
//     probability. This number assumes version B keeps version A's
//     per-update datapath cost, so it is an architectural ceiling for the
//     FPGA measurement, not a claim about any chip.
//
// Fairness: every schedule performs exactly n node updates per sweep with the
// identical datapath (same table, same ROM, same proposal rule), so equal
// sweeps is equal work (standard rule 3). The target -- every cluster of the
// planted cascade majority-down -- is set by the instance, not by a method
// (rule 2). The restart policy of the TTS estimate is the same formula for
// every schedule (rule 4). One generator, one PRNG family, one energy, one
// binary (rule 5).
//
// Build:  g++ -O3 -std=c++17 -o nspc_fabric nspc_parallel_fabric.cpp
//         (MSVC-header toolchains need -D_USE_MATH_DEFINES for M_PI)
// Verify: ./nspc_fabric --self-check
// Run:    ./nspc_fabric --ceiling   and   ./nspc_fabric --schedulers --seeds 200
// ============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace nspc {

struct Rng {
    unsigned long long state;
    explicit Rng(unsigned long long seed) : state(seed ? seed : 0x9E3779B97F4A7C15ull) {}
    unsigned long long next() {
        state ^= state >> 12; state ^= state << 25; state ^= state >> 27;
        return state * 2685821657736338717ull;
    }
    double uniform() { return (double)(next() >> 11) * (1.0 / 9007199254740992.0); }
    int below(int bound) { return (int)(uniform() * bound) % bound; }
};

// Per-node stream seeding: the splitmix64 sequencer. Streams within a run are
// distinct by construction; across the seed range used here (hundreds), state
// collisions would need seed_a + k1*gamma = seed_b + k2*gamma with |k| <= n,
// which forces seed_a = seed_b. This is the seeding contract version B's RTL
// inherits: lane v of run `seed` starts from the (v+1)-th splitmix64 output.
static unsigned long long splitmix64(unsigned long long& s) {
    unsigned long long z = (s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

struct Graph {
    int n = 0;
    std::vector<int> eu, ev, ej;
    std::vector<double> field;
    std::vector<int> row, adj_v, adj_j;
    int edges() const { return (int)eu.size(); }
    void addEdge(int a, int b, int j) { eu.push_back(a); ev.push_back(b); ej.push_back(j); }
    void buildCsr() {
        field.resize((size_t)n, 0.0);
        std::vector<int> deg((size_t)n, 0);
        for (int e = 0; e < edges(); ++e) { ++deg[eu[e]]; ++deg[ev[e]]; }
        row.assign((size_t)n + 1, 0);
        for (int v = 0; v < n; ++v) row[v + 1] = row[v] + deg[v];
        adj_v.assign((size_t)row[n], 0);
        adj_j.assign((size_t)row[n], 0);
        std::vector<int> cur(row.begin(), row.end() - 1);
        for (int e = 0; e < edges(); ++e) {
            adj_v[cur[eu[e]]] = ev[e]; adj_j[cur[eu[e]]++] = ej[e];
            adj_v[cur[ev[e]]] = eu[e]; adj_j[cur[ev[e]]++] = ej[e];
        }
    }
};

// ------------------------------------------------- topologies and landscapes
// (as in nspc_multicluster.cpp; duplicated so each binary stands alone)

static void internalEdges(const std::string& topo, int k, Rng& rng,
                          std::vector<std::pair<int, int>>& out) {
    out.clear();
    if (topo == "complete") {
        for (int a = 0; a < k; ++a)
            for (int b = a + 1; b < k; ++b) out.push_back({a, b});
    } else if (topo == "ring") {
        for (int a = 0; a < k; ++a) out.push_back({a, (a + 1) % k});
    } else if (topo == "dumbbell") {
        const int half = k / 2;
        for (int a = 0; a < half; ++a)
            for (int b = a + 1; b < half; ++b) out.push_back({a, b});
        for (int a = half; a < k; ++a)
            for (int b = a + 1; b < k; ++b) out.push_back({a, b});
        out.push_back({0, half});
    } else if (topo == "grid") {
        const int side = (int)std::lround(std::sqrt((double)k));
        for (int r = 0; r < side; ++r)
            for (int c = 0; c < side; ++c) {
                if (c + 1 < side) out.push_back({r * side + c, r * side + c + 1});
                if (r + 1 < side) out.push_back({r * side + c, (r + 1) * side + c});
            }
    } else {  // regular4
        for (int attempt = 0; attempt < 2000; ++attempt) {
            out.clear();
            std::vector<int> stubs;
            for (int v = 0; v < k; ++v) for (int d = 0; d < 4; ++d) stubs.push_back(v);
            for (int i = (int)stubs.size() - 1; i > 0; --i)
                std::swap(stubs[i], stubs[rng.below(i + 1)]);
            bool ok = true;
            std::vector<std::vector<int>> seen((size_t)k);
            for (size_t i = 0; i + 1 < stubs.size() && ok; i += 2) {
                int a = stubs[i], b = stubs[i + 1];
                if (a == b) { ok = false; break; }
                if (a > b) std::swap(a, b);
                for (int w : seen[a]) if (w == b) { ok = false; break; }
                if (ok) { seen[a].push_back(b); out.push_back({a, b}); }
            }
            if (!ok) continue;
            std::vector<int> mark((size_t)k, 0), queue{0};
            mark[0] = 1;
            for (size_t head = 0; head < queue.size(); ++head)
                for (auto& e : out) {
                    int other = -1;
                    if (e.first == queue[head]) other = e.second;
                    if (e.second == queue[head]) other = e.first;
                    if (other >= 0 && !mark[other]) { mark[other] = 1; queue.push_back(other); }
                }
            if ((int)queue.size() == k) return;
        }
        std::fprintf(stderr, "regular4 generation failed\n"); std::exit(2);
    }
}

struct Landscape {
    Graph g;
    std::vector<int> cluster_of;
    std::vector<std::vector<int>> members;
    std::vector<std::string> topo;
};

static Landscape makeCascadeLandscape(unsigned long long seed) {
    Landscape L;
    Rng rng(seed);
    const int m = 8, k = 8;
    std::vector<std::pair<int, int>> edges;
    for (int c = 0; c < m; ++c) {
        L.topo.push_back("complete");
        internalEdges("complete", k, rng, edges);
        L.members.push_back({});
        for (int v = 0; v < k; ++v) {
            L.cluster_of.push_back(c);
            L.members[c].push_back(c * k + v);
        }
        L.g.n += k;
        for (auto& e : edges) L.g.addEdge(c * k + e.first, c * k + e.second, -1);
    }
    for (int c = 0; c + 1 < m; ++c)
        for (int e = 0; e < 2; ++e)
            L.g.addEdge(L.members[c][rng.below(k)], L.members[c + 1][rng.below(k)], -1);
    L.g.buildCsr();
    for (int v : L.members[0]) L.g.field[v] = 3.0;
    return L;
}

static Landscape makePredictLandscape(unsigned long long seed) {
    Landscape L;
    Rng rng(seed);
    const char* topos[10] = {"complete", "regular4", "ring", "grid", "dumbbell",
                             "complete", "regular4", "ring", "grid", "dumbbell"};
    const int sizes[10] = {8, 16, 16, 16, 16, 8, 16, 16, 16, 16};
    int at = 0;
    std::vector<std::pair<int, int>> edges;
    for (int c = 0; c < 10; ++c) {
        const int k = sizes[c];
        L.topo.push_back(topos[c]);
        internalEdges(topos[c], k, rng, edges);
        L.members.push_back({});
        for (int v = 0; v < k; ++v) {
            L.cluster_of.push_back(c);
            L.members[c].push_back(at + v);
        }
        L.g.n += k;
        for (auto& e : edges) L.g.addEdge(at + e.first, at + e.second, -1);
        at += k;
    }
    for (int c = 0; c < 10; ++c) {
        const int d = (c + 1) % 10;
        for (int e = 0; e < 2; ++e)
            L.g.addEdge(L.members[c][rng.below((int)L.members[c].size())],
                        L.members[d][rng.below((int)L.members[d].size())], 1);
    }
    L.g.buildCsr();
    return L;
}

static Landscape makeEscapePair(unsigned long long seed) {
    Landscape L;
    Rng rng(seed);
    const int k = 8;
    std::vector<std::pair<int, int>> edges;
    for (int c = 0; c < 2; ++c) {
        L.topo.push_back("complete");
        internalEdges("complete", k, rng, edges);
        L.members.push_back({});
        for (int v = 0; v < k; ++v) {
            L.cluster_of.push_back(c);
            L.members[c].push_back(c * k + v);
        }
        L.g.n += k;
        for (auto& e : edges) L.g.addEdge(c * k + e.first, c * k + e.second, -1);
    }
    for (int e = 0; e < 2; ++e)
        L.g.addEdge(rng.below(k), k + rng.below(k), 1);
    L.g.buildCsr();
    return L;
}

// ------------------------------------------------------------ the frozen cell
// CELL_SPEC.md exactly: the same constants clockRunInt and the RTL use.

struct Cell {
    static constexpr int q = 8, cbits = 4, TLEV = 32;
    static constexpr double t_hot = 1.6, t_cold = 0.005;
    int C = 0, dmax = 0;
    std::vector<int> ctab, hint;
    std::vector<unsigned short> rom;

    void build(const Graph& g) {
        C = (1 << (cbits - 1)) - 1;
        ctab.assign((size_t)q, 0);
        for (int j = 0; j < q; ++j)
            ctab[j] = (int)std::lround(C * std::cos(2.0 * M_PI * j / q));
        hint.assign((size_t)g.n, 0);
        int hmax = 0;
        for (int v = 0; v < g.n; ++v) {
            hint[v] = (int)std::lround(g.field[v]);
            hmax = std::max(hmax, std::abs(hint[v]));
        }
        int deg_max = 0;
        for (int v = 0; v < g.n; ++v) deg_max = std::max(deg_max, g.row[v + 1] - g.row[v]);
        dmax = 2 * C * (deg_max + hmax);
        rom.assign((size_t)TLEV * (dmax + 1), 0);
        for (int t = 0; t < TLEV; ++t) {
            const double frac = ((double)t + 0.5) / TLEV;   // plateau midpoint
            const double temp = t_hot * std::pow(t_cold / t_hot, frac);
            for (int d = 0; d <= dmax; ++d) {
                const double a = std::exp(-((double)d / C) / temp) * 65536.0;
                rom[(size_t)t * (dmax + 1) + d] =
                    (unsigned short)std::min(65535.0, std::max(0.0, a));
            }
        }
    }
    const unsigned short* romRow(int sweep, int sweeps) const {
        const int t_idx = std::min(TLEV - 1,
            (int)((long long)sweep * TLEV / std::max(1, sweeps)));
        return &rom[(size_t)t_idx * (dmax + 1)];
    }
    int localE(const Graph& g, const std::vector<int>& c, int v, int cv) const {
        int e = 0;
        for (int k = g.row[v]; k < g.row[v + 1]; ++k) {
            int d = cv - c[g.adj_v[k]]; d %= q; if (d < 0) d += q;
            e += g.adj_j[k] * ctab[d];
        }
        int d = cv % q; if (d < 0) d += q;
        return e + hint[v] * ctab[d];
    }
    // integer energy from the edge list: each edge once, each field once
    long long energy(const Graph& g, const std::vector<int>& c) const {
        long long e = 0;
        for (int k = 0; k < g.edges(); ++k) {
            int d = c[g.eu[k]] - c[g.ev[k]]; d %= q; if (d < 0) d += q;
            e += (long long)g.ej[k] * ctab[d];
        }
        for (int v = 0; v < g.n; ++v) {
            int d = c[v] % q; if (d < 0) d += q;
            e += (long long)hint[v] * ctab[d];
        }
        return e;
    }
};

// The exp-53 reference, copied verbatim (modulo the Landscape type) so the
// scheduled framework below has an in-binary bit-for-bit anchor. If the two
// ever disagree, the framework is wrong, not this function.
static void clockRunIntRef(const Landscape& L, int sweeps, unsigned long long seed,
                           std::vector<int>& c_out) {
    const Graph& g = L.g;
    Rng rng(seed);
    Cell cell;
    cell.build(g);
    const int q = Cell::q;
    std::vector<int> c((size_t)g.n);
    for (int v = 0; v < g.n; ++v) c[v] = rng.below(q);
    for (int sweep = 0; sweep < sweeps; ++sweep) {
        const unsigned short* row = cell.romRow(sweep, sweeps);
        for (int v = 0; v < g.n; ++v) {
            const int stepdir = (q == 2) ? 1 : (rng.uniform() < 0.5 ? 1 : q - 1);
            const int prop = (c[v] + stepdir) % q;
            const int delta = cell.localE(g, c, v, prop) - cell.localE(g, c, v, c[v]);
            if (delta <= 0 || (unsigned short)(rng.next() >> 48) < row[std::min(delta, cell.dmax)])
                c[v] = prop;
        }
    }
    c_out = c;
}

// --------------------------------------------------------------- schedules

enum class Sched { SeqShared, SeqPerNode, Chromatic, Synchronous };
static const char* schedName(Sched s) {
    switch (s) {
        case Sched::SeqShared:   return "seq-shared";
        case Sched::SeqPerNode:  return "seq-pernode";
        case Sched::Chromatic:   return "chromatic";
        default:                 return "synchronous";
    }
}

// Greedy coloring in node-index order, first free color. Deterministic.
static std::vector<int> greedyColor(const Graph& g, int& ncolors) {
    std::vector<int> color((size_t)g.n, -1);
    std::vector<char> used;
    ncolors = 0;
    for (int v = 0; v < g.n; ++v) {
        used.assign((size_t)ncolors + 1, 0);
        for (int k = g.row[v]; k < g.row[v + 1]; ++k) {
            const int cu = color[g.adj_v[k]];
            if (cu >= 0) used[(size_t)cu] = 1;
        }
        int c = 0;
        while (used[(size_t)c]) ++c;
        color[v] = c;
        ncolors = std::max(ncolors, c + 1);
    }
    return color;
}

// Exact k-coloring: DSatur-ordered backtracking (max saturation, tie-break
// max degree then index), deterministic, budgeted. Colors fit in a 32-bit
// mask, which the k <= 30 guard in fabricColor ensures.
static bool kColorRec(const Graph& g, int k, std::vector<int>& color, long long& budget) {
    if (--budget < 0) return false;
    int best = -1, bsat = -1, bdeg = -1;
    for (int v = 0; v < g.n; ++v) {
        if (color[v] >= 0) continue;
        unsigned mask = 0;
        for (int e = g.row[v]; e < g.row[v + 1]; ++e) {
            const int cu = color[g.adj_v[e]];
            if (cu >= 0) mask |= 1u << cu;
        }
        int sat = 0;
        for (unsigned m = mask; m; m &= m - 1) ++sat;
        const int deg = g.row[v + 1] - g.row[v];
        if (sat > bsat || (sat == bsat && deg > bdeg)) { best = v; bsat = sat; bdeg = deg; }
    }
    if (best < 0) return true;
    unsigned mask = 0;
    for (int e = g.row[best]; e < g.row[best + 1]; ++e) {
        const int cu = color[g.adj_v[e]];
        if (cu >= 0) mask |= 1u << cu;
    }
    for (int c = 0; c < k; ++c) {
        if (mask & (1u << c)) continue;
        color[best] = c;
        if (kColorRec(g, k, color, budget)) return true;
        color[best] = -1;
        if (budget < 0) return false;
    }
    return false;
}

// The fabric coloring: greedy first, then push down to the clique lower
// bound by exact search. Greedy alone leaves an artifact class on the
// cascade (nine classes against chromatic number eight, found in review);
// the RTL bakes these classes, so the harness must hand it the GRAPH's
// parallelism, not the heuristic's. Budget exhaustion keeps the last
// coloring that succeeded -- conservative, never wrong.
static std::vector<int> fabricColor(const Graph& g, int& ncolors) {
    std::vector<int> color = greedyColor(g, ncolors);
    int clique = 1;                  // greedy clique grown in each neighborhood
    for (int v = 0; v < g.n; ++v) {
        std::vector<int> cl{v};
        for (int e = g.row[v]; e < g.row[v + 1]; ++e) {
            const int u = g.adj_v[e];
            bool in_cl = false;
            for (int w : cl) if (w == u) { in_cl = true; break; }
            if (in_cl) continue;     // duplicate CSR entries are possible
            bool all = true;
            for (int w : cl) {
                bool adj = false;
                for (int e2 = g.row[u]; e2 < g.row[u + 1]; ++e2)
                    if (g.adj_v[e2] == w) { adj = true; break; }
                if (!adj) { all = false; break; }
            }
            if (all) cl.push_back(u);
        }
        clique = std::max(clique, (int)cl.size());
    }
    for (int k = ncolors - 1; k >= clique && k <= 30; --k) {
        std::vector<int> attempt((size_t)g.n, -1);
        long long budget = 50000000;
        if (!kColorRec(g, k, attempt, budget)) break;
        color = attempt;
        ncolors = k;
    }
    return color;
}

// One run under a schedule. Every schedule performs exactly n node updates
// per sweep with the identical Cell datapath; only the ORDER (and for the
// synchronous schedule, the read state) differs. reverse_inclass exists only
// for the self-check: a simultaneous class update must not depend on the
// order the simulator happens to serialize it in.
// --------------------------------------------------------- randomness ablation
// The fabric spends 87.5% of every class step serialized through one 64x64
// multiplier, and that multiply exists ONLY to scramble the xorshift output.
// So the question is not "is randomness necessary" but "how much of it, and
// how expensive must its generator be". Three separable axes, each measured:
//
//   Gen   where the bits come from.  Star  = xorshift64* (state * 2^64-odd
//         constant, the reference; needs a 64x64 multiplier).  Plain =
//         xorshift64 with NO output multiply -- pure shifts and XORs, about
//         130 LEs and zero multipliers per lane.  Lfsr32 = a 32-bit xorshift,
//         cheaper again.
//   Acc   Metropolis draws and compares against the acceptance ROM. Threshold
//         replaces the draw with a CONSTANT r: accept iff ROM[dE] > r*65536,
//         i.e. iff dE is below a temperature-dependent cutoff. That is
//         Dueck and Scheuer's Threshold Accepting (1990), a known and often
//         SA-competitive family -- not a novelty, and prior art if it wins.
//         In hardware it also deletes the 5,408-word ROM: the cutoff is one
//         number per plateau.
//   Step  the +-1 proposal direction. Random draws a bit; Alternate is the
//         deterministic parity rule (sweep + v).
//
// Each draw removed is a request removed from the shared multiplier's queue,
// which is why this ablation is a hardware experiment and not only a solver
// one. What it cannot do is prove the mechanism survives: that is a
// measurement, and TTS in sweeps is the thing that must not degrade.
//   Seed  how the per-lane streams are started. Splitmix is the reference's
//         splitmix64 sequencer -- and it needs TWO 64x64 multiplies per lane,
//         so a fabric that drops the multiplier for its generator cannot keep
//         it for its seeding. Xor64 walks a 64-bit xorshift once per lane
//         instead: multiply-free, and 64 cycles per restart against the
//         reference path's 1,089.
enum class Gen  { Star, Plain, Lfsr32 };
enum class Acc  { Metropolis, Threshold };
enum class Step { Random, Alternate };
enum class SeedM { Splitmix, Xor64 };

struct Variant {
    Gen   gen  = Gen::Star;
    Acc   acc  = Acc::Metropolis;
    Step  step = Step::Random;
    unsigned thr = 32768;              // r = 0.5 in 1/65536 units
    SeedM seedm = SeedM::Splitmix;
    const char* name = "baseline";
};

// One generator behind one interface, so the schedule code is identical for
// every variant and only the bit source changes.
struct VarRng {
    unsigned long long s64;
    unsigned int       s32;
    Gen gen;
    VarRng(unsigned long long seed, Gen g)
        : s64(seed ? seed : 0x9E3779B97F4A7C15ull),
          s32((unsigned int)(seed ^ (seed >> 32)) ? (unsigned int)(seed ^ (seed >> 32))
                                                  : 0x9E3779B9u),
          gen(g) {}
    unsigned long long next() {
        if (gen == Gen::Lfsr32) {
            s32 ^= s32 << 13; s32 ^= s32 >> 17; s32 ^= s32 << 5;
            return (unsigned long long)s32 << 32;   // top 32 bits carry the value
        }
        s64 ^= s64 >> 12; s64 ^= s64 << 25; s64 ^= s64 >> 27;
        return (gen == Gen::Star) ? s64 * 2685821657736338717ull : s64;
    }
    int    below8()  { return (int)(next() >> 61); }        // = below(8) for q = 8
    bool   coin()    { return (next() >> 63) == 0ull; }     // = uniform() < 0.5
    unsigned draw16(){ return (unsigned)((next() >> 48) & 0xFFFFu); }
};
static_assert(Cell::q == 8, "below8/coin/draw16 are the q = 8 forms of the reference Rng");

// Draws actually consumed, counted rather than assumed: a variant's hardware
// value is the requests it removes from the shared multiplier's queue, and
// the acceptance draw is conditional on Delta-E > 0, which is a property of
// the trajectory and not of the configuration.
static long long g_draws_step = 0, g_draws_acc = 0, g_updates = 0;

static void runScheduled(const Landscape& L, const Cell& cell, Sched sched,
                         int sweeps, unsigned long long seed,
                         const std::vector<int>& color,
                         const std::vector<std::vector<int>>& classes,
                         std::vector<int>& c_out, bool reverse_inclass = false,
                         int cp_at = -1, std::vector<int>* cp_out = nullptr,
                         Variant var = Variant()) {
    (void)color;
    const Graph& g = L.g;
    const int q = Cell::q;
    std::vector<int> c((size_t)g.n);

    if (sched == Sched::SeqShared) {
        Rng rng(seed);
        for (int v = 0; v < g.n; ++v) c[v] = rng.below(q);
        for (int sweep = 0; sweep < sweeps; ++sweep) {
            const unsigned short* row = cell.romRow(sweep, sweeps);
            for (int v = 0; v < g.n; ++v) {
                const int stepdir = (q == 2) ? 1 : (rng.uniform() < 0.5 ? 1 : q - 1);
                const int prop = (c[v] + stepdir) % q;
                const int delta = cell.localE(g, c, v, prop) - cell.localE(g, c, v, c[v]);
                if (delta <= 0 ||
                    (unsigned short)(rng.next() >> 48) < row[std::min(delta, cell.dmax)])
                    c[v] = prop;
            }
        }
        c_out = c;
        return;
    }

    // per-node streams: lane v starts from the (v+1)-th splitmix64 output
    unsigned long long sm = seed ? seed : 0x9E3779B97F4A7C15ull;
    std::vector<VarRng> rngs((size_t)g.n, VarRng(1ull, var.gen));
    if (var.seedm == SeedM::Splitmix) {
        for (int v = 0; v < g.n; ++v) rngs[(size_t)v] = VarRng(splitmix64(sm), var.gen);
    } else {
        // Multiply-free, and seeded in CLASS-MAJOR order on purpose. The
        // fabric stores lane states as one wide word per colour class, so a
        // node-major walk would need a read-modify-write per lane to fill
        // them; class-major fills each word once. The order in which streams
        // are handed out is a convention, not a property of the dynamics --
        // but it changes the trajectory, so it is measured, not assumed.
        const bool by_class = !classes.empty() && sched == Sched::Chromatic;
        if (by_class) {
            for (const auto& cls : classes)
                for (int v : cls) {
                    sm ^= sm << 13; sm ^= sm >> 7; sm ^= sm << 17;
                    rngs[(size_t)v] = VarRng(sm, var.gen);
                }
        } else {
            for (int v = 0; v < g.n; ++v) {
                sm ^= sm << 13; sm ^= sm >> 7; sm ^= sm << 17;
                rngs[(size_t)v] = VarRng(sm, var.gen);
            }
        }
    }
    for (int v = 0; v < g.n; ++v) c[v] = rngs[v].below8();

    // The one node-update the fabric performs, reading from `read`. Every
    // variant executes exactly this, so a difference between variants is a
    // difference in randomness and in nothing else.
    int sweep_now = 0;
    auto decide = [&](int v, const std::vector<int>& read, const unsigned short* row) {
        ++g_updates;
        int stepdir;
        if (var.step == Step::Random) { ++g_draws_step; stepdir = rngs[v].coin() ? 1 : q - 1; }
        else                          { stepdir = ((sweep_now + v) & 1) ? 1 : q - 1; }
        const int prop = (read[v] + stepdir) % q;
        const int delta = cell.localE(g, read, v, prop) - cell.localE(g, read, v, read[v]);
        if (delta <= 0) return prop;
        const unsigned short p_acc = row[std::min(delta, cell.dmax)];
        bool take;
        if (var.acc == Acc::Metropolis) { ++g_draws_acc; take = rngs[v].draw16() < p_acc; }
        else                            { take = p_acc > var.thr; }
        return take ? prop : read[v];
    };

    if (sched == Sched::SeqPerNode) {
        for (int sweep = 0; sweep < sweeps; ++sweep) {
            sweep_now = sweep;
            const unsigned short* row = cell.romRow(sweep, sweeps);
            for (int v = 0; v < g.n; ++v) c[v] = decide(v, c, row);
        }
    } else if (sched == Sched::Chromatic) {
        for (int sweep = 0; sweep < sweeps; ++sweep) {
            // A checkpoint INSIDE this schedule, not a shorter schedule's end:
            // romRow depends on the total length, so the first M sweeps of an
            // 8192-sweep anneal are not the M sweeps of an M-sweep anneal.
            if (sweep == cp_at && cp_out) *cp_out = c;
            sweep_now = sweep;
            const unsigned short* row = cell.romRow(sweep, sweeps);
            for (const auto& cls : classes) {
                // members are mutually non-adjacent: in-place update in any
                // serialization equals the simultaneous update
                if (!reverse_inclass) {
                    for (size_t i = 0; i < cls.size(); ++i) c[cls[i]] = decide(cls[i], c, row);
                } else {
                    for (size_t i = cls.size(); i-- > 0;) c[cls[i]] = decide(cls[i], c, row);
                }
            }
        }
    } else {  // Synchronous
        std::vector<int> next((size_t)g.n);
        for (int sweep = 0; sweep < sweeps; ++sweep) {
            sweep_now = sweep;
            const unsigned short* row = cell.romRow(sweep, sweeps);
            for (int v = 0; v < g.n; ++v) next[v] = decide(v, c, row);
            std::swap(c, next);
        }
    }
    c_out = c;
}

// Strict index readout (exp 52's tie convention), then the exp-45 criterion:
// solved iff every cluster's readout majority is down.
static void readout(const std::vector<int>& c, std::vector<signed char>& s) {
    const int q = Cell::q;
    s.assign(c.size(), 1);
    for (size_t v = 0; v < c.size(); ++v) {
        int d = c[v] % q; if (d < 0) d += q;
        s[v] = (4 * d > q && 4 * d < 3 * q) ? -1 : 1;
    }
}
static bool solved(const Landscape& L, const std::vector<signed char>& s) {
    for (const auto& mem : L.members) {
        int total = 0;
        for (int v : mem) total += s[v];
        if (total >= 0) return false;
    }
    return true;
}

// --------------------------------------------------------------- statistics

// TTS(p) at schedule length t with per-run success probability ps:
// t * ln(1-p)/ln(1-ps) -- the expected total sweeps of independent restarts
// at fixed schedule length until cumulative success probability p. At least
// one run is always paid for, so the restart factor is clamped at 1 (without
// the clamp, ps just below 1 records less than one run's cost).
static double tts(double t, double ps, double p) {
    if (ps <= 0.0) return -1.0;               // unreachable at this length
    if (ps >= 1.0) return t;
    return t * std::max(1.0, std::log(1.0 - p) / std::log(1.0 - ps));
}

static void wilson(int k, int n, double& lo, double& hi) {
    const double z = 1.959963985;
    const double p = (double)k / n;
    const double d = 1.0 + z * z / n;
    const double ctr = p + z * z / (2.0 * n);
    const double rad = z * std::sqrt(p * (1.0 - p) / n + z * z / (4.0 * (double)n * n));
    lo = std::max(0.0, (ctr - rad) / d);
    hi = std::min(1.0, (ctr + rad) / d);
}

// lane slots per sweep under a chromatic schedule at P lanes
static long long chromSlots(const std::vector<std::vector<int>>& classes, int P) {
    long long slots = 0;
    for (const auto& cls : classes) slots += ((long long)cls.size() + P - 1) / P;
    return slots;
}

// ---------------------------------------------------------------- self-check

static int selfCheck() {
    int failures = 0;
    Landscape L = makeCascadeLandscape(13ull);
    Cell cell;
    cell.build(L.g);
    int K = 0;
    std::vector<int> color = fabricColor(L.g, K);
    std::vector<std::vector<int>> classes((size_t)K);
    for (int v = 0; v < L.g.n; ++v) classes[(size_t)color[v]].push_back(v);

    // 1. The framework's seq-shared path IS clockRunInt: bit-for-bit, both
    //    checkpoint depths of exp 57, three seeds.
    {
        bool ok = true;
        for (unsigned long long seed : {700ull, 713ull, 899ull})
            for (int sweeps : {1024, 8192}) {
                std::vector<int> a, b;
                clockRunIntRef(L, sweeps, seed, a);
                runScheduled(L, cell, Sched::SeqShared, sweeps, seed, color, classes, b);
                ok = ok && a == b;
            }
        if (!ok) ++failures;
        std::printf("%-38s %s\n", "seq-shared == clockRunInt (bit exact)", ok ? "ok" : "FAIL");
    }

    // 2. Every coloring is proper on all three families.
    {
        bool ok = true;
        for (auto make : {makeCascadeLandscape, makePredictLandscape, makeEscapePair}) {
            Landscape M = make(make == makePredictLandscape ? 11ull
                               : make == makeEscapePair ? 21ull : 13ull);
            int Km = 0;
            std::vector<int> cm = fabricColor(M.g, Km);
            for (int e = 0; e < M.g.edges(); ++e)
                ok = ok && cm[M.g.eu[e]] != cm[M.g.ev[e]];
        }
        if (!ok) ++failures;
        std::printf("%-38s %s\n", "colorings proper (three families)", ok ? "ok" : "FAIL");
    }

    // 3. Simultaneity: a chromatic class update must not depend on the order
    //    the simulator serializes it in. Forward and reversed in-class order,
    //    identical final registers.
    {
        bool ok = true;
        for (unsigned long long seed : {700ull, 801ull, 899ull}) {
            std::vector<int> a, b;
            runScheduled(L, cell, Sched::Chromatic, 4096, seed, color, classes, a, false);
            runScheduled(L, cell, Sched::Chromatic, 4096, seed, color, classes, b, true);
            ok = ok && a == b;
        }
        if (!ok) ++failures;
        std::printf("%-38s %s\n", "class update order-invariant", ok ? "ok" : "FAIL");
    }

    // 4. States in range and energy audit: the CSR-based local energies and
    //    the edge-list energy must describe the same Hamiltonian,
    //    sum_v localE(v, c_v) = 2 E_edges + E_field.
    {
        bool ok = true;
        for (Sched s : {Sched::SeqPerNode, Sched::Chromatic, Sched::Synchronous}) {
            std::vector<int> c;
            runScheduled(L, cell, s, 2048, 700ull, color, classes, c);
            for (int v = 0; v < L.g.n; ++v) ok = ok && c[v] >= 0 && c[v] < Cell::q;
            long long local_sum = 0;
            for (int v = 0; v < L.g.n; ++v) local_sum += cell.localE(L.g, c, v, c[v]);
            long long e_edges = 0, e_field = 0;
            {
                long long e = cell.energy(L.g, c);
                // recompute the field part alone
                for (int v = 0; v < L.g.n; ++v) {
                    int d = c[v] % Cell::q; if (d < 0) d += Cell::q;
                    e_field += (long long)cell.hint[v] * cell.ctab[d];
                }
                e_edges = e - e_field;
            }
            ok = ok && local_sum == 2 * e_edges + e_field;
        }
        if (!ok) ++failures;
        std::printf("%-38s %s\n", "state range and energy audit", ok ? "ok" : "FAIL");
    }

    // 5. The solve detector must fail on the trap and pass on the ground:
    //    a detector that cannot fail is the most dangerous bug in a
    //    solve-rate measurement.
    {
        std::vector<int> up((size_t)L.g.n, 0);        // state 0 reads +1
        std::vector<int> down((size_t)L.g.n, 4);      // state 4 reads -1
        std::vector<signed char> su, sd;
        readout(up, su);
        readout(down, sd);
        const bool ok = !solved(L, su) && solved(L, sd);
        if (!ok) ++failures;
        std::printf("%-38s %s\n", "detector: trap fails, ground passes", ok ? "ok" : "FAIL");
    }

    // 6. Failure is reportable end to end: a 0-sweep schedule leaves the
    //    random initial state, whose solve probability is ~1.4e-7 per seed
    //    (each cluster independently majority-down at Binom(8, 3/8)), and
    //    the harness says "0 solved" rather than crashing or claiming
    //    success. A first version used a 4-sweep quench here and FAILED:
    //    a cold quench from random start solves the cascade with p ~ 0.05 --
    //    unlikely is not unreachable, and the check must use unreachable.
    {
        int done = 0;
        for (int seed = 0; seed < 200; ++seed) {
            std::vector<int> c;
            std::vector<signed char> s;
            runScheduled(L, cell, Sched::Chromatic, 0, 700ull + seed, color, classes, c);
            readout(c, s);
            if (solved(L, s)) ++done;
        }
        const bool ok = done == 0;
        if (!ok) ++failures;
        std::printf("%-38s %d/200 solved  %s\n", "0-sweep schedule reports failure", done,
                    ok ? "ok" : "FAIL");
    }

    // 7. Per-node streams are distinct (first outputs pairwise unequal on
    //    the cascade's 64 lanes -- a collision here means broken seeding).
    {
        unsigned long long sm = 700ull;
        std::vector<unsigned long long> first;
        for (int v = 0; v < L.g.n; ++v) { Rng r(splitmix64(sm)); first.push_back(r.next()); }
        std::sort(first.begin(), first.end());
        const bool ok = std::adjacent_find(first.begin(), first.end()) == first.end();
        if (!ok) ++failures;
        std::printf("%-38s %s\n", "per-node streams distinct", ok ? "ok" : "FAIL");
    }

    // 8. The fabric coloring reaches the clique bound on the cascade: eight
    //    classes, not greedy's nine. The RTL bakes these classes, so an
    //    artifact class would understate the landscape's parallelism (review
    //    finding, exp 58).
    {
        const bool ok = K == 8;
        if (!ok) ++failures;
        std::printf("%-38s %d colors  %s\n", "cascade coloring at clique bound", K,
                    ok ? "ok" : "FAIL");
    }

    std::printf("%s\n", failures == 0 ? "self-check PASSED" : "self-check FAILED");
    return failures == 0 ? 0 : 1;
}

// ------------------------------------------------------------------- vectors
// The stage-1 artifact of VERSION_B_PROTOCOL.md: everything the chromatic
// fabric RTL needs, plus the golden registers it must reproduce. The RTL is
// not allowed to derive any of this itself -- the coloring, the lane
// assignment and the padded edge tables are BAKED, so that what silicon runs
// is provably the schedule this binary measured.
//
// Padding is what makes the fabric's edge fetch parallel. Every node is given
// SLOTS = deg_max + 1 entries (its neighbours, its field, then zero fill); a
// zero word is J = 0, which contributes exactly nothing to Delta-E, so the
// pad is arithmetically invisible rather than merely masked. All P lanes then
// read slot i of class k in the same cycle from one wide memory.
//
// Entry word, identical to version A: [15] field flag, [14:8] signed J,
// [7:0] neighbour index.

static const unsigned long long RNG_GAMMA = 0x9E3779B97F4A7C15ull;

struct FabricPlan {
    int K = 0, P = 0, slots = 0;
    std::vector<int> color;                       // node -> class
    std::vector<std::vector<int>> classes;        // class -> nodes, index order
    std::vector<int> lane_of;                     // node -> lane (position in class)
    std::vector<unsigned short> ent;              // [ (k*slots + i)*P + p ]
};

static FabricPlan planFabric(const Landscape& L, const Cell& cell) {
    FabricPlan F;
    const Graph& g = L.g;
    F.color = fabricColor(g, F.K);
    F.classes.assign((size_t)F.K, {});
    for (int v = 0; v < g.n; ++v) F.classes[(size_t)F.color[v]].push_back(v);
    F.P = 0;
    for (const auto& cls : F.classes) F.P = std::max(F.P, (int)cls.size());
    F.lane_of.assign((size_t)g.n, -1);
    for (int k = 0; k < F.K; ++k)
        for (size_t p = 0; p < F.classes[(size_t)k].size(); ++p)
            F.lane_of[(size_t)F.classes[(size_t)k][p]] = (int)p;
    int deg_max = 0;
    for (int v = 0; v < g.n; ++v) deg_max = std::max(deg_max, g.row[v + 1] - g.row[v]);
    F.slots = deg_max + 1;                        // neighbours + the field entry
    F.ent.assign((size_t)F.K * F.slots * F.P, 0);
    for (int k = 0; k < F.K; ++k) {
        for (size_t p = 0; p < F.classes[(size_t)k].size(); ++p) {
            const int v = F.classes[(size_t)k][p];
            int i = 0;
            for (int e = g.row[v]; e < g.row[v + 1]; ++e, ++i)
                F.ent[((size_t)k * F.slots + i) * F.P + p] =
                    (unsigned short)(((g.adj_j[e] & 0x7F) << 8) | (g.adj_v[e] & 0xFF));
            if (cell.hint[v] != 0)
                F.ent[((size_t)k * F.slots + i) * F.P + p] =
                    (unsigned short)(0x8000 | ((cell.hint[v] & 0x7F) << 8));
        }
    }
    return F;
}

// Recompute Delta-E the way the RTL will -- from the emitted tables alone --
// and compare against the Cell. If the emission is wrong, the RTL inherits the
// error and the "bit-exact" claim certifies a shared mistake.
static bool verifyPlan(const Landscape& L, const Cell& cell, const FabricPlan& F,
                       unsigned long long seed) {
    const Graph& g = L.g;
    const int q = Cell::q;
    Rng rng(seed);
    for (int trial = 0; trial < 64; ++trial) {
        std::vector<int> c((size_t)g.n);
        for (int v = 0; v < g.n; ++v) c[v] = rng.below(q);
        for (int k = 0; k < F.K; ++k)
            for (size_t p = 0; p < F.classes[(size_t)k].size(); ++p) {
                const int v = F.classes[(size_t)k][p];
                const int prop = (c[v] + (rng.uniform() < 0.5 ? 1 : q - 1)) % q;
                int delta = 0;
                for (int i = 0; i < F.slots; ++i) {
                    const unsigned short w = F.ent[((size_t)k * F.slots + i) * F.P + p];
                    const int j7 = (w >> 8) & 0x7F;             // 7-bit two's complement
                    const int J = (j7 & 0x40) ? j7 - 128 : j7;
                    const int sj = (w & 0x8000) ? 0 : c[w & 0xFF];
                    delta += J * (cell.ctab[(prop - sj + 2 * q) % q] -
                                  cell.ctab[(c[v] - sj + 2 * q) % q]);
                }
                if (delta != cell.localE(g, c, v, prop) - cell.localE(g, c, v, c[v]))
                    return false;
            }
    }
    return true;
}

static void writeHex(const char* path, const std::vector<std::string>& lines) {
    FILE* f = std::fopen(path, "w");
    if (!f) { std::fprintf(stderr, "cannot write %s\n", path); std::exit(2); }
    for (const auto& s : lines) std::fprintf(f, "%s\n", s.c_str());
    std::fclose(f);
}

// The lean fabric: no 64x64 multiply in the generator or the seeding, and no
// acceptance ROM. Licensed by exp 62, whose TTS for exactly this combination
// is statistically indistinguishable from the reference's.
static const Variant LEAN = {Gen::Lfsr32, Acc::Threshold, Step::Random, 512,
                             SeedM::Xor64, "lean"};

static int emitVectors(unsigned long long seed, int sweeps, int runlimit,
                       bool lean = false, int wgrp = 1) {
    Landscape L = makeCascadeLandscape(13ull);
    Cell cell;
    cell.build(L.g);
    FabricPlan F = planFabric(L, cell);
    const Graph& g = L.g;

    if (!verifyPlan(L, cell, F, 4242ull)) {
        std::fprintf(stderr, "FATAL: emitted tables disagree with the Cell\n");
        return 2;
    }
    for (const auto& cls : F.classes)
        if ((int)cls.size() != F.P) {
            std::fprintf(stderr, "FATAL: class sizes unequal; this fabric assumes P == |class|\n");
            return 2;
        }
    // The on-chip success detector is generated as contiguous equal blocks,
    // which costs a few hundred LEs instead of a membership table and 64
    // wide masks. That is a property of this landscape family, so it is
    // CHECKED here rather than assumed: a family that violates it makes the
    // generator refuse, and someone writes the general detector.
    const int nclu = (int)L.members.size();
    const int clusz = (int)L.members[0].size();
    for (int c = 0; c < nclu; ++c) {
        if ((int)L.members[(size_t)c].size() != clusz) {
            std::fprintf(stderr, "FATAL: clusters unequal in size; detector assumes blocks\n");
            return 2;
        }
        for (int i = 0; i < clusz; ++i)
            if (L.members[(size_t)c][i] != c * clusz + i) {
                std::fprintf(stderr, "FATAL: cluster %d is not a contiguous block\n", c);
                return 2;
            }
    }

    char buf[512];
    // ---- parameters
    {
        FILE* f = std::fopen("fab_params.vh", "w");
        std::fprintf(f, "// generated by nspc_parallel_fabric --vectors -- do not edit\n");
        std::fprintf(f, "`define N %d\n`define P %d\n`define K %d\n`define SLOTS %d\n",
                     g.n, F.P, F.K, F.slots);
        std::fprintf(f, "`define DMAX %d\n`define ROMWORDS %d\n`define TLEV %d\n",
                     cell.dmax, (int)cell.rom.size(), Cell::TLEV);
        std::fprintf(f, "`define SWEEPS %d\n`define SEED 64'h%016llX\n", sweeps, seed);
        std::fprintf(f, "`define GAMMA 64'h%016llX\n", RNG_GAMMA);
        // The plateau index is sweep*TLEV/sweeps. The RTL takes it as a shift,
        // which is exact only when the ratio is a power of two -- so the
        // generator refuses to emit anything else rather than let the RTL
        // silently round a schedule the C++ did not run.
        int ratio = sweeps / Cell::TLEV, tshift = 0;
        if (sweeps % Cell::TLEV != 0 || (ratio & (ratio - 1)) != 0) {
            std::fprintf(stderr, "FATAL: sweeps/TLEV = %d is not a power of two\n", ratio);
            std::exit(2);
        }
        while ((1 << tshift) < ratio) ++tshift;
        std::fprintf(f, "`define TSHIFT %d\n", tshift);
        std::fprintf(f, "`define NCLU %d\n`define CLUSZ %d\n", nclu, clusz);
        // 0 means run forever; a limit freezes the counters at a fixed end
        // state, so the board reports a number to check rather than a moving
        // average to agree with.
        std::fprintf(f, "`define RUNLIMIT %d\n", runlimit);
        std::fprintf(f, "`define WGRP %d\n", wgrp);
        if (lean) std::fprintf(f, "`define LEAN 1\n`define THR %u\n", LEAN.thr);
        // Strict index readout: state d reads DOWN iff q/4 < d < 3q/4, and a
        // cluster is down iff a strict majority of its members are.
        std::fprintf(f, "`define DOWN_LO %d\n`define DOWN_HI %d\n`define MAJ %d\n",
                     Cell::q / 4 + 1, (3 * Cell::q - 1) / 4, clusz / 2 + 1);
        std::fclose(f);
    }
    // ---- node id per class, all lanes in one word (lane P-1 first)
    {
        std::vector<std::string> lines;
        for (int k = 0; k < F.K; ++k) {
            std::string s;
            for (int p = F.P - 1; p >= 0; --p) {
                std::snprintf(buf, sizeof buf, "%02X", F.classes[(size_t)k][p]);
                s += buf;
            }
            lines.push_back(s);
        }
        writeHex("fab_nodew.hex", lines);
    }
    // ---- padded edge table, grouped WGRP slots to a row.
    // One row is everything the fabric consumes in one cycle: WGRP slots for
    // all P lanes. The grouping is what turns the edge fetch from the
    // bottleneck into two cycles, and it is free only because threshold
    // acceptance released eleven M9K blocks -- the wide row costs blocks, and
    // there were none to spend before.
    {
        if (F.slots % wgrp != 0) {
            std::fprintf(stderr, "FATAL: slots %d not divisible by group %d\n",
                         F.slots, wgrp);
            return 2;
        }
        std::vector<std::string> lines;
        for (int k = 0; k < F.K; ++k)
            for (int gi = 0; gi < F.slots / wgrp; ++gi) {
                std::string s;
                for (int u = wgrp - 1; u >= 0; --u)
                    for (int p = F.P - 1; p >= 0; --p) {
                        std::snprintf(buf, sizeof buf, "%04X",
                            F.ent[((size_t)k * F.slots + gi * wgrp + u) * F.P + p]);
                        s += buf;
                    }
                lines.push_back(s);
            }
        writeHex("fab_edge.hex", lines);
    }
    // ---- node id per (class, lane), and the write-back map per node
    {
        std::vector<std::string> nodes, wb;
        for (int k = 0; k < F.K; ++k)
            for (int p = 0; p < F.P; ++p) {
                std::snprintf(buf, sizeof buf, "%02X", F.classes[(size_t)k][p]);
                nodes.push_back(buf);
            }
        for (int v = 0; v < g.n; ++v) {          // [7:4] class, [3:0] lane
            std::snprintf(buf, sizeof buf, "%02X", (F.color[v] << 4) | F.lane_of[v]);
            wb.push_back(buf);
        }
        writeHex("fab_node.hex", nodes);
        writeHex("fab_wb.hex", wb);
    }
    // ---- acceptance ROM (identical content to version A)
    {
        std::vector<std::string> lines;
        for (unsigned short w : cell.rom) {
            std::snprintf(buf, sizeof buf, "%04X", w);
            lines.push_back(buf);
        }
        writeHex("rom.hex", lines);
    }
    // ---- the acceptance cutoffs, if this is the lean fabric
    // The ROM row is monotone decreasing in Delta-E, so "ROM[dE] > thr" is a
    // prefix test: accept iff dE <= cut(t). That collapses 5,408 sixteen-bit
    // words -- eleven M9K blocks -- into TLEV nine-bit numbers. Monotonicity
    // and cut < dmax are CHECKED here, because the collapse is only valid if
    // they hold and a silent violation would change acceptance, not crash.
    if (lean) {
        std::vector<std::string> lines;
        for (int t = 0; t < Cell::TLEV; ++t) {
            const unsigned short* row = &cell.rom[(size_t)t * (cell.dmax + 1)];
            for (int d = 0; d < cell.dmax; ++d)
                if (row[d + 1] > row[d]) {
                    std::fprintf(stderr, "FATAL: ROM row %d not monotone at %d\n", t, d);
                    return 2;
                }
            if (row[cell.dmax] > LEAN.thr) {
                std::fprintf(stderr, "FATAL: row %d admits dE = dmax; cut would clip\n", t);
                return 2;
            }
            int cut = -1;
            for (int d = 0; d <= cell.dmax; ++d) if (row[d] > LEAN.thr) cut = d;
            std::snprintf(buf, sizeof buf, "%03X", cut < 0 ? 0 : cut);
            lines.push_back(buf);
        }
        writeHex("fab_cut.hex", lines);
    }

    // ---- golden registers: the chromatic schedule this fabric must reproduce,
    //      at two depths of ONE run -- a mid-schedule checkpoint at a still-hot
    //      plateau, where trajectories have not collapsed and a match cannot be
    //      thermodynamic coincidence, and the end of the schedule.
    {
        std::vector<int> c, cmid;
        const int mid = sweeps / 8;
        runScheduled(L, cell, Sched::Chromatic, sweeps, seed, F.color, F.classes, c,
                     false, mid, &cmid, lean ? LEAN : Variant());
        const char* names[2] = {"fab_gold_mid.hex", "fab_gold.hex"};
        const std::vector<int>* which[2] = {&cmid, &c};
        for (int checkpoint = 0; checkpoint < 2; ++checkpoint) {
            std::vector<std::string> lines;
            for (int v = 0; v < g.n; ++v) {
                std::snprintf(buf, sizeof buf, "%X", (*which[checkpoint])[v]);
                lines.push_back(buf);
            }
            writeHex(names[checkpoint], lines);
            std::vector<signed char> s;
            readout(*which[checkpoint], s);
            std::printf("gold,%s,at_sweep,%d,solved,%d,states,",
                        checkpoint == 0 ? "mid" : "final",
                        checkpoint == 0 ? mid : sweeps, solved(L, s) ? 1 : 0);
            for (int v = 0; v < g.n; ++v) std::printf("%X", (*which[checkpoint])[v]);
            std::printf("\n");
        }
    }
    std::printf("plan,n,%d,P,%d,K,%d,slots,%d,dmax,%d,romwords,%d,seed,%llu,sweeps,%d\n",
                g.n, F.P, F.K, F.slots, cell.dmax, (int)cell.rom.size(), seed, sweeps);
    std::printf("tables verified against the Cell; wrote fab_params.vh fab_edge.hex "
                "fab_node.hex fab_wb.hex rom.hex fab_gold_mid.hex fab_gold.hex\n");
    return 0;
}

}  // namespace nspc

// -------------------------------------------------------------------- modes

int main(int argc, char** argv) {
    using namespace nspc;
    bool check = false, ceiling = false, schedulers = false, vectors = false,
         timing = false;
    int seeds = 200, vec_sweeps = 8192;
    double burn = 0.0;
    int vec_runs = 400;
    bool ablate = false, vec_lean = false, earlyexit = false;
    int vec_wgrp = 1;
    int solvecount = 0;
    unsigned long long vec_seed = 700ull;
    double p_target = 0.99;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--ceiling")) ceiling = true;
        else if (!std::strcmp(argv[i], "--schedulers")) schedulers = true;
        else if (!std::strcmp(argv[i], "--vectors")) vectors = true;
        else if (!std::strcmp(argv[i], "--time")) timing = true;
        else if (!std::strcmp(argv[i], "--ablate")) ablate = true;
        else if (!std::strcmp(argv[i], "--earlyexit")) earlyexit = true;
        else if (!std::strcmp(argv[i], "--vec-lean")) vec_lean = true;
        else if (!std::strcmp(argv[i], "--vec-wgrp") && i + 1 < argc)
            vec_wgrp = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--burn") && i + 1 < argc)
            burn = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--solvecount") && i + 1 < argc)
            solvecount = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--seeds") && i + 1 < argc) seeds = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--vec-seed") && i + 1 < argc)
            vec_seed = std::strtoull(argv[++i], nullptr, 10);
        else if (!std::strcmp(argv[i], "--vec-sweeps") && i + 1 < argc)
            vec_sweeps = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--vec-runs") && i + 1 < argc)
            vec_runs = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--p") && i + 1 < argc) p_target = std::atof(argv[++i]);
    }
    if (check) return selfCheck();
    if (vectors) return emitVectors(vec_seed, vec_sweeps, vec_runs, vec_lean, vec_wgrp);

    if (earlyexit) {
        // The parity floor assumed every node fetches all SLOTS entries. With
        // threshold acceptance the test is "dE <= cut(t)" against a cutoff of
        // at most 49, so a PARTIAL sum can already decide the outcome. The
        // exit condition must be exact, and contributions are signed, so it
        // needs a bound on what the remaining slots can still do:
        //
        //     R_k = sum over remaining slots of |J| * max|ctab(a) - ctab(b)|
        //     decided REJECT if S_k - R_k >  cut
        //     decided ACCEPT if S_k + R_k <= cut
        //
        // This measures the distribution of the slot index at which the
        // decision becomes certain, over a real trajectory of the lean cell.
        // It is a property of the instance and the schedule, not a proposal.
        Landscape L = makeCascadeLandscape(13ull);
        Cell cell;
        cell.build(L.g);
        FabricPlan F = planFabric(L, cell);
        const Graph& g = L.g;
        const int q = Cell::q;
        int cmax = 0;
        for (int j = 0; j < Cell::q; ++j)
            for (int i = 0; i < Cell::q; ++i)
                cmax = std::max(cmax, std::abs(cell.ctab[i] - cell.ctab[j]));

        std::vector<long long> hist((size_t)F.slots + 1, 0);
        long long updates = 0, slots_read = 0;
        const int sweeps = vec_sweeps;
        for (int s = 0; s < seeds; ++s) {
            // replay the lean chain, and at every node update walk its slots
            std::vector<int> c;
            runScheduled(L, cell, Sched::Chromatic, sweeps, vec_seed + s,
                         F.color, F.classes, c, false, -1, nullptr, LEAN);
            // The trajectory endpoint is enough to sample states; the decision
            // depth is evaluated on the states the fabric actually holds.
            for (int k = 0; k < F.K; ++k)
                for (int p = 0; p < F.P; ++p) {
                    const int v = F.classes[(size_t)k][(size_t)p];
                    for (int dir = 0; dir < 2; ++dir) {
                        const int prop = (c[(size_t)v] + (dir ? q - 1 : 1)) % q;
                        // remaining-bound per slot, from the emitted table
                        int rem = 0;
                        std::vector<int> contrib((size_t)F.slots, 0), bound((size_t)F.slots, 0);
                        for (int i = 0; i < F.slots; ++i) {
                            const unsigned short w =
                                F.ent[((size_t)k * F.slots + i) * F.P + p];
                            const int j7 = (w >> 8) & 0x7F;
                            const int J = (j7 & 0x40) ? j7 - 128 : j7;
                            const int sj = (w & 0x8000) ? 0 : c[(size_t)(w & 0xFF)];
                            contrib[(size_t)i] =
                                J * (cell.ctab[(prop - sj + 2 * q) % q] -
                                     cell.ctab[(c[(size_t)v] - sj + 2 * q) % q]);
                            bound[(size_t)i] = std::abs(J) * cmax;
                            rem += bound[(size_t)i];
                        }
                        // the cutoff for the last plateau reached
                        const unsigned short* row = cell.romRow(sweeps - 1, sweeps);
                        int cut = 0;
                        for (int d = 0; d <= cell.dmax; ++d) if (row[d] > LEAN.thr) cut = d;
                        int sum = 0, decided = F.slots;
                        for (int i = 0; i < F.slots; ++i) {
                            sum += contrib[(size_t)i];
                            rem -= bound[(size_t)i];
                            if (sum - rem > cut || sum + rem <= cut) { decided = i + 1; break; }
                        }
                        ++hist[(size_t)decided];
                        ++updates;
                        slots_read += decided;
                    }
                }
        }
        std::printf("slots_needed,count,fraction\n");
        for (int i = 0; i <= F.slots; ++i)
            if (hist[(size_t)i])
                std::printf("%d,%lld,%.4f\n", i, hist[(size_t)i],
                            (double)hist[(size_t)i] / updates);
        std::printf("mean_slots,%.3f,of,%d,updates,%lld\n",
                    (double)slots_read / updates, F.slots, updates);
        return 0;
    }

    if (ablate) {
        // Does the mechanism need this randomness, and how much does each
        // piece of it cost? Same instance, same cell, same chromatic schedule,
        // same seeds, same ladder for every variant -- only the bit source and
        // the acceptance rule change (standard rules 2-5). Failures are rows,
        // never omissions (rule 1).
        Landscape L = makeCascadeLandscape(13ull);
        Cell cell;
        cell.build(L.g);
        int K = 0;
        std::vector<int> color = fabricColor(L.g, K);
        std::vector<std::vector<int>> classes((size_t)K);
        for (int v = 0; v < L.g.n; ++v) classes[(size_t)color[v]].push_back(v);

        const Variant vars[] = {
            {Gen::Star,   Acc::Metropolis, Step::Random,    32768, SeedM::Splitmix, "star+metro+rand (reference)"},
            {Gen::Plain,  Acc::Metropolis, Step::Random,    32768, SeedM::Splitmix, "plain (no output multiply)"},
            {Gen::Lfsr32, Acc::Metropolis, Step::Random,    32768, SeedM::Splitmix, "lfsr32"},
            // The three the RTL would actually use: no 64x64 multiply anywhere,
            // in the generator or in the seeding, and no acceptance ROM.
            {Gen::Lfsr32, Acc::Metropolis, Step::Random,    32768, SeedM::Xor64,    "lfsr32 + xor64 seeding"},
            {Gen::Lfsr32, Acc::Threshold,  Step::Random,      512, SeedM::Splitmix, "lfsr32 + threshold r=0.0078"},
            {Gen::Lfsr32, Acc::Threshold,  Step::Random,      512, SeedM::Xor64,    "RTL TARGET: lfsr32+thr+xor64"},
            // The threshold rule accepts iff exp(-dE/T) > r, i.e. iff
            // dE < -T*ln r: LARGER r is GREEDIER. The sweep therefore runs
            // down, not up, and 0.5 is nowhere near the permissive end.
            {Gen::Star,   Acc::Threshold,  Step::Random,    49152, SeedM::Splitmix, "threshold r=0.75"},
            {Gen::Star,   Acc::Threshold,  Step::Random,    32768, SeedM::Splitmix, "threshold r=0.5"},
            {Gen::Star,   Acc::Threshold,  Step::Random,    16384, SeedM::Splitmix, "threshold r=0.25"},
            {Gen::Star,   Acc::Threshold,  Step::Random,     8192, SeedM::Splitmix, "threshold r=0.125"},
            {Gen::Star,   Acc::Threshold,  Step::Random,     4096, SeedM::Splitmix, "threshold r=0.0625"},
            {Gen::Star,   Acc::Threshold,  Step::Random,     2048, SeedM::Splitmix, "threshold r=0.031"},
            {Gen::Star,   Acc::Threshold,  Step::Random,      512, SeedM::Splitmix, "threshold r=0.0078"},
            {Gen::Star,   Acc::Metropolis, Step::Alternate, 32768, SeedM::Splitmix, "deterministic step only"},
            {Gen::Plain,  Acc::Threshold,  Step::Random,     4096, SeedM::Splitmix, "plain + threshold r=0.0625"},
            {Gen::Plain,  Acc::Metropolis, Step::Alternate, 32768, SeedM::Splitmix, "plain + det step"},
            {Gen::Lfsr32, Acc::Metropolis, Step::Alternate, 32768, SeedM::Splitmix, "lfsr32 + det step"},
            {Gen::Plain,  Acc::Threshold,  Step::Alternate,  4096, SeedM::Splitmix, "deterministic but for init"},
            {Gen::Lfsr32, Acc::Threshold,  Step::Alternate,  4096, SeedM::Splitmix, "cheapest possible"},
        };
        const int NV = (int)(sizeof vars / sizeof vars[0]);
        const int NL = 9;
        const int ladder[NL] = {32, 64, 128, 256, 512, 1024, 2048, 4096, 8192};

        std::printf("variant,sweeps,solved,of\n");
        std::vector<std::vector<int>> solves((size_t)NV, std::vector<int>((size_t)NL, 0));
        std::vector<double> dstep((size_t)NV, 0.0), dacc((size_t)NV, 0.0);
        for (int vi = 0; vi < NV; ++vi) {
            g_draws_step = g_draws_acc = g_updates = 0;
            for (int ti = 0; ti < NL; ++ti) {
                int done_n = 0;
                for (int s = 0; s < seeds; ++s) {
                    std::vector<int> c;
                    std::vector<signed char> sv;
                    runScheduled(L, cell, Sched::Chromatic, ladder[ti], 700ull + s,
                                 color, classes, c, false, -1, nullptr, vars[vi]);
                    readout(c, sv);
                    if (solved(L, sv)) ++done_n;
                }
                solves[(size_t)vi][(size_t)ti] = done_n;
                std::printf("%s,%d,%d,%d\n", vars[vi].name, ladder[ti], done_n, seeds);
                std::fflush(stdout);
            }
            dstep[(size_t)vi] = (double)g_draws_step / (double)g_updates;
            dacc[(size_t)vi]  = (double)g_draws_acc  / (double)g_updates;
        }

        std::printf("\nvariant,best_sweeps,solved,of,TTS%.2f_sweeps,TTS_lo95,TTS_hi95,"
                    "draws_per_update,step_draws,acc_draws,min_at\n", p_target);
        for (int vi = 0; vi < NV; ++vi) {
            int best_ti = -1;
            double best = -1.0;
            for (int ti = 0; ti < NL; ++ti) {
                const double v = tts((double)ladder[ti],
                                     (double)solves[(size_t)vi][(size_t)ti] / seeds, p_target);
                if (v > 0 && (best < 0 || v < best)) { best = v; best_ti = ti; }
            }
            if (best_ti < 0) {
                std::printf("%s,none_solved,0,%d,-,-,-,%.3f,%.3f,%.3f,-\n", vars[vi].name,
                            seeds, dstep[(size_t)vi] + dacc[(size_t)vi],
                            dstep[(size_t)vi], dacc[(size_t)vi]);
                continue;
            }
            double lo, hi;
            wilson(solves[(size_t)vi][(size_t)best_ti], seeds, lo, hi);
            const double t_lo = tts((double)ladder[best_ti], hi, p_target);
            const double t_hi = tts((double)ladder[best_ti], lo, p_target);
            const char* at = best_ti == 0 ? "edge_low(upper_bound)"
                             : best_ti == NL - 1 ? "edge_high" : "interior";
            std::printf("%s,%d,%d,%d,%.0f,%.0f,%.0f,%.3f,%.3f,%.3f,%s\n",
                        vars[vi].name, ladder[best_ti],
                        solves[(size_t)vi][(size_t)best_ti], seeds, best, t_lo,
                        t_hi < 0 ? -1.0 : t_hi,
                        dstep[(size_t)vi] + dacc[(size_t)vi],
                        dstep[(size_t)vi], dacc[(size_t)vi], at);
        }
        return 0;
    }

    if (solvecount > 0) {
        // The exact number the on-chip restart harness must reproduce. Runs
        // r = 0..R-1 use seed base+r, the same sequence the RTL's restart
        // controller walks, so this is a prediction with one right answer
        // rather than a distribution to agree with.
        Landscape L = makeCascadeLandscape(13ull);
        Cell cell;
        cell.build(L.g);
        int K = 0;
        std::vector<int> color = fabricColor(L.g, K);
        std::vector<std::vector<int>> classes((size_t)K);
        for (int v = 0; v < L.g.n; ++v) classes[(size_t)color[v]].push_back(v);
        int done_n = 0;
        std::string bits;
        const auto tc0 = std::chrono::steady_clock::now();
        for (int r = 0; r < solvecount; ++r) {
            std::vector<int> c;
            std::vector<signed char> s;
            runScheduled(L, cell, Sched::Chromatic, vec_sweeps, vec_seed + r,
                         color, classes, c, false, -1, nullptr,
                         vec_lean ? LEAN : Variant());
            readout(c, s);
            const bool ok = solved(L, s);
            done_n += ok ? 1 : 0;
            bits += ok ? '1' : '0';
        }
        const double cpu_ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - tc0).count();
        unsigned int vec32 = 0;
        for (int r = 0; r < solvecount && r < 32; ++r)
            if (bits[(size_t)r] == '1') vec32 |= 1u << r;
        std::printf("solvecount,base_seed,%llu,sweeps,%d,runs,%d,solves,%d,vec32,%08X,"
                    "cpu_ms,%.3f\n",
                    vec_seed, vec_sweeps, solvecount, done_n, vec32, cpu_ms);
        std::printf("per_run,%s\n", bits.c_str());
        // The bench reads its expectation rather than carrying a literal, so a
        // change of instance or seed base cannot leave a stale target behind.
        if (FILE* e = std::fopen("fab_expect.txt", "w")) {
            std::fprintf(e, "%d %d %08X\n", solvecount, done_n, vec32);
            std::fclose(e);
        }
        return 0;
    }

    if (burn > 0.0) {
        // A steady chromatic load of known size, for an external energy meter
        // (RAPL on the CPU side). Same schedule, same instance, same 256-sweep
        // trajectory length as the TTS optimum, so joules-per-sweep here is
        // joules-per-sweep there.
        Landscape L = makeCascadeLandscape(13ull);
        Cell cell;
        cell.build(L.g);
        int K = 0;
        std::vector<int> color = fabricColor(L.g, K);
        std::vector<std::vector<int>> classes((size_t)K);
        for (int v = 0; v < L.g.n; ++v) classes[(size_t)color[v]].push_back(v);
        const int T = 256;
        long long done_sweeps = 0, sink = 0;
        std::vector<int> c;
        const auto t0 = std::chrono::steady_clock::now();
        for (int r = 0;; ++r) {
            runScheduled(L, cell, Sched::Chromatic, T, 700ull + r, color, classes, c);
            sink += c[0];
            done_sweeps += T;
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
                >= burn) break;
        }
        const double el =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("burn,seconds,%.3f,sweeps,%lld,node_updates,%lld%s\n", el, done_sweeps,
                    done_sweeps * L.g.n, sink < 0 ? " " : "");
        return 0;
    }

    if (timing) {
        // The CPU half of VERSION_B_PROTOCOL.md stage 2. Because the fabric is
        // bit-for-bit this schedule, P_solve is identical by construction --
        // the protocol's equal-success-probability condition is met by
        // identity, not estimated -- so TTS(p) in SWEEPS is shared and the
        // wall-clock ratio reduces exactly to the per-sweep cost ratio. What
        // is measured here is therefore a cost per sweep, never a solver
        // verdict; the verdict lives in exp 58's TTS table.
        Landscape L = makeCascadeLandscape(13ull);
        Cell cell;
        cell.build(L.g);
        int K = 0;
        std::vector<int> color = fabricColor(L.g, K);
        std::vector<std::vector<int>> classes((size_t)K);
        for (int v = 0; v < L.g.n; ++v) classes[(size_t)color[v]].push_back(v);
        const Sched which[2] = {Sched::Chromatic, Sched::SeqShared};
        std::printf("schedule,sweeps,runs,total_ms,ns_per_sweep,ns_per_node_update\n");
        for (int s = 0; s < 2; ++s)
            for (int T : {256, 8192}) {
                const int runs = std::max(1, 2000000 / (T * L.g.n));
                std::vector<int> c;
                long long sink = 0;
                const auto t0 = std::chrono::steady_clock::now();
                for (int r = 0; r < runs; ++r) {
                    runScheduled(L, cell, which[s], T, 700ull + r, color, classes, c);
                    sink += c[0];                 // keep the work observable
                }
                const auto t1 = std::chrono::steady_clock::now();
                const double ms =
                    std::chrono::duration<double, std::milli>(t1 - t0).count();
                const double per_sweep = ms * 1e6 / ((double)runs * T);
                std::printf("%s,%d,%d,%.3f,%.1f,%.2f%s\n", schedName(which[s]), T, runs,
                            ms, per_sweep, per_sweep / L.g.n, sink < 0 ? " " : "");
                std::fflush(stdout);
            }
        return 0;
    }

    if (ceiling) {
        // The parallelism the landscape allows, as a graph property. Slots =
        // node-update slots per sweep at P lanes under the chromatic
        // schedule; the sequential engine needs n. The synchronous schedule
        // needs ceil(n/P) -- listed for contrast, its validity is what
        // --schedulers measures.
        struct Fam { const char* name; Landscape L; };
        Fam fams[3] = {{"cascade", makeCascadeLandscape(13ull)},
                       {"predict", makePredictLandscape(11ull)},
                       {"escape", makeEscapePair(21ull)}};
        for (auto& f : fams) {
            int K = 0;
            std::vector<int> color = fabricColor(f.L.g, K);
            std::vector<std::vector<int>> classes((size_t)K);
            for (int v = 0; v < f.L.g.n; ++v) classes[(size_t)color[v]].push_back(v);
            int deg_max = 0;
            for (int v = 0; v < f.L.g.n; ++v)
                deg_max = std::max(deg_max, f.L.g.row[v + 1] - f.L.g.row[v]);
            int clique = 0;   // every family is built from complete-k blocks
            for (const auto& mem : f.L.members)
                if (f.L.topo[&mem - &f.L.members[0]] == "complete")
                    clique = std::max(clique, (int)mem.size());
            std::printf("family,%s,n,%d,edges,%d,deg_max,%d,colors,%d,clique_lb,%d\n",
                        f.name, f.L.g.n, f.L.g.edges(), deg_max, K, clique);
            std::printf("class_sizes");
            for (const auto& cls : classes) std::printf(",%zu", cls.size());
            std::printf("\n");
            std::printf("lanes,chrom_slots_per_sweep,chrom_speedup,sync_slots_per_sweep,sync_speedup\n");
            for (int P : {1, 2, 4, 8, 16, 32, 64}) {
                const long long cs = chromSlots(classes, P);
                const long long ss = ((long long)f.L.g.n + P - 1) / P;
                std::printf("%d,%lld,%.2f,%lld,%.2f\n", P, cs, (double)f.L.g.n / cs,
                            ss, (double)f.L.g.n / ss);
            }
            // memory, rule 6: what each node carries
            std::printf("bits_per_node,state,3,sync_buffer,3,color,%d,rng,64\n\n",
                        K <= 1 ? 0 : (int)std::ceil(std::log2((double)K)));
        }
        return 0;
    }

    if (schedulers) {
        // P_solve at a ladder of schedule lengths, all four schedules, the
        // exp-45/53 cascade instance and seed base. Failures are rows, not
        // omissions. Then TTS(p) minimized over the ladder, with Wilson 95%
        // bounds carried through the same formula.
        Landscape L = makeCascadeLandscape(13ull);
        Cell cell;
        cell.build(L.g);
        int K = 0;
        std::vector<int> color = fabricColor(L.g, K);
        std::vector<std::vector<int>> classes((size_t)K);
        for (int v = 0; v < L.g.n; ++v) classes[(size_t)color[v]].push_back(v);
        // The ladder reaches down to 32 sweeps -- one sweep per ROM plateau,
        // the shortest schedule the 32-level acceptance ROM can express --
        // so the TTS minimum can be LOCATED rather than clipped. A minimum
        // that still lands on a ladder edge is printed flagged, and a
        // bottom-edge minimum records an UPPER bound on that schedule's TTS
        // (the true optimum can only be shorter).
        const int NL = 12;
        const int ladder[NL] = {32, 64, 128, 256, 512, 1024, 2048, 4096, 8192,
                                16384, 32768, 65536};
        const Sched all[4] = {Sched::SeqShared, Sched::SeqPerNode,
                              Sched::Chromatic, Sched::Synchronous};

        std::printf("schedule,sweeps,solved,of\n");
        int solves[4][NL] = {{0}};
        for (int si = 0; si < 4; ++si) {
            for (int ti = 0; ti < NL; ++ti) {
                int done = 0;
                for (int seed = 0; seed < seeds; ++seed) {
                    std::vector<int> c;
                    std::vector<signed char> s;
                    runScheduled(L, cell, all[si], ladder[ti], 700ull + seed,
                                 color, classes, c);
                    readout(c, s);
                    if (solved(L, s)) ++done;
                }
                solves[si][ti] = done;
                std::printf("%s,%d,%d,%d\n", schedName(all[si]), ladder[ti], done, seeds);
                std::fflush(stdout);
            }
        }

        std::printf("\nschedule,best_sweeps,solved_at_best,of,TTS%.2f_sweeps,"
                    "TTS_lo95,TTS_hi95,TTS_node_updates,min_at\n", p_target);
        double tts_best[4] = {-1, -1, -1, -1};   // point estimate, sweeps
        double tts_lo[4]   = {-1, -1, -1, -1};   // optimistic 95% bound
        double tts_hi[4]   = {-1, -1, -1, -1};   // pessimistic 95% bound
        for (int si = 0; si < 4; ++si) {
            int best_ti = -1;
            double best = -1.0;
            for (int ti = 0; ti < NL; ++ti) {
                const double v = tts((double)ladder[ti], (double)solves[si][ti] / seeds,
                                     p_target);
                if (v > 0 && (best < 0 || v < best)) { best = v; best_ti = ti; }
            }
            if (best_ti < 0) {
                std::printf("%s,none_solved,-,%d,-,-,-,-\n", schedName(all[si]), seeds);
                continue;
            }
            double lo, hi;
            wilson(solves[si][best_ti], seeds, lo, hi);
            tts_best[si] = best;
            tts_lo[si] = tts((double)ladder[best_ti], hi, p_target);
            tts_hi[si] = tts((double)ladder[best_ti], lo, p_target);
            const char* at = best_ti == 0 ? "edge_low(upper_bound)"
                             : best_ti == NL - 1 ? "edge_high" : "interior";
            std::printf("%s,%d,%d,%d,%.0f,%.0f,%.0f,%.0f,%s\n", schedName(all[si]),
                        ladder[best_ti], solves[si][best_ti], seeds, best, tts_lo[si],
                        tts_hi[si] < 0 ? -1.0 : tts_hi[si], best * L.g.n, at);
        }

        // The architectural prediction: sequential node-update slots per solve
        // against lane slots per solve, both at success probability p. The
        // 95% band composes the two independent Wilson bands conservatively
        // (optimistic numerator over pessimistic denominator and vice versa).
        // Valid insofar as version B keeps version A's per-update datapath
        // cost; silicon discounts (memory ports, fanout, clock) are not here.
        if (tts_best[0] > 0) {
            const double seq_pt = tts_best[0] * L.g.n;
            const double seq_lo = tts_lo[0] * L.g.n;
            const double seq_hi = tts_hi[0] * L.g.n;
            std::printf("\nschedule,lanes,lane_slots_per_sweep,TTS_lane_slots,"
                        "A_hw_pred,A_lo95,A_hi95\n");
            auto rowOut = [&](const char* name, int P, long long slots, int si) {
                const double t = tts_best[si] * slots;
                const double a_lo = (tts_hi[si] > 0) ? seq_lo / (tts_hi[si] * slots) : -1.0;
                const double a_hi = (seq_hi > 0) ? seq_hi / (tts_lo[si] * slots) : -1.0;
                std::printf("%s,%d,%lld,%.0f,%.2f,%.2f,%.2f\n", name, P, slots, t,
                            seq_pt / t, a_lo, a_hi);
            };
            for (int P : {1, 2, 4, 8, 16, 32, 64})
                if (tts_best[2] > 0) rowOut("chromatic", P, chromSlots(classes, P), 2);
            for (int P : {8, 16, 32, 64})
                if (tts_best[3] > 0)
                    rowOut("synchronous", P, ((long long)L.g.n + P - 1) / P, 3);
        }
        return 0;
    }

    std::printf("modes: --self-check --ceiling --schedulers [--seeds N] [--p 0.99]\n"
                "       --vectors [--vec-seed S] [--vec-sweeps T]\n");
    return 0;
}
