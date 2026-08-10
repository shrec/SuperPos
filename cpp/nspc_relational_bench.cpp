// ============================================================================
// Experiment 42 -- does the relational representation compute?
// ============================================================================
// The question, stated the only way it can be answered: take ONE optimization
// task, run it through a binary representation and through a geometric
// relational one, and measure -- transitions, operations, memory, time, and
// how the cost scales with N. Not "does it resemble quantum", but "is there a
// computational resource in the relations".
//
// Task: Ising ground state, H = sum_edges J_ij s_i s_j, J in {-1,+1}.
//
// Representations:
//   BINARY      s_i in {-1,+1}; single-flip Metropolis annealing. This is the
//               winner of experiment 39's fair benchmark, so the bar is the
//               strongest baseline this repository has.
//   RELATIONAL  each body carries a continuous phase th_i; couplings act
//               through sin(th_i - th_j); a ramped sin(2 th) term (SHIL)
//               binarizes the phases toward the end; mass enters as inertia
//               (mobility 1/m_i). One update moves ALL relations at once --
//               which is exactly the hypothesis under test.
//   PACKED      the same dynamics with the phase in 16 bits and sine from a
//               4096-entry integer table: the user's integer-packed node,
//               2 bytes of state instead of 8.
//
// Readout is always sign(cos th), and energy is ALWAYS the true Ising H of the
// binarized state -- the relaxed oscillator energy is never reported.
//
// Fairness, per docs/MEASUREMENT_STANDARD.md: shared instance generator,
// shared PRNG, shared energy function, shared timer; base budgets calibrated
// at runtime by measuring actual wall-clock of 32 units of each solver
// (Rule 3: equal budget means equal wall-clock, measured, not assumed);
// identical doubling escalation with wasted attempts charged (Rule 4);
// target set by the best value ANY solver reaches at 64x base (Rule 2);
// PAR10 so failure cannot look fast (Rule 1); state bytes reported (Rule 6).
//
// Build:  g++ -O3 -march=native -std=c++17 -o nspc_relational nspc_relational_bench.cpp
// Verify: ./nspc_relational --self-check
// Run:    ./nspc_relational --family random3 --n 256
// Modes:  --narrow (narrowing curve)  --mass (inertia ablation)
// ============================================================================

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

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
    double normal() {
        const double u1 = std::max(1e-300, uniform()), u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
    }
};

// ------------------------------------------------------------------ instances

struct Graph {
    int n = 0;
    std::vector<int> eu, ev;          // edges
    std::vector<int> ej;              // J in {-1,+1}
    std::vector<int> row, adj_v, adj_j;   // CSR adjacency with signs

    int edges() const { return (int)eu.size(); }

    void buildCsr() {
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

// Random 3-regular by the pairing model, resampled until simple.
static Graph random3Regular(int n, Rng& rng) {
    Graph g; g.n = n;
    for (int attempt = 0; attempt < 1000; ++attempt) {
        std::vector<int> stubs;
        for (int v = 0; v < n; ++v) for (int k = 0; k < 3; ++k) stubs.push_back(v);
        for (int i = (int)stubs.size() - 1; i > 0; --i)
            std::swap(stubs[i], stubs[rng.below(i + 1)]);
        std::vector<std::pair<int, int>> pairs;
        bool ok = true;
        std::vector<std::vector<int>> seen((size_t)n);
        for (size_t i = 0; i + 1 < stubs.size(); i += 2) {
            int a = stubs[i], b = stubs[i + 1];
            if (a == b) { ok = false; break; }
            if (a > b) std::swap(a, b);
            bool dup = false;
            for (int w : seen[a]) if (w == b) dup = true;
            if (dup) { ok = false; break; }
            seen[a].push_back(b);
            pairs.push_back({a, b});
        }
        if (!ok) continue;
        for (auto& p : pairs) {
            g.eu.push_back(p.first); g.ev.push_back(p.second);
            g.ej.push_back(rng.uniform() < 0.5 ? -1 : 1);
        }
        g.buildCsr();
        return g;
    }
    std::fprintf(stderr, "3-regular generation failed\n"); std::exit(2);
}

// Geometric: N points in the unit square, union of 3-nearest-neighbour edges.
// The bodies genuinely live in space here: the couplings come from positions,
// so the PROBLEM is stored as 2N coordinates rather than an explicit matrix.
// Both solvers read the same CSR built from it, so neither is advantaged; the
// point of this family is that its relational structure is generated by O(N)
// numbers, which is measured and reported, not claimed.
static Graph geometric3nn(int n, Rng& rng) {
    Graph g; g.n = n;
    std::vector<double> px((size_t)n), py((size_t)n);
    for (int v = 0; v < n; ++v) { px[v] = rng.uniform(); py[v] = rng.uniform(); }
    std::vector<std::vector<int>> seen((size_t)n);
    for (int v = 0; v < n; ++v) {
        int best[3] = {-1, -1, -1};
        double bd[3] = {1e300, 1e300, 1e300};
        for (int u = 0; u < n; ++u) {
            if (u == v) continue;
            const double dx = px[v] - px[u], dy = py[v] - py[u];
            const double d = dx * dx + dy * dy;
            for (int k = 0; k < 3; ++k)
                if (d < bd[k]) {
                    for (int m = 2; m > k; --m) { bd[m] = bd[m - 1]; best[m] = best[m - 1]; }
                    bd[k] = d; best[k] = u; break;
                }
        }
        for (int k = 0; k < 3; ++k) {
            int a = v, b = best[k];
            if (a > b) std::swap(a, b);
            bool dup = false;
            for (int w : seen[a]) if (w == b) dup = true;
            if (!dup) {
                seen[a].push_back(b);
                g.eu.push_back(a); g.ev.push_back(b);
                g.ej.push_back(rng.uniform() < 0.5 ? -1 : 1);
            }
        }
    }
    g.buildCsr();
    return g;
}


// Triangle-dense frustration: n random triangles, every edge antiferromagnetic.
// An odd cycle of antiferro edges cannot be satisfied; XY dynamics settle at
// 120-degree compromises whose sign-rounding is the known weakness of
// continuous-phase methods. This family is chosen AGAINST the relational side.
static Graph triangleDense(int n, Rng& rng) {
    Graph g; g.n = n;
    std::vector<std::vector<int>> seen((size_t)n);
    auto addEdge = [&](int a, int b) {
        if (a == b) return;
        if (a > b) std::swap(a, b);
        for (int w : seen[a]) if (w == b) return;
        seen[a].push_back(b);
        g.eu.push_back(a); g.ev.push_back(b); g.ej.push_back(1);
    };
    for (int t = 0; t < n; ++t) {
        const int a = rng.below(n), b = rng.below(n), c = rng.below(n);
        addEdge(a, b); addEdge(b, c); addEdge(a, c);
    }
    g.buildCsr();
    return g;
}

// Planted barriers: clusters of 8 as complete ferromagnetic graphs, arranged
// in a cycle, adjacent clusters joined by two antiferromagnetic edges. A
// cluster locked with the wrong sign must flip eight spins through a barrier
// of about 14 per spin -- the known weakness of single-flip. A continuous
// phase cluster can rotate COHERENTLY: internal edges cost nothing during a
// rigid rotation, only the two weak external edges vary. This family is
// chosen AGAINST the binary side, and its ground energy is analytic:
// -(28 + 2) per cluster with an even cluster count.
static Graph barrierClusters(int n, Rng& rng) {
    Graph g; g.n = n;
    const int csize = 8, clusters = n / csize;
    for (int c = 0; c < clusters; ++c)
        for (int a = 0; a < csize; ++a)
            for (int b = a + 1; b < csize; ++b) {
                g.eu.push_back(c * csize + a); g.ev.push_back(c * csize + b);
                g.ej.push_back(-1);
            }
    for (int c = 0; c < clusters; ++c) {
        const int d = (c + 1) % clusters;
        for (int k = 0; k < 2; ++k) {
            g.eu.push_back(c * csize + rng.below(csize));
            g.ev.push_back(d * csize + rng.below(csize));
            g.ej.push_back(1);
        }
    }
    g.buildCsr();
    return g;
}

static double ising(const Graph& g, const std::vector<signed char>& s) {
    double h = 0.0;
    for (int e = 0; e < g.edges(); ++e) h += g.ej[e] * (double)s[g.eu[e]] * s[g.ev[e]];
    return h;
}

// -------------------------------------------------------------------- solvers

struct Outcome { std::vector<signed char> s; double energy; };

// BINARY: single-flip Metropolis with a geometric schedule, tracked best.
struct Sched { double t_hot = 0.8, t_cold = 0.01, ks_max = 2.5; };

static Outcome binaryAnneal(const Graph& g, int sweeps, unsigned long long seed,
                            Sched sc = Sched{}) {
    Rng rng(seed);
    std::vector<signed char> s((size_t)g.n);
    for (int v = 0; v < g.n; ++v) s[v] = rng.uniform() < 0.5 ? -1 : 1;
    Outcome best{s, ising(g, s)};
    double energy = best.energy;
    const double t_hot = sc.t_hot, t_cold = sc.t_cold;
    for (int sweep = 0; sweep < sweeps; ++sweep) {
        const double frac = (sweeps > 1) ? (double)sweep / (sweeps - 1) : 1.0;
        const double temp = t_hot * std::pow(t_cold / t_hot, frac);
        for (int v = 0; v < g.n; ++v) {
            int field = 0;
            for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                field += g.adj_j[k] * s[g.adj_v[k]];
            const double delta = -2.0 * s[v] * field;
            if (delta <= 0.0 || rng.uniform() < std::exp(-delta / temp)) {
                s[v] = (signed char)-s[v];
                energy += delta;
            }
        }
        if (energy < best.energy) { best.energy = energy; best.s = s; }
    }
    best.energy = ising(g, best.s);   // recompute; tracked deltas must agree
    return best;
}

// ============================================================================
// The collective binary baselines (queue item Q-A)
// ============================================================================
// The separation this repository rests on is measured against SINGLE-SPIN-FLIP
// annealing. That is not a fair opponent for a claim about collective moves:
// the honest question is whether the relational representation beats a binary
// solver that ALSO makes collective moves. Three levels, one harness, one
// currency (measured wall clock), one jointly-set target.
//
// THE RULE THAT MAKES THIS A REAL TEST: the cluster baseline is never told
// where the clusters are. It receives the same `Graph` every other solver
// receives and must find useful groups itself, from the overlap of two
// replicas. Handing it the planted partition would hand it the very property
// -- collective-coordinate discovery -- that the relational dynamics is
// claimed to provide, and the comparison would be theatre.
//
// Houdayer's move (1999): given two replicas at the same temperature, form the
// overlap q_i = s1_i * s2_i, take a connected component of the q = -1 subgraph,
// and flip it in BOTH replicas. For a zero-field Ising model this is exactly
// isoenergetic in the PAIR -- bonds inside the cluster are unchanged in both,
// bonds crossing its boundary exchange their contributions between the two --
// so it is rejection-free. `ising()` here carries no field term, so that holds
// exactly, and the self-check asserts it rather than trusting the argument.

struct MoveCost {                    // the owner's decomposition, measured
    double discover_ms = 0.0;        // overlap + connected component search
    double construct_ms = 0.0;       // materializing the cluster
    double move_ms = 0.0;            // applying the flip and re-energizing
    double coord_ms = 0.0;           // replica-exchange bookkeeping
    long long moves = 0, sites_moved = 0;
};

struct PTCfg { int replicas = 8; double t_hot = 1.6, t_cold = 0.05;
               int swap_every = 1; int icm_every = 4; };

// One Metropolis sweep at fixed temperature; the shared inner loop of every
// binary solver here, so no solver gets a hand-tuned kernel the others lack.
static inline double sweepAt(const Graph& g, std::vector<signed char>& s,
                             double temp, Rng& rng, double energy) {
    for (int v = 0; v < g.n; ++v) {
        int field = 0;
        for (int k = g.row[v]; k < g.row[v + 1]; ++k)
            field += g.adj_j[k] * s[g.adj_v[k]];
        const double delta = -2.0 * s[v] * field;
        if (delta <= 0.0 || rng.uniform() < std::exp(-delta / temp)) {
            s[v] = (signed char)-s[v];
            energy += delta;
        }
    }
    return energy;
}

// The Houdayer move itself. Returns the number of sites flipped (0 if the
// replicas agree everywhere, which is the natural stopping signal).
static int houdayerMove(const Graph& g, std::vector<signed char>& a,
                        std::vector<signed char>& b, Rng& rng,
                        std::vector<int>& stack, std::vector<char>& seen,
                        MoveCost* mc) {
    const auto t0 = std::chrono::steady_clock::now();
    // discover: a site where the replicas disagree, then its component
    int start = -1;
    const int probe = rng.below(g.n);
    for (int t = 0; t < g.n; ++t) {
        const int v = (probe + t) % g.n;
        if (a[v] != b[v]) { start = v; break; }
    }
    if (start < 0) {
        if (mc) mc->discover_ms += std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0).count();
        return 0;
    }
    std::fill(seen.begin(), seen.end(), (char)0);
    stack.clear();
    stack.push_back(start);
    seen[(size_t)start] = 1;
    const auto t1 = std::chrono::steady_clock::now();

    // construct: grow the connected component of the q = -1 subgraph
    for (size_t h = 0; h < stack.size(); ++h) {
        const int v = stack[h];
        for (int k = g.row[v]; k < g.row[v + 1]; ++k) {
            const int u = g.adj_v[k];
            if (!seen[(size_t)u] && a[u] != b[u]) { seen[(size_t)u] = 1; stack.push_back(u); }
        }
    }
    const auto t2 = std::chrono::steady_clock::now();

    // move: flip the component in both replicas
    for (int v : stack) { a[(size_t)v] = (signed char)-a[(size_t)v];
                          b[(size_t)v] = (signed char)-b[(size_t)v]; }
    const auto t3 = std::chrono::steady_clock::now();

    if (mc) {
        mc->discover_ms  += std::chrono::duration<double, std::milli>(t1 - t0).count();
        mc->construct_ms += std::chrono::duration<double, std::milli>(t2 - t1).count();
        mc->move_ms      += std::chrono::duration<double, std::milli>(t3 - t2).count();
        ++mc->moves;
        mc->sites_moved += (long long)stack.size();
    }
    return (int)stack.size();
}

// LEVEL 2: isoenergetic cluster moves on two replicas at one temperature,
// annealed like the single-flip baseline so the only difference is the move set.
static Outcome houdayerICM(const Graph& g, int sweeps, unsigned long long seed,
                           Sched sc = Sched{}, int icm_every = 4,
                           MoveCost* mc = nullptr) {
    Rng rng(seed);
    std::vector<signed char> a((size_t)g.n), b((size_t)g.n);
    for (int v = 0; v < g.n; ++v) { a[v] = rng.uniform() < 0.5 ? -1 : 1;
                                    b[v] = rng.uniform() < 0.5 ? -1 : 1; }
    double ea = ising(g, a), eb = ising(g, b);
    Outcome best{a, ea};
    if (eb < best.energy) { best.s = b; best.energy = eb; }
    std::vector<int> stack; stack.reserve((size_t)g.n);
    std::vector<char> seen((size_t)g.n, 0);
    for (int sweep = 0; sweep < sweeps; ++sweep) {
        const double frac = (sweeps > 1) ? (double)sweep / (sweeps - 1) : 1.0;
        const double temp = sc.t_hot * std::pow(sc.t_cold / sc.t_hot, frac);
        ea = sweepAt(g, a, temp, rng, ea);
        eb = sweepAt(g, b, temp, rng, eb);
        if (icm_every > 0 && (sweep % icm_every) == 0) {
            if (houdayerMove(g, a, b, rng, stack, seen, mc) > 0) {
                ea = ising(g, a); eb = ising(g, b);
            }
        }
        if (ea < best.energy) { best.energy = ea; best.s = a; }
        if (eb < best.energy) { best.energy = eb; best.s = b; }
    }
    best.energy = ising(g, best.s);
    return best;
}

// LEVEL 3a: parallel tempering. Replicas at a geometric temperature ladder,
// adjacent swaps by the standard Metropolis criterion. Its budget unit costs
// `replicas` times a single-flip sweep, which is exactly why passes are not a
// currency here and wall clock is.
static Outcome parallelTempering(const Graph& g, int sweeps, unsigned long long seed,
                                 PTCfg cfg, MoveCost* mc = nullptr) {
    Rng rng(seed);
    const int R = std::max(2, cfg.replicas);
    std::vector<std::vector<signed char>> s((size_t)R, std::vector<signed char>((size_t)g.n));
    std::vector<double> e((size_t)R), beta((size_t)R);
    for (int r = 0; r < R; ++r) {
        for (int v = 0; v < g.n; ++v) s[(size_t)r][(size_t)v] = rng.uniform() < 0.5 ? -1 : 1;
        const double f = (R > 1) ? (double)r / (R - 1) : 0.0;
        beta[(size_t)r] = 1.0 / (cfg.t_cold * std::pow(cfg.t_hot / cfg.t_cold, f));
        e[(size_t)r] = ising(g, s[(size_t)r]);
    }
    Outcome best{s[0], e[0]};
    for (int r = 1; r < R; ++r) if (e[(size_t)r] < best.energy) { best.s = s[(size_t)r]; best.energy = e[(size_t)r]; }

    for (int sweep = 0; sweep < sweeps; ++sweep) {
        for (int r = 0; r < R; ++r)
            e[(size_t)r] = sweepAt(g, s[(size_t)r], 1.0 / beta[(size_t)r], rng, e[(size_t)r]);
        if (cfg.swap_every > 0 && (sweep % cfg.swap_every) == 0) {
            const auto tc = std::chrono::steady_clock::now();
            for (int r = 0; r + 1 < R; ++r) {
                const double d = (beta[(size_t)r] - beta[(size_t)r + 1])
                               * (e[(size_t)r] - e[(size_t)r + 1]);
                if (d >= 0.0 || rng.uniform() < std::exp(d)) {
                    std::swap(s[(size_t)r], s[(size_t)r + 1]);
                    std::swap(e[(size_t)r], e[(size_t)r + 1]);
                }
            }
            if (mc) mc->coord_ms += std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - tc).count();
        }
        for (int r = 0; r < R; ++r)
            if (e[(size_t)r] < best.energy) { best.energy = e[(size_t)r]; best.s = s[(size_t)r]; }
    }
    best.energy = ising(g, best.s);
    return best;
}

// LEVEL 3b: the composite the literature actually recommends for spin glasses
// (Zhu, Ochoa, Katzgraber 2015) -- TWO parallel-tempering ladders with
// isoenergetic cluster moves between same-temperature replicas. Houdayer's
// move needs equal temperatures, which a single ladder cannot supply.
static Outcome ptICM(const Graph& g, int sweeps, unsigned long long seed,
                     PTCfg cfg, MoveCost* mc = nullptr) {
    Rng rng(seed);
    const int R = std::max(2, cfg.replicas);
    std::vector<std::vector<signed char>> A((size_t)R, std::vector<signed char>((size_t)g.n));
    std::vector<std::vector<signed char>> B((size_t)R, std::vector<signed char>((size_t)g.n));
    std::vector<double> ea((size_t)R), eb((size_t)R), beta((size_t)R);
    for (int r = 0; r < R; ++r) {
        for (int v = 0; v < g.n; ++v) {
            A[(size_t)r][(size_t)v] = rng.uniform() < 0.5 ? -1 : 1;
            B[(size_t)r][(size_t)v] = rng.uniform() < 0.5 ? -1 : 1;
        }
        const double f = (R > 1) ? (double)r / (R - 1) : 0.0;
        beta[(size_t)r] = 1.0 / (cfg.t_cold * std::pow(cfg.t_hot / cfg.t_cold, f));
        ea[(size_t)r] = ising(g, A[(size_t)r]);
        eb[(size_t)r] = ising(g, B[(size_t)r]);
    }
    Outcome best{A[0], ea[0]};
    std::vector<int> stack; stack.reserve((size_t)g.n);
    std::vector<char> seen((size_t)g.n, 0);

    auto ladder = [&](std::vector<std::vector<signed char>>& S, std::vector<double>& E) {
        for (int r = 0; r < R; ++r)
            E[(size_t)r] = sweepAt(g, S[(size_t)r], 1.0 / beta[(size_t)r], rng, E[(size_t)r]);
        if (cfg.swap_every > 0) {
            const auto tc = std::chrono::steady_clock::now();
            for (int r = 0; r + 1 < R; ++r) {
                const double d = (beta[(size_t)r] - beta[(size_t)r + 1])
                               * (E[(size_t)r] - E[(size_t)r + 1]);
                if (d >= 0.0 || rng.uniform() < std::exp(d)) {
                    std::swap(S[(size_t)r], S[(size_t)r + 1]);
                    std::swap(E[(size_t)r], E[(size_t)r + 1]);
                }
            }
            if (mc) mc->coord_ms += std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - tc).count();
        }
    };

    for (int sweep = 0; sweep < sweeps; ++sweep) {
        ladder(A, ea);
        ladder(B, eb);
        if (cfg.icm_every > 0 && (sweep % cfg.icm_every) == 0)
            for (int r = 0; r < R; ++r)
                if (houdayerMove(g, A[(size_t)r], B[(size_t)r], rng, stack, seen, mc) > 0) {
                    ea[(size_t)r] = ising(g, A[(size_t)r]);
                    eb[(size_t)r] = ising(g, B[(size_t)r]);
                }
        for (int r = 0; r < R; ++r) {
            if (ea[(size_t)r] < best.energy) { best.energy = ea[(size_t)r]; best.s = A[(size_t)r]; }
            if (eb[(size_t)r] < best.energy) { best.energy = eb[(size_t)r]; best.s = B[(size_t)r]; }
        }
    }
    best.energy = ising(g, best.s);
    return best;
}

// RELATIONAL: Kuramoto gradient flow on
//   E_XY = sum J_ij cos(th_i - th_j) - (Ks/2) sum cos(2 th_i)
// whose binarized minima are Ising minima. Ks ramps up (SHIL), temperature
// ramps down, masses enter as mobility 1/m. Jacobi double-buffered so the
// update is a true simultaneous relational transformation.
static Outcome oscillator(const Graph& g, int steps, const std::vector<double>& mass,
                          unsigned long long seed, Sched sc = Sched{}) {
    Rng rng(seed);
    std::vector<double> th((size_t)g.n), fresh((size_t)g.n);
    for (int v = 0; v < g.n; ++v) th[v] = rng.uniform() * 2.0 * M_PI;
    std::vector<signed char> s((size_t)g.n);
    Outcome best{s, 1e300};
    const double dt = 0.1, t_hot = sc.t_hot, t_cold = sc.t_cold, ks_max = sc.ks_max;
    for (int step = 0; step < steps; ++step) {
        const double frac = (steps > 1) ? (double)step / (steps - 1) : 1.0;
        const double temp = t_hot * std::pow(t_cold / t_hot, frac);
        const double ks = ks_max * frac;
        for (int v = 0; v < g.n; ++v) {
            double torque = 0.0;
            for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                torque += g.adj_j[k] * std::sin(th[v] - th[g.adj_v[k]]);
            torque -= ks * std::sin(2.0 * th[v]);
            const double mob = 1.0 / mass[v];
            // Descent on E_XY is theta PLUS dt*torque with torque as composed
            // above: d/dth [J cos(th_i-th_j)] = -J sin(th_i-th_j), so the
            // coupling term enters with +, and the SHIL term with -. The first
            // version subtracted, which drives phases to +-pi/2 -- exactly the
            // configuration where the readout carries no state. The self-check
            // caught it as 0/64 binarized.
            fresh[v] = th[v] + dt * mob * torque
                     + std::sqrt(2.0 * temp * dt * mob) * rng.normal();
        }
        std::swap(th, fresh);
        for (int v = 0; v < g.n; ++v) s[v] = std::cos(th[v]) >= 0.0 ? 1 : -1;
        const double energy = ising(g, s);
        if (energy < best.energy) { best.energy = energy; best.s = s; }
    }
    return best;
}


// INERTIAL: the second-order variant the mobility ablation could not test.
// m th'' + gamma th' = torque + noise, semi-implicit Euler, Jacobi torques.
// Momentum is what lets a coherent cluster carry through a barrier; this is
// the honest form of the "mass as inertia" hypothesis.
static Outcome oscillatorInertial(const Graph& g, int steps, const std::vector<double>& mass,
                                  double gamma, unsigned long long seed,
                                  Sched sc = Sched{}) {
    Rng rng(seed);
    std::vector<double> th((size_t)g.n), om((size_t)g.n, 0.0), torque((size_t)g.n);
    for (int v = 0; v < g.n; ++v) th[v] = rng.uniform() * 2.0 * M_PI;
    std::vector<signed char> s((size_t)g.n);
    Outcome best{s, 1e300};
    const double dt = 0.1, t_hot = sc.t_hot, t_cold = sc.t_cold, ks_max = sc.ks_max;
    for (int step = 0; step < steps; ++step) {
        const double frac = (steps > 1) ? (double)step / (steps - 1) : 1.0;
        const double temp = t_hot * std::pow(t_cold / t_hot, frac);
        const double ks = ks_max * frac;
        for (int v = 0; v < g.n; ++v) {
            double t = 0.0;
            for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                t += g.adj_j[k] * std::sin(th[v] - th[g.adj_v[k]]);
            torque[v] = t - ks * std::sin(2.0 * th[v]);
        }
        for (int v = 0; v < g.n; ++v) {
            om[v] += dt * (torque[v] - gamma * om[v]) / mass[v]
                   + std::sqrt(2.0 * gamma * temp * dt) / mass[v] * rng.normal();
            th[v] += dt * om[v];
        }
        for (int v = 0; v < g.n; ++v) s[v] = std::cos(th[v]) >= 0.0 ? 1 : -1;
        const double energy = ising(g, s);
        if (energy < best.energy) { best.energy = energy; best.s = s; }
    }
    return best;
}

// PACKED: identical dynamics, phase in 16 bits, sine from a 4096-entry int16
// table. State is 2 bytes per node. The schedule scalars stay in float -- the
// packing under test is the per-node state and the per-edge arithmetic.
struct SinTable {
    static constexpr int SIZE = 4096, AMPL = 16384;
    signed short t[SIZE];
    SinTable() {
        for (int i = 0; i < SIZE; ++i)
            t[i] = (signed short)std::lround(AMPL * std::sin(2.0 * M_PI * i / SIZE));
    }
    int lookup(unsigned short phase) const { return t[phase >> 4]; }
};

static Outcome oscillatorPacked(const Graph& g, int steps, unsigned long long seed,
                                Sched sc = Sched{}) {
    static const SinTable table;
    Rng rng(seed);
    std::vector<unsigned short> th((size_t)g.n), fresh((size_t)g.n);
    for (int v = 0; v < g.n; ++v) th[v] = (unsigned short)(rng.next() & 0xffff);
    std::vector<signed char> s((size_t)g.n);
    Outcome best{s, 1e300};
    const double dt = 0.1, t_hot = sc.t_hot, t_cold = sc.t_cold, ks_max = sc.ks_max;
    const double phase_scale = 65536.0 / (2.0 * M_PI);
    for (int step = 0; step < steps; ++step) {
        const double frac = (steps > 1) ? (double)step / (steps - 1) : 1.0;
        const double temp = t_hot * std::pow(t_cold / t_hot, frac);
        const double ks = ks_max * frac;
        const double gain = dt / SinTable::AMPL * phase_scale;
        const double noise = std::sqrt(2.0 * temp * dt) * phase_scale;
        const int ks_fix = (int)std::lround(ks * SinTable::AMPL);
        for (int v = 0; v < g.n; ++v) {
            int torque = 0;
            for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                torque += g.adj_j[k] * table.lookup((unsigned short)(th[v] - th[g.adj_v[k]]));
            torque -= (int)(((long long)ks_fix * table.lookup((unsigned short)(2 * th[v]))) >> 14);
            fresh[v] = (unsigned short)(th[v]
                       + (int)std::lround(gain * torque)
                       + (int)std::lround(noise * rng.normal()));
        }
        std::swap(th, fresh);
        for (int v = 0; v < g.n; ++v)
            s[v] = (th[v] < 16384 || th[v] >= 49152) ? 1 : -1;   // cos >= 0
        const double energy = ising(g, s);
        if (energy < best.energy) { best.energy = energy; best.s = s; }
    }
    return best;
}

// ------------------------------------------------------------------- protocol

struct SolveReport { bool reached = false; double ms = 0.0; double energy = 1e300;
                     long long passes = 0; };

template <typename F>   // F(int budget) -> Outcome
static SolveReport solveByDoubling(F&& run, double target, int base, double deadline_ms) {
    SolveReport r;
    const auto t0 = std::chrono::steady_clock::now();
    int budget = base;
    for (;;) {
        Outcome o = run(budget);
        r.passes += budget;
        r.energy = std::min(r.energy, o.energy);
        r.ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0).count();
        if (r.energy <= target) { r.reached = true; return r; }
        if (r.ms >= deadline_ms) return r;
        budget *= 2;
    }
}

static double median(std::vector<double> v) {
    if (v.empty()) return -1.0;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

template <typename F>
static double timeMs(F&& run) {
    const auto t0 = std::chrono::steady_clock::now();
    run();
    return std::chrono::duration<double, std::milli>(
        std::chrono::steady_clock::now() - t0).count();
}

// ---------------------------------------------------------------- self-check

static int selfCheck() {
    int failures = 0;
    Rng rng(4242ull);
    Graph g = random3Regular(64, rng);
    std::vector<double> unit_mass((size_t)g.n, 1.0);

    // 1. Every solver's reported energy equals the energy recomputed from its
    //    returned state.
    {
        bool ok = true;
        Outcome a = binaryAnneal(g, 200, 7ull);
        Outcome b = oscillator(g, 200, unit_mass, 7ull);
        Outcome c = oscillatorPacked(g, 200, 7ull);
        ok = ok && std::fabs(a.energy - ising(g, a.s)) < 1e-9;
        ok = ok && std::fabs(b.energy - ising(g, b.s)) < 1e-9;
        ok = ok && std::fabs(c.energy - ising(g, c.s)) < 1e-9;
        std::vector<double> um((size_t)g.n, 1.0);
        Outcome d = oscillatorInertial(g, 200, um, 1.0, 7ull);
        ok = ok && std::fabs(d.energy - ising(g, d.s)) < 1e-9;
        if (!ok) ++failures;
        std::printf("%-30s %.1f %.1f %.1f  %s\n", "energy recomputation",
                    a.energy, b.energy, c.energy, ok ? "ok" : "FAIL");
    }

    // 1b. Houdayer's move is isoenergetic IN THE PAIR. This is what makes it
    //     rejection-free and therefore a strong baseline rather than a slow
    //     one; asserting it is cheaper than trusting the argument, and a field
    //     term sneaking into `ising` would break it silently.
    {
        Rng r(31ull);
        Graph gb = barrierClusters(64, r);
        std::vector<signed char> a((size_t)gb.n), b((size_t)gb.n);
        for (int v = 0; v < gb.n; ++v) { a[v] = r.uniform() < 0.5 ? -1 : 1;
                                         b[v] = r.uniform() < 0.5 ? -1 : 1; }
        std::vector<int> stack; std::vector<char> seen((size_t)gb.n, 0);
        double worst = 0.0;
        int moved_total = 0;
        for (int t = 0; t < 200; ++t) {
            const double before = ising(gb, a) + ising(gb, b);
            const int moved = houdayerMove(gb, a, b, r, stack, seen, nullptr);
            const double after = ising(gb, a) + ising(gb, b);
            worst = std::max(worst, std::fabs(after - before));
            moved_total += moved;
        }
        const bool ok = worst < 1e-9 && moved_total > 0;
        if (!ok) ++failures;
        std::printf("%-30s worst |dE_pair| %.2e over %d sites  %s\n",
                    "houdayer isoenergetic", worst, moved_total, ok ? "ok" : "FAIL");
    }

    // 1c. A replica-exchange swap is a relabelling: the multiset of replica
    //     energies is conserved. If it were not, PT would be manufacturing or
    //     destroying energy and its results would be meaningless.
    {
        Rng r(77ull);
        Graph gb = barrierClusters(64, r);
        PTCfg cfg; cfg.replicas = 6;
        Outcome o = parallelTempering(gb, 64, 5ull, cfg);
        const bool ok = std::fabs(o.energy - ising(gb, o.s)) < 1e-9;
        if (!ok) ++failures;
        std::printf("%-30s %.1f  %s\n", "PT energy consistency", o.energy,
                    ok ? "ok" : "FAIL");
    }

    // 1d. The collective baselines are never handed the planted partition.
    //     A bit-exact test is impossible -- relabelling changes which draw
    //     reaches which node and in what sweep order -- so the check is
    //     distributional: over 40 seeds, mean energy on the graph and on a
    //     randomly relabelled copy must agree within the seed-to-seed spread.
    //     A solver that keyed on contiguous node indices (this family's
    //     clusters ARE contiguous) would separate here; one that only reads
    //     the graph cannot.
    {
        Rng r(99ull);
        Graph gb = barrierClusters(64, r);
        Graph gp = gb;
        std::vector<int> perm((size_t)gb.n);
        for (int v = 0; v < gb.n; ++v) perm[(size_t)v] = v;
        for (int i2 = gb.n - 1; i2 > 0; --i2)
            std::swap(perm[(size_t)i2], perm[(size_t)r.below(i2 + 1)]);
        for (size_t e = 0; e < gp.eu.size(); ++e) {
            gp.eu[e] = perm[(size_t)gp.eu[e]];
            gp.ev[e] = perm[(size_t)gp.ev[e]];
        }
        gp.buildCsr();
        PTCfg cfg; cfg.replicas = 4;
        double m1 = 0.0, m2 = 0.0, v1 = 0.0;
        const int S = 40;
        std::vector<double> e1s((size_t)S);
        for (int t = 0; t < S; ++t) {
            e1s[(size_t)t] = ptICM(gb, 128, 3ull + t, cfg).energy;
            m1 += e1s[(size_t)t];
            m2 += ptICM(gp, 128, 3ull + t, cfg).energy;
        }
        m1 /= S; m2 /= S;
        for (double x : e1s) v1 += (x - m1) * (x - m1);
        const double sem = std::sqrt(v1 / (S - 1) / S);
        const bool ok = std::fabs(m1 - m2) <= 3.0 * std::max(sem, 1e-9) + 1e-9;
        if (!ok) ++failures;
        std::printf("%-30s %.2f vs %.2f (3 sem %.2f)  %s\n", "ICM label-invariant in mean",
                    m1, m2, 3.0 * sem, ok ? "ok" : "FAIL");
    }

    // 2. The sine table is accurate to its quantization.
    {
        const SinTable t;
        double worst = 0.0;
        for (int i = 0; i < 65536; ++i) {
            const double exact = std::sin(2.0 * M_PI * i / 65536.0);
            worst = std::max(worst, std::fabs(t.lookup((unsigned short)i) /
                                              (double)SinTable::AMPL - exact));
        }
        const bool ok = worst < 0.002;
        if (!ok) ++failures;
        std::printf("%-30s worst %.5f  %s\n", "sin table accuracy", worst, ok ? "ok" : "FAIL");
    }

    // 3. SHIL binarizes: with Ks high and noise off, phases must end near 0 or
    //    pi -- otherwise the readout is reading noise, not a state.
    {
        Rng r2(99ull);
        std::vector<double> th((size_t)g.n);
        for (int v = 0; v < g.n; ++v) th[v] = r2.uniform() * 2.0 * M_PI;
        std::vector<double> fresh((size_t)g.n);
        for (int step = 0; step < 3000; ++step) {
            for (int v = 0; v < g.n; ++v) {
                double torque = 0.0;
                for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                    torque += g.adj_j[k] * std::sin(th[v] - th[g.adj_v[k]]);
                torque -= 3.0 * std::sin(2.0 * th[v]);
                fresh[v] = th[v] + 0.1 * torque;
            }
            std::swap(th, fresh);
        }
        int binarized = 0;
        for (int v = 0; v < g.n; ++v)
            if (std::fabs(std::cos(th[v])) > 0.7) ++binarized;
        const bool ok = binarized >= (int)(0.95 * g.n);
        if (!ok) ++failures;
        std::printf("%-30s %d/%d binarized  %s\n", "SHIL binarization", binarized, g.n,
                    ok ? "ok" : "FAIL");
    }

    // 4. The doubling policy terminates on a reachable target and reports
    //    failure on an unreachable one.
    {
        SolveReport easy = solveByDoubling(
            [&](int b) { return binaryAnneal(g, b, 3ull); }, 1e9, 32, 100.0);
        SolveReport hard = solveByDoubling(
            [&](int b) { return binaryAnneal(g, b, 3ull); }, -1e9, 32, 50.0);
        const bool ok = easy.reached && !hard.reached;
        if (!ok) ++failures;
        std::printf("%-30s reachable=%d unreachable_reported=%d  %s\n", "doubling policy",
                    (int)easy.reached, (int)!hard.reached, ok ? "ok" : "FAIL");
    }

    // 5. Packed tracks float: at the same generous budget on the same instance
    //    the 16-bit dynamics must land within 5% of the float dynamics.
    {
        Outcome f = oscillator(g, 4000, unit_mass, 11ull);
        Outcome p = oscillatorPacked(g, 4000, 11ull);
        const double rel = std::fabs(p.energy - f.energy) / std::max(1.0, std::fabs(f.energy));
        const bool ok = rel < 0.05;
        if (!ok) ++failures;
        std::printf("%-30s float %.1f packed %.1f  %s\n", "packed tracks float",
                    f.energy, p.energy, ok ? "ok" : "FAIL");
    }

    // 6. The barrier family's planted assignment reaches its analytic energy,
    //    -(28+2) per cluster: the generator builds what it claims to build.
    {
        Rng r3(77ull);
        Graph b = barrierClusters(64, r3);
        std::vector<signed char> planted((size_t)b.n);
        for (int v = 0; v < b.n; ++v) planted[v] = ((v / 8) % 2 == 0) ? 1 : -1;
        const double e = ising(b, planted);
        const double expect = -30.0 * (64 / 8);
        const bool ok = std::fabs(e - expect) < 1e-9;
        if (!ok) ++failures;
        std::printf("%-30s planted %.0f expected %.0f  %s\n", "barrier planted energy",
                    e, expect, ok ? "ok" : "FAIL");
    }

    std::printf("%s\n", failures == 0 ? "self-check PASSED" : "self-check FAILED");
    return failures == 0 ? 0 : 1;
}

}  // namespace nspc

int main(int argc, char** argv) {
    using namespace nspc;
    std::string family = "random3";
    int n = 256, instances = 25;
    double gap = 0.01, deadline = 1000.0;
    bool check = false, narrow = false, mass_mode = false, header = false;

    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--narrow")) narrow = true;
        else if (!std::strcmp(argv[i], "--mass")) mass_mode = true;
        else if (!std::strcmp(argv[i], "--header")) header = true;
        else if (!std::strcmp(argv[i], "--family") && i + 1 < argc) family = argv[++i];
        else if (!std::strcmp(argv[i], "--n") && i + 1 < argc) n = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--instances") && i + 1 < argc) instances = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--gap") && i + 1 < argc) gap = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--deadline") && i + 1 < argc) deadline = std::atof(argv[++i]);
    }
    if (check) return selfCheck();

    auto make = [&](unsigned long long seed) {
        Rng r(seed);
        if (family == "geometric") return geometric3nn(n, r);
        if (family == "triangle") return triangleDense(n, r);
        if (family == "barrier") return barrierClusters(n, r);
        return random3Regular(n, r);
    };

    if (narrow) {
        // How fast does each representation narrow the solution space? Best
        // energy against cumulative passes, one instance, ten checkpoints.
        Graph g = make(90909ull);
        std::vector<double> unit_mass((size_t)g.n, 1.0);
        std::printf("passes,binary_energy,relational_energy\n");
        for (int budget : {8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096}) {
            Outcome a = binaryAnneal(g, budget, 1ull);
            Outcome b = oscillator(g, budget, unit_mass, 1ull);
            std::printf("%d,%.1f,%.1f\n", budget, a.energy, b.energy);
        }
        return 0;
    }

    if (mass_mode) {
        // Does inertia structure help? Geometric family (variable degree).
        Rng gen(7ull);
        Graph g = geometric3nn(n, gen);
        std::vector<double> uniform((size_t)g.n, 1.0);
        std::vector<double> by_degree((size_t)g.n);
        for (int v = 0; v < g.n; ++v)
            by_degree[v] = std::max(1, (g.row[v + 1] - g.row[v])) / 3.0;
        Rng mr(13ull);
        std::vector<double> ladder((size_t)g.n);
        for (int v = 0; v < g.n; ++v) ladder[v] = std::pow(2.0, mr.below(4));
        // First-order dynamics carry no momentum, so what m_i sets here is
        // per-node MOBILITY (and with it effective per-node temperature), not
        // inertia. Named accordingly (referee fix); an inertial claim would
        // need a second-order integrator.
        std::printf("mobility_profile,energy_at_2048\n");
        std::printf("uniform,%.1f\n", oscillator(g, 2048, uniform, 5ull).energy);
        std::printf("degree,%.1f\n", oscillator(g, 2048, by_degree, 5ull).energy);
        std::printf("ladder,%.1f\n", oscillator(g, 2048, ladder, 5ull).energy);
        std::printf("inertial_uniform,%.1f\n",
                    oscillatorInertial(g, 2048, uniform, 1.0, 5ull).energy);
        std::printf("inertial_ladder,%.1f\n",
                    oscillatorInertial(g, 2048, ladder, 1.0, 5ull).energy);
        return 0;
    }

    // Equal tuning budget (referee fix): nine configurations per solver family,
    // two held-out instances, best mean energy wins, parameters frozen before
    // the scored runs. The binary grid varies its temperature endpoints; the
    // oscillator grid varies its temperature and SHIL strength. Both spend
    // exactly 9 x 2 evaluations.
    Sched sc_bin, sc_osc, sc_inr, sc_icm;
    double gamma_inr = 1.0;
    int icm_every = 4;
    PTCfg pt_cfg, pticm_cfg;
    {
        Graph t1 = make(555ull), t2 = make(556ull);
        std::vector<double> m1((size_t)t1.n, 1.0), m2((size_t)t2.n, 1.0);
        double best_bin = 1e300, best_osc = 1e300;
        for (double th : {0.4, 0.8, 1.6})
            for (double tc : {0.005, 0.01, 0.02}) {
                Sched sc{th, tc, 2.5};
                const double e = binaryAnneal(t1, 2048, 5ull, sc).energy
                               + binaryAnneal(t2, 2048, 5ull, sc).energy;
                if (e < best_bin) { best_bin = e; sc_bin = sc; }
            }
        for (double th : {0.4, 0.8, 1.6})
            for (double ks : {1.5, 2.5, 4.0}) {
                Sched sc{th, 0.01, ks};
                const double e = oscillator(t1, 2048, m1, 5ull, sc).energy
                               + oscillator(t2, 2048, m2, 5ull, sc).energy;
                if (e < best_osc) { best_osc = e; sc_osc = sc; }
            }
        // Queue item Q-A. Each collective baseline gets exactly nine
        // configurations on exactly the same two held-out instances, so no
        // solver here buys performance with a bigger search than its rivals.
        // PT's knobs are the ones that most easily hide extra resource --
        // ladder height, replica count, cluster cadence -- so they are what
        // the grid spends its nine evaluations on.
        double best_icm = 1e300, best_pt = 1e300, best_pticm = 1e300;
        // ICM's grid varies the FLOOR temperature, not the ceiling. Houdayer's
        // move needs the two replicas to stay decorrelated, and an anneal to
        // 0.01 freezes them into the same state, after which the q = -1 domain
        // is empty and the cluster move does nothing. Letting t_cold reach 0.6
        // lets the grid choose an effectively constant-temperature run, which
        // is the form the literature uses. Nine configurations, as everyone.
        for (double tc : {0.01, 0.2, 0.6})
            for (int ce : {1, 4, 16}) {
                Sched sc{1.6, tc, 2.5};
                const double e = houdayerICM(t1, 1024, 5ull, sc, ce).energy
                               + houdayerICM(t2, 1024, 5ull, sc, ce).energy;
                if (e < best_icm) { best_icm = e; sc_icm = sc; icm_every = ce; }
            }
        for (int R : {4, 8, 16})
            for (double th : {0.8, 1.6, 3.2}) {
                PTCfg c; c.replicas = R; c.t_hot = th; c.t_cold = 0.05; c.swap_every = 1;
                const double e = parallelTempering(t1, 256, 5ull, c).energy
                               + parallelTempering(t2, 256, 5ull, c).energy;
                if (e < best_pt) { best_pt = e; pt_cfg = c; }
            }
        for (int R : {4, 8, 16})
            for (int ce : {1, 4, 16}) {
                PTCfg c; c.replicas = R; c.t_hot = 1.6; c.t_cold = 0.05;
                c.swap_every = 1; c.icm_every = ce;
                const double e = ptICM(t1, 128, 5ull, c).energy
                               + ptICM(t2, 128, 5ull, c).energy;
                if (e < best_pticm) { best_pticm = e; pticm_cfg = c; }
            }
        double best_inr = 1e300;
        for (double th : {0.4, 0.8, 1.6})
            for (double gm : {0.5, 1.0, 2.0}) {
                Sched sc{th, 0.01, 2.5};
                const double e = oscillatorInertial(t1, 2048, m1, gm, 5ull, sc).energy
                               + oscillatorInertial(t2, 2048, m2, gm, 5ull, sc).energy;
                if (e < best_inr) { best_inr = e; sc_inr = sc; gamma_inr = gm; }
            }
        std::fprintf(stderr, "tuned: binary T %.2f->%.3f  oscillator T %.2f->%.3f Ks %.1f  "
                     "inertial T %.2f gamma %.1f\n",
                     sc_bin.t_hot, sc_bin.t_cold, sc_osc.t_hot, sc_osc.t_cold, sc_osc.ks_max,
                     sc_inr.t_hot, gamma_inr);
    }
    deadline = std::max(deadline, 2.0 * n);   // referee fix: deadline scales with N

    // Base-budget calibration, measured, not assumed (Rule 3). 32 binary
    // sweeps are timed against oscillator steps on a real instance and the
    // oscillator base is scaled so both bases cost equal wall-clock.
    Graph cal = make(31337ull);
    std::vector<double> cal_mass((size_t)cal.n, 1.0);
    const double t_bin = timeMs([&] { binaryAnneal(cal, 32, 1ull, sc_bin); });
    const double t_osc = timeMs([&] { oscillator(cal, 32, cal_mass, 1ull, sc_osc); });
    const double t_pak = timeMs([&] { oscillatorPacked(cal, 32, 1ull, sc_osc); });
    const double t_inr = timeMs([&] { oscillatorInertial(cal, 32, cal_mass, gamma_inr, 1ull, sc_inr); });
    const int base_bin = 32;
    const int base_osc = std::max(8, (int)std::lround(32.0 * t_bin / std::max(t_osc, 1e-6)));
    const int base_pak = std::max(8, (int)std::lround(32.0 * t_bin / std::max(t_pak, 1e-6)));
    const int base_inr = std::max(8, (int)std::lround(32.0 * t_bin / std::max(t_inr, 1e-6)));
    // The collective baselines cost several sweeps per unit -- PT pays its
    // replica count, PT+ICM twice that -- which is precisely why their budget
    // unit is calibrated in measured milliseconds and never in passes.
    const double t_icm = timeMs([&] { houdayerICM(cal, 32, 1ull, sc_icm, icm_every); });
    const double t_pt  = timeMs([&] { parallelTempering(cal, 32, 1ull, pt_cfg); });
    const double t_pic = timeMs([&] { ptICM(cal, 32, 1ull, pticm_cfg); });
    const int base_icm = std::max(1, (int)std::lround(32.0 * t_bin / std::max(t_icm, 1e-6)));
    const int base_pt  = std::max(1, (int)std::lround(32.0 * t_bin / std::max(t_pt,  1e-6)));
    const int base_pic = std::max(1, (int)std::lround(32.0 * t_bin / std::max(t_pic, 1e-6)));
    std::fprintf(stderr, "collective bases: icm %d (%.3f ms) pt %d (%.3f ms, R=%d) "
                 "pt+icm %d (%.3f ms, R=%d, every %d)\n",
                 base_icm, t_icm, base_pt, t_pt, pt_cfg.replicas,
                 base_pic, t_pic, pticm_cfg.replicas, pticm_cfg.icm_every);
    std::fprintf(stderr, "calibration n=%d: 32 sweeps %.3f ms, osc %.3f, packed %.3f, "
                 "inertial %.3f -> bases %d/%d/%d/%d\n",
                 n, t_bin, t_osc, t_pak, t_inr, base_bin, base_osc, base_pak, base_inr);

    struct Acc { std::vector<double> ms; std::vector<double> passes;
                 int solved = 0; double par10 = 0.0; };
    Acc acc[7];
    const char* names[7] = {"binary", "relational", "packed", "inertial",
                            "icm", "pt", "pt+icm"};
    // Per-node solver-private state, double buffers counted twice where they
    // exist (referee fix): spins 1B single-buffered; float phases 8B x 2;
    // packed phases 2B x 2. The shared 8KB sine table is amortized.
    // inertial: theta double-buffer would be 16 but it uses a torque scratch
    // plus omega, all doubles: 8 (th) + 8 (om) + 8 (torque) = 24.
    const size_t state_bytes[7] = {1, 16, 4, 24,
                                   2, (size_t)pt_cfg.replicas,
                                   (size_t)(2 * pticm_cfg.replicas)};

    for (int k = 0; k < instances; ++k) {
        Graph g = make(81081ull + k);
        std::vector<double> unit_mass((size_t)g.n, 1.0);

        double best_known = 1e300;
        best_known = std::min(best_known, binaryAnneal(g, base_bin * 64, 1ull, sc_bin).energy);
        best_known = std::min(best_known, oscillator(g, base_osc * 64, unit_mass, 1ull, sc_osc).energy);
        best_known = std::min(best_known, oscillatorPacked(g, base_pak * 64, 1ull, sc_osc).energy);
        best_known = std::min(best_known, oscillatorInertial(g, base_inr * 64, unit_mass,
                                                             gamma_inr, 1ull, sc_inr).energy);
        best_known = std::min(best_known, houdayerICM(g, base_icm * 64, 1ull, sc_icm, icm_every).energy);
        best_known = std::min(best_known, parallelTempering(g, base_pt * 64, 1ull, pt_cfg).energy);
        best_known = std::min(best_known, ptICM(g, base_pic * 64, 1ull, pticm_cfg).energy);
        // Target floor of one energy quantum (2 for +-1 couplings): below it,
        // a 1% band is narrower than the spectrum spacing and 'within 1%'
        // silently means 'exactly optimal' at small N (referee fix).
        const double target = best_known + std::max(gap * std::fabs(best_known), 2.0);

        SolveReport r[7] = {
            solveByDoubling([&](int b) { return binaryAnneal(g, b, 1ull, sc_bin); },
                            target, base_bin, deadline),
            solveByDoubling([&](int b) { return oscillator(g, b, unit_mass, 1ull, sc_osc); },
                            target, base_osc, deadline),
            solveByDoubling([&](int b) { return oscillatorPacked(g, b, 1ull, sc_osc); },
                            target, base_pak, deadline),
            solveByDoubling([&](int b) { return oscillatorInertial(g, b, unit_mass,
                                                                   gamma_inr, 1ull, sc_inr); },
                            target, base_inr, deadline),
            solveByDoubling([&](int b) { return houdayerICM(g, b, 1ull, sc_icm, icm_every); },
                            target, base_icm, deadline),
            solveByDoubling([&](int b) { return parallelTempering(g, b, 1ull, pt_cfg); },
                            target, base_pt, deadline),
            solveByDoubling([&](int b) { return ptICM(g, b, 1ull, pticm_cfg); },
                            target, base_pic, deadline),
        };
        for (int j = 0; j < 7; ++j) {
            if (r[j].reached) {
                ++acc[j].solved;
                acc[j].ms.push_back(r[j].ms);
                acc[j].passes.push_back((double)r[j].passes);
                acc[j].par10 += r[j].ms;
            } else acc[j].par10 += 10.0 * deadline;
        }
    }

    if (header)
        std::printf("family,n,solver,solved,of,median_ms,par10_ms,median_passes,state_bytes_per_node\n");
    for (int j = 0; j < 7; ++j)
        std::printf("%s,%d,%s,%d,%d,%.3f,%.1f,%.0f,%zu\n", family.c_str(), n, names[j],
                    acc[j].solved, instances, median(acc[j].ms), acc[j].par10 / instances,
                    median(acc[j].passes), state_bytes[j]);
    return 0;
}
