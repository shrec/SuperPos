// ============================================================================
// Experiment 43 -- the barrier itself, measured
// ============================================================================
// Experiment 42b showed a ranking flip on planted-barrier instances. This file
// measures the MECHANISM instead of the runtime: the maximum energy above the
// starting basin along successful escape trajectories,
//
//     B = max_t E(S_t) - E(S_0),
//
// for the binary and the relational representation, while the barrier's
// construction is varied: cluster size k, internal coupling W_int, boundary
// coupling W_b, and cluster topology (complete vs ring).
//
// The predictions, fixed before the run so the measurement can refute them:
//
//   binary, complete cluster   B ~ 2*W_int*(k/2)*(k/2) = W_int*k^2/2
//                              (m flipped spins break m*(k-m) internal edges,
//                               each costing 2*W_int; peak at m = k/2)
//                              -- a VOLUME barrier, growing with cluster size.
//   binary, ring cluster       B ~ 4*W_int (a flipped arc has two domain
//                              walls, 2 broken edges) -- small, k-independent.
//                              The volume barrier is a property of cluster
//                              CONNECTIVITY, and honesty requires showing the
//                              topology where binary is fine.
//   relational, either         along the rigid-rotation mode the internal
//                              energy is constant and the boundary term is
//                              b*W_b*cos(phi), which is MAXIMAL at the trap:
//                              the trap is not a minimum of the continuous
//                              landscape at small Ks, it is a ridge. Predicted
//                              barrier ~ 0, independent of k and W_int, and
//                              the binarized readout should jump basin to
//                              basin with no intermediate state at all.
//
// The SHIL caveat, stated up front: the sin(2*theta) pinning term costs a
// rigid rotation Ks*k*(1-cos(2*phi))/2 -- a volume term. The barrier-free path
// exists only while Ks is small, which is WHY the Ks ramp must start at zero:
// the relational advantage lives in the unpinned phase of the schedule.
//
// A second mode (--discover) asks the question that decides whether this is a
// mechanism or a curiosity: on irregular instances -- random cluster sizes,
// ragged internal connectivity, hierarchical weakly-bound subclusters --
// where no one tells any solver what a cluster is, does the relational
// dynamics still find the coherent collective motion? Measured directly as
// the circular concentration of phases within planted clusters against
// matched random node sets.
//
// Build:  g++ -O3 -march=native -std=c++17 -o nspc_barrier nspc_barrier_mechanism.cpp
// Verify: ./nspc_barrier --self-check
// Run:    ./nspc_barrier --scan     (barrier vs k, W_int, W_b, topology)
//         ./nspc_barrier --discover (irregular clusters, coherence + solves)
// ============================================================================

#include <algorithm>
#include <cmath>
#include <complex>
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

struct Graph {
    int n = 0;
    std::vector<int> eu, ev, ej;                  // ej carries integer weights
    std::vector<int> row, adj_v, adj_j;
    int edges() const { return (int)eu.size(); }
    void addEdge(int a, int b, int j) { eu.push_back(a); ev.push_back(b); ej.push_back(j); }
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

static double ising(const Graph& g, const std::vector<signed char>& s) {
    double h = 0.0;
    for (int e = 0; e < g.edges(); ++e) h += g.ej[e] * (double)s[g.eu[e]] * s[g.ev[e]];
    return h;
}

// Coupling part of the XY energy; equals the Ising H at binarized phases, so
// barriers measured on it are commensurate with barriers measured on H.
static double couplingEnergy(const Graph& g, const std::vector<double>& th) {
    double e = 0.0;
    for (int k = 0; k < g.edges(); ++k)
        e += g.ej[k] * std::cos(th[g.eu[k]] - th[g.ev[k]]);
    return e;
}

// ------------------------------------------------------- the escape instance

// Two clusters of k, internal ferromagnetic (complete or ring), joined by b
// antiferromagnetic boundary edges. Planted trap: both clusters aligned the
// same way (boundary violated). Ground: opposite. The trap is a strict
// single-flip local minimum for complete clusters with W_int >= W_b.
struct Escape {
    Graph g;
    double e_ground = 0, e_trap = 0;
    int k = 0, w_int = 1, w_b = 1, b = 2;
    bool ring = false;
};

static Escape makeEscape(int k, int w_int, int w_b, int b, bool ring, Rng& rng) {
    Escape E;
    E.k = k; E.w_int = w_int; E.w_b = w_b; E.b = b; E.ring = ring;
    E.g.n = 2 * k;
    for (int c = 0; c < 2; ++c) {
        const int off = c * k;
        if (ring)
            for (int a = 0; a < k; ++a) E.g.addEdge(off + a, off + (a + 1) % k, -w_int);
        else
            for (int a = 0; a < k; ++a)
                for (int bb = a + 1; bb < k; ++bb) E.g.addEdge(off + a, off + bb, -w_int);
    }
    for (int e = 0; e < b; ++e) E.g.addEdge(rng.below(k), k + rng.below(k), w_b);
    E.g.buildCsr();
    std::vector<signed char> ground((size_t)E.g.n), trap((size_t)E.g.n, 1);
    for (int v = 0; v < E.g.n; ++v) ground[v] = v < k ? 1 : -1;
    E.e_ground = ising(E.g, ground);
    E.e_trap = ising(E.g, trap);
    return E;
}

// --------------------------------------------------------------- escape runs

struct EscapeResult { bool escaped = false; double barrier = 0, readout_barrier = 0; };

// Binary escape: fixed-temperature Metropolis from the trap, energy tracked
// incrementally, barrier = the highest energy the trajectory ever visits above
// the trap before first reaching the ground energy.
static EscapeResult binaryEscape(const Escape& E, double temp, int max_sweeps,
                                 unsigned long long seed) {
    Rng rng(seed);
    const Graph& g = E.g;
    std::vector<signed char> s((size_t)g.n, 1);
    double energy = E.e_trap, peak = E.e_trap;
    EscapeResult r;
    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        for (int v = 0; v < g.n; ++v) {
            int field = 0;
            for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                field += g.adj_j[k] * s[g.adj_v[k]];
            const double delta = -2.0 * s[v] * field;
            if (delta <= 0.0 || rng.uniform() < std::exp(-delta / temp)) {
                s[v] = (signed char)-s[v];
                energy += delta;
                peak = std::max(peak, energy);
                if (energy <= E.e_ground + 1e-9) {
                    r.escaped = true;
                    r.barrier = peak - E.e_trap;
                    r.readout_barrier = r.barrier;
                    return r;
                }
            }
        }
    }
    return r;
}

// Relational escape: phases planted at the trap (plus small symmetry-breaking
// noise), Ks ramped from zero, low fixed temperature. Two barriers recorded:
// the continuous one on the coupling energy, and the one the binarized
// readout actually visits -- the second is the discrete path's barrier, and
// the prediction is that it is ~zero because the readout jumps basins.
static EscapeResult relationalEscape(const Escape& E, int steps, unsigned long long seed) {
    Rng rng(seed);
    const Graph& g = E.g;
    std::vector<double> th((size_t)g.n), fresh((size_t)g.n);
    for (int v = 0; v < g.n; ++v) th[v] = 0.05 * rng.normal();
    std::vector<signed char> s((size_t)g.n);
    // Instance-aware step: explicit Euler needs dt below ~2 over the landscape
    // stiffness, bounded by 2*Ks plus the maximum weighted degree. The first
    // run used a flat dt = 0.1, and at k = 32 (weighted degree 31) that is
    // dt*lambda ~ 3.7 -- the unstable regime, and the "barriers" it measured
    // there were integrator explosions, not physics. The dynamics referee
    // called this exact hole in advance. The step budget scales with 0.1/dt
    // so every instance gets the same simulated time.
    double degree_w = 0.0;
    for (int v = 0; v < g.n; ++v) {
        double sum = 0.0;
        for (int k = g.row[v]; k < g.row[v + 1]; ++k) sum += std::abs((double)g.adj_j[k]);
        degree_w = std::max(degree_w, sum);
    }
    const double ks_max = 2.5;
    const double dt = std::min(0.1, 1.5 / (2.0 * ks_max + degree_w));
    steps = (int)std::lround(steps * 0.1 / dt);
    const double temp = 0.05;
    double peak_couple = couplingEnergy(g, th), peak_read = E.e_trap;
    EscapeResult r;
    for (int step = 0; step < steps; ++step) {
        const double ks = ks_max * (double)step / std::max(1, steps - 1);
        for (int v = 0; v < g.n; ++v) {
            double torque = 0.0;
            for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                torque += g.adj_j[k] * std::sin(th[v] - th[g.adj_v[k]]);
            torque -= ks * std::sin(2.0 * th[v]);
            fresh[v] = th[v] + dt * torque + std::sqrt(2.0 * temp * dt) * rng.normal();
        }
        std::swap(th, fresh);
        peak_couple = std::max(peak_couple, couplingEnergy(g, th));
        for (int v = 0; v < g.n; ++v) s[v] = std::cos(th[v]) >= 0.0 ? 1 : -1;
        const double h = ising(g, s);
        peak_read = std::max(peak_read, h);
        if (h <= E.e_ground + 1e-9) {
            r.escaped = true;
            r.barrier = peak_couple - E.e_trap;
            r.readout_barrier = peak_read - E.e_trap;
            return r;
        }
    }
    return r;
}


// ------------------------------------------------- topologies and invariants
// The two invariants the barrier measurements exposed:
//   binary      B ~ W_int * cutwidth(G_C) -- the internal edges that must be
//               broken under the best possible flip ordering;
//   relational  rigidity ~ W_int * lambda2(L_C) -- the cost of BENDING the
//               cluster, with the rigid rotation being the exact zero mode
//               (L*1 = 0), so only the spectral gap resists deformation.
// Five internal topologies chosen so the two invariants move independently.
// The dumbbell is the deliberate stress test: cutwidth is high (dense halves,
// binary should fail) while whole-cluster lambda2 is low (soft hinge, the
// X axis predicts relational failure) -- but its HALVES are stiff, so if
// relational still escapes by rotating the halves in sequence, the law must
// be refined from cluster stiffness to stiff-component stiffness.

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
    } else {  // regular4: pairing model, resampled until simple and connected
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

// lambda2 of the unweighted cluster Laplacian: power iteration on
// (bound*I - L) with the constant vector deflated. Verified in the self-check
// against the closed forms for complete and ring graphs.
static double lambdaTwo(const std::vector<std::pair<int, int>>& edges, int k) {
    std::vector<double> deg((size_t)k, 0.0);
    for (auto& e : edges) { deg[e.first] += 1; deg[e.second] += 1; }
    double bound = 0.0;
    for (int v = 0; v < k; ++v) bound = std::max(bound, deg[v]);
    bound = 2.0 * bound + 1.0;
    std::vector<double> x((size_t)k), y((size_t)k);
    Rng rng(12345ull);
    for (int v = 0; v < k; ++v) x[v] = rng.uniform() - 0.5;
    double rayleigh = 0.0;
    for (int it = 0; it < 4000; ++it) {
        double mean = 0.0;
        for (int v = 0; v < k; ++v) mean += x[v] / k;
        for (int v = 0; v < k; ++v) x[v] -= mean;             // deflate 1-vector
        for (int v = 0; v < k; ++v) y[v] = (bound - deg[v]) * x[v];
        for (auto& e : edges) {
            y[e.first] += x[e.second];
            y[e.second] += x[e.first];
        }
        double norm = 0.0;
        for (int v = 0; v < k; ++v) norm += y[v] * y[v];
        norm = std::sqrt(std::max(norm, 1e-300));
        double dot = 0.0;
        for (int v = 0; v < k; ++v) { dot += x[v] * y[v]; x[v] = y[v] / norm; }
        rayleigh = dot;   // converges to bound - lambda2 (largest deflated mode)
    }
    return bound - rayleigh;
}

// Greedy linear-arrangement upper bound on cutwidth: append the node that
// minimizes the running cut; the maximum running cut over the order is the
// estimate. Exact on complete graphs and rings, heuristic elsewhere, and
// labeled as an estimate wherever it is printed.
static int cutwidthEstimate(const std::vector<std::pair<int, int>>& edges, int k) {
    int best_over_starts = 1 << 30;
    for (int start = 0; start < std::min(k, 5); ++start) {
        std::vector<int> placed((size_t)k, 0);
        std::vector<int> order{start};
        placed[start] = 1;
        auto cutOf = [&](void) {
            int cut = 0;
            for (auto& e : edges) cut += placed[e.first] != placed[e.second];
            return cut;
        };
        int peak = cutOf();
        while ((int)order.size() < k) {
            int best_v = -1, best_cut = 1 << 30;
            for (int v = 0; v < k; ++v) {
                if (placed[v]) continue;
                placed[v] = 1;
                const int c = cutOf();
                placed[v] = 0;
                if (c < best_cut) { best_cut = c; best_v = v; }
            }
            placed[best_v] = 1;
            order.push_back(best_v);
            peak = std::max(peak, best_cut);
        }
        best_over_starts = std::min(best_over_starts, peak);
    }
    return best_over_starts;
}

// Escape instance over an arbitrary internal topology.
static Escape makeEscapeTopo(const std::string& topo, int k, int w_int, int w_b,
                             int b, Rng& rng) {
    Escape E;
    E.k = k; E.w_int = w_int; E.w_b = w_b; E.b = b; E.ring = (topo == "ring");
    E.g.n = 2 * k;
    std::vector<std::pair<int, int>> edges;
    for (int c = 0; c < 2; ++c) {
        internalEdges(topo, k, rng, edges);
        for (auto& e : edges) E.g.addEdge(c * k + e.first, c * k + e.second, -w_int);
    }
    for (int e = 0; e < b; ++e) E.g.addEdge(rng.below(k), k + rng.below(k), w_b);
    E.g.buildCsr();
    std::vector<signed char> ground((size_t)E.g.n), trap((size_t)E.g.n, 1);
    for (int v = 0; v < E.g.n; ++v) ground[v] = v < k ? 1 : -1;
    E.e_ground = ising(E.g, ground);
    E.e_trap = ising(E.g, trap);
    return E;
}

static double median(std::vector<double> v) {
    if (v.empty()) return -1.0;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

// One scan row: 25 seeds of each representation. Binary gets a temperature
// grid and reports its best temperature (most escapes, then lowest median
// barrier) -- generous to the binary side, which is the safe direction.
static void scanRow(const char* label, int k, int w_int, int w_b, bool ring) {
    Rng gen(4242ull + k * 131 + w_int * 17 + w_b * 5 + (ring ? 1 : 0));
    const Escape E = makeEscape(k, w_int, w_b, 2, ring, gen);
    const double pred_bin = ring ? 4.0 * w_int
                                 : 2.0 * w_int * (k / 2) * (k - k / 2);

    int best_escapes = -1;
    double best_temp = 0, best_barrier = -1;
    for (double temp : {0.6, 1.0, 1.6, 2.4, 3.2}) {
        int escapes = 0;
        std::vector<double> barriers;
        for (int seed = 0; seed < 25; ++seed) {
            const EscapeResult r = binaryEscape(E, temp, 20000, 1000ull + seed);
            if (r.escaped) { ++escapes; barriers.push_back(r.barrier); }
        }
        const double med = median(barriers);
        if (escapes > best_escapes ||
            (escapes == best_escapes && med >= 0 && med < best_barrier)) {
            best_escapes = escapes; best_temp = temp; best_barrier = med;
        }
    }

    int rel_escapes = 0;
    std::vector<double> rel_barriers, rel_read;
    for (int seed = 0; seed < 25; ++seed) {
        const EscapeResult r = relationalEscape(E, 4096, 2000ull + seed);
        if (r.escaped) {
            ++rel_escapes;
            rel_barriers.push_back(r.barrier);
            rel_read.push_back(r.readout_barrier);
        }
    }

    std::printf("%s,%d,%d,%d,%s,%d,%.1f,%.1f,%.1f,%d,%.2f,%.2f\n",
                label, k, w_int, w_b, ring ? "ring" : "complete",
                best_escapes, best_temp, best_barrier, pred_bin,
                rel_escapes, median(rel_barriers), median(rel_read));
}

// --------------------------------------------------------------- irregular

// Irregular clustered instance: cluster sizes drawn from [4,16]; 30% of
// clusters are hierarchical (two dense halves bound by exactly two weak
// edges); internal connectivity is ragged (p = 0.7), never complete; clusters
// joined in a ring by two antiferromagnetic edges each. Nothing about this
// structure is told to any solver.
struct Irregular {
    Graph g;
    std::vector<int> cluster;         // node -> cluster id
    int clusters = 0;
};

static Irregular makeIrregular(int n, Rng& rng) {
    Irregular I;
    I.g.n = n;
    I.cluster.assign((size_t)n, 0);
    std::vector<int> start;
    int at = 0;
    while (at < n) {
        const int size = std::min(n - at, 4 + rng.below(13));
        start.push_back(at);
        for (int v = at; v < at + size; ++v) I.cluster[v] = (int)start.size() - 1;
        at += size;
    }
    I.clusters = (int)start.size();
    start.push_back(n);
    for (int c = 0; c < I.clusters; ++c) {
        const int lo = start[c], hi = start[c + 1], size = hi - lo;
        const bool hierarchical = size >= 8 && rng.uniform() < 0.3;
        const int mid = lo + size / 2;
        int cross = 0;
        for (int a = lo; a < hi; ++a)
            for (int b = a + 1; b < hi; ++b) {
                const bool same_half = !hierarchical || (a < mid) == (b < mid);
                if (same_half) {
                    if (rng.uniform() < 0.7) I.g.addEdge(a, b, -1);
                } else if (cross < 2 && rng.uniform() < 0.1) {
                    I.g.addEdge(a, b, -1); ++cross;
                }
            }
        while (hierarchical && cross < 2) {   // guarantee the weak binding
            I.g.addEdge(lo + rng.below(mid - lo), mid + rng.below(hi - mid), -1);
            ++cross;
        }
    }
    for (int c = 0; c < I.clusters; ++c) {
        const int d = (c + 1) % I.clusters;
        for (int e = 0; e < 2; ++e)
            I.g.addEdge(start[c] + rng.below(start[c + 1] - start[c]),
                        start[d] + rng.below(start[d + 1] - start[d]), 1);
    }
    I.g.buildCsr();
    return I;
}

// Circular concentration R = |mean e^{i th}| of a node set: 1 = rigid, 0 =
// incoherent. The discovery claim is R(planted cluster) >> R(random set).
static double concentration(const std::vector<double>& th, const std::vector<int>& nodes) {
    std::complex<double> sum{0, 0};
    for (int v : nodes) sum += std::polar(1.0, th[v]);
    return std::abs(sum) / std::max<size_t>(1, nodes.size());
}

static void discover(int n, int instances) {
    std::printf("instance,step,R_clusters,R_random,binary_energy,relational_energy\n");
    for (int inst = 0; inst < instances; ++inst) {
        Rng gen(9000ull + inst);
        Irregular I = makeIrregular(n, gen);
        const Graph& g = I.g;

        std::vector<std::vector<int>> members((size_t)I.clusters);
        for (int v = 0; v < n; ++v) members[I.cluster[v]].push_back(v);

        // Relational run from random phases, coherence sampled mid-run while
        // Ks is still small; a matched random node set is the null.
        Rng rng(77ull + inst);
        std::vector<double> th((size_t)n), fresh((size_t)n);
        for (int v = 0; v < n; ++v) th[v] = rng.uniform() * 2.0 * M_PI;
        const int steps = 8192;
        const double dt = 0.1, t_hot = 0.8, t_cold = 0.01, ks_max = 1.5;
        std::vector<signed char> s((size_t)n);
        double best_rel = 1e300;
        for (int step = 0; step < steps; ++step) {
            const double frac = (double)step / (steps - 1);
            const double temp = t_hot * std::pow(t_cold / t_hot, frac);
            const double ks = ks_max * frac;
            for (int v = 0; v < n; ++v) {
                double torque = 0.0;
                for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                    torque += g.adj_j[k] * std::sin(th[v] - th[g.adj_v[k]]);
                torque -= ks * std::sin(2.0 * th[v]);
                fresh[v] = th[v] + dt * torque + std::sqrt(2.0 * temp * dt) * rng.normal();
            }
            std::swap(th, fresh);
            for (int v = 0; v < n; ++v) s[v] = std::cos(th[v]) >= 0.0 ? 1 : -1;
            best_rel = std::min(best_rel, ising(g, s));

            if (step == 512 || step == 1024 || step == 2048) {
                double r_clusters = 0.0;
                for (int c = 0; c < I.clusters; ++c)
                    r_clusters += concentration(th, members[c]) / I.clusters;
                double r_random = 0.0;
                const int trials = 200;
                for (int t = 0; t < trials; ++t) {
                    const int c = rng.below(I.clusters);
                    std::vector<int> fake;
                    for (size_t j = 0; j < members[c].size(); ++j) fake.push_back(rng.below(n));
                    r_random += concentration(th, fake) / trials;
                }
                std::printf("%d,%d,%.4f,%.4f,,\n", inst, step, r_clusters, r_random);
            }
        }

        // Binary reference on the same instance, tuned schedule, same pass count.
        Rng brng(77ull + inst);
        std::vector<signed char> bs((size_t)n);
        for (int v = 0; v < n; ++v) bs[v] = brng.uniform() < 0.5 ? -1 : 1;
        double energy = ising(g, bs), best_bin = energy;
        for (int sweep = 0; sweep < steps; ++sweep) {
            const double frac = (double)sweep / (steps - 1);
            const double temp = 1.6 * std::pow(0.005 / 1.6, frac);
            for (int v = 0; v < n; ++v) {
                int field = 0;
                for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                    field += g.adj_j[k] * bs[g.adj_v[k]];
                const double delta = -2.0 * bs[v] * field;
                if (delta <= 0.0 || brng.uniform() < std::exp(-delta / temp)) {
                    bs[v] = (signed char)-bs[v];
                    energy += delta;
                }
            }
            best_bin = std::min(best_bin, energy);
        }
        std::printf("%d,final,,,%.1f,%.1f\n", inst, best_bin, best_rel);
    }
}


// The collapse experiment: vary topology, k, W_int, W_b, b and schedule time
// independently, then plot every configuration on two dimensionless axes:
//   X = W_int * lambda2 / W_b          (rigidity against boundary shear)
//   Y = T_sim * b * W_b / k            (rotation time actually available)
// If the success boundary is shared across topologies, there is a law; if the
// dumbbell breaks it, the law needs component stiffness instead of cluster
// stiffness -- either outcome is progress and both are printable.
static void phaseScan() {
    std::printf("topology,k,w_int,w_b,b,steps,lambda2,cutwidth_est,X,Y,"
                "rel_success,of\n");
    const char* topos[5] = {"complete", "ring", "regular4", "dumbbell", "grid"};
    for (int t = 0; t < 5; ++t) {
        const std::string topo = topos[t];
        const bool is_grid = topo == "grid";
        const int ks[3] = {is_grid ? 9 : 8, 16, is_grid ? 36 : 32};

        struct Cfg { int k, w_int, w_b, b, steps; };
        std::vector<Cfg> cfgs;
        for (int ki = 0; ki < 3; ++ki)
            for (int steps : {2048, 8192, 32768})
                cfgs.push_back({ks[ki], 1, 1, 2, steps});
        const int km = 16;
        cfgs.push_back({km, 2, 1, 2, 8192});
        cfgs.push_back({km, 4, 1, 2, 8192});
        cfgs.push_back({km, 1, 2, 2, 8192});
        cfgs.push_back({km, 2, 2, 2, 8192});
        cfgs.push_back({km, 1, 1, 4, 8192});

        for (auto& c : cfgs) {
            Rng gen(777ull + t * 1000 + c.k * 7 + c.w_int * 3 + c.w_b + c.b + c.steps / 1024);
            std::vector<std::pair<int, int>> edges;
            internalEdges(topo, c.k, gen, edges);
            const double l2 = lambdaTwo(edges, c.k);
            const int cw = cutwidthEstimate(edges, c.k);

            Rng gen2(888ull + t * 1000 + c.k);
            const Escape E = makeEscapeTopo(topo, c.k, c.w_int, c.w_b, c.b, gen2);
            int success = 0;
            for (int seed = 0; seed < 25; ++seed)
                if (relationalEscape(E, c.steps, 3000ull + seed).escaped) ++success;

            const double x = c.w_int * l2 / c.w_b;
            const double y = (c.steps * 0.1) * c.b * c.w_b / c.k;
            std::printf("%s,%d,%d,%d,%d,%d,%.4f,%d,%.3f,%.1f,%d,25\n",
                        topo.c_str(), c.k, c.w_int, c.w_b, c.b, c.steps, l2, cw,
                        x, y, success);
        }
    }
}

// The binary invariant: measured barrier against W_int * cutwidth across
// topologies where binary can still escape at all.
static void cutwidthScan() {
    std::printf("topology,k,cutwidth_est,predicted_2W_cw...no,measured_B,escapes,of\n");
    struct Row { const char* topo; int k; };
    const Row rows[] = {{"complete", 4}, {"complete", 8}, {"ring", 8}, {"ring", 32},
                        {"grid", 9}, {"grid", 16}, {"dumbbell", 8}, {"dumbbell", 16},
                        {"regular4", 8}, {"regular4", 16}};
    for (auto& row : rows) {
        Rng gen(999ull + row.k);
        std::vector<std::pair<int, int>> edges;
        internalEdges(row.topo, row.k, gen, edges);
        const int cw = cutwidthEstimate(edges, row.k);
        Rng gen2(555ull + row.k);
        const Escape E = makeEscapeTopo(row.topo, row.k, 1, 1, 2, gen2);
        int best_escapes = -1;
        double best_barrier = -1.0;
        for (double temp : {0.6, 1.0, 1.6, 2.4, 3.2}) {
            int escapes = 0;
            std::vector<double> barriers;
            for (int seed = 0; seed < 25; ++seed) {
                const EscapeResult r = binaryEscape(E, temp, 20000, 100ull + seed);
                if (r.escaped) { ++escapes; barriers.push_back(r.barrier); }
            }
            const double med = median(barriers);
            if (escapes > best_escapes ||
                (escapes == best_escapes && med >= 0 && med < best_barrier)) {
                best_escapes = escapes; best_barrier = med;
            }
        }
        std::printf("%s,%d,%d,,%.1f,%d,25\n", row.topo, row.k, cw, best_barrier,
                    best_escapes);
    }
}

// ---------------------------------------------------------------- self-check

static int selfCheck() {
    int failures = 0;

    // 1. Planted energies match the closed forms for the complete topology.
    {
        Rng rng(1ull);
        const Escape E = makeEscape(8, 2, 3, 2, false, rng);
        const double ground_formula = -2.0 * 8 * 7 - 3.0 * 2;
        const double trap_formula = -2.0 * 8 * 7 + 3.0 * 2;
        const bool ok = std::fabs(E.e_ground - ground_formula) < 1e-9 &&
                        std::fabs(E.e_trap - trap_formula) < 1e-9;
        if (!ok) ++failures;
        std::printf("%-30s ground %.0f/%.0f trap %.0f/%.0f  %s\n", "planted energies",
                    E.e_ground, ground_formula, E.e_trap, trap_formula, ok ? "ok" : "FAIL");
    }

    // 2. The trap is a strict single-flip local minimum (complete, W_int>=W_b),
    //    verified by enumerating every flip. If it were not, the binary
    //    barrier would be an artifact of a bad construction, not a mechanism.
    {
        Rng rng(2ull);
        const Escape E = makeEscape(8, 1, 1, 2, false, rng);
        std::vector<signed char> s((size_t)E.g.n, 1);
        bool strict = true;
        const double base = ising(E.g, s);
        for (int v = 0; v < E.g.n; ++v) {
            s[v] = -1;
            strict = strict && (ising(E.g, s) > base + 1e-12);
            s[v] = 1;
        }
        if (!strict) ++failures;
        std::printf("%-30s %s\n", "trap is a strict local min", strict ? "ok" : "FAIL");
    }

    // 3. The coupling energy equals the Ising energy at binarized phases, so
    //    the two barrier measurements are on one scale.
    {
        Rng rng(3ull);
        const Escape E = makeEscape(6, 2, 1, 2, false, rng);
        double worst = 0.0;
        for (int trial = 0; trial < 64; ++trial) {
            std::vector<double> th((size_t)E.g.n);
            std::vector<signed char> s((size_t)E.g.n);
            for (int v = 0; v < E.g.n; ++v) {
                const bool up = rng.uniform() < 0.5;
                th[v] = up ? 0.0 : M_PI;
                s[v] = up ? 1 : -1;
            }
            worst = std::max(worst, std::fabs(couplingEnergy(E.g, th) - ising(E.g, s)));
        }
        const bool ok = worst < 1e-9;
        if (!ok) ++failures;
        std::printf("%-30s worst %.2e  %s\n", "coupling == Ising when binary", worst,
                    ok ? "ok" : "FAIL");
    }

    // 4. Both escape measurements function: binary escapes k=4 at T=1.0 at
    //    least once in 25, relational escapes k=8 in every seed.
    {
        Rng rng(4ull);
        const Escape small = makeEscape(4, 1, 1, 2, false, rng);
        int bin_ok = 0;
        for (int seed = 0; seed < 25; ++seed)
            if (binaryEscape(small, 1.0, 20000, 50ull + seed).escaped) ++bin_ok;
        Rng rng2(5ull);
        const Escape mid = makeEscape(8, 1, 1, 2, false, rng2);
        int rel_ok = 0;
        for (int seed = 0; seed < 25; ++seed)
            if (relationalEscape(mid, 4096, 60ull + seed).escaped) ++rel_ok;
        const bool ok = bin_ok >= 1 && rel_ok == 25;
        if (!ok) ++failures;
        std::printf("%-30s binary %d/25 (k=4)  relational %d/25 (k=8)  %s\n",
                    "escape machinery", bin_ok, rel_ok, ok ? "ok" : "FAIL");
    }

    // 5. lambda2 matches the closed forms: complete k -> k, ring k ->
    //    2 - 2 cos(2 pi / k). The invariant driving the X axis must be exact
    //    where exactness is checkable.
    {
        std::vector<std::pair<int, int>> edges;
        Rng rng(6ull);
        internalEdges("complete", 12, rng, edges);
        const double l2c = lambdaTwo(edges, 12);
        internalEdges("ring", 24, rng, edges);
        const double l2r = lambdaTwo(edges, 24);
        const double ring_exact = 2.0 - 2.0 * std::cos(2.0 * M_PI / 24.0);
        const bool ok = std::fabs(l2c - 12.0) < 1e-4 && std::fabs(l2r - ring_exact) < 1e-6;
        if (!ok) ++failures;
        std::printf("%-30s K12 %.4f/12  C24 %.6f/%.6f  %s\n", "lambda2 closed forms",
                    l2c, l2r, ring_exact, ok ? "ok" : "FAIL");
    }

    // 6. The cutwidth estimate is exact where the exact value is known:
    //    K8 -> 16, C8 -> 2.
    {
        std::vector<std::pair<int, int>> edges;
        Rng rng(7ull);
        internalEdges("complete", 8, rng, edges);
        const int cwc = cutwidthEstimate(edges, 8);
        internalEdges("ring", 8, rng, edges);
        const int cwr = cutwidthEstimate(edges, 8);
        const bool ok = cwc == 16 && cwr == 2;
        if (!ok) ++failures;
        std::printf("%-30s K8 %d/16  C8 %d/2  %s\n", "cutwidth known values",
                    cwc, cwr, ok ? "ok" : "FAIL");
    }

    std::printf("%s\n", failures == 0 ? "self-check PASSED" : "self-check FAILED");
    return failures == 0 ? 0 : 1;
}

}  // namespace nspc

int main(int argc, char** argv) {
    using namespace nspc;
    bool check = false, scan = false, disc = false, phase = false, cut = false;
    int n = 256, instances = 10;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--scan")) scan = true;
        else if (!std::strcmp(argv[i], "--discover")) disc = true;
        else if (!std::strcmp(argv[i], "--phase")) phase = true;
        else if (!std::strcmp(argv[i], "--cutwidth")) cut = true;
        else if (!std::strcmp(argv[i], "--n") && i + 1 < argc) n = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--instances") && i + 1 < argc) instances = std::atoi(argv[++i]);
    }
    if (check) return selfCheck();

    if (scan) {
        std::printf("axis,k,w_int,w_b,topology,bin_escapes,bin_best_T,bin_barrier,"
                    "bin_predicted,rel_escapes,rel_barrier,rel_readout_barrier\n");
        for (int k : {4, 8, 16, 32}) scanRow("size", k, 1, 1, false);
        for (int w : {2, 4}) scanRow("w_int", 8, w, 1, false);
        for (int w : {2, 4}) scanRow("w_b", 8, 1, w, false);
        for (int k : {8, 32}) scanRow("topology", k, 1, 1, true);
        return 0;
    }

    if (disc) { discover(n, instances); return 0; }
    if (phase) { phaseScan(); return 0; }
    if (cut) { cutwidthScan(); return 0; }

    std::printf("modes: --self-check --scan --discover --phase --cutwidth\n");
    return 0;
}
