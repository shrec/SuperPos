// ============================================================================
// Fair benchmark: four solvers, one language, one clock
// ============================================================================
// Every CPU comparison in this repository so far ran the projection solver as
// vectorized NumPy against simulated annealing and ICM written as Python loops.
// Matched wall-clock does not correct for one side being interpreted, so those
// verdicts were left unconfirmed. This file removes the confound the only way
// it can be removed: all four methods implemented here, at the same effort, in
// the same language, sharing one instance generator, one adjacency structure,
// one energy function, one PRNG and one timer.
//
// Deliberately NOT done: hand-vectorizing any single method. The projection
// update is the most vectorizable of the four, and hand-tuning it while leaving
// the baselines idiomatic would recreate the confound in the other direction.
// All four are written plainly and -O3 is left to do what it does to each.
//
// Build:   g++ -O3 -march=native -std=c++17 -o nspc_fair nspc_fair_bench.cpp
// Verify:  ./nspc_fair --self-check
// Run:     ./nspc_fair --geometry helix --instances 8 --anytime
// ============================================================================

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace nspc {

// ------------------------------------------------------------------- model

struct Model {
    int n = 0;                    // variables
    int q = 0;                    // states per variable
    std::vector<int> left, right; // edges
    std::vector<double> unary;    // n * q
    std::vector<double> tables;   // edges * q * q

    int edges() const { return (int)left.size(); }
    double& u(int v, int s) { return unary[(size_t)v * q + s]; }
    double u(int v, int s) const { return unary[(size_t)v * q + s]; }
    double t(int e, int a, int b) const {
        return tables[((size_t)e * q + a) * q + b];
    }
};

// Adjacency in CSR form, built once and shared by every method so none of them
// pays a different price for finding its neighbours.
struct Adjacency {
    std::vector<int> row_start, edge, other;
    std::vector<unsigned char> is_left;

    static Adjacency build(const Model& m) {
        Adjacency a;
        std::vector<int> degree((size_t)m.n + 1, 0);
        for (int e = 0; e < m.edges(); ++e) { ++degree[m.left[e]]; ++degree[m.right[e]]; }
        a.row_start.assign((size_t)m.n + 1, 0);
        for (int v = 0; v < m.n; ++v) a.row_start[v + 1] = a.row_start[v] + degree[v];
        const int total = a.row_start[m.n];
        a.edge.assign((size_t)total, 0);
        a.other.assign((size_t)total, 0);
        a.is_left.assign((size_t)total, 0);
        std::vector<int> cursor(a.row_start.begin(), a.row_start.end() - 1);
        for (int e = 0; e < m.edges(); ++e) {
            int at = cursor[m.left[e]]++;
            a.edge[at] = e; a.other[at] = m.right[e]; a.is_left[at] = 1;
            at = cursor[m.right[e]]++;
            a.edge[at] = e; a.other[at] = m.left[e]; a.is_left[at] = 0;
        }
        return a;
    }
};

static double totalEnergy(const Model& m, const std::vector<int>& s) {
    double energy = 0.0;
    for (int v = 0; v < m.n; ++v) energy += m.u(v, s[v]);
    for (int e = 0; e < m.edges(); ++e) energy += m.t(e, s[m.left[e]], s[m.right[e]]);
    return energy;
}

// One PRNG for every method, so none is advantaged by a cheaper or better one.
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

// -------------------------------------------------------------- generators

static std::vector<std::array<double, 3>> helixPositions(int n) {
    std::vector<std::array<double, 3>> p((size_t)n);
    for (int k = 0; k < n; ++k) {
        double angle = 2.0 * M_PI * k / 6.0;
        p[k] = {3.0 * std::cos(angle), 3.0 * std::sin(angle), 1.2 * k};
    }
    return p;
}

static std::vector<std::array<double, 3>> doubleHelixPositions(int n) {
    std::vector<std::array<double, 3>> p((size_t)n);
    for (int k = 0; k < n; ++k) {
        int step = k / 2;
        double angle = 2.0 * M_PI * step / 10.0 + (k % 2 ? M_PI : 0.0);
        p[k] = {4.0 * std::cos(angle), 4.0 * std::sin(angle), 1.4 * step};
    }
    return p;
}

static std::vector<std::array<double, 3>> conePositions(int n) {
    std::vector<std::array<double, 3>> p;
    const int rings = 10;
    const int per_ring = std::max(1, n / rings);
    for (int r = 0; r < rings && (int)p.size() < n; ++r) {
        double frac = (double)r / std::max(rings - 1, 1);
        double radius = 1.0 + 6.0 * frac;
        double z = 12.0 * (1.0 - frac);
        int count = (r < rings - 1) ? per_ring : n - per_ring * (rings - 1);
        for (int j = 0; j < count && (int)p.size() < n; ++j) {
            double angle = 2.0 * M_PI * j / std::max(count, 1);
            p.push_back({radius * std::cos(angle), radius * std::sin(angle), z});
        }
    }
    p.resize((size_t)n, {0.0, 0.0, 0.0});
    return p;
}

static std::vector<std::array<double, 3>> cylinderPositions(int n, bool interior) {
    // Bodies on a cylinder: on the surface, or filling its volume. The surface
    // is a closed 2D sheet (periodic in one direction); the interior adds a
    // radial degree of freedom, so degree grows without the axis lengthening.
    std::vector<std::array<double, 3>> p((size_t)n);
    const double radius = 5.0, height = 14.0;
    const int around = 8;
    for (int k = 0; k < n; ++k) {
        int ring = k / around;
        int j = k % around;
        double angle = 2.0 * M_PI * j / around;
        double r = radius;
        if (interior) {
            // three nested shells so bodies fill the volume rather than the skin
            int shell = k % 3;
            r = radius * (0.35 + 0.325 * shell);
        }
        double z = height * (double)ring / std::max(1, (n - 1) / around);
        p[k] = {r * std::cos(angle), r * std::sin(angle), z};
    }
    return p;
}

static std::vector<std::array<double, 3>> ellipsoidPositions(int n) {
    // Bodies spread over an ellipsoid by the Fibonacci sphere construction,
    // then stretched along one axis. Curvature varies over the surface, so
    // local neighbourhood size is not uniform the way it is on a sphere.
    std::vector<std::array<double, 3>> p((size_t)n);
    const double golden = M_PI * (3.0 - std::sqrt(5.0));
    const double ax = 4.0, ay = 4.0, az = 9.0;
    for (int k = 0; k < n; ++k) {
        double y = 1.0 - 2.0 * k / std::max(n - 1, 1);
        double r = std::sqrt(std::max(0.0, 1.0 - y * y));
        double theta = golden * k;
        p[k] = {ax * r * std::cos(theta), ay * r * std::sin(theta), az * y};
    }
    return p;
}

static void addGeometricEdges(Model& m, const std::vector<std::array<double, 3>>& pos,
                              double target_degree) {
    const int n = m.n;
    std::vector<double> distances;
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            double dx = pos[i][0] - pos[j][0], dy = pos[i][1] - pos[j][1], dz = pos[i][2] - pos[j][2];
            distances.push_back(std::sqrt(dx * dx + dy * dy + dz * dz));
        }
    std::sort(distances.begin(), distances.end());
    // pick the cutoff that lands nearest the target mean degree
    size_t want = (size_t)std::llround(target_degree * n / 2.0);
    double cutoff = distances[std::min(want, distances.size() - 1)];

    for (int i = 0; i + 1 < n; ++i) { m.left.push_back(i); m.right.push_back(i + 1); }
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            if (j == i + 1) continue;
            double dx = pos[i][0] - pos[j][0], dy = pos[i][1] - pos[j][1], dz = pos[i][2] - pos[j][2];
            if (std::sqrt(dx * dx + dy * dy + dz * dz) <= cutoff) {
                m.left.push_back(i); m.right.push_back(j);
            }
        }
}

static Model makeModel(const std::string& geometry, int n, int q, double clash,
                       double target_degree, unsigned long long seed) {
    Model m;
    m.n = n; m.q = q;
    if (geometry == "helix") addGeometricEdges(m, helixPositions(n), target_degree);
    else if (geometry == "double-helix") addGeometricEdges(m, doubleHelixPositions(n), target_degree);
    else if (geometry == "cone") addGeometricEdges(m, conePositions(n), target_degree);
    else if (geometry == "cylinder") addGeometricEdges(m, cylinderPositions(n, false), target_degree);
    else if (geometry == "cylinder-interior") addGeometricEdges(m, cylinderPositions(n, true), target_degree);
    else if (geometry == "ellipsoid") addGeometricEdges(m, ellipsoidPositions(n), target_degree);
    else {
        Rng topology(seed * 7919ull + 13ull);
        std::vector<std::pair<int, int>> chosen;
        for (int i = 0; i + 1 < n; ++i) chosen.push_back({i, i + 1});
        size_t want = (size_t)std::llround(target_degree * n / 2.0);
        while (chosen.size() < want) {
            int i = topology.below(n), j = topology.below(n);
            if (i == j) continue;
            chosen.push_back({std::min(i, j), std::max(i, j)});
        }
        for (auto& e : chosen) { m.left.push_back(e.first); m.right.push_back(e.second); }
    }

    Rng rng(seed);
    m.unary.assign((size_t)n * q, 0.0);
    for (auto& value : m.unary) value = 0.1 * (rng.uniform() - 0.5);
    m.tables.assign((size_t)m.edges() * q * q, 0.0);
    for (auto& value : m.tables) value = (rng.uniform() < clash) ? 1.0 : 0.0;
    return m;
}

// ----------------------------------------------------------------- solvers
// All four share the model, the adjacency, the PRNG and the energy function.
// None is hand-vectorized; each is written the way its algorithm reads.

struct Outcome { std::vector<int> states; double energy; };

static Outcome projection(const Model& m, const Adjacency& adj, int rounds, int restarts,
                          double damping, unsigned long long seed) {
    const int n = m.n, q = m.q;
    Rng rng(seed);
    std::vector<double> beliefs((size_t)n * q), local((size_t)n * q), logit((size_t)q);
    Outcome best{std::vector<int>((size_t)n, 0), 1e300};
    std::vector<int> states((size_t)n);

    for (int restart = 0; restart < restarts; ++restart) {
        for (int v = 0; v < n; ++v) {
            double total = 0.0;
            for (int s = 0; s < q; ++s) {
                double value = 0.2 + 0.8 * rng.uniform();
                beliefs[(size_t)v * q + s] = value; total += value;
            }
            for (int s = 0; s < q; ++s) beliefs[(size_t)v * q + s] /= total;
        }

        for (int r = 0; r < rounds; ++r) {
            double fraction = (rounds > 1) ? (double)r / (rounds - 1) : 0.0;
            double inv_t = 1.0 / (3.0 * std::pow(0.02 / 3.0, fraction));

            for (int v = 0; v < n; ++v)
                for (int s = 0; s < q; ++s)
                    local[(size_t)v * q + s] = m.u(v, s);

            for (int v = 0; v < n; ++v) {
                for (int k = adj.row_start[v]; k < adj.row_start[v + 1]; ++k) {
                    const int e = adj.edge[k], u = adj.other[k];
                    if (adj.is_left[k]) {
                        for (int a = 0; a < q; ++a) {
                            double sum = 0.0;
                            for (int s = 0; s < q; ++s) sum += m.t(e, a, s) * beliefs[(size_t)u * q + s];
                            local[(size_t)v * q + a] += sum;
                        }
                    } else {
                        for (int a = 0; a < q; ++a) {
                            double sum = 0.0;
                            for (int s = 0; s < q; ++s) sum += m.t(e, s, a) * beliefs[(size_t)u * q + s];
                            local[(size_t)v * q + a] += sum;
                        }
                    }
                }
            }

            for (int v = 0; v < n; ++v) {
                double maximum = -1e300;
                for (int s = 0; s < q; ++s) {
                    logit[s] = -local[(size_t)v * q + s] * inv_t;
                    maximum = std::max(maximum, logit[s]);
                }
                double sum = 0.0;
                for (int s = 0; s < q; ++s) { logit[s] = std::exp(logit[s] - maximum); sum += logit[s]; }
                for (int s = 0; s < q; ++s) {
                    double preferred = logit[s] / sum;
                    double& b = beliefs[(size_t)v * q + s];
                    b = (1.0 - damping) * b + damping * preferred;
                }
            }

            for (int v = 0; v < n; ++v) {
                int arg = 0; double top = -1e300;
                for (int s = 0; s < q; ++s) {
                    double b = beliefs[(size_t)v * q + s];
                    if (b > top) { top = b; arg = s; }
                }
                states[v] = arg;
            }
            double energy = totalEnergy(m, states);
            if (energy < best.energy) { best.energy = energy; best.states = states; }
        }
    }
    return best;
}

static Outcome annealing(const Model& m, const Adjacency& adj, int sweeps, int restarts,
                         unsigned long long seed) {
    const int n = m.n, q = m.q;
    Rng rng(seed);
    Outcome best{std::vector<int>((size_t)n, 0), 1e300};
    std::vector<int> states((size_t)n);

    for (int restart = 0; restart < restarts; ++restart) {
        for (int v = 0; v < n; ++v) states[v] = rng.below(q);
        for (int sweep = 0; sweep < sweeps; ++sweep) {
            double fraction = (sweeps > 1) ? (double)sweep / (sweeps - 1) : 0.0;
            double inv_t = 1.0 / (2.0 * std::pow(0.02 / 2.0, fraction));
            for (int v = 0; v < n; ++v) {
                const int current = states[v];
                int proposed = rng.below(q - 1);
                if (proposed >= current) ++proposed;
                double delta = m.u(v, proposed) - m.u(v, current);
                for (int k = adj.row_start[v]; k < adj.row_start[v + 1]; ++k) {
                    const int e = adj.edge[k], su = states[adj.other[k]];
                    delta += adj.is_left[k] ? (m.t(e, proposed, su) - m.t(e, current, su))
                                            : (m.t(e, su, proposed) - m.t(e, su, current));
                }
                if (delta <= 0.0 || rng.uniform() < std::exp(-delta * inv_t)) states[v] = proposed;
            }
        }
        double energy = totalEnergy(m, states);
        if (energy < best.energy) { best.energy = energy; best.states = states; }
    }
    return best;
}

static Outcome icm(const Model& m, const Adjacency& adj, int restarts, int max_sweeps,
                   unsigned long long seed) {
    const int n = m.n, q = m.q;
    Rng rng(seed);
    Outcome best{std::vector<int>((size_t)n, 0), 1e300};
    std::vector<int> states((size_t)n);
    std::vector<double> score((size_t)q);

    for (int restart = 0; restart < restarts; ++restart) {
        for (int v = 0; v < n; ++v) states[v] = rng.below(q);
        for (int sweep = 0; sweep < max_sweeps; ++sweep) {
            bool changed = false;
            for (int v = 0; v < n; ++v) {
                for (int s = 0; s < q; ++s) score[s] = m.u(v, s);
                for (int k = adj.row_start[v]; k < adj.row_start[v + 1]; ++k) {
                    const int e = adj.edge[k], su = states[adj.other[k]];
                    for (int s = 0; s < q; ++s)
                        score[s] += adj.is_left[k] ? m.t(e, s, su) : m.t(e, su, s);
                }
                int arg = 0; double bestv = 1e300;
                for (int s = 0; s < q; ++s) if (score[s] < bestv) { bestv = score[s]; arg = s; }
                if (arg != states[v]) { states[v] = arg; changed = true; }
            }
            if (!changed) break;
        }
        double energy = totalEnergy(m, states);
        if (energy < best.energy) { best.energy = energy; best.states = states; }
    }
    return best;
}

static Outcome beliefPropagation(const Model& m, const Adjacency& adj, int iterations,
                                 double damping) {
    const int n = m.n, q = m.q, e_count = m.edges();
    // two directed messages per edge: index 2e is left->right, 2e+1 is right->left
    std::vector<double> message((size_t)2 * e_count * q, 0.0), fresh((size_t)q);
    std::vector<double> incoming((size_t)n * q);

    for (int it = 0; it < iterations; ++it) {
        std::fill(incoming.begin(), incoming.end(), 0.0);
        for (int e = 0; e < e_count; ++e)
            for (int s = 0; s < q; ++s) {
                incoming[(size_t)m.right[e] * q + s] += message[((size_t)2 * e) * q + s];
                incoming[(size_t)m.left[e] * q + s] += message[((size_t)2 * e + 1) * q + s];
            }
        for (int e = 0; e < e_count; ++e) {
            for (int dir = 0; dir < 2; ++dir) {
                const int from = dir ? m.right[e] : m.left[e];
                const size_t self = ((size_t)2 * e + (dir ? 0 : 1)) * q;
                const size_t out = ((size_t)2 * e + dir) * q;
                double smallest = 1e300;
                for (int b = 0; b < q; ++b) {
                    double value = 1e300;
                    for (int a = 0; a < q; ++a) {
                        double exclusive = m.u(from, a) + incoming[(size_t)from * q + a] - message[self + a];
                        double pair = dir ? m.t(e, b, a) : m.t(e, a, b);
                        value = std::min(value, pair + exclusive);
                    }
                    fresh[b] = value;
                    smallest = std::min(smallest, value);
                }
                for (int b = 0; b < q; ++b)
                    message[out + b] = (1.0 - damping) * message[out + b]
                                     + damping * (fresh[b] - smallest);
            }
        }
    }

    std::vector<int> states((size_t)n);
    std::fill(incoming.begin(), incoming.end(), 0.0);
    for (int e = 0; e < e_count; ++e)
        for (int s = 0; s < q; ++s) {
            incoming[(size_t)m.right[e] * q + s] += message[((size_t)2 * e) * q + s];
            incoming[(size_t)m.left[e] * q + s] += message[((size_t)2 * e + 1) * q + s];
        }
    for (int v = 0; v < n; ++v) {
        int arg = 0; double bestv = 1e300;
        for (int s = 0; s < q; ++s) {
            double value = m.u(v, s) + incoming[(size_t)v * q + s];
            if (value < bestv) { bestv = value; arg = s; }
        }
        states[v] = arg;
    }
    return Outcome{states, totalEnergy(m, states)};
}

// ----------------------------------------------------------------- harness
// The question this harness answers is "given a problem, which method solves
// it, in how long, and at what resource cost" -- not "given a fixed amount of
// work, who gets furthest". The earlier version of this file measured the
// second question, which cannot say who fails, only who is ahead.
//
// Protocol:
//   1. A reference pass runs every method at a large budget; the best energy
//      any of them reaches is the best-known value for that instance.
//   2. The target is best-known plus a stated gap (default 2%). That target is
//      the problem statement, identical for all four methods.
//   3. Each method is then run under one shared policy -- start at its base
//      budget, double on failure -- until it reaches the target or a deadline
//      passes. Time is cumulative and includes the wasted attempts, because
//      not knowing the right budget in advance is a real cost and every method
//      pays it under the same rule.
//   4. Reported per method: how many instances it solved, median time over the
//      solved ones, PAR10 (unsolved charged ten deadlines, so a method cannot
//      look fast by failing), and its working-set bytes.
//
// The base budgets are the level-0 budgets from the previous grid, which were
// measured to cost within 0.17-0.27 ms of each other on the random family.
// Equal starting cost is what anchors the ladders to each other.

struct SolveReport {
    bool reached = false;
    double ms = 0.0;
    double energy = 1e300;
    int final_budget = 0;
    long long attempts = 0;
};

// Working-set bytes each method allocates beyond the shared model and
// adjacency. Computed from the allocations in the code above rather than
// sampled, so the number is auditable and does not depend on the allocator.
static size_t workingBytes(const char* method, const Model& m) {
    const size_t n = (size_t)m.n, q = (size_t)m.q, e = (size_t)m.edges();
    const size_t d = sizeof(double), i = sizeof(int);
    if (!std::strcmp(method, "projection")) return (n * q * 2 + q) * d + n * i * 2;
    if (!std::strcmp(method, "annealing"))  return n * i * 2;
    if (!std::strcmp(method, "icm"))        return q * d + n * i * 2;
    if (!std::strcmp(method, "bp"))         return (2 * e * q + n * q + q) * d + n * i;
    return 0;
}

template <typename F>  // F(int budget) -> Outcome
static SolveReport solveByDoubling(F&& run, double target, int base, double deadline_ms) {
    SolveReport report;
    const auto t0 = std::chrono::steady_clock::now();
    int budget = base;
    for (;;) {
        Outcome o = run(budget);
        ++report.attempts;
        report.energy = std::min(report.energy, o.energy);
        report.final_budget = budget;
        report.ms = std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0).count();
        if (report.energy <= target) { report.reached = true; return report; }
        if (report.ms >= deadline_ms) return report;
        budget *= 2;
    }
}

static double median(std::vector<double> v) {
    if (v.empty()) return -1.0;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

template <typename F>
static double medianMs(F&& run, int repeats) {
    run();  // warm-up, discarded
    std::vector<double> samples;
    for (int i = 0; i < repeats; ++i) {
        auto start = std::chrono::steady_clock::now();
        run();
        samples.push_back(std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - start).count());
    }
    return median(samples);
}

static int selfCheck() {
    Model m = makeModel("random", 24, 4, 0.5, 6.0, 12345ull);
    Adjacency adj = Adjacency::build(m);
    int failures = 0;
    struct Entry { const char* name; Outcome out; };
    std::vector<Entry> entries = {
        {"projection", projection(m, adj, 60, 2, 0.8, 7ull)},
        {"annealing",  annealing(m, adj, 60, 2, 7ull)},
        {"icm",        icm(m, adj, 8, 40, 7ull)},
        {"bp",         beliefPropagation(m, adj, 40, 0.5)},
    };
    for (auto& entry : entries) {
        double recomputed = totalEnergy(m, entry.out.states);
        bool ok = std::fabs(recomputed - entry.out.energy) < 1e-9;
        for (int v = 0; v < m.n && ok; ++v)
            ok = entry.out.states[v] >= 0 && entry.out.states[v] < m.q;
        if (!ok) ++failures;
        std::printf("%-12s energy %10.4f  recomputed %10.4f  %s\n",
                    entry.name, entry.out.energy, recomputed, ok ? "ok" : "FAIL");
    }

    // The doubling policy must terminate on a target that is trivially
    // reachable and must report failure on one that is not.
    SolveReport easy = solveByDoubling(
        [&](int b) { return annealing(m, adj, b, 1, 3ull); }, 1e9, 100, 50.0);
    SolveReport impossible = solveByDoubling(
        [&](int b) { return annealing(m, adj, b, 1, 3ull); }, -1e9, 100, 20.0);
    bool policy_ok = easy.reached && !impossible.reached;
    if (!policy_ok) ++failures;
    std::printf("%-12s reachable=%d unreachable_reported=%d  %s\n", "policy",
                (int)easy.reached, (int)!impossible.reached, policy_ok ? "ok" : "FAIL");

    std::printf("%s\n", failures == 0 ? "self-check PASSED" : "self-check FAILED");
    return failures == 0 ? 0 : 1;
}

}  // namespace nspc

int main(int argc, char** argv) {
    using namespace nspc;
    std::string geometry = "random";
    int n = 72, q = 8, instances = 8;
    double clash = 0.5, degree = 6.0, gap = 0.02, deadline = 200.0;
    bool check = false, header = false;

    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--header")) header = true;
        else if (!std::strcmp(argv[i], "--geometry") && i + 1 < argc) geometry = argv[++i];
        else if (!std::strcmp(argv[i], "--variables") && i + 1 < argc) n = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--states") && i + 1 < argc) q = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--instances") && i + 1 < argc) instances = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--clash") && i + 1 < argc) clash = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--degree") && i + 1 < argc) degree = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--gap") && i + 1 < argc) gap = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--deadline") && i + 1 < argc) deadline = std::atof(argv[++i]);
    }
    if (check) return selfCheck();

    // Base budgets: the level-0 budgets of the retired grid, measured to cost
    // within 0.17-0.27 ms of each other. Every ladder starts here.
    const int base_proj = 10, base_ann = 100, base_icm = 10, base_bp = 12;

    struct Acc { std::vector<double> solved_ms; int solved = 0; double par10 = 0.0;
                 double gap_left = 0.0; size_t bytes = 0; };
    Acc acc[4];
    const char* names[4] = {"projection", "annealing", "icm", "bp"};

    for (int k = 0; k < instances; ++k) {
        Model m = makeModel(geometry, n, q, clash, degree, 81081ull + k);
        Adjacency adj = Adjacency::build(m);

        // Best-known value: every method at a large budget, take the best. No
        // method sets its own target and none is excluded from setting it.
        double best_known = 1e300;
        best_known = std::min(best_known, projection(m, adj, base_proj * 32, 1, 0.8, 1ull).energy);
        best_known = std::min(best_known, annealing(m, adj, base_ann * 32, 1, 1ull).energy);
        best_known = std::min(best_known, icm(m, adj, base_icm * 32, 40, 1ull).energy);
        best_known = std::min(best_known, beliefPropagation(m, adj, base_bp * 32, 0.5).energy);
        const double target = best_known + gap * std::fabs(best_known);

        SolveReport r[4] = {
            solveByDoubling([&](int b) { return projection(m, adj, b, 1, 0.8, 1ull); },
                            target, base_proj, deadline),
            solveByDoubling([&](int b) { return annealing(m, adj, b, 1, 1ull); },
                            target, base_ann, deadline),
            solveByDoubling([&](int b) { return icm(m, adj, b, 40, 1ull); },
                            target, base_icm, deadline),
            solveByDoubling([&](int b) { return beliefPropagation(m, adj, b, 0.5); },
                            target, base_bp, deadline),
        };
        for (int j = 0; j < 4; ++j) {
            acc[j].bytes = workingBytes(names[j], m);
            acc[j].gap_left += (r[j].energy - best_known) / std::max(std::fabs(best_known), 1e-9);
            if (r[j].reached) { ++acc[j].solved; acc[j].solved_ms.push_back(r[j].ms);
                                acc[j].par10 += r[j].ms; }
            else acc[j].par10 += 10.0 * deadline;
        }
    }

    if (header)
        std::printf("geometry,method,solved,of,median_ms_solved,par10_ms,mean_gap_left,bytes\n");
    for (int j = 0; j < 4; ++j)
        std::printf("%s,%s,%d,%d,%.4f,%.1f,%.4f,%zu\n", geometry.c_str(), names[j],
                    acc[j].solved, instances, median(acc[j].solved_ms),
                    acc[j].par10 / instances, acc[j].gap_left / instances, acc[j].bytes);
    return 0;
}
