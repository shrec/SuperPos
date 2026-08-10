// ============================================================================
// Experiment 45 -- the full landscape: does the law keep predicting?
// ============================================================================
// Experiments 43-44 established the two-invariant law on a single collective
// escape. A real landscape is many clusters -- different stiffnesses, coupled
// to each other, where one collective move changes the coordinate the next
// move must use. Two questions, each with a measurement:
//
//  1. PREDICTION (--predict). A ring of ten clusters of five different
//     topologies (complete, regular4, ring, grid, dumbbell -- two of each),
//     antiferromagnetically coupled. Each cluster carries its own
//     X_c = W_int * lambda2(C) / W_b and Y_c = T * b_c * W_b / k_c. The law,
//     fitted on two-cluster escapes, predicts: at fixed schedule, per-cluster
//     resolution rates are ordered by X_c; raising the schedule lifts the
//     low-X clusters last. The clusters interact, so this is out-of-sample
//     in the strongest sense available here.
//
//  2. SEQUENCE (--cascade). A chain of eight stiff clusters, all planted
//     wrong, with only the first one held by a local field. The ground state
//     requires flipping every cluster, but cluster j feels a net pull only
//     after cluster j-1 has flipped: the solution is a SEQUENCE of collective
//     moves, each created by the previous one. If the relational dynamics
//     self-organizes the sequence, the flip times t_j form a traveling front,
//     linear in j. Binary single-flip at fixed temperature cannot start the
//     chain at all (each cluster is a volume barrier).
//
// Fairness and checks as everywhere in this repository: shared instance
// generator, shared energy, self-check with analytic anchors, binary run on
// identical instances at its tuned schedule and equal pass counts.
//
// Build:  g++ -O3 -march=native -std=c++17 -o nspc_multi nspc_multicluster.cpp
// Verify: ./nspc_multi --self-check
// Run:    ./nspc_multi --predict   и   ./nspc_multi --cascade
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

struct Graph {
    int n = 0;
    std::vector<int> eu, ev, ej;
    std::vector<double> field;             // per-node local field h_i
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

// H = sum_edges J s s + sum_i h_i s_i
static double ising(const Graph& g, const std::vector<signed char>& s) {
    double h = 0.0;
    for (int e = 0; e < g.edges(); ++e) h += g.ej[e] * (double)s[g.eu[e]] * s[g.ev[e]];
    for (int v = 0; v < g.n; ++v) h += g.field[v] * s[v];
    return h;
}

// ------------------------------------------------- topologies and invariants
// (as in nspc_barrier_mechanism.cpp; duplicated so each binary stands alone)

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
        for (int v = 0; v < k; ++v) x[v] -= mean;
        for (int v = 0; v < k; ++v) y[v] = (bound - deg[v]) * x[v];
        for (auto& e : edges) { y[e.first] += x[e.second]; y[e.second] += x[e.first]; }
        double norm = 0.0;
        for (int v = 0; v < k; ++v) norm += y[v] * y[v];
        norm = std::sqrt(std::max(norm, 1e-300));
        double dot = 0.0;
        for (int v = 0; v < k; ++v) { dot += x[v] * y[v]; x[v] = y[v] / norm; }
        rayleigh = dot;
    }
    return bound - rayleigh;
}

// ----------------------------------------------------------------- dynamics

// Relational anneal with fields, adaptive dt (44's referee fix), Jacobi.
// Returns final binarized state; optionally records, at every step, the
// majority sign of each cluster (for flip-time fronts).
struct Landscape {
    Graph g;
    std::vector<int> cluster_of;                 // node -> cluster id
    std::vector<std::vector<int>> members;
    std::vector<std::string> topo;
    std::vector<double> lambda2;
};

struct ClusterTrace {
    // per cluster: integrated |torque|/k (the failed statistic of the first
    // stall test), DIRECTED work W = int tau dphi (torque projected on the
    // cluster's actual rotation), torque-velocity correlation sums, mean and
    // min circular concentration R after burn-in, and final flip status.
    // The 45b lesson: unsigned torque is fluctuation-dominated; only the
    // component aligned with the collective motion can distinguish a cluster
    // that is being driven from one that is only being shaken.
    std::vector<double> y_eff, work, sum_tw, sum_t2, sum_w2, r_mean, r_min;
    std::vector<double> prev_phi;
    std::vector<int> flipped, have_prev;
    // Event-window directional coherence C_tau(D) = |sum tau| / sum |tau|
    // over a sliding window of WIN samples: ~1 for a coherent pull, ~0 for
    // chaos. Whole-run integrals failed twice because the flip is a local
    // event; the peak windowed coherence is the event-aligned statistic.
    static constexpr int WIN = 64;
    std::vector<double> ring;            // m x WIN circular buffers
    std::vector<double> win_signed, win_abs, peak_coh;
    std::vector<int> ring_pos, ring_full, first_coh;   // first step with C_tau > 0.9
    std::vector<int> down_now, first_useful;   // causal predictor (exp 54)
    // Z (exp 56): the delivered directed impulse accumulated ONLY while the
    // causal condition holds -- upstream flipped, window coherent, drive
    // toward the target basin -- divided by the impulse a rigid rotation by
    // pi requires. Z >= 1 means the drive not only arrived but persisted
    // long enough to turn the cluster.
    std::vector<double> z_impulse;
    void init(int m) {
        y_eff.assign((size_t)m, 0.0); work.assign((size_t)m, 0.0);
        sum_tw.assign((size_t)m, 0.0); sum_t2.assign((size_t)m, 0.0);
        sum_w2.assign((size_t)m, 0.0);
        r_mean.assign((size_t)m, 0.0); r_min.assign((size_t)m, 1.0);
        prev_phi.assign((size_t)m, 0.0);
        flipped.assign((size_t)m, 0); have_prev.assign((size_t)m, 0);
        ring.assign((size_t)m * WIN, 0.0);
        win_signed.assign((size_t)m, 0.0); win_abs.assign((size_t)m, 0.0);
        peak_coh.assign((size_t)m, 0.0);
        ring_pos.assign((size_t)m, 0); ring_full.assign((size_t)m, 0);
        first_coh.assign((size_t)m, -1);
        down_now.assign((size_t)m, 0);
        first_useful.assign((size_t)m, -1);
        z_impulse.assign((size_t)m, 0.0);
    }
};

static void relationalRun(const Landscape& L, int steps0, unsigned long long seed,
                          std::vector<signed char>& out,
                          std::vector<std::vector<int>>* flip_step,
                          int qstates = 0, ClusterTrace* trace = nullptr,
                          bool rescue = false, int* rescues_out = nullptr) {
    const Graph& g = L.g;
    Rng rng(seed);
    std::vector<double> th((size_t)g.n), fresh((size_t)g.n);
    for (int v = 0; v < g.n; ++v) th[v] = rng.uniform() * 2.0 * M_PI;

    double degree_w = 0.0;
    for (int v = 0; v < g.n; ++v) {
        double sum = std::fabs(g.field[v]);
        for (int k = g.row[v]; k < g.row[v + 1]; ++k) sum += std::abs((double)g.adj_j[k]);
        degree_w = std::max(degree_w, sum);
    }
    const double ks_max = 1.5, t_hot = 0.8, t_cold = 0.01;
    const double dt = std::min(0.1, 1.5 / (2.0 * ks_max + degree_w));
    const int steps = (int)std::lround(steps0 * 0.1 / dt);
    // Phase quantization to q angular states (a clock register): the state is
    // snapped to multiples of 2*pi/q after every update. Arithmetic stays
    // double -- this isolates STATE cardinality, the question being how many
    // local states are needed for the collective path to exist at all.
    const double qstep = qstates > 0 ? (2.0 * M_PI) / (double)qstates : 0.0;

    const int m = (int)L.members.size();
    std::vector<int> sign((size_t)m, 0);
    if (flip_step) flip_step->assign((size_t)m, {});
    // Local time machine (exp 55). Detector: upstream flipped, this cluster
    // has not, and the expected rotation time has passed -- the exp 49/54
    // late-drive signature. Correction: rewind THIS cluster's schedule --
    // Ks = 0 locally for a window, then rejoin the global ramp. Bounded
    // rescues per cluster so the run always terminates.
    std::vector<int> down((size_t)m, 0), upstream_since((size_t)m, -1);
    std::vector<int> rescue_until((size_t)m, -1), rescues_used((size_t)m, 0);
    const int detect_after = 300, rescue_window = 400, max_rescues = 3;
    int rescues_total = 0;

    out.assign((size_t)g.n, 1);
    for (int step = 0; step < steps; ++step) {
        const double frac = (steps > 1) ? (double)step / (steps - 1) : 1.0;
        const double temp = t_hot * std::pow(t_cold / t_hot, frac);
        const double ks = ks_max * frac;
        for (int v = 0; v < g.n; ++v) {
            double torque = 0.0;
            for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                torque += g.adj_j[k] * std::sin(th[v] - th[g.adj_v[k]]);
            // field h contributes E = h cos(theta); descent adds +h sin(theta)
            // to the same "+ dt * torque" update used for the couplings.
            torque += g.field[v] * std::sin(th[v]);
            const double ks_v = (rescue && rescue_until[L.cluster_of[v]] > step)
                                    ? 0.0 : ks;
            torque -= ks_v * std::sin(2.0 * th[v]);
            fresh[v] = th[v] + dt * torque + std::sqrt(2.0 * temp * dt) * rng.normal();
        }
        std::swap(th, fresh);
        if (rescue) {
            for (int c = 0; c < m; ++c) {
                double sx = 0.0;
                for (int v : L.members[c]) sx += std::cos(th[v]);
                down[c] = sx < 0.0;
            }
            for (int c = 1; c < m; ++c) {
                if (down[c - 1] && !down[c]) {
                    if (upstream_since[c] < 0) upstream_since[c] = step;
                    if (step - upstream_since[c] > detect_after &&
                        rescue_until[c] <= step && rescues_used[c] < max_rescues) {
                        rescue_until[c] = step + rescue_window;
                        ++rescues_used[c];
                        ++rescues_total;
                        upstream_since[c] = step + rescue_window;  // re-arm after
                    }
                } else if (!down[c - 1]) upstream_since[c] = -1;
            }
        }
        if (qstates > 0)
            for (int v = 0; v < g.n; ++v)
                th[v] = qstep * std::round(th[v] / qstep);
        if (trace) {
            const int m2 = (int)L.members.size();
            const bool equil = step >= steps / 8;
            for (int c = 0; c < m2; ++c) {
                double torque_c = 0.0, sx = 0.0, sy = 0.0;
                for (int v : L.members[c]) {
                    for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                        if (L.cluster_of[g.adj_v[k]] != c)
                            torque_c += g.adj_j[k] * std::sin(th[g.adj_v[k]] - th[v]);
                    sx += std::cos(th[v]); sy += std::sin(th[v]);
                }
                const double r = std::sqrt(sx * sx + sy * sy) / L.members[c].size();
                if (equil) {
                    trace->y_eff[c] += std::fabs(torque_c) * dt / L.members[c].size();
                    trace->r_mean[c] += r;
                    trace->r_min[c] = std::min(trace->r_min[c], r);
                }
                const double phi = std::atan2(sy, sx);
                if (trace->have_prev[c]) {
                    double dphi = phi - trace->prev_phi[c];
                    while (dphi > M_PI) dphi -= 2.0 * M_PI;
                    while (dphi < -M_PI) dphi += 2.0 * M_PI;
                    const double tau_n = torque_c / L.members[c].size();
                    const double omega = dphi / dt;
                    if (equil) {
                        trace->work[c] += tau_n * dphi;
                        trace->sum_tw[c] += tau_n * omega;
                        trace->sum_t2[c] += tau_n * tau_n;
                        trace->sum_w2[c] += omega * omega;
                    }
                }
                trace->prev_phi[c] = phi;
                trace->have_prev[c] = 1;
                const double tau_norm = torque_c / L.members[c].size();
                double& old_val = trace->ring[(size_t)c * ClusterTrace::WIN + trace->ring_pos[c]];
                trace->win_signed[c] += tau_norm - old_val;
                trace->win_abs[c] += std::fabs(tau_norm) - std::fabs(old_val);
                old_val = tau_norm;
                trace->ring_pos[c] = (trace->ring_pos[c] + 1) % ClusterTrace::WIN;
                if (trace->ring_pos[c] == 0) trace->ring_full[c] = 1;
                trace->down_now[c] = sx < 0.0;
                if (trace->ring_full[c] && trace->win_abs[c] > 1e-9) {
                    const double coh = std::fabs(trace->win_signed[c]) / trace->win_abs[c];
                    trace->peak_coh[c] = std::max(trace->peak_coh[c], coh);
                    if (coh > 0.9 && trace->first_coh[c] < 0) trace->first_coh[c] = step;
                    // The causal window (Conjecture 5.4, fifth
                    // operationalization): coherence alone fires on the
                    // initialization transient (exp 51), so the window only
                    // counts when (a) the upstream cluster has flipped -- the
                    // front has genuinely arrived -- and (b) the coherent
                    // torque pushes toward the target basin (theta = pi).
                    // Sign: the trace torque is sum J sin(th_j - th_i) over
                    // boundary edges with i inside, while the node drift is
                    // +J sin(th_i - th_j), so the induced rigid-mode velocity
                    // is MINUS the trace torque over k.
                    if (c >= 1 && trace->down_now[c - 1] && coh > 0.9) {
                        double to_target = M_PI - phi;
                        while (to_target > M_PI) to_target -= 2.0 * M_PI;
                        while (to_target < -M_PI) to_target += 2.0 * M_PI;
                        const double drive = -tau_norm * (to_target >= 0 ? 1.0 : -1.0);
                        if (drive > 0.0) {
                            if (trace->first_useful[c] < 0) trace->first_useful[c] = step;
                            // the rigid-mode angular velocity under this drive
                            // is `drive`; accumulating drive*dt is delivered
                            // angle, and pi is what one transition needs.
                            trace->z_impulse[c] += drive * dt / M_PI;
                        }
                    }
                }
            }
        }
        if (flip_step) {
            for (int c = 0; c < m; ++c) {
                int total = 0;
                for (int v : L.members[c]) total += std::cos(th[v]) >= 0.0 ? 1 : -1;
                const int now = total > 0 ? 1 : -1;
                if (now != sign[c]) {
                    (*flip_step)[c].push_back(step);
                    sign[c] = now;
                }
            }
        }
    }
    for (int v = 0; v < g.n; ++v) out[v] = std::cos(th[v]) >= 0.0 ? 1 : -1;
    if (rescues_out) *rescues_out = rescues_total;
    if (trace) {
        const int m2 = (int)L.members.size();
        const double samples = std::max(1.0, (double)(steps - steps / 8));
        for (int c = 0; c < m2; ++c) {
            trace->r_mean[c] /= samples;
            int total = 0;
            for (int v : L.members[c]) total += out[v];
            trace->flipped[c] = total < 0;
        }
    }
}

// Binary anneal with fields, tuned schedule from experiment 42.
static void binaryRun(const Landscape& L, int sweeps, unsigned long long seed,
                      double t_hot, double t_cold, std::vector<signed char>& out) {
    const Graph& g = L.g;
    Rng rng(seed);
    std::vector<signed char> s((size_t)g.n);
    for (int v = 0; v < g.n; ++v) s[v] = rng.uniform() < 0.5 ? -1 : 1;
    double energy = ising(g, s), best = energy;
    out = s;
    for (int sweep = 0; sweep < sweeps; ++sweep) {
        const double frac = (sweeps > 1) ? (double)sweep / (sweeps - 1) : 1.0;
        const double temp = t_hot * std::pow(t_cold / t_hot, frac);
        for (int v = 0; v < g.n; ++v) {
            double fld = g.field[v];
            for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                fld += g.adj_j[k] * s[g.adj_v[k]];
            const double delta = -2.0 * s[v] * fld;
            if (delta <= 0.0 || rng.uniform() < std::exp(-delta / temp)) {
                s[v] = (signed char)-s[v];
                energy += delta;
            }
        }
        if (energy < best) { best = energy; out = s; }
    }
}


// The q-state clock register with LOCAL moves: each node holds c in {0..q-1},
// a proposal moves one node by +-1 step of 2*pi/q, Metropolis-accepted. This
// is the transistor-native primitive: a 2-3 bit node with relational
// couplings, no continuous dynamics anywhere. Prediction fixed in advance
// (MATHEMATICS.md): a neighbor one step behind costs W(1 - cos(2*pi/q)) per
// edge instead of 2W, so the cluster-flip barrier scales as
//     B(q) ~ B(2) * (1 - cos(2*pi/q)) / 2,
// and q itself is a rheostat on the volume barrier.
static double clockEnergy(const Graph& g, const std::vector<int>& c, int q) {
    double e = 0.0;
    for (int k = 0; k < g.edges(); ++k)
        e += g.ej[k] * std::cos(2.0 * M_PI * (c[g.eu[k]] - c[g.ev[k]]) / q);
    for (int v = 0; v < g.n; ++v) e += g.field[v] * std::cos(2.0 * M_PI * c[v] / q);
    return e;
}

static void clockRun(const Landscape& L, int q, int sweeps, unsigned long long seed,
                     double t_hot, double t_cold, std::vector<signed char>& out,
                     const std::vector<int>* start = nullptr, double* barrier = nullptr,
                     double ground = 0.0, bool* escaped = nullptr) {
    const Graph& g = L.g;
    Rng rng(seed);
    std::vector<int> c((size_t)g.n);
    if (start) c = *start;
    else for (int v = 0; v < g.n; ++v) c[v] = rng.below(q);
    std::vector<double> ctab((size_t)q);
    for (int j = 0; j < q; ++j) ctab[j] = std::cos(2.0 * M_PI * j / q);
    auto localE = [&](int v, int cv) {
        double e = 0.0;
        for (int k = g.row[v]; k < g.row[v + 1]; ++k) {
            int d = cv - c[g.adj_v[k]]; d %= q; if (d < 0) d += q;
            e += g.adj_j[k] * ctab[d];
        }
        int d = cv % q; if (d < 0) d += q;
        return e + g.field[v] * ctab[d];
    };
    double energy = clockEnergy(g, c, q);
    const double e0 = energy;
    double peak = energy;
    if (escaped) *escaped = false;
    for (int sweep = 0; sweep < sweeps; ++sweep) {
        const double frac = (sweeps > 1) ? (double)sweep / (sweeps - 1) : 1.0;
        const double temp = t_hot * std::pow(t_cold / t_hot, frac);
        for (int v = 0; v < g.n; ++v) {
            const int stepdir = (q == 2) ? 1 : (rng.uniform() < 0.5 ? 1 : q - 1);
            const int prop = (c[v] + stepdir) % q;
            const double delta = localE(v, prop) - localE(v, c[v]);
            if (delta <= 0.0 || rng.uniform() < std::exp(-delta / temp)) {
                c[v] = prop;
                energy += delta;
                peak = std::max(peak, energy);
                if (escaped && !*escaped && energy <= ground + 1e-9) {
                    *escaped = true;
                    if (barrier) *barrier = peak - e0;
                }
            }
        }
    }
    out.assign((size_t)g.n, 1);
    for (int v = 0; v < g.n; ++v) {
        // Index-based readout with an explicit tie convention: down iff the
        // angle lies strictly inside (pi/2, 3pi/2). The float and integer
        // cosine tables disagree on the SIGN OF ZERO at the perpendicular
        // states (cos(3pi/2) = -6e-17 vs round(...) = 0), so a value-based
        // readout gives the two cells different tie conventions -- one of the
        // two sources of the exp-50 anomaly, found by the bisection.
        int d = c[v] % q; if (d < 0) d += q;
        out[v] = (4 * d > q && 4 * d < 3 * q) ? -1 : 1;
    }
}


// The fully-integer clock cell: not only the state but the entire datapath is
// quantized, exactly as an ASIC/FPGA cell would hold it --
//   state        c in [0, q)                        ceil(log2 q) bits
//   cosine table ctab[j] = round(C cos(2 pi j/q)),  C = 2^(cbits-1) - 1
//   couplings    J in {-1, +1}, field as small int
//   Delta-E      integer accumulator, width = ceil(log2(2C(deg_max+|h|))) + 1
//   acceptance   ROM of 16-bit thresholds indexed by (Delta-E, temperature
//                step), 32 temperature levels: accept if rng16 < ROM[t][d].
// No float touches the inner loop. This is the object whose survival decides
// whether the level-2 prototype is a small digital cell.
static void clockRunInt(const Landscape& L, int q, int sweeps, unsigned long long seed,
                        double t_hot, double t_cold, int cbits,
                        std::vector<signed char>& out, int* accum_bits = nullptr) {
    const Graph& g = L.g;
    Rng rng(seed);
    const int C = (1 << (cbits - 1)) - 1;
    std::vector<int> ctab((size_t)q);
    for (int j = 0; j < q; ++j) ctab[j] = (int)std::lround(C * std::cos(2.0 * M_PI * j / q));
    std::vector<int> hint((size_t)g.n);
    int hmax = 0;
    for (int v = 0; v < g.n; ++v) {
        hint[v] = (int)std::lround(g.field[v]);
        hmax = std::max(hmax, std::abs(hint[v]));
    }
    int deg_max = 0;
    for (int v = 0; v < g.n; ++v) deg_max = std::max(deg_max, g.row[v + 1] - g.row[v]);
    const int dmax = 2 * C * (deg_max + hmax);
    if (accum_bits) {
        int bits = 1;
        while ((1 << bits) <= dmax) ++bits;
        *accum_bits = bits + 1;                     // sign bit
    }
    const int TLEVELS = 32;
    std::vector<unsigned short> rom((size_t)TLEVELS * (dmax + 1));
    for (int t = 0; t < TLEVELS; ++t) {
        const double frac = ((double)t + 0.5) / TLEVELS;   // plateau midpoint
        const double temp = t_hot * std::pow(t_cold / t_hot, frac);
        for (int d = 0; d <= dmax; ++d) {
            const double a = std::exp(-((double)d / C) / temp) * 65536.0;
            rom[(size_t)t * (dmax + 1) + d] =
                (unsigned short)std::min(65535.0, std::max(0.0, a));
        }
    }
    std::vector<int> c((size_t)g.n);
    for (int v = 0; v < g.n; ++v) c[v] = rng.below(q);
    auto localE = [&](int v, int cv) {
        int e = 0;
        for (int k = g.row[v]; k < g.row[v + 1]; ++k) {
            int d = cv - c[g.adj_v[k]]; d %= q; if (d < 0) d += q;
            e += g.adj_j[k] * ctab[d];
        }
        int d = cv % q; if (d < 0) d += q;
        return e + hint[v] * ctab[d];
    };
    for (int sweep = 0; sweep < sweeps; ++sweep) {
        const int t_idx = std::min(TLEVELS - 1,
            (int)((long long)sweep * TLEVELS / std::max(1, sweeps)));
        const unsigned short* row = &rom[(size_t)t_idx * (dmax + 1)];
        for (int v = 0; v < g.n; ++v) {
            const int stepdir = (q == 2) ? 1 : (rng.uniform() < 0.5 ? 1 : q - 1);
            const int prop = (c[v] + stepdir) % q;
            const int delta = localE(v, prop) - localE(v, c[v]);
            if (delta <= 0 || (unsigned short)(rng.next() >> 48) < row[std::min(delta, dmax)])
                c[v] = prop;
        }
    }
    out.assign((size_t)g.n, 1);
    for (int v = 0; v < g.n; ++v) {
        int d = c[v] % q; if (d < 0) d += q;
        out[v] = (4 * d > q && 4 * d < 3 * q) ? -1 : 1;   // same tie convention
    }
}

// Two complete-8 clusters, 2 antiferro boundary edges, planted trap: the
// escape instance for the clock barrier law.
static Landscape makeEscapePair(unsigned long long seed) {
    Landscape L;
    Rng rng(seed);
    const int k = 8;
    std::vector<std::pair<int, int>> edges;
    for (int c = 0; c < 2; ++c) {
        L.topo.push_back("complete");
        internalEdges("complete", k, rng, edges);
        L.lambda2.push_back((double)k);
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


// Experiment 55, arm B: checkpoint rollback with future-derived correction.
// Not a restart -- causal backtracking. Timeline 1 runs normally, saving
// (state, PRNG state) checkpoints; on failure it has LEARNED where the front
// arrived (t_front) and which cluster locked too early. Timeline 2 restores
// the checkpoint just before that moment -- the identical past, byte for
// byte, PRNG included -- and replays it with one piece of knowledge from the
// first timeline's future: the stalled cluster's Ks is held open until the
// front has arrived and had time to act. Physics does not rewind time; a
// computation rewinds state.
struct RollbackResult { bool base_done, final_done; int rollbacks; double extra_frac; };

static RollbackResult rollbackRun(const Landscape& L, int steps0,
                                  unsigned long long seed) {
    const Graph& g = L.g;
    const int m = (int)L.members.size();
    Rng rng(seed);
    std::vector<double> th((size_t)g.n), fresh((size_t)g.n);
    for (int v = 0; v < g.n; ++v) th[v] = rng.uniform() * 2.0 * M_PI;

    double degree_w = 0.0;
    for (int v = 0; v < g.n; ++v) {
        double sum = std::fabs(g.field[v]);
        for (int k = g.row[v]; k < g.row[v + 1]; ++k) sum += std::abs((double)g.adj_j[k]);
        degree_w = std::max(degree_w, sum);
    }
    const double ks_max = 1.5, t_hot = 0.8, t_cold = 0.01;
    const double dt = std::min(0.1, 1.5 / (2.0 * ks_max + degree_w));
    const int steps = (int)std::lround(steps0 * 0.1 / dt);
    const int snap_every = 512;

    std::vector<std::vector<double>> snap_th;
    std::vector<unsigned long long> snap_rng;
    std::vector<int> snap_step;

    std::vector<int> down((size_t)m, 0), t_front((size_t)m, -1);
    // correction learned from a previous timeline: hold this cluster's Ks at
    // zero until the given step, then rejoin the global ramp
    int corrected_cluster = -1, hold_until = -1;

    RollbackResult res{false, false, 0, 0.0};
    int start_step = 0;
    long long extra_steps = 0;

    for (int attempt = 0; attempt < 3; ++attempt) {
        for (int c = 0; c < m; ++c) { down[c] = 0; t_front[c] = -1; }
        if (attempt == 0) { snap_th.clear(); snap_rng.clear(); snap_step.clear(); }

        for (int step = start_step; step < steps; ++step) {
            if (attempt == 0 && step % snap_every == 0) {
                snap_th.push_back(th);
                snap_rng.push_back(rng.state);
                snap_step.push_back(step);
            }
            const double frac = (steps > 1) ? (double)step / (steps - 1) : 1.0;
            const double temp = t_hot * std::pow(t_cold / t_hot, frac);
            const double ks = ks_max * frac;
            for (int v = 0; v < g.n; ++v) {
                double torque = 0.0;
                for (int k = g.row[v]; k < g.row[v + 1]; ++k)
                    torque += g.adj_j[k] * std::sin(th[v] - th[g.adj_v[k]]);
                torque += g.field[v] * std::sin(th[v]);
                const bool held = L.cluster_of[v] == corrected_cluster && step < hold_until;
                torque -= (held ? 0.0 : ks) * std::sin(2.0 * th[v]);
                fresh[v] = th[v] + dt * torque + std::sqrt(2.0 * temp * dt) * rng.normal();
            }
            std::swap(th, fresh);
            for (int c = 0; c < m; ++c) {
                double sx = 0.0;
                for (int v : L.members[c]) sx += std::cos(th[v]);
                down[c] = sx < 0.0;
            }
            for (int c = 1; c < m; ++c)
                if (down[c - 1] && !down[c] && t_front[c] < 0) t_front[c] = step;
            if (attempt > 0) ++extra_steps;
        }

        bool all = true;
        for (int c = 0; c < m; ++c) all = all && down[c];
        if (attempt == 0) res.base_done = all;
        if (all) { res.final_done = true; break; }

        // identify the front-face stall and its lateness; roll back to the
        // checkpoint just before the front arrived, correct, replay.
        int cstar = -1;
        for (int c = 1; c < m; ++c)
            if (down[c - 1] && !down[c]) { cstar = c; break; }
        if (cstar < 0 || t_front[cstar] < 0) break;      // not a late-drive stall
        int snap = 0;
        for (size_t i = 0; i < snap_step.size(); ++i)
            if (snap_step[i] <= std::max(0, t_front[cstar] - 200)) snap = (int)i;
        th = snap_th[snap];
        rng.state = snap_rng[snap];
        start_step = snap_step[snap];
        corrected_cluster = cstar;
        hold_until = t_front[cstar] + 600;
        ++res.rollbacks;
    }
    res.extra_frac = (double)extra_steps / steps;
    return res;
}

// ------------------------------------------------------------ the landscapes

// A ring of ten clusters, five topologies twice each, antiferro inter-cluster.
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
        L.lambda2.push_back(lambdaTwo(edges, k));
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

// A chain of eight complete-8 clusters, ferro inter-cluster, with a field
// holding only cluster 0. Solving = flipping every cluster in sequence.
static Landscape makeCascadeLandscape(unsigned long long seed) {
    Landscape L;
    Rng rng(seed);
    const int m = 8, k = 8;
    std::vector<std::pair<int, int>> edges;
    for (int c = 0; c < m; ++c) {
        L.topo.push_back("complete");
        internalEdges("complete", k, rng, edges);
        L.lambda2.push_back((double)k);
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
    for (int v : L.members[0]) L.g.field[v] = 3.0;   // E = h*s: prefers s = -1
    return L;
}

// Per-cluster resolution against the ground pattern, gauge-fixed: the global
// Z2 flip costs nothing, so a cluster counts as resolved under the better of
// the two gauges. Coherence alone is also reported (>= 7/8 majority).
struct Resolution { double coherent = 0, correct = 0; };

static void scorePredict(const Landscape& L, const std::vector<signed char>& s,
                         std::vector<Resolution>& acc) {
    const int m = (int)L.members.size();
    std::vector<int> majority((size_t)m);
    std::vector<double> coherence((size_t)m);
    for (int c = 0; c < m; ++c) {
        int total = 0;
        for (int v : L.members[c]) total += s[v];
        majority[c] = total >= 0 ? 1 : -1;
        coherence[c] = std::fabs((double)total) / L.members[c].size();
    }
    // ground pattern is alternating around the ring; two gauges
    int correct_a = 0, correct_b = 0;
    for (int c = 0; c < m; ++c) {
        const int want_a = (c % 2 == 0) ? 1 : -1;
        if (majority[c] == want_a) ++correct_a; else ++correct_b;
    }
    const int gauge = (correct_a >= correct_b) ? 1 : -1;
    for (int c = 0; c < m; ++c) {
        const int want = gauge * ((c % 2 == 0) ? 1 : -1);
        const bool coh = coherence[c] >= 0.75;
        acc[c].coherent += coh;
        acc[c].correct += (coh && majority[c] == want);
    }
}

// ---------------------------------------------------------------- self-check

static int selfCheck() {
    int failures = 0;

    // 1. Predict landscape: the alternating pattern is the ground of the
    //    inter-cluster part, and its energy matches the closed form.
    {
        Landscape L = makePredictLandscape(11ull);
        std::vector<signed char> alt((size_t)L.g.n);
        for (int v = 0; v < L.g.n; ++v)
            alt[v] = (L.cluster_of[v] % 2 == 0) ? 1 : -1;
        double internal = 0.0;
        for (int e = 0; e < L.g.edges(); ++e)
            if (L.g.ej[e] < 0) internal += L.g.ej[e];      // all internal satisfied
        const double expect = internal - 20.0;             // 20 antiferro edges satisfied
        const double got = ising(L.g, alt);
        const bool ok = std::fabs(got - expect) < 1e-9;
        if (!ok) ++failures;
        std::printf("%-30s %.0f/%.0f  %s\n", "predict ground energy", got, expect,
                    ok ? "ok" : "FAIL");
    }

    // 2. Cascade landscape: all-(+1) is a strict binary local minimum even
    //    with the anchor field -- the chain cannot start by single flips.
    {
        Landscape L = makeCascadeLandscape(13ull);
        std::vector<signed char> s((size_t)L.g.n, 1);
        const double base = ising(L.g, s);
        bool strict = true;
        for (int v = 0; v < L.g.n; ++v) {
            s[v] = -1;
            strict = strict && (ising(L.g, s) > base + 1e-12);
            s[v] = 1;
        }
        if (!strict) ++failures;
        std::printf("%-30s %s\n", "cascade trap strict for flips", strict ? "ok" : "FAIL");
    }

    // 3. And the all-(-1) state is strictly lower: the cascade is worth making.
    {
        Landscape L = makeCascadeLandscape(13ull);
        std::vector<signed char> up((size_t)L.g.n, 1), down((size_t)L.g.n, -1);
        const bool ok = ising(L.g, down) < ising(L.g, up) - 10.0;
        if (!ok) ++failures;
        std::printf("%-30s up %.0f down %.0f  %s\n", "cascade ground is flipped",
                    ising(L.g, up), ising(L.g, down), ok ? "ok" : "FAIL");
    }

    // 4. Field handling is consistent between representations: the coupling+
    //    field energy of binarized phases equals the Ising energy with field.
    {
        Landscape L = makeCascadeLandscape(13ull);
        Rng rng(9ull);
        double worst = 0.0;
        for (int trial = 0; trial < 32; ++trial) {
            std::vector<double> th((size_t)L.g.n);
            std::vector<signed char> s((size_t)L.g.n);
            for (int v = 0; v < L.g.n; ++v) {
                const bool up = rng.uniform() < 0.5;
                th[v] = up ? 0.0 : M_PI;
                s[v] = up ? 1 : -1;
            }
            double e = 0.0;
            for (int k = 0; k < L.g.edges(); ++k)
                e += L.g.ej[k] * std::cos(th[L.g.eu[k]] - th[L.g.ev[k]]);
            for (int v = 0; v < L.g.n; ++v) e += L.g.field[v] * std::cos(th[v]);
            worst = std::max(worst, std::fabs(e - ising(L.g, s)));
        }
        const bool ok = worst < 1e-9;
        if (!ok) ++failures;
        std::printf("%-30s worst %.2e  %s\n", "field consistency", worst, ok ? "ok" : "FAIL");
    }

    std::printf("%s\n", failures == 0 ? "self-check PASSED" : "self-check FAILED");
    return failures == 0 ? 0 : 1;
}

}  // namespace nspc

int main(int argc, char** argv) {
    using namespace nspc;
    bool check = false, predict = false, cascade = false, stall = false, bits_mode = false, qscan = false, datapath = false, timing = false, bisect = false, causal = false, rescue_mode = false, rollback_mode = false, vectors = false, passcost = false, cascade_fair = false;
    int seeds = 25, instances = 8;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--predict")) predict = true;
        else if (!std::strcmp(argv[i], "--cascade")) cascade = true;
        else if (!std::strcmp(argv[i], "--stall")) stall = true;
        else if (!std::strcmp(argv[i], "--bits")) bits_mode = true;
        else if (!std::strcmp(argv[i], "--qscan")) qscan = true;
        else if (!std::strcmp(argv[i], "--datapath")) datapath = true;
        else if (!std::strcmp(argv[i], "--timing")) timing = true;
        else if (!std::strcmp(argv[i], "--bisect")) bisect = true;
        else if (!std::strcmp(argv[i], "--causal")) causal = true;
        else if (!std::strcmp(argv[i], "--rescue")) rescue_mode = true;
        else if (!std::strcmp(argv[i], "--rollback")) rollback_mode = true;
        else if (!std::strcmp(argv[i], "--vectors")) vectors = true;
        else if (!std::strcmp(argv[i], "--passcost")) passcost = true;
        else if (!std::strcmp(argv[i], "--cascade-fair")) cascade_fair = true;
        else if (!std::strcmp(argv[i], "--instances") && i + 1 < argc)
            instances = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--seeds") && i + 1 < argc) seeds = std::atoi(argv[++i]);
    }
    if (check) return selfCheck();





    if (timing) {
        // The timing predictor of Conjecture 5.4 (fourth operationalization):
        // t_coh = first step with windowed C_tau > 0.9; t_lock = the step at
        // which the Ks ramp crosses the rigid-mode locking threshold. From
        // Prop 4.7 the rotation is blocked when the peak pinning torque
        // Ks*k exceeds the boundary drive f*W_b (two ferro edges, W=1), so
        // Ks* = 2/8 = 0.25 and, on the linear ramp Ks = 1.5*frac,
        // t_lock = steps/6. Prediction: flip iff t_coh < t_lock.
        Landscape L = makeCascadeLandscape(13ull);
        const int m = (int)L.members.size();
        long long tp = 0, fn = 0, fp = 0, tn = 0;
        std::vector<double> coh_f, coh_s;
        double t_lock_frac = (2.0 / 8.0) / 1.5;
        for (int seed = 0; seed < seeds; ++seed) {
            ClusterTrace tr;
            tr.init(m);
            std::vector<signed char> s;
            relationalRun(L, 8192, 500ull + seed, s, nullptr, 0, &tr);
            // recompute actual step count of this run (adaptive dt)
            for (int c = 1; c < m; ++c) {
                const double fcoh = tr.first_coh[c];
                const bool early = fcoh >= 0 && fcoh < t_lock_frac * 8192 * (0.1 / 0.1) * 1.0
                                   * 1.0 * 1.0 * 1.0 * 1.0 * 1.0 * 8192.0 / 8192.0;
                (void)early;
            }
            // steps actually executed: recover from the trace ring... use the
            // same formula as relationalRun: dt depends on the landscape, and
            // for the cascade landscape dt = 0.1 so steps = 8192.
            const double t_lock = t_lock_frac * 8192.0;
            for (int c = 1; c < m; ++c) {
                const bool pred_flip = tr.first_coh[c] >= 0 && tr.first_coh[c] < t_lock;
                if (tr.flipped[c]) {
                    if (pred_flip) ++tp; else ++fn;
                    if (tr.first_coh[c] >= 0) coh_f.push_back((double)tr.first_coh[c]);
                } else {
                    if (pred_flip) ++fp; else ++tn;
                    if (tr.first_coh[c] >= 0) coh_s.push_back((double)tr.first_coh[c]);
                }
            }
        }
        auto med = [](std::vector<double> v) {
            if (v.empty()) return -1.0;
            std::sort(v.begin(), v.end());
            return v[v.size() / 2];
        };
        const double acc = (double)(tp + tn) / std::max(1LL, tp + tn + fp + fn);
        std::printf("t_lock_step,%.0f,of,8192\n", t_lock_frac * 8192.0);
        std::printf("group,count,median_t_coh\n");
        std::printf("flipped,%lld,%.0f\n", tp + fn, med(coh_f));
        std::printf("stalled,%lld,%.0f\n", fp + tn, med(coh_s));
        std::printf("predictor,accuracy,%.3f,tp,%lld,fn,%lld,fp,%lld,tn,%lld\n",
                    acc, tp, fn, fp, tn);
        return 0;
    }


    if (bisect) {
        // The acceptance bisection: along the FLOAT clock trajectory, every
        // positive-delta decision is evaluated by BOTH rules on the same
        // 64-bit random draw (r53 = top 53 bits for float, r16 = top 16 bits
        // for the ROM -- consistent by construction: r16 = floor(r53*2^16)).
        // Logged: conditional bias E[P_float - P_ROM] and decision mismatches
        // by delta/T bin. This isolates the acceptance rule exactly: same
        // states, same proposals, same randomness.
        Landscape L = makeCascadeLandscape(13ull);
        const Graph& g = L.g;
        for (int cbits : {12, 4}) {
            const int C = (1 << (cbits - 1)) - 1;
            const int q = 8;
            std::vector<double> ctab_f((size_t)q);
            std::vector<int> ctab_i((size_t)q);
            for (int j = 0; j < q; ++j) {
                ctab_f[j] = std::cos(2.0 * M_PI * j / q);
                ctab_i[j] = (int)std::lround(C * ctab_f[j]);
            }
            std::vector<int> hint((size_t)g.n);
            int hmax = 0, deg_max = 0;
            for (int v = 0; v < g.n; ++v) {
                hint[v] = (int)std::lround(g.field[v]);
                hmax = std::max(hmax, std::abs(hint[v]));
                deg_max = std::max(deg_max, g.row[v + 1] - g.row[v]);
            }
            const int dmax = 2 * C * (deg_max + hmax);
            const int TLEV = 32;
            std::vector<unsigned short> rom((size_t)TLEV * (dmax + 1));
            for (int t = 0; t < TLEV; ++t) {
                const double frac = (double)t / (TLEV - 1);
                const double temp = 1.6 * std::pow(0.005 / 1.6, frac);
                for (int d = 0; d <= dmax; ++d)
                    rom[(size_t)t * (dmax + 1) + d] = (unsigned short)std::min(65535.0,
                        std::max(0.0, std::exp(-((double)d / C) / temp) * 65536.0));
            }
            const int BINS = 6;
            const double edges[BINS + 1] = {0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 1e300};
            long long count[BINS] = {0}, mismatch[BINS] = {0};
            double bias[BINS] = {0};
            const int sweeps = 8192;
            for (int seed = 0; seed < 5; ++seed) {
                Rng rng(700ull + seed);
                std::vector<int> c((size_t)g.n);
                for (int v = 0; v < g.n; ++v) c[v] = rng.below(q);
                auto localF = [&](int v, int cv) {
                    double e = 0.0;
                    for (int k = g.row[v]; k < g.row[v + 1]; ++k) {
                        int d = cv - c[g.adj_v[k]]; d %= q; if (d < 0) d += q;
                        e += g.adj_j[k] * ctab_f[d];
                    }
                    int d = cv % q; if (d < 0) d += q;
                    return e + g.field[v] * ctab_f[d];
                };
                auto localI = [&](int v, int cv) {
                    int e = 0;
                    for (int k = g.row[v]; k < g.row[v + 1]; ++k) {
                        int d = cv - c[g.adj_v[k]]; d %= q; if (d < 0) d += q;
                        e += g.adj_j[k] * ctab_i[d];
                    }
                    int d = cv % q; if (d < 0) d += q;
                    return e + hint[v] * ctab_i[d];
                };
                for (int sweep = 0; sweep < sweeps; ++sweep) {
                    const double frac = (double)sweep / (sweeps - 1);
                    const double temp = 1.6 * std::pow(0.005 / 1.6, frac);
                    const int t_idx = (int)((long long)sweep * (TLEV - 1) / (sweeps - 1));
                    const unsigned short* row = &rom[(size_t)t_idx * (dmax + 1)];
                    for (int v = 0; v < g.n; ++v) {
                        const int stepdir = rng.uniform() < 0.5 ? 1 : q - 1;
                        const int prop = (c[v] + stepdir) % q;
                        const double df = localF(v, prop) - localF(v, c[v]);
                        const int di = localI(v, prop) - localI(v, c[v]);
                        bool accept;
                        if (df <= 0.0) accept = true;
                        else {
                            const unsigned long long raw = rng.next();
                            const double r53 = (double)(raw >> 11) * (1.0 / 9007199254740992.0);
                            const unsigned short r16 = (unsigned short)(raw >> 48);
                            const double p_float = std::exp(-df / temp);
                            const unsigned short thr = (di <= 0) ? 65535
                                : row[std::min(di, dmax)];
                            const bool a_f = r53 < p_float;
                            const bool a_r = r16 < thr;
                            const double x = df / temp;
                            int b = 0;
                            while (b < BINS - 1 && x >= edges[b + 1]) ++b;
                            ++count[b];
                            bias[b] += p_float - (double)thr / 65536.0;
                            if (a_f != a_r) ++mismatch[b];
                            accept = a_f;               // reference trajectory
                        }
                        if (accept) c[v] = prop;
                    }
                }
            }
            std::printf("cbits=%d\nbin_dE_over_T,count,mean_bias_Pfloat_minus_Prom,mismatch_rate\n",
                        cbits);
            for (int b = 0; b < BINS; ++b)
                std::printf("[%.2f-%.2f),%lld,%+.5f,%.5f\n", edges[b],
                            b == BINS - 1 ? 99.0 : edges[b + 1], count[b],
                            count[b] ? bias[b] / count[b] : 0.0,
                            count[b] ? (double)mismatch[b] / count[b] : 0.0);
        }
        return 0;
    }





    if (vectors) {
        // Golden vectors for the Cyclone IV version-A equivalence engine
        // (hw/cyclone4). This block replicates clockRunInt at cbits = 4,
        // q = 8 EXACTLY -- same RNG call order, same clamping, same strict
        // threshold compare -- while dumping every memory the RTL loads and
        // the states it must reproduce. If this block and clockRunInt ever
        // disagree, the self-check philosophy applies: the vectors are wrong,
        // not the hardware.
        Landscape L = makeCascadeLandscape(13ull);
        const Graph& g = L.g;
        const int q = 8, cbits = 4, sweeps = 8192, TLEV = 32, mid = 1024;
        const unsigned long long seed = 700ull;
        const int C = (1 << (cbits - 1)) - 1;
        std::vector<int> ctab((size_t)q);
        for (int j = 0; j < q; ++j) ctab[j] = (int)std::lround(C * std::cos(2.0 * M_PI * j / q));

        // CSR with field terms folded in as virtual neighbors of state 0
        std::vector<int> row, entJ, entN, entF;
        row.push_back(0);
        int deg_max = 0, hmax = 0;
        for (int v = 0; v < g.n; ++v) {
            int deg = 0;
            for (int k = g.row[v]; k < g.row[v + 1]; ++k) {
                entJ.push_back(g.adj_j[k]); entN.push_back(g.adj_v[k]);
                entF.push_back(0); ++deg;
            }
            const int h = (int)std::lround(g.field[v]);
            if (h != 0) { entJ.push_back(h); entN.push_back(0); entF.push_back(1); }
            row.push_back((int)entJ.size());
            deg_max = std::max(deg_max, deg);
            hmax = std::max(hmax, std::abs(h));
        }
        const int dmax = 2 * C * (deg_max + hmax);

        std::vector<unsigned short> rom((size_t)TLEV * (dmax + 1));
        for (int t = 0; t < TLEV; ++t) {
            const double frac = ((double)t + 0.5) / TLEV;
            const double temp = 1.6 * std::pow(0.005 / 1.6, frac);
            for (int d = 0; d <= dmax; ++d)
                rom[(size_t)t * (dmax + 1) + d] = (unsigned short)std::min(65535.0,
                    std::max(0.0, std::exp(-((double)d / C) / temp) * 65536.0));
        }

        // --- the reference dynamics, instrumented ---
        Rng rng(seed);
        std::vector<int> c((size_t)g.n);
        for (int v = 0; v < g.n; ++v) c[v] = rng.below(q);
        std::vector<int> c_mid;
        auto localE = [&](int v, int cv) {
            int e = 0;
            for (int k = row[v]; k < row[v + 1]; ++k) {
                const int sj = entF[k] ? 0 : c[entN[k]];
                int d = cv - sj; d %= q; if (d < 0) d += q;
                e += entJ[k] * ctab[d];
            }
            return e;
        };
        for (int sweep = 0; sweep < sweeps; ++sweep) {
            if (sweep == mid) c_mid = c;
            const int t_idx = std::min(TLEV - 1, sweep * TLEV / sweeps);
            const unsigned short* r = &rom[(size_t)t_idx * (dmax + 1)];
            for (int v = 0; v < g.n; ++v) {
                const int stepdir = (rng.uniform() < 0.5) ? 1 : q - 1;
                const int prop = (c[v] + stepdir) % q;
                const int delta = localE(v, prop) - localE(v, c[v]);
                if (delta <= 0 ||
                    (unsigned short)(rng.next() >> 48) < r[std::min(delta, dmax)])
                    c[v] = prop;
            }
        }

        // --- dumps ---
        auto hexdump = [&](const char* name, auto&& writer) {
            FILE* f = std::fopen(name, "w");
            writer(f);
            std::fclose(f);
            std::printf("wrote %s\n", name);
        };
        hexdump("csr_row.hex", [&](FILE* f) {
            for (int v = 0; v <= g.n; ++v) std::fprintf(f, "%04x\n", row[v]);
        });
        hexdump("csr_ent.hex", [&](FILE* f) {
            for (size_t k = 0; k < entJ.size(); ++k) {
                const unsigned j7 = (unsigned)(entJ[k] & 0x7f);
                std::fprintf(f, "%04x\n",
                             (entF[k] << 15) | (j7 << 8) | (entN[k] & 0xff));
            }
        });
        hexdump("rom.hex", [&](FILE* f) {
            for (auto w : rom) std::fprintf(f, "%04x\n", (unsigned)w);
        });
        hexdump("golden_mid.hex", [&](FILE* f) {
            for (int v = 0; v < g.n; ++v) std::fprintf(f, "%x\n", c_mid[v]);
        });
        hexdump("golden_final.hex", [&](FILE* f) {
            for (int v = 0; v < g.n; ++v) std::fprintf(f, "%x\n", c[v]);
        });
        hexdump("params.vh", [&](FILE* f) {
            std::fprintf(f, "`define N %d\n", g.n);
            std::fprintf(f, "`define ENTRIES %d\n", (int)entJ.size());
            std::fprintf(f, "`define SWEEPS %d\n", sweeps);
            std::fprintf(f, "`define MID_SWEEPS %d\n", mid);
            std::fprintf(f, "`define TLEV %d\n", TLEV);
            std::fprintf(f, "`define DMAX 16'd%d\n", dmax);
            std::fprintf(f, "`define ROMWORDS %d\n", TLEV * (dmax + 1));
            std::fprintf(f, "`define SEED 64'd%llu\n", (unsigned long long)seed);
        });
        std::printf("N=%d entries=%d dmax=%d romwords=%d\n",
                    g.n, (int)entJ.size(), dmax, TLEV * (dmax + 1));
        return 0;
    }

    if (rollback_mode) {
        // Arm B of experiment 55: causal rollback. Timeline 1 fails and
        // thereby teaches (where, which cluster, when the front arrived);
        // timeline 2 restores the identical past and replays with that one
        // future-derived correction. Up to two rollbacks per seed.
        Landscape L = makeCascadeLandscape(13ull);
        int base_done = 0, final_done = 0, converted = 0;
        long long rollbacks = 0;
        double extra = 0.0;
        for (int seed = 0; seed < seeds; ++seed) {
            const RollbackResult r = rollbackRun(L, 8192, 500ull + seed);
            if (r.base_done) ++base_done;
            if (r.final_done) ++final_done;
            if (!r.base_done && r.final_done) ++converted;
            rollbacks += r.rollbacks;
            extra += r.extra_frac;
        }
        std::printf("baseline_completed,%d,of,%d\n", base_done, seeds);
        std::printf("with_rollback_completed,%d,of,%d\n", final_done, seeds);
        std::printf("stalls_converted,%d\nmean_rollbacks,%.2f\nmean_extra_compute_frac,%.2f\n",
                    converted, (double)rollbacks / seeds, extra / seeds);
        return 0;
    }

    if (rescue_mode) {
        // Experiment 55, the local time machine. Prediction fixed in advance:
        // if stalls are late drive against a closed pinning (exps 49, 54),
        // then locally rewinding the one late cluster's Ks and re-closing it
        // should convert most stalls: completion 16/25 -> >= 22/25 at the
        // original seeds. This is an INTERVENTION test of the mechanism: it
        // either works or the late-drive reading is wrong.
        Landscape L = makeCascadeLandscape(13ull);
        const int m = (int)L.members.size();
        int base_done = 0, rescue_done = 0, converted = 0, broken = 0;
        long long rescues_sum = 0;
        for (int seed = 0; seed < seeds; ++seed) {
            std::vector<signed char> s;
            relationalRun(L, 8192, 500ull + seed, s, nullptr, 0, nullptr, false);
            bool base_all = true;
            for (int c = 0; c < m; ++c) {
                int total = 0;
                for (int v : L.members[c]) total += s[v];
                base_all = base_all && total < 0;
            }
            int rescues = 0;
            relationalRun(L, 8192, 500ull + seed, s, nullptr, 0, nullptr, true, &rescues);
            rescues_sum += rescues;
            bool resc_all = true;
            for (int c = 0; c < m; ++c) {
                int total = 0;
                for (int v : L.members[c]) total += s[v];
                resc_all = resc_all && total < 0;
            }
            if (base_all) ++base_done;
            if (resc_all) ++rescue_done;
            if (!base_all && resc_all) ++converted;
            if (base_all && !resc_all) ++broken;
        }
        std::printf("baseline_completed,%d,of,%d\n", base_done, seeds);
        std::printf("rescue_completed,%d,of,%d\n", rescue_done, seeds);
        std::printf("stalls_converted,%d\nsuccesses_broken,%d\nmean_rescues_per_run,%.2f\n",
                    converted, broken, (double)rescues_sum / seeds);
        return 0;
    }

    if (causal) {
        // Fifth operationalization of Conjecture 5.4: predict flip iff the
        // first USEFUL window (upstream flipped + coherent + directed toward
        // the target basin) arrives before the locking step t_lock = steps/6.
        Landscape L = makeCascadeLandscape(13ull);
        const int m = (int)L.members.size();
        const double t_lock = (2.0 / 8.0) / 1.5 * 8192.0;
        long long tp = 0, fn = 0, fp = 0, tn = 0;
        std::vector<double> tu_f, tu_s, z_f, z_s;
        long long ztp = 0, zfn = 0, zfp = 0, ztn = 0;
        for (int seed = 0; seed < seeds; ++seed) {
            ClusterTrace tr;
            tr.init(m);
            std::vector<signed char> s;
            relationalRun(L, 8192, 500ull + seed, s, nullptr, 0, &tr);
            for (int c = 1; c < m; ++c) {
                const bool pred_flip = tr.first_useful[c] >= 0 &&
                                       tr.first_useful[c] < t_lock;
                const bool pred_z = tr.z_impulse[c] >= 1.0;
                if (tr.flipped[c]) {
                    if (pred_flip) ++tp; else ++fn;
                    if (pred_z) ++ztp; else ++zfn;
                    if (tr.first_useful[c] >= 0) tu_f.push_back((double)tr.first_useful[c]);
                    z_f.push_back(tr.z_impulse[c]);
                } else {
                    if (pred_flip) ++fp; else ++tn;
                    if (pred_z) ++zfp; else ++ztn;
                    if (tr.first_useful[c] >= 0) tu_s.push_back((double)tr.first_useful[c]);
                    z_s.push_back(tr.z_impulse[c]);
                }
            }
        }
        auto med = [](std::vector<double> v) {
            if (v.empty()) return -1.0;
            std::sort(v.begin(), v.end());
            return v[v.size() / 2];
        };
        const double acc = (double)(tp + tn) / std::max(1LL, tp + tn + fp + fn);
        const double base = (double)(tp + fn) / std::max(1LL, tp + tn + fp + fn);
        std::printf("t_lock,%.0f\n", t_lock);
        std::printf("group,count,with_useful_window,median_t_useful\n");
        std::printf("flipped,%lld,%zu,%.0f\n", tp + fn, tu_f.size(), med(tu_f));
        std::printf("stalled,%lld,%zu,%.0f\n", fp + tn, tu_s.size(), med(tu_s));
        std::printf("predictor_arrival,accuracy,%.3f,base_rate,%.3f,tp,%lld,fn,%lld,fp,%lld,tn,%lld\n",
                    acc, base, tp, fn, fp, tn);
        (void)ztp; (void)zfn; (void)zfp; (void)ztn;
        std::printf("group,median_Z\nflipped,%.3f\nstalled,%.3f\n", med(z_f), med(z_s));
        // The Z >= 1 normalization was a prediction and it fails (only 40 of
        // 282 flipped clusters reach it): the transition completes once the
        // readout crosses pi/2 and the cluster's own relaxation finishes the
        // turn, so the boundary need not deliver the full pi. The VARIABLE
        // separates well, so the threshold is calibrated on one half of the
        // seeds and scored on the other -- never tuned on the set it is
        // scored on.
        {
            const size_t half = z_f.size() / 2, halfs = z_s.size() / 2;
            std::vector<double> fit_f(z_f.begin(), z_f.begin() + half);
            std::vector<double> fit_s(z_s.begin(), z_s.begin() + halfs);
            std::vector<double> ev_f(z_f.begin() + half, z_f.end());
            std::vector<double> ev_s(z_s.begin() + halfs, z_s.end());
            double best_thr = 0.0, best_acc = -1.0;
            for (int i = 0; i <= 100; ++i) {
                const double thr = i * 0.01;
                long long ok = 0, tot = 0;
                for (double z : fit_f) { ok += z >= thr; ++tot; }
                for (double z : fit_s) { ok += z < thr; ++tot; }
                const double a = (double)ok / std::max(1LL, tot);
                if (a > best_acc) { best_acc = a; best_thr = thr; }
            }
            long long ok = 0, tot = 0, tp2 = 0, fn2 = 0, fp2 = 0, tn2 = 0;
            for (double z : ev_f) { if (z >= best_thr) { ++ok; ++tp2; } else ++fn2; ++tot; }
            for (double z : ev_s) { if (z <  best_thr) { ++ok; ++tn2; } else ++fp2; ++tot; }
            const double base_ev = (double)ev_f.size() / std::max<size_t>(1, (size_t)tot);
            std::printf("predictor_Z,threshold_fit,%.2f,fit_accuracy,%.3f,"
                        "heldout_accuracy,%.3f,heldout_base,%.3f,tp,%lld,fn,%lld,fp,%lld,tn,%lld\n",
                        best_thr, best_acc, (double)ok / std::max(1LL, tot), base_ev,
                        tp2, fn2, fp2, tn2);
        }
        return 0;
    }

    if (datapath) {
        // Does the mechanism survive the FULL integer datapath? q = 8, cosine
        // table precision swept down, acceptance as a 16-bit ROM, integer
        // accumulator. Reference: float clock at q=8 completed 19/25.
        std::printf("cbits,cascade_completed,of,accumulator_bits,table_bytes\n");
        Landscape LC = makeCascadeLandscape(13ull);
        const int mc = (int)LC.members.size();
        // Float reference under the SAME readout convention, so the integer
        // cell is compared against the thing it actually differs from.
        {
            int done = 0;
            for (int seed = 0; seed < seeds; ++seed) {
                std::vector<signed char> s;
                clockRun(LC, 8, 8192, 700ull + seed, 1.6, 0.005, s);
                bool all = true;
                for (int c = 0; c < mc; ++c) {
                    int total = 0;
                    for (int v : LC.members[c]) total += s[v];
                    all = all && total < 0;
                }
                if (all) ++done;
            }
            std::printf("float,%d,%d,,\n", done, seeds);
        }
        for (int cbits : {12, 8, 5, 4, 3, 2}) {
            int done = 0, abits = 0;
            for (int seed = 0; seed < seeds; ++seed) {
                std::vector<signed char> s;
                clockRunInt(LC, 8, 8192, 700ull + seed, 1.6, 0.005, cbits, s, &abits);
                bool all = true;
                for (int c = 0; c < mc; ++c) {
                    int total = 0;
                    for (int v : LC.members[c]) total += s[v];
                    all = all && total < 0;
                }
                if (all) ++done;
            }
            std::printf("%d,%d,%d,%d,%d\n", cbits, done, seeds, abits, 8 * 2);
        }
        return 0;
    }

    if (qscan) {
        // How many local states does the collective path need? Two dynamics:
        // snapped Langevin (continuous update, q-state register) and the pure
        // q-state clock Metropolis (single-node +-1 steps -- the digital
        // primitive). Plus the clock barrier law against its prediction.
        std::printf("q,langevin_cascade,clock_cascade,of,clock_escapes,clock_B,clock_B_pred\n");
        Landscape LC = makeCascadeLandscape(13ull);
        const int mc = (int)LC.members.size();
        Landscape LE = makeEscapePair(21ull);
        std::vector<signed char> gnd((size_t)LE.g.n), trap((size_t)LE.g.n, 1);
        for (int v = 0; v < LE.g.n; ++v) gnd[v] = v < 8 ? 1 : -1;
        const double e_ground = ising(LE.g, gnd);
        const double b2 = 30.0;   // measured Ising barrier at k=8 (exp 43)
        for (int q : {2, 3, 4, 5, 6, 8, 12, 16}) {
            int lang = 0;
            for (int seed = 0; seed < seeds; ++seed) {
                std::vector<signed char> s;
                relationalRun(LC, 8192, 500ull + seed, s, nullptr, q, nullptr);
                bool all = true;
                for (int c = 0; c < mc; ++c) {
                    int total = 0;
                    for (int v : LC.members[c]) total += s[v];
                    all = all && total < 0;
                }
                if (all) ++lang;
            }
            int clock_done = 0;
            for (int seed = 0; seed < seeds; ++seed) {
                std::vector<signed char> s;
                clockRun(LC, q, 8192, 700ull + seed, 1.6, 0.005, s);
                bool all = true;
                for (int c = 0; c < mc; ++c) {
                    int total = 0;
                    for (int v : LC.members[c]) total += s[v];
                    all = all && total < 0;
                }
                if (all) ++clock_done;
            }
            // clock escape barrier at fixed temperatures, best-of grid
            int best_esc = -1;
            double best_b = -1.0;
            for (double temp : {0.4, 0.6, 1.0, 1.6}) {
                int esc = 0;
                std::vector<double> bs;
                for (int seed = 0; seed < seeds; ++seed) {
                    std::vector<signed char> s;
                    std::vector<int> start((size_t)LE.g.n, 0);
                    double barrier = 0.0;
                    bool escaped = false;
                    Landscape& LEx = LE;
                    clockRun(LEx, q, 20000, 900ull + seed, temp, temp, s,
                             &start, &barrier, e_ground, &escaped);
                    if (escaped) { ++esc; bs.push_back(barrier); }
                }
                std::sort(bs.begin(), bs.end());
                const double medb = bs.empty() ? -1.0 : bs[bs.size() / 2];
                if (esc > best_esc || (esc == best_esc && medb >= 0 && medb < best_b)) {
                    best_esc = esc; best_b = medb;
                }
            }
            const double pred = b2 * (1.0 - std::cos(2.0 * M_PI / q)) / 2.0;
            std::printf("%d,%d,%d,%d,%d,%.1f,%.1f\n", q, lang, clock_done, seeds,
                        best_esc, best_b, pred);
        }
        return 0;
    }

    if (stall) {
        // Why do cascades stall? Conjecture 5.4: the dynamic budget
        // Y_eff = (1/k) int |tau_C| dt and the rigidity history R_C(t)
        // separate stalled from flipped clusters. Falsified if they do not.
        Landscape L = makeCascadeLandscape(13ull);
        const int m = (int)L.members.size();
        std::vector<double> yf, ys, rf, rs, wf, ws, cf, cs, pf, ps;
        int completed = 0;
        for (int seed = 0; seed < seeds; ++seed) {
            ClusterTrace tr;
            tr.init(m);
            std::vector<signed char> s;
            relationalRun(L, 8192, 500ull + seed, s, nullptr, 0, &tr);
            bool all = true;
            for (int c = 0; c < m; ++c) all = all && tr.flipped[c];
            if (all) ++completed;
            for (int c = 1; c < m; ++c) {           // cluster 0 is field-driven
                const double corr = tr.sum_tw[c] /
                    std::max(1e-12, std::sqrt(tr.sum_t2[c] * tr.sum_w2[c]));
                if (tr.flipped[c]) { yf.push_back(tr.y_eff[c]); rf.push_back(tr.r_min[c]);
                                     wf.push_back(tr.work[c]); cf.push_back(corr);
                                     pf.push_back(tr.peak_coh[c]); }
                else               { ys.push_back(tr.y_eff[c]); rs.push_back(tr.r_min[c]);
                                     ws.push_back(tr.work[c]); cs.push_back(corr);
                                     ps.push_back(tr.peak_coh[c]); }
            }
        }
        auto med = [](std::vector<double> v) {
            if (v.empty()) return -1.0;
            std::sort(v.begin(), v.end());
            return v[v.size() / 2];
        };
        std::printf("completed,%d,of,%d\n", completed, seeds);
        std::printf("group,count,median_Y_eff,median_R_min,median_directed_work,"
                    "median_tau_omega_corr,median_peak_window_coherence\n");
        std::printf("flipped,%zu,%.3f,%.3f,%.3f,%.3f,%.3f\n", yf.size(), med(yf), med(rf),
                    med(wf), med(cf), med(pf));
        std::printf("stalled,%zu,%.3f,%.3f,%.3f,%.3f,%.3f\n", ys.size(), med(ys), med(rs),
                    med(ws), med(cs), med(ps));
        return 0;
    }

    if (bits_mode) {
        // Precision collapse: state quantized to B bits of phase. Three
        // observables per B: cascade completion, discovery contrast
        // (R_clusters - R_random proxy: mean concentration of planted
        // clusters in the predict landscape at the shortest schedule),
        // and per-cluster resolution on the predict landscape.
        std::printf("bits,cascade_completed,of,predict_mean_correct,mean_R\n");
        for (int qb : {65536, 4096, 1024, 256, 64, 16}) {
            Landscape LC = makeCascadeLandscape(13ull);
            const int mc = (int)LC.members.size();
            int completed = 0;
            for (int seed = 0; seed < seeds; ++seed) {
                std::vector<signed char> s;
                relationalRun(LC, 8192, 500ull + seed, s, nullptr, qb, nullptr);
                bool all = true;
                for (int c = 0; c < mc; ++c) {
                    int total = 0;
                    for (int v : LC.members[c]) total += s[v];
                    all = all && total < 0;
                }
                if (all) ++completed;
            }
            Landscape LP = makePredictLandscape(11ull);
            const int mp = (int)LP.members.size();
            std::vector<Resolution> acc((size_t)mp);
            double mean_r = 0.0;
            long long r_count = 0;
            for (int seed = 0; seed < 10; ++seed) {
                ClusterTrace tr;
                tr.init(mp);
                std::vector<signed char> s;
                relationalRun(LP, 8192, 900ull + seed, s, nullptr, qb, &tr);
                scorePredict(LP, s, acc);
                for (int c = 0; c < mp; ++c) { mean_r += tr.r_mean[c]; ++r_count; }
            }
            double mean_correct = 0.0;
            for (int c = 0; c < mp; ++c) mean_correct += acc[c].correct / 10.0 / mp;
            std::printf("%d,%d,%d,%.3f,%.3f\n", qb, completed, seeds,
                        mean_correct, mean_r / std::max(1LL, r_count));
        }
        return 0;
    }

    if (predict) {
        // Per-cluster resolution vs the cluster's own invariants, three
        // schedules, plus the binary reference at its tuned schedule and
        // equal pass counts.
        for (int steps : {2048, 8192, 32768}) {
            Landscape L = makePredictLandscape(11ull);
            const int m = (int)L.members.size();
            std::vector<Resolution> rel((size_t)m), bin((size_t)m);
            for (int seed = 0; seed < seeds; ++seed) {
                std::vector<signed char> s;
                relationalRun(L, steps, 100ull + seed, s, nullptr);
                scorePredict(L, s, rel);
                binaryRun(L, steps, 100ull + seed, 1.6, 0.005, s);
                scorePredict(L, s, bin);
            }
            std::printf("steps=%d\ncluster,topology,k,lambda2,X,Y,"
                        "rel_correct,bin_correct\n", steps);
            for (int c = 0; c < m; ++c) {
                const int k = (int)L.members[c].size();
                const double X = L.lambda2[c];               // W_int = W_b = 1
                const double Y = steps * 0.1 * 4.0 / k;      // b_c = 4 boundary edges
                std::printf("%d,%s,%d,%.3f,%.3f,%.1f,%.2f,%.2f\n", c,
                            L.topo[c].c_str(), k, L.lambda2[c], X, Y,
                            rel[c].correct / seeds, bin[c].correct / seeds);
            }
        }
        return 0;
    }

    if (passcost) {
        // Rule 3 of MEASUREMENT_STANDARD: equal budget is equal MEASURED
        // wall clock, never equal iteration count. The --cascade mode compares
        // the two solvers at equal PASSES, and its own comment says so. This
        // mode measures what a pass actually costs on each side, which is the
        // number that says how badly that comparison was funded.
        Landscape L = makeCascadeLandscape(13ull);
        const int steps = 2048, reps = 8;
        std::vector<signed char> s1, s2;
        double sink = 0.0;
        auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; ++r) { relationalRun(L, steps, 500ull + r, s1, nullptr); sink += s1[0]; }
        auto t1 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; ++r) { binaryRun(L, steps, 500ull + r, 1.6, 0.005, s2); sink += s2[0]; }
        auto t2 = std::chrono::steady_clock::now();
        const double rel_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        const double bin_ms = std::chrono::duration<double, std::milli>(t2 - t1).count();
        std::printf("passcost,steps,%d,reps,%d,relational_ms,%.3f,binary_ms,%.3f,"
                    "rel_ns_per_pass,%.1f,bin_ns_per_pass,%.1f,ratio,%.2f%s\n",
                    steps, reps, rel_ms, bin_ms,
                    rel_ms * 1e6 / (reps * steps), bin_ms * 1e6 / (reps * steps),
                    rel_ms / bin_ms, sink < -1e18 ? " " : "");
        return 0;
    }

    if (cascade_fair) {
        // The --cascade comparison above funds the two solvers at equal PASSES
        // and says so in its own comment. A relational pass costs 11.4x a
        // binary pass on this instance (--passcost), so the relational side was
        // handed 11.4x the wall clock -- the unequal-budget error, in the
        // direction that flatters this project's own claim, for the fourth
        // time in this repository.
        //
        // This mode is the same question funded correctly: per-instance
        // calibration of both per-pass costs, binary given the pass count that
        // buys it the SAME measured wall clock, and an ensemble of instances
        // rather than the single hard-coded seed 13. Failures are rows.
        std::printf("instance,rel_ns_pass,bin_ns_pass,ratio,bin_passes,"
                    "rel_solved,bin_solved,of\n");
        int rel_tot = 0, bin_tot = 0, n_inst = 0;
        for (int inst = 0; inst < instances; ++inst) {
            Landscape L = makeCascadeLandscape(13ull + (unsigned long long)inst);
            const int m = (int)L.members.size();
            // calibrate on this instance, both solvers, same machine, same run
            std::vector<signed char> sc;
            double sink = 0.0;
            const int cal = 512, calreps = 4;
            auto t0 = std::chrono::steady_clock::now();
            for (int r = 0; r < calreps; ++r) { relationalRun(L, cal, 900ull + r, sc, nullptr); sink += sc[0]; }
            auto t1 = std::chrono::steady_clock::now();
            for (int r = 0; r < calreps; ++r) { binaryRun(L, cal, 900ull + r, 1.6, 0.005, sc); sink += sc[0]; }
            auto t2 = std::chrono::steady_clock::now();
            const double rel_ns = std::chrono::duration<double, std::nano>(t1 - t0).count() / (calreps * cal);
            const double bin_ns = std::chrono::duration<double, std::nano>(t2 - t1).count() / (calreps * cal);
            const int bin_passes = (int)std::llround(8192.0 * rel_ns / bin_ns);

            auto all_down = [&](const std::vector<signed char>& s) {
                for (int c = 0; c < m; ++c) {
                    int total = 0;
                    for (int v : L.members[c]) total += s[v];
                    if (total >= 0) return false;
                }
                return true;
            };
            int rel_ok = 0, bin_ok = 0;
            for (int seed = 0; seed < seeds; ++seed) {
                std::vector<signed char> s;
                relationalRun(L, 8192, 500ull + seed, s, nullptr);
                if (all_down(s)) ++rel_ok;
            }
            for (int seed = 0; seed < seeds; ++seed) {
                std::vector<signed char> s;
                binaryRun(L, bin_passes, 500ull + seed, 1.6, 0.005, s);
                if (all_down(s)) ++bin_ok;
            }
            std::printf("%d,%.1f,%.1f,%.2f,%d,%d,%d,%d\n", inst, rel_ns, bin_ns,
                        rel_ns / bin_ns, bin_passes, rel_ok, bin_ok, seeds);
            std::fflush(stdout);
            rel_tot += rel_ok; bin_tot += bin_ok; ++n_inst;
            if (sink < -1e18) std::printf(" ");
        }
        std::printf("TOTAL,instances,%d,seeds_each,%d,relational,%d,binary,%d,of,%d\n",
                    n_inst, seeds, rel_tot, bin_tot, n_inst * seeds);
        return 0;
    }

    if (cascade) {
        Landscape L = makeCascadeLandscape(13ull);
        const int m = (int)L.members.size();
        // relational: flip-time front
        std::vector<std::vector<double>> times((size_t)m);
        int completed = 0;
        for (int seed = 0; seed < seeds; ++seed) {
            std::vector<signed char> s;
            std::vector<std::vector<int>> flips;
            relationalRun(L, 8192, 500ull + seed, s, &flips);
            bool all_down = true;
            for (int c = 0; c < m; ++c) {
                int total = 0;
                for (int v : L.members[c]) total += s[v];
                all_down = all_down && total < 0;
            }
            if (all_down) {
                ++completed;
                for (int c = 0; c < m; ++c)
                    if (!flips[c].empty()) times[c].push_back((double)flips[c].back());
            }
        }
        // binary reference: fixed moderate temperature from the SAME planted
        // start is impossible here (binaryRun starts random); instead report
        // how often binary's tuned anneal ends all-down at equal passes.
        int bin_completed = 0;
        for (int seed = 0; seed < seeds; ++seed) {
            std::vector<signed char> s;
            binaryRun(L, 8192, 500ull + seed, 1.6, 0.005, s);
            bool all_down = true;
            for (int c = 0; c < m; ++c) {
                int total = 0;
                for (int v : L.members[c]) total += s[v];
                all_down = all_down && total < 0;
            }
            if (all_down) ++bin_completed;
        }
        std::printf("relational_completed,%d,of,%d\n", completed, seeds);
        std::printf("binary_completed,%d,of,%d\n", bin_completed, seeds);
        std::printf("cluster,median_last_flip_step\n");
        for (int c = 0; c < m; ++c) {
            std::vector<double> t = times[c];
            std::sort(t.begin(), t.end());
            std::printf("%d,%.0f\n", c, t.empty() ? -1.0 : t[t.size() / 2]);
        }
        return 0;
    }

    std::printf("modes: --self-check --predict --cascade\n");
    return 0;
}
