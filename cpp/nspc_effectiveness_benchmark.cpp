#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using Clock = std::chrono::steady_clock;

struct Edge {
    int u;
    int v;
    double w; // energy contribution w when states are equal; may be negative
};

struct Model {
    int n = 0;
    int q = 0;
    std::vector<Edge> edges;
    std::vector<double> unary; // n*q
    std::vector<std::vector<std::pair<int, double>>> adj;
};

struct SolveResult {
    std::vector<int> states;
    double energy = std::numeric_limits<double>::infinity();
    double seconds = 0.0;
    std::uint64_t iterations = 0;
};

static double energy(const Model& m, const std::vector<int>& s) {
    double e = 0.0;
    for (int i = 0; i < m.n; ++i) e += m.unary[static_cast<std::size_t>(i) * m.q + s[i]];
    for (const auto& edge : m.edges) if (s[edge.u] == s[edge.v]) e += edge.w;
    return e;
}

static void build_adj(Model& m) {
    m.adj.assign(m.n, {});
    for (const auto& edge : m.edges) {
        m.adj[edge.u].push_back({edge.v, edge.w});
        m.adj[edge.v].push_back({edge.u, edge.w});
    }
}

static std::vector<int> polish_1opt(const Model& m, std::vector<int> s, int max_sweeps, std::mt19937_64& rng) {
    std::vector<int> order(m.n);
    std::iota(order.begin(), order.end(), 0);
    std::vector<double> local(m.q);
    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        std::shuffle(order.begin(), order.end(), rng);
        bool changed = false;
        for (int node : order) {
            for (int a = 0; a < m.q; ++a) local[a] = m.unary[static_cast<std::size_t>(node) * m.q + a];
            for (const auto& [other, w] : m.adj[node]) local[s[other]] += w;
            double best = local[s[node]];
            int best_state = s[node];
            for (int a = 0; a < m.q; ++a) {
                if (local[a] < best - 1e-12) {
                    best = local[a];
                    best_state = a;
                }
            }
            if (best_state != s[node]) {
                s[node] = best_state;
                changed = true;
            }
        }
        if (!changed) break;
    }
    return s;
}

static SolveResult solve_projection(const Model& m, double budget_seconds, std::uint64_t seed) {
    const auto start = Clock::now();
    const auto deadline = start + std::chrono::duration<double>(budget_seconds);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(1e-5, 1.0);
    std::normal_distribution<double> normal(0.0, 1.0);

    const std::size_t count = static_cast<std::size_t>(m.n) * m.q;
    std::vector<double> beliefs(count), preferred(count), local(count);
    std::vector<int> states(m.n), best_states(m.n);
    double best_energy = std::numeric_limits<double>::infinity();
    std::uint64_t rounds = 0;
    int restart = 0;

    auto init = [&]() {
        for (int i = 0; i < m.n; ++i) {
            double sum = 0.0;
            for (int a = 0; a < m.q; ++a) {
                double v = uni(rng);
                beliefs[static_cast<std::size_t>(i) * m.q + a] = v;
                sum += v;
            }
            for (int a = 0; a < m.q; ++a) beliefs[static_cast<std::size_t>(i) * m.q + a] /= sum;
        }
    };
    init();

    constexpr int schedule_rounds = 180;
    constexpr double damping = 0.42;
    constexpr double start_temp = 2.5;
    constexpr double end_temp = 0.025;

    while (Clock::now() < deadline) {
        int phase = static_cast<int>(rounds % schedule_rounds);
        double f = static_cast<double>(phase) / (schedule_rounds - 1);
        double temp = start_temp * std::pow(end_temp / start_temp, f);
        std::copy(m.unary.begin(), m.unary.end(), local.begin());

        for (const auto& edge : m.edges) {
            const double* bu = beliefs.data() + static_cast<std::size_t>(edge.u) * m.q;
            const double* bv = beliefs.data() + static_cast<std::size_t>(edge.v) * m.q;
            double* lu = local.data() + static_cast<std::size_t>(edge.u) * m.q;
            double* lv = local.data() + static_cast<std::size_t>(edge.v) * m.q;
            for (int a = 0; a < m.q; ++a) {
                lu[a] += edge.w * bv[a];
                lv[a] += edge.w * bu[a];
            }
        }

        const double noise_scale = 0.04 * (1.0 - f);
        for (int i = 0; i < m.n; ++i) {
            const double* erow = local.data() + static_cast<std::size_t>(i) * m.q;
            double* prow = preferred.data() + static_cast<std::size_t>(i) * m.q;
            double max_logit = -std::numeric_limits<double>::infinity();
            for (int a = 0; a < m.q; ++a) {
                prow[a] = -erow[a] / temp + noise_scale * normal(rng);
                max_logit = std::max(max_logit, prow[a]);
            }
            double sum = 0.0;
            for (int a = 0; a < m.q; ++a) {
                prow[a] = std::exp(prow[a] - max_logit);
                sum += prow[a];
            }
            for (int a = 0; a < m.q; ++a) prow[a] /= sum;
        }

        for (std::size_t k = 0; k < count; ++k) beliefs[k] = (1.0 - damping) * beliefs[k] + damping * preferred[k];
        for (int i = 0; i < m.n; ++i) {
            const double* row = beliefs.data() + static_cast<std::size_t>(i) * m.q;
            states[i] = static_cast<int>(std::max_element(row, row + m.q) - row);
        }

        // Projection is used as a global soft initializer; a short exact local
        // polish translates it into the discrete objective.
        if (phase == schedule_rounds - 1 || phase == 89) {
            auto polished = polish_1opt(m, states, 3, rng);
            double e = energy(m, polished);
            if (e < best_energy) {
                best_energy = e;
                best_states = std::move(polished);
            }
        }

        ++rounds;
        if (phase == schedule_rounds - 1) {
            ++restart;
            init();
        }
    }

    if (!std::isfinite(best_energy)) {
        for (int i = 0; i < m.n; ++i) {
            const double* row = beliefs.data() + static_cast<std::size_t>(i) * m.q;
            states[i] = static_cast<int>(std::max_element(row, row + m.q) - row);
        }
        best_states = polish_1opt(m, states, 10, rng);
        best_energy = energy(m, best_states);
    }

    return {best_states, best_energy, std::chrono::duration<double>(Clock::now() - start).count(), rounds};
}

static SolveResult solve_multistart_1opt(const Model& m, double budget_seconds, std::uint64_t seed) {
    const auto start = Clock::now();
    const auto deadline = start + std::chrono::duration<double>(budget_seconds);
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> state_dist(0, m.q - 1);
    std::vector<int> best_states(m.n), states(m.n), order(m.n);
    std::vector<double> local(m.q);
    std::iota(order.begin(), order.end(), 0);
    double best_energy = std::numeric_limits<double>::infinity();
    std::uint64_t sweeps = 0;

    while (Clock::now() < deadline) {
        for (int& x : states) x = state_dist(rng);
        for (int sweep = 0; sweep < 100 && Clock::now() < deadline; ++sweep) {
            std::shuffle(order.begin(), order.end(), rng);
            bool changed = false;
            for (int node : order) {
                for (int a = 0; a < m.q; ++a) local[a] = m.unary[static_cast<std::size_t>(node) * m.q + a];
                for (const auto& [other, w] : m.adj[node]) local[states[other]] += w;
                double best = *std::min_element(local.begin(), local.end());
                std::array<int, 64> ties{};
                int tie_count = 0;
                for (int a = 0; a < m.q; ++a) if (std::abs(local[a] - best) <= 1e-12) ties[tie_count++] = a;
                int selected = ties[static_cast<std::size_t>(rng() % tie_count)];
                if (selected != states[node]) {
                    states[node] = selected;
                    changed = true;
                }
            }
            ++sweeps;
            double e = energy(m, states);
            if (e < best_energy) {
                best_energy = e;
                best_states = states;
            }
            if (!changed) break;
        }
    }
    return {best_states, best_energy, std::chrono::duration<double>(Clock::now() - start).count(), sweeps};
}


static SolveResult solve_loopy_bp(const Model& m, double budget_seconds, std::uint64_t seed) {
    const auto start = Clock::now();
    const auto deadline = start + std::chrono::duration<double>(budget_seconds);
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.9, 1.1);
    const int E = static_cast<int>(m.edges.size());
    const std::size_t msg_count = static_cast<std::size_t>(E) * m.q;
    std::vector<double> uv(msg_count), vu(msg_count), new_uv(msg_count), new_vu(msg_count);
    std::vector<double> log_belief(static_cast<std::size_t>(m.n) * m.q);
    std::vector<double> belief(static_cast<std::size_t>(m.n) * m.q);
    std::vector<int> states(m.n), best_states(m.n);
    double best_energy = std::numeric_limits<double>::infinity();
    std::uint64_t iterations = 0;

    auto init = [&]() {
        for (int e = 0; e < E; ++e) {
            double su = 0.0, sv = 0.0;
            for (int a = 0; a < m.q; ++a) {
                uv[static_cast<std::size_t>(e) * m.q + a] = uni(rng); su += uv[static_cast<std::size_t>(e) * m.q + a];
                vu[static_cast<std::size_t>(e) * m.q + a] = uni(rng); sv += vu[static_cast<std::size_t>(e) * m.q + a];
            }
            for (int a = 0; a < m.q; ++a) {
                uv[static_cast<std::size_t>(e) * m.q + a] /= su;
                vu[static_cast<std::size_t>(e) * m.q + a] /= sv;
            }
        }
    };
    init();
    constexpr int schedule = 120;
    constexpr double damping = 0.45;

    while (Clock::now() < deadline) {
        int phase = static_cast<int>(iterations % schedule);
        double f = static_cast<double>(phase) / (schedule - 1);
        double temp = 2.0 * std::pow(0.08 / 2.0, f);

        for (int i = 0; i < m.n; ++i) for (int a = 0; a < m.q; ++a) {
            log_belief[static_cast<std::size_t>(i) * m.q + a] = -m.unary[static_cast<std::size_t>(i) * m.q + a] / temp;
        }
        for (int e = 0; e < E; ++e) {
            int u = m.edges[e].u, v = m.edges[e].v;
            for (int a = 0; a < m.q; ++a) {
                log_belief[static_cast<std::size_t>(u) * m.q + a] += std::log(std::max(vu[static_cast<std::size_t>(e) * m.q + a], 1e-300));
                log_belief[static_cast<std::size_t>(v) * m.q + a] += std::log(std::max(uv[static_cast<std::size_t>(e) * m.q + a], 1e-300));
            }
        }
        for (int i = 0; i < m.n; ++i) {
            double mx = -std::numeric_limits<double>::infinity();
            for (int a = 0; a < m.q; ++a) mx = std::max(mx, log_belief[static_cast<std::size_t>(i) * m.q + a]);
            double sum = 0.0;
            for (int a = 0; a < m.q; ++a) { belief[static_cast<std::size_t>(i) * m.q + a] = std::exp(log_belief[static_cast<std::size_t>(i) * m.q + a] - mx); sum += belief[static_cast<std::size_t>(i) * m.q + a]; }
            for (int a = 0; a < m.q; ++a) belief[static_cast<std::size_t>(i) * m.q + a] /= sum;
        }

        for (int e = 0; e < E; ++e) {
            const int u = m.edges[e].u, v = m.edges[e].v;
            const double factor_same = std::exp(std::clamp(-m.edges[e].w / temp, -30.0, 30.0));
            double sum_u = 0.0, sum_v = 0.0;
            for (int a = 0; a < m.q; ++a) {
                double cu = belief[static_cast<std::size_t>(u) * m.q + a] / std::max(vu[static_cast<std::size_t>(e) * m.q + a], 1e-300);
                double cv = belief[static_cast<std::size_t>(v) * m.q + a] / std::max(uv[static_cast<std::size_t>(e) * m.q + a], 1e-300);
                new_uv[static_cast<std::size_t>(e) * m.q + a] = cu;
                new_vu[static_cast<std::size_t>(e) * m.q + a] = cv;
                sum_u += cu; sum_v += cv;
            }
            double out_sum_uv = 0.0, out_sum_vu = 0.0;
            for (int b = 0; b < m.q; ++b) {
                double mu = sum_u + (factor_same - 1.0) * new_uv[static_cast<std::size_t>(e) * m.q + b];
                double mv = sum_v + (factor_same - 1.0) * new_vu[static_cast<std::size_t>(e) * m.q + b];
                new_uv[static_cast<std::size_t>(e) * m.q + b] = std::max(mu, 1e-300);
                new_vu[static_cast<std::size_t>(e) * m.q + b] = std::max(mv, 1e-300);
                out_sum_uv += new_uv[static_cast<std::size_t>(e) * m.q + b];
                out_sum_vu += new_vu[static_cast<std::size_t>(e) * m.q + b];
            }
            for (int b = 0; b < m.q; ++b) {
                double target_uv = new_uv[static_cast<std::size_t>(e) * m.q + b] / out_sum_uv;
                double target_vu = new_vu[static_cast<std::size_t>(e) * m.q + b] / out_sum_vu;
                new_uv[static_cast<std::size_t>(e) * m.q + b] = (1.0 - damping) * uv[static_cast<std::size_t>(e) * m.q + b] + damping * target_uv;
                new_vu[static_cast<std::size_t>(e) * m.q + b] = (1.0 - damping) * vu[static_cast<std::size_t>(e) * m.q + b] + damping * target_vu;
            }
        }
        uv.swap(new_uv); vu.swap(new_vu);

        for (int i = 0; i < m.n; ++i) {
            const double* row = belief.data() + static_cast<std::size_t>(i) * m.q;
            states[i] = static_cast<int>(std::max_element(row, row + m.q) - row);
        }
        if (phase == schedule - 1 || phase == 59) {
            auto polished = polish_1opt(m, states, 3, rng);
            double e = energy(m, polished);
            if (e < best_energy) { best_energy = e; best_states = std::move(polished); }
        }
        ++iterations;
        if (phase == schedule - 1) init();
    }
    if (!std::isfinite(best_energy)) {
        auto polished = polish_1opt(m, states, 10, rng);
        best_energy = energy(m, polished); best_states = std::move(polished);
    }
    return {best_states, best_energy, std::chrono::duration<double>(Clock::now() - start).count(), iterations};
}

static SolveResult solve_dsatur_reference(const Model& m) {
    const auto start = Clock::now();
    std::vector<int> color(m.n, -1), degree(m.n), saturation(m.n, 0);
    std::vector<std::vector<char>> seen(m.n, std::vector<char>(m.q, 0));
    for (int i = 0; i < m.n; ++i) degree[i] = static_cast<int>(m.adj[i].size());
    for (int step = 0; step < m.n; ++step) {
        int node = -1;
        for (int i = 0; i < m.n; ++i) if (color[i] < 0) {
            if (node < 0 || saturation[i] > saturation[node] || (saturation[i] == saturation[node] && degree[i] > degree[node])) node = i;
        }
        std::vector<double> conflicts(m.q, 0.0);
        for (const auto& [other, w] : m.adj[node]) if (color[other] >= 0) conflicts[color[other]] += w;
        int selected = static_cast<int>(std::min_element(conflicts.begin(), conflicts.end()) - conflicts.begin());
        color[node] = selected;
        for (const auto& [other, w] : m.adj[node]) if (color[other] < 0 && !seen[other][selected]) { seen[other][selected] = 1; ++saturation[other]; }
    }
    return {color, energy(m, color), std::chrono::duration<double>(Clock::now() - start).count(), static_cast<std::uint64_t>(m.n)};
}

static Model make_planted_coloring(int n, int q, double avg_degree, std::uint64_t seed, std::vector<int>& planted) {
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> sd(0, q - 1);
    planted.resize(n);
    for (int& x : planted) x = sd(rng);
    for (int a = 0; a < q && a < n; ++a) planted[a] = a;

    Model m;
    m.n = n; m.q = q; m.unary.assign(static_cast<std::size_t>(n) * q, 0.0);
    const double p = avg_degree / std::max(1.0, static_cast<double>(n));
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (planted[i] != planted[j] && u(rng) < p) m.edges.push_back({i, j, 1.0});
        }
    }
    build_adj(m);
    return m;
}

static Model make_weighted_maxqcut(int n, int q, double avg_degree, std::uint64_t seed, double& total_weight) {
    std::mt19937_64 rng(seed);
    Model m;
    m.n = n; m.q = q; m.unary.assign(static_cast<std::size_t>(n) * q, 0.0);
    const double p = avg_degree / std::max(1.0, static_cast<double>(n));
    std::uniform_real_distribution<double> u(0.0, 1.0), wd(0.2, 2.0);
    total_weight = 0.0;
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) {
        if (u(rng) < p) {
            double w = wd(rng);
            m.edges.push_back({i, j, w});
            total_weight += w;
        }
    }
    build_adj(m);
    return m;
}

static Model make_denoising(int side, int q, double noise_rate, std::uint64_t seed, std::vector<int>& truth, std::vector<int>& observed) {
    std::mt19937_64 rng(seed);
    int n = side * side;
    truth.resize(n);
    observed.resize(n);
    // Eight smooth horizontal/vertical mixed regions.
    for (int r = 0; r < side; ++r) for (int c = 0; c < side; ++c) {
        int label = ((r * 4 / side) * 2 + (c * 2 / side)) % q;
        truth[r * side + c] = label;
    }
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::uniform_int_distribution<int> sd(0, q - 1);
    for (int i = 0; i < n; ++i) observed[i] = (u(rng) < noise_rate) ? sd(rng) : truth[i];

    Model m;
    m.n = n; m.q = q; m.unary.resize(static_cast<std::size_t>(n) * q);
    constexpr double data_penalty = 1.6;
    for (int i = 0; i < n; ++i) for (int a = 0; a < q; ++a) {
        m.unary[static_cast<std::size_t>(i) * q + a] = (a == observed[i]) ? 0.0 : data_penalty;
    }
    constexpr double same_reward = -1.0;
    for (int r = 0; r < side; ++r) for (int c = 0; c < side; ++c) {
        int i = r * side + c;
        if (c + 1 < side) m.edges.push_back({i, i + 1, same_reward});
        if (r + 1 < side) m.edges.push_back({i, i + side, same_reward});
    }
    build_adj(m);
    return m;
}

static Model make_pattern_completion(int n, int q, double avg_degree, double anchor_fraction, std::uint64_t seed, std::vector<int>& truth) {
    std::mt19937_64 rng(seed);
    truth.resize(n);
    for (int i = 0; i < n; ++i) truth[i] = (i * q) / n;
    std::shuffle(truth.begin(), truth.end(), rng); // communities are non-spatial

    Model m;
    m.n = n; m.q = q; m.unary.assign(static_cast<std::size_t>(n) * q, 0.0);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    for (int i = 0; i < n; ++i) if (u(rng) < anchor_fraction) {
        for (int a = 0; a < q; ++a) m.unary[static_cast<std::size_t>(i) * q + a] = (a == truth[i]) ? -8.0 : 0.0;
    }
    // Mostly same-class ferromagnetic edges plus weaker cross-class repulsion.
    const int target_edges = static_cast<int>(n * avg_degree / 2.0);
    std::uniform_int_distribution<int> nd(0, n - 1);
    while (static_cast<int>(m.edges.size()) < target_edges) {
        int i = nd(rng), j = nd(rng);
        if (i == j) continue;
        if (i > j) std::swap(i, j);
        double w = (truth[i] == truth[j]) ? -1.4 : 0.25;
        m.edges.push_back({i, j, w});
    }
    build_adj(m);
    return m;
}

static std::vector<int> hungarian(const std::vector<double>& cost, int n) {
    std::vector<double> u(n + 1), v(n + 1);
    std::vector<int> p(n + 1), way(n + 1);
    for (int i = 1; i <= n; ++i) {
        p[0] = i;
        int j0 = 0;
        std::vector<double> minv(n + 1, std::numeric_limits<double>::infinity());
        std::vector<char> used(n + 1, false);
        do {
            used[j0] = true;
            int i0 = p[j0], j1 = 0;
            double delta = std::numeric_limits<double>::infinity();
            for (int j = 1; j <= n; ++j) if (!used[j]) {
                double cur = cost[static_cast<std::size_t>(i0 - 1) * n + (j - 1)] - u[i0] - v[j];
                if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                if (minv[j] < delta) { delta = minv[j]; j1 = j; }
            }
            for (int j = 0; j <= n; ++j) {
                if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
                else minv[j] -= delta;
            }
            j0 = j1;
        } while (p[j0] != 0);
        do {
            int j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0 != 0);
    }
    std::vector<int> assignment(n);
    for (int j = 1; j <= n; ++j) assignment[p[j] - 1] = j - 1;
    return assignment;
}

static Model make_assignment8(std::uint64_t seed, std::vector<double>& costs) {
    constexpr int n = 8;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> d(0.0, 100.0);
    costs.resize(n * n);
    for (double& x : costs) x = d(rng);
    Model m;
    m.n = n; m.q = n; m.unary = costs;
    constexpr double collision_penalty = 1000.0;
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) m.edges.push_back({i, j, collision_penalty});
    build_adj(m);
    return m;
}

static int conflicts(const Model& m, const std::vector<int>& s) {
    int c = 0; for (const auto& e : m.edges) c += (s[e.u] == s[e.v]); return c;
}
static double accuracy(const std::vector<int>& a, const std::vector<int>& b) {
    int ok = 0; for (std::size_t i = 0; i < a.size(); ++i) ok += (a[i] == b[i]); return static_cast<double>(ok) / a.size();
}
static bool all_unique(const std::vector<int>& s) {
    std::vector<int> t = s; std::sort(t.begin(), t.end()); return std::adjacent_find(t.begin(), t.end()) == t.end();
}

static void csv_quote(std::ostream& out, const std::string& value) {
    out << '"'; for (char c : value) { if (c == '"') out << '"'; out << c; } out << '"';
}

int main(int argc, char** argv) {
    std::string output = argc > 1 ? argv[1] : "results/data/effectiveness_native.csv";
    std::ofstream csv(output);
    if (!csv) { std::cerr << "Cannot open " << output << "\n"; return 1; }
    csv << "task,trial,q,size,budget_ms,solver,energy,quality,quality_name,seconds,iterations,valid,reference_quality\n";
    csv << std::setprecision(12);

    const std::array<double, 3> budgets_ms{2.0, 10.0, 50.0};
    constexpr int trials = 3;

    auto write = [&](const std::string& task, int trial, int q, int size, double budget_ms,
                     const std::string& solver, const SolveResult& r, double quality,
                     const std::string& quality_name, bool valid, double reference_quality) {
        csv_quote(csv, task); csv << ',' << trial << ',' << q << ',' << size << ',' << budget_ms << ',';
        csv_quote(csv, solver); csv << ',' << r.energy << ',' << quality << ',';
        csv_quote(csv, quality_name); csv << ',' << r.seconds << ',' << r.iterations << ',' << (valid ? 1 : 0) << ',' << reference_quality << '\n';
    };

    for (int trial = 0; trial < trials; ++trial) {
        std::vector<int> planted;
        Model coloring = make_planted_coloring(512, 8, 30.0, 1000 + trial, planted);
        auto ds = solve_dsatur_reference(coloring);
        write("8-coloring", trial, 8, coloring.n, 0.0, "DSATUR-reference", ds, conflicts(coloring, ds.states), "conflicts", conflicts(coloring, ds.states) == 0, 0.0);
        for (double budget : budgets_ms) {
            auto p = solve_projection(coloring, budget / 1000.0, 2000 + trial);
            auto l = solve_multistart_1opt(coloring, budget / 1000.0, 3000 + trial);
            auto b = solve_loopy_bp(coloring, budget / 1000.0, 3500 + trial);
            write("8-coloring", trial, 8, coloring.n, budget, "projection+polish", p, conflicts(coloring, p.states), "conflicts", conflicts(coloring, p.states) == 0, 0.0);
            write("8-coloring", trial, 8, coloring.n, budget, "native-multistart-1opt", l, conflicts(coloring, l.states), "conflicts", conflicts(coloring, l.states) == 0, 0.0);
            write("8-coloring", trial, 8, coloring.n, budget, "loopy-BP+polish", b, conflicts(coloring, b.states), "conflicts", conflicts(coloring, b.states) == 0, 0.0);
        }

        double total_weight = 0.0;
        Model maxcut = make_weighted_maxqcut(1024, 8, 20.0, 4000 + trial, total_weight);
        for (double budget : budgets_ms) {
            auto p = solve_projection(maxcut, budget / 1000.0, 5000 + trial);
            auto l = solve_multistart_1opt(maxcut, budget / 1000.0, 6000 + trial);
            auto b = solve_loopy_bp(maxcut, budget / 1000.0, 6500 + trial);
            write("weighted-Max-8-Cut", trial, 8, maxcut.n, budget, "projection+polish", p, total_weight - p.energy, "cut_weight", true, total_weight);
            write("weighted-Max-8-Cut", trial, 8, maxcut.n, budget, "native-multistart-1opt", l, total_weight - l.energy, "cut_weight", true, total_weight);
            write("weighted-Max-8-Cut", trial, 8, maxcut.n, budget, "loopy-BP+polish", b, total_weight - b.energy, "cut_weight", true, total_weight);
        }

        std::vector<int> truth, observed;
        Model denoise = make_denoising(96, 8, 0.30, 7000 + trial, truth, observed);
        double observed_accuracy = accuracy(observed, truth);
        for (double budget : budgets_ms) {
            auto p = solve_projection(denoise, budget / 1000.0, 8000 + trial);
            auto l = solve_multistart_1opt(denoise, budget / 1000.0, 9000 + trial);
            auto b = solve_loopy_bp(denoise, budget / 1000.0, 9500 + trial);
            write("8-label-denoising", trial, 8, denoise.n, budget, "projection+polish", p, accuracy(p.states, truth), "label_accuracy", true, observed_accuracy);
            write("8-label-denoising", trial, 8, denoise.n, budget, "native-ICM", l, accuracy(l.states, truth), "label_accuracy", true, observed_accuracy);
            write("8-label-denoising", trial, 8, denoise.n, budget, "loopy-BP+polish", b, accuracy(b.states, truth), "label_accuracy", true, observed_accuracy);
        }

        std::vector<int> pattern_truth;
        Model completion = make_pattern_completion(4096, 8, 10.0, 0.20, 10000 + trial, pattern_truth);
        for (double budget : budgets_ms) {
            auto p = solve_projection(completion, budget / 1000.0, 11000 + trial);
            auto l = solve_multistart_1opt(completion, budget / 1000.0, 12000 + trial);
            auto b = solve_loopy_bp(completion, budget / 1000.0, 12500 + trial);
            write("8-state-pattern-completion", trial, 8, completion.n, budget, "projection+polish", p, accuracy(p.states, pattern_truth), "label_accuracy", true, 0.20);
            write("8-state-pattern-completion", trial, 8, completion.n, budget, "native-ICM", l, accuracy(l.states, pattern_truth), "label_accuracy", true, 0.20);
            write("8-state-pattern-completion", trial, 8, completion.n, budget, "loopy-BP+polish", b, accuracy(b.states, pattern_truth), "label_accuracy", true, 0.20);
        }

        std::vector<double> costs;
        Model assignment = make_assignment8(13000 + trial, costs);
        auto h_start = Clock::now();
        auto h_states = hungarian(costs, 8);
        double h_seconds = std::chrono::duration<double>(Clock::now() - h_start).count();
        double h_cost = 0.0; for (int i = 0; i < 8; ++i) h_cost += costs[static_cast<std::size_t>(i) * 8 + h_states[i]];
        SolveResult h{h_states, energy(assignment, h_states), h_seconds, 1};
        write("8x8-assignment", trial, 8, 8, 0.0, "Hungarian-exact", h, h_cost, "assignment_cost", true, h_cost);
        for (double budget : budgets_ms) {
            auto p = solve_projection(assignment, budget / 1000.0, 14000 + trial);
            auto l = solve_multistart_1opt(assignment, budget / 1000.0, 15000 + trial);
            auto b = solve_loopy_bp(assignment, budget / 1000.0, 15500 + trial);
            double pcost = 0.0, lcost = 0.0;
            for (int i = 0; i < 8; ++i) { pcost += costs[static_cast<std::size_t>(i) * 8 + p.states[i]]; lcost += costs[static_cast<std::size_t>(i) * 8 + l.states[i]]; }
            write("8x8-assignment", trial, 8, 8, budget, "projection+polish", p, pcost, "assignment_cost", all_unique(p.states), h_cost);
            write("8x8-assignment", trial, 8, 8, budget, "native-multistart-1opt", l, lcost, "assignment_cost", all_unique(l.states), h_cost);
            double bcost = 0.0; for (int i = 0; i < 8; ++i) bcost += costs[static_cast<std::size_t>(i) * 8 + b.states[i]];
            write("8x8-assignment", trial, 8, 8, budget, "loopy-BP+polish", b, bcost, "assignment_cost", all_unique(b.states), h_cost);
        }
    }
    std::cout << output << "\n";
    return 0;
}
