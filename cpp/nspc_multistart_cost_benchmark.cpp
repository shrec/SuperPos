#define main nspc_quality_cost_noise_embedded_main
#include "nspc_quality_cost_noise_benchmark.cpp"
#undef main

static SolveResult solve_icm_multistart(
    const Instance& instance,
    int restarts,
    int max_sweeps,
    std::uint64_t seed
) {
    const Model& m = instance.model;
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> state_dist(0, m.q - 1);
    std::vector<int> best_states(m.n), states(m.n), order(m.n);
    std::iota(order.begin(), order.end(), 0);
    std::array<double, 8> local{};
    CostCounters counters;
    double best_observed = std::numeric_limits<double>::infinity();
    int completed_sweeps = 0;

    const auto start = Clock::now();
    const std::uint64_t cycle_start = read_tsc();
    for (int restart = 0; restart < restarts; ++restart) {
        for (int& state : states) state = state_dist(rng);
        for (int sweep = 0; sweep < max_sweeps; ++sweep) {
            std::shuffle(order.begin(), order.end(), rng);
            bool changed = false;
            for (int node : order) {
                for (int a = 0; a < m.q; ++a) local[a] = m.observed_unary[static_cast<std::size_t>(node) * m.q + a];
                for (const auto& [other, w] : m.observed_adj[node]) {
                    local[states[other]] += w;
                    ++counters.neighbor_visits;
                }
                double best = *std::min_element(local.begin(), local.begin() + m.q);
                std::array<int, 8> ties{};
                int tie_count = 0;
                for (int a = 0; a < m.q; ++a) {
                    ++counters.polish_state_evals;
                    if (std::abs(local[a] - best) <= 1e-12) ties[tie_count++] = a;
                }
                const int selected = ties[static_cast<std::size_t>(rng() % static_cast<std::uint64_t>(tie_count))];
                if (selected != states[node]) { states[node] = selected; changed = true; }
            }
            ++completed_sweeps;
            if (!changed) break;
        }
        const double observed = model_energy(m, states, false);
        if (observed < best_observed) { best_observed = observed; best_states = states; }
    }
    const std::uint64_t cycle_end = read_tsc();
    const auto end = Clock::now();

    SolveResult result;
    result.states = std::move(best_states);
    result.observed_energy = best_observed;
    result.clean_energy = model_energy(m, result.states, true);
    result.quality = clean_quality(instance, result.states);
    result.wall_ns = std::chrono::duration_cast<Ns>(end - start).count();
    result.tsc_cycles = cycle_end >= cycle_start ? cycle_end - cycle_start : 0;
    result.rounds_or_sweeps = completed_sweeps;
    result.cost = counters;
    result.memory_bytes = result.states.size() * sizeof(int) * 3 + order.size() * sizeof(int) + m.edges.size() * sizeof(Edge);
    result.cost.estimated_bytes = counters.neighbor_visits * 16ULL + counters.polish_state_evals * 8ULL;
    return result;
}

static SolveResult solve_bp_fixed(
    const Instance& instance,
    int iterations_requested,
    std::uint64_t seed
) {
    const Model& m = instance.model;
    const int edge_count = static_cast<int>(m.edges.size());
    const std::size_t message_count = static_cast<std::size_t>(edge_count) * m.q;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> jitter(0.99, 1.01);
    std::vector<double> uv(message_count), vu(message_count), next_uv(message_count), next_vu(message_count);
    std::vector<double> log_belief(static_cast<std::size_t>(m.n) * m.q), belief(static_cast<std::size_t>(m.n) * m.q);
    std::vector<int> states(m.n);
    CostCounters counters;
    constexpr double damping = 0.45;

    for (int edge = 0; edge < edge_count; ++edge) {
        double sum_uv = 0.0, sum_vu = 0.0;
        for (int a = 0; a < m.q; ++a) {
            uv[static_cast<std::size_t>(edge) * m.q + a] = jitter(rng); sum_uv += uv[static_cast<std::size_t>(edge) * m.q + a];
            vu[static_cast<std::size_t>(edge) * m.q + a] = jitter(rng); sum_vu += vu[static_cast<std::size_t>(edge) * m.q + a];
        }
        for (int a = 0; a < m.q; ++a) {
            uv[static_cast<std::size_t>(edge) * m.q + a] /= sum_uv;
            vu[static_cast<std::size_t>(edge) * m.q + a] /= sum_vu;
        }
    }

    const auto start = Clock::now();
    const std::uint64_t cycle_start = read_tsc();
    for (int iteration = 0; iteration < iterations_requested; ++iteration) {
        const double f = iterations_requested > 1 ? static_cast<double>(iteration) / (iterations_requested - 1) : 1.0;
        const double temperature = 2.0 * std::pow(0.08 / 2.0, f);
        for (int i = 0; i < m.n; ++i) {
            for (int a = 0; a < m.q; ++a) {
                log_belief[static_cast<std::size_t>(i) * m.q + a] = -m.observed_unary[static_cast<std::size_t>(i) * m.q + a] / temperature;
            }
        }
        for (int edge = 0; edge < edge_count; ++edge) {
            const int u = m.edges[edge].u, v = m.edges[edge].v;
            for (int a = 0; a < m.q; ++a) {
                log_belief[static_cast<std::size_t>(u) * m.q + a] += std::log(std::max(vu[static_cast<std::size_t>(edge) * m.q + a], 1e-300));
                log_belief[static_cast<std::size_t>(v) * m.q + a] += std::log(std::max(uv[static_cast<std::size_t>(edge) * m.q + a], 1e-300));
                counters.exp_calls += 2; // transcendental-call bucket includes log here
            }
        }
        for (int i = 0; i < m.n; ++i) {
            double maximum = -std::numeric_limits<double>::infinity();
            for (int a = 0; a < m.q; ++a) maximum = std::max(maximum, log_belief[static_cast<std::size_t>(i) * m.q + a]);
            double sum = 0.0;
            for (int a = 0; a < m.q; ++a) {
                belief[static_cast<std::size_t>(i) * m.q + a] = std::exp(log_belief[static_cast<std::size_t>(i) * m.q + a] - maximum);
                sum += belief[static_cast<std::size_t>(i) * m.q + a];
                ++counters.exp_calls;
            }
            for (int a = 0; a < m.q; ++a) belief[static_cast<std::size_t>(i) * m.q + a] /= sum;
        }
        for (int edge = 0; edge < edge_count; ++edge) {
            const int u = m.edges[edge].u, v = m.edges[edge].v;
            const double same = std::exp(std::clamp(-m.edges[edge].observed_w / temperature, -30.0, 30.0));
            ++counters.exp_calls;
            double sum_u = 0.0, sum_v = 0.0;
            for (int a = 0; a < m.q; ++a) {
                const double cu = belief[static_cast<std::size_t>(u) * m.q + a] / std::max(vu[static_cast<std::size_t>(edge) * m.q + a], 1e-300);
                const double cv = belief[static_cast<std::size_t>(v) * m.q + a] / std::max(uv[static_cast<std::size_t>(edge) * m.q + a], 1e-300);
                next_uv[static_cast<std::size_t>(edge) * m.q + a] = cu;
                next_vu[static_cast<std::size_t>(edge) * m.q + a] = cv;
                sum_u += cu; sum_v += cv;
            }
            double out_u = 0.0, out_v = 0.0;
            for (int b = 0; b < m.q; ++b) {
                double mu = sum_u + (same - 1.0) * next_uv[static_cast<std::size_t>(edge) * m.q + b];
                double mv = sum_v + (same - 1.0) * next_vu[static_cast<std::size_t>(edge) * m.q + b];
                next_uv[static_cast<std::size_t>(edge) * m.q + b] = std::max(mu, 1e-300);
                next_vu[static_cast<std::size_t>(edge) * m.q + b] = std::max(mv, 1e-300);
                out_u += next_uv[static_cast<std::size_t>(edge) * m.q + b];
                out_v += next_vu[static_cast<std::size_t>(edge) * m.q + b];
            }
            for (int b = 0; b < m.q; ++b) {
                const std::size_t index = static_cast<std::size_t>(edge) * m.q + b;
                const double target_uv = next_uv[index] / out_u;
                const double target_vu = next_vu[index] / out_v;
                next_uv[index] = (1.0 - damping) * uv[index] + damping * target_uv;
                next_vu[index] = (1.0 - damping) * vu[index] + damping * target_vu;
            }
            counters.edge_state_ops += 4ULL * static_cast<std::uint64_t>(m.q);
        }
        uv.swap(next_uv); vu.swap(next_vu);
    }
    for (int i = 0; i < m.n; ++i) {
        const double* row = belief.data() + static_cast<std::size_t>(i) * m.q;
        states[i] = static_cast<int>(std::max_element(row, row + m.q) - row);
    }
    states = polish_1opt(m, std::move(states), 3, counters, rng);
    const std::uint64_t cycle_end = read_tsc();
    const auto end = Clock::now();

    SolveResult result;
    result.states = std::move(states);
    result.observed_energy = model_energy(m, result.states, false);
    result.clean_energy = model_energy(m, result.states, true);
    result.quality = clean_quality(instance, result.states);
    result.wall_ns = std::chrono::duration_cast<Ns>(end - start).count();
    result.tsc_cycles = cycle_end >= cycle_start ? cycle_end - cycle_start : 0;
    result.rounds_or_sweeps = iterations_requested;
    result.cost = counters;
    result.cost.estimated_bytes = static_cast<std::uint64_t>(iterations_requested) * (
        static_cast<std::uint64_t>(message_count) * 80ULL + static_cast<std::uint64_t>(m.n) * m.q * 48ULL
    );
    result.memory_bytes = (uv.size() + vu.size() + next_uv.size() + next_vu.size() + log_belief.size() + belief.size()) * sizeof(double) + states.size() * sizeof(int) + m.edges.size() * sizeof(Edge);
    return result;
}

int main(int argc, char** argv) {
    const std::string output = argc > 1 ? argv[1] : "results/data/multistart_cost_native.csv";
    std::ofstream csv(output);
    if (!csv) return 1;
    csv << std::setprecision(15);
    write_header(csv);
    const bool pinned = pin_to_first_available_cpu();
    const std::array<std::string, 2> tasks{"pattern-completion", "max-8-cut"};
    const std::array<double, 3> noises{0.0, 0.15, 0.30};
    const std::array<int, 4> rounds_values{8, 16, 64, 256};
    const std::array<int, 6> restart_values{1, 2, 4, 8, 16, 32};
    const std::array<int, 4> bp_values{2, 8, 32, 128};
    constexpr int trials = 6;

    auto make = [](const std::string& task, double noise, std::uint64_t seed) {
        return task == "pattern-completion"
            ? make_pattern_completion(2048, 12.0, 0.20, noise, seed)
            : make_max8cut(512, 96.0, noise, seed);
    };

    for (const auto& task : tasks) {
        for (double noise : noises) {
            for (int trial = 0; trial < trials; ++trial) {
                Instance instance = make(task, noise, 2000000 + 100000 * (task == "max-8-cut") + static_cast<std::uint64_t>(noise * 10000) + trial);
                for (int rounds : rounds_values) {
                    ProjectionConfig config{"projection-optimized", rounds, 3, 0.42, 2.5, 0.025, 0.0, true, false, true, false};
                    auto result = solve_projection(instance, config, 2100000 + trial);
                    write_result(csv, "pareto-multistart", instance, trial, 0, noise, 0.0, config.name, "rounds", rounds, result, &config, pinned);
                }
                for (int restarts : restart_values) {
                    auto result = solve_icm_multistart(instance, restarts, 24, 2200000 + trial);
                    write_result(csv, "pareto-multistart", instance, trial, 0, noise, 0.0, "ICM-multistart", "restarts", restarts, result, nullptr, pinned);
                }
                for (int iterations : bp_values) {
                    auto result = solve_bp_fixed(instance, iterations, 2300000 + trial);
                    write_result(csv, "pareto-multistart", instance, trial, 0, noise, 0.0, "loopy-BP", "iterations", iterations, result, nullptr, pinned);
                }
            }
        }
    }
    std::cout << output << "\n";
    return 0;
}
