#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#if defined(__linux__)
#include <sched.h>
#include <unistd.h>
#endif
#if defined(__x86_64__) || defined(_M_X64)
#include <x86intrin.h>
#endif

using Clock = std::chrono::steady_clock;
using Ns = std::chrono::nanoseconds;

static inline std::uint64_t read_tsc() {
#if defined(__x86_64__) || defined(_M_X64)
    unsigned aux = 0;
    return __rdtscp(&aux);
#else
    return 0;
#endif
}

static bool pin_to_first_available_cpu() {
#if defined(__linux__)
    cpu_set_t allowed;
    CPU_ZERO(&allowed);
    if (sched_getaffinity(0, sizeof(allowed), &allowed) != 0) return false;
    int selected = -1;
    for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
        if (CPU_ISSET(cpu, &allowed)) { selected = cpu; break; }
    }
    if (selected < 0) return false;
    cpu_set_t target;
    CPU_ZERO(&target);
    CPU_SET(selected, &target);
    return sched_setaffinity(0, sizeof(target), &target) == 0;
#else
    return false;
#endif
}

struct Edge {
    int u;
    int v;
    double observed_w;
    double clean_w;
};

struct Model {
    int n = 0;
    int q = 8;
    std::vector<Edge> edges;
    std::vector<double> observed_unary;
    std::vector<double> clean_unary;
    std::vector<std::vector<std::pair<int, double>>> observed_adj;
};

struct Instance {
    std::string task;
    Model model;
    std::vector<int> truth;
    double clean_total_weight = 0.0;
};

struct CostCounters {
    std::uint64_t edge_state_ops = 0;
    std::uint64_t exp_calls = 0;
    std::uint64_t belief_updates = 0;
    std::uint64_t polish_state_evals = 0;
    std::uint64_t neighbor_visits = 0;
    std::uint64_t estimated_bytes = 0;
};

struct PhaseTimes {
    std::uint64_t init_ns = 0;
    std::uint64_t accumulate_ns = 0;
    std::uint64_t softmax_ns = 0;
    std::uint64_t blend_decode_ns = 0;
    std::uint64_t polish_ns = 0;
};

struct SolveResult {
    std::vector<int> states;
    double observed_energy = std::numeric_limits<double>::infinity();
    double clean_energy = std::numeric_limits<double>::infinity();
    double quality = 0.0;
    std::uint64_t wall_ns = 0;
    std::uint64_t tsc_cycles = 0;
    int rounds_or_sweeps = 0;
    CostCounters cost;
    PhaseTimes phases;
    std::size_t memory_bytes = 0;
};

static void build_adj(Model& m) {
    m.observed_adj.assign(m.n, {});
    for (const auto& edge : m.edges) {
        m.observed_adj[edge.u].push_back({edge.v, edge.observed_w});
        m.observed_adj[edge.v].push_back({edge.u, edge.observed_w});
    }
}

static double model_energy(const Model& m, const std::vector<int>& states, bool clean) {
    const auto& unary = clean ? m.clean_unary : m.observed_unary;
    double value = 0.0;
    for (int i = 0; i < m.n; ++i) {
        value += unary[static_cast<std::size_t>(i) * m.q + states[i]];
    }
    for (const auto& edge : m.edges) {
        if (states[edge.u] == states[edge.v]) {
            value += clean ? edge.clean_w : edge.observed_w;
        }
    }
    return value;
}

static double accuracy(const std::vector<int>& a, const std::vector<int>& b) {
    std::size_t correct = 0;
    for (std::size_t i = 0; i < a.size(); ++i) correct += (a[i] == b[i]);
    return static_cast<double>(correct) / static_cast<double>(a.size());
}

static double clean_quality(const Instance& instance, const std::vector<int>& states) {
    if (instance.task == "pattern-completion") return accuracy(states, instance.truth);
    if (instance.task == "max-8-cut") {
        double same_weight = 0.0;
        for (const auto& edge : instance.model.edges) {
            if (states[edge.u] == states[edge.v]) same_weight += edge.clean_w;
        }
        return (instance.clean_total_weight - same_weight) / std::max(instance.clean_total_weight, 1e-300);
    }
    return 0.0;
}

static Instance make_pattern_completion(
    int n,
    double average_degree,
    double anchor_fraction,
    double input_noise,
    std::uint64_t seed
) {
    constexpr int q = 8;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    std::uniform_int_distribution<int> state_dist(0, q - 1);
    std::normal_distribution<double> weight_noise(0.0, 1.0);

    Instance instance;
    instance.task = "pattern-completion";
    instance.model.n = n;
    instance.model.q = q;
    instance.truth.resize(n);
    for (int i = 0; i < n; ++i) instance.truth[i] = (i * q) / n;
    std::shuffle(instance.truth.begin(), instance.truth.end(), rng);

    auto& m = instance.model;
    m.observed_unary.assign(static_cast<std::size_t>(n) * q, 0.0);
    m.clean_unary.assign(static_cast<std::size_t>(n) * q, 0.0);

    for (int i = 0; i < n; ++i) {
        if (unit(rng) >= anchor_fraction) continue;
        const int clean_label = instance.truth[i];
        int observed_label = clean_label;
        if (unit(rng) < input_noise) {
            do observed_label = state_dist(rng); while (observed_label == clean_label);
        }
        for (int a = 0; a < q; ++a) {
            m.clean_unary[static_cast<std::size_t>(i) * q + a] = (a == clean_label) ? -8.0 : 0.0;
            m.observed_unary[static_cast<std::size_t>(i) * q + a] = (a == observed_label) ? -8.0 : 0.0;
        }
    }

    const int target_edges = static_cast<int>(n * average_degree / 2.0);
    std::uniform_int_distribution<int> node_dist(0, n - 1);
    m.edges.reserve(target_edges);
    while (static_cast<int>(m.edges.size()) < target_edges) {
        int i = node_dist(rng), j = node_dist(rng);
        if (i == j) continue;
        if (i > j) std::swap(i, j);
        const double clean_w = (instance.truth[i] == instance.truth[j]) ? -1.4 : 0.25;
        double observed_w = clean_w * std::max(0.05, 1.0 + input_noise * weight_noise(rng));
        if (unit(rng) < 0.5 * input_noise) observed_w = -observed_w;
        m.edges.push_back({i, j, observed_w, clean_w});
    }
    build_adj(m);
    return instance;
}

static Instance make_max8cut(
    int n,
    double average_degree,
    double input_noise,
    std::uint64_t seed
) {
    constexpr int q = 8;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    std::uniform_real_distribution<double> weight_dist(0.2, 2.0);
    std::normal_distribution<double> perturb(0.0, 1.0);

    Instance instance;
    instance.task = "max-8-cut";
    auto& m = instance.model;
    m.n = n;
    m.q = q;
    m.observed_unary.assign(static_cast<std::size_t>(n) * q, 0.0);
    m.clean_unary.assign(static_cast<std::size_t>(n) * q, 0.0);

    const int target_edges = static_cast<int>(n * average_degree / 2.0);
    std::uniform_int_distribution<int> node_dist(0, n - 1);
    m.edges.reserve(target_edges);
    while (static_cast<int>(m.edges.size()) < target_edges) {
        int i = node_dist(rng), j = node_dist(rng);
        if (i == j) continue;
        if (i > j) std::swap(i, j);
        const double clean_w = weight_dist(rng);
        double observed_w = clean_w * std::max(0.02, 1.0 + 1.5 * input_noise * perturb(rng));
        if (unit(rng) < 0.25 * input_noise) observed_w = -observed_w;
        m.edges.push_back({i, j, observed_w, clean_w});
        instance.clean_total_weight += clean_w;
    }
    build_adj(m);
    return instance;
}

struct ProjectionConfig {
    std::string name;
    int rounds = 128;
    int polish_sweeps = 0;
    double damping = 0.42;
    double start_temp = 2.5;
    double end_temp = 0.025;
    double algorithm_noise = 0.0;
    bool informed_init = false;
    bool degree_normalize = false;
    bool precomputed_schedule = false;
    bool q8_specialized = false;
};

static std::vector<int> polish_1opt(
    const Model& m,
    std::vector<int> states,
    int max_sweeps,
    CostCounters& counters,
    std::mt19937_64& rng
) {
    std::vector<int> order(m.n);
    std::iota(order.begin(), order.end(), 0);
    std::array<double, 8> local{};
    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        std::shuffle(order.begin(), order.end(), rng);
        bool changed = false;
        for (int node : order) {
            for (int a = 0; a < m.q; ++a) local[a] = m.observed_unary[static_cast<std::size_t>(node) * m.q + a];
            for (const auto& [other, w] : m.observed_adj[node]) {
                local[states[other]] += w;
                ++counters.neighbor_visits;
            }
            int best_state = states[node];
            double best = local[best_state];
            for (int a = 0; a < m.q; ++a) {
                ++counters.polish_state_evals;
                if (local[a] < best - 1e-12) { best = local[a]; best_state = a; }
            }
            if (best_state != states[node]) { states[node] = best_state; changed = true; }
        }
        if (!changed) break;
    }
    return states;
}

static SolveResult solve_projection(
    const Instance& instance,
    const ProjectionConfig& config,
    std::uint64_t seed
) {
    const Model& m = instance.model;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> unit(1e-5, 1.0);
    std::normal_distribution<double> normal(0.0, 1.0);
    const std::size_t count = static_cast<std::size_t>(m.n) * m.q;

    std::vector<double> beliefs(count), preferred(count), local(count);
    std::vector<double> inverse_degree(m.n, 1.0);
    std::vector<double> temperatures(config.rounds), noise_scales(config.rounds);
    std::vector<int> states(m.n);

    if (config.degree_normalize) {
        for (int i = 0; i < m.n; ++i) {
            double degree = 0.0;
            for (const auto& [other, w] : m.observed_adj[i]) degree += std::abs(w);
            inverse_degree[i] = 1.0 / std::max(degree, 1e-9);
        }
    }
    if (config.precomputed_schedule) {
        for (int round = 0; round < config.rounds; ++round) {
            const double f = config.rounds > 1 ? static_cast<double>(round) / (config.rounds - 1) : 1.0;
            temperatures[round] = config.start_temp * std::pow(config.end_temp / config.start_temp, f);
            noise_scales[round] = config.algorithm_noise * (1.0 - f);
        }
    }

    const auto total_start = Clock::now();
    const std::uint64_t cycle_start = read_tsc();
    PhaseTimes phases;
    CostCounters counters;

    {
        const auto start = Clock::now();
        for (int i = 0; i < m.n; ++i) {
            double sum = 0.0;
            if (config.informed_init) {
                double minimum = std::numeric_limits<double>::infinity();
                for (int a = 0; a < m.q; ++a) minimum = std::min(minimum, m.observed_unary[static_cast<std::size_t>(i) * m.q + a]);
                for (int a = 0; a < m.q; ++a) {
                    const double value = std::exp(-(m.observed_unary[static_cast<std::size_t>(i) * m.q + a] - minimum) / 1.5) + 1e-6 * unit(rng);
                    beliefs[static_cast<std::size_t>(i) * m.q + a] = value;
                    sum += value;
                    ++counters.exp_calls;
                }
            } else {
                for (int a = 0; a < m.q; ++a) {
                    const double value = unit(rng);
                    beliefs[static_cast<std::size_t>(i) * m.q + a] = value;
                    sum += value;
                }
            }
            for (int a = 0; a < m.q; ++a) beliefs[static_cast<std::size_t>(i) * m.q + a] /= sum;
        }
        phases.init_ns += std::chrono::duration_cast<Ns>(Clock::now() - start).count();
    }

    for (int round = 0; round < config.rounds; ++round) {
        const double f = config.rounds > 1 ? static_cast<double>(round) / (config.rounds - 1) : 1.0;
        const double temperature = config.precomputed_schedule
            ? temperatures[round]
            : config.start_temp * std::pow(config.end_temp / config.start_temp, f);
        const double algorithm_noise = config.precomputed_schedule
            ? noise_scales[round]
            : config.algorithm_noise * (1.0 - f);

        {
            const auto start = Clock::now();
            std::memcpy(local.data(), m.observed_unary.data(), count * sizeof(double));
            if (config.q8_specialized && m.q == 8) {
                for (const auto& edge : m.edges) {
                    const double* bu = beliefs.data() + static_cast<std::size_t>(edge.u) * 8;
                    const double* bv = beliefs.data() + static_cast<std::size_t>(edge.v) * 8;
                    double* lu = local.data() + static_cast<std::size_t>(edge.u) * 8;
                    double* lv = local.data() + static_cast<std::size_t>(edge.v) * 8;
                    const double wu = edge.observed_w * (config.degree_normalize ? inverse_degree[edge.u] : 1.0);
                    const double wv = edge.observed_w * (config.degree_normalize ? inverse_degree[edge.v] : 1.0);
                    lu[0] += wu * bv[0]; lv[0] += wv * bu[0];
                    lu[1] += wu * bv[1]; lv[1] += wv * bu[1];
                    lu[2] += wu * bv[2]; lv[2] += wv * bu[2];
                    lu[3] += wu * bv[3]; lv[3] += wv * bu[3];
                    lu[4] += wu * bv[4]; lv[4] += wv * bu[4];
                    lu[5] += wu * bv[5]; lv[5] += wv * bu[5];
                    lu[6] += wu * bv[6]; lv[6] += wv * bu[6];
                    lu[7] += wu * bv[7]; lv[7] += wv * bu[7];
                }
            } else {
                for (const auto& edge : m.edges) {
                    const double* bu = beliefs.data() + static_cast<std::size_t>(edge.u) * m.q;
                    const double* bv = beliefs.data() + static_cast<std::size_t>(edge.v) * m.q;
                    double* lu = local.data() + static_cast<std::size_t>(edge.u) * m.q;
                    double* lv = local.data() + static_cast<std::size_t>(edge.v) * m.q;
                    const double wu = edge.observed_w * (config.degree_normalize ? inverse_degree[edge.u] : 1.0);
                    const double wv = edge.observed_w * (config.degree_normalize ? inverse_degree[edge.v] : 1.0);
                    for (int a = 0; a < m.q; ++a) { lu[a] += wu * bv[a]; lv[a] += wv * bu[a]; }
                }
            }
            phases.accumulate_ns += std::chrono::duration_cast<Ns>(Clock::now() - start).count();
            counters.edge_state_ops += static_cast<std::uint64_t>(m.edges.size()) * 2ULL * static_cast<std::uint64_t>(m.q);
            counters.estimated_bytes += static_cast<std::uint64_t>(count) * 16ULL;
            counters.estimated_bytes += static_cast<std::uint64_t>(m.edges.size()) * static_cast<std::uint64_t>(m.q) * 48ULL;
        }

        {
            const auto start = Clock::now();
            for (int i = 0; i < m.n; ++i) {
                const double* source = local.data() + static_cast<std::size_t>(i) * m.q;
                double* target = preferred.data() + static_cast<std::size_t>(i) * m.q;
                double maximum = -std::numeric_limits<double>::infinity();
                for (int a = 0; a < m.q; ++a) {
                    target[a] = -source[a] / temperature;
                    if (algorithm_noise != 0.0) target[a] += algorithm_noise * normal(rng);
                    maximum = std::max(maximum, target[a]);
                }
                double sum = 0.0;
                for (int a = 0; a < m.q; ++a) {
                    target[a] = std::exp(target[a] - maximum);
                    sum += target[a];
                    ++counters.exp_calls;
                }
                const double inverse_sum = 1.0 / sum;
                for (int a = 0; a < m.q; ++a) target[a] *= inverse_sum;
            }
            phases.softmax_ns += std::chrono::duration_cast<Ns>(Clock::now() - start).count();
            counters.estimated_bytes += static_cast<std::uint64_t>(count) * 32ULL;
        }

        {
            const auto start = Clock::now();
            for (std::size_t index = 0; index < count; ++index) {
                beliefs[index] = (1.0 - config.damping) * beliefs[index] + config.damping * preferred[index];
                ++counters.belief_updates;
            }
            for (int i = 0; i < m.n; ++i) {
                const double* row = beliefs.data() + static_cast<std::size_t>(i) * m.q;
                states[i] = static_cast<int>(std::max_element(row, row + m.q) - row);
            }
            phases.blend_decode_ns += std::chrono::duration_cast<Ns>(Clock::now() - start).count();
            counters.estimated_bytes += static_cast<std::uint64_t>(count) * 24ULL;
        }
    }

    if (config.polish_sweeps > 0) {
        const auto start = Clock::now();
        states = polish_1opt(m, std::move(states), config.polish_sweeps, counters, rng);
        phases.polish_ns += std::chrono::duration_cast<Ns>(Clock::now() - start).count();
    }

    const std::uint64_t cycle_end = read_tsc();
    const auto total_end = Clock::now();
    SolveResult result;
    result.states = std::move(states);
    result.observed_energy = model_energy(m, result.states, false);
    result.clean_energy = model_energy(m, result.states, true);
    result.quality = clean_quality(instance, result.states);
    result.wall_ns = std::chrono::duration_cast<Ns>(total_end - total_start).count();
    result.tsc_cycles = cycle_end >= cycle_start ? cycle_end - cycle_start : 0;
    result.rounds_or_sweeps = config.rounds;
    result.cost = counters;
    result.phases = phases;
    result.memory_bytes = (beliefs.size() + preferred.size() + local.size() + temperatures.size() + noise_scales.size() + inverse_degree.size()) * sizeof(double)
        + states.size() * sizeof(int) + m.edges.size() * sizeof(Edge);
    return result;
}

static SolveResult solve_icm(
    const Instance& instance,
    int max_sweeps,
    std::uint64_t seed
) {
    const Model& m = instance.model;
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<int> state_dist(0, m.q - 1);
    std::vector<int> states(m.n), order(m.n);
    std::iota(order.begin(), order.end(), 0);
    for (int& state : states) state = state_dist(rng);
    std::array<double, 8> local{};
    CostCounters counters;

    const auto start = Clock::now();
    const std::uint64_t cycle_start = read_tsc();
    int completed = 0;
    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        std::shuffle(order.begin(), order.end(), rng);
        bool changed = false;
        for (int node : order) {
            for (int a = 0; a < m.q; ++a) local[a] = m.observed_unary[static_cast<std::size_t>(node) * m.q + a];
            for (const auto& [other, w] : m.observed_adj[node]) {
                local[states[other]] += w;
                ++counters.neighbor_visits;
            }
            int best_state = states[node];
            double best = local[best_state];
            for (int a = 0; a < m.q; ++a) {
                ++counters.polish_state_evals;
                if (local[a] < best - 1e-12) { best = local[a]; best_state = a; }
            }
            if (best_state != states[node]) { states[node] = best_state; changed = true; }
        }
        ++completed;
        if (!changed) break;
    }
    const std::uint64_t cycle_end = read_tsc();
    const auto end = Clock::now();

    SolveResult result;
    result.states = std::move(states);
    result.observed_energy = model_energy(m, result.states, false);
    result.clean_energy = model_energy(m, result.states, true);
    result.quality = clean_quality(instance, result.states);
    result.wall_ns = std::chrono::duration_cast<Ns>(end - start).count();
    result.tsc_cycles = cycle_end >= cycle_start ? cycle_end - cycle_start : 0;
    result.rounds_or_sweeps = completed;
    result.cost = counters;
    result.memory_bytes = result.states.size() * sizeof(int) + order.size() * sizeof(int) + m.edges.size() * sizeof(Edge);
    result.cost.estimated_bytes = counters.neighbor_visits * 16ULL + counters.polish_state_evals * 8ULL;
    return result;
}

static void quote(std::ostream& out, const std::string& text) {
    out << '"';
    for (char ch : text) { if (ch == '"') out << '"'; out << ch; }
    out << '"';
}

static void write_header(std::ostream& csv) {
    csv << "experiment,task,trial,repeat,input_noise,algorithm_noise,solver,work_kind,work_value,q,n,edges,quality,observed_energy,clean_energy,wall_ns,tsc_cycles,rounds_or_sweeps,edge_state_ops,exp_calls,belief_updates,polish_state_evals,neighbor_visits,estimated_bytes,memory_bytes,init_ns,accumulate_ns,softmax_ns,blend_decode_ns,polish_ns,informed_init,degree_normalize,precomputed_schedule,q8_specialized,cpu_pinned\n";
}

static void write_result(
    std::ostream& csv,
    const std::string& experiment,
    const Instance& instance,
    int trial,
    int repeat,
    double input_noise,
    double algorithm_noise,
    const std::string& solver,
    const std::string& work_kind,
    int work_value,
    const SolveResult& result,
    const ProjectionConfig* config,
    bool cpu_pinned
) {
    quote(csv, experiment); csv << ',';
    quote(csv, instance.task); csv << ',' << trial << ',' << repeat << ',' << input_noise << ',' << algorithm_noise << ',';
    quote(csv, solver); csv << ','; quote(csv, work_kind); csv << ',' << work_value << ',' << instance.model.q << ',' << instance.model.n << ',' << instance.model.edges.size() << ',';
    csv << result.quality << ',' << result.observed_energy << ',' << result.clean_energy << ',' << result.wall_ns << ',' << result.tsc_cycles << ',' << result.rounds_or_sweeps << ',';
    csv << result.cost.edge_state_ops << ',' << result.cost.exp_calls << ',' << result.cost.belief_updates << ',' << result.cost.polish_state_evals << ',' << result.cost.neighbor_visits << ',' << result.cost.estimated_bytes << ',' << result.memory_bytes << ',';
    csv << result.phases.init_ns << ',' << result.phases.accumulate_ns << ',' << result.phases.softmax_ns << ',' << result.phases.blend_decode_ns << ',' << result.phases.polish_ns << ',';
    csv << (config && config->informed_init ? 1 : 0) << ',' << (config && config->degree_normalize ? 1 : 0) << ',' << (config && config->precomputed_schedule ? 1 : 0) << ',' << (config && config->q8_specialized ? 1 : 0) << ',' << (cpu_pinned ? 1 : 0) << '\n';
}

int main(int argc, char** argv) {
    const std::string output = argc > 1 ? argv[1] : "results/data/quality_cost_noise_native.csv";
    std::ofstream csv(output);
    if (!csv) { std::cerr << "Cannot open output: " << output << "\n"; return 1; }
    csv << std::setprecision(15);
    write_header(csv);
    const bool cpu_pinned = pin_to_first_available_cpu();

    const std::array<double, 4> input_noises{0.0, 0.05, 0.15, 0.30};
    const std::array<int, 3> round_curve{16, 64, 256};
    const std::array<int, 4> icm_curve{1, 4, 16, 64};
    constexpr int noise_trials = 6;
    constexpr int cost_trials = 5;
    constexpr int jitter_repeats = 15;

    auto task_instance = [](const std::string& task, double noise, std::uint64_t seed) {
        if (task == "pattern-completion") return make_pattern_completion(2048, 12.0, 0.20, noise, seed);
        return make_max8cut(512, 96.0, noise, seed);
    };

    ProjectionConfig raw{"P0-raw", 128, 0, 0.42, 2.5, 0.025, 0.04, false, false, false, false};
    ProjectionConfig polish = raw; polish.name = "P1-polish"; polish.polish_sweeps = 3;
    ProjectionConfig zero_noise = polish; zero_noise.name = "P1b-zero-noise"; zero_noise.algorithm_noise = 0.0; zero_noise.precomputed_schedule = false; zero_noise.q8_specialized = false;
    ProjectionConfig invariant_generic = zero_noise; invariant_generic.name = "P2-invariant-generic"; invariant_generic.precomputed_schedule = true;
    ProjectionConfig invariant_q8 = invariant_generic; invariant_q8.name = "P2b-manual-q8"; invariant_q8.q8_specialized = true;
    ProjectionConfig informed = invariant_generic; informed.name = "P3-informed-init"; informed.informed_init = true;
    ProjectionConfig normalized = informed; normalized.name = "P4-degree-normalized"; normalized.degree_normalize = true;

    const std::array<std::string, 2> tasks{"pattern-completion", "max-8-cut"};

    // 1) Cumulative ablation on moderately noisy inputs.
    for (const auto& task : tasks) {
        for (int trial = 0; trial < noise_trials; ++trial) {
            Instance instance = task_instance(task, 0.15, 100000 + 1000 * (task == "max-8-cut") + trial);
            const std::array<ProjectionConfig, 7> configs{raw, polish, zero_noise, invariant_generic, invariant_q8, informed, normalized};
            for (const auto& config : configs) {
                auto result = solve_projection(instance, config, 200000 + trial);
                write_result(csv, "ablation", instance, trial, 0, 0.15, config.algorithm_noise, config.name, "rounds", config.rounds, result, &config, cpu_pinned);
            }
            auto icm = solve_icm(instance, 16, 300000 + trial);
            write_result(csv, "ablation", instance, trial, 0, 0.15, 0.0, "ICM", "sweeps", 16, icm, nullptr, cpu_pinned);
        }
    }

    // 2) Input-noise robustness at fixed work.
    for (const auto& task : tasks) {
        for (double noise : input_noises) {
            for (int trial = 0; trial < noise_trials; ++trial) {
                Instance instance = task_instance(task, noise, 400000 + static_cast<std::uint64_t>(noise * 10000) + 1000 * (task == "max-8-cut") + trial);
                ProjectionConfig config = informed;
                config.name = "projection-optimized";
                config.rounds = 128;
                auto projection = solve_projection(instance, config, 500000 + trial);
                write_result(csv, "input-noise", instance, trial, 0, noise, config.algorithm_noise, config.name, "rounds", config.rounds, projection, &config, cpu_pinned);
                auto icm = solve_icm(instance, 16, 600000 + trial);
                write_result(csv, "input-noise", instance, trial, 0, noise, 0.0, "ICM", "sweeps", 16, icm, nullptr, cpu_pinned);
            }
        }
    }

    // 3) Algorithmic-noise sweep on a fixed nonideal environment.
    const std::array<double, 4> algorithm_noises{0.0, 0.02, 0.04, 0.08};
    for (const auto& task : tasks) {
        for (double algorithm_noise : algorithm_noises) {
            for (int trial = 0; trial < noise_trials; ++trial) {
                Instance instance = task_instance(task, 0.15, 700000 + 1000 * (task == "max-8-cut") + trial);
                ProjectionConfig config = informed;
                config.name = "projection-algorithm-noise";
                config.rounds = 128;
                config.algorithm_noise = algorithm_noise;
                auto result = solve_projection(instance, config, 800000 + trial);
                write_result(csv, "algorithm-noise", instance, trial, 0, 0.15, algorithm_noise, config.name, "rounds", config.rounds, result, &config, cpu_pinned);
            }
        }
    }

    // 4) Quality-cost curves. All points retain their measured cycles and bytes.
    for (const auto& task : tasks) {
        for (double noise : std::array<double, 2>{0.0, 0.15}) {
            for (int trial = 0; trial < cost_trials; ++trial) {
                Instance instance = task_instance(task, noise, 900000 + static_cast<std::uint64_t>(noise * 10000) + 1000 * (task == "max-8-cut") + trial);
                for (int rounds : round_curve) {
                    ProjectionConfig config = informed;
                    config.name = "projection-cost-curve";
                    config.rounds = rounds;
                    auto result = solve_projection(instance, config, 1000000 + trial);
                    write_result(csv, "cost-curve", instance, trial, 0, noise, config.algorithm_noise, config.name, "rounds", rounds, result, &config, cpu_pinned);
                }
                for (int sweeps : icm_curve) {
                    auto result = solve_icm(instance, sweeps, 1100000 + trial);
                    write_result(csv, "cost-curve", instance, trial, 0, noise, 0.0, "ICM", "sweeps", sweeps, result, nullptr, cpu_pinned);
                }
            }
        }
    }

    // 5) System jitter: identical instance, seed and work repeated many times.
    for (const auto& task : tasks) {
        Instance instance = task_instance(task, 0.15, 1200000 + 1000 * (task == "max-8-cut"));
        ProjectionConfig config = informed;
        config.name = "projection-jitter";
        config.rounds = 128;
        for (int repeat = 0; repeat < jitter_repeats; ++repeat) {
            auto result = solve_projection(instance, config, 1300000);
            write_result(csv, "system-jitter", instance, 0, repeat, 0.15, config.algorithm_noise, config.name, "rounds", config.rounds, result, &config, cpu_pinned);
        }
    }

    std::cout << output << "\n";
    return 0;
}
