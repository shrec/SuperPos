#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <random>
#include <vector>

namespace {

inline double energy_equal(
    int n,
    int q,
    int edge_count,
    const int* left,
    const int* right,
    const double* weights,
    const double* unary,
    const int* states
) {
    double energy = 0.0;
    for (int node = 0; node < n; ++node) {
        energy += unary[node * q + states[node]];
    }
    for (int edge = 0; edge < edge_count; ++edge) {
        if (states[left[edge]] == states[right[edge]]) {
            energy += weights[edge];
        }
    }
    return energy;
}

inline void normalize_row(double* row, int q) {
    double sum = 0.0;
    for (int state = 0; state < q; ++state) {
        sum += row[state];
    }
    const double inverse = 1.0 / std::max(sum, 1e-300);
    for (int state = 0; state < q; ++state) {
        row[state] *= inverse;
    }
}

}  // namespace

extern "C" double nspc_solve_equal(
    int n,
    int q,
    int edge_count,
    const int* left,
    const int* right,
    const double* weights,
    const double* unary,
    int rounds,
    int restarts,
    double damping,
    double start_temperature,
    double end_temperature,
    std::uint64_t seed,
    int* output_states,
    int* output_best_round
) {
    if (
        n <= 0 || q <= 1 || edge_count < 0 || rounds < 2 || restarts <= 0 ||
        !left || !right || !weights || !unary || !output_states
    ) {
        return std::numeric_limits<double>::quiet_NaN();
    }

    std::mt19937_64 random(seed);
    std::uniform_real_distribution<double> uniform(1e-9, 1.0);

    const std::size_t value_count = static_cast<std::size_t>(n) * q;
    std::vector<double> beliefs(value_count);
    std::vector<double> preferred(value_count);
    std::vector<double> local(value_count);
    std::vector<int> states(n);
    std::vector<int> best_states(n);

    double best_energy = std::numeric_limits<double>::infinity();
    int best_round = -1;

    for (int restart = 0; restart < restarts; ++restart) {
        for (int node = 0; node < n; ++node) {
            double* row = beliefs.data() + static_cast<std::size_t>(node) * q;
            for (int state = 0; state < q; ++state) {
                row[state] = uniform(random);
            }
            normalize_row(row, q);
        }

        for (int round = 0; round < rounds; ++round) {
            const double fraction = static_cast<double>(round) / (rounds - 1);
            const double temperature = start_temperature * std::pow(
                end_temperature / start_temperature,
                fraction
            );

            std::memcpy(local.data(), unary, value_count * sizeof(double));

            // Every edge contributes to all q alternatives at both endpoints.
            for (int edge = 0; edge < edge_count; ++edge) {
                const int u = left[edge];
                const int v = right[edge];
                const double weight = weights[edge];
                const double* belief_u = beliefs.data() + static_cast<std::size_t>(u) * q;
                const double* belief_v = beliefs.data() + static_cast<std::size_t>(v) * q;
                double* local_u = local.data() + static_cast<std::size_t>(u) * q;
                double* local_v = local.data() + static_cast<std::size_t>(v) * q;
                for (int state = 0; state < q; ++state) {
                    local_u[state] += weight * belief_v[state];
                    local_v[state] += weight * belief_u[state];
                }
            }

            for (int node = 0; node < n; ++node) {
                const double* energy_row = local.data() + static_cast<std::size_t>(node) * q;
                double* preferred_row = preferred.data() + static_cast<std::size_t>(node) * q;
                double maximum = -energy_row[0] / temperature;
                for (int state = 1; state < q; ++state) {
                    maximum = std::max(maximum, -energy_row[state] / temperature);
                }
                double sum = 0.0;
                for (int state = 0; state < q; ++state) {
                    preferred_row[state] = std::exp(-energy_row[state] / temperature - maximum);
                    sum += preferred_row[state];
                }
                const double inverse = 1.0 / sum;
                for (int state = 0; state < q; ++state) {
                    preferred_row[state] *= inverse;
                }
            }

            for (std::size_t index = 0; index < value_count; ++index) {
                beliefs[index] = (1.0 - damping) * beliefs[index] + damping * preferred[index];
            }

            for (int node = 0; node < n; ++node) {
                const double* row = beliefs.data() + static_cast<std::size_t>(node) * q;
                states[node] = static_cast<int>(
                    std::max_element(row, row + q) - row
                );
            }

            const double energy = energy_equal(
                n, q, edge_count, left, right, weights, unary, states.data()
            );
            if (energy < best_energy) {
                best_energy = energy;
                best_round = round;
                best_states = states;
            }
        }
    }

    std::copy(best_states.begin(), best_states.end(), output_states);
    if (output_best_round) {
        *output_best_round = best_round;
    }
    return best_energy;
}
