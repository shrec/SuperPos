// ============================================================================
// Batched projection relaxation on GPU -- CUDA / HIP portable
// ============================================================================
// The projection update is fully synchronous: a round computes every variable's
// new belief from the previous round's beliefs alone. Dependency depth equals
// the round count while every edge and every state inside a round is
// independent work (experiment 35), which is the shape SIMT wants.
//
// LAYOUT: structure-of-arrays with the BATCH DIMENSION INNERMOST.
//
//   belief(v, s, b) = beliefs[(v * Q + s) * B + b]
//   table (e, a, s, b) = tables [((e * Q + a) * Q + s) * B + b]
//
// This is the decision that determines whether the kernel is bandwidth-bound or
// bandwidth-wasting. A thread handles one (element, instance) pair with the
// instance index varying fastest, so the threads of a warp read 32 consecutive
// floats of the same element across 32 different instances -- fully coalesced,
// while the topology indices (left[e], right[e]) are warp-uniform and broadcast
// from cache. The alternative array-of-structures layout, with each instance's
// q-vector contiguous, makes the table read stride by Q between adjacent
// threads and wastes most of every transaction.
//
// Other properties, following the measured profile in experiment 36:
//   * float32 -- halves every byte figure against the float64 host solver, and
//     the dynamics are a damped average that does not need f64;
//   * no data-dependent control flow in a round, so no warp diverges;
//   * the scatter into per-node accumulators uses atomicAdd on float, which is
//     a hardware instruction on every supported target.
//
// Build:
//   nvcc -O3 -arch=sm_120 -o nspc_cuda nspc_projection_cuda.cu     # RTX 50xx
//   hipcc -O3 -o nspc_cuda nspc_projection_cuda.cu                 # ROCm
// Verify before believing any timing:
//   ./nspc_cuda --self-check
// Benchmark:
//   ./nspc_cuda --batch 4096 --nodes 80 --states 8 --rounds 40 --restarts 4
// ============================================================================

#if defined(__HIP_PLATFORM_AMD__) || defined(__HIPCC__)
    #include <hip/hip_runtime.h>
    #define cudaError_t              hipError_t
    #define cudaSuccess              hipSuccess
    #define cudaGetErrorString       hipGetErrorString
    #define cudaMalloc               hipMalloc
    #define cudaFree                 hipFree
    #define cudaMemcpy               hipMemcpy
    #define cudaMemset               hipMemset
    #define cudaMemcpyHostToDevice   hipMemcpyHostToDevice
    #define cudaMemcpyDeviceToHost   hipMemcpyDeviceToHost
    #define cudaDeviceSynchronize    hipDeviceSynchronize
    #define cudaEvent_t              hipEvent_t
    #define cudaEventCreate          hipEventCreate
    #define cudaEventRecord          hipEventRecord
    #define cudaEventSynchronize     hipEventSynchronize
    #define cudaEventElapsedTime     hipEventElapsedTime
    #define cudaEventDestroy         hipEventDestroy
    #define cudaDeviceProp           hipDeviceProp_t
    #define cudaGetDeviceProperties  hipGetDeviceProperties
    #define cudaGetLastError         hipGetLastError
#else
    #include <cuda_runtime.h>
#endif

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

namespace nspc {
namespace gpu {

#define NSPC_CHECK(call)                                                        \
    do {                                                                        \
        cudaError_t err__ = (call);                                             \
        if (err__ != cudaSuccess) {                                             \
            std::fprintf(stderr, "GPU error %s at %s:%d\n",                      \
                         cudaGetErrorString(err__), __FILE__, __LINE__);         \
            std::exit(1);                                                       \
        }                                                                       \
    } while (0)

// ------------------------------------------------------------------ layout
// Every index helper is __host__ __device__ so the host self-check computes
// energies through the same addressing the kernels use.
__host__ __device__ inline size_t beliefIndex(int v, int s, int b, int Q, int B) {
    return ((size_t)v * Q + s) * B + b;
}
__host__ __device__ inline size_t tableIndex(int e, int a, int s, int b, int Q, int B) {
    return (((size_t)e * Q + a) * Q + s) * B + b;
}

// ----------------------------------------------------------------- kernels

__global__ void resetLocals(const float* __restrict__ unary,
                            float* __restrict__ local, size_t total) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx < total) local[idx] = unary[idx];
}

// One thread per (edge, state a, instance b), b varying fastest.
// Reads table(e,a,·,b) and the two endpoint belief columns; writes both
// endpoints' accumulators. All reads are coalesced across the batch axis.
__global__ void edgeMessages(const float* __restrict__ beliefs,
                             const float* __restrict__ tables,
                             const int* __restrict__ left,
                             const int* __restrict__ right,
                             float* __restrict__ local,
                             int B, int N, int Q, int E) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    size_t total = (size_t)E * Q * B;
    if (idx >= total) return;

    int b = (int)(idx % B);
    int a = (int)((idx / B) % Q);
    int e = (int)(idx / ((size_t)B * Q));

    const int vl = left[e];      // warp-uniform: broadcast from cache
    const int vr = right[e];

    float to_left = 0.0f;
    float to_right = 0.0f;
    for (int s = 0; s < Q; ++s) {
        to_left  += tables[tableIndex(e, a, s, b, Q, B)] * beliefs[beliefIndex(vr, s, b, Q, B)];
        to_right += tables[tableIndex(e, s, a, b, Q, B)] * beliefs[beliefIndex(vl, s, b, Q, B)];
    }
    atomicAdd(local + beliefIndex(vl, a, b, Q, B), to_left);
    atomicAdd(local + beliefIndex(vr, a, b, Q, B), to_right);
}

// One thread per (node, instance): the softmax over Q is a short sequential
// loop in registers, which is cheaper than a cross-thread reduction and keeps
// every global access coalesced along the batch axis.
__global__ void updateBeliefs(float* __restrict__ beliefs,
                              const float* __restrict__ local,
                              float inv_temp, float damping,
                              int B, int N, int Q) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)N * B) return;
    int b = (int)(idx % B);
    int v = (int)(idx / B);

    float maximum = -INFINITY;
    for (int s = 0; s < Q; ++s) {
        float logit = -local[beliefIndex(v, s, b, Q, B)] * inv_temp;
        if (logit > maximum) maximum = logit;
    }
    float sum = 0.0f;
    for (int s = 0; s < Q; ++s)
        sum += __expf(-local[beliefIndex(v, s, b, Q, B)] * inv_temp - maximum);

    const float inv_sum = 1.0f / sum;
    for (int s = 0; s < Q; ++s) {
        size_t at = beliefIndex(v, s, b, Q, B);
        float preferred = __expf(-local[at] * inv_temp - maximum) * inv_sum;
        beliefs[at] = (1.0f - damping) * beliefs[at] + damping * preferred;
    }
}

// argmax and the unary part of the energy, one thread per (node, instance).
__global__ void argmaxAndUnary(const float* __restrict__ beliefs,
                               const float* __restrict__ unary,
                               int* __restrict__ states,
                               float* __restrict__ energies,
                               int B, int N, int Q) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)N * B) return;
    int b = (int)(idx % B);
    int v = (int)(idx / B);

    int best = 0;
    float best_value = -INFINITY;
    for (int s = 0; s < Q; ++s) {
        float value = beliefs[beliefIndex(v, s, b, Q, B)];
        if (value > best_value) { best_value = value; best = s; }
    }
    states[(size_t)v * B + b] = best;
    atomicAdd(energies + b, unary[beliefIndex(v, best, b, Q, B)]);
}

// pairwise part of the energy, one thread per (edge, instance).
__global__ void pairwiseEnergy(const int* __restrict__ states,
                               const float* __restrict__ tables,
                               const int* __restrict__ left,
                               const int* __restrict__ right,
                               float* __restrict__ energies,
                               int B, int N, int Q, int E) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)E * B) return;
    int b = (int)(idx % B);
    int e = (int)(idx / B);
    int sl = states[(size_t)left[e] * B + b];
    int sr = states[(size_t)right[e] * B + b];
    atomicAdd(energies + b, tables[tableIndex(e, sl, sr, b, Q, B)]);
}

__global__ void keepBest(const float* __restrict__ energies,
                         const int* __restrict__ states,
                         float* __restrict__ best_energies,
                         int* __restrict__ best_states,
                         int B, int N) {
    int b = blockIdx.x * blockDim.x + threadIdx.x;
    if (b >= B) return;
    if (energies[b] < best_energies[b]) {
        best_energies[b] = energies[b];
        for (int v = 0; v < N; ++v)
            best_states[(size_t)v * B + b] = states[(size_t)v * B + b];
    }
}

// -------------------------------------------------------------------- host

struct Problem {
    int batch = 0, nodes = 0, states = 0, edges = 0;
    std::vector<int> left, right;
    std::vector<float> unary;   // SoA: (node, state, batch)
    std::vector<float> tables;  // SoA: (edge, a, s, batch)
};

struct Result {
    std::vector<float> energies;
    std::vector<int> states;    // SoA: (node, batch)
    float milliseconds = 0.0f;
};

static float hostEnergy(const Problem& p, int b, const std::vector<int>& states) {
    const int B = p.batch, Q = p.states;
    float energy = 0.0f;
    for (int v = 0; v < p.nodes; ++v)
        energy += p.unary[beliefIndex(v, states[v], b, Q, B)];
    for (int e = 0; e < p.edges; ++e)
        energy += p.tables[tableIndex(e, states[p.left[e]], states[p.right[e]], b, Q, B)];
    return energy;
}

template <typename Kernel>
static int blockSizeFor(Kernel kernel) {
    int min_grid = 0, block = 256;
#ifdef __CUDACC__
    cudaOccupancyMaxPotentialBlockSize(&min_grid, &block, kernel, 0, 0);
#endif
    (void)kernel;
    return block > 0 ? block : 256;
}

static Result solve(const Problem& p, int rounds, int restarts, float damping,
                    float t_start, float t_end, unsigned seed) {
    const int B = p.batch, N = p.nodes, Q = p.states, E = p.edges;
    const size_t belief_count = (size_t)N * Q * B;
    const size_t table_count = (size_t)E * Q * Q * B;

    float *d_unary, *d_tables, *d_beliefs, *d_local, *d_energies, *d_best_energy;
    int *d_left, *d_right, *d_states, *d_best_states;
    NSPC_CHECK(cudaMalloc(&d_unary, belief_count * sizeof(float)));
    NSPC_CHECK(cudaMalloc(&d_tables, table_count * sizeof(float)));
    NSPC_CHECK(cudaMalloc(&d_beliefs, belief_count * sizeof(float)));
    NSPC_CHECK(cudaMalloc(&d_local, belief_count * sizeof(float)));
    NSPC_CHECK(cudaMalloc(&d_energies, (size_t)B * sizeof(float)));
    NSPC_CHECK(cudaMalloc(&d_best_energy, (size_t)B * sizeof(float)));
    NSPC_CHECK(cudaMalloc(&d_left, (size_t)E * sizeof(int)));
    NSPC_CHECK(cudaMalloc(&d_right, (size_t)E * sizeof(int)));
    NSPC_CHECK(cudaMalloc(&d_states, (size_t)N * B * sizeof(int)));
    NSPC_CHECK(cudaMalloc(&d_best_states, (size_t)N * B * sizeof(int)));

    NSPC_CHECK(cudaMemcpy(d_unary, p.unary.data(), belief_count * sizeof(float), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_tables, p.tables.data(), table_count * sizeof(float), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_left, p.left.data(), (size_t)E * sizeof(int), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_right, p.right.data(), (size_t)E * sizeof(int), cudaMemcpyHostToDevice));

    std::vector<float> infinities((size_t)B, INFINITY);
    NSPC_CHECK(cudaMemcpy(d_best_energy, infinities.data(), (size_t)B * sizeof(float), cudaMemcpyHostToDevice));

    const int reset_block = blockSizeFor(resetLocals);
    const int edge_block = blockSizeFor(edgeMessages);
    const int node_block = blockSizeFor(updateBeliefs);
    const size_t edge_threads = (size_t)E * Q * B;
    const size_t node_threads = (size_t)N * B;
    const size_t pair_threads = (size_t)E * B;
    auto grid = [](size_t threads, int block) {
        return (unsigned)((threads + block - 1) / block);
    };

    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> uniform(0.2f, 1.0f);
    std::vector<float> init(belief_count);

    cudaEvent_t start, stop;
    NSPC_CHECK(cudaEventCreate(&start));
    NSPC_CHECK(cudaEventCreate(&stop));
    NSPC_CHECK(cudaEventRecord(start));

    for (int restart = 0; restart < restarts; ++restart) {
        for (int v = 0; v < N; ++v) {
            for (int b = 0; b < B; ++b) {
                float total = 0.0f;
                for (int s = 0; s < Q; ++s) {
                    float value = uniform(rng);
                    init[beliefIndex(v, s, b, Q, B)] = value;
                    total += value;
                }
                for (int s = 0; s < Q; ++s) init[beliefIndex(v, s, b, Q, B)] /= total;
            }
        }
        NSPC_CHECK(cudaMemcpy(d_beliefs, init.data(), belief_count * sizeof(float), cudaMemcpyHostToDevice));

        for (int r = 0; r < rounds; ++r) {
            float fraction = (rounds > 1) ? (float)r / (float)(rounds - 1) : 0.0f;
            float inv_temp = 1.0f / (t_start * std::pow(t_end / t_start, fraction));

            resetLocals<<<grid(belief_count, reset_block), reset_block>>>(d_unary, d_local, belief_count);
            edgeMessages<<<grid(edge_threads, edge_block), edge_block>>>(
                d_beliefs, d_tables, d_left, d_right, d_local, B, N, Q, E);
            updateBeliefs<<<grid(node_threads, node_block), node_block>>>(
                d_beliefs, d_local, inv_temp, damping, B, N, Q);
            NSPC_CHECK(cudaMemset(d_energies, 0, (size_t)B * sizeof(float)));
            argmaxAndUnary<<<grid(node_threads, node_block), node_block>>>(
                d_beliefs, d_unary, d_states, d_energies, B, N, Q);
            pairwiseEnergy<<<grid(pair_threads, edge_block), edge_block>>>(
                d_states, d_tables, d_left, d_right, d_energies, B, N, Q, E);
            keepBest<<<grid((size_t)B, 256), 256>>>(d_energies, d_states, d_best_energy,
                                                    d_best_states, B, N);
        }
    }

    NSPC_CHECK(cudaEventRecord(stop));
    NSPC_CHECK(cudaEventSynchronize(stop));
    NSPC_CHECK(cudaGetLastError());

    Result result;
    result.energies.resize((size_t)B);
    result.states.resize((size_t)N * B);
    NSPC_CHECK(cudaEventElapsedTime(&result.milliseconds, start, stop));
    NSPC_CHECK(cudaMemcpy(result.energies.data(), d_best_energy, (size_t)B * sizeof(float), cudaMemcpyDeviceToHost));
    NSPC_CHECK(cudaMemcpy(result.states.data(), d_best_states, (size_t)N * B * sizeof(int), cudaMemcpyDeviceToHost));

    cudaFree(d_unary); cudaFree(d_tables); cudaFree(d_beliefs); cudaFree(d_local);
    cudaFree(d_energies); cudaFree(d_best_energy); cudaFree(d_left); cudaFree(d_right);
    cudaFree(d_states); cudaFree(d_best_states);
    cudaEventDestroy(start); cudaEventDestroy(stop);
    return result;
}

static Problem makeProblem(int batch, int nodes, int states, int extra_edges,
                           float clash, unsigned seed) {
    Problem p;
    p.batch = batch; p.nodes = nodes; p.states = states;
    std::mt19937 rng(seed);
    std::uniform_real_distribution<float> uniform(0.0f, 1.0f);

    for (int i = 0; i + 1 < nodes; ++i) { p.left.push_back(i); p.right.push_back(i + 1); }
    for (int k = 0; k < extra_edges; ++k) {
        int i = (int)(uniform(rng) * nodes);
        int j = (int)(uniform(rng) * nodes);
        if (i == j) continue;
        p.left.push_back(i < j ? i : j);
        p.right.push_back(i < j ? j : i);
    }
    p.edges = (int)p.left.size();

    p.unary.assign((size_t)nodes * states * batch, 0.0f);
    for (auto& value : p.unary) value = 0.05f * (uniform(rng) - 0.5f);
    p.tables.assign((size_t)p.edges * states * states * batch, 0.0f);
    for (auto& value : p.tables) value = (uniform(rng) < clash) ? 1.0f : 0.0f;
    return p;
}

// The gate: the energies the device reports must equal the energies its own
// returned states imply, recomputed on the host through the same layout.
static int selfCheck() {
    Problem p = makeProblem(8, 24, 4, 30, 0.5f, 12345u);
    Result r = solve(p, 40, 2, 0.8f, 3.0f, 0.02f, 7u);

    int failures = 0;
    for (int b = 0; b < p.batch; ++b) {
        std::vector<int> states((size_t)p.nodes);
        for (int v = 0; v < p.nodes; ++v) states[v] = r.states[(size_t)v * p.batch + b];
        float recomputed = hostEnergy(p, b, states);
        float gap = std::fabs(recomputed - r.energies[b]);
        bool ok = gap < 1e-2f;
        for (int v = 0; v < p.nodes && ok; ++v)
            ok = states[v] >= 0 && states[v] < p.states;
        if (!ok) ++failures;
        std::printf("instance %d: device %.4f, host %.4f, gap %.2e%s\n",
                    b, r.energies[b], recomputed, gap, ok ? "" : "   <-- FAIL");
    }
    std::printf("%s\n", failures == 0 ? "self-check PASSED" : "self-check FAILED");
    return failures == 0 ? 0 : 1;
}

}  // namespace gpu
}  // namespace nspc

int main(int argc, char** argv) {
    using namespace nspc::gpu;
    int batch = 1024, nodes = 80, states = 8, rounds = 40, restarts = 4, extra = 120;
    bool check = false;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--batch") && i + 1 < argc) batch = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--nodes") && i + 1 < argc) nodes = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--states") && i + 1 < argc) states = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--rounds") && i + 1 < argc) rounds = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--restarts") && i + 1 < argc) restarts = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--extra-edges") && i + 1 < argc) extra = std::atoi(argv[++i]);
    }
    if (check) return selfCheck();

    cudaDeviceProp prop{};
    NSPC_CHECK(cudaGetDeviceProperties(&prop, 0));
    std::printf("device: %s, %.1f GiB, %d SMs, compute %d.%d\n", prop.name,
                prop.totalGlobalMem / (1024.0 * 1024.0 * 1024.0),
                prop.multiProcessorCount, prop.major, prop.minor);

    Problem p = makeProblem(batch, nodes, states, extra, 0.5f, 99u);
    Result warm = solve(p, rounds, 1, 0.8f, 3.0f, 0.02f, 1u);
    (void)warm;
    Result r = solve(p, rounds, restarts, 0.8f, 3.0f, 0.02f, 1u);

    double mean = 0.0;
    for (float e : r.energies) mean += e;
    mean /= p.batch;
    std::printf("batch %d, %d nodes, q=%d, %d edges, %d rounds x %d restarts\n",
                p.batch, p.nodes, p.states, p.edges, rounds, restarts);
    std::printf("total %.2f ms, %.5f ms per instance, mean energy %.3f\n",
                r.milliseconds, r.milliseconds / p.batch, mean);
    return 0;
}
