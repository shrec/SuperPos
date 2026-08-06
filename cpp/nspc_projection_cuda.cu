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
#include <algorithm>
#include <random>
#include <type_traits>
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
__host__ __device__ __forceinline__ size_t beliefIndex(int v, int s, int b, int Q, int B) {
    return ((size_t)v * Q + s) * B + b;
}
__host__ __device__ __forceinline__ size_t tableIndex(int e, int a, int s, int b, int Q, int B) {
    return (((size_t)e * Q + a) * Q + s) * B + b;
}

// ----------------------------------------------------------------- kernels

// One thread per (edge, instance) -- NOT per (edge, state). The previous
// version re-read both endpoint belief columns once for every state `a`, i.e.
// Q times more traffic than necessary. Here each thread loads the two columns
// into registers once and does all Q*Q products from there, so global traffic
// per edge is 2Q belief reads plus the Q*Q table reads that are unavoidable.
// Templating on Q makes every loop bound a compile-time constant, so the
// compiler unrolls them and keeps the accumulators in registers.
template <int Q>
__global__ void edgeMessagesT(const float* __restrict__ beliefs,
                              const float* __restrict__ tables,
                              const int* __restrict__ left,
                              const int* __restrict__ right,
                              float* __restrict__ local,
                              int B, int N, int E) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)E * B) return;

    const int b = (int)(idx % B);
    const int e = (int)(idx / B);
    const int vl = left[e];      // warp-uniform: broadcast from cache
    const int vr = right[e];

    // Address arithmetic written as explicit bases and a walking pointer.
    //
    // VERIFIED, and the verification is the point: this form and the earlier
    // one that called beliefIndex/tableIndex per access compile to *identical*
    // SASS -- 64 IMAD, 201 IADD3, 128 FFMA, 82 LDG, 16 RED in both. nvcc had
    // already hoisted the invariant (v*Q)*B and inlined the helpers; the
    // remaining IMADs are IMAD.WIDE, which is simply how 64-bit addressing is
    // encoded, not redundant index math. So this rewrite bought nothing and is
    // kept only because it states the memory pattern explicitly.
    //
    // The compiler did NOT do everything on its own, though: the FFMA count is
    // exactly 2*Q*Q with no spills only because Q is a compile-time template
    // parameter and the loops carry #pragma unroll. That part needed the help.
    // The rule this supports is not "trust the compiler" or "distrust it" but
    // "check the SASS" -- it had already won one of these arguments and lost
    // the other.
    const float* __restrict__ t = tables + ((size_t)e * Q * Q) * B + b;
    const float* __restrict__ pl = beliefs + ((size_t)vl * Q) * B + b;
    const float* __restrict__ pr = beliefs + ((size_t)vr * Q) * B + b;
    float* __restrict__ ol = local + ((size_t)vl * Q) * B + b;
    float* __restrict__ or_ = local + ((size_t)vr * Q) * B + b;

    float bl[Q], br[Q], to_left[Q], to_right[Q];
#pragma unroll
    for (int s = 0; s < Q; ++s) {
        bl[s] = pl[(size_t)s * B];
        br[s] = pr[(size_t)s * B];
        to_left[s] = 0.0f;
        to_right[s] = 0.0f;
    }

    // table(e, a, s, b) with b varying fastest: each read is coalesced across
    // the warp, and the walk is a single add per element.
#pragma unroll
    for (int a = 0; a < Q; ++a) {
#pragma unroll
        for (int s = 0; s < Q; ++s) {
            const float w = *t;
            t += B;
            to_left[a] = __fmaf_rn(w, br[s], to_left[a]);
            to_right[s] = __fmaf_rn(w, bl[a], to_right[s]);
        }
    }

#pragma unroll
    for (int a = 0; a < Q; ++a) {
        atomicAdd(ol + (size_t)a * B, to_left[a]);
        atomicAdd(or_ + (size_t)a * B, to_right[a]);
    }
}

// One thread per (node, instance). Each energy value is read from global
// memory exactly once into a register; the previous version re-read
// local+unary for the max pass, the sum pass and the write pass. The max is
// branchless via fmaxf, and templating on Q unrolls every loop.
template <int Q>
__global__ void updateBeliefsT(float* __restrict__ beliefs,
                               const float* __restrict__ local,
                               const float* __restrict__ unary,
                               float inv_temp, float damping,
                               int B, int N) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)N * B) return;
    const int b = (int)(idx % B);
    const int v = (int)(idx / B);

    // one base multiply per thread; the state axis is a stride of B floats
    const size_t base = ((size_t)v * Q) * B + b;
    const float* __restrict__ pl = local + base;
    const float* __restrict__ pu = unary + base;
    float* __restrict__ pb = beliefs + base;

    float logit[Q];
    float maximum = -INFINITY;
#pragma unroll
    for (int s = 0; s < Q; ++s) {
        const size_t at = (size_t)s * B;
        logit[s] = -(pl[at] + pu[at]) * inv_temp;
        maximum = fmaxf(maximum, logit[s]);          // branchless
    }

    float sum = 0.0f;
#pragma unroll
    for (int s = 0; s < Q; ++s) {
        logit[s] = __expf(logit[s] - maximum);
        sum += logit[s];
    }

    const float scale = damping / sum;
    const float keep = 1.0f - damping;
#pragma unroll
    for (int s = 0; s < Q; ++s) {
        const size_t at = (size_t)s * B;
        pb[at] = __fmaf_rn(keep, pb[at], scale * logit[s]);
    }
}

// ============================================================================
// Baseline: simulated annealing on GPU
// ============================================================================
// Included so the parallelism comparison is measured on the same device, the
// same instances and the same clock rather than argued from structure. One
// thread owns one instance and runs a single-flip Metropolis chain: that is the
// only parallelism single-flip search has, because every proposal is evaluated
// against the state the previous proposal wrote.
//
// The accept/reject test is a genuine data-dependent branch, so warps diverge.
// That is not a flaw in this implementation, it is the algorithm, and it is the
// property the profiler is meant to expose.

__device__ __forceinline__ unsigned xorshift32(unsigned& state) {
    state ^= state << 13; state ^= state >> 17; state ^= state << 5;
    return state;
}
__device__ __forceinline__ float unitFloat(unsigned& state) {
    return (xorshift32(state) >> 8) * (1.0f / 16777216.0f);
}

template <int Q>
__global__ void annealKernel(int* __restrict__ states,
                             const float* __restrict__ unary,
                             const float* __restrict__ tables,
                             const int* __restrict__ row_start,
                             const int* __restrict__ nbr_edge,
                             const int* __restrict__ nbr_node,
                             const unsigned char* __restrict__ nbr_is_left,
                             float t_start, float t_end,
                             int B, int N, int sweeps, unsigned seed) {
    int b = blockIdx.x * blockDim.x + threadIdx.x;
    if (b >= B) return;
    unsigned rng = seed ^ (unsigned)(b * 2654435761u);

    for (int v = 0; v < N; ++v)
        states[(size_t)v * B + b] = (int)(unitFloat(rng) * Q) % Q;

    for (int sweep = 0; sweep < sweeps; ++sweep) {
        const float fraction = (sweeps > 1) ? (float)sweep / (float)(sweeps - 1) : 0.0f;
        const float inv_t = 1.0f / (t_start * __powf(t_end / t_start, fraction));

        for (int v = 0; v < N; ++v) {
            const int current = states[(size_t)v * B + b];
            int proposed = (int)(unitFloat(rng) * (Q - 1));
            proposed += (proposed >= current) ? 1 : 0;

            float delta = unary[beliefIndex(v, proposed, b, Q, B)]
                        - unary[beliefIndex(v, current, b, Q, B)];
            const int begin = row_start[v], end = row_start[v + 1];
            for (int k = begin; k < end; ++k) {
                const int e = nbr_edge[k];
                const int su = states[(size_t)nbr_node[k] * B + b];
                if (nbr_is_left[k]) {
                    delta += tables[tableIndex(e, proposed, su, b, Q, B)]
                           - tables[tableIndex(e, current, su, b, Q, B)];
                } else {
                    delta += tables[tableIndex(e, su, proposed, b, Q, B)]
                           - tables[tableIndex(e, su, current, b, Q, B)];
                }
            }
            // the data-dependent branch that defines single-flip search
            if (delta <= 0.0f || unitFloat(rng) < __expf(-delta * inv_t))
                states[(size_t)v * B + b] = proposed;
        }
    }
}

// ---------------------------------------------------------------- fused path
// The scatter version writes 2*Q atomicAdds per (edge, instance); at batch
// 65536 that is ~200M read-modify-writes per round, roughly a third of all
// memory traffic. This variant removes them entirely: one thread owns a node,
// gathers over its incident edges through a CSR index, and does the softmax and
// belief write in the same kernel -- no accumulator buffer, no atomics, and
// three launches per round collapse into one.
//
// The trade is that every table is read from both of its endpoints instead of
// once, so table traffic doubles. Whether that is a win is decided by
// measurement, not by argument: --fused runs this path.
template <int Q>
__global__ void fusedRoundT(const float* __restrict__ beliefs_in,
                            float* __restrict__ beliefs_out,
                            const float* __restrict__ tables,
                            const float* __restrict__ unary,
                            const int* __restrict__ row_start,
                            const int* __restrict__ nbr_edge,
                            const int* __restrict__ nbr_node,
                            const unsigned char* __restrict__ nbr_is_left,
                            float inv_temp, float damping, int B, int N) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)N * B) return;
    const int b = (int)(idx % B);
    const int v = (int)(idx / B);

    float acc[Q];
#pragma unroll
    for (int a = 0; a < Q; ++a) acc[a] = unary[beliefIndex(v, a, b, Q, B)];

    const int begin = row_start[v];      // warp-uniform
    const int end = row_start[v + 1];
    for (int k = begin; k < end; ++k) {
        const int e = nbr_edge[k];
        const int u = nbr_node[k];
        const bool v_is_left = nbr_is_left[k];

        float nb[Q];
#pragma unroll
        for (int s = 0; s < Q; ++s) nb[s] = beliefs_in[beliefIndex(u, s, b, Q, B)];

#pragma unroll
        for (int a = 0; a < Q; ++a) {
            float sum = 0.0f;
#pragma unroll
            for (int s = 0; s < Q; ++s) {
                // v on the left reads row a, on the right reads column a
                const float w = v_is_left ? tables[tableIndex(e, a, s, b, Q, B)]
                                          : tables[tableIndex(e, s, a, b, Q, B)];
                sum = __fmaf_rn(w, nb[s], sum);
            }
            acc[a] += sum;
        }
    }

    float logit[Q];
    float maximum = -INFINITY;
#pragma unroll
    for (int a = 0; a < Q; ++a) {
        logit[a] = -acc[a] * inv_temp;
        maximum = fmaxf(maximum, logit[a]);
    }
    float total = 0.0f;
#pragma unroll
    for (int a = 0; a < Q; ++a) {
        logit[a] = __expf(logit[a] - maximum);
        total += logit[a];
    }
    const float scale = damping / total;
    const float keep = 1.0f - damping;
#pragma unroll
    for (int a = 0; a < Q; ++a) {
        const size_t at = beliefIndex(v, a, b, Q, B);
        beliefs_out[at] = __fmaf_rn(keep, beliefs_in[at], scale * logit[a]);
    }
}

// argmax + unary energy, one thread per (node, instance). Branchless select
// and one global read per value.
template <int Q>
__global__ void argmaxAndUnaryT(const float* __restrict__ beliefs,
                                const float* __restrict__ unary,
                                int* __restrict__ states,
                                float* __restrict__ energies,
                                int B, int N) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)N * B) return;
    const int b = (int)(idx % B);
    const int v = (int)(idx / B);

    int best = 0;
    float best_value = -INFINITY;
#pragma unroll
    for (int s = 0; s < Q; ++s) {
        const float value = beliefs[beliefIndex(v, s, b, Q, B)];
        const bool take = value > best_value;
        best_value = fmaxf(best_value, value);
        best = take ? s : best;                     // predicated, no divergence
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

// Splitting the "keep the better solution" step in two keeps both halves
// parallel: the original looped over N inside a B-thread kernel, which left
// the machine almost entirely idle.
__global__ void markImproved(const float* __restrict__ energies,
                             float* __restrict__ best_energies,
                             unsigned char* __restrict__ improved, int B) {
    int b = blockIdx.x * blockDim.x + threadIdx.x;
    if (b >= B) return;
    bool better = energies[b] < best_energies[b];
    improved[b] = better ? 1 : 0;
    if (better) best_energies[b] = energies[b];
}

__global__ void copyImproved(const int* __restrict__ states,
                             const unsigned char* __restrict__ improved,
                             int* __restrict__ best_states, int B, int N) {
    size_t idx = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= (size_t)N * B) return;
    if (improved[idx % B]) best_states[idx] = states[idx];
}

// Compile-time Q keeps every loop bound constant so the templates above
// unroll and hold their accumulators in registers. The dispatch turns the
// runtime q into a compile-time constant; only the sizes this solver
// actually runs are instantiated, and anything else is rejected rather than
// silently taking a slow path.
template <typename Launch>
static inline void dispatchQ(int q, Launch&& launch) {
    switch (q) {
        case 2:  launch(std::integral_constant<int, 2>{});  break;
        case 3:  launch(std::integral_constant<int, 3>{});  break;
        case 4:  launch(std::integral_constant<int, 4>{});  break;
        case 6:  launch(std::integral_constant<int, 6>{});  break;
        case 8:  launch(std::integral_constant<int, 8>{});  break;
        case 12: launch(std::integral_constant<int, 12>{}); break;
        case 16: launch(std::integral_constant<int, 16>{}); break;
        default:
            std::fprintf(stderr, "unsupported q=%d (add it to dispatchQ)", q);
            std::exit(1);
    }
}

// -------------------------------------------------------------------- host

struct Problem {
    int batch = 0, nodes = 0, states = 0, edges = 0;
    std::vector<int> left, right;
    std::vector<float> unary;   // SoA: (node, state, batch)
    std::vector<float> tables;  // SoA: (edge, a, s, batch)
};

// CSR neighbour index: for each node, the incident edges, the node at the
// other end, and which side this node sits on. Built once, uploaded once --
// an invariant kept out of the hot path.
struct Neighbours {
    std::vector<int> row_start, edge, node;
    std::vector<unsigned char> is_left;
};

static Neighbours buildNeighbours(const Problem& p) {
    Neighbours nb;
    std::vector<int> degree((size_t)p.nodes + 1, 0);
    for (int e = 0; e < p.edges; ++e) { ++degree[p.left[e]]; ++degree[p.right[e]]; }
    nb.row_start.assign((size_t)p.nodes + 1, 0);
    for (int v = 0; v < p.nodes; ++v) nb.row_start[v + 1] = nb.row_start[v] + degree[v];
    const int total = nb.row_start[p.nodes];
    nb.edge.assign((size_t)total, 0);
    nb.node.assign((size_t)total, 0);
    nb.is_left.assign((size_t)total, 0);
    std::vector<int> cursor(nb.row_start.begin(), nb.row_start.end() - 1);
    for (int e = 0; e < p.edges; ++e) {
        int at = cursor[p.left[e]]++;
        nb.edge[at] = e; nb.node[at] = p.right[e]; nb.is_left[at] = 1;
        at = cursor[p.right[e]]++;
        nb.edge[at] = e; nb.node[at] = p.left[e]; nb.is_left[at] = 0;
    }
    return nb;
}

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

static Result solve(const Problem& p, int rounds, int restarts, float damping,
                    float t_start, float t_end, unsigned seed, int energy_every = 1, bool fused = false) {
    const int B = p.batch, N = p.nodes, Q = p.states, E = p.edges;
    const size_t belief_count = (size_t)N * Q * B;
    const size_t table_count = (size_t)E * Q * Q * B;

    float *d_unary, *d_tables, *d_beliefs, *d_local, *d_energies, *d_best_energy;
    int *d_left, *d_right, *d_states, *d_best_states;
    unsigned char* d_improved;
    float* d_beliefs_next = nullptr;
    int *d_row_start = nullptr, *d_nbr_edge = nullptr, *d_nbr_node = nullptr;
    unsigned char* d_nbr_is_left = nullptr;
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
    NSPC_CHECK(cudaMalloc(&d_improved, (size_t)B * sizeof(unsigned char)));

    Neighbours nb;
    if (fused) {
        nb = buildNeighbours(p);
        NSPC_CHECK(cudaMalloc(&d_beliefs_next, belief_count * sizeof(float)));
        NSPC_CHECK(cudaMalloc(&d_row_start, nb.row_start.size() * sizeof(int)));
        NSPC_CHECK(cudaMalloc(&d_nbr_edge, nb.edge.size() * sizeof(int)));
        NSPC_CHECK(cudaMalloc(&d_nbr_node, nb.node.size() * sizeof(int)));
        NSPC_CHECK(cudaMalloc(&d_nbr_is_left, nb.is_left.size() * sizeof(unsigned char)));
        NSPC_CHECK(cudaMemcpy(d_row_start, nb.row_start.data(), nb.row_start.size() * sizeof(int), cudaMemcpyHostToDevice));
        NSPC_CHECK(cudaMemcpy(d_nbr_edge, nb.edge.data(), nb.edge.size() * sizeof(int), cudaMemcpyHostToDevice));
        NSPC_CHECK(cudaMemcpy(d_nbr_node, nb.node.data(), nb.node.size() * sizeof(int), cudaMemcpyHostToDevice));
        NSPC_CHECK(cudaMemcpy(d_nbr_is_left, nb.is_left.data(), nb.is_left.size() * sizeof(unsigned char), cudaMemcpyHostToDevice));
    }

    NSPC_CHECK(cudaMemcpy(d_unary, p.unary.data(), belief_count * sizeof(float), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_tables, p.tables.data(), table_count * sizeof(float), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_left, p.left.data(), (size_t)E * sizeof(int), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_right, p.right.data(), (size_t)E * sizeof(int), cudaMemcpyHostToDevice));

    std::vector<float> infinities((size_t)B, INFINITY);
    NSPC_CHECK(cudaMemcpy(d_best_energy, infinities.data(), (size_t)B * sizeof(float), cudaMemcpyHostToDevice));

    const int edge_block = 256;
    const int node_block = 256;
    const size_t edge_threads = (size_t)E * B;   // one thread per (edge, instance)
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

            if (fused) {
                dispatchQ(Q, [&](auto q) {
                    constexpr int QC = decltype(q)::value;
                    fusedRoundT<QC><<<grid(node_threads, node_block), node_block>>>(
                        d_beliefs, d_beliefs_next, d_tables, d_unary, d_row_start,
                        d_nbr_edge, d_nbr_node, d_nbr_is_left, inv_temp, damping, B, N);
                });
                std::swap(d_beliefs, d_beliefs_next);
            } else {
                NSPC_CHECK(cudaMemset(d_local, 0, belief_count * sizeof(float)));
                dispatchQ(Q, [&](auto q) {
                    constexpr int QC = decltype(q)::value;
                    edgeMessagesT<QC><<<grid(edge_threads, edge_block), edge_block>>>(
                        d_beliefs, d_tables, d_left, d_right, d_local, B, N, E);
                    updateBeliefsT<QC><<<grid(node_threads, node_block), node_block>>>(
                        d_beliefs, d_local, d_unary, inv_temp, damping, B, N);
                });
            }

            // Scoring costs four of the six launches and its atomics contend
            // heavily, so it runs on an interval rather than every round. The
            // final round of every restart is always scored, so the returned
            // best is never worse than the round-by-round version would find
            // at the same schedule endpoints.
            bool score = ((r + 1) % energy_every == 0) || (r == rounds - 1);
            if (score) {
                NSPC_CHECK(cudaMemset(d_energies, 0, (size_t)B * sizeof(float)));
                dispatchQ(Q, [&](auto q) {
                    constexpr int QC = decltype(q)::value;
                    argmaxAndUnaryT<QC><<<grid(node_threads, node_block), node_block>>>(
                        d_beliefs, d_unary, d_states, d_energies, B, N);
                });
                pairwiseEnergy<<<grid(pair_threads, edge_block), edge_block>>>(
                    d_states, d_tables, d_left, d_right, d_energies, B, N, Q, E);
                markImproved<<<grid((size_t)B, 256), 256>>>(
                    d_energies, d_best_energy, d_improved, B);
                copyImproved<<<grid(node_threads, node_block), node_block>>>(
                    d_states, d_improved, d_best_states, B, N);
            }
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
    cudaFree(d_states); cudaFree(d_best_states); cudaFree(d_improved);
    if (fused) {
        cudaFree(d_beliefs_next); cudaFree(d_row_start);
        cudaFree(d_nbr_edge); cudaFree(d_nbr_node); cudaFree(d_nbr_is_left);
    }
    cudaEventDestroy(start); cudaEventDestroy(stop);
    return result;
}

static Result solveAnneal(const Problem& p, int sweeps, unsigned seed) {
    const int B = p.batch, N = p.nodes, Q = p.states, E = p.edges;
    const size_t belief_count = (size_t)N * Q * B;
    const size_t table_count = (size_t)E * Q * Q * B;
    Neighbours nb = buildNeighbours(p);

    float *d_unary, *d_tables;
    int *d_states, *d_row_start, *d_nbr_edge, *d_nbr_node;
    unsigned char* d_nbr_is_left;
    NSPC_CHECK(cudaMalloc(&d_unary, belief_count * sizeof(float)));
    NSPC_CHECK(cudaMalloc(&d_tables, table_count * sizeof(float)));
    NSPC_CHECK(cudaMalloc(&d_states, (size_t)N * B * sizeof(int)));
    NSPC_CHECK(cudaMalloc(&d_row_start, nb.row_start.size() * sizeof(int)));
    NSPC_CHECK(cudaMalloc(&d_nbr_edge, nb.edge.size() * sizeof(int)));
    NSPC_CHECK(cudaMalloc(&d_nbr_node, nb.node.size() * sizeof(int)));
    NSPC_CHECK(cudaMalloc(&d_nbr_is_left, nb.is_left.size() * sizeof(unsigned char)));
    NSPC_CHECK(cudaMemcpy(d_unary, p.unary.data(), belief_count * sizeof(float), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_tables, p.tables.data(), table_count * sizeof(float), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_row_start, nb.row_start.data(), nb.row_start.size() * sizeof(int), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_nbr_edge, nb.edge.data(), nb.edge.size() * sizeof(int), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_nbr_node, nb.node.data(), nb.node.size() * sizeof(int), cudaMemcpyHostToDevice));
    NSPC_CHECK(cudaMemcpy(d_nbr_is_left, nb.is_left.data(), nb.is_left.size() * sizeof(unsigned char), cudaMemcpyHostToDevice));

    cudaEvent_t start, stop;
    NSPC_CHECK(cudaEventCreate(&start));
    NSPC_CHECK(cudaEventCreate(&stop));
    NSPC_CHECK(cudaEventRecord(start));
    dispatchQ(Q, [&](auto q) {
        constexpr int QC = decltype(q)::value;
        annealKernel<QC><<<(B + 255) / 256, 256>>>(
            d_states, d_unary, d_tables, d_row_start, d_nbr_edge, d_nbr_node,
            d_nbr_is_left, 2.0f, 0.02f, B, N, sweeps, seed);
    });
    NSPC_CHECK(cudaEventRecord(stop));
    NSPC_CHECK(cudaEventSynchronize(stop));
    NSPC_CHECK(cudaGetLastError());

    Result result;
    result.states.resize((size_t)N * B);
    result.energies.resize((size_t)B);
    NSPC_CHECK(cudaEventElapsedTime(&result.milliseconds, start, stop));
    NSPC_CHECK(cudaMemcpy(result.states.data(), d_states, (size_t)N * B * sizeof(int), cudaMemcpyDeviceToHost));
    for (int b = 0; b < B; ++b) {
        std::vector<int> st((size_t)N);
        for (int v = 0; v < N; ++v) st[v] = result.states[(size_t)v * B + b];
        result.energies[b] = hostEnergy(p, b, st);
    }

    cudaFree(d_unary); cudaFree(d_tables); cudaFree(d_states); cudaFree(d_row_start);
    cudaFree(d_nbr_edge); cudaFree(d_nbr_node); cudaFree(d_nbr_is_left);
    cudaEventDestroy(start);
    cudaEventDestroy(stop);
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
static int selfCheck(bool fused) {
    Problem p = makeProblem(8, 24, 4, 30, 0.5f, 12345u);
    Result r = solve(p, 40, 2, 0.8f, 3.0f, 0.02f, 7u, 1, fused);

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
    int energy_every = 10;   // scoring interval; the last round is always scored
    bool fused = false;
    bool anneal = false;
    int sweeps = 90;
    bool check = false;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--batch") && i + 1 < argc) batch = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--nodes") && i + 1 < argc) nodes = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--states") && i + 1 < argc) states = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--rounds") && i + 1 < argc) rounds = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--restarts") && i + 1 < argc) restarts = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--extra-edges") && i + 1 < argc) extra = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--energy-every") && i + 1 < argc) energy_every = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--fused")) fused = true;
        else if (!std::strcmp(argv[i], "--anneal")) anneal = true;
        else if (!std::strcmp(argv[i], "--sweeps") && i + 1 < argc) sweeps = std::atoi(argv[++i]);
    }
    if (check) return selfCheck(fused);

    cudaDeviceProp prop{};
    NSPC_CHECK(cudaGetDeviceProperties(&prop, 0));
    std::printf("device: %s, %.1f GiB, %d SMs, compute %d.%d\n", prop.name,
                prop.totalGlobalMem / (1024.0 * 1024.0 * 1024.0),
                prop.multiProcessorCount, prop.major, prop.minor);

    Problem p = makeProblem(batch, nodes, states, extra, 0.5f, 99u);
    if (anneal) {
        Result w = solveAnneal(p, sweeps, 1u); (void)w;
        Result sa = solveAnneal(p, sweeps, 1u);
        double mean = 0.0;
        for (float e : sa.energies) mean += e;
        mean /= p.batch;
        std::printf("anneal: batch %d, %d sweeps, total %.2f ms, %.5f ms per instance, mean energy %.3f\n",
                    p.batch, sweeps, sa.milliseconds, sa.milliseconds / p.batch, mean);
        return 0;
    }
    Result warm = solve(p, rounds, 1, 0.8f, 3.0f, 0.02f, 1u, energy_every, fused);
    (void)warm;
    Result r = solve(p, rounds, restarts, 0.8f, 3.0f, 0.02f, 1u, energy_every, fused);

    double mean = 0.0;
    for (float e : r.energies) mean += e;
    mean /= p.batch;
    std::printf("batch %d, %d nodes, q=%d, %d edges, %d rounds x %d restarts\n",
                p.batch, p.nodes, p.states, p.edges, rounds, restarts);
    std::printf("total %.2f ms, %.5f ms per instance, mean energy %.3f\n",
                r.milliseconds, r.milliseconds / p.batch, mean);
    return 0;
}
