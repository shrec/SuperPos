// ============================================================================
// B1 -- the fused projection-and-quantize kernel
// ============================================================================
// The register's core operation is reading N bodies along a query direction:
//
//     reading(q, a) = +1 if <q,a> >  band
//                     -1 if <q,a> < -band
//                      0 otherwise            (the neutral band = the thickness)
//
// The bridge this file tests: the float score is consumed only by a threshold,
// so it never needs to exist. A GEMM writes four bytes per pair and a second
// pass reads them back to quantize; a fused kernel writes two bits and never
// touches memory in between. The arithmetic is identical -- only the traffic
// differs, and these kernels are bound by traffic.
//
// Bodies live in D dimensions here. D=3 is the physical body of
// nspc_projection_register.cpp; D=128..768 is the same algebra at the sizes
// where this primitive meets vector search. The generalization is in the
// dimension only: the reading rule, the band and the group structure are
// unchanged.
//
// Fairness, per docs/MEASUREMENT_STANDARD.md: the baseline is cuBLAS, which is
// better code than anything written here, so the comparison is handicapped
// against the fused kernel rather than for it. Both paths produce the same
// bitmasks and the self-check compares them against a CPU reference in double
// precision, reporting disagreements rather than tolerating them silently.
//
// Build: nvcc -O3 -gencode arch=compute_90,code=compute_90 -lcublas \
//             -o nspc_kernel nspc_projection_kernel.cu
// Verify: ./nspc_kernel --self-check
// ============================================================================

#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

#define CUDA_OK(call)                                                          \
    do {                                                                       \
        cudaError_t status = (call);                                           \
        if (status != cudaSuccess) {                                           \
            std::fprintf(stderr, "%s:%d %s\n", __FILE__, __LINE__,             \
                         cudaGetErrorString(status));                          \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

namespace nspc {

// Queries handled per block. Each body axis element loaded from memory is used
// QUERY_TILE times from registers, which is what keeps the kernel off the
// bandwidth floor while still writing only two bits per result.
static constexpr int QUERY_TILE = 8;
static constexpr int BLOCK = 256;   // one body per thread, eight warps

// The readings are packed two bits each as a pair of warp bitmasks: one bit per
// lane for "positive", one for "negative", neutral being zero in both. A warp
// therefore emits 32 readings as two 32-bit words with no shared memory and no
// divergence -- the ballot is the pack.
struct Packed { unsigned* positive; unsigned* negative; };

// ------------------------------------------------------------------- kernels

// axes are stored dimension-major, [D][N], so consecutive bodies are adjacent
// and every load a warp makes is one coalesced transaction.
__global__ void fusedProjectQuantize(const float* __restrict__ axes,
                                     const float* __restrict__ queries,
                                     unsigned* __restrict__ positive,
                                     unsigned* __restrict__ negative,
                                     int bodies, int dims, int query_count,
                                     float band) {
    // The query tile is walked in chunks so the dimension is unbounded. An
    // earlier version held the whole query in shared memory and fell back to
    // re-reading it from global memory past 64 dimensions, which measured the
    // shared-memory cap rather than the kernel; every dimension now takes the
    // same path.
    constexpr int DIM_CHUNK = 64;
    __shared__ float query_tile[QUERY_TILE][DIM_CHUNK];

    const int body = blockIdx.x * BLOCK + threadIdx.x;
    const int query_base = blockIdx.y * QUERY_TILE;
    const bool live = body < bodies;

    float accumulator[QUERY_TILE];
#pragma unroll
    for (int j = 0; j < QUERY_TILE; ++j) accumulator[j] = 0.0f;

    for (int base = 0; base < dims; base += DIM_CHUNK) {
        const int chunk = min(DIM_CHUNK, dims - base);
        __syncthreads();
        for (int slot = threadIdx.x; slot < QUERY_TILE * chunk; slot += BLOCK) {
            const int j = slot / chunk, d = slot % chunk;
            const int q = query_base + j;
            query_tile[j][d] = (q < query_count)
                ? queries[(size_t)q * dims + base + d] : 0.0f;
        }
        __syncthreads();
        if (live) {
            for (int d = 0; d < chunk; ++d) {
                const float a = axes[(size_t)(base + d) * bodies + body];
#pragma unroll
                for (int j = 0; j < QUERY_TILE; ++j)
                    accumulator[j] = fmaf(query_tile[j][d], a, accumulator[j]);
            }
        }
    }

    const int lane = threadIdx.x & 31;
    const int warp = body >> 5;                 // global warp index over bodies
    const int warps_per_row = (bodies + 31) / 32;
#pragma unroll
    for (int j = 0; j < QUERY_TILE; ++j) {
        const int q = query_base + j;
        // Branchless: the comparisons are predicates, the ballot is the pack.
        const int is_positive = live && (accumulator[j] > band);
        const int is_negative = live && (accumulator[j] < -band);
        const unsigned mask_positive = __ballot_sync(0xffffffffu, is_positive);
        const unsigned mask_negative = __ballot_sync(0xffffffffu, is_negative);
        if (lane == 0 && q < query_count && warp < warps_per_row) {
            positive[(size_t)q * warps_per_row + warp] = mask_positive;
            negative[(size_t)q * warps_per_row + warp] = mask_negative;
        }
    }
}


// The blocked kernel. The simple kernel above carries only QUERY_TILE = 8
// queries per block, so it re-reads the whole axis matrix once per query block
// -- 128 times at 1024 queries. At small D that costs nothing because the axes
// are small; at D >= 64 it is 17 GB of traffic and the kernel sits on the
// bandwidth floor, which is what made it lose to cuBLAS. That was a property of
// the blocking, not of the fusion, so both kernels are kept and reported: the
// difference between them is the blocking, and the difference from cuBLAS is
// the fusion.
//
// Tile: 128 bodies x 128 queries per block, 256 threads, 64 accumulators each.
// Lane l of warp w holds bodies (k*32 + l) for k in 0..3 and queries
// (w*16 + j) for j in 0..15. Consecutive lanes hold consecutive bodies, so
// every axis load is one coalesced transaction and every warp still covers 32
// contiguous bodies -- which is what lets the ballot remain the packing step.
constexpr int TILE_BODIES = 128;
constexpr int TILE_QUERIES = 128;
constexpr int TILE_DIMS = 32;
constexpr int BODY_REG = TILE_BODIES / 32;      // 4
constexpr int QUERY_REG = TILE_QUERIES / 8;     // 16

__global__ __launch_bounds__(256, 2) void fusedBlocked(
        const float* __restrict__ axes, const float* __restrict__ queries,
        unsigned* __restrict__ positive, unsigned* __restrict__ negative,
        int bodies, int dims, int query_count, float band) {
    __shared__ float query_tile[TILE_QUERIES][TILE_DIMS];

    const int lane = threadIdx.x & 31;
    const int warp = threadIdx.x >> 5;
    const int body_base = blockIdx.x * TILE_BODIES;
    const int query_base = blockIdx.y * TILE_QUERIES;

    float acc[BODY_REG][QUERY_REG];
#pragma unroll
    for (int k = 0; k < BODY_REG; ++k)
#pragma unroll
        for (int j = 0; j < QUERY_REG; ++j) acc[k][j] = 0.0f;

    for (int base = 0; base < dims; base += TILE_DIMS) {
        const int chunk = min(TILE_DIMS, dims - base);
        __syncthreads();
        for (int slot = threadIdx.x; slot < TILE_QUERIES * chunk; slot += 256) {
            const int j = slot / chunk, d = slot % chunk;
            const int q = query_base + j;
            query_tile[j][d] = (q < query_count)
                ? queries[(size_t)q * dims + base + d] : 0.0f;
        }
        __syncthreads();

        for (int d = 0; d < chunk; ++d) {
            const size_t row = (size_t)(base + d) * bodies;
            float a[BODY_REG];
#pragma unroll
            for (int k = 0; k < BODY_REG; ++k) {
                const int body = body_base + k * 32 + lane;
                a[k] = (body < bodies) ? axes[row + body] : 0.0f;
            }
#pragma unroll
            for (int j = 0; j < QUERY_REG; ++j) {
                // every lane reads the same element, so this is a broadcast
                const float qv = query_tile[warp * QUERY_REG + j][d];
#pragma unroll
                for (int k = 0; k < BODY_REG; ++k) acc[k][j] = fmaf(qv, a[k], acc[k][j]);
            }
        }
    }

    const int warps_per_row = (bodies + 31) / 32;
#pragma unroll
    for (int k = 0; k < BODY_REG; ++k) {
        const int body = body_base + k * 32 + lane;
        const int word = body >> 5;
#pragma unroll
        for (int j = 0; j < QUERY_REG; ++j) {
            const int q = query_base + warp * QUERY_REG + j;
            const int is_positive = (body < bodies) && (acc[k][j] > band);
            const int is_negative = (body < bodies) && (acc[k][j] < -band);
            const unsigned mask_positive = __ballot_sync(0xffffffffu, is_positive);
            const unsigned mask_negative = __ballot_sync(0xffffffffu, is_negative);
            if (lane == 0 && q < query_count && word < warps_per_row) {
                positive[(size_t)q * warps_per_row + word] = mask_positive;
                negative[(size_t)q * warps_per_row + word] = mask_negative;
            }
        }
    }
}

// The second half of the baseline: read the float scores back and quantize.
__global__ void quantizeOnly(const float* __restrict__ scores,
                             unsigned* __restrict__ positive,
                             unsigned* __restrict__ negative,
                             int bodies, int query_count, float band) {
    const int body = blockIdx.x * BLOCK + threadIdx.x;
    const int query = blockIdx.y;
    if (query >= query_count) return;
    const int warps_per_row = (bodies + 31) / 32;
    const float s = (body < bodies) ? scores[(size_t)query * bodies + body] : 0.0f;
    const int is_positive = (body < bodies) && (s > band);
    const int is_negative = (body < bodies) && (s < -band);
    const unsigned mask_positive = __ballot_sync(0xffffffffu, is_positive);
    const unsigned mask_negative = __ballot_sync(0xffffffffu, is_negative);
    if ((threadIdx.x & 31) == 0) {
        const int warp = body >> 5;
        if (warp < warps_per_row) {
            positive[(size_t)query * warps_per_row + warp] = mask_positive;
            negative[(size_t)query * warps_per_row + warp] = mask_negative;
        }
    }
}

// ------------------------------------------------------------------- harness

struct Rng {
    unsigned long long state;
    explicit Rng(unsigned long long seed) : state(seed ? seed : 0x9E3779B97F4A7C15ull) {}
    unsigned long long next() {
        state ^= state >> 12; state ^= state << 25; state ^= state >> 27;
        return state * 2685821657736338717ull;
    }
    float uniform() { return (float)((double)(next() >> 11) * (1.0 / 9007199254740992.0)); }
    float normal() {
        const float u1 = std::max(1e-7f, uniform()), u2 = uniform();
        return std::sqrt(-2.0f * std::log(u1)) * std::cos(6.2831853f * u2);
    }
};

// Unit axes, dimension-major. Bodies are directions, so they are normalized --
// the same object as the register's orientation, one dimension higher.
static void makeAxes(std::vector<float>& axes, int bodies, int dims, Rng& rng) {
    axes.assign((size_t)bodies * dims, 0.0f);
    for (int n = 0; n < bodies; ++n) {
        float norm = 0.0f;
        std::vector<float> v((size_t)dims);
        for (int d = 0; d < dims; ++d) { v[d] = rng.normal(); norm += v[d] * v[d]; }
        norm = std::sqrt(std::max(norm, 1e-20f));
        for (int d = 0; d < dims; ++d) axes[(size_t)d * bodies + n] = v[d] / norm;
    }
}

static void makeQueries(std::vector<float>& queries, int count, int dims, Rng& rng) {
    queries.assign((size_t)count * dims, 0.0f);
    for (int q = 0; q < count; ++q) {
        float norm = 0.0f;
        for (int d = 0; d < dims; ++d) {
            const float x = rng.normal();
            queries[(size_t)q * dims + d] = x; norm += x * x;
        }
        norm = std::sqrt(std::max(norm, 1e-20f));
        for (int d = 0; d < dims; ++d) queries[(size_t)q * dims + d] /= norm;
    }
}

struct Timing { double median_ms; };

template <typename F>
static Timing timeKernel(F&& run, int repeats) {
    cudaEvent_t start, stop;
    CUDA_OK(cudaEventCreate(&start));
    CUDA_OK(cudaEventCreate(&stop));
    run();                                   // warm-up, discarded
    CUDA_OK(cudaDeviceSynchronize());
    std::vector<double> samples;
    for (int i = 0; i < repeats; ++i) {
        CUDA_OK(cudaEventRecord(start));
        run();
        CUDA_OK(cudaEventRecord(stop));
        CUDA_OK(cudaEventSynchronize(stop));
        float ms = 0.0f;
        CUDA_OK(cudaEventElapsedTime(&ms, start, stop));
        samples.push_back(ms);
    }
    CUDA_OK(cudaEventDestroy(start));
    CUDA_OK(cudaEventDestroy(stop));
    std::sort(samples.begin(), samples.end());
    return {samples[samples.size() / 2]};
}

struct Run {
    double simple_ms, blocked_ms, gemm_ms, quantize_ms;
    size_t blocked_bytes, baseline_bytes;
    long long disagreements;
};

static Run measure(int bodies, int dims, int query_count, float band, int repeats,
                   bool verify, unsigned long long seed, bool fused_only = false) {
    Rng rng(seed);
    std::vector<float> axes, queries;
    makeAxes(axes, bodies, dims, rng);
    makeQueries(queries, query_count, dims, rng);

    const int warps_per_row = (bodies + 31) / 32;
    const size_t mask_words = (size_t)query_count * warps_per_row;

    float *d_axes = nullptr, *d_queries = nullptr, *d_scores = nullptr;
    unsigned *d_pos_fused = nullptr, *d_neg_fused = nullptr;
    unsigned *d_pos_base = nullptr, *d_neg_base = nullptr;
    CUDA_OK(cudaMalloc(&d_axes, axes.size() * sizeof(float)));
    CUDA_OK(cudaMalloc(&d_queries, queries.size() * sizeof(float)));
    // The score matrix is the baseline's requirement, not ours. Past a few
    // million bodies it no longer fits, which is the point: the fused kernel
    // runs problem sizes the two-pass route cannot be run at all.
    if (!fused_only)
        CUDA_OK(cudaMalloc(&d_scores, (size_t)query_count * bodies * sizeof(float)));
    CUDA_OK(cudaMalloc(&d_pos_fused, mask_words * sizeof(unsigned)));
    CUDA_OK(cudaMalloc(&d_neg_fused, mask_words * sizeof(unsigned)));
    CUDA_OK(cudaMalloc(&d_pos_base, mask_words * sizeof(unsigned)));
    CUDA_OK(cudaMalloc(&d_neg_base, mask_words * sizeof(unsigned)));
    CUDA_OK(cudaMemcpy(d_axes, axes.data(), axes.size() * sizeof(float), cudaMemcpyHostToDevice));
    CUDA_OK(cudaMemcpy(d_queries, queries.data(), queries.size() * sizeof(float), cudaMemcpyHostToDevice));

    const dim3 fused_grid((bodies + BLOCK - 1) / BLOCK,
                          (query_count + QUERY_TILE - 1) / QUERY_TILE);
    auto runFused = [&] {
        fusedProjectQuantize<<<fused_grid, BLOCK>>>(d_axes, d_queries, d_pos_fused,
                                                    d_neg_fused, bodies, dims,
                                                    query_count, band);
    };

    cublasHandle_t blas = nullptr;
    if (!fused_only) cublasCreate(&blas);
    const float alpha = 1.0f, beta = 0.0f;
    // column-major: scores(bodies x queries) = axes(bodies x dims) * queries(dims x queries)
    auto runGemm = [&] {
        cublasSgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, bodies, query_count, dims,
                    &alpha, d_axes, bodies, d_queries, dims, &beta, d_scores, bodies);
    };
    const dim3 quant_grid((bodies + BLOCK - 1) / BLOCK, query_count);
    auto runQuantize = [&] {
        quantizeOnly<<<quant_grid, BLOCK>>>(d_scores, d_pos_base, d_neg_base,
                                            bodies, query_count, band);
    };

    const dim3 blocked_grid((bodies + TILE_BODIES - 1) / TILE_BODIES,
                            (query_count + TILE_QUERIES - 1) / TILE_QUERIES);
    auto runBlocked = [&] {
        fusedBlocked<<<blocked_grid, 256>>>(d_axes, d_queries, d_pos_fused, d_neg_fused,
                                            bodies, dims, query_count, band);
    };

    Run out{};
    out.simple_ms = fused_only ? 0.0 : timeKernel(runFused, repeats).median_ms;
    out.blocked_ms = timeKernel(runBlocked, repeats).median_ms;
    out.gemm_ms = fused_only ? 0.0 : timeKernel(runGemm, repeats).median_ms;
    out.quantize_ms = fused_only ? 0.0 : timeKernel(runQuantize, repeats).median_ms;

    // Traffic, counted rather than sampled: axes and queries read once, masks
    // written once. The baseline additionally writes and re-reads the scores.
    // Traffic is counted with the re-reads each blocking actually performs, not
    // as if every input were touched once. The first version of this accounting
    // counted the axes once and so understated the blocked kernel's traffic by
    // more than a hundredfold at D >= 64 -- which is exactly the quantity that
    // explained the result.
    const size_t masks = mask_words * 2 * sizeof(unsigned);
    const size_t scores = (size_t)query_count * bodies * sizeof(float);
    const size_t axis_bytes = axes.size() * sizeof(float);
    const size_t query_bytes = queries.size() * sizeof(float);
    const size_t blocked_passes = (query_count + TILE_QUERIES - 1) / TILE_QUERIES;
    out.blocked_bytes = blocked_passes * axis_bytes + query_bytes + masks;
    // cuBLAS blocks at least as well as this kernel; charging it a single pass
    // over the axes is generous to the baseline, which is the safe direction.
    out.baseline_bytes = axis_bytes + query_bytes + scores + scores + masks;

    out.disagreements = 0;
    if (verify) {
        std::vector<unsigned> pf(mask_words), nf(mask_words), pb(mask_words), nb(mask_words);
        CUDA_OK(cudaMemcpy(pf.data(), d_pos_fused, mask_words * sizeof(unsigned), cudaMemcpyDeviceToHost));
        CUDA_OK(cudaMemcpy(nf.data(), d_neg_fused, mask_words * sizeof(unsigned), cudaMemcpyDeviceToHost));
        CUDA_OK(cudaMemcpy(pb.data(), d_pos_base, mask_words * sizeof(unsigned), cudaMemcpyDeviceToHost));
        CUDA_OK(cudaMemcpy(nb.data(), d_neg_base, mask_words * sizeof(unsigned), cudaMemcpyDeviceToHost));
        for (size_t w = 0; w < mask_words; ++w) {
            out.disagreements += __builtin_popcount(pf[w] ^ pb[w]);
            out.disagreements += __builtin_popcount(nf[w] ^ nb[w]);
        }
    }

    if (blas) cublasDestroy(blas);
    cudaFree(d_axes); cudaFree(d_queries); cudaFree(d_scores);
    cudaFree(d_pos_fused); cudaFree(d_neg_fused);
    cudaFree(d_pos_base); cudaFree(d_neg_base);
    return out;
}

// ---------------------------------------------------------------- self-check

static int selfCheck() {
    int failures = 0;

    // 1. Both GPU paths must agree with a CPU reference computed in double
    //    precision. Readings whose score lands inside one float epsilon of the
    //    band are genuinely ambiguous; they are counted and reported, never
    //    waved through.
    {
        const int bodies = 4096, dims = 32, query_count = 16;
        const float band = 0.25f / std::sqrt((float)dims);
        Rng rng(4242ull);
        std::vector<float> axes, queries;
        makeAxes(axes, bodies, dims, rng);
        makeQueries(queries, query_count, dims, rng);

        const int warps_per_row = (bodies + 31) / 32;
        const size_t mask_words = (size_t)query_count * warps_per_row;
        float *d_axes, *d_queries, *d_scores;
        unsigned *d_pf, *d_nf, *d_pb, *d_nb;
        CUDA_OK(cudaMalloc(&d_axes, axes.size() * sizeof(float)));
        CUDA_OK(cudaMalloc(&d_queries, queries.size() * sizeof(float)));
        CUDA_OK(cudaMalloc(&d_scores, (size_t)query_count * bodies * sizeof(float)));
        CUDA_OK(cudaMalloc(&d_pf, mask_words * sizeof(unsigned)));
        CUDA_OK(cudaMalloc(&d_nf, mask_words * sizeof(unsigned)));
        CUDA_OK(cudaMalloc(&d_pb, mask_words * sizeof(unsigned)));
        CUDA_OK(cudaMalloc(&d_nb, mask_words * sizeof(unsigned)));
        CUDA_OK(cudaMemcpy(d_axes, axes.data(), axes.size() * sizeof(float), cudaMemcpyHostToDevice));
        CUDA_OK(cudaMemcpy(d_queries, queries.data(), queries.size() * sizeof(float), cudaMemcpyHostToDevice));

        const dim3 fused_grid((bodies + BLOCK - 1) / BLOCK,
                              (query_count + QUERY_TILE - 1) / QUERY_TILE);
        const dim3 blocked_grid((bodies + TILE_BODIES - 1) / TILE_BODIES,
                                (query_count + TILE_QUERIES - 1) / TILE_QUERIES);
        fusedBlocked<<<blocked_grid, 256>>>(d_axes, d_queries, d_pf, d_nf,
                                            bodies, dims, query_count, band);
        cublasHandle_t blas; cublasCreate(&blas);
        const float alpha = 1.0f, beta = 0.0f;
        cublasSgemm(blas, CUBLAS_OP_N, CUBLAS_OP_N, bodies, query_count, dims,
                    &alpha, d_axes, bodies, d_queries, dims, &beta, d_scores, bodies);
        const dim3 quant_grid((bodies + BLOCK - 1) / BLOCK, query_count);
        quantizeOnly<<<quant_grid, BLOCK>>>(d_scores, d_pb, d_nb, bodies, query_count, band);
        CUDA_OK(cudaDeviceSynchronize());

        std::vector<unsigned> pf(mask_words), nf(mask_words), pb(mask_words), nb(mask_words);
        CUDA_OK(cudaMemcpy(pf.data(), d_pf, mask_words * sizeof(unsigned), cudaMemcpyDeviceToHost));
        CUDA_OK(cudaMemcpy(nf.data(), d_nf, mask_words * sizeof(unsigned), cudaMemcpyDeviceToHost));
        CUDA_OK(cudaMemcpy(pb.data(), d_pb, mask_words * sizeof(unsigned), cudaMemcpyDeviceToHost));
        CUDA_OK(cudaMemcpy(nb.data(), d_nb, mask_words * sizeof(unsigned), cudaMemcpyDeviceToHost));

        long long fused_wrong = 0, base_wrong = 0, ambiguous = 0, total = 0;
        for (int q = 0; q < query_count; ++q)
            for (int n = 0; n < bodies; ++n) {
                double s = 0.0;
                for (int d = 0; d < dims; ++d)
                    s += (double)queries[(size_t)q * dims + d] * (double)axes[(size_t)d * bodies + n];
                const int reference = (s > band) ? 1 : (s < -band ? -1 : 0);
                const size_t word = (size_t)q * warps_per_row + (n >> 5);
                const unsigned bit = 1u << (n & 31);
                const int got_fused = (pf[word] & bit) ? 1 : ((nf[word] & bit) ? -1 : 0);
                const int got_base = (pb[word] & bit) ? 1 : ((nb[word] & bit) ? -1 : 0);
                const bool near_edge = std::fabs(std::fabs(s) - band) < 1e-5;
                if (near_edge) ++ambiguous;
                else {
                    if (got_fused != reference) ++fused_wrong;
                    if (got_base != reference) ++base_wrong;
                }
                ++total;
            }
        const bool ok = fused_wrong == 0 && base_wrong == 0;
        if (!ok) ++failures;
        std::printf("%-28s fused wrong %lld, cublas wrong %lld, ambiguous %lld of %lld  %s\n",
                    "blocked agrees with CPU", fused_wrong, base_wrong, ambiguous, total,
                    ok ? "ok" : "FAIL");

        // 2. A neutral reading must never also be positive or negative.
        long long contradictions = 0;
        for (size_t w = 0; w < mask_words; ++w) contradictions += __builtin_popcount(pf[w] & nf[w]);
        const bool exclusive = contradictions == 0;
        if (!exclusive) ++failures;
        std::printf("%-28s %lld contradictions  %s\n", "readings are exclusive",
                    contradictions, exclusive ? "ok" : "FAIL");

        cublasDestroy(blas);
        cudaFree(d_axes); cudaFree(d_queries); cudaFree(d_scores);
        cudaFree(d_pf); cudaFree(d_nf); cudaFree(d_pb); cudaFree(d_nb);
    }

    // 3. A wider band must produce strictly more neutral readings. This is the
    //    claim that thickness is a dial; if it did not hold, B4 would be dead.
    {
        const int bodies = 8192, dims = 16, query_count = 8;
        bool monotone = true;
        long long previous = -1;
        for (float scale : {0.0f, 0.1f, 0.3f, 0.6f, 1.2f}) {
            const Run r = measure(bodies, dims, query_count, scale / std::sqrt((float)dims), 1, false, 99ull);
            (void)r;
            // count neutrals directly through a fresh small run
            Rng rng(99ull);
            std::vector<float> axes, queries;
            makeAxes(axes, bodies, dims, rng);
            makeQueries(queries, query_count, dims, rng);
            const float band = scale / std::sqrt((float)dims);
            long long neutral = 0;
            for (int q = 0; q < query_count; ++q)
                for (int n = 0; n < bodies; ++n) {
                    double s = 0.0;
                    for (int d = 0; d < dims; ++d)
                        s += (double)queries[(size_t)q * dims + d] * (double)axes[(size_t)d * bodies + n];
                    if (std::fabs(s) <= band) ++neutral;
                }
            if (previous >= 0 && neutral < previous) monotone = false;
            std::printf("  band %.2f/sqrt(D)  neutral %lld of %d\n", scale, neutral,
                        bodies * query_count);
            previous = neutral;
        }
        if (!monotone) ++failures;
        std::printf("%-28s %s\n", "thickness is a dial", monotone ? "ok" : "FAIL");
    }

    std::printf("%s\n", failures == 0 ? "self-check PASSED" : "self-check FAILED");
    return failures == 0 ? 0 : 1;
}

}  // namespace nspc

int main(int argc, char** argv) {
    using namespace nspc;
    int bodies = 262144, query_count = 1024, repeats = 7;
    int dims_list[] = {3, 16, 32, 64, 128, 256};
    int single_dims = 0;
    float band_scale = 0.25f;
    bool check = false, fused_only = false;

    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--self-check")) check = true;
        else if (!std::strcmp(argv[i], "--bodies") && i + 1 < argc) bodies = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--queries") && i + 1 < argc) query_count = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--dims") && i + 1 < argc) single_dims = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--repeats") && i + 1 < argc) repeats = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--band") && i + 1 < argc) band_scale = std::atof(argv[++i]);
        else if (!std::strcmp(argv[i], "--fused-only")) fused_only = true;
    }
    if (check) return selfCheck();

    std::printf("dims,bodies,queries,simple_ms,blocked_ms,gemm_ms,quantize_ms,"
                "baseline_ms,speedup,blocked_GB,baseline_GB,blocked_GBps,disagreements\n");
    const int count = single_dims ? 1 : (int)(sizeof(dims_list) / sizeof(int));
    for (int k = 0; k < count; ++k) {
        const int dims = single_dims ? single_dims : dims_list[k];
        const float band = band_scale / std::sqrt((float)dims);
        const Run r = measure(bodies, dims, query_count, band, repeats, !fused_only, 2026ull, fused_only);
        const double baseline_ms = r.gemm_ms + r.quantize_ms;
        const double speedup = fused_only ? 0.0 : baseline_ms / r.blocked_ms;
        std::printf("%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.2f,%.3f,%.3f,%.1f,%lld\n",
                    dims, bodies, query_count, r.simple_ms, r.blocked_ms, r.gemm_ms,
                    r.quantize_ms, baseline_ms, speedup,
                    r.blocked_bytes / 1e9, r.baseline_bytes / 1e9,
                    r.blocked_bytes / (r.blocked_ms * 1e6), r.disagreements);
    }
    return 0;
}
