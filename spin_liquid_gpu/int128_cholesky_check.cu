// 100% ZERO-FLOAT EXACT 128-BIT INTEGER CHOLESKY-GERSHGORIN VERIFIER + cuSOLVER Cholesky Proposal
//
// Proves S * A_int - L_int * L_int^T is strictly diagonally dominant (delta = 0) in EXACT
// signed 128-bit integer arithmetic (__int128) with ZERO floating-point operations in the
// verification kernel!
//
// Mathematical guarantee:
//   If S > 0, A_int symmetric integer (d x d), L_int lower-triangular integer (d x d),
//   and for EVERY row i in 0..d-1:
//     E_ii := S * A_int[i, i] - sum_{k=0}^{i} L_int[i, k]^2
//     off_i := sum_{j != i} | S * A_int[i, j] - sum_{k=0}^{min(i,j)} L_int[i, k] * L_int[j, k] |
//     E_ii >= off_i,
//   then E := S * A_int - L_int * L_int^T is diagonally dominant with nonnegative diagonal => E >= 0,
//   hence S * A_int = L_int * L_int^T + E >= 0 => A_int >= 0 (100% exact over R and C!).
//
// Compile:
//   nvcc -O3 -arch=sm_120 -shared -Xcompiler -fPIC spin_liquid_gpu/int128_cholesky_check.cu \
//        -o spin_liquid_gpu/libint128_cholesky.so -lcusolver

#include <cuda_runtime.h>
#include <cusolverDn.h>
#include <cstdint>
#include <cstdio>

// Exact signed 128-bit integer helpers using PTX carry arithmetic (ZERO floating-point ops!)
struct i128 {
    uint64_t lo;
    int64_t hi;
};

__device__ __forceinline__ i128 i128_zero() {
    return {0ULL, 0LL};
}

__device__ __forceinline__ i128 i128_from_i64(int64_t v) {
    return {(uint64_t)v, v < 0 ? -1LL : 0LL};
}

__device__ __forceinline__ i128 i128_mul_i64(int64_t a, int64_t b) {
    uint64_t lo;
    int64_t hi;
    asm("mul.lo.s64 %0, %2, %3;\n\t"
        "mul.hi.s64 %1, %2, %3;"
        : "=l"(lo), "=l"(hi)
        : "l"(a), "l"(b));
    return {lo, hi};
}

__device__ __forceinline__ i128 i128_add(i128 a, i128 b) {
    uint64_t lo;
    int64_t hi;
    asm("add.cc.u64 %0, %2, %4;\n\t"
        "addc.s64 %1, %3, %5;"
        : "=l"(lo), "=l"(hi)
        : "l"(a.lo), "l"(a.hi), "l"(b.lo), "l"(b.hi));
    return {lo, hi};
}

__device__ __forceinline__ i128 i128_sub(i128 a, i128 b) {
    uint64_t lo;
    int64_t hi;
    asm("sub.cc.u64 %0, %2, %4;\n\t"
        "subc.s64 %1, %3, %5;"
        : "=l"(lo), "=l"(hi)
        : "l"(a.lo), "l"(a.hi), "l"(b.lo), "l"(b.hi));
    return {lo, hi};
}

__device__ __forceinline__ i128 i128_abs(i128 a) {
    if (a.hi >= 0) return a;
    return i128_sub(i128_zero(), a);
}

__device__ __forceinline__ void i128_atomic_add(uint64_t* lo_ptr, int64_t* hi_ptr, i128 val) {
    // Non-negative val (used for off-diagonal |E_ij| sums)
    unsigned long long old_lo = atomicAdd((unsigned long long*)lo_ptr, (unsigned long long)val.lo);
    unsigned long long carry = (old_lo + (unsigned long long)val.lo < old_lo) ? 1ULL : 0ULL;
    unsigned long long hi_add = (unsigned long long)val.hi + carry;
    if (hi_add != 0ULL) {
        atomicAdd((unsigned long long*)hi_ptr, hi_add);
    }
}

// Tiled exact 128-bit integer Cholesky-Gershgorin verification kernel!
// Each thread block processes a 16x16 tile of pairs (i, j) with i >= j (lower triangle + diagonal).
// Only upper-triangle tiles (blockIdx.x > blockIdx.y) are skipped cleanly!
// For each (i, j) with i >= j:
//   dot = sum_{k=0}^{j} L[i, k] * L[j, k]    (EXACT 128-bit integer!)
//   e_ij = S * A[i, j] - dot                 (EXACT 128-bit integer!)
//   If i == j: store e_ii into diag_lo[i], diag_hi[i].
//   If i > j:  add |e_ij| to BOTH off_lo[i]/off_hi[i] AND off_lo[j]/off_hi[j]!
//
// Zero floating-point instructions in the entire kernel!
constexpr int TILE = 16;

__global__ void k_verify_int128_cholesky_gershgorin(
    int d,
    int64_t S,
    const int64_t* __restrict__ A,   // d x d row-major exact symmetric integer matrix
    const int64_t* __restrict__ L,   // d x d row-major exact lower-triangular integer matrix
    uint64_t* __restrict__ diag_lo,
    int64_t* __restrict__ diag_hi,
    uint64_t* __restrict__ off_lo,
    int64_t* __restrict__ off_hi
) {
    int bx = blockIdx.x;  // column tile (j)
    int by = blockIdx.y;  // row tile (i)
    if (bx > by) return;  // strictly upper-triangular tile -> skip (symmetry handled by i > j)

    int tx = threadIdx.x;
    int ty = threadIdx.y;
    int i = by * TILE + ty;
    int j = bx * TILE + tx;

    __shared__ int64_t sLi[TILE][TILE + 1];
    __shared__ int64_t sLj[TILE][TILE + 1];

    i128 dot = i128_zero();
    int k_limit = (bx + 1) * TILE;
    if (k_limit > d) k_limit = d;

    for (int k0 = 0; k0 < k_limit; k0 += TILE) {
        // Load sLi[ty][tx] = L[by*TILE + ty, k0 + tx]
        // Load sLj[ty][tx] = L[bx*TILE + ty, k0 + tx]
        int row_i = by * TILE + ty;
        int row_j = bx * TILE + ty;
        int col_k = k0 + tx;
        sLi[ty][tx] = (row_i < d && col_k <= row_i) ? L[(size_t)row_i * (size_t)d + (size_t)col_k] : 0LL;
        sLj[ty][tx] = (row_j < d && col_k <= row_j) ? L[(size_t)row_j * (size_t)d + (size_t)col_k] : 0LL;
        __syncthreads();

        if (i < d && j < d && i >= j) {
            #pragma unroll
            for (int kk = 0; kk < TILE; ++kk) {
                int64_t a = sLi[ty][kk];
                int64_t b = sLj[tx][kk];
                if (a != 0LL && b != 0LL) {
                    dot = i128_add(dot, i128_mul_i64(a, b));
                }
            }
        }
        __syncthreads();
    }

    if (i < d && j < d && i >= j) {
        int64_t aij = A[(size_t)i * (size_t)d + (size_t)j];
        i128 sa = i128_mul_i64(S, aij);
        i128 e = i128_sub(sa, dot);
        if (i == j) {
            diag_lo[i] = e.lo;
            diag_hi[i] = e.hi;
        } else {
            i128 ae = i128_abs(e);
            i128_atomic_add(&off_lo[i], &off_hi[i], ae);
            i128_atomic_add(&off_lo[j], &off_hi[j], ae);
        }
    }
}

extern "C" {

// GPU cuSOLVER Cholesky factorization of a symmetric PD FP64 matrix A (d x d, row-major -> lower triangular in-place!).
// Returns 0 on success, >0 if leading minor k is not positive definite, <0 on CUDA/cuSOLVER error.
int gpu_cholesky_fp64_lower(int d, double* h_A) {
    cusolverDnHandle_t handle = nullptr;
    if (cusolverDnCreate(&handle) != CUSOLVER_STATUS_SUCCESS) return -1;

    size_t bytes = (size_t)d * (size_t)d * sizeof(double);
    double* d_A = nullptr;
    if (cudaMalloc(&d_A, bytes) != cudaSuccess) {
        cusolverDnDestroy(handle);
        return -2;
    }
    if (cudaMemcpy(d_A, h_A, bytes, cudaMemcpyHostToDevice) != cudaSuccess) {
        cudaFree(d_A);
        cusolverDnDestroy(handle);
        return -3;
    }

    // Row-major symmetric A == column-major symmetric A!
    // In column-major, CUBLAS_FILL_MODE_UPPER produces U such that A = U^T U,
    // whose row-major transpose IS the lower-triangular factor L with A = L L^T!!
    int lwork = 0;
    cusolverDnDpotrf_bufferSize(handle, CUBLAS_FILL_MODE_UPPER, d, d_A, d, &lwork);
    double* d_work = nullptr;
    int* d_info = nullptr;
    if (cudaMalloc(&d_work, (size_t)lwork * sizeof(double)) != cudaSuccess ||
        cudaMalloc(&d_info, sizeof(int)) != cudaSuccess) {
        if (d_work) cudaFree(d_work);
        if (d_info) cudaFree(d_info);
        cudaFree(d_A);
        cusolverDnDestroy(handle);
        return -4;
    }

    cusolverStatus_t st = cusolverDnDpotrf(handle, CUBLAS_FILL_MODE_UPPER, d, d_A, d, d_work, lwork, d_info);
    int info = -5;
    cudaMemcpy(&info, d_info, sizeof(int), cudaMemcpyDeviceToHost);
    if (st == CUSOLVER_STATUS_SUCCESS && info == 0) {
        cudaMemcpy(h_A, d_A, bytes, cudaMemcpyDeviceToHost);
    }

    cudaFree(d_work);
    cudaFree(d_info);
    cudaFree(d_A);
    cusolverDnDestroy(handle);
    return (st == CUSOLVER_STATUS_SUCCESS) ? info : -6;
}

// Run 100% ZERO-FLOAT exact 128-bit integer Cholesky-Gershgorin check on GPU!
// Outputs diag_lo[d], diag_hi[d], off_lo[d], off_hi[d] (exact 128-bit integers per row) to host.
int gpu_verify_int128_cholesky_gershgorin(
    int d,
    int64_t S,
    const int64_t* h_A,
    const int64_t* h_L,
    uint64_t* h_diag_lo,
    int64_t* h_diag_hi,
    uint64_t* h_off_lo,
    int64_t* h_off_hi
) {
    size_t mat_bytes = (size_t)d * (size_t)d * sizeof(int64_t);
    size_t vec_bytes = (size_t)d * sizeof(uint64_t);

    int64_t *d_A = nullptr, *d_L = nullptr;
    uint64_t *d_diag_lo = nullptr, *d_off_lo = nullptr;
    int64_t *d_diag_hi = nullptr, *d_off_hi = nullptr;

    if (cudaMalloc(&d_A, mat_bytes) != cudaSuccess) return -1;
    if (cudaMalloc(&d_L, mat_bytes) != cudaSuccess) { cudaFree(d_A); return -2; }
    if (cudaMalloc(&d_diag_lo, vec_bytes) != cudaSuccess ||
        cudaMalloc(&d_diag_hi, vec_bytes) != cudaSuccess ||
        cudaMalloc(&d_off_lo, vec_bytes) != cudaSuccess ||
        cudaMalloc(&d_off_hi, vec_bytes) != cudaSuccess) {
        cudaFree(d_A); cudaFree(d_L);
        if (d_diag_lo) cudaFree(d_diag_lo);
        if (d_diag_hi) cudaFree(d_diag_hi);
        if (d_off_lo) cudaFree(d_off_lo);
        if (d_off_hi) cudaFree(d_off_hi);
        return -3;
    }

    cudaMemcpy(d_A, h_A, mat_bytes, cudaMemcpyHostToDevice);
    cudaMemcpy(d_L, h_L, mat_bytes, cudaMemcpyHostToDevice);
    cudaMemset(d_diag_lo, 0, vec_bytes);
    cudaMemset(d_diag_hi, 0, vec_bytes);
    cudaMemset(d_off_lo, 0, vec_bytes);
    cudaMemset(d_off_hi, 0, vec_bytes);

    dim3 threads(TILE, TILE);
    int grid_n = (d + TILE - 1) / TILE;
    dim3 blocks(grid_n, grid_n);
    k_verify_int128_cholesky_gershgorin<<<blocks, threads>>>(
        d, S, d_A, d_L, d_diag_lo, d_diag_hi, d_off_lo, d_off_hi
    );
    cudaError_t err = cudaDeviceSynchronize();

    cudaMemcpy(h_diag_lo, d_diag_lo, vec_bytes, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_diag_hi, d_diag_hi, vec_bytes, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_off_lo, d_off_lo, vec_bytes, cudaMemcpyDeviceToHost);
    cudaMemcpy(h_off_hi, d_off_hi, vec_bytes, cudaMemcpyDeviceToHost);

    cudaFree(d_A);
    cudaFree(d_L);
    cudaFree(d_diag_lo);
    cudaFree(d_diag_hi);
    cudaFree(d_off_lo);
    cudaFree(d_off_hi);
    return (err == cudaSuccess) ? 0 : -(int)err;
}

}  // extern "C"
