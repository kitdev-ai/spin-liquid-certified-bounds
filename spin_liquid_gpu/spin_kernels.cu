// Ultra-fast CUDA sm_120 (RTX PRO 6000 Blackwell) matrix-free spin-1/2 operator engine
// for S^z = (n mod 2)/2 exact Lanczos and Helmberg-Rendl Spectral Bundle optimization.
//
// Supports:
//   - n <= 21: O(1) flat int32 lookup table in GPU L2/VRAM (8 MB for n=21)
//   - 22 <= n <= 26: O(log dim) binary search on sorted int32 states (10.8 MB for n=24, fits in Blackwell L2!)
//   - Exact FP64 accumulation for bonds (S_i.S_j), dimer2 ((S_i.S_j)(S_k.S_l)),
//     4-ring / 6-ring (P_cyc + P_cyc^{-1}), and dimer3 ((S_a.S_b)(S_c.S_d)(S_e.S_f)).
//   - Zero PCIe transfer GPU Lanczos SpMV + batched P^T O_p P projection!

#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <stdint.h>
#include <stdio.h>

__device__ __forceinline__ int lookup_state(
    uint32_t s,
    const uint32_t* __restrict__ states,
    const int32_t* __restrict__ lut,
    int dim,
    int use_lut
) {
    if (use_lut) {
        return lut[s];
    }
    int lo = 0, hi = dim - 1;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        uint32_t v = states[mid];
        if (v == s) return mid;
        if (v < s) lo = mid + 1;
        else hi = mid - 1;
    }
    return -1;
}

__global__ void k_apply_bonds(
    const uint32_t* __restrict__ states,
    const int32_t* __restrict__ lut,
    int dim, int use_lut, int ncols,
    const int32_t* __restrict__ bi,
    const int32_t* __restrict__ bj,
    const double* __restrict__ w,
    int nbonds,
    const double* __restrict__ X,
    double* __restrict__ Y
) {
    int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= dim) return;
    uint32_t s = states[r];
    double diag = 0.0;
    for (int m = 0; m < nbonds; ++m) {
        double wm = w[m];
        if (wm == 0.0) continue;
        int i = bi[m], j = bj[m];
        uint32_t bit_i = (s >> i) & 1u;
        uint32_t bit_j = (s >> j) & 1u;
        if (bit_i == bit_j) {
            diag += 0.25 * wm;
        } else {
            diag -= 0.25 * wm;
            uint32_t s2 = s ^ ((1u << i) | (1u << j));
            int c = lookup_state(s2, states, lut, dim, use_lut);
            double hw = 0.5 * wm;
            for (int col = 0; col < ncols; ++col) {
                Y[r * ncols + col] += hw * X[c * ncols + col];
            }
        }
    }
    for (int col = 0; col < ncols; ++col) {
        Y[r * ncols + col] += diag * X[r * ncols + col];
    }
}

__global__ void k_apply_dimer2(
    const uint32_t* __restrict__ states,
    const int32_t* __restrict__ lut,
    int dim, int use_lut, int ncols,
    const int32_t* __restrict__ di,
    const int32_t* __restrict__ dj,
    const int32_t* __restrict__ dk,
    const int32_t* __restrict__ dl,
    const double* __restrict__ w,
    int nterms,
    const double* __restrict__ X,
    double* __restrict__ Y
) {
    int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= dim) return;
    uint32_t s = states[r];
    double diag = 0.0;
    for (int m = 0; m < nterms; ++m) {
        double wm = w[m];
        if (wm == 0.0) continue;
        int i = di[m], j = dj[m], k = dk[m], l = dl[m];
        int same1 = (((s >> i) & 1u) == ((s >> j) & 1u));
        int same2 = (((s >> k) & 1u) == ((s >> l) & 1u));
        double d1 = same1 ? 0.25 : -0.25;
        double d2 = same2 ? 0.25 : -0.25;
        diag += wm * d1 * d2;
        uint32_t m1 = (1u << i) | (1u << j);
        uint32_t m2 = (1u << k) | (1u << l);
        if (!same1) {
            int c1 = lookup_state(s ^ m1, states, lut, dim, use_lut);
            double f1 = wm * 0.5 * d2;
            for (int col = 0; col < ncols; ++col)
                Y[r * ncols + col] += f1 * X[c1 * ncols + col];
        }
        if (!same2) {
            int c2 = lookup_state(s ^ m2, states, lut, dim, use_lut);
            double f2 = wm * d1 * 0.5;
            for (int col = 0; col < ncols; ++col)
                Y[r * ncols + col] += f2 * X[c2 * ncols + col];
        }
        if (!same1 && !same2) {
            int c12 = lookup_state(s ^ m1 ^ m2, states, lut, dim, use_lut);
            double f12 = wm * 0.25;
            for (int col = 0; col < ncols; ++col)
                Y[r * ncols + col] += f12 * X[c12 * ncols + col];
        }
    }
    for (int col = 0; col < ncols; ++col) {
        Y[r * ncols + col] += diag * X[r * ncols + col];
    }
}

__global__ void k_apply_ring(
    const uint32_t* __restrict__ states,
    const int32_t* __restrict__ lut,
    int dim, int use_lut, int ncols,
    const int32_t* __restrict__ cyc,
    const double* __restrict__ w,
    int nterms, int L,
    const double* __restrict__ X,
    double* __restrict__ Y
) {
    int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= dim) return;
    uint32_t s = states[r];
    for (int m = 0; m < nterms; ++m) {
        double wm = w[m];
        if (wm == 0.0) continue;
        uint32_t s_fwd = s;
        uint32_t s_bwd = s;
        const int32_t* cm = cyc + m * L;
        for (int t = 0; t < L; ++t) {
            int u = cm[t];
            int vn = cm[(t + 1) % L];
            int vp = cm[(t - 1 + L) % L];
            uint32_t bit = (s >> u) & 1u;
            if (bit) {
                s_fwd |= (1u << vn);
                s_bwd |= (1u << vp);
            } else {
                s_fwd &= ~(1u << vn);
                s_bwd &= ~(1u << vp);
            }
        }
        int c1 = lookup_state(s_fwd, states, lut, dim, use_lut);
        int c2 = lookup_state(s_bwd, states, lut, dim, use_lut);
        for (int col = 0; col < ncols; ++col) {
            Y[r * ncols + col] += wm * (X[c1 * ncols + col] + X[c2 * ncols + col]);
        }
    }
}

__global__ void k_apply_dimer3(
    const uint32_t* __restrict__ states,
    const int32_t* __restrict__ lut,
    int dim, int use_lut, int ncols,
    const int32_t* __restrict__ pairs,
    const double* __restrict__ w,
    int nterms,
    const double* __restrict__ X,
    double* __restrict__ Y
) {
    int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= dim) return;
    uint32_t s = states[r];
    for (int m = 0; m < nterms; ++m) {
        double wm = w[m];
        if (wm == 0.0) continue;
        const int32_t* pm = pairs + m * 6;
        int a0 = pm[0], b0 = pm[1], a1 = pm[2], b1 = pm[3], a2 = pm[4], b2 = pm[5];
        int s0 = (((s >> a0) & 1u) == ((s >> b0) & 1u));
        int s1 = (((s >> a1) & 1u) == ((s >> b1) & 1u));
        int s2 = (((s >> a2) & 1u) == ((s >> b2) & 1u));
        double d0 = s0 ? 0.25 : -0.25;
        double d1 = s1 ? 0.25 : -0.25;
        double d2 = s2 ? 0.25 : -0.25;
        uint32_t m0 = (1u << a0) | (1u << b0);
        uint32_t m1 = (1u << a1) | (1u << b1);
        uint32_t m2 = (1u << a2) | (1u << b2);
        for (int f0 = 0; f0 < 2; ++f0) {
            if (f0 && s0) continue;
            double c0 = f0 ? 0.5 : d0;
            uint32_t st0 = f0 ? (s ^ m0) : s;
            for (int f1 = 0; f1 < 2; ++f1) {
                if (f1 && s1) continue;
                double c1 = c0 * (f1 ? 0.5 : d1);
                uint32_t st1 = f1 ? (st0 ^ m1) : st0;
                for (int f2 = 0; f2 < 2; ++f2) {
                    if (f2 && s2) continue;
                    double coeff = wm * c1 * (f2 ? 0.5 : d2);
                    uint32_t st2 = f2 ? (st1 ^ m2) : st1;
                    int idx = lookup_state(st2, states, lut, dim, use_lut);
                    for (int col = 0; col < ncols; ++col) {
                        Y[r * ncols + col] += coeff * X[idx * ncols + col];
                    }
                }
            }
        }
    }
}

__device__ __forceinline__ uint32_t apply_3cyc_dev(uint32_t s, int c0, int c1, int c2) {
    uint32_t b0 = (s >> c0) & 1u;
    uint32_t b1 = (s >> c1) & 1u;
    uint32_t b2 = (s >> c2) & 1u;
    uint32_t cm = ~((1u << c0) | (1u << c1) | (1u << c2));
    return (s & cm) | (b0 << c1) | (b1 << c2) | (b2 << c0);
}

__global__ void k_apply_chiral2(
    const uint32_t* __restrict__ states,
    const int32_t* __restrict__ lut,
    int dim, int use_lut, int ncols,
    const int32_t* __restrict__ tris,  // (nterms, 6): i0,j0,k0, l0,m0,n0
    const double* __restrict__ w,
    int nterms,
    const double* __restrict__ X,
    double* __restrict__ Y
) {
    int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r >= dim) return;
    uint32_t s = states[r];
    for (int m = 0; m < nterms; ++m) {
        double wm = w[m];
        if (wm == 0.0) continue;
        const int32_t* tm = tris + m * 6;
        int i0 = tm[0], j0 = tm[1], k0 = tm[2];
        int l0 = tm[3], m0 = tm[4], n0 = tm[5];
        double c = -wm * (1.0 / 32.0);
        uint32_t sf1 = apply_3cyc_dev(s, i0, j0, k0);
        uint32_t sb1 = apply_3cyc_dev(s, i0, k0, j0);
        int q0 = lookup_state(apply_3cyc_dev(sf1, l0, m0, n0), states, lut, dim, use_lut);
        int q1 = lookup_state(apply_3cyc_dev(sf1, l0, n0, m0), states, lut, dim, use_lut);
        int q2 = lookup_state(apply_3cyc_dev(sb1, l0, m0, n0), states, lut, dim, use_lut);
        int q3 = lookup_state(apply_3cyc_dev(sb1, l0, n0, m0), states, lut, dim, use_lut);
        uint32_t sf2 = apply_3cyc_dev(s, l0, m0, n0);
        uint32_t sb2 = apply_3cyc_dev(s, l0, n0, m0);
        int q4 = lookup_state(apply_3cyc_dev(sf2, i0, j0, k0), states, lut, dim, use_lut);
        int q5 = lookup_state(apply_3cyc_dev(sf2, i0, k0, j0), states, lut, dim, use_lut);
        int q6 = lookup_state(apply_3cyc_dev(sb2, i0, j0, k0), states, lut, dim, use_lut);
        int q7 = lookup_state(apply_3cyc_dev(sb2, i0, k0, j0), states, lut, dim, use_lut);
        for (int col = 0; col < ncols; ++col) {
            double v = (X[q0 * ncols + col] - X[q1 * ncols + col] - X[q2 * ncols + col] + X[q3 * ncols + col])
                     + (X[q4 * ncols + col] - X[q5 * ncols + col] - X[q6 * ncols + col] + X[q7 * ncols + col]);
            Y[r * ncols + col] += c * v;
        }
    }
}

extern "C" {

void* gpu_alloc(size_t nbytes) {
    void* ptr = nullptr;
    cudaError_t err = cudaMalloc(&ptr, nbytes);
    if (err != cudaSuccess) {
        fprintf(stderr, "cudaMalloc(%zu) failed: %s\n", nbytes, cudaGetErrorString(err));
        return nullptr;
    }
    return ptr;
}

void gpu_free(void* ptr) {
    if (ptr) cudaFree(ptr);
}

int gpu_memcpy_h2d(void* dst, const void* src, size_t nbytes) {
    return (int)cudaMemcpy(dst, src, nbytes, cudaMemcpyHostToDevice);
}

int gpu_memcpy_d2h(void* dst, const void* src, size_t nbytes) {
    return (int)cudaMemcpy(dst, src, nbytes, cudaMemcpyDeviceToHost);
}

int gpu_memset_zero(void* dst, size_t nbytes) {
    return (int)cudaMemset(dst, 0, nbytes);
}

void gpu_sync() {
    cudaDeviceSynchronize();
}

void gpu_launch_bonds(
    const uint32_t* states, const int32_t* lut, int dim, int use_lut, int ncols,
    const int32_t* bi, const int32_t* bj, const double* w, int nbonds,
    const double* X, double* Y
) {
    if (nbonds <= 0) return;
    int threads = 256;
    int blocks = (dim + threads - 1) / threads;
    k_apply_bonds<<<blocks, threads>>>(states, lut, dim, use_lut, ncols, bi, bj, w, nbonds, X, Y);
}

void gpu_launch_dimer2(
    const uint32_t* states, const int32_t* lut, int dim, int use_lut, int ncols,
    const int32_t* di, const int32_t* dj, const int32_t* dk, const int32_t* dl,
    const double* w, int nterms, const double* X, double* Y
) {
    if (nterms <= 0) return;
    int threads = 256;
    int blocks = (dim + threads - 1) / threads;
    k_apply_dimer2<<<blocks, threads>>>(states, lut, dim, use_lut, ncols, di, dj, dk, dl, w, nterms, X, Y);
}

void gpu_launch_ring(
    const uint32_t* states, const int32_t* lut, int dim, int use_lut, int ncols,
    const int32_t* cyc, const double* w, int nterms, int L,
    const double* X, double* Y
) {
    if (nterms <= 0) return;
    int threads = 256;
    int blocks = (dim + threads - 1) / threads;
    k_apply_ring<<<blocks, threads>>>(states, lut, dim, use_lut, ncols, cyc, w, nterms, L, X, Y);
}

void gpu_launch_dimer3(
    const uint32_t* states, const int32_t* lut, int dim, int use_lut, int ncols,
    const int32_t* pairs, const double* w, int nterms,
    const double* X, double* Y
) {
    if (nterms <= 0) return;
    int threads = 256;
    int blocks = (dim + threads - 1) / threads;
    k_apply_dimer3<<<blocks, threads>>>(states, lut, dim, use_lut, ncols, pairs, w, nterms, X, Y);
}

void gpu_launch_chiral2(
    const uint32_t* states, const int32_t* lut, int dim, int use_lut, int ncols,
    const int32_t* tris, const double* w, int nterms,
    const double* X, double* Y
) {
    if (nterms <= 0) return;
    int threads = 256;
    int blocks = (dim + threads - 1) / threads;
    k_apply_chiral2<<<blocks, threads>>>(states, lut, dim, use_lut, ncols, tris, w, nterms, X, Y);
}

// Fast GPU cuBLAS handle + dot/gemm/axpy helpers for zero-PCIe Lanczos & bundle projection!
void* gpu_cublas_create() {
    cublasHandle_t h;
    cublasCreate(&h);
    return (void*)h;
}

void gpu_cublas_destroy(void* h) {
    if (h) cublasDestroy((cublasHandle_t)h);
}

// Compute C = A^T * B where A is (dim, rA) row-major, B is (dim, rB) row-major, C is (rA, rB) row-major!
// In column-major: A_cm is (rA, dim), B_cm is (rB, dim), C_cm is (rB, rA) = B_cm * A_cm^T!
void gpu_dgemm_at_b(void* h, int dim, int rA, int rB, const double* A, const double* B, double* C) {
    double alpha = 1.0, beta = 0.0;
    cublasDgemm(
        (cublasHandle_t)h,
        CUBLAS_OP_N, CUBLAS_OP_T,
        rB, rA, dim,
        &alpha,
        B, rB,
        A, rA,
        &beta,
        C, rB
    );
}

double gpu_ddot(void* h, int dim, const double* x, const double* y) {
    double res = 0.0;
    cublasDdot((cublasHandle_t)h, dim, x, 1, y, 1, &res);
    return res;
}

double gpu_dnrm2(void* h, int dim, const double* x) {
    double res = 0.0;
    cublasDnrm2((cublasHandle_t)h, dim, x, 1, &res);
    return res;
}

void gpu_daxpy(void* h, int dim, double alpha, const double* x, double* y) {
    cublasDaxpy((cublasHandle_t)h, dim, &alpha, x, 1, y, 1);
}

void gpu_dscal(void* h, int dim, double alpha, double* x) {
    cublasDscal((cublasHandle_t)h, dim, &alpha, x, 1);
}

// Compute y = V * c where V is (dim, k) column-major (each column is a length-dim vector!)
// and c is length k -> y is length dim.
void gpu_dgemv_n(void* h, int dim, int k, double alpha, const double* V, const double* c, double beta, double* y) {
    cublasDgemv((cublasHandle_t)h, CUBLAS_OP_N, dim, k, &alpha, V, dim, c, 1, &beta, y, 1);
}

// Compute c = V^T * x where V is (dim, k) column-major -> c is length k.
void gpu_dgemv_t(void* h, int dim, int k, const double* V, const double* x, double* c) {
    double alpha = 1.0, beta = 0.0;
    cublasDgemv((cublasHandle_t)h, CUBLAS_OP_T, dim, k, &alpha, V, dim, x, 1, &beta, c, 1);
}

// Point-group character projection y[i] = sum_{g=0}^{n_ops-1} coeffs[g] * x[perm[g*dim + i]]
__global__ void k_sym_proj(
    const int32_t* __restrict__ perm,
    const double* __restrict__ coeffs,
    int n_ops,
    int dim,
    const double* __restrict__ x,
    double* __restrict__ y
) {
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= dim) return;
    double acc = 0.0;
    for (int g = 0; g < n_ops; ++g) {
        acc += coeffs[g] * x[perm[(size_t)g * (size_t)dim + (size_t)idx]];
    }
    y[idx] = acc;
}

void gpu_launch_sym_proj(
    const int32_t* perm, const double* coeffs, int n_ops, int dim,
    const double* x, double* y
) {
    int threads = 256;
    int blocks = (dim + threads - 1) / threads;
    k_sym_proj<<<blocks, threads>>>(perm, coeffs, n_ops, dim, x, y);
}

}  // extern "C"
