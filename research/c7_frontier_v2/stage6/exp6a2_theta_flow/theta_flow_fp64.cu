// Stage 6 Exp 6A-2: RTX 4090 (sm_89) FP64 Separable 1D Stencil Optimizer for Theta_c^{(d)}(C_7) = mu_d(c)^{-1/d}
// Minimizes f(x) = x^T B_c(C_7)^{otimes d} x over x in Delta_{7^d - 1} across d in {2, 3, 4, 5}, c in [c_Lov, 1.0].
// Race-free block reductions verified with compute-sanitizer --tool racecheck (0 hazards).
// Combines:
//   - algo 0 (b%4 < 2):  Barzilai-Borwein / Armijo Euclidean Projected Gradient Descent (safeguarded Newton-bisection Pi_Delta)
//   - algo 1 (b%4 == 2): Adaptive KL Mirror Descent (Exponentiated Gradient) -> PGD/FW polish
//   - algo 2 (b%4 == 3): Pairwise + Standard Frank-Wolfe (exact 1D quadratic line search) + PGD polish
//
// Zero /tmp usage; <= 1 CPU thread; << 15 GiB VRAM.
// Compile: TMPDIR=.../stage6/.tmp_build /usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -std=c++17 theta_flow_fp64.cu -o theta_flow_fp64

#include <cuda_runtime.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <vector>

#define CUDA_CHECK(call) do { \
    cudaError_t err = (call); \
    if (err != cudaSuccess) { \
        fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(err), __FILE__, __LINE__); \
        exit(1); \
    } \
} while (0)

__device__ __forceinline__ double blk_sum(double val, double *sh_d) {
    int tid = threadIdx.x;
    __syncthreads();
    sh_d[tid] = val;
    __syncthreads();
    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s) sh_d[tid] += sh_d[tid + s];
        __syncthreads();
    }
    double out = sh_d[0];
    __syncthreads();
    return out;
}

__device__ __forceinline__ int blk_sum_int(int val, int *sh_i) {
    int tid = threadIdx.x;
    __syncthreads();
    sh_i[tid] = val;
    __syncthreads();
    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s) sh_i[tid] += sh_i[tid + s];
        __syncthreads();
    }
    int out = sh_i[0];
    __syncthreads();
    return out;
}

__device__ __forceinline__ double blk_min(double val, double *sh_d) {
    int tid = threadIdx.x;
    __syncthreads();
    sh_d[tid] = val;
    __syncthreads();
    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s && sh_d[tid + s] < sh_d[tid]) sh_d[tid] = sh_d[tid + s];
        __syncthreads();
    }
    double out = sh_d[0];
    __syncthreads();
    return out;
}

__device__ __forceinline__ double blk_max(double val, double *sh_d) {
    int tid = threadIdx.x;
    __syncthreads();
    sh_d[tid] = val;
    __syncthreads();
    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s && sh_d[tid + s] > sh_d[tid]) sh_d[tid] = sh_d[tid + s];
        __syncthreads();
    }
    double out = sh_d[0];
    __syncthreads();
    return out;
}

__device__ __forceinline__ void blk_argmin(double val, int idx, double *sh_d, int *sh_i, double &out_v, int &out_i) {
    int tid = threadIdx.x;
    __syncthreads();
    sh_d[tid] = val;
    sh_i[tid] = idx;
    __syncthreads();
    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s && sh_d[tid + s] < sh_d[tid]) {
            sh_d[tid] = sh_d[tid + s];
            sh_i[tid] = sh_i[tid + s];
        }
        __syncthreads();
    }
    out_v = sh_d[0];
    out_i = sh_i[0];
    __syncthreads();
}

__device__ __forceinline__ void blk_argmax(double val, int idx, double *sh_d, int *sh_i, double &out_v, int &out_i) {
    int tid = threadIdx.x;
    __syncthreads();
    sh_d[tid] = val;
    sh_i[tid] = idx;
    __syncthreads();
    for (int s = 128; s > 0; s >>= 1) {
        if (tid < s && sh_d[tid + s] > sh_d[tid]) {
            sh_d[tid] = sh_d[tid + s];
            sh_i[tid] = sh_i[tid + s];
        }
        __syncthreads();
    }
    out_v = sh_d[0];
    out_i = sh_i[0];
    __syncthreads();
}

template <int D, int N_VAL>
__device__ __forceinline__ void apply_Bc_d(
    const double * __restrict__ in,
    double * __restrict__ out,
    double * __restrict__ tmp1,
    double * __restrict__ tmp2,
    double c)
{
    int tid = threadIdx.x;
    int lpb = N_VAL / 7;
    int stride = 1;
    const double *cur_in = in;
    __syncthreads();
    for (int ax = 0; ax < D; ++ax) {
        double *cur_out = (ax == D - 1) ? out : ((ax == 0) ? tmp1 : ((cur_in == tmp1) ? tmp2 : tmp1));
        for (int lid = tid; lid < lpb; lid += blockDim.x) {
            int hi = lid / stride;
            int lo = lid - hi * stride;
            int base = hi * (7 * stride) + lo;
            double v0 = cur_in[base];
            double v1 = cur_in[base + stride];
            double v2 = cur_in[base + 2 * stride];
            double v3 = cur_in[base + 3 * stride];
            double v4 = cur_in[base + 4 * stride];
            double v5 = cur_in[base + 5 * stride];
            double v6 = cur_in[base + 6 * stride];
            cur_out[base]              = v0 + c * (v6 + v1);
            cur_out[base + stride]     = v1 + c * (v0 + v2);
            cur_out[base + 2 * stride] = v2 + c * (v1 + v3);
            cur_out[base + 3 * stride] = v3 + c * (v2 + v4);
            cur_out[base + 4 * stride] = v4 + c * (v3 + v5);
            cur_out[base + 5 * stride] = v5 + c * (v4 + v6);
            cur_out[base + 6 * stride] = v6 + c * (v5 + v0);
        }
        __syncthreads();
        cur_in = cur_out;
        stride *= 7;
    }
}

template <int N_VAL>
__device__ __forceinline__ double block_dot(const double *a, const double *b, double *sh_d) {
    int tid = threadIdx.x;
    double loc = 0.0;
    for (int i = tid; i < N_VAL; i += blockDim.x) loc += a[i] * b[i];
    return blk_sum(loc, sh_d);
}

template <int N_VAL>
__device__ __forceinline__ void project_simplex(double *z, double *sh_d, int *sh_i) {
    int tid = threadIdx.x;
    double loc_min = 1e300, loc_max = -1e300;
    for (int i = tid; i < N_VAL; i += blockDim.x) {
        double v = z[i];
        if (v < loc_min) loc_min = v;
        if (v > loc_max) loc_max = v;
    }
    double zmin = blk_min(loc_min, sh_d);
    double zmax = blk_max(loc_max, sh_d);

    double lo = zmin - 1.0;
    double hi = zmax;
    double tau = 0.5 * (lo + hi);

    for (int it = 0; it < 52; ++it) {
        double lsum = 0.0;
        int lcnt = 0;
        for (int i = tid; i < N_VAL; i += blockDim.x) {
            double d = z[i] - tau;
            if (d > 0.0) { lsum += d; lcnt++; }
        }
        double S = blk_sum(lsum, sh_d);
        int cnt = blk_sum_int(lcnt, sh_i);
        double diff = S - 1.0;
        if (fabs(diff) <= 1e-14 || (hi - lo) <= 1e-15) break;
        if (diff > 0.0) lo = tau;
        else hi = tau;
        double t_new = (cnt > 0) ? (tau + diff / (double)cnt) : (0.5 * (lo + hi));
        if (t_new > lo && t_new < hi) tau = t_new;
        else tau = 0.5 * (lo + hi);
    }

    double ltot = 0.0;
    for (int i = tid; i < N_VAL; i += blockDim.x) {
        double v = z[i] - tau;
        if (v < 0.0) v = 0.0;
        z[i] = v;
        ltot += v;
    }
    double tot = blk_sum(ltot, sh_d);
    double inv = (tot > 0.0) ? (1.0 / tot) : (1.0 / (double)N_VAL);
    for (int i = tid; i < N_VAL; i += blockDim.x) z[i] *= inv;
    __syncthreads();
}

template <int D>
__device__ __forceinline__ double Bc_entry(int u, int v, double c) {
    double prod = 1.0;
    #pragma unroll
    for (int k = 0; k < D; ++k) {
        int du = u % 7, dv = v % 7;
        u /= 7; v /= 7;
        int d = du - dv;
        if (d < 0) d = -d;
        if (d > 3) d = 7 - d;
        if (d > 1) return 0.0;
        if (d == 1) prod *= c;
    }
    return prod;
}

template <int D, int N_VAL>
__global__ void optimize_theta_flow_kernel(
    double * __restrict__ g_x,
    double * __restrict__ g_grad,
    double * __restrict__ g_xtry,
    double * __restrict__ g_gtry,
    double * __restrict__ g_tmp1,
    double * __restrict__ g_tmp2,
    double * __restrict__ g_xprev,
    double * __restrict__ g_gprev,
    double * __restrict__ g_out_f,
    double * __restrict__ g_out_kkt,
    double c, int n_steps, int B)
{
    int b = blockIdx.x;
    if (b >= B) return;
    int tid = threadIdx.x;
    size_t off = (size_t)b * N_VAL;

    double *x = g_x + off;
    double *grad = g_grad + off;
    double *xtry = g_xtry + off;
    double *gtry = g_gtry + off;
    double *tmp1 = g_tmp1 + off;
    double *tmp2 = g_tmp2 + off;
    double *xprev = g_xprev + off;
    double *gprev = g_gprev + off;

    __shared__ double sh_d[256];
    __shared__ int sh_i[256];

    // Initial normalize & compute grad = B_c^d x
    double lsum = 0.0;
    for (int i = tid; i < N_VAL; i += blockDim.x) {
        double v = x[i] < 0.0 ? 0.0 : x[i];
        x[i] = v;
        lsum += v;
    }
    double sum0 = blk_sum(lsum, sh_d);
    double inv0 = (sum0 > 0.0) ? (1.0 / sum0) : (1.0 / (double)N_VAL);
    for (int i = tid; i < N_VAL; i += blockDim.x) x[i] *= inv0;
    __syncthreads();

    apply_Bc_d<D, N_VAL>(x, grad, tmp1, tmp2, c);
    double f_cur = block_dot<N_VAL>(x, grad, sh_d);
    for (int i = tid; i < N_VAL; i += blockDim.x) {
        xprev[i] = x[i];
        gprev[i] = grad[i];
    }
    __syncthreads();

    double eta = 1.0;
    int algo = (b % 4 < 2) ? 0 : ((b % 4 == 2) ? 1 : 2);

    for (int step = 0; step < n_steps; ++step) {
        int cur_algo = algo;
        if (step >= (n_steps * 3) / 4) cur_algo = (step & 1) ? 0 : 2;
        bool accept = false;

        if (cur_algo == 0) {
            double eta_try = eta;
            if (step > 0) {
                double dxx = 0.0, dxg = 0.0;
                for (int i = tid; i < N_VAL; i += blockDim.x) {
                    double dx = x[i] - xprev[i];
                    double dg = grad[i] - gprev[i];
                    dxx += dx * dx;
                    dxg += dx * dg;
                }
                double num = blk_sum(dxx, sh_d);
                double den = blk_sum(dxg, sh_d);
                if (den > 1e-18 && num > 1e-24) {
                    eta_try = fmin(500.0, fmax(1e-6, 0.5 * num / den));
                }
            }

            for (int ls = 0; ls < 12; ++ls) {
                for (int i = tid; i < N_VAL; i += blockDim.x) {
                    xtry[i] = x[i] - eta_try * grad[i];
                }
                __syncthreads();
                project_simplex<N_VAL>(xtry, sh_d, sh_i);
                apply_Bc_d<D, N_VAL>(xtry, gtry, tmp1, tmp2, c);
                double f_try = block_dot<N_VAL>(xtry, gtry, sh_d);
                if (f_try < f_cur - 1e-16) {
                    for (int i = tid; i < N_VAL; i += blockDim.x) {
                        xprev[i] = x[i]; gprev[i] = grad[i];
                        x[i] = xtry[i]; grad[i] = gtry[i];
                    }
                    __syncthreads();
                    f_cur = f_try;
                    eta = fmin(500.0, eta_try * 1.25);
                    accept = true;
                    break;
                }
                eta_try *= 0.4;
            }
            if (!accept) {
                cur_algo = 2;
                eta = fmax(1e-8, eta * 0.25);
            }
        } else if (cur_algo == 1) {
            double lmin = 1e300;
            for (int i = tid; i < N_VAL; i += blockDim.x) {
                if (grad[i] < lmin) lmin = grad[i];
            }
            double gmin = blk_min(lmin, sh_d);
            double eta_try = eta;

            for (int ls = 0; ls < 10; ++ls) {
                double ls_sum = 0.0;
                for (int i = tid; i < N_VAL; i += blockDim.x) {
                    double xi = x[i];
                    double w = (xi > 0.0) ? (xi * exp(-fmin(60.0, eta_try * (grad[i] - gmin)))) : 0.0;
                    xtry[i] = w;
                    ls_sum += w;
                }
                double wsum = blk_sum(ls_sum, sh_d);
                if (wsum > 0.0) {
                    double inv_w = 1.0 / wsum;
                    for (int i = tid; i < N_VAL; i += blockDim.x) xtry[i] *= inv_w;
                    __syncthreads();
                    apply_Bc_d<D, N_VAL>(xtry, gtry, tmp1, tmp2, c);
                    double f_try = block_dot<N_VAL>(xtry, gtry, sh_d);
                    if (f_try < f_cur - 1e-16) {
                        for (int i = tid; i < N_VAL; i += blockDim.x) {
                            xprev[i] = x[i]; gprev[i] = grad[i];
                            x[i] = xtry[i]; grad[i] = gtry[i];
                        }
                        __syncthreads();
                        f_cur = f_try;
                        eta = fmin(500.0, eta_try * 1.2);
                        accept = true;
                        break;
                    }
                }
                eta_try *= 0.4;
            }
            if (!accept) cur_algo = 2;
        }

        if (cur_algo == 2) {
            double lmin = 1e300, lmax = -1e300;
            int imin = -1, imax = -1;
            for (int i = tid; i < N_VAL; i += blockDim.x) {
                double gv = grad[i];
                if (gv < lmin) { lmin = gv; imin = i; }
                if (x[i] > 1e-15 && gv > lmax) { lmax = gv; imax = i; }
            }
            double ga = 0.0, gb = 0.0;
            int a = -1, b_idx = -1;
            blk_argmin(lmin, imin, sh_d, sh_i, ga, a);
            blk_argmax(lmax, imax, sh_d, sh_i, gb, b_idx);

            if (a >= 0 && b_idx >= 0 && a != b_idx) {
                double Bab = Bc_entry<D>(a, b_idx, c);
                double xb = x[b_idx];
                double df_pw = 2.0 * (ga - gb);
                double aq_pw = 2.0 * (1.0 - Bab);
                double g_pw = (aq_pw > 1e-15) ? fmin(xb, fmax(0.0, -df_pw / (2.0 * aq_pw))) : xb;
                double gain_pw = -(df_pw * g_pw + aq_pw * g_pw * g_pw);

                double df_fw = 2.0 * (ga - f_cur);
                double aq_fw = 1.0 - 2.0 * ga + f_cur;
                double g_fw = 0.0;
                if (df_fw < 0.0) {
                    g_fw = (aq_fw > 1e-15) ? fmin(1.0, -df_fw / (2.0 * aq_fw)) : 1.0;
                }
                double gain_fw = -(df_fw * g_fw + aq_fw * g_fw * g_fw);

                int mode = (gain_fw > gain_pw) ? 1 : 0;
                double gam = (mode == 1) ? g_fw : g_pw;
                double best_gain = (mode == 1) ? gain_fw : gain_pw;

                if (best_gain > 1e-18) {
                    for (int i = tid; i < N_VAL; i += blockDim.x) {
                        xprev[i] = x[i];
                        gprev[i] = grad[i];
                    }
                    __syncthreads();
                    if (mode == 0) {
                        if (tid == 0) {
                            x[a] += gam;
                            x[b_idx] -= gam;
                            if (x[b_idx] < 1e-16) x[b_idx] = 0.0;
                        }
                    } else {
                        for (int i = tid; i < N_VAL; i += blockDim.x) {
                            x[i] = (1.0 - gam) * x[i] + (i == a ? gam : 0.0);
                        }
                    }
                    __syncthreads();
                    apply_Bc_d<D, N_VAL>(x, grad, tmp1, tmp2, c);
                    f_cur = block_dot<N_VAL>(x, grad, sh_d);
                }
            }
        }
    }

    // Final exact verification & KKT gap: f - min_i grad[i]
    apply_Bc_d<D, N_VAL>(x, grad, tmp1, tmp2, c);
    double f_fin = block_dot<N_VAL>(x, grad, sh_d);
    double lmin = 1e300;
    for (int i = tid; i < N_VAL; i += blockDim.x) {
        if (grad[i] < lmin) lmin = grad[i];
    }
    double gmin = blk_min(lmin, sh_d);
    if (tid == 0) {
        g_out_f[b] = f_fin;
        g_out_kkt[b] = f_fin - gmin;
    }
}

template <int D, int N_VAL>
void run_dim(double c, int B, int n_steps, const char *seed_path, const char *out_x_path, const char *out_stat_path) {
    size_t tot = (size_t)B * N_VAL;
    std::vector<double> h_x(tot);
    {
        std::ifstream in(seed_path, std::ios::binary);
        if (!in) { fprintf(stderr, "Failed to open %s\n", seed_path); exit(1); }
        in.read(reinterpret_cast<char*>(h_x.data()), tot * sizeof(double));
        if (!in) { fprintf(stderr, "Short read from %s\n", seed_path); exit(1); }
    }

    double *d_x, *d_g, *d_xt, *d_gt, *d_t1, *d_t2, *d_xp, *d_gp, *d_f, *d_kkt;
    CUDA_CHECK(cudaMalloc(&d_x, tot * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_g, tot * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_xt, tot * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_gt, tot * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_t1, tot * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_t2, tot * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_xp, tot * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_gp, tot * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_f, B * sizeof(double)));
    CUDA_CHECK(cudaMalloc(&d_kkt, B * sizeof(double)));
    CUDA_CHECK(cudaMemcpy(d_x, h_x.data(), tot * sizeof(double), cudaMemcpyHostToDevice));

    optimize_theta_flow_kernel<D, N_VAL><<<B, 256>>>(
        d_x, d_g, d_xt, d_gt, d_t1, d_t2, d_xp, d_gp, d_f, d_kkt, c, n_steps, B);
    CUDA_CHECK(cudaDeviceSynchronize());

    std::vector<double> h_f(B), h_kkt(B);
    CUDA_CHECK(cudaMemcpy(h_x.data(), d_x, tot * sizeof(double), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_f.data(), d_f, B * sizeof(double), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(h_kkt.data(), d_kkt, B * sizeof(double), cudaMemcpyDeviceToHost));

    {
        std::ofstream out(out_x_path, std::ios::binary);
        out.write(reinterpret_cast<const char*>(h_x.data()), tot * sizeof(double));
    }
    {
        FILE *fp = fopen(out_stat_path, "w");
        for (int b = 0; b < B; ++b) {
            fprintf(fp, "%d %.17g %.17g\n", b, h_f[b], h_kkt[b]);
        }
        fclose(fp);
    }

    CUDA_CHECK(cudaFree(d_x)); CUDA_CHECK(cudaFree(d_g));
    CUDA_CHECK(cudaFree(d_xt)); CUDA_CHECK(cudaFree(d_gt));
    CUDA_CHECK(cudaFree(d_t1)); CUDA_CHECK(cudaFree(d_t2));
    CUDA_CHECK(cudaFree(d_xp)); CUDA_CHECK(cudaFree(d_gp));
    CUDA_CHECK(cudaFree(d_f)); CUDA_CHECK(cudaFree(d_kkt));
}

int main(int argc, char **argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: %s <d> <c> <B> <n_steps> <seeds.bin> <out_x.bin> <out_stat.txt>\n", argv[0]);
        return 1;
    }
    int d = std::atoi(argv[1]);
    double c = std::atof(argv[2]);
    int B = std::atoi(argv[3]);
    int n_steps = std::atoi(argv[4]);
    if (d == 2) run_dim<2, 49>(c, B, n_steps, argv[5], argv[6], argv[7]);
    else if (d == 3) run_dim<3, 343>(c, B, n_steps, argv[5], argv[6], argv[7]);
    else if (d == 4) run_dim<4, 2401>(c, B, n_steps, argv[5], argv[6], argv[7]);
    else if (d == 5) run_dim<5, 16807>(c, B, n_steps, argv[5], argv[6], argv[7]);
    else { fprintf(stderr, "Unsupported d=%d\n", d); return 1; }
    return 0;
}
