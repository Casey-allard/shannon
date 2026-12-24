#include <stdlib.h>
#include <string.h>
#include <omp.h>

/*
 * L2-resident two-sided orthogonal Kronecker transform:
 *   Y = (Q^{\otimes k}) X (Q^{\otimes k})^T
 * plus OpenMP gather/scatter for sector-averaged B_k-invariant blocks.
 */

static inline void apply_qk_row(const double *src, double *dst, const double *Q,
                                double *bufA, double *bufB, int n, int k, int N) {
    memcpy(bufA, src, (size_t)N * sizeof(double));
    int stride = 1;
    double *in = bufA;
    double *out = bufB;
    for (int ax = 0; ax < k; ++ax) {
        int block = stride * n;
        for (int outer = 0; outer < N; outer += block) {
            for (int inner = 0; inner < stride; ++inner) {
                double xloc[32];
                for (int j = 0; j < n; ++j) {
                    xloc[j] = in[outer + j * stride + inner];
                }
                for (int i = 0; i < n; ++i) {
                    const double *qr = Q + (size_t)i * n;
                    double acc = 0.0;
                    for (int j = 0; j < n; ++j) {
                        acc += qr[j] * xloc[j];
                    }
                    out[outer + i * stride + inner] = acc;
                }
            }
        }
        stride = block;
        double *tmp = in; in = out; out = tmp;
    }
    memcpy(dst, in, (size_t)N * sizeof(double));
}

void apply_qk_2sided(const double *X, double *tmp, double *Y, const double *Q, int n, int k) {
    int N = 1;
    for (int i = 0; i < k; ++i) N *= n;
    const int BS = 64;

    #pragma omp parallel
    {
        double *bufA = (double *)malloc((size_t)N * sizeof(double));
        double *bufB = (double *)malloc((size_t)N * sizeof(double));

        #pragma omp for schedule(static)
        for (int i = 0; i < N; ++i) {
            apply_qk_row(X + (size_t)i * N, Y + (size_t)i * N, Q, bufA, bufB, n, k, N);
        }

        #pragma omp for schedule(static) collapse(2)
        for (int ii = 0; ii < N; ii += BS) {
            for (int jj = 0; jj < N; jj += BS) {
                int imax = (ii + BS < N) ? ii + BS : N;
                int jmax = (jj + BS < N) ? jj + BS : N;
                for (int i = ii; i < imax; ++i) {
                    const double *sr = Y + (size_t)i * N;
                    for (int j = jj; j < jmax; ++j) {
                        tmp[(size_t)j * N + i] = sr[j];
                    }
                }
            }
        }

        #pragma omp for schedule(static)
        for (int i = 0; i < N; ++i) {
            apply_qk_row(tmp + (size_t)i * N, Y + (size_t)i * N, Q, bufA, bufB, n, k, N);
        }

        free(bufA);
        free(bufB);
    }
}

void gather_sector_avg(const double *Xq, int N, const int *inds_flat,
                       int n_sub, int d_sec, double *S_avg) {
    const double inv_s = 1.0 / (double)n_sub;
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < d_sec; ++i) {
        double *dst = S_avg + (size_t)i * d_sec;
        for (int j = 0; j < d_sec; ++j) {
            double acc = 0.0;
            for (int s = 0; s < n_sub; ++s) {
                const int *idx = inds_flat + (size_t)s * d_sec;
                acc += Xq[(size_t)idx[i] * N + idx[j]];
            }
            dst[j] = acc * inv_s;
        }
    }
    /* Symmetrize */
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < d_sec; ++i) {
        for (int j = i + 1; j < d_sec; ++j) {
            double v = 0.5 * (S_avg[(size_t)i * d_sec + j] + S_avg[(size_t)j * d_sec + i]);
            S_avg[(size_t)i * d_sec + j] = v;
            S_avg[(size_t)j * d_sec + i] = v;
        }
    }
}

void scatter_sector(const double *S_mat, int d_sec, const int *inds_flat,
                    int n_sub, double *Xq_out, int N) {
    #pragma omp parallel for schedule(static) collapse(2)
    for (int s = 0; s < n_sub; ++s) {
        for (int i = 0; i < d_sec; ++i) {
            const int *idx = inds_flat + (size_t)s * d_sec;
            double *row = Xq_out + (size_t)idx[i] * N;
            const double *sr = S_mat + (size_t)i * d_sec;
            for (int j = 0; j < d_sec; ++j) {
                row[idx[j]] = sr[j];
            }
        }
    }
}
