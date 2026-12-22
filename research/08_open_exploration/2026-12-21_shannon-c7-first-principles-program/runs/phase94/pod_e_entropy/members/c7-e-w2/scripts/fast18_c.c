/* p93-w2: small C accelerator for exact float64 trie statistics on D.
   Mirrors lib91.trie_stats / fast18.trie_stats_fast formulas.
   D: m x n int8 in {-1,0,1}; wt: int16 m; order: int[n]; upow: u1^k for k=0..maxwt.
   out layout (14 doubles):
     0 R_phi 1 R2 2 R_J 3 R_full 4 Z 5 Ea 6 target 7 C_full 8 EPsum 9 ELsum
     10 HminusL 11 ECsum 12 D_size 13 max_C_dev(0)
*/
#include <math.h>
#include <stdlib.h>
#include <string.h>

static double phi_c(double C) {
    if (C <= 1.0 / 3.0 + 1e-14) return log(3.0);
    if (C >= 1.0 - 1e-15) return 0.0;
    double best = 1e300;
    for (int mm = 2; mm <= 3; mm++) {
        for (int k = 1; k < mm; k++) {
            double V = C - 1.0 / mm;
            if (V < 0.0) continue;
            double db = sqrt(V * (mm - k) / (k * (double)mm));
            double da = sqrt(V * k / ((mm - k) * (double)mm));
            double b = 1.0 / mm + db;
            double a = 1.0 / mm - da;
            if (a < -1e-14) continue;
            double aa = a > 0.0 ? a : 0.0;
            double bb = b > 1e-300 ? b : 1e-300;
            double ent = -(double)k * bb * log(bb);
            if (aa > 0.0) ent -= (double)(mm - k) * aa * log(aa);
            if (ent < best) best = ent;
        }
    }
    return best;
}

int trie_stats_c(const signed char *D, const short *wt, int m, int n,
                 const int *order, const double *upow, double ln1u,
                 double *out) {
    int rc = 0;
    double *p = (double *)malloc(sizeof(double) * (m > 0 ? m : 1));
    int *perm = (int *)malloc(sizeof(int) * (m > 0 ? m : 1));
    int *tmp = (int *)malloc(sizeof(int) * (m > 0 ? m : 1));
    int *pst = (int *)malloc(sizeof(int) * (m + 1));
    int *cstart = (int *)malloc(sizeof(int) * (m + 1));
    int *cpar = (int *)malloc(sizeof(int) * (m + 1));
    double *pwt = (double *)malloc(sizeof(double) * (m > 0 ? m : 1));
    double *ps = (double *)malloc(sizeof(double) * (m > 0 ? m : 1));
    signed char *Ds = (signed char *)malloc((size_t)(m > 0 ? m : 1) * n);
    double *cmass = (double *)malloc(sizeof(double) * (m > 0 ? m : 1));
    if (!p || !perm || !tmp || !pst || !cstart || !cpar || !pwt || !ps ||
        !Ds || !cmass) {
        rc = -1;
        goto done;
    }

    double Z = 0.0;
    for (int i = 0; i < m; i++) {
        pwt[i] = upow[(int)wt[i]];
        Z += pwt[i];
    }
    double Ea = 0.0;
    for (int i = 0; i < m; i++) {
        p[i] = pwt[i] / Z;
        Ea += p[i] * (double)wt[i];
    }
    double target = Ea * ln1u;
    double Cfull = 0.0;
    for (int i = 0; i < m; i++) Cfull += p[i] * p[i];

    /* LSD radix sort rows by base-3 code: stable counting sort on each digit
       from the last coordinate to the first. */
    for (int i = 0; i < m; i++) perm[i] = i;
    for (int lev = n - 1; lev >= 0; lev--) {
        int col = order[lev];
        int cnt[3] = {0, 0, 0};
        for (int i = 0; i < m; i++) cnt[(int)D[perm[i] * n + col] + 1]++;
        int pos[3];
        pos[0] = 0; pos[1] = cnt[0]; pos[2] = cnt[0] + cnt[1];
        for (int i = 0; i < m; i++) {
            int id = perm[i];
            int d = (int)D[id * n + col] + 1;
            tmp[pos[d]++] = id;
        }
        for (int i = 0; i < m; i++) perm[i] = tmp[i];
    }
    for (int i = 0; i < m; i++) {
        ps[i] = p[perm[i]];
        int id = perm[i];
        for (int lev = 0; lev < n; lev++) Ds[i * n + lev] = D[id * n + order[lev]];
    }

    double EPsum = 0.0, ELsum = 0.0, ECsum = 0.0, RJsum = 0.0;
    int np = 1;
    pst[0] = 0; pst[1] = m;
    for (int lev = 0; lev < n; lev++) {
        int nc = 0;
        for (int gi = 0; gi < np; gi++) {
            int st = pst[gi], en = pst[gi + 1];
            int i = st;
            while (i < en) {
                int j = i + 1;
                while (j < en && Ds[j * n + lev] == Ds[i * n + lev]) j++;
                double cm = 0.0;
                for (int r = i; r < j; r++) cm += ps[r];
                cmass[nc] = cm;
                cstart[nc] = i;
                cpar[nc] = gi;
                nc++;
                i = j;
            }
        }
        cstart[nc] = m;
        double EClev = 0.0;
        int ci = 0;
        for (int gi = 0; gi < np; gi++) {
            double mp = 0.0, s2 = 0.0;
            int nch = 0;
            while (ci < nc && cpar[ci] == gi) {
                double cm = cmass[ci];
                mp += cm;
                s2 += cm * cm;
                nch++;
                ci++;
            }
            if (nch == 1) {
                /* single child: C = 1, phi(1) = 0, -log(1) = 0 */
                EClev += mp;
                continue;
            }
            double C = s2 / (mp * mp);
            if (C < 1.0 / 3.0) C = 1.0 / 3.0;
            if (C > 1.0) C = 1.0;
            EPsum += mp * phi_c(C);
            ELsum += mp * (-log(C));
            EClev += mp * C;
        }
        RJsum += -log(EClev);
        ECsum += EClev;
        np = nc;
        for (int i = 0; i <= nc; i++) pst[i] = cstart[i];
    }
    out[0] = EPsum - target;
    out[1] = ELsum - target;
    out[2] = RJsum - target;
    out[3] = -log(Cfull) - target;
    out[4] = Z;
    out[5] = Ea;
    out[6] = target;
    out[7] = Cfull;
    out[8] = EPsum;
    out[9] = ELsum;
    out[10] = log(Z);
    out[11] = ECsum;
    out[12] = (double)m;
    out[13] = 0.0;

done:
    free(p); free(perm); free(tmp); free(pst); free(cstart); free(cpar);
    free(pwt); free(ps); free(Ds); free(cmass);
    return rc;
}
