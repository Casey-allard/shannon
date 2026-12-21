# p3-w17 — Round 2 (T-4): variational/spectral all-d dual route on $P_d(\rho)$

**Agent:** `p3-w17` · **Pod:** `pod3_globald` · **Workstream:** `t4_globald` (ORD-8) · **Round:** 2
**Status:** `proved (written proof)` exact no-go for the stated Fourier-uncertainty + clique constraint system, plus `numerical` finite-benchmark diagnostics. **No $\Theta(C_7)$ bound; no all-d upper-bound certificate; no candidate packaged** (`is_candidate: false`, `gate_passed: false`).

This workspace was originally assigned PO-2 in Round 2; the lead redirected it to T-4 before any PO-2 deliverables were packaged. All new files are in `runs/round2/t4_globald/contrib/p3-w17/`.

Deliverables: `script.py`, `output.json` (exact captured stdout), `submission.json`, `README.md`.

Reproduce:

```sh
cd runs/round2/t4_globald/contrib/p3-w17
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

Runtime ≈ 2 s, exit 0, stderr empty, deterministic. No `__pycache__`, no binaries, no git operations.

## 1. Task and definitions

Let $\vartheta=\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))=3.317667207394096$,
$N=7^d$, $c=2^d$, $K=\mathbf 1_{\{0,1\}^d}$, $B_0=\{0,\pm1,\pm2\}^d=\{0,1,2,5,6\}^d$, and
$A_0=\mathbb Z_7^d\setminus(B_0\cup\{0\})$ (frequencies with at least one coordinate in $\{3,4\}$).
The optimal-face polytope is
$$P_d(\vartheta)=\{x\in\mathbb R^{\mathbb Z_7^d}:\ x\ge0,\ g:=1-K*x\ge0,\ \hat x(\chi)=0\ \forall\chi\in B_0\setminus\{0\},\ \sum_a x_a=\vartheta^d\}.$$
The T-4 assignment asked whether an inequality valid for every nonnegative $x$ with
$$\sum_a x_a=\rho^d,\qquad \hat x(\chi)=0\ \ (\chi\in B_0\setminus\{0\}),\qquad (K*x)(a)\le 1\ \ \forall a$$
can prove an all-d bound $\rho_*<\vartheta$. Call this constraint system $Q_d(\rho)$.

## 2. Result A (exact): uniform-vector obstruction — sharp constant is $7/2$ for every $d$

**Theorem.** For every $d\ge1$ and $\rho>0$, $Q_d(\rho)$ is nonempty **iff** $\rho\le 7/2$. Equivalently
$$\sup_{x\in Q_d,\ x\ne0}\Big(\sum_a x_a\Big)^{1/d}=\frac72,$$
attained by the uniform vector $x_a=\rho^d/7^d$ at $\rho=7/2$ (i.e. $x_a=1/2^d$).

**Proof.**
1. For $x_a=\rho^d/7^d$: $x\ge0$, $\sum x=\rho^d$.
2. For $\chi\ne0$ at least one coordinate $\chi_j\ne0$, and the 1D character sum vanishes, so $\hat x(\chi)=\frac{\rho^d}{7^d}\sum_z e^{-2\pi i\chi\cdot z/7}=0$. Thus the uniform vector satisfies **all** non-principal Fourier zeros (in particular $B_0\setminus\{0\}$).
3. Every $2^d$-clique $a+\{0,1\}^d$ has sum $2^d\rho^d/7^d=(2\rho/7)^d$, which is $\le1$ iff $\rho\le7/2$. Hence the uniform vector lies in $Q_d(\rho)$ for every $\rho\le7/2$.
4. Conversely, summing the clique inequality over all $7^d$ translates: each vertex is covered $2^d$ times, so $2^d\sum x=2^d\rho^d\le7^d$, i.e. $\rho\le7/2$. Hence $Q_d(\rho)=\varnothing$ for $\rho>7/2$. $\square$

**Exact gap:** $7/2-\vartheta=0.18233279260590418$.

**Consequence.** Any inequality valid on the stated constraint system (nonnegativity + Fourier zeros on $B_0\setminus\{0\}$ + $2^d$-clique sums $\le1$) must hold at the uniform vector for every $\rho\le7/2$. Therefore **no such inequality can prove $\rho_*<\vartheta$** (or any bound below $7/2$) for any $d$. The Fourier-zero conditions are satisfied identically by the uniform vector and give zero leverage against it; only the clique constraints bound it, and they give exactly $7/2$. This is a sharp no-go for the whole variational/spectral dual programme on those hypotheses.

`output.json` verifies the uniform feasibility at $\rho=\vartheta$ ($d=1..7$: clique sums $(2\vartheta/7)^d=0.9479,0.8985,0.8517,0.8073,0.7653,0.7254,0.6876<1$; max non-principal FFT coefficient / $\rho^d$ below $2.4\times10^{-13}$), at $\rho=7/2$ (clique sum exactly 1), and the violation of the averaged clique inequality for $\rho=7/2+10^{-6}$.

## 3. Result B (exact derivation + numerical table): weighted-Parseval Fourier-uncertainty bound

The natural all-d Fourier-uncertainty inequality uses $g=1-K*x$, $\hat g(\chi)=-\hat K(\chi)\hat x(\chi)$ for $\chi\ne0$, $|\hat K(\chi)|^2=w(\chi)=\prod_j4\cos^2(\pi\chi_j/7)$. For a **0/1 indicator** $x$ (Booleanity $\sum x_a^2=\sum x_a=a=\rho^d$) with $\hat x=0$ on $B_0\setminus\{0\}$ and clique sums $\le1$:

1. Parseval: $\sum_{\chi\in A_0}|\hat x(\chi)|^2=N\sum_a x_a^2-a^2=a(N-a)$.
2. Parseval for $g$: $\sum_{\chi\ne0}w(\chi)|\hat x(\chi)|^2=N\sum_a g_a^2-G^2$, $G=\sum g=N-ca$.
3. $0\le g\le1$ gives $\sum g_a^2\le\sum g_a=G$, so $\sum_{\chi\ne0}w(\chi)|\hat x(\chi)|^2\le G(N-G)=ca(N-ca)$.
4. $w(\chi)\ge w_{\min}(d)=\lambda\mu^{d-1}$ on $A_0$, where $\lambda=4\cos^2(3\pi/7)=2-2\cos(\pi/7)=0.198062264195$, $\mu=4\cos^2(2\pi/7)=1.554958132087$. Hence $w_{\min}(d)\,a(N-a)\le ca(N-ca)$.
5. Rearranging:
$$\rho\le\rho_{\rm unc}(d):=\left(\frac{7^d(2^d-w_{\min}(d))}{4^d-w_{\min}(d)}\right)^{1/d}.$$

At $d=1$ this is **exactly** $\vartheta$ (since $\lambda=2-2\cos(\pi/7)$ gives $7(2-\lambda)/(4-\lambda)=7\cos(\pi/7)/(1+\cos(\pi/7))$). For $d\ge2$ it strictly **exceeds** $\vartheta$ and tends to $7/2$:

| d | $w_{\min}(d)$ | $\rho_{\rm unc}(d)$ | $\rho_{\rm unc}(d)-\vartheta$ |
|---:|---:|---:|---:|
| 1 | 0.198062 | 3.317667207 | ≈0 (equals $\vartheta$) |
| 2 | 0.307979 | 3.395398107 | +0.077730900 |
| 3 | 0.478894 | 3.437314454 | +0.119647246 |
| 4 | 0.744660 | 3.461065401 | +0.143398194 |
| 5 | 1.157915 | 3.475082099 | +0.157414891 |
| 6 | 1.800509 | 3.483648638 | +0.165981430 |
| 7 | 2.799716 | 3.489044861 | +0.171377654 |
| 12 | 25.451152 | 3.498182943 | +0.180515735 |
| $\infty$ | — | → 3.5 | → +0.182332793 |

**Conclusion.** The weighted-Parseval Fourier-uncertainty dual certifies the correct 1D value $\vartheta$ at $d=1$ but fails to prove any sub-$\vartheta$ bound for every $d\ge2$; asymptotically it saturates the clique bound $7/2$. This is not a finite-record artifact: it follows from the uniform vector (Result A) and, even after adding Booleanity, from the table above. Anything that beats $7/2$ (hence $\vartheta$) must use an extra constraint that excludes the uniform vector: e.g. the Lovász complementary-slackness quadratic at $\rho<\vartheta$, degree-4/Lasserre-2 3-point moment constraints, or a genuinely nonconvex inverse-theorem input. Passing the Species-1 gate on finite records cannot substitute for this.

The script also sanity-checks the exact weighted Parseval identity on random (non-Boolean) $x$ at $d=2,3$ (max relative residual $4.0\times10^{-15}$) and verifies $0\le W\le G(N-G)$.

## 4. Corrected-benchmark evaluation (numerical, finite-level only)

Inputs: d=4 M=108; d=5 M=367; **d=6 M=1118** (`runs/round1/pod4_witness/data/d6_stage25_1118.txt`, SYNC_01 E3); d=7 M=3670 (JSON) and M=3686. All five loaded, unique, and verified independent (0 adjacent pairs via exact-rounded FFT autocorrelation); Parseval residual $<10^{-15}$.

| record | d | M | $M^{1/d}$ | $M/\vartheta^d$ | $B_0$ nonprincipal leakage | $W/[G(N-G)]$ |
|---|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | 3.223709795 | 0.891441 | 0.069286338 | 1.000000000000 |
| M367_d5 | 5 | 367 | 3.257865967 | 0.913066 | 0.059929118 | 1.000000000000 |
| **M1118_d6** | **6** | **1118** | **3.221614965** | **0.838388** | **0.045895528** | **1.000000000000** |
| M3670_d7 | 7 | 3670 | 3.230263939 | 0.829538 | 0.017509105 | 1.000000000000 |
| M3686_d7 | 7 | 3686 | 3.232272032 | 0.833155 | 0.020460612 | 1.000000000000 |

- Every record is a **Boolean clique-feasible** point: clique sums are 0/1, so $g=1-K*x$ is 0/1 and the weighted-Parseval inequality is **saturated**, $W=G(N-G)$ (max relative residual $1.0\times10^{-15}$). These are the record codes, not points of $P_d(\vartheta)$.
- Every record has **nonzero nonprincipal $B_0$ Fourier mass** (leakage 1.751%–6.929%; d=6 M=1118: 4.590%), so every record violates the optimal-face zero condition $\hat x=0$ on $B_0\setminus\{0\}$ and lies **outside** the Fourier-zero affine face. $W_{A_0}$ exceeds the flux-face lower bound $w_{\min}M(N-M)$ by factors 3.99–13.43.
- Record rates $M^{1/d}$ are all below $\vartheta$ (max 3.257866), as expected for lower-bound benchmarks; the gap $\vartheta-3.257866=0.059801$ is not certified as an upper bound by anything here.
- The corrected d=6 code M=1118 replaces the superseded M=1109; the leakage value 4.590% is the d=6 value computed here (b=1 diagnostics on the corrected benchmark are in p3-w02/p3-w12 outputs and agree on M=1118).

No derived margin is packaged as a Species-1 candidate: the only margins above (leakage, $W$ ratio, rates) are finite diagnostic numbers, not all-d certificates, and the assignment explicitly excludes "another fixed-record diagnostic". `is_candidate: false`, `gate_passed: false`.

## 5. Files and falsifier

- `script.py` — standalone runnable analysis (stdlib + numpy; walks up to the repo root; no pod-lib imports).
- `output.json` — exact captured stdout of `script.py` (JSON with proofs-as-data, tables, checks).
- `submission.json` — submission record.
- `README.md` — this file.

**Falsifier.** (i) The no-go is refuted by any $d\ge1$, $\rho>7/2$ and $x\ge0$ with $\sum x=\rho^d$, $\hat x=0$ on $B_0\setminus\{0\}$, all $2^d$-clique sums $\le1$ (impossible: summing cliques gives $2^d\rho^d\le7^d$). (ii) The $\rho_{\rm unc}$ table is refuted by a 0/1 $x$ at some $d\ge2$ with $\sum x=\rho^d$, $\hat x=0$ on $B_0\setminus\{0\}$, clique sums $\le1$, and $\rho^d>7^d(2^d-w_{\min}(d))/(4^d-w_{\min}(d))$; the script's table can be re-derived from $\lambda,\mu$ by three lines. (iii) Benchmark diagnostics are refuted by re-running `script.py` on the corrected files and comparing FFT leakage / $W$.
