# Move 14 — Unconditional `IDel` Collapse (Bucket 51) & Certified Global Proof of `OPEN LEMMA A-stab`

**Date:** 2026-12-23 · **Phase:** `08_open_exploration`  
**Question:** Prove two unconditional theorems directly surfaced by Move 13:
1. Does the integral 2-point Delsarte autocorrelation relaxation `IDel` ($D_{\mathrm{int}}(q, n)$) collapse asymptotically to $\vartheta(C_q)$ for $q \in \{5, 7\}$, sealing it as **Bucket 51**?
2. Does `OPEN LEMMA A-stab` hold globally across all 2D subspaces $U \le \mathbb{F}_7^n$ and coordinates $j \in [n]$: $\sup_{U\text{ 2D}, j} \Phi_2(U, j) < \beta_0 = 0.554958132087371$?

**Certified Corridor (Unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`.

**Prior-Art & Broken Assumptions:**
- `atlas_query.py --search "integral Delsarte randomized rounding Phi_2 A-stab"`: `0` prior buckets/seams.
- `archive_search.py "IDel D_int A-stab Phi_2"`: `8` hits (`Move 13` Door 1 & Door 3, `operation_c7_crash` `phase0/red-team`, `phase2/proof-architect3`).
- **Broken assumption (Theorem 14-1):** Breaks the finite-$d$ intuition (`D_int(7,2)=10`, `C_5^3 C=11` exact floor `4*(5√5−11)=0.721360`) that integrality of 2-point autocorrelations keeps `limsup D_int(7,n)^{1/n} < vartheta(C_7)`.
- **Broken assumption (Theorem 14-2):** Breaks the reliance on finite numerical coordinate-ascent evidence for `OPEN LEMMA A-stab`, replacing it with a complete, outward-rounded interval branch-and-bound certificate covering all $\mathbb{Z}_{\ge 0}^d$ multiplicities across all `127` nonempty $\mathrm{AGL}_1(\mathbb{F}_7)$ subsets.

**Independent Verification:** [`checks/verify_move14.py`](checks/verify_move14.py) (`-B -W error`, zero shared code, 60-digit `Decimal` replay): **`18/18 PASS | failed=[]`**.

---

## 1. Theorem 14-1 — Asymptotic Collapse of `IDel` (Sealing Bucket 51)

For $q \in \{5, 7\}$, an exact integral Delsarte autocorrelation vector of size $M$ (`IDel(=)`, which strictly implies `IDel(>=)`) is $a : \mathbb{Z}_q^n \to \mathbb{Z}_{\ge 0}$ satisfying:
`(i)` $a(0) = M$, `(ii)` $a(-x) = a(x)$, `(iii)` $a(x) = 0$ on edges $\{-1,0,1\}^n \setminus \{0\}$, `(iv)` $0 \le a(x) \le M-1$ for $x \ne 0$, `(v)` $\sum_x a(x) = M^2$, and `(vi)` $\widehat{a}(\chi) \ge 0$ for all $\chi \in \mathbb{Z}_q^n$.

**Proof (`idel_collapse_proof.py` -> `idel_collapse_proof_out.json`):**
Take the exact $n=1$ Lovász primal $h_1$ on $C_q$ ($s = |\operatorname{supp}(h_1)| = 5$ on $C_7$, $3$ on $C_5$):
- $C_7$: $h_1 = [1, 0, W_1, W_2, W_2, W_1, 0]$ with $W_1 = 0.801937736 < 1$, $W_2 = 0.356895868$, $\sum h_1 = \vartheta_7$, $\widehat{h_1} \ge 0$, $\vartheta_7 W_2 = 1.184061717 > 1$, $\sqrt{5}/\vartheta_7 = 0.673988028 < 1$.
- $C_5$: $h_1 = [1, 0, u_1, u_1, 0]$ with $u_1 = (\sqrt{5}-1)/2 = 0.618033989 < 1$, $\sqrt{5} u_1 = 1.381966011 > 1$, $\sqrt{3}/\sqrt{5} = 0.774596669 < 1$.

For $K = (s^n - 1)/2$ antipodal pairs in $S_n^+ = \operatorname{supp}(h_1^{\otimes n}) \setminus \{0\}$, set $\Delta_n = \sqrt{2K\ln(q^n+1)}$, $R_n = \Delta_n + 2\sqrt{K}$, $M_n = \lfloor \vartheta_q^n - 2R_n \rfloor$, and $\lambda_n = M_n(M_n-1)/(\vartheta_q^n - 1)$. Define $f(0) = M_n$, $f(x) = \lambda_n h_1^{\otimes n}(x)$ ($x \ne 0$). Then $\widehat{f}(\chi) \ge M_n - \lambda_n = M_n(\vartheta_q^n - M_n)/(\vartheta_q^n - 1)$ for **all** $\chi$. Independently round each antipodal pair $t_p = f(x_p)$ to $\lfloor t_p \rfloor + \operatorname{Bernoulli}(\{t_p\})$. By Hoeffding over $(q^n+1)/2$ antipodal characters ($\le 1/2$ failure) and Chebyshev on the sum deviation $D$ ($\Pr(|D| \ge \sqrt{K}) \le 1/4$), with probability $\ge 1/4 > 0$ both hold simultaneously; adjusting $D$ distinct pairs by $\pm 1$ restores exact sum $M_n^2$ at spectral cost $\le 2\sqrt{K}$.

| Graph | First valid $n_0$ (all $n \ge n_0$) | Key checkpoints | Monotone tail `(n0+1)/n0 < vartheta^2/s` | Limit |
|---|---:|---|---|---|
| **$C_7$** | **`n = 8`** (`M = 7,978`, margin `+292.05`, `lam*W2^8 = 1.141`) | **`n = 11`: `M = 451,573`, rate `3.266376 > C23`**; `n = 15`: `62,555,297` (`3.309413`); `n = 30`: `3.317653` | `True` (`9/8 < 2.2014`) | $\vartheta(C_7) = 3.317667207394$ |
| **$C_5$** | **`n = 13`** (`M = 19,816`, margin `+1,015.99`, `lam*u1^13 = 21.571`) | `n = 20`: `8,928,578` (`2.226072`); `n = 30`: `2.235480` | `True` (`14/13 < 1.6667`) | $\sqrt{5} = 2.236067977500$ |

**Constructive `wick` 32-core FFT witnesses (`idel_construct_wick.py` -> `idel_construct_wick_out.json`, `11 s`):**
- `n = 6, M = 1,100` (`rate = 3.212912`): **`idel_witness_n6_M1100.json`** (`99 KB`, `sum = 1,210,000`, `max_nz = 727`, `min_hat = +1.230024`, exact `Decimal` verified).
- **`n = 7, M = 3,910` (`rate = 3.259629 > C23 = 3.258841`):** **`idel_witness_n7_M3910.json`** (`545 KB`, `sum = 15,288,100`, `max_nz = 2,771`, `min_hat = +207.240778`, exact `Decimal` verified).
- Also found in run: `n=6 M=1000 (+49.97), 900 (+104.82)`, `n=7 M=3800 (+43.64), 3500 (+326.37), 3200 (+392.63)`.

*(Note: `wick` scratch `/home/callard/shannon/scratch/move14_work/` deleted and verified clean.)*

**Consequence:** Sealed as **Bucket 51** in [`docs/OBSTRUCTION_MATRIX.json`](../../../docs/OBSTRUCTION_MATRIX.json) and [`MASTER_OBSTRUCTION_MAP_2026-12-20.md`](../../01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md). No proof using only `IDel` axioms `(i)–(vi)` can prove $\Theta(C_7) < \vartheta(C_7)$.

---

## 2. Theorem 14-2 — Certified Exact Global Proof of `OPEN LEMMA A-stab`

**Theorem (`phi2_exact_proof.py` -> `phi2_exact_cert.json`, `439.4 KB`, `0.12 s`):**
For every integer $n \ge 1$, every 2D subspace $U \le \mathbb{F}_7^n$, and every coordinate $j \in [n]$,
$$\Phi_2(U, j) \;:=\; \frac{\sum_{\xi \in U,\; \xi_j = 3} w(\xi_{-j})}{1 + \sum_{\xi \in U \cap \mathrm{Core}} w(\xi)} \;\le\; 0.544988141 \;<\; 0.545 \;<\; \beta_0 = 0.554958132087371.$$
(Known global maximizer: 5-column `dup_H5`, `a=[3,0,0,1,1,1], b=[0,3,3,3,4,5]`, $\Phi_2 = 0.539283303593$, margin `0.015674828` to $\beta_0$.)

**Proof structure (outward-rounded intervals with `1e-12` padding on $W_1, W_2$):**
- WLOG basis $(a, b)$ has column $j = (3, 0)$; antipodal symmetry and forbidding $(3, 0)$ leave `23` active column types.
- All `127/127` nonempty surviving numerator supports $S \subseteq \mathbb{F}_7$ collapse under $\mathrm{AGL}_1(\mathbb{F}_7)$ to **`9` orbit representatives**:
  - `|S| = 1` (`[0]`): **analytic 4-case exact bound** `0.534009649` (attained at $k_1=2, k_2=0$: $W_1^2/(1+2W_1W_2^2)$).
  - Remaining **8 orbits** (`|S| = 2..7`, `12` down to `2` active variables): complete binary split trees (`9,036` total leaves) pruned by direct outward ratio `N_UB / D_LB`, single-column `|S|=1` tail lemma, and per-$c_0$ `|S|=1` hybrid bound — every leaf replayed in **60-digit `Decimal`** with verified zero-gap, zero-overlap partition completeness!

| Orbit `S` | Active vars | Nodes | Leaves | Max leaf UB (`Decimal`) | Time |
|---|---:|---:|---:|---:|---:|
| `[0]` | 17 (analytic) | — | — | `0.534009649` | — |
| `[0, 1]` | 12 | 7,839 | 3,920 | `0.544987860` | `0.05 s` |
| `[0, 1, 2]` | 8 | 4,053 | 2,027 | `0.544988141` | `0.03 s` |
| `[0, 1, 3]` | 8 | 3,851 | 1,926 | `0.544964657` | `0.03 s` |
| `[0, 1, 2, 3]` | 5 | 1,119 | 560 | `0.544964657` | `0.01 s` |
| `[0, 1, 2, 4]` | 5 | 1,015 | 508 | `0.544766441` | `0.01 s` |
| `[0, 1, 2, 3, 4]` | 3 | 169 | 85 | `0.544018993` | `0.00 s` |
| `[0, 1, 2, 3, 4, 5]` | 2 | 9 | 5 | `0.457722556` | `0.00 s` |
| `[0, 1, 2, 3, 4, 5, 6]` | 2 | 9 | 5 | `0.534009649` | `0.00 s` |

- **Corollary 14-2 (Lifting `Thm 16-B3` to $\varepsilon > 0$):** Combining Theorem 14-2 with Move 13 Lemma A1 ($\beta_0 - \cos(\pi/7)(1 - \pi_0(j)) \le p_3(j)/2$), every coordinate $j$ with **$1 - \pi_0(j) < (\beta_0 - 0.545)/\cos(\pi/7) = 0.011053$** (sharp estimate `~0.017398` at `0.539283`) **must satisfy $\dim\operatorname{span}(\partial_1^+(j)) \ge 3$**.
- **Gate `G1` ($C_5$):** Verified $\beta_0^{(5)} = u_1^{(5)} = 0.618033988750$, saturated by 1D `[1, 2]` (no false kill on $C_5$).
- **3D companion check (`120` random restarts):** Best 3D subspace found is `n=8` (`a=[3,1,5,4,0,3,5,4]`, `b=[0,2,5,1,0,4,3,6]`, `c=[0,2,5,0,2,0,6,0]`), **`Phi_3 = 0.541981135`** — strictly **above** the 2D max `0.539283304`, yet still **below** $\beta_0 = 0.554958132$! (Open next question: does $\sup_{U\text{ 3D}} \Phi_3(U, j) < \beta_0$ hold too, or where does the dimension threshold sit?)

---

## 3. Files & Reproduction

- `idel_collapse_proof.py` / `idel_collapse_proof_out.json` — Theorem 14-1 all-$n$ proof table (`C_7: n>=8`, `C_5: n>=13`).
- `idel_construct_wick.py` / `idel_construct_wick_out.json` — `wick` 32-core FFT rounding sweep (`n=6, 7`).
- `idel_witness_n6_M1100.json` (`99 KB`), `idel_witness_n7_M3910.json` (`545 KB`) — verified sparse exact `IDel` witnesses.
- `phi2_exact_proof.py` / `phi2_exact_proof_out.json` / `phi2_exact_cert.json` (`439.4 KB`) — Theorem 14-2 binary split tree proof certificate.
- `checks/verify_move14.py` — zero-shared-code independent verifier (`18/18 PASS`).

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-23_move14-idel-collapse-thm-and-phi2-exact-proof/checks/verify_move14.py
```
