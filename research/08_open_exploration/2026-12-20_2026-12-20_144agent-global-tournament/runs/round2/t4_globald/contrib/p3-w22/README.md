# p3-w22 — T-4: additive energy + clique-coupling all-d attempt (KILLED)

**Agent:** `p3-w22` · **Pod:** `pod3_globald` · **Workstream:** `t4_globald` (T-4, ORD-8) · **Round:** 2
**Status:** `killed` as an all-d route · `all_d_proof_status`: **no all-d bound below $\vartheta(C_7)^d$ proved** · `is_candidate: false`, `gate_passed: false`
**Claim:** the exact additive energy, 4th/6th Fourier moments, and $2^d$-clique constraints do **not** give a bound below $\vartheta(C_7)^d$; the failure is quantified with exact constants and a full Fourier-cone LP relaxation. Finite LP values and diagnostic records are numerical only, not a proof for all $d$ or all graphs.

**Artifacts (this directory):** `script.py` (standalone; loads the corrected seeds directly), `output.json` (exact captured stdout), `submission.json`, `README.md`.
Reproduce: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json` (≈1.8 s, exit 0, stderr empty).

---

## 1. Exact all-d identities for any independent set $I\subset\mathbb Z_7^d$

Let $M=|I|$, $n=7^d$, $W=\{0,\pm1\}^d$ ($|W|=3^d$), $r(e)=|I\cap(I+e)|$, $m(\chi)=|\hat{\mathbf 1}_I(\chi)|^2$, $\hat y(\chi)=\sum_{v\in I}e^{-2\pi i\chi\cdot v/7}$.

- $r(0)=M$, $\;r(e)=0$ for $e\in W\setminus\{0\}$, $\;r(e)\ge0$, $\;\sum_e r(e)=M^2$. Equivalently the window identity
  $$\frac{1}{7^d}\sum_\chi m(\chi)K(\chi)=M,\qquad K(\chi)=\prod_{j=1}^d\bigl(1+2\cos(2\pi\chi_j/7)\bigr).$$
- $2^d$-clique packing: each translate of $Q=\{0,1\}^d$ contains at most one point of $I$, and the sets $a+Q$ ($a\in I$) are pairwise disjoint, so $M\le(7/2)^d$. Equivalently the clique identity
  $$\frac{1}{7^d}\sum_\chi m(\chi)W_{\!c}(\chi)=2^dM,\qquad W_{\!c}(\chi)=\prod_{j=1}^d\bigl(2+2\cos(2\pi\chi_j/7)\bigr).$$
  In $r$-space this identity reduces to $r(0)\,2^d=M2^d$, since the inverse Fourier transform of $W_{\!c}$ is supported on $W$ and $r|_{W\setminus\{0\}}=0$; it carries no extra information once the exact zero pattern is imposed.
- Additive energy (4th Fourier moment):
  $$E_{\rm add}:=\frac{1}{7^d}\sum_\chi m(\chi)^2=\sum_e r(e)^2.$$
- 6th Fourier moment (3-fold additive energy):
  $$T:=\frac{1}{7^d}\sum_\chi m(\chi)^3=\sum_s R_3(s)^2,\qquad R_3=\mathbf 1_I*\mathbf 1_I*\mathbf 1_I,\quad \sum_s R_3(s)=M^3.$$

## 2. Exact constants / why the attempt is vacuous

1. **Additive-energy lower bound from the exact zero window.**
   $r$ is supported on $\{0\}\cup(\mathbb Z_7^d\setminus W)$, and $\sum_{e\notin W}r(e)=M^2-M$. Cauchy–Schwarz gives
   $$E_{\rm add}\ge E_{\rm lb}:=M^2+\frac{(M^2-M)^2}{7^d-3^d}.$$
   (Also $E_{\rm add}\ge M^4/7^d$ by Cauchy on the Fourier sum.)
2. **Additive-energy upper bound.** $r(e)\le M$ for every $e$, hence $E_{\rm add}\le M\sum_e r(e)=M^3$.
3. **Additive-energy alone gives only $M\le 7^d-3^d+1$.** Indeed $E_{\rm lb}\le E_{\rm add}\le M^3$ rearranges to
   $M^2(M-1)\bigl[(7^d-3^d)-(M-1)\bigr]\ge0$, so for $M>1$
   $$M\le 7^d-3^d+1.$$
   This is far weaker than the clique bound $(7/2)^d$: ratios `15.47, 31.54, 63.60, 127.66` at $d=4,5,6,7$ (exact integers: $2321,16565,116921,821357$ versus $150.0625,525.21875,1838.265625,6433.9296875$).
4. **Moment inequalities are strictly slack at the clique scale.** For any nonnegative profile $\mu_\chi=m(\chi)/M^2\in[0,1]$ with $\mu_0=1$ and $\sum_\chi\mu_\chi=7^d/M$,
   $$E_{\rm add}=\frac{M^4}{7^d}\sum_\chi\mu_\chi^2\in[M^2,M^3],\qquad T=\frac{M^6}{7^d}\sum_\chi\mu_\chi^3\in[M^6/7^d,M^5],\qquad E_{\rm add}^2\le MT.$$
   These follow automatically from $0\le\mu\le1$, $\mu_0=1$ and Parseval, so adding 4th/6th moments cannot strengthen any linear Fourier-positivity relaxation. At $M=(7/2)^d$ the exact slacks are:
   - $E_{\rm lb}/M^3$ = `0.070486805516` (d4), `0.033491788795` (d5), `0.016249312346` (d6), `0.007986293308` (d7), while the upper bound is $1$;
   - $T_{\rm lb}/(M^5)=(M^6/7^d)/M^5=M/7^d=2^{-d}$ = `0.0625, 0.03125, 0.015625, 0.0078125` (d4..d7), while the upper bound is $1$.
   Hence both inequalities have a factor $2^{\Theta(d)}$ of slack; no contradiction can be derived at the clique bound.

**Strongest all-d bound obtainable from these three families:** just the $2^d$-clique bound $M\le(7/2)^d$ (rate $3.5>\vartheta(C_7)\approx3.317667$). The additive-energy/Fourier-moment bounds are weaker or vacuous at that scale.

## 3. Strengthened Fourier-cone LP (numerical relaxation)

To make sure no linear combination of the exact identities was missed, we solved the symmetry-reduced LP over all exact linear constraints of the Fourier profile: $\mu_\chi\in[0,1]$, $\mu_0=1$, $\sum\mu=7^d/M$, the window and clique identities, **all** $r(e)=0$ for $e\in W\setminus\{0\}$ and $r(e)\ge0$ for every $e$. Orbits are multisets of $|\chi_j|\in\{0,1,2,3\}$ (signed coordinate permutations). HiGHS LP, float64 (numerical):

| d | M_LP | rate $M_{\rm LP}^{1/d}$ | ratio to $\vartheta^d$ | $E/M^3$ at optimum | $T/M^5$ at optimum |
|---:|---:|---:|---:|---:|---:|
| 2 | 11.006916 | 3.317667 | 1.000000 | 0.5866 | 0.4044 |
| 3 | 35.897761 | 3.298799 | 0.983035 | 0.3012 | 0.1528 |
| 4 | 137.024203 | 3.421364 | 1.131009 | 0.4645 | 0.2378 |
| 5 | 443.643183 | 3.383816 | 1.103747 | 0.1195 | 0.0416 |
| 6 | 1825.474359 | 3.495929 | 1.368922 | 0.0806 | 0.0198 |
| 7 | 6392.477991 | 3.496770 | 1.444906 | 0.0791 | 0.0193 |
| 8 | 22423.451507 | 3.498145 | 1.527706 | 0.1208 | 0.0179 |

The LP optima **exceed $\vartheta(C_7)^d$ for every $d=4,\dots,8$** and climb to $3.5=7/2$. At these optima $r(e)/M\in[0,1]$, $E/M^3$ lies strictly inside $[1/M,1]$, and $T/M^5$ strictly inside its allowed interval (e.g. at d=7, $E/M^3=0.0791$ vs lower bound $E_{\rm lb}/M^3\approx0.00794$, factor 9.97; $T/M^5=0.0193$ vs lower bound $2^{-7}=0.0078125$). Thus even the full linear Fourier/additive-energy/clique cone cannot rule out densities above $\vartheta^d$. The LP values are finite-d numerical; they are not an all-d theorem, but together with the exact analytic slacks above they kill this route.

## 4. Corrected canonical codes — exact ledger

Corrected benchmark per SYNC_01 E3: **d6 is M=1118**, not 1109. Inputs: `seed_d4_108.txt`, `seed_d5_367.txt`, `runs/round1/pod4_witness/data/d6_stage25_1118.txt` (comment line skipped), `d7_seed_3670_chiral.json`, `seed_d7_3686.txt`. All pass exact independence (adjacent pairs 0, $\sum_{e\in W}r(e)=M$), Parseval 1.0, integer $r$ autocorrelation rounding ≤2.3e-12.

| code | d | M | $E_{\rm add}$ exact int | $E_{\rm add}/M^3$ | $(3/7)^d$ | ratio | $T$ exact int |
|---|---:|---:|---:|---:|---:|---:|---:|
| M108_d4 | 4 | 108 | 249,980 | 0.198442183610222 | 0.0337359433569 | 5.8822 | 1,401,098,742 |
| M367_d5 | 5 | 367 | 6,674,267 | 0.13502226331755526 | 0.0144582614387 | 9.3388 | 360,328,201,213 |
| **M1118_d6** | 6 | **1118** | **55,406,510** | **0.03964928724195948** | 0.0061963977594 | 6.3988 | 28,583,418,364,364 |
| M3670_d7 | 7 | 3670 | 3,147,582,010 | 0.06367645270526634 | 0.0026555990398 | 23.9782 | 11,673,776,230,723,234 |
| M3686_d7 | 7 | 3686 | 1,871,432,138 | 0.03736870869050153 | 0.0026555990398 | 14.0717 | 6,780,512,927,365,190 |

Minimum $E_{\rm add}/M^3$ per dimension: `d4 0.198442183610222, d5 0.13502226331755526, d6 0.03964928724195948, d7 0.03736870869050153`. All exceed $(3/7)^d$ at the tested dimensions; they are finite-level numerical values on fixed records only. **No candidate is packaged** because T-4 targets an all-d theorem/failure, this route is killed, and a finite diagnostic is not a Θ(C₇) bound (`is_candidate=false`, `gate_passed=false`).

Exact fractions for $E_{\rm add}/M^3$ (from `output.json`):
`M108 62495/314928`; `M367 6674267/49430863`; `M1118 27703255/698707516`; `M3670 314758201/4943086300`; `M3686 935716069/25040096428`.

## 5. Prior art, bucket statement, falsifier

Read-only FTS5 queries on `memory/ARCHIVE_INDEX.sqlite` (2026-12-20): `"additive energy" AND "clique"`; `"additive energy" AND "independent set"`; `"additive energy" AND "Fourier"`; `"sixth moment" AND "C7"`; `"3/7" AND "clique"`; `"collision" AND "independent set" AND "C7"`; `"additive energy" AND "vartheta"`; `"additive energy" AND "Cauchy-Schwarz" AND "clique"`. Closest closed buckets: **12** (low-order U²/Cauchy–Schwarz additive energy), with contexts **9, 19, 25, 26, 27** ($2^d$-cube, degree-2/2-point clique LP, fixed-level Lasserre/Terwilliger). `p3-w03` T-4 triage lists the additive-energy+clique route R04 as closed as stated; the present report supplies the exact constants and the full Fourier-cone LP failure. No closed assumption is broken and no new mechanism is proposed.

**Falsifier:** produce an independent set $I\subset C_7^{\boxtimes d}$ with $M>\vartheta(C_7)^d$ (in particular above the LP optimum), or a valid all-d inequality in this family whose Fourier-cone LP rate is below $\vartheta(C_7)$. The finite ledger is refuted by any recomputation mismatch in the exact integer $E_{\rm add}$ or $T$, any nonzero adjacent-pair count, or any failure of $E_{\rm lb}\le E_{\rm add}\le M^3$, $M^6/7^d\le T\le M^5$, $E_{\rm add}^2\le MT$.
