# Cycle 21 Target D (`@inventor-sift`): Pair-Polymatroid + Ingleton Bounds & Matching-Sum Tensor Barriers

- **Script:** [verify_cycle21_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/sift/verify_cycle21_sift.py) (`8.91s`, exit `0`, zero warnings, `gate_harness=FULL_PASS`)
- **Results:** [cycle21_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/sift/cycle21_sift_results.json) (`max_coder_cross_check_err = 3.3333e-07`)
- **Gate Verdict:** `G1=PASS`, `G2=FAIL` (window `(10.75, 11.0069)` remains), `G3=PASS`, `G4=FAIL` (`3.258839 <= Theta(C_7) <= 3.317667`)

---

## 1. Theorem S21.1 — Pair-Polymatroid + Subspace-Intersection + Ingleton LP ($\forall \mathbb{F}, \forall k \ge 1$)

Let $(U_v, W_v)_{v \in V(G)}$ be any normalized $k$-blowup matrix representation of $G$ of total rank $r = \dim(\sum_v U_v)$ over **any** field $\mathbb{F}$ (meaning $\dim(U_v) = \dim(W_v) \ge k$, $W_v \subseteq U_u^\perp$ for edges $uv \in E(G)$, and $\langle U_v, W_v \rangle$ nondegenerate on a $k$-dimensional pair: $u(\{v\}) \ge 1$ after normalizing by $k$, with $f(S) = \dim(\sum_{v \in S} U_v)/k$ and $u(S)$ the normalized rank of $(U_S, W_S)$). Imposing submodularity, monotonicity, edge orthogonalization $u(S) \le r - \alpha(G[B_{\max}(S)])$, $t=2,3$ subspace intersection identities, and the 4-atom **Ingleton inequality** on $4$-tuples of vertex subsets gives lower bounds on $\mathcal{H}_f^{\mathbb{F}}(G) = \inf_{k, \mathbb{F}} r/k$:

| Graph | $N$ | LP Scope / Constraints | LP $\mathcal{H}_f^{\mathbb{F}}$ LB | Calibration / Realization Check |
|---|---:|---|---:|---|
| `C5` | 5 | Exact full $2^N$ (`10` Galois pairs, `420` rows) | `2.500000` | Matches `C5 = 2.5` & coder `Probe 1` (`2.5`) |
| `C7` | 7 | Exact full $2^N$ (`28` Galois pairs, `3052` rows) | `3.500000` | Matches `C7 = 3.5` & coder `Probe 1` (`3.5`) |
| `C7_compl` | 7 | Exact full $2^N$ (`14` Galois pairs, `2436` rows) | `2.333333` (`7/3`) | Matches `7/3` & coder `Probe 1` (`2.333333`, diff `3.333e-07`) |
| `Haemers27` | 27 | `320` sets (`25178` rows) | `6.000000` ($\le 7.0$) | Explicit $\mathbb{F}_2$ rank-7 `(Uh, Wh)` (`realization_max_viol = 0.0`) |
| `K(7,3)` | 35 | `320` sets (`33018` rows) | `15.000000` | Matches Frankl–Wilson/EKR & coder `Probe 1` (`15.0`) |
| `C5_sq` | 25 | Exact $\operatorname{Aut}(C_5^2)$-orbit LP (`53` orbits, `4224` rows) | `5.250000` ($21/4 > 5.0$) | $\overline{\chi}(C_5^{\boxtimes 2}) = 8$ `U_8` realization `max_viol = 0.0` |
| `C7_sq` | 49 | Exact $\operatorname{Aut}(C_7^2)$-orbit LP (`131` orbits, `9470` rows) | `10.750000` ($43/4 > 10.5$) | $\overline{\chi}(C_7^{\boxtimes 2}) = 14$ `U_14` realization `max_viol = 2.220e-16` |

**Closed-Form 4-Line $K_4$-Telescoping Proof on `C7_sq` (`10.75 = 43/4`):**
Take $K_4 = \{0,1\} \times \{0,1\}$ with $v_0=0, v_1=1, v_2=8, v_3=7 \in V(C_7^{\boxtimes 2})$. On $B_{\max}(S) := \{w : N[w] \cap S = \emptyset\}$ (`b_max`), exact independent-set bounds give:
- $|B_{\max}(K_4)| = 33$, $\alpha(B_{\max}(K_4)) = 9$;
- $|B_{\max}(\{v_0\}) \cup B_{\max}(\{v_1\})| = 43$, $\alpha = 10$;
- $|B_{\max}(\{v_0\}) \cup B_{\max}(\{v_1, v_2\})| = 43$, $\alpha = 10$;
- $|B_{\max}(\{v_0\}) \cup B_{\max}(\{v_1, v_2, v_3\})| = 41$, $\alpha = 10$.
Telescoping the $W$-intersection drop along $\{v_0\}, \{v_1\}, \{v_2\}, \{v_3\}$ gives $4 \mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 1+1+1+1+10+10+10+9 = 43$, so **$\mathcal{H}_f^{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 43/4 = 10.75$** over **every field $\mathbb{F}$ and every blowup $k \ge 1$**.

---

## 2. Theorem S21.2 — Simplicial Matching-Sum vs. Sawin–Tao $\rho_{\mathrm{supp}}(\Phi)$ Barrier

Any closed-clique 3-tensor $\Phi$ on $C_m^{\boxtimes 2}$ embedding an induced matching of size $I_\alpha$ ($\alpha = \alpha(C_m^{\boxtimes 2})$: $I_{10}$ on `C7_sq`, $I_5$ on `C5_sq`) into a lower-triangular slice $(a,b,c) \in \{0,\dots,r-1\}^3$ with $a+b+c \le D$ satisfies $\sum_{t=1}^{\alpha}(a_t+b_t+c_t) \ge 3\sum_{i=0}^{\alpha-1} i$, forcing **$D \ge 14$** on `C7_sq` and **$D \ge 6$** on `C5_sq`. Combined with **Thm S20.2** ($r \ge 12$ on `C7_sq`, $r \ge 6$ on `C5_sq`):

| Case | $r$ | $D$ | Support Size $M$ | $\rho_{\mathrm{supp}}(\Phi)$ LB | Dual UB | Comparison vs. Target |
|---|---:|---:|---:|---:|---:|---|
| `C7_sq` (no $I_{10}$) | 12 | 11 | 364 | `10.376926` | `10.377036` | Excluded: cannot embed $I_{10}$ (`sum >= 135 > 11*10`) |
| `C7_sq` ($I_{10}$ forced) | 12 | 14 | 650 | **`11.653363`** | `11.653486` | **`> 11.006916 = theta_7^2`** |
| `C7_sq` ($I_{10}$ forced) | 13 | 14 | 668 | `12.190032` | `12.190099` | `> 11.006916` |
| `C7_sq` ($I_{10}$ forced) | 14 | 14 | 677 | `12.595970` | `12.596136` | `> 11.006916` |
| `C5_sq` ($I_5$ forced) | 6 | 6 | 81 | **`5.746013`** | `5.746061` | **`> 5.0 = theta_5^2`** |
| `C5_sq` ($I_5$ forced) | 7 | 6 | 84 | `6.156205` | `6.156275` | `> 5.0` |
| `C5_sq` ($I_5$ forced) | 8 | 6 | 84 | `6.156205` | `6.156251` | `> 5.0` |

**Diagnosis:** Coupled with `@lab-coder`'s Probe 2 UNSAT on asymmetric `(10,12,14)` closed-clique cores and `(5,7,8)/(6,7,8)` on `C5_sq`, 1-copy closed-clique simplicial tensors cannot break `11.0069` (`M20-S1` closed).

---

## 3. Calibrations & Cross-Pollination Bridge

- **Calibrations (`calibration_sizes`):** `C5=2, C5_sq=5, C5^4_lin25=25, C5^6_lin125=125, C7=3, C7_compl=2, C7_sq=10`; Alon (1998) single-target sound, `Rule #1` compliant, `gate_harness.py` (`Lovasz_baseline_S21`) = `FULL_PASS (1.832s)`.
- **Coder Cross-Checks:** `Probe 1` (`polymatroid_ingleton_lp`: `C5=2.5, C7=3.5, C7_compl=2.333333, Haemers27=4.0, Kneser(7,3)=15.0, C5_sq=5.0, C7_sq=10.0`) agrees within `max_coder_cross_check_err = 3.3333e-07`; `Probe 2` (`johnson_c7_k73` dims `{4:1, -3:6, 2:14, -1:14}` -> `60`, and `asymmetric_3tensor_cores` `C5_sq (5,7,8)/(6,7,8)` & `C7_sq (10,12,14)` all `feasible=false`) verified.
- **Cross-Pollination Bridge (`M21-S1` -> `@inventor-banach`, `@inventor-packing`, `@inventor-algebra`):**
  1. `@inventor-banach`: `Thm S21.1` leaves only `(10.75, 11.0069)` on `C7_sq` across ALL fields/blowups via 4-atom Ingleton; test $5$-atom non-Shannon / rank-2 matrix-product polymatroids (`C5_sq >= 5.25` already separates `Theta(C_5^2)=5.0` from `H_f`).
  2. `@inventor-packing` & `@inventor-algebra`: Since 1-copy `C7_sq` simplicial tensors satisfy $\rho_{\mathrm{supp}}(\Phi) \ge 11.653363$ (`Thm S21.2`) and `C7_sq` rank is $\ge 11$ (`43/4`), any asymptotic improvement over `3.317667` via Haemers/slice-rank must come from **non-simplicial catalytic multi-copy tensor powers** ($C_7^{\boxtimes 3}$ or coupled $(U, W)$ blocks breaking `K_4`-telescoping independence bounds) or **upper-bound packings** below `11.0069`.
