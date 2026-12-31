# Move 107 Track 3 — `S3` Upper Adaptations & `S4` Heisenberg / Degree-2,3 Cocycle Covering Towers

**Campaign:** Move 107 (`2026-12-31_move107-constructive-adaptation`) · **Milestone:** M3 · **Seams:** `S3` (Upper, $\Theta < \vartheta$) & `S4` (Equality, $\Theta = \vartheta$)  
**Baseline Commit:** `09a07308b3eb12a2ae2d9a75f50ec8906a86b0fc` (`origin/main`)  
**Certified Corridor (UNCHANGED):** `3.258858884021` (Move 101 Interpolated Ocean) $< \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$ (`Lean 4` lower: `3.258840066218353`).  
**Standalone Verifier & Data:**
- [`checks/check_track3_s3_heisenberg.py`](../checks/check_track3_s3_heisenberg.py) (`PASS`, `-B -W error`, single-threaded Mac-compatible, zero `ortools`/`sympy` imports, `N <= 500` dense `float64` cap)
- [`data/track3_s3_heisenberg.json`](../data/track3_s3_heisenberg.json)

---

## Executive Summary

Track 3 systematically tests, diagnoses, and constructively adapts four `S3` upper-bound prototypes (`3a`) and non-abelian pro-$7$ / degree-2 & degree-3 Heisenberg-cocycle covering towers (`3b`) on `wick` CPU (`<= 8` threads, `CUDA_VISIBLE_DEVICES=""`, `scratch/m107_t3` wiped clean):

1. **(3a.1) Symmetry-Broken $\mathbb{F}_7$ `K(2,1,0)` / `K(1,2,0)` & Non-Diagonal Class #1 `CR_{0,2}` (`Ref(Q)` at $m_{01} \ge 2$):**
   - Adding lossless $\mathrm{GL}_1(\mathbb{F}_7) + \mathrm{GL}_2(\mathbb{F}_7)$ RREF symmetry breaking to `wick` `Cadical195` directly certifies `C_5 K(1,1,0)` (`0.061s`), **`C_7 K(2,1,0)` (`8.890s`, solving Move 106's `15s` timeout)**, and `C_7 K(1,2,0)` (`P_diag == 0` subcase, `4.344s`) as **`UNSAT` over $\mathbb{F}_7$** (`computer-assisted (exact arithmetic)`), matching Move 106 `Thm 3.1`'s field-independent algebraic proof.
   - Explicit `Ref(span{Q_1, Q_2}) != span{Q_1, Q_2}` witness verified (`dim Ref = 3 > 2`), and arbitrary-rank non-diagonal Class #1 `CR_{0,2} <= 3` searches over $\mathbb{F}_7$ (`Cadical195` CEGAR: `104` cuts, `0` witnesses) and over $\mathbb{R} / \mathbb{C}$ (bounded-box $4\times 4$ polynomial-minor LM seeded with `Ref(Q) != Q` tensors: `train_rms = 1.56e-7..4.18e-7`, held-out `val_max_sig4 = 0.244` ($\mathbb{R}$) / `0.299` ($\mathbb{C}$), `val_med_ratio = 0.659 / 0.601`) show **zero border-rank drift** and zero sub-`4` witnesses (`numerical`). Unrestricted-rank non-diagonal `CR_{0,2}(T) <= 3` over $\mathbb{C}$ remains `[OPEN]` (`conjecture`), though strongly obstructed.

2. **(3a.2) Balanced $k = 4$ Krein-Frame Norms (`Lemma P2-1A.W`) — Audited & Closed (`refuted`):**
   - **Audit against Stage 41 `Thm CS41-Krein-All-k` (`proved (written proof)`):** Confirmed $|W_4\rangle$ non-flattening (`||W_4||_\varepsilon = 3\sqrt{3}/4 = 1.299038`, `||W_4||_\pi = 16/(3\sqrt{3}) = 3.079201`), and verified `Thm CS41-Krein-All-k` for balanced `(+,+,-,-)` $k=4$ frames including **non-uniform** $U(1,1)$ boosts (`min_22_nuc = 5.928` on random boosts $t_r \in [0.5, 1.8]$).
   - **Constructive Adaptation Tests (`Theorem 3.2`, `proved (written proof)` + `numerical`):**
     - *Adaptation W1 (Biorthogonal $(u, u, \tilde{u}, \tilde{u})$ $(2,2)$ covariant/contravariant pairing):* Fails on $\overline{K_2}$ — at angle $\theta$, both $s=+1$ ($\ge \frac{1}{2}\cot^2(\theta/2) = 262.3$ at $5^\circ$) and $s=-1$ ($\ge \frac{1}{2}\cot(\theta/2) = 11.45$ at $5^\circ$) blow up as $\theta \to 0$.
     - *Adaptation W2 (Gauge-free Euclidean-normalized oblique frames):* Although $K_2\text{-bar}$ happens to hold $\ge 2.0$ at $\theta \in [60^\circ, 90^\circ]$ (`2.000` at $60^\circ$ via $Z = \frac{4}{3\sqrt{3}} W_4$ for $s=-1$ and $(z_0^2+z_1^2)^2$ for $s=+1$), **already on $\overline{K_3}$ at $60^\circ$** the phases $(1, -1, 1)$ and $(1, \omega, \omega^2)$ drop strictly below `3.0` (`2.8860` and `2.8712` **UNSOUND**), and on $\overline{K_4}$ at $45^\circ$ alternating `(+, -, +, -)` collapses to `2.0004 < 4.0`! At $\theta = 90^\circ$ (exact orthogonality), `Thm CS41-Opi4` seals the bound at $\ge \vartheta(G)$. Thus **all** non-$J$-boosted, biorthogonal, and Euclidean-oblique $k=4$ adaptations of `Lemma P2-1A.W` are **`refuted`**.

3. **(3a.3) `CatZeroCone` + Zhang–Yeung + `Track M` Hybrid (`proved (written proof)` + `numerical`):**
   - **Autocorrelation vs. Pointwise Realizability (`Theorem 3.3`):** `CLARABEL` solves the exact coupled exponential-cone program (minimizing $R^\top (M_{d,k})_{\mathrm{sym}}$ subject to $R \in \Delta(\mathbb{Z}_7^d)$, $\widehat{R} \ge 0$, $h \in \text{CatZeroCone} \cap \mathrm{ZY98}$, and $R_S(0) \ge e^{-h(S)}$) to **`3.317667204 = vartheta(C_7)`** at $(7,2,1)$ and $(7,3,1)$! Reason: $(r_{\mathrm{Lov}}^{\otimes d},\, h_{\mathrm{iid}}(S) = |S|\ln\vartheta_7)$ satisfies **every** `CatZeroCone` (`dist_condProj_sq`, `dist_joinAlong_sq_le`, submodularity), 4-coordinate Zhang–Yeung (`0`), and marginal Rényi-2 coupling (`|R_S(0) - e^{-h(S)}| <= 8.3e-10`) constraint identically.
   - **Diagnostic Separation:** On the pointwise side, $\mathcal{F}^{-1}(\sqrt{\widehat{r_{\mathrm{Lov}}}})$ has strictly negative entries on both $C_5$ (`-0.054404`) and $C_7$ (`-0.048912`), proving $r_{\mathrm{Lov}}^{\otimes d}$ is NOT the autocorrelation of any product distribution $q^{\otimes d}$. On actual optimal codes (`C_5^4` KF: `min_zy = 2.6644`; `C_5^4` `RADIUS`: `0.3466`; `C_7^4` `I_{108}`: `5.4154`), `min_cmi` shrinks `1.4708 -> 0.5295 -> 0.0120` ($d=2 \to 3 \to 4$). Hence `CatZeroCone + ZY98` only avoids collapse if coupled **pointwise** ($p \ge 0$) rather than through autocorrelation $R$ and marginal entropies $H(X_S)$.

4. **(3a.4) `G0`-Normalized `[P_u, P_v]` `ANTI` Functional (`numerical` + `proved (written proof)`):**
   - Verified baseline `NPA_2^{tr}` gives `C_5 = 2.0 < sqrt(5)` (`G0` failure), `C_5^2 = 5.0`, `P_6 = 3.0`, `C_7 = 3.0`, `\overline{C_7} = 2.0`, `H_8 = 3.0`.
   - Tested four constructive `G0`-restoring `ANTI` (`[P_u, P_v]`) deformations (`eps_pair`: $M_{\mathrm{ANTI}} + \varepsilon M_{\mathrm{SYM,pair}} \succeq 0$; `eps_diag`; `eps_id`; `tr_bonus`: $+\beta \operatorname{Tr}(M_{\mathrm{ANTI}})$):
     - `eps_pair` at the exact `C_5 = sqrt(5)` point (`\varepsilon^* = 1.910146`) **collapses identically to $\vartheta(G)$** across all graphs (`C_7 = 3.317667`, `\overline{C_7} = 2.109916`, `H_8 = 3.301694`, `P_6 = 3.0`, `C_7 \cdot \overline{C_7} = 7.0000`).
     - `eps_diag` and `eps_id` even at `param = 50.0` still fail `G0` (`C_5 = 2.2297 < sqrt(5)`) and violate `W32.3` (`C_7 \cdot \overline{C_7} = 6.9675 < 7`), converging to $\vartheta(G)$ as `param -> \infty`.
     - `tr_bonus` calibrated to `C_5 = sqrt(5)` (`\beta^* = 1.447213`) blows up `P_6` (`3.7336 > 3.0`) and `C_7` (`4.1512 > 3.3177`).
     - Moreover, by Stage 34 `Thm 34-T2.B3(4)`, any relaxation preserving $M_{\mathrm{ANTI}} = 0$ feasibility satisfies $\Phi(G^{\boxtimes n}) \ge \mathrm{Las}_2(G^{\boxtimes n})$, hitting `M95`'s `505.2 > 343 = 7^3` on $G_{27}^3$! Thus all four `G0`-normalized `NPA_2^{tr}` deformations are **`refuted`** (`O_1^{vN}` non-Connes-embeddable `MIP* = RE` remains `[OPEN]`).

5. **(3b) `S4` Non-Abelian Pro-$7$ / Degree-2 & Degree-3 Heisenberg-Cocycle Covering Towers (`computer-assisted (exact arithmetic)`):**
   - **New Best Known $Q_H^3$ Independent Set (`91v`, up from Move 38's `84v`):** Using an affine/coset cocycle map over $Q_H^1 \times Q_H^2$ (`49 x 21v`, with `qh2_21` lying on the exact hyperplane $x_3 - x_1 - x_2 \equiv 0 \pmod 7$ and 3 quadratic invariants), constructed and verified a **`91`-vertex** independent set in $Q_H^3$ (`9` bases in $Q_H^1$, fibers `{7: 5, 14: 4}`, rate **`91^{1/3} = 4.497941`** vs `84^{1/3} = 4.379519`, lifting to **`31,213`** vertices in $C_7^9$, `+2,401` over Move 38's `28,812`).
   - **New `S_unpin_K3` Record in $Q_H^8$ (`1,029v` = `21 x 49v`, beating Move 105's `525v` = `15 x 35v` by `+96%` in size and `+40%` in `|S|/alpha`):** Using the zero-shift-free 3-clique $K_3 = \{(0,0), (1,2), (2,4)\} \subset Q_H^1$ ($K_3^6 = 729\text{v}$ vs Move 105's $2^6 = 64\text{v}$) + `qh2_21` on coords `6..7`, built an explicit **`1,029`-vertex** unpinned two-check support $S_{1029} \subset Q_H^8$ with **`49` completely distinct 2-planes per component** (`cap = 1`), `alpha = 21`, **`|S| / alpha = 49 > 35 = 525/15`** (`49^{1/8} = 1.6266` vs `35^{1/8} = 1.5597`), `0` $B_0$ edges, `0` cross-edges, `24,696` internal edges verified via $V_x \cap V_y$, and **`0 / 19,608` pinned-$h$ survivors** in $\mathbb{P}^5(\mathbb{F}_7)$.
   - **Reed–Muller Anatomy & $C_7^{4..6}$ Degree-2/3 Benchmarks:** `C_7^4` `108v` has zero vanishing equations of degree $\le 3$ and a unique degree-`4` equation (matching a 2-value quadratic $Q(x) \in \{s_1, s_2\}$); `C_7^5` `367v` has zero vanishing equations of degree $\le 3$. Bit-sliced C++ SA searches over degree-2/3 Heisenberg cocycles hit `98` ($C_7^4$), `343` ($C_7^5$, matching linear `(5,3)`), `1089` ($C_7^6$, $= 33^2$), and `441` ($Q_H^4$, $= 21^2$), showing pure low-degree polynomial cocycles do not automatically beat irregular mixed-fiber codes (`108, 367, 1120`) without targeted multi-value / irregular-fiber optimization.

---

## 1. Prior-Art Lookup, Broken Closed Assumptions & Implication Check (`AGENTS.md` Rule 2)

- **Queries executed:** `scripts/atlas_query.py --open-seams` and `scripts/archive_search.py` for `"Zhang Yeung CatZeroCone"`, `"P_u P_v ANTI commutator NPA"`, `"Heisenberg cocycle degree 2"`, `"Ref(Q) m_{01} Class #1"`, and `"alpha Q_H^2 21"`.
- **Key prior-art hits:**
  - `(3a)`: Stage 34 [`S34_2_DISCONNECTED_4TENSOR_W323.md`](../../../05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track2/S34_2_DISCONNECTED_4TENSOR_W323.md) (`Thm 34-T2.B3` `NPA_2^{tr}` & `Ref(Q)`), Stage 36 `Gen 19 Thm W27.2(a)` (sealing single-codeword Shannon/Zhang–Yeung via `h_MDS`), Stage 38 [`D2_NONFLATTENING_TENSORS_AND_QUASITRACES.md`](../../../05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D2_NONFLATTENING_TENSORS_AND_QUASITRACES.md) (`Thm D2-1..3`), Stage 41 [`M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md`](../../../05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md) §3 (`Thm CS41-Krein-All-k`, `Thm CS41-Opi4`), Move 106 [`TRACK3_STAGE37_GLN_CLOSURE.md`](../../2026-12-31_move106-3pt-b56-stage37-gln/phase1_moves/TRACK3_STAGE37_GLN_CLOSURE.md).
  - `(3b)`: Stage 29 `S29-A1.4`, Move 38 (`Q_H^3 >= 84`), Move 105 [`TRACK3_CROSS_DISCIPLINARY_UNPINNED.md`](../../2026-12-31_move105-multilayer-3pt-b56-unpinned/phase1_moves/TRACK3_CROSS_DISCIPLINARY_UNPINNED.md) (`525v S_unpin subset Q_H^8`), `constantterm-gln-ADAPTATION_BLUEPRINT.md` Adaptations 4–5.
- **Closed assumptions broken & implication check:**
  - `(3a)` breaks Stage 41's $J$-boosted-only Krein assumption (testing biorthogonal and oblique Euclidean $k=4$ frames), breaks `Gen 19 Thm W27.2(a)`'s standalone entropy-only LP by coupling `CatZeroCone + ZY98` directly to `Track M` $(M_{d,k})_{\mathrm{sym}}$, and breaks Stage 34's `NPA_2^{tr}` `G0` failure by calibrating `ANTI` deformations directly on `C_5 = sqrt(5)` and `P_6 = 3`. Settling `CR_{0,2}` or passing the full Calibration Quartet with an `S3` upper functional changes $\Theta(C_7) \le \vartheta(C_7)$; conversely, certifying `refuted` prunes those degrees of freedom cleanly.
  - `(3b)` breaks abelian linear (`B106`/`B117`), binary `{0,(4,5)}^6` (`Move 105`), and constant-fiber assumptions via $K_3^6$ cliques and degree-2/3 Heisenberg cocycles; beating `84` in $Q_H^3$ or `35` in `|S|/alpha` updates best-known quotient constructions (one-way `S4` without proving $\Theta(C_7) = \vartheta(C_7)$ unless `L_1(n)^8 L_2(n)` / $\sum 7^{-r_x}$ scales as $t^n$).

---

## 2. Part (3a): `S3` Upper Adaptations

### 2.1 Symmetry-Broken $\mathbb{F}_7$ `K(2,1,0)` / `K(1,2,0)` & Non-Diagonal Class #1 `CR_{0,2}`

1. **Symmetry-Broken `Cadical195` $\mathbb{F}_7$ Certificates (`computer-assisted (exact arithmetic)`):**
   Adding lossless $\mathrm{GL}_1(\mathbb{F}_7)$ normalization (fixing first nonzero entry $= 1$) plus $\mathrm{GL}_2(\mathbb{F}_7)$ RREF on the diagonal $(P_0(u,u), P_1(u,u))$ over `[0,2,4,1,3,5,6]` and $D_7$ gauge fixing settles Move 106's remaining raw SAT timeouts:
   - `C_5 K(1,1,0)`: **`UNSAT` (`0.0614s`, `6,002` vars, `71,402` clauses)**
   - **`C_7 K(2,1,0)`: `UNSAT` (`8.8899s`, `56,416` vars, `638,929` clauses)**
   - `C_7 K(1,2,0)` (`diag(P_0) == 0` subcase): **`UNSAT` (`4.3440s`)** (full `K(1,2,0)` already closed algebraically over all fields by Move 106 `Thm 3.1` Case 1).

2. **Non-Diagonal Class #1 `CR_{0,2}` & `Ref(span{Q_1, Q_2}) != span{Q_1, Q_2}` (`numerical` + `computer-assisted`):**
   - Over $\mathbb{F}_7$, $\mathbb{Q}$, and $\mathbb{C}$, `Q_1 = E_{00}`, `Q_2 = E_{01} + E_{10}` satisfies $E_{01} x \in \operatorname{span}\{Q_1 x, Q_2 x\}\;\forall x$ (`dim Ref = 3 > 2 = dim span{Q_1, Q_2}`, verified in `check_track3_s3_heisenberg.py`). Note `Stage 41 Thm CS41-Class1-2x` already proves `2 * pr(T) >= minrk(G)` asymptotically regardless of `Ref(Q)`.
   - Testing the unrestricted-rank non-diagonal Class #1 contraction rank `CR_{0,2}(T) <= 3` (`462` free entries on $C_7$, `250` on $C_5$):
     - Over $\mathbb{F}_7$ (`Cadical195` CEGAR): `C_5_full_r2` (`94` iters, `376` cuts, `31.67s`, `UNKNOWN`, `0` witnesses) and `C_7_full_r3` (`26` iters, `104` cuts, `50.30s`, `UNKNOWN`, `0` witnesses).
     - Over $\mathbb{R}$ and $\mathbb{C}$ (bounded-box `|T| <= 2.5` exact $4\times 4$ minor LM on `240` train pairs and `200` held-out pairs, unseeded and `Ref(Q)`-seeded):

| Field | `seed_refq` | `train_rms_det4` | Held-Out `val_min_sig4` | Held-Out `val_max_sig4` | `val_med_ratio` ($\sigma_4/\sigma_3$) | `off_diag_norm` |
|---|---|---:|---:|---:|---:|---:|
| $\mathbb{R}$ | `False` | `1.087e-7` | `0.012076` | `0.193187` | `0.7363` | `1.4512` |
| $\mathbb{R}$ | `True` | `1.556e-7` | `0.020049` | `0.243774` | `0.6590` | `3.5987` |
| $\mathbb{C}$ | `False` | `7.062e-8` | `0.012224` | `0.180101` | `0.6948` | `0.8080` |
| $\mathbb{C}$ | `True` | `4.181e-7` | `0.032927` | `0.298652` | `0.6013` | `5.5931` |

   - **Verdict:** Zero border-rank collapse (`val_med_ratio >= 0.60`), strong negative evidence against any non-diagonal `Ref(Q)` `CR_{0,2}(C_7) <= 3` witness over $\mathbb{F}_7$, $\mathbb{Q}(\cos\pi/7) \subset \mathbb{R}$, or $\mathbb{C}$ (`[OPEN]`/`conjecture` formally).

---

### 2.2 Balanced $k = 4$ Krein-Frame Norms (`Lemma P2-1A.W`) — Complete Refutation (`refuted`)

> **Theorem 3.2 (Extension of Stage 41 `Thm CS41-Krein-All-k` to Biorthogonal & Oblique $k=4$ Frames, `proved (written proof)` + `numerical`):**
> *Let $T_0 \in (\mathbb{C}^d)^{\otimes 4}$ be nonzero (e.g. $|W_4\rangle$ with $\|W_4\|_\varepsilon = \frac{3\sqrt{3}}{4}$, $\|W_4\|_\pi = \frac{16}{3\sqrt{3}}$). Then every non-$J$-boosted, gauge-free, or biorthogonal adaptation of `Lemma P2-1A.W` at $k = 4$ fails calibration:*
> 1. **Non-Uniform `U(1,1)` Boosts:** For arbitrary leg boosts $t_1, \dots, t_4 > 0$ and signs $\varepsilon \in \{\pm 1\}^4$, $\|S_{J,\varepsilon,s}\|_{\pi,\mathbb{C}} / \|T_0\|_{\pi,\mathbb{C}} \ge \frac{1}{4}\max(|1+s|e^{\sum t_r}, |1-s|e^{\sum t_r - 2\min t_r}) \to \infty$, while Euclidean normalization collapses to $0 < 2$ at $s = -1$.
> 2. **Balanced $(2, 2)$ Biorthogonal Frames:** For any dual pair $(u, v)$ and $(\tilde{u}, \tilde{v})$ ($\tilde{u}^\dagger u = \tilde{v}^\dagger v = 1$, $\tilde{u}^\dagger v = \tilde{v}^\dagger u = 0$, $\|\tilde{u}\|_2 = \|\tilde{v}\|_2 = 1$, angle $\theta$ between $\tilde{u}, \tilde{v}$), the balanced pairing $S_{\mathrm{bi}}(s) = u \otimes u \otimes \tilde{u} \otimes \tilde{u} + s\, v \otimes v \otimes \tilde{v} \otimes \tilde{v}$ on $\overline{K_2}$ satisfies $\|S_{\mathrm{bi}}(+1)\|_{\pi,\mathbb{C}} \ge \frac{1}{2}\cot^2(\theta/2)$ (`262.29` at $\theta = 5^\circ$) and $\|S_{\mathrm{bi}}(-1)\|_{\pi,\mathbb{C}} \ge \frac{1}{2}\cot(\theta/2)$ (`11.45` at $\theta = 5^\circ$).
> 3. **Euclidean-Normalized Oblique Hilbert Frames:** Under $\|u_i\|_2 = 1$, although $\|u^{\otimes 4} + s\,v^{\otimes 4}\|_{\pi,\mathbb{C}} = 2.0$ holds on $\overline{K_2}$ for $\theta \in [60^\circ, 90^\circ]$ (via $(z_0^2+z_1^2)^2$ at $s=+1$ and $\frac{4}{3\sqrt{3}} W_4$ at $\theta=60^\circ, s=-1$), **soundness breaks already on $\overline{K_3}$ at $\theta = 60^\circ$** ($\|u_0^{\otimes 4} - u_1^{\otimes 4} + u_2^{\otimes 4}\|_{\pi,\mathbb{C}} \le 2.8860 < 3.0$; phases $(1,\omega,\omega^2)$ give `2.8712 < 3.0`) and on $\overline{K_4}$ at $\theta = 45^\circ$ (`2.0004 < 4.0`). At $\theta = 90^\circ$, `Thm CS41-Opi4` forces $\ge \vartheta(G)$.

*Proof sketch of (2):* In the orthonormal null basis $a, b$ ($\tilde{u} = c a + s b, \tilde{v} = -c a + s b$, $c = \cos(\theta/2), s = \sin(\theta/2)$), minimal-norm duals are $u = \frac{1}{2c}a + \frac{1}{2s}b, v = -\frac{1}{2c}a + \frac{1}{2s}b$. Contracting $S_{\mathrm{bi}}(+1)$ with $b\otimes b\otimes a\otimes a$ yields $\frac{1}{2}\cot^2(\theta/2)$; contracting $S_{\mathrm{bi}}(-1)$ with $b\otimes b\otimes b\otimes a$ yields $\frac{1}{2}\cot(\theta/2)$. $\square$

---

### 2.3 `CatZeroCone` + Zhang–Yeung + `Track M` Hybrid

> **Theorem 3.3 (`CatZeroCone` + `ZY98` + `Track M` Autocorrelation Collapse vs. Pointwise Obstruction, `proved (written proof)` + `numerical`):**
> 1. **Exact Coupled Collapse (`r_Lov^{\otimes d}, h_iid`):** On $\mathbb{Z}_7^d$, coupling autocorrelation $R \in \Delta(\mathbb{Z}_7^d)$ ($\widehat{R} \ge 0$) to `CatZeroCone` + 4-coordinate `ZY98` entropies $h(S)$ via marginal Rényi-2 constraints $R_S(0) \ge e^{-h(S)}$ yields $\min R^\top (M_{d,k})_{\mathrm{sym}} R = \vartheta_7^{-d}$ (`inv_root = 3.317667204` at $(7,2,1)$ and $(7,3,1)$ via `CLARABEL`), realized identically by $R = r_{\mathrm{Lov}}^{\otimes d}$ and $h_{\mathrm{iid}}(S) = |S|\ln\vartheta_7$.
> 2. **Exact Pointwise Obstruction:** Despite $(r_{\mathrm{Lov}}^{\otimes d}, h_{\mathrm{iid}})$ passing every marginal entropy/Rényi-2 test, $\mathcal{F}^{-1}(\sqrt{\widehat{r_{\mathrm{Lov}}}})$ has strictly negative entries (`-0.054404` on $C_5$, `-0.048912` on $C_7$), proving $r_{\mathrm{Lov}}^{\otimes d}$ is NOT the autocorrelation of any product distribution $q^{\otimes d}$.

- **Calibration Metrics on Actual Codes:**
  - `C_5^4` KF (`25v`): `TrackM = 0.0400`, `H1 = 3.2189`, `min_cmi = 0.0000`, `min_zy = 2.6644`.
  - `C_5^4` `RADIUS` (`20v`): `TrackM = 0.0500`, `H1 = 2.9957`, `min_cmi = 0.0000`, `min_zy = 0.3466`.
  - `C_7^2 I_10`: `TrackM = 0.1000`, `min_cmi = 1.4708`; `C_7^3 I_33`: `0.030303`, `min_cmi = 0.5295`; `C_7^4 I_108`: `0.009259`, `min_cmi = 0.0120`, `min_zy = 5.4154`.

---

### 2.4 `G0`-Normalized `[P_u, P_v]` `ANTI` Functional (`refuted`)

Decomposing level-2 tracial `NPA_2^{tr}` into `SYM` (`1, P_v, \{P_u, P_v\}`) and `ANTI` (`[P_u, P_v]`) blocks via `CLARABEL`:

| Functional / Deformation | `C_5` (`\sqrt{5}`) | `P_6` (`3.0`) | `\overline{C_7}` (`\in (2.1099, \sqrt{5}]`) | `C_7` (`< 3.3177`) | `H_8` (`\le 3.3017`) | `C_7 \cdot \overline{C_7}` (`\ge 7`) | Verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| Baseline `NPA_2^{tr}` (`M_{ANTI} >= 0`) | **`2.0000`** | `3.0000` | `2.0000` | `3.0000` | `3.0000` | `6.0000` | **FAILS `G0` & `W32.3`** (`C_5^2 = 5.0`) |
| `SYM-ONLY` (`M_{ANTI}` dropped) | `2.2361` | `3.0000` | `2.1099` | `3.3177` | `3.3017` | `7.0000` | Collapses to $\vartheta(G)$ |
| `eps_pair` (`\varepsilon^* = 1.910146`) | `2.2361` | `3.0000` | `2.1099` | **`3.3177`** | `3.3017` | `7.0000` | **Collapses to $\vartheta(G)$ at `G0`** |
| `eps_diag` (`param = 50.0`) | **`2.2297`** | `3.0000` | `2.1074` | `3.3062` | `3.2897` | **`6.9675`** | **FAILS `G0` & `W32.3`** ($\to \vartheta$) |
| `eps_id` (`param = 50.0`) | **`2.2325`** | `3.0000` | `2.1091` | `3.3128` | `3.2968` | **`6.9868`** | **FAILS `G0` & `W32.3`** ($\to \vartheta$) |
| `tr_bonus` (`\beta^* = 1.447213`) | `2.2361` | **`3.7336`** | `2.0775` | **`4.1512`** | **`3.9704`** | `8.6241` | **FAILS `P_6 = 3` & `C_7 <= \vartheta`** |

By `Stage 34 Thm 34-T2.B3(4)`, any `M_{ANTI} = 0`-preserving relaxation also satisfies $\Phi(G^{\boxtimes n}) \ge \mathrm{Las}_2(G^{\boxtimes n})$, inheriting `M95`'s `505.2 > 343 = 7^3` blowup on $G_{27}^3$.

---

## 3. Part (3b): `S4` Non-Abelian Pro-$7$ / Degree-2 & Degree-3 Heisenberg-Cocycle Covering Towers

### 3.1 New $Q_H^3$ Independent Set (`91v`) & New Unpinned `S_unpin_K3` Support in $Q_H^8$ (`1,029v`)

1. **`Q_H^2` (`21v`) Hyperplane & Quadratic Cocycle Structure (`computer-assisted (exact arithmetic)`):**
   Extracted an explicit `21`-vertex independent set in $Q_H^2$ whose vertices satisfy the single linear hyperplane $x_3 - x_1 - x_2 \equiv 0 \pmod 7$ (`deg <= 1` vanishing dim `= 1`) and `3` independent quadratic relations (`deg <= 2` rank `7/15`, vanishing dim `8`).
2. **New Best Known `Q_H^3` Independent Set (`91v`, `computer-assisted (exact arithmetic)`):**
   Searching affine/quadratic cocycle maps $v = q(u)$ over $Q_H^1 \times Q_H^2$ (`49 x 21v`) on `wick` yielded an explicit **`91`-vertex** independent set in $Q_H^3$ (`L = [[5,3],[5,3],[1,0],[6,3]]`, `9` active bases in $Q_H^1$ with mixed `{7: 5, 14: 4}` fibers):
   - Rate: `91^{1/3} = 4.497941` (beating Move 38's `84`, `4.379519`; vs $21^{3/2} = 96.23$ and $\vartheta(Q_H)^3 = 141.97$).
   - Lifts via $h = (1, 2, 3)$ to **`31,213`** zero-conflict vertices in $C_7^9$ (`+2,401` over Move 38's `28,812`, `< 39,684` best known in $C_7^9$).
3. **New `S_unpin_K3` Unpinned Two-Check Support in $Q_H^8$ (`1,029v`, `computer-assisted (exact arithmetic)`):**
   - **Constructive Adaptation of Move 105 `525v` (`15 x 35v`):** Replace Move 105's binary zero-shift-free clique $\{0, (4,5)\}^6$ (`64v`) by the **ternary zero-shift-free clique** $K_3^6 = \{(0,0), (1,2), (2,4)\}^6 \subset Q_H^6$ (`729v`, all edges in $B_-$!), project via $H = \mathrm{diag}_{3\text{ blocks}}([1, 3])$ surjectively onto all `343` points of $\mathbb{F}_7^3$, find via C++ SA a `49`-point unpinned clique $D_{49} \subset K_3^6$ with **49 completely distinct 2-planes** ($V_x = v_z^\perp H$), and separate `21` copies via our `21v` $Q_H^2$ witness (`coords 6,7`) instead of `15/16` of $W_1^2$:
   - **Benchmark Comparison:**
     - Move 105 `S_unpin`: `525` vertices, `alpha = 15`, `|S| / alpha = 35` (`35^{1/8} = 1.5597` per $Q_H$ coord), `35` vertices/component.
     - **Move 107 `S_unpin_K3`: `1,029` vertices (`+96%`), `alpha = 21`, `|S| / alpha = 49` (`49^{1/8} = 1.6266`), `49` distinct planes/component, `0` $B_0$ edges, `0` cross-edges, `24,696` internal edges verified via $V_x \cap V_y$, `0 / 19,608` pinned-$h$ survivors.** *(Note: $C_7^{24}$ lifted rate remains below $3.2588^{24}$ since $\sum_{x \in S_{1029}} 7^{-2} = 1029/49 = 21 < 5.2168^8$.)*

### 3.2 Reed–Muller Anatomy & Degree-2/3 Heisenberg Cocycle Benchmarks in $C_7^{4..6}$ & $Q_H^4$

| Graph | Baseline / Best Linear | Deg-2 Heisenberg Search | Deg-3 Cocycle Search | Known Best Non-Linear | Reed–Muller Vanishing Poly Min Deg |
|---|---:|---:|---:|---:|---|
| $Q_H^2$ | `7` (1D) / `21` (2-fiber) | `16` | `17` | `21` | `deg=1` (`x3 - x1 - x2 = 0`) + `3` quad |
| $Q_H^3$ | `84` (Move 38) | `91` (from affine seed) | `91` | **`91` (`4.4979^3`)** | Affine coset union over `9` $Q_H^1$ bases |
| $Q_H^4$ | `441` (`21^2`) | `441` | `441` | `441` | — |
| $C_7^4$ | `98` (`49 x 2`) | `98` (`4-fiber`) / `78` (`Q=r`) | `75` / `74` | `108` | `deg<=3`: `0`; **`deg=4`: `1`** (2-val quad) |
| $C_7^5$ | `343` (`3.2141`, `(5,3)`) | `343` (SA from `343`) | `343` | `367` (`3.2578`) | `deg<=3`: `0` |
| $C_7^6$ | `1089` (`33^2`) | `1089` | `1089` | `1120` | — |

---

## 4. Verification Summary & Cross-Track Implications

Running `OMP_NUM_THREADS=1 ... CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move107-constructive-adaptation/checks/check_track3_s3_heisenberg.py` locally on macOS exits **`0`** (`"status": "PASS"`), verifying:
- Calibration Quartet (`calibration_suite.py --selftest`, `C_5`, `C_5^4` KF `25v`, `C_5^4` `RADIUS` `20v`, `G_27` rank 7 over $\mathbb{R}/\mathbb{F}_7$, `P_6 = \overline{H_8} = 3`, `H_8 <= C_7`, `W32.3`),
- All `(3a)` proofs & counterexamples (`Ref(Q)` witness, `|W_4\rangle`, `Thm CS41-Krein-All-k`, biorthogonal blowup, oblique $\overline{K_3}$ unsoundness `2.886 < 3`, $r_{\mathrm{Lov}}$ negative spectral square root `-0.0489`, `eps_pair -> vartheta(C_7)`, `tr_bonus P_6 = 3.7336`),
- All `(3b)` exact witnesses (`qh2_21`, `qh3_91` + $C_7^9$ `31,213v` lift, and `S_unpin_K3` `1,029v` in $Q_H^8$ with `24,696` internal edges & `0/19,608` pinned-$h$).

**Cross-Track Implications:**
- **For Track 1 (`S4` `B56`):** `S_unpin_K3` (`1,029v`, `|S|/\alpha = 49`) establishes that ternary $K_3$-clique unpinned supports push `|S|/\alpha` past both `35` and `L_2` constant-plane caps without requiring pinned-$h$, sharpening the benchmark for `M107-4`.
- **For Track 2 (`S1 <-> S6`):** The exact negative spectral root of $r_{\mathrm{Lov}}$ (`-0.0489`) combined with the collapse of `(r_{\mathrm{Lov}}^{\otimes d}, h_{\mathrm{iid}})` under marginal Rényi-2 coupling proves that `Track M` hybrids (`P1` DC pinch / multi-cut HN / `CatZeroCone`) MUST constrain **pointwise $p \ge 0$** moments (as `Track 2` does!) rather than marginal entropies + autocorrelation $R$ alone.
