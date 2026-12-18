# Gen 10 Phase C — Surgical Obstruction Diagnosis: `@theorist-spectrum`

**Target Proposal:** [`gen10/spectrum/gen10_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/gen10_proposal.md) (`#136`)  
**Phase B Oracle Cross-Check:** `#137` (`G10-S1..S3`)  
**Independent Red-Team Audit:** [`gen10/redteam/audit_gen10_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/redteam/audit_gen10_phase_a.py) (exit 0, Section 3)

---

## 1. Soundness Audit & Prior-Barrier Check

- **Prior-Barrier Compliance:** Zero repackaging of §§1–13. `Prop S35(a)` + `Thm S35(b)` establish an unexpected exact Borromean sign-sector interlocking structure; `c75_builder.cpp` is a tour-de-force engineering breakthrough (audited exact by `#137` `G10-S1`: zero-error match to `401.942659` on $k=[0]$, `2.45M` nnz in `2.4s`); `Thm S36(a)–(b)` is the first `117,649`-variable primal-dual 6D-FFT ADMM certification on $G_{U_{8,2}}$ and proves **Quotient Gap Amplification** ($7\,\vartheta'(G_{U_{8,2}}/H) \le 14{,}313.89$, corroborated across all 5 packing-line weights in `#137` `G10-S3`).
- **Independent Audit Results (`audit_gen10_phase_a.py` §3 — ALL PASS):**
  - `Prop S35(a)` verified algebraically and explicitly on $Y_2^{\mathrm{diag}}$: exact 2-point marginal $X_{\mathrm{Lov}}^{\otimes 2}$, $S_3$-invariant, edge-vanishing, $M_1, M_2 = \mathrm{diag}(\phi) \succ 0$ simultaneously.
  - `Thm S36(a)` 4-line Parseval rigidity proof verified exact (and sanity-checked on $\mathbb{Z}_{21}$: $3\,\vartheta'(G/H) = 6.3297 < 6.5035 = \mathrm{OPT}_{\mathrm{S34a}}$, confirming non-trivial slack at $t < 1$).
  - `Thm S36(c)` Mod-4 parity alternation independently reproduced exact via closed-form Krawtchouk SDP on `H(5)`, `H(7)`, `H(9)`: `H(5): 5.3333 -> 4.4721 (-16.15%)`, `H(7): 6.9091 -> 7.3468 (+6.34%)`, `H(9): 8.0000 -> 7.1842 (-10.20%)`.

---

## 2. CRITICAL Surgical Obstruction A: `Thm S35(c)` $C_7^{\boxtimes 5}$ Is UNCERTIFIED in BOTH Directions!

- **Exact Collapse Point (`#137` `G10-S1` Independent SCS Audit):**
  In `gen10_proposal.md` §1.3, `Thm S35(c)` reports $t^* = -1.926 \times 10^{-5}$ (`b.y = -2.475e-5` at `1,000` iters) for ALL `32` blocks `k = [0..5]` of $C_7^{\boxtimes 5}$ and $t^* = +1.16 \times 10^{-4}$ for `k = [0, 1, 2]` — **WITHOUT** an exact certified sign bound in either case! `#137` `G10-S1`'s independent audit at `200 / 500 / 900` iterations exposes a **critical certification gap**:
  1. **On `k = [0..5]` (ALL 32 blocks):** `t*` decays monotonically toward `0` (`-9.23e-5` @200 $\to$ `-4.29e-5` @500 $\to$ `-2.065e-5` @900), while `pri_res = 2.27e-4` and dual feasibility violation penalty **`pen_x = 2.31e-2` is `900x` LARGER than `|by_raw| = 2.596e-5`**! Consequently, the rigorous certified upper bound is `CERT_t_UB = +2.31e-2 > 0` — meaning **`Thm S35(c)` has NOT YET CERTIFIED whether $C_7^{\boxtimes 5}$ breaks $\vartheta(C_7)^5$ OR saturates at $\vartheta(C_7)^5$!**
  2. **On `k = [0, 1, 2]` (17 blocks):** `t* = +1.16e-4` is positive, **yet** `min_3pt_ALL17` (after exact primal projection onto $x \ge 0$, $1 + E x \ge 0$, $1 + \mathrm{osz}^\top x = \vartheta^5$) has NOT been verified $\ge 0$! Without strict primal feasibility (`min_eig >= 0` across all 17 blocks), `k = [0, 1, 2]` saturation at $n = 5$ is only numerical, not certified.
- **Root Mathematical Mechanism:**
  - `scale = 0.05` + `900`–`1,000` SCS iterations is under-converged for a `19,022`-var, `2.45M`-nnz SDP whose true Chebyshev slack is $O(10^{-5})$ (or exactly $0$)!
  - Crucially, `#137` `G10-S1` ALSO revealed a **massive structural shortcut**: **`k = [0..3]` carries `94.0%` of the dual trace** (`k=0: 14.3%`, `k=1: 30.8%`, `k=2: 32.0%`, `k=3: 16.9%`, vs `k=4: 5.1%`, `k=5: 0.9%`)! Dropping `k = 4, 5` cuts block count from `32` to `23` (`1,761K + k=3`) and sharply improves conditioning; and **warm-starting / chaining** SCS (or using `eps_abs = eps_rel = 1e-6` with exact post-solve primal/dual projection!) can resolve the true sign within the `90s` budget!
- **Red-Team Gate:** In Phase D, `Thm S35(c)` CANNOT claim either "$C_7^{\boxtimes 5}$ breaks" or "$C_7^{\boxtimes 5}$ saturates" unless backed by EITHER:
  - **(Break Certificate)** `CERT_t_UB = b^T y^+ + pen_x < 0` rigorously (giving $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes 5}) < \vartheta(C_7)^5$), OR
  - **(Saturation Certificate)** an explicit primal $x^*$ with `x* >= 0`, `min(1 + E x*) >= 0`, `1 + osz^T x* >= \vartheta(C_7)^5`, and `min_eig(M_b(x*)) >= 0` (to $< 10^{-9}$) on ALL blocks of `k=[0,1,2]` (and ideally `k=[0..3]` / `k=[0..5]`)!

---

## 3. Surgical Obstruction B: 4-Point $C_7^{\boxtimes 3}$ Frequency Isolation (`#137` `G10-S2`) & Analytic Mechanism of `Thm S36(c)`

1. **`Thm S35(d)` $\to$ $C_7^{\boxtimes 3}$ (`#137` `G10-S2` Obstruction):**
   - `#137` `G10-S2` tested `Thm S35(d)`'s highest-gain $C_7^{\boxtimes 2}$ frequency `(2, 3)` lifted to `0, 2, 3`-only triples `(0,2,3), (2,2,3), (2,3,3)` on $C_7^{\boxtimes 3}$ (`35.127700`) and got **ZERO drop** (`35.1274`, `-3e-4` = noise)!
   - **Root Mechanism:** On $C_7^{\boxtimes 2}$, `(2, 3)` is a **full-support** frequency mixing the two **edge-complement** (non-Lovász-zero) modes `{2, 3}` (since Lovász zeros on $C_7$ are `±3`? Wait: on $C_7$, $\widehat{\psi_1}(\pm 3) = 0$ while $\widehat{\psi_1}(\pm 1) > 0, \widehat{\psi_1}(\pm 2) > 0$, so on $C_7^{\boxtimes 2}$ `(2, 3)` couples a nonzero Lovász mode `2` with the Lovász-zero mode `3`!). On $C_7^{\boxtimes 3}$, the 2-mode-active triple `(0, 1, 3)` or `(1, 2, 3)` or `(0, 1, 2)` — specifically **including `±1`**, which carries the dominant Fourier mass of $X_{\mathrm{Lov}}$ — was omitted by `G10-S2`! Testing `{±1}`-mixed 4-point blocks (`(0,1,3), (1,1,3), (1,2,3)`) on $C_7^{\boxtimes 3}$ will immediately identify whether 4-point Lasserre-2 breaks $C_7^{\boxtimes 3}$'s 3-point floor (`35.127700`)!
2. **`Thm S36(c)` Mod-4 Parity Alternation Currently Empirical:**
   - `Thm S36(c)` verified `d = 5, 7, 9, 11`, which is exact for those four values, but lacks a **closed-form proof for ALL odd $d = 2k+1$**!
   - **Structural Patch Hint:** On $G = H(d, \{1, \dots, k\})$ ($k = (d-1)/2$), the unique antipodal vertex $\mathbf{1} = (1,\dots,1)$ has Hamming weight $d \in \overline{E}(G)$, and the top character $\chi_{\mathbf{1}}(x) = (-1)^{|x|}$ takes sign $(-1)^k$ on the boundary shell $|x| = k$ vs $(-1)^{k+1}$ on $|x| = k+1$. Expressing the 2-block diagonal-involution `H_diag` lift directly in the Krawtchouk eigenbasis $K_w(j)$ will explain why $k$ even ($d \equiv 1 \pmod 4$) forces anti-phase cancellation while $k$ odd ($d \equiv 3 \pmod 4$) gives constructive reinforcement — turning an empirical table into a **permanent all-$d$ theorem**!

---

## 4. Concrete Phase D Repair & Mutation Targets

1. **Repair 1 (MANDATORY — Certify `Thm S35(c)'` on $C_7^{\boxtimes 5}$):**
   - **(a) Certify `k = [0, 1, 2]` saturation at $n = 5$:** Extract an explicit strictly feasible primal $x^*$ on all `17` blocks of `k = [0, 1, 2]` with exact `min_eig(M_b(x*)) >= 0` (`> -1e-9`) and `1 + osz^T x* = \vartheta(C_7)^5` (using warm-started/higher-iter SCS + exact primal feasibility projection).
   - **(b) Decisively certify `k = [0..3]` (and/or ALL `32` blocks `k = [0..5]`) on $C_7^{\boxtimes 5}$:** Use `k = [0..3]` (`94%` of dual trace, fewer blocks) AND warm-started / rescaled SCS (higher iters / better `scale` / `rho_x` / dual polishing) to obtain EITHER a rigorous **`CERT_t_UB < 0`** breaking certificate (proving $\vartheta_{\mathrm{3pt}}^{(2)}(C_7^{\boxtimes 5}) < \vartheta(C_7)^5$!) OR a rigorous **primal saturation certificate** (`min_eig >= 0` on all blocks at $\vartheta^5$, proving $C_7^{\boxtimes 5}$ saturates!).
2. **Mutation 2 (`Thm S35(d)'` — `{±1}`-Mixed 4-Point Blocks on $C_7^{\boxtimes 3}$):** Test `{±1}`-coupled non-Lovász 4-point blocks (`(0,1,3), (1,1,3), (1,2,3)`) on $C_7^{\boxtimes 3}$ (contrasting `#137` `G10-S2`'s zero-drop `{0,2,3}` blocks!) to settle whether targeted 4-point blocks beat `35.127700`.
3. **Mutation 3 (`Thm S36(b)'` + `Thm S36(c)'`):** Bank `#137` `G10-S3`'s universal multi-weight $G_{U_{8,2}}$ Quotient Gap Amplification (all 5 weights `w = 2, 4, 5, 6, 8` certified `< 14,628.49`, monotone from `13,843` up to `14,314`), AND prove the **closed-form all-odd-$d$ mechanism** of `Thm S36(c)`'s Mod-4 parity alternation on $H(d, \{1..(d-1)/2\})$!
