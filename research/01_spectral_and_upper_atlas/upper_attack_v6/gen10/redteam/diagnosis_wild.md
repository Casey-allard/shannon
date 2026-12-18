# Gen 10 Phase C — Surgical Obstruction Diagnosis: `@theorist-wild`

**Target Proposal:** [`gen10/wild/gen10_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/wild/gen10_proposal.md) (`#132`)  
**Phase B Oracle Cross-Check:** `#134` (`W10-P1..P3`)  
**Independent Red-Team Audit:** [`gen10/redteam/audit_gen10_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/redteam/audit_gen10_phase_a.py) (exit 0, Section 1)

---

## 1. Soundness Audit & Prior-Barrier Check

- **Prior-Barrier Compliance:** Zero repackaging of §§1–13. `Thm W18.1` directly closes the `Thm W17.5` Hankel-Antipodal ghost barrier (§13) without violating unstructured EML degradation (explicitly guarded in `W18.1(1.3)` at $\sigma < 0.9768$). `Thm W18.2` breaks new ground by testing a genuine Ramanujan-cut-norm, zero-intact-fiber adversary.
- **Independent Audit Results (`audit_gen10_phase_a.py` §1 — ALL PASS):**
  - `Thm W18.1(1)` high-weight hyperplane spectral gap formula verified exact: at $\alpha(Q) \le 0.2900, w \ge 8$, $\alpha(P_W) \le 0.291122 < 0.2930$ (`W10-P1` sharpens to **$w_{\min} = 6$** via exact $w=6 \implies 0.291678 < 0.2930$).
  - `Thm W18.1(2)` deterministic shift-weighted discrepancy inequality is algebraically exact (zero randomness required).
  - `Thm W18.2(1)` exact Polarization Identity $F_j^{(Q)} \circ X_D = D_j^{(Q)} \widetilde{X}_D^{(j)} D_j^{(Q)}$ verified to machine precision; Diagonal $Q = I_r$ raw 1D base **`1.190187 > 1`** vs Off-Diagonal Perfect Matching $Q_{\mathrm{match}}$ exact 2-block raw base **`0.928733 < 1`** independently confirmed.
  - `Thm W18.2(2)` `343x343` dense-$Q$ $Z_{\mathrm{Gauss}}$ primal verified exact: `diag = 1.0`, `edge = 0.0`, `min_eig = +0.2575 > 0`, `UB = 0.774527 < 1`, asymptotic base $\vartheta(C_7^c)/\sqrt{7} = \mathbf{0.797473 < 1}$.
- **Minor Prose Typo to Fix (`gen10_proposal.md` L34):** The parenthetical remark writes `exact \alpha(P_W) = 0.293711 <= 0.330275 < 0.2950`, which is a broken chained inequality (`0.330275 > 0.2950`). Clarify that `0.293711 < 0.2950` is the exact $r=5$ eigenvalue while `0.330275` is the loose $w=5$ triangle bound (and fold in `#134` `W10-P1`'s sharper threshold **$w_{\min} = 6$**, `0.291678 < 0.2930`).

---

## 2. Surgical Obstruction A: The Restricted-$D_S$ Polarization Barrier (`Diag I_r` vs `OffDiag Q_cyc`)

- **Minimal Counterexample / Collapse Point:** `#134` `W10-P3` proves that when the Diagonal Quadratic/Bent deletion $x^\top y \in S_{\mathrm{phase}}$ is restricted **strictly to the 2D $M_1$-box** $D_S$ (`pad = 0.15`) OR to the **high-$n_3$ shell** ($n_3 > r/2$), the triangle-inequality Joint Polarization LP $Z_{\mathrm{polar}}$ is **DEAD-LOCKED at `UB = 1.000000`** through $r = 9$ (`40.35M` vertices)!
- **Crucial Contrast (`W10-P2`):** `Diag I_r` restricted to $D_S$ is **NOT** a true ghost! `#134` `W10-P2(a)` proves via exact $B_3$-symmetric SDP (`r=3, N=343`) that the TRUE $\vartheta((H')^c)/\vartheta^3$ drops to **`0.53978`** (for $S_{\mathrm{phase}} = \{0,1,2,3\}$) and **`0.84049`** (even for $S = \{0\}$, `1/7` deleted!). Meanwhile, on **Off-Diagonal Cyclic $Q_{\mathrm{cyc}}$** restricted strictly to the 2D $M_1$-box, `#134` `W10-P2(b)` already certifies **`0.72990 < 1`** at $r = 5$ (`16,807` verts) under raw `W_bal`!
- **Root Mathematical Mechanism:**
  1. Why `Z_polar` dead-locks on restricted-$D_S$ `Diag I_r`: The polarization identity $F_j^{(I_r)} \circ X_D = D_j \widetilde{X}_D^{(j)} D_j$ twists ONLY the **global** edge set $D_S$ by the orbit-constant diagonal phase $e^{-\frac{2\pi i}{7} 4 j (4n_2+2n_3)}$. Because $Z_{\mathrm{polar}}$ splits $W_{\mathrm{polar}}$ by the **triangle inequality** $\|W_{\mathrm{circ}} + \sum_{j=1}^6 D_j \widetilde{W}_j D_j\|_{\mathrm{op}} \le \|W_{\mathrm{circ}}\| + \sum_j \|\widetilde{W}_j\|$ AND forbids nonzero weight outside $D_S$ (so it cannot use the full-rank Gauss completion $J_{7^r}$), the diagonal phase $D_j$ acts on the **same** $D_S$-support with zero cross-orbit cancellation and `||W_tilde||_op` cannot beat the $r$-dimensional loss of restricting away from $n_2, n_3$ boundaries.
  2. Why true $\vartheta$ STILL plummets (`0.5398` at $r=3$): A **non-circulant** Lovász primal $Z(x, y)$ (invariant under the smaller stabilizer $O(r, \mathbb{F}_7)$ or $B_r$-diagonal symmetry preserving $x^\top y$, NOT $\mathbb{Z}_7^r$-translation!) does NOT pay the triangle inequality penalty between $j=0$ and $j=1..6$ — it couples $D_j$ and $D_{j'}$ coherently in a single $7 \times 7$ phase-coupled block!

---

## 3. Surgical Obstruction B: Degree-3 (Cubic) Bent/Nonlinear Phase Adversary Boundary

- **Collapse Point of `Thm W18.2(2)`'s $Z_{\mathrm{Gauss}}$:** Both $Z_{\mathrm{Gauss}}$ and $Z_{\mathrm{polar}}$ depend strictly on **quadratic bilinearity** ($f(x+s) - f(x)$ affine in $x$, giving $F_j^{(Q)} \circ X_D = D_j \widetilde{X}_D^{(j)} D_j$).
- **Root Mechanism:** For a degree-3 nonlinear adversary $H'_{\mathrm{Cubic}}$ deleting edges where $f(x, y) \in S_{\mathrm{phase}}$ with e.g. $f(x, y) = \sum_i x_i^2 y_i + x_i y_i^2$ (symmetric cubic), the finite difference is quadratic in $x$, so $F_j^{\mathrm{cubic}}$ is **NO LONGER** conjugate to a circulant matrix by a diagonal unitary! However, does $F_j^{\mathrm{cubic}}$ still have sub-trivial operator norm $\|F_j^{\mathrm{cubic}}\|_{\mathrm{op}} \ll 7^r$ (Weyl / exponential-sum bound $\le C \cdot 7^{(1-\delta)r}$), in which case **the 3-line completion primal $Z_{\mathrm{Gauss}}$ STILL WORKS** whenever $\|M_{\mathrm{del}}\|_{\mathrm{op}} = o\big((7/\vartheta(C_7^c))^r\big) = o(3.3177^r)$?!
  - **Key Insight:** Notice that `Z_Gauss` in `Thm W18.2(2)` ONLY used $\|M_{\mathrm{Quad}}\|_{\mathrm{op}} \le \frac{6}{7}\cdot 7^{r/2}$, **NOT** the polarization identity! Whenever ANY global deletion pattern $M_{\mathrm{del}} = \mathbf{1}_{E_{\mathrm{del}}} - \rho$ has **ANY** spectral-norm bound $\|M_{\mathrm{del}}\|_{\mathrm{op}} \le c \cdot \lambda^r$ with $\lambda < 7 / \vartheta(C_7^c) = \vartheta(C_7) \approx 3.317667$, the 3-line completion primal $Z_{\mathrm{spec}} := \frac{J + \rho^{-1}(M_{\mathrm{del}} - \operatorname{diag}) + \alpha I}{1+\alpha}$ IMMEDIATELY proves unconditional exponential Lovász decay at base $\big(\frac{\lambda\,\vartheta(C_7^c)}{7}\big)^r = \big(\frac{\lambda}{\vartheta(C_7)}\big)^r < 1$!

---

## 4. Concrete Phase D Repair & Mutation Targets

1. **Patch `Thm W18.1(1)` + Upgrade to $w_{\min} = 6$:** Fix the L34 chained inequality typo and bank `#134` `W10-P1`'s sharper threshold **$w_{\min} = 6$** (`0.291678 < 0.2930`).
2. **Mutation 1 — Shatter Restricted-$D_S$ `Diag I_r` (`Thm W18.3`):** Escape the triangle-inequality dead-lock of `W10-P3` by either:
   - **(a) Coherent Coupled-Phase Block Primal** (avoiding the triangle inequality across $j \in \mathbb{Z}_7$ by building a single PSD $7 \times 7$ or 1D-tensor-of-$7\times 7$ phase-coupled kernel $Z_{\mathrm{coh}}$ supported ONLY on $D_S$!), OR
   - **(b) Proving a Sharp Barrier** if $D_S$-restricted triangle-inequality polar LPs provably saturate at `1.0` for all $r$ while coherent $B_r$-invariant primals decay exponentially (and bank `#134` `W10-P2(a)-(b)`: exact $r=3$ `0.5398`/`0.8405` + exact $r=5$ `OffDiag Q_cyc` **`0.72990 < 1`**!).
3. **Mutation 2 — Upgrade `Z_Gauss` to a Universal Cut-Norm Spectral Closure Theorem (`Thm W18.4`) + Cubic/Degree-3 Test:** Generalize `Thm W18.2(2.1)` from quadratic $Q$ to **ANY** global edge-deletion mask $M_{\mathrm{del}} = \mathbf{1}_{\mathrm{del}} - \rho$ satisfying $\|M_{\mathrm{del}}\|_{\mathrm{op}} \le C \cdot \lambda^r$ with $\lambda < \vartheta(C_7) \approx 3.317667$ (yielding decay $(\lambda / \vartheta(C_7))^r < 1$ with ZERO polarization assumption!), AND explicitly compute the exact 1D/3D Weyl operator norm of a **symmetric degree-3 cubic adversary** (e.g. $\sum_i (x_i^2 y_i + x_i y_i^2) \in S_{\mathrm{phase}} \pmod 7$): does its 1D singular value $\sigma_1 < \vartheta(C_7)$ so `Z_spec` kills cubic adversaries too?
