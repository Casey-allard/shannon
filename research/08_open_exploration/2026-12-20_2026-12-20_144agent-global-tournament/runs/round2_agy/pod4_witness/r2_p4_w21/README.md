# `r2_p4_w21` — Gate v8 CE Library: Exact `Paley(17)` Construction & Pinch Check

**Role:** Gate v8 counterexample / benchmark library entry (not a candidate for $\Theta(C_7) < \vartheta(C_7)$).  
**Status:** `computer-assisted (exact arithmetic)` (`is_candidate: false`, `gate_passed: false`).  
**Reproduce:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```

---

## 1. Proved / Exact Arithmetic Results

1. **Construction & SRG Verification (`Paley(17) = SRG(17, 8, 3, 4)`):**
   - Vertices $\mathbb{Z}_{17}$; $QR_{17} = \{1, 2, 4, 8, 9, 13, 15, 16\}$, $QNR_{17} = \{3, 5, 6, 7, 10, 11, 12, 14\}$.
   - Simple undirected, $k = 8$ regular, $68$ edges, $136$ ordered arcs, $\lambda = 3$, $\mu = 4$.
   - Exact integer matrix identities verified: $A^2 = 4I - A + 4J$ and $(A - 8I)(A^2 + A - 4I) = 0$.
   - Exact spectrum: $8^{(1)}$, $\bigl(\frac{-1+\sqrt{17}}{2}\bigr)^{(8)}$, $\bigl(\frac{-1-\sqrt{17}}{2}\bigr)^{(8)}$ ($\operatorname{Tr}(A) = 0$, $\operatorname{Tr}(A^2) = 136$).
   - **Self-complementarity verified:** $x \mapsto 3x \pmod{17}$ is an explicit isomorphism $\mathrm{Paley}(17) \cong \overline{\mathrm{Paley}(17)}$.
   - **Arc-transitivity verified:** the affine group $\{x \mapsto ax + b \pmod{17} : a \in QR_{17}, b \in \mathbb{Z}_{17}\}$ acts as automorphisms transitively on all $136$ ordered arcs.

2. **Exact Lovász $\vartheta(\mathrm{Paley}(17)) = \sqrt{17}$ in $\mathbb{Q}(\sqrt{17})$:**
   - **Primal:** $X = \frac{1}{17}I + \frac{\sqrt{17}-1}{136}\overline{A}$ has exact $\operatorname{Tr}(X) = 1$, $X_{ij} = 0$ on all $68$ edges, $\langle J, X \rangle = \sqrt{17}$, and exact eigenvalues $\bigl(\frac{\sqrt{17}}{17}\bigr)^{(1)}$, $0^{(8)}$, $\bigl(\frac{1}{8} - \frac{\sqrt{17}}{136}\bigr)^{(8)} > 0$.
   - **Dual:** $M = \sqrt{17}\,I - J + \frac{17-\sqrt{17}}{8}A$ has exact $M_{ii} = \sqrt{17} - 1$, $M_{ij} = -1$ on all $68$ non-edges, and exact eigenvalues $0^{(1)}$, $\bigl(-\frac{17}{8} + \frac{17\sqrt{17}}{8}\bigr)^{(8)} > 0$, $0^{(8)}$.
   - **Exact complementary slackness:** $MX = 0$ verified entrywise over $\mathbb{Q}(\sqrt{17})$.
   - **Exact Hoffman identity:** $17 \cdot \frac{-s}{8 - s} = \sqrt{17}$ verified over $\mathbb{Q}(\sqrt{17})$.
   - By self-complementarity, $\vartheta(\overline{\mathrm{Paley}(17)}) = \sqrt{17}$ and $\vartheta(\mathrm{Paley}(17))\vartheta(\overline{\mathrm{Paley}(17)}) = 17$.

3. **Exact Independence, Clique, and Chromatic Numbers:**
   - Exhaustive check: $\alpha(\mathrm{Paley}(17)) = \omega(\mathrm{Paley}(17)) = 3$ ($K_4$-free and $\overline{K_4}$-free; Ramsey $(4,4)$ witness on $17$ vertices).
   - Example maximum independent set: $\{0, 3, 6\}$.
   - Exact independence polynomial: $Z_{\mathrm{Paley}(17)}(x) = 1 + 17x + 68x^2 + 68x^3$ ($i_4 = 0$).
   - Exact chromatic number: $\chi(\mathrm{Paley}(17)) = 6$ (no 5-coloring; explicit 6-coloring `[0, 1, 2, 0, 1, 2, 0, 1, 2, 3, 4, 5, 3, 4, 5, 3, 4]`).

4. **Exact Co-homomorphisms ($G \le H \iff \exists\text{ hom }\overline{G} \to \overline{H}$):**
   - **Verified $G \le \mathrm{Paley}(17)$:**
     - `K_2`, `Kbar_2`, `Kbar_3`, `P3`, `C4`, `P6`, `C5`, `Cbar7`, `Cbar9`, `Petbar` (all satisfy $\chi(\overline{G}) \le 3$, mapping into $\overline{K_3}$).
     - **Non-trivial ($\chi(\overline{G}) = 4 > 3$):** `C5 ⊔ K1 <= Paley(17)` via induced inclusion `[0, 1, 3, 11, 13, 6]` (complement map `[3, 5, 6, 10, 11, 0]` also verified) and `Cbar7 ⊔ K1 <= Paley(17)` via `[3, 6, 3, 6, 11, 5, 10, 0]`.
   - **Verified non-existence $G \not\le \mathrm{Paley}(17)$:** `Kbar_4`, `C7`, `C9`, `C13`, `Pet`.
   - **Verified non-existence $\mathrm{Paley}(17) \not\le G$:** all 14 tested Gate v8 graphs with $\chi(\overline{G}) \le 5$ (`K_2`, `Kbar_2`, `Kbar_3`, `Kbar_4`, `P3`, `C4`, `P6`, `C5`, `C7`, `Cbar7`, `C9`, `Cbar9`, `Pet`, `Petbar`), since $\chi(\overline{\mathrm{Paley}(17)}) = \chi(\mathrm{Paley}(17)) = 6$.
   - In particular, **`C7` and `Paley(17)` are incomparable** in the co-homomorphism poset.

5. **Exact $1 + \sqrt{5}$ Pinch Value & Exact $\mathbb{Q}(\sqrt{5})$ Certificate:**
   - **No induced $C_7$** exists in `Paley(17)` (exhaustive check fixing arc $(0,1)$ by arc-transitivity).
   - **Three explicit induced witnesses attaining exactly $1 + \sqrt{5} = 3.23606797749979$:**
     1. `C5 ⊔ K1`: vertices `[0, 1, 3, 11, 13, 6]`, weights `[1, 1, 1, 1, 1, 1]`.
     2. `C5 + spike` (same 6-vertex induced subgraph as in $\mathrm{Pet}$): vertices `[0, 1, 3, 7, 8, 13]`, spike edge `(0, 13)`, weights `[2, 1, 1, 1, 1, 1]`, giving independent set `[(0,0),(1,1),(2,3),(3,7),(4,8),(5,0),(6,13)]` in $C_7 \boxtimes \overline{\mathrm{Paley}(17)}$.
     3. `C7 + chord`: vertices `[0, 1, 3, 7, 6, 14, 13]`, chord `(1, 14)`, weights `[1, 1, 1, 1, 1, 1, 1]`, homomorphic to `C5 + spike` via `13 -> 1`, giving independent set `[(0,0),(1,1),(2,3),(3,7),(4,6),(5,14),(6,13)]` in $C_7 \boxtimes \overline{\mathrm{Paley}(17)}$.
   - **Exact $\mathbb{Q}(\sqrt{5})$ proof for `C5 + spike` (and pullback to `C7 + chord`):**
     - Primal feasible $b = \bigl(\frac{\sqrt{5}}{5}, \frac{\sqrt{5}}{5}, \frac{\sqrt{5}}{5}, \frac{\sqrt{5}}{5}, \frac{\sqrt{5}}{5}, 1 - \frac{\sqrt{5}}{5}\bigr)$ with exact rank-3 Gram matrix $M \in \mathbb{Q}(\sqrt{5})^{7\times 7}$, all 6 edge entries identically $0$, weighted sum $2b_0 + \sum_{i=1}^5 b_i = 1 + \sqrt{5}$.
     - One-line dual upper bound: $(b_0 + b_5) + \sum_{i=0}^4 b_i \le 1 + \sqrt{5}$ (edge `{0,5}` + $C_5$).

---

## 2. Numerical Cross-Checks (`CLARABEL` & `SCS`)

- **$\vartheta(\mathrm{Paley}(17))$ SDP (`CLARABEL`, `status: optimal`):**
  - Primal: `4.1231056646519875` (diff vs $\sqrt{17}$: `3.903e-8`).
  - Dual: `4.123105646337745`; duality gap: `1.831e-8`; `min_dual_eig`: `+4.259e-8`; `max_eq_residual`: `2.220e-16`; `min_primal_eig`: `-7.352e-10`.
- **$\vartheta(\mathrm{Paley}(17))$ SDP (`SCS`, `status: optimal`):** `4.123105625617651` (diff vs $\sqrt{17}$: `9.770e-15`; diff vs `CLARABEL`: `3.903e-8`).
- **Complete closed 7-walk classification (arc-fixed `(0,1)`):** `15,379` closed 7-walks partition into `148` exact weighted-subgraph isomorphism classes (`0` WL collisions). Across all `148` classes, `CLARABEL` gives maximum weighted $\vartheta = 3.236067985182$ (`+7.682e-9` from $1 + \sqrt{5}$), attained by `C7 + chord` (`[0, 1, 3, 7, 6, 14, 13]`, `nv=7, edges=8`) and `C5 + spike` (`[0, 1, 0, 4, 12, 11, 15]`, `nv=6, edges=6`, `3.236067978661`, `+1.161e-9`).
- **Pinch comparison:** $1 + \sqrt{5} = 3.23606797749979$ matches the exact $\overline{\mathrm{Pet}}$ pinch (Bucket 37) and lies `0.0227720887185634` below the Lean-certified lower bound $\Theta(C_7) \ge 3.258840066218353$ (`0.081599229894306` below $\vartheta(C_7)$).
- **Theta ceiling on strong product:** $\vartheta(C_7)\sqrt{17} = 13.67909232673383$ (so $\alpha(C_7 \boxtimes \mathrm{Paley}(17)) \le 13$).

---

## 3. Killed / Refuted

- `Paley(17)` does **not** pinch $C_7$ above $1 + \sqrt{5}$ via any closed 7-walk in $\overline{\mathrm{Paley}(17)} \cong \mathrm{Paley}(17)$ (`max = 1 + sqrt(5) < 3.258840`).
- `Paley(17)` does **not** contain an induced $C_7$ and does **not** satisfy $C_7 \le \mathrm{Paley}(17)$ or $\mathrm{Paley}(17) \le C_7$.
- Together with `Cbar_7 ⊔ K_1 <= Paley(17)`, this documents the `Paley(17)` side of Round-2 Exclusion 1 against `POD1C-FINITE-POSET-ANSATZ`.
