# p2_w15 — Triple-System / Non-Associative Octonionic-Style Corner

**Pod:** `pod2_vrana`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest Buckets:** **14**, **24** (also touches **16**, **10**)

## Summary
We explicitly broke the closed assumptions of **Bucket 14** (symmetric single-scalar clique 3-tensor $T_G^{(3)}(c)$) and **Bucket 24** (scalar $\{0,1\}$ strong-product 3-tensor functors and classical symmetric-cone Bessel) across `{Kbar_2, Kbar_3, Kbar_4, K2, P6, C5, C7, Cbar7}` (plus `C5_sq, C7_sq, C7_x_Cbar7` in `evaluate.py`). Every tested construction is killed by exact algebraic, combinatorial, or gate obstructions.

## What Is Proved (Written / Exact Integer Arithmetic)
1. **Exact Refutation of Non-Associative Octonionic Rank & Bessel (`computer-assisted (exact arithmetic)`):**  
   Using Cayley–Dickson octonions $\mathbb{O}$ (verified alternativity error `1.37e-14`, composition error `3.55e-14`, non-zero associator norm `52.60`), the explicit basis matrix
   $$U = \begin{pmatrix} 1 & e_1 \\ e_2 & e_3 \\ e_4 & e_5 \\ e_6 & -e_7 \end{pmatrix} \in \mathbb{O}^{4 \times 2}$$
   satisfies $\frac{1}{2} U \overline{U}^T = I_4$ with **exact zero error** in integer arithmetic (`exact_rational_I4_witness.identity_exact_zero_error = true` in [output.json](output.json)). Hence:
   - $\operatorname{minrk}_{\mathbb{O}}(\overline{K}_3) = \operatorname{minrk}_{\mathbb{O}}(\overline{K}_4) = 2$ (catastrophic Gate 1 kill).
   - For unit handle $c = (1, 0) \in \mathbb{O}^2$ and $\mathbb{O}$-orthonormal rows $u_i = U_i / \sqrt{2}$, $\sum_{i=0}^{3} |\langle c, u_i \rangle_{\mathbb{O}}|^2 = 2.0 > 1.0 = \|c\|^2$, refuting octonionic Bessel's inequality and forcing $\phi_{\mathbb{O}}(\overline{K}_4) \le 2$.
2. **Complete Prime-Ideal Classification of $\mathcal{M}^3$ (`proved (written proof)` + exhaustive enumeration):**  
   In the strong-product relation monoid $\mathcal{M}^3 = (\{=, \sim, /\}, \max)^3$, a 3-ary vanishing rule $Z \subseteq \mathcal{M}^3$ is Kronecker-closed for fitting ($a \cdot b \in Z \implies a \in Z \text{ or } b \in Z$) iff $Z$ is a prime ideal, equivalently $\mathcal{M}^3 \setminus Z$ is a principal box $[=, m_1] \times [=, m_2] \times [=, m_3]$ (`26` proper prime ideals total). Out of `14` proper $S_3$-symmetric ideals, only `2` are prime: `non_cliques` ($S = \{=, \sim\}^3$) and `not_all_equal` ($S = \{(=,=,=)\}$). Pure $\mathcal{I}_3$ fails via `==/ * //= = ///`; $\ge 2$ non-edges fails via `==/ * =/= = =//`.
3. **Fano / $G_2$ 3-Form vs. $C_7$ (`computer-assisted (exact arithmetic)`):**  
   The `7` Fano lines (`42` nonzero entries of $\varphi$) partition all $\binom{7}{2} = 21$ pairs exactly once. Across all `7! = 5040` labelings of $C_7$, at most `2/7` Fano lines are simultaneously $C_7$-independent (= $\overline{C_7}$-triangles).
4. **Diagonal Haemers Floor for Any Field-Valued Clique 3-Tensor (`proved (written proof)`):**  
   Any 3-tensor $T_G \in \mathbb{F}^{n \times n \times n}$ with $T_{iii} = 1$ and $T_{ijj} = 0$ on non-edges contains the Haemers matrix $M_{ij} = T_{ijj}$ as a submatrix of $T_{(1)}$, forcing $\operatorname{rk}(T_{(1)}^{\otimes d}) \ge \mathcal{H}_f^{\mathbb{F}}(C_7)^d = 3.5^d > \vartheta(C_7)^d$ (Bucket 16).

## What Was Tested Numerically & Killed (`numerical` / `killed`)
- **Breaking Bucket 24 with $\mathbb{O}_s$ and $H_3(\mathbb{O})$:**
  - Split octonions $\mathbb{O}_s$ (alternativity `1.25e-14`, composition `4.97e-14`) contain non-trivial idempotent $e = \frac{1}{2}(1 + e_7)$ (`err = 0.0`, $L_e^2 = L_e$ with eigenvalues `0^4, 1^4`), decomposing to $4\times(1,1,0) \oplus 4\times(1,0,0)$. No distinct non-trivial absorbing pair $ab = ba = b$ ($a \ne 1, b$) was found (min residual `4.48e-2`).
  - Exceptional 27D Jordan algebra $H_3(\mathbb{O})$ (Jordan identity error `1.51e-13`) admits the 3-element chain $I_3, e_2, e_1$ (`err = 0.0`), simultaneously diagonal in one Jordan frame (reduces to $(1,1,1) \oplus (1,1,0) \oplus (1,0,0)$). Tensor closure fails immediately even on $H_2(\mathbb{R}) \otimes H_2(\mathbb{R})$ (Jordan identity residual `0.7184`).
- **Non-associative octonionic rank $\operatorname{minrk}_{\mathbb{O}}(G)$:** Multi-start L-BFGS-B finds rank-2 fits to `<= 8.6e-15` for `Kbar_2, Kbar_3, Kbar_4, P6, C5, C7, Cbar7` (`Kbar_2` fails at rank 1 with loss `1.0`).
- **Pure 3-ary bracket fitting rules (`assoc_O`, `lie_triple_O`, `jordan_triple_distinct`):**
  - `assoc_O` and `lie_triple_O` on both `ind3` and `non_clique`: **trivial collapse** to $x_i = c$, $\phi = 1.0$ on all graphs (violates Gate 1).
  - `jordan_triple_distinct` on `ind3`: breaks $E$-vs-$\overline{E}$ (`C7 = 3.317374 ≈ vartheta(C7)`, `Cbar7 = 1.0`, `C5 = 1.0`, `P6 = 3.005`, `Kbar_3 = 2.998`), fails Gate 1 on `Kbar_2 = 1.0`, Gate 2 on `C5 = 1.0 < sqrt(5)`, and `ind3` is non-prime in $\mathcal{M}^3$. On `non_clique`: collapses to $|V(G)|$ (`C5=5, P6=6, C7=7, Cbar7=7`).
- **Breaking Bucket 14 with signed/chiral/complex & $G_2$-masked 3-tensors:**
  - Setting $T_{j,i,i} = d = -1/(2\cos(2\pi/7))$ **breaks Bucket 14's rank-7 wall**: $C_7$ mode-1 flattening rank drops `7 -> 5` (`F_13_lb_kempf_ness = 5.680698`), $d=-0.5$ drops $C_5$ `5 -> 4` and $C_7$ `7 -> 6`, $d=-0.25$ drops $\overline{C_7}$ `7 -> 6`.
  - However, non-idempotent weights break Kronecker closure (`chiral_clique C7xC7 diff = 22.1045`, `signed_p3 K2xK2 diff = 9.7980`).
  - $G_2$ 3-form $\varphi$-masked clique tensor has `0` nonzero off-diagonal entries on $C_7$ (ranks `[7,7,7]`, $F_{1/3} = 7.0$) and `12` nonzero entries on $\overline{C_7}$ (ranks `[7,7,7]`, raw $F_{1/3} = 6.2155$, Kempf–Ness LB `7.0`).

## Gate Verification (`verify_candidate.py`)
Running `verify_candidate.py` on [manifest.json](manifest.json) + [evaluate.py](evaluate.py) (`T_G(0, 0, -1/(2 cos(2π/7)))` mode-1 rank, runtime `0.194s`) returns `passed: false` in [gate_result.json](gate_result.json):
- **Failed:** `gate1.submultiplicative.C7_sq` (`49 > 25`), `gate1.submultiplicative.C7_x_Cbar7` (`49 > 35`), `gate3.C7_below_vartheta` (`5.0 >= 3.317667`).
- **Passed:** `Kbar_2=2, Kbar_3=3, Kbar_4=4`, `C5=5 >= sqrt(5)`, `C5_sq=25 <= 25`, `Cbar7=7 > 2.109916`, `C7*Cbar7=35 >= 7`.

## Files
- [script.py](script.py) — full experiment suite (exact assertions `< 1e-11` for $\mathbb{O}, \mathbb{O}_s, H_3(\mathbb{O})$ + exact integer $I_4$ check)
- [output.json](output.json) — captured results (`runtime_seconds = 65.87s`)
- [evaluate.py](evaluate.py) — Species-2 gate evaluator for the rank-dropping chiral 3-tensor
- [manifest.json](manifest.json) — candidate manifest attesting Buckets 14 & 24 breaks
- [gate_result.json](gate_result.json) — machine-readable rejection from `checks/verify_candidate.py`
- [submission.json](submission.json) — tournament submission record
