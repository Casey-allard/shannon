# Move 102 Compute Summary (`wick` CPU, Zero-Matmul)

- **Baseline SHA:** `84bc825a4915a4e833f9c85c69a21ebd764bb607`
- **Hardware:** `wick` CPU (32 cores, `CUDA_VISIBLE_DEVICES=""`, `ZERO-MATMUL` sparse CSR Kronecker + HiGHS LP/Frank–Wolfe + OR-Tools CP-SAT + CLARABEL). All `wick` scratch files removed.

## 1. Exact & Dual-Verified `F_n` Benchmarks (Closed-Neighborhood Positive QP)

- `G_27^1` ($N=27, u_1=1/5, M=9$): $\alpha(G_{27}) = 6$ (`OPTIMAL`), $F_1(G_{27}) = 25/9 = 2.7777777778$ (`KKT_res = 0.0`, exact via 6D 99-vertex enumeration $> 9/6 = 1.5$).
- `G_27^2` ($N=729, M=81$): $\alpha(G_{27}^2) \ge 36$ (`FEASIBLE`, exact $6\times 6$), $F_2(G_{27}) \le 625/81 = 7.7160493827$ (`KKT_res = 0.00e+00`, $> 81/36 = 2.25$).
- `C_5^1` ($N=5$): $F_1(C_5) = 1.1304951685$ (exact 2D pentagon vertex, $> \sqrt{5}/2 = 1.118034$).
- `C_5^2` ($N=25$): $F_2(C_5) = 1.0000000000$ (exact).
- `C_5^4` KF ($N=625$): `c5_nonlinear_keyed_flat_4d` satisfies $K \mathbf{1}_S = \mathbf{1}$ (`max|Kf - 1| = 3.33e-16`), giving exact $F_4(C_5) = 1.0000000000$.
- `C_7^1` ($N=7$): $F_1(C_7) = 1.1877441940$ (exact 2D heptagon vertex, $> T/3 = 1.105889$).
- `C_7^2` ($N=49$): $F_2(C_7) \le 1.3648477412$ (`KKT_res = 0.00e+00`, root `1.168267`, $< F_1^2 = 1.410736$, $> T^2/10 = 1.100692$).
- `C_7^3` ($N=343$): $F_3(C_7) \le 1.6210899803$ (`KKT_res = 0.00e+00`, root `1.174724`, $> T^3/33 = 1.106584$).
- **RLT + DNN SDP Collapse (`CLARABEL`):** Adding $0 \le f \le 1$, $\begin{pmatrix} 1 & f^\top \\ f & X \end{pmatrix} \succeq 0$, $X \ge 0$, $Kf = \mathbf{1}$, $KX = \mathbf{1} f^\top$, and $(\mathbf{1}-f)(\mathbf{1}-f)^\top \ge 0$ collapses to `1.00000000` on $C_5^1, C_7^1, G_{27}^1, C_7^2$ via $M \cdot X_{\mathrm{Schrijver}}$.

## 2. `wick`-Only CP-SAT, LP, and Exhaustive Runs (M2 & M3 Support)

- **Two-sided $K_j$ (`OR-Tools` CP-SAT):**
  - $C_7$: $K_1=3, K_2=9, K_3=27, K_4=81$ (`OPTIMAL`); $K_5(C_7) \ge 244$ (`FEASIBLE`, $a=d=e=27, c=28$).
  - $C_5$: $K_1=2, K_2=4, K_3=8, K_4=16, K_5=34$ (`OPTIMAL`); $K_6(C_5) \ge 67$ (`FEASIBLE`, $\ge 70$ constructive).
- **`--blind` $C_7^2$ Exhaustive Check (C++ bitmask):** Over all `242,972` translation-reduced nonempty separated sets $A \subseteq \mathbb{Z}_7^2$, $\min \Gamma(A) = 0.818068 = \gamma_0$.
- **`G113` Clustered $I_{367}$ Deletions (`OR-Tools` CP-SAT):** Clustered deletions of $d \in \{9, 10, 12\}$ words from `I_367` (`G_avail` sizes `11..27`) gave exact `OPTIMAL` $|F| = 2d \in \{18, 20, 24\}$ across all 9 tests (short of `21, 23, 27`).
- **Twisted $\mathbb{Z}_7$-Quotients (`HiGHS` LP) & `Q_H` Gates (`OR-Tools` CP-SAT):**
  - On $C_7^4 \boxtimes \overline{C_7} / \langle g_a \rangle$ (`2401v`), exact `HiGHS` LP gives $\vartheta(\text{quotient}) = 36.517283 = \vartheta(C_7)^3$ across all 7 tested twists.
  - Exact CP-SAT: $\alpha(Q_H \boxtimes \overline{C_7}) = 9$ and $\alpha(Q_{\mathrm{melody}} \boxtimes \overline{C_7}) = 9$ (`OPTIMAL`).
