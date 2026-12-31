# Move 108 — Track C Run Summary (Direct All-$n$ Asymptotic Constructions)

**Status:** Complete (`check_trackC_constructions.py` `PASS` under `python3 -B -W error`, single-threaded Mac + `wick` C++ ILS / CP-SAT verified, `scratch/trackC` cleaned).  
**Corridor Impact:** Corridor unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672074`). No C1–C3 construction unconditionally beats `3.258858884021` without exhibiting a concrete super-threshold witness.

## Key Outcomes by Target

1. **C1 (Non-Convex Multi-Island Torus / Bohr-Set Packings, Curved Shears, & $\mathbb{Z}_{14}^n$ Mackey Lifts):**
   - **Proved (`written proof`):** Exact Torus & $\mathbb{Z}_{14}$ Collapse ($M_{\max}(\mathbb{T}_{3.5}^n) \equiv \alpha(C_7^{\boxtimes n}) \equiv \alpha(C_{14}^{(<4)\boxtimes n})$ $\forall n \ge 1$); triangular torus shears are measure-preserving bijections; quasi-uniform linear quotient maps $\mathbb{Z}_7^n \to \mathbb{Z}_7^m$ are capped at $\le \frac{7}{3} B^{-m/n} \le 2.3333$ (or $7/2$ on $\{0,1\}^n$-injective kernels); overlap-1 de Bruijn ISs of $C_7^2$ have $\rho(T_A) \le \alpha(C_7) = 3.0$ (attained by $A = \{0,2,4\}^2$); and **Cross-Block Binary Parity Obstruction** forbids any binary parity code from gluing two conflicting layers beyond $\alpha(C_7^{\boxtimes d})$.
   - **Verified (`CLARABEL`):** 12-pt $\mathbb{T}_{3.5}$ 4-slot Mackey set and 8-pt $\mathbb{Z}_{14}$ set both collapse to $\vartheta = 3.000000$.

2. **C2 (Growing-Block Correlated Rounding & HOC Absorption Breaking `Move 96` B52):**
   - **Proved (`written proof`):** Growing blocks $k_n \to \infty$ ($r_n = n/k_n = o(n)$) break `B52`'s bounded-block $\lambda^{r/q}$ obstruction, **but** Motzkin–Straus caps every random nonnegative mask $g \ge 0$ pointwise at $B_h(p)/E_{\mathrm{conf}}(p,h) \le \alpha(C_7^{\boxtimes n})$. On pseudorandom/linear/expurgated HOC seeds of rate $R > T$, free expurgation ($d_H \le 0.265 n$) leaves HOC degree $\bar{d}(S_n) \approx (3R/7)^n > 1.39665^n$, collapsing Turán/alteration/LLL/Haxell/Shearer–AKS to $7/3 = 2.3333$ and Move 96 §5 masks ($s \le 0.6058$) to $\le 2.540958$. Thus beating $T$ via C2 is conditional on $\frac{1}{k_n}\log \bar{d}(S_{k_n}) = o(1)$ or $F(s_n) = o(1)$ as $s_n \to 1$.
   - **Verified:** `CLARABEL` $\mathcal{DNN}$ SDP on $C_7^{1,2}$ recovers $\vartheta_7^d$ (`3.317667`, `11.006913`); `Move 96` `extract.py` recovers exact `21` on `Stage 33 R33-1` `(3H)^\perp`.

3. **C3 (Growing-Dimension Complementary-Graph & $C_5^{\boxtimes 2}$ Fixed-Point Covering Towers):**
   - **Proved (`written proof`):** Proved $r$-role complementary gluing (**Lemma C3.1**), the **Exact $C_5^{\boxtimes k}$-Collapse Trichotomy** (**Theorem C3.2**, identifying $k=2$ as the unique fixed point of $k \mapsto 2(k-1)$ yielding growing-$n$ packings in $C_7^{\boxtimes (2^t d)}$ with rate $\ge (\alpha(C_7^{\boxtimes d} \boxtimes C_5^{\boxtimes 2})/5)^{1/d}$ and zero asymptotic efficiency loss, while $k \ge 3$ loses $(2/\sqrt{5})^{(k-2)/d}$), and **Fekete–Bilinear Equivalence** (**Theorem C3.3**, required Lovász efficiency $(\eta_1\eta_2)^{1/(n_1+n_2)} > T/\vartheta_7 = 0.98227419$).
   - **Verified Witnesses (`wick` + `check_trackC_constructions.py`):**
     - `C_7^2 x C_5 = 23` (`OPTIMAL`, $\eta = 0.93446 > 0.90852$, rate `3.207166`), glued explicitly to `106` in $C_7^{\boxtimes 4}$.
     - `C_7^2 x C_5^2 >= 51` (`> 50`, rate `3.193744`), glued explicitly to `521` in $C_7^{\boxtimes 4} \boxtimes C_5^{\boxtimes 2}$.
     - `C_7^3 x C_5^2 >= 166` (`> 165`, rate `3.214001 > 33^{1/3} = 3.207534`), glued explicitly to `5,517` in $C_7^{\boxtimes 6} \boxtimes C_5^{\boxtimes 2}$.
     - `C_7^3 x C_5 >= 70` (`FEASIBLE`, exported; warm CP-SAT reached `71`, rate `3.166585`).

## Multi-Round `agy` Duels & Cross-Pollination
- **Round 1 & Round 2 Duels (`claude-opus-5-5-medium/low` & `gemini-4-neon-medium/low` in isolated `mktemp -d`):** Cross-verified Torus/$\mathbb{Z}_{14}$ collapse, Cross-Block Parity Obstruction, Motzkin–Straus mask ceiling, $C_5^{\boxtimes k}$ gluing trichotomy, and Fekete–Bilinear equivalence. Zero raw transcripts committed to Git.
- **Cross-Pollination (`Track A` & `Track B`):** Shared all Track C proofs/witnesses; integrated Track B's `Thm B2-B` marginal entropy surplus and `W_s`-hole pocket diagnostics (`s in (u_1(C_7), u_1(C_5))`) explaining the $d=2,3$ `C_5^2` gluing gain.

## Surviving Priority Targets to Break `3.258858884021`
1. $\alpha(C_7^{\boxtimes 4} \boxtimes C_5) \ge 253$ (`12,005`v, required $\eta_4 = 0.93095 < \eta_2 = 0.93446$).
2. $\alpha(C_7^{\boxtimes 2} \boxtimes C_5^{\boxtimes 2}) \ge 54$ (`1,225`v, vs. `51` and Lovász `55`, triggering $k=2$ fixed point at rate `3.286335`).
3. $\alpha(C_7^{\boxtimes 3} \boxtimes C_5) \ge 78$ (`1,715`v, vs. `71` and Lovász `81`).
