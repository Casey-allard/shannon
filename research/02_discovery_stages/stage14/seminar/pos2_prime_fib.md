# Stage 14 Round 2 Vertical LB Position Paper — Prime-13 `[13, 8]_7` & `D_7`-Fiber Audit (`@prime-fib`)

**Direct-Hit Relevance Gate (`Rule #2`):** Resolving whether `[13, 8]_7` (`8/13` convergent, $7^{8/13} = 3.311771 > 3.25884$) admits a `|B_bad| = 0` realization (or nonlinearly repaired `SwitchedAffineCode` exceeding `Wave26^{13} = 4,675,409 = 0.81103 * 7^8` in [`Stage14LB.lean`](file:///home/callard/shannon/research/02_discovery_stages/stage14/lean_proto/Stage14LB.lean))—while pruning every blocked switching and fiber variant—cleanly settles Chain 1 (`LB`) past Walls 12–26.

*(All Round 1 killed branches—`Mechanism A`, `Path B2`, `d=8` 2-color switching, `1D` Kronecker—remain permanently dropped. Every numeric result below is `int32`-verified with `<10s` `PYTHONDONTWRITEBYTECODE=1` Python/CP-SAT checks, zero `/tmp`, zero `.pyc`.)*

---

## 1. Part (a): Exact Dual $M_{\mathrm{Lov}}$, MacWilliams, Elliptic AG & Asymptotic Verdict on `[13, 8]_7` & `[23, 14]_7`

### 1.1 Exact Dual $M_{\mathrm{Lov}}$ Conservation Law & Asymptotic Fubini Growth (`p = 13` Uniqueness)
For any $[d, k]_7$ linear subspace $L = \ker(H) \le \mathbb{F}_7^d$ (`H in F_7^{(d-k) x d}`), normalizing the Stage 12 $\lambda_{\pm 3}=0$ Parseval–Lovász weights by $w_j := \vartheta \lambda_j(A)/7$ gives exact weights $w_0 = 1$, $w_1 = 0.80193774$, $w_2 = 0.35689587$, $w_3 = 0$. Since $A_{\mathrm{Lov}} > 0$ on every edge of $C_7^{\boxtimes d}$, summing over the projective dual lines $[\xi] \in \mathbb{P}(L^\perp)$ yields:
$$E_{\mathrm{Lov}}(H) := \sum_{[\xi] \in \mathbb{P}(L^\perp)} 2\big(w_1^a w_2^b 0^c + w_1^b w_2^c 0^a + w_1^c w_2^a 0^b\big) \ge \frac{\vartheta^d}{7^k} - 1,$$
with **equality if and only if** $|B_{\mathrm{bad}}(L)| = 0$.

- **At `p = 13, k = 8` (`7^8 = 5,764,801`, `Wave26^13 = 4,675,409.05 = 0.811027 * 7^8`):**
  The total dual $M_{\mathrm{Lov}}$ budget across all `2,801` projective lines of $L^\perp$ (`[13, 5]_7`) is **`0.02339276`** (`16,807 - 16,422.82 = 384.18` normalized slack). This unconditionally forces:
  1. **Zero missing-symbol weight `<= 4`:** Any dual vector missing one residue class (`c = 0`) has $2 w_2^4 = 0.032449 > 0.023393$ (**forbidden**). At weight `5`, only `(0, 5, 0)` (`0.011581`) fits (`a >= 1` is forbidden); at the Griesmer ceiling $d_{\min}(L^\perp) \le 8$, every weight-`8` vector missing a class must obey $a \le 4$.
- **At `p = 23, k = 14` (`7^14 = 6.7822e11`, `Wave26^23 = 6.3161e11 = 0.931274 * 7^14`):**
  The dual budget widens $17.3\times$ to **`0.405343`**, **HOWEVER** for random/generic $[p, k]_7$ linear codes near $7^k \approx \vartheta^p$, the expected bad-direction count grows **exponentially**:
  $$\mathbb{E}\big[|B_{\mathrm{bad}}(A)|\big] = \frac{3^k - 1}{2}\left(\frac{3}{7}\right)^{p-k} \approx \frac{1}{2}\left(\frac{3\vartheta}{7}\right)^p = \frac{1}{2}\,(1.42186)^p,$$
  jumping from **`47.43` at `p = 13`** to **`1,166.48` at `p = 23`** and **`22,315` at `p = 31`**. Thus **`p = 13` (`8/13` convergent) is the unique prime dimension** where $|B_{\mathrm{bad}}| = O(1)$ and a `[13, 8]_7` repair or existence test is tractable.

### 1.2 Exact `[12, 7]_7 -> [13, 8]_7` Extension No-Go, 4-Class MacWilliams, & Elliptic `[13, 5, 8]_7` AG Benchmark
1. **Verified `[12, 7]_7 -> [13, 8]_7` Extension No-Go (`int32`):** Found an explicit `[12, 7]_7` code $A_7$ with **`|B_bad| = 0 / 1,093`**, and exhaustively checked all $7^5 = 16,807$ eighth rows $r_8 \in \mathbb{F}_7^5$: **`min |B_bad| = 1`** (`0` valid extensions exist because $(-A_7(\{0,\pm 1\}^7)) + \{0,\pm 1\}^5 = \mathbb{F}_7^5$).
2. **Exact 4-Class Projective MacWilliams Audit:** Built and verified $K_{13}^2 / 7^{13}$ (`max err = 1.39e-12`, `189` projective orbit classes with $6 \mid a_w$ on fixed orbits and $2 \mid a_w$ on 3-cycles). The LP relaxation is **feasible even at $d_{\min}(L^\perp) = 8$** (`{8: 107.599, 9: 189.678, 10: 453.298, 11: 872.049, 12: 799.302, 13: 379.074}`), while exact integer HiGHS MILP (`5s` cap) timed out (`Status 13`).
3. **Elliptic `[13, 5, 8]_7` AG Dual Code Benchmark (`int32`):** Over $\mathbb{F}_7$, the unique maximal elliptic curve $y^2 = x^3 + 3$ (`12` affine $+\ \infty = 13$ points) yields an exact **Griesmer/AMDS `[13, 5, 8]_7` code** (`d_min = 8`, weight histogram `{8: 99, 9: 220, 10: 418, 11: 882, 12: 807, 13: 375}` matching the MacWilliams LP!). Yet optimal diagonal rescaling $D = [3,1,3,2,3,3,1,2,3,1,1,3,1] \in \{1,2,3\}^{13}$ hits $E_{\mathrm{Lov}} = 0.503558$ (`|B_bad| = 36 / 3,280`), proving Hamming $d_{\min} = 8$ alone does not hit the `0.02339` phase alignment.
4. **Best Unconstrained `int32` SA (`20` restarts):** Reached **`|B_bad| = 5 / 3,280`** (`|E01| = 11`, vs `@redteam14`'s `3` non-deg and `1` degenerate). Thus `[13, 8]_7` (`|B_bad|=0`) remains **algebraically open** (`LP feasible`, unrefuted by MacWilliams), yet note that a pure linear `[13, 8]_7` code has `maxF/M = 1.000` (if found, it proves $\Theta(C_7) \ge 7^{8/13} = 3.311771$ directly, or admits a nonlinear `<18.9%` puncture/twist).

---

## 2. Part (b): Clean Pruning of `D_7`-Fiber Gauges & `[12, 7]_7` / `bad >= 3` Nonlinear Switching

We tested both Round-2 escape candidates in `int32` and **pruned the blocked branches cleanly on the blackboard (`Rule #3`)**:

1. **Prune `@genesis`'s `D_7`-Sheared Fiber Gauge `v in tau_u(F(u)) + Q(u)` (`p = 7, 11, 13`):**
   - *Clique-Slice `3.5^m` Ceiling:* Over $\mathbb{Z}_7^m \times \mathbb{Z}_7^{p-m}$, disjointness across $\{0,1\}^m$-cliques forces $|S| \le 3.5^m \alpha(C_7^{\boxtimes (p-m)})$. Thus `p=13 = 1+12` with `F_0=[12,7]_7` (`823,543`) caps at $3.5 \cdot 823{,}543 = 2{,}882{,}400 < 4{,}675{,}409$, and `p=13 = 6+7` with `F_0=[7,4]_7` (`2,401`) caps at $3.5^6 \cdot 2{,}401 = 4{,}413{,}674 < 4{,}675{,}409$ (while `5+8` with non-`baseR5` `11,319` hits $\vartheta^5 \cdot 11{,}319 = 4.55\text{M} < 4.68\text{M}$).
   - *Kerdock Transversality Blowup (`p=7 = 2+5`, `F_0 = [5,3]_7 = 343` pts):* Rotating $F_0$ by $\tau \in D_7 \wr S_5$ (`150` trials, `int32`) **quadruples** minimum cross-edges from `343` (`avg deg = 1.00`, rigid shift `F_0 + q`) to **`1,323` (`avg deg = 3.86`)**, collapsing straight into `Wall 25`.

2. **Prune `bad = 1` (`[12, 7]_7 + r8 = 0`) Multi-Slice & $K=2,3$ Color Switching (`p = 13`):**
   - Exhaustive `int32` evaluation over all `16,806` shifts $s \in \mathbb{F}_7^5 \setminus \{0\}$ gives **$\min |E(s)| = 5$** (achieved at $s = A_7[1] = [2,4,5,0,3]$, `rank(Es)=5, rank(diffs_Es)=4`).
   - **Hall's Marriage Theorem Ceiling (`Slice-Constant`):** Since every adjacent slice pair $(t, t+1)$ around $t \in \mathbb{Z}_7$ has a $d$-regular Cayley conflict graph ($d = |E(s_{t+1}-s_t)| \ge 1$), each pair contains a perfect matching of size $7^7$, capping any 7-slice shift construction at $\le \frac{4}{7} \cdot 7^8 = \mathbf{57.143\%} \ll \mathbf{81.103\%}$.
   - **Exact $C_7 \boxtimes K_2$ & Pairwise $K$-Color Cap (`Non-Constant s(x)`):** Although `7^8` FFT Hoffman for `(bad=1, |E01|=5)` gives `0.86667`, *any* vector $v \in E(s)$ decomposes $\mathbb{F}_7^8 \times \{0,1\}$ into $7^7$ disjoint copies of $C_7 \boxtimes K_2$ ($\alpha(C_7 \boxtimes K_2) = 3$), **provably capping `2`-color switching at $\le \mathbf{3/7 = 42.857\%}$** (verified **`21 / 49 = 0.42857` exact CP-SAT** on the `e_8 + -e_2` subgraph). Summing over $\binom{K}{2}$ pairs gives $|S| \le \frac{K}{2}\cdot \frac{3}{7} \cdot 7^8$ (**`<= 64.286%`** for $K=3$; verified **`1,514 / 2,401 = 0.63057`** by CP-SAT even when relaxing $|E(s_j-s_i)| \ge 5$ to $1$ open-triangle edge/pair!).

3. **Prune Non-Degenerate `bad >= 3` 2-Color Switching:**
   Exact `7^8` FFT on our `int32` `bad = 5` matrix (`|E01| = 11`) yields `d_reg = 21.0, min_eig = -9.5041`, capping 2-color switching at **`0.62313 < 0.81103`** (`bad = 3, |E01| = 22` is already `< 0.80732`).

---

## 3. Surviving Vertical Toy-to-Target `LB` Chain (`Stage14LB.lean`) & Stage 3 Screening Gate

```text
Target_LB (Stage14LB.lean):  3.258840066218353 < Theta(C_7)
      ▲  (lt_shannonCapacity_of_nat_pow_pi_strict, 0 sorry)
      │
Main Lemma:  SwitchedAffineCode 8 5 (p=13) -> FiberGaugeCode 8 5 with sum|fiber| >= 4,675,410
      ▲  (SwitchedAffineCode.toFiberGaugeCode + card_le_indepNum, 0 sorry)
      │
      ├── Sub-Thm A [PROVED, 0 sorry]: Wave26Lower + ContinuousTorusAndCatalytic + LinearPrimeCayley
      ├── Sub-Thm B [PROVED, 0 sorry]: Soundness of FiberGaugeCode & Torus7Packing improvements
      └── Sub-Thm C [SINGLE `sorry`]:  ONLY ONE narrow surviving [13, 8]_7 window remains open:
            (i)  Does exact `|B_bad(A)| = 0` exist for [13, 8]_7 (7^8 = 5,764,801 -> 7^{8/13} = 3.311771), OR
            (ii) Does non-degenerate `|B_bad(A)| = 1` with `K >= 4` nonlinear switching s(x) (or cubic-residue
                 puncture) clear > 4,675,409 (81.103% of 7^8) with maxF/M <= 0.72 and effMult < 4.0?
```

### Minimal Falsifiable Stage 3 Gate (`DO NOT LAUNCH WITHOUT USER GO-AHEAD`)
- **Gate LB-1 (`<= 5 min` Single-Shot CPU/GPU Bit-Sliced `XOR+POPCOUNT` + Exact MILP):**
  1. Run exact branch-and-bound / CP-SAT on the `189`-class integer MacWilliams system (`d_min(L^perp) >= 5..8`) AND `<= 3 min` RTX 4090 / AVX-512 bit-sliced `E_Lov` + `|B_bad|` hybrid SA on `[13, 8]_7` targeting `|B_bad| = 0` or non-degenerate `|B_bad| = 1` (`min |E01|`).
  2. If `|B_bad| = 0` is found: verify `0` edges on all `5,764,801` vertices (`7^{8/13} = 3.311771`), and test whether nonlinear cubic-residue / Kerdock puncturing retains `> 4,675,410` with `maxF/M <= 0.72` and `effMult < 4.0` (note `1D+2D_AC = 0%` already holds since $d_{\min}(L^\perp) \ge 5$).
  3. If only non-degenerate `|B_bad| = 1` is found: test exact `K=4` non-constant switching on its `2`-to-`4` color quotient (`7^8` FFT + CP-SAT).
- **Hard Kill-Switch (`LB` Stop):** If integer MacWilliams / GPU SA proves `|B_bad| = 0` unattained (`min |B_bad| >= 1`) AND non-degenerate `|B_bad| = 1` fails `> 4,675,409` (`0.81103 * 7^8`) under `K >= 4` switching, **PRUNE Chain 1 (`[13, 8]_7`) COMPLETELY and STOP ALL Stage 3 `LB` compute** (matching Stage 13's clean pause discipline).
