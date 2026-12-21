# p2-w18 — `poset_stress`: exact co-homomorphism poset and Vrana P3/P4 stress test

| Field | Value |
| :--- | :--- |
| Agent / pod / subteam | `p2-w18` / `pod2_vrana` / `poset_stress` |
| Status | **computer-assisted (exact arithmetic)** for hom counts, poset closure, LP feasibility, exhaustive CSP kills; **conjecture / finite feasibility witness** for the candidate table (not a construction of a spectral point) |
| Gate | candidate `P2-W18-POSET-FEAS-01` passes the shared Species-2 gate (14-key schema introduced in v5; current verifier reports `2026-12-20-v6`) |
| Corridor impact | none; no bound on $\Theta(C_7)$ moved |

## 0. One-paragraph verdict

The exact homomorphism/co-homomorphism order on the 11 graphs
$\{K_2,P_6,C_5,C_7,\overline{C_7},C_9,\mathrm{Pet},\overline{K_2},\overline{P_6},\overline{C_9},\overline{\mathrm{Pet}}\}$
has **55 distinct P4 inequalities** and 7 cover relations. Together with P3 additivity, complement duality, known lower/upper bounds, and exhaustive small-strong-product tests they **do not exclude**
$\phi(C_7)<\vartheta(C_7)=3.3176672073940954$ and $\phi(\overline{C_7})>2.109916264174742$.
A logarithmic LP finds an open feasible window, and an explicit value table
$(\phi(C_5),\phi(C_7),\phi(\overline{C_7}),\phi(C_9),\phi(\mathrm{Pet}))=(2.30,3.29,2.15,4.35,4.30)$
satisfies every derived inequality and passes the shared Species-2 gate (v6) with safe strict margins
(0.027667 below $\vartheta(C_7)$, 0.040084 above $\vartheta(\overline{C_7})$, product margin 0.0735 over 7).
**This is only a feasibility witness for finite necessary conditions**, not a construction of a Vrana spectral point (P1/P2 on all distributions/products is still missing). The genuine asymmetric corners tested here are killed by P4 or P3: the odd-hole LP $\phi_{\mathrm{OH}}$ violates P4 on
$\overline{C_7}\le C_5$ (witness hom $C_7\to C_5$, count 70) and on $\overline{C_9}\le C_5$; the reflection mixture $F_t$ violates P3 on $\overline{K_2}=K_1\sqcup K_1$; the rank homotopy $f_a$ satisfies all P4 inequalities on the poset but fails strong-product submultiplicativity on all three gate products.

## 1. Exact homomorphism counts

All counts are exact integers from bucket/variable elimination (`hom_count_exact` in `script.py`, 11×11 matrix in `output.json`), cross-checked by $\mathrm{Hom}(C_n,H)=\operatorname{tr}(A_H^n)$ for $n=5,7,9$ and by two independent backtracking implementations during development.

Key positive relations (source → target, count):
- $K_2,P_6$ map to every graph with an edge; they map to each other (10 and 2).
- $C_5\to C_5$ (120), $\to\overline{C_7}$ (910), $\to\mathrm{Pet}$ (120); zeros to $K_2,P_6,C_7,C_9$.
- $C_7\to C_5$ (**70**), $\to C_7$ (14 automorphisms), $\to\overline{C_7}$ (**15806**), $\to\mathrm{Pet}$ (1680); zeros to $K_2,P_6,C_9$.
- $\overline{C_7}\to\overline{C_7}$ only (automorphisms); **all other entries of its row are 0** (it contains a triangle, so it maps to no triangle-free graph and to no cycle).
- $C_9\to C_5$ (360), $\to C_7$ (126), $\to\overline{C_7}$ (259224), $\to\mathrm{Pet}$ (17640).
- $\mathrm{Pet}\to\overline{C_7}$ (32760), $\to\mathrm{Pet}$ (automorphisms); zeros to $K_2,P_6,C_5,C_7,C_9$ (in particular $\mathrm{Pet}\not\to C_5$).
- Complements: $\overline{P_6}\to\overline{C_7}$ (168), $\overline{C_7}\to\overline{C_9}$ (7056), $\overline{C_7}\to\overline{\mathrm{Pet}}$ (2520); $\overline{C_9}$ and $\overline{\mathrm{Pet}}$ have only zero entries among the 11 graphs (besides self).

The ordinary homomorphism order is **not** the P4 order. P4 uses co-homomorphisms: for every hom $A\to B>0$,
$$f(\overline A)\le f(\overline B).$$

## 2. Induced P4 inequalities and their cover relations

`p4_relations` in `output.json` lists all 55 inequalities with the smallest hom witness. The transitive reduction has 7 cover relations:

| co-hom inequality | witness hom (count) |
| :--- | :--- |
| $f(C_5)\le f(\overline{\mathrm{Pet}})$ | $C_5\to\mathrm{Pet}$, count 120 |
| $f(C_7)\le f(C_9)$ | $\overline{C_7}\to\overline{C_9}$, count 7056 |
| $f(C_7)\le f(\mathrm{Pet})$ | $\overline{C_7}\to\overline{\mathrm{Pet}}$, count 2520 |
| $f(\overline{C_9})\le f(\overline{C_7})$ | $C_9\to C_7$, count 126 |
| $f(\overline{C_7})\le f(C_5)$ | $C_7\to C_5$, count 70 |
| $f(P_6)=3\le f(C_7)$ | $\overline{P_6}\to\overline{C_7}$, count 168 |
| $f(\overline{\mathrm{Pet}})\le f(P_6)=3$ | $\mathrm{Pet}\to\overline{P_6}$, count 8400 |

Consequences used below (all follow from the 55, or directly from them):
$$f(\overline{C_7})\le f(C_5)\le f(C_7),\qquad
f(\overline{C_7})\le f(\overline{C_9})\le f(C_5)\le f(C_9),$$
$$f(C_7)\le f(C_9),\quad f(C_7)\le f(\mathrm{Pet}),\quad
f(\overline{\mathrm{Pet}})\le\min\bigl(f(\mathrm{Pet}),f(C_7),3\bigr),\quad
f(\overline{\mathrm{Pet}})\ge\max\bigl(f(C_5),f(\overline{C_7})\bigr),$$
$$f(C_5)\le f(P_6)=3,\quad f(\overline{C_9})\le f(P_6)=3,\quad
2\le f(\overline{C_9})\le f(C_5).$$
There is **no** P4 inequality $f(C_7)\le f(\overline{C_7})$ (that would need a hom $\overline{C_7}\to C_7$, count 0); the inequality runs the other way, $f(\overline{C_7})\le f(C_7)$, from $C_7\to\overline{C_7}$.

## 3. P3 additivity and disjoint unions

P3 at the optimizing distributions gives the exact graph-value law
$$f(G\sqcup H)=f(G)+f(H).$$
Combined with P4 ($A\to B\Rightarrow f(\overline A)\le f(\overline B)$) and complement duality $f(X)f(\overline X)\ge|X|$,
$$A\to B\ \Longrightarrow\ f(A)\,f(\overline B)\ge|A|.$$
For a disjoint union $Q=\bigsqcup_i G_i$ mapping to $R$, the mixed inequality
$f(Q)f(\overline R)\ge|Q|$ is exactly the sum of the single-graph inequalities
$f(G_i)f(\overline R)\ge|G_i|$; so P3 + P4 + complement duality adds no mixed constraint beyond the single-graph ones. (Verified symbolically and on candidate samples in `output.json`; e.g. $(C_9\sqcup C_7)\to C_7$ gives $(4.35+3.29)\cdot2.15=16.43\ge16$.)

## 4. Known values, lower and upper bounds

- Perfect/trivial pins (Vrana Prop. 5.11): $f(K_2)=1$, $f(\overline{K_2})=2$, $f(P_6)=3$, $f(\overline{P_6})=2$, $f(\overline{K_m})=m$; also $f(P_3)=2$, $f(C_4)=2$.
- Certified lower bounds for every spectral point: $f(C_5)\ge\Theta(C_5)=\sqrt5$, $f(C_7)\ge3.258840066218353$ (Lean), $f(\overline{C_7})\ge2.036699207167477$, plus $f\ge\alpha$: $f(C_9)\ge4$, $f(\mathrm{Pet})\ge4$, $f(\overline{C_9})\ge2$, $f(\overline{\mathrm{Pet}})\ge2$.
- Fractional-clique-cover upper bounds $f(G)\le\overline{\chi}_f(G)=|V|/\omega(G)$ for these vertex-transitive graphs: $f(C_5)\le2.5$, $f(C_7)\le3.5$, $f(\overline{C_7})\le7/3$, $f(C_9)\le4.5$, $f(\mathrm{Pet})\le5$, $f(\overline{C_9})\le2.25$, $f(\overline{\mathrm{Pet}})\le2.5$; on the gate strong products $f(C_5^{\boxtimes2})\le6.25$, $f(C_7^{\boxtimes2})\le12.25$, $f(C_7\boxtimes\overline{C_7})\le49/6$.

## 5. Small strong products

Every product of two graphs from $\{K_2,P_6,C_5,C_7,C_9,\mathrm{Pet}\}$ has clique number $\omega=4$; any product containing $\overline{C_7}$ has $\omega\ge6$. Among the 11 base graphs only $\overline{C_9}$ and $\overline{\mathrm{Pet}}$ have $\omega\ge4$ (both 4), so products can only map to those two; products containing $\overline{C_7}$ map to no base graph.

- **$\chi_f$ obstruction for $\overline{C_9}$** ($\chi_f(\overline{C_9})=9/2=4.5$): exact $\alpha$ gives $\chi_f(P)=|P|/\alpha(P)>4.5$ for $C_5^2(5)$, $C_7^2(4.9)$, $C_7\boxtimes\overline{C_7}(7)$, $K_2\boxtimes C_5(5)$, $K_2\boxtimes C_7(14/3)$, $K_2\boxtimes\mathrm{Pet}(5)$, $P_6\boxtimes C_5(5)$, $P_6\boxtimes C_7(14/3)$, $P_6\boxtimes\mathrm{Pet}(5)$, $C_5\boxtimes C_7(5)$, $C_5\boxtimes C_9(5)$, $C_5\boxtimes\mathrm{Pet}(6.25)$, $C_7\boxtimes\mathrm{Pet}(35/6)$, $C_7\boxtimes C_9(63/13)$. So none of these maps to $\overline{C_9}$.
- **Exhaustive backtracking** (with vertex-transitivity symmetry fixing, exact) kills all tested non-bipartite product maps to $\overline{\mathrm{Pet}}$ (30 negative tests in `output.json`), including $C_5^2$, $C_7^2$, $C_5\boxtimes C_7$, $C_5\boxtimes C_9$, $C_7\boxtimes C_9$, $C_9\boxtimes\mathrm{Pet}$, $\mathrm{Pet}^2$, $C_7\boxtimes\overline{C_7}$, $C_5\boxtimes\mathrm{Pet}$, $C_7\boxtimes\mathrm{Pet}$. The only product maps to $\overline{\mathrm{Pet}}$ are from the bipartite products $K_2^2,K_2\boxtimes P_6,P_6^2$, which only reproduce $f(\mathrm{Pet})\ge4$.
- **Positive maps to $\overline{C_9}$**: $K_2^2,K_2\boxtimes P_6,P_6^2$ (trivial $f(C_9)\ge4$) and **$K_2\boxtimes C_9\to\overline{C_9}$** (found by backtracking), which yields the new constraint
$$f(C_9)^2\ge18\quad\Longleftrightarrow\quad f(C_9)\ge\sqrt{18}=4.242640687\ldots$$
- **Unresolved searches** (conservative constraints imposed anyway): $C_9^2\to\overline{C_9}$ would give $f(C_9)^3\ge81$; $P_6\boxtimes C_9\to\overline{C_9}$ would give $f(C_9)^2\ge18$. Also $C_7^2\to\overline{C_9}$ is impossible by $\chi_f=4.9>4.5$. The candidate $f(C_5)=2.30$, $f(C_7)=3.29$, $f(\overline{C_7})=2.15$, $f(C_9)=4.35$, $f(\mathrm{Pet})=4.30$ satisfies both conservative bounds ($4.35^2=18.9225\ge18$, $4.35^3=82.31\ge81$).
- Products to base graphs give no other nontrivial constraint; product complements satisfy $u_G\ge|G|/f(G)$ with $u_{C_5^2}\le5$, $u_{C_7^2}\le4.9$, $u_{C_7\boxtimes\overline{C_7}}\le7$, all consistent.

## 6. Window feasibility: the poset does **not** kill the target corner

Solving the log-linear LP (P4 inequalities, complement duality, multiplicativity on gate products, $\alpha$/$\Theta$ lower bounds, fractional-clique-cover upper bounds, product constraints $f(C_9)^2\ge18$, $f(C_9)^3\ge81$) gives:

- status `optimal`; maximum balanced margin $t^*=0.0178905634$ in
  $\log f(C_7)\le\log\vartheta(C_7)-t$, $\log f(\overline{C_7})\ge\log\vartheta(\overline{C_7})+t$;
- feasible projection in the window (strict bounds enforced with $10^{-9}$):
  $$f(C_7)\in[3.2588400662,\;3.3176672074),\qquad
    f(\overline{C_7})\in(2.1099162642,\;7/3].$$
  The lower endpoint for $f(C_7)$ is the certified $\Theta(C_7)$ Lean lower bound; the upper endpoint is $\vartheta(C_7)$ itself; $f(\overline{C_7})$ is capped at the fractional-clique-cover bound $7/3$, which is attained by $\phi_{\mathrm{OH}}$ on $\overline{C_7}$.
- The LP optimum sits on the $f(C_7)$ lower bound $3.2588400662$ with $f(\overline{C_7})\approx2.1480035405$, $f(C_5)\approx\sqrt5$, confirming the window is nonempty for all $f(C_7)$ from the certified lower bound up to (but strictly below) $\vartheta(C_7)$.

### Explicit poset-consistent candidate table (`P2-W18-POSET-FEAS-01`)

| graph key | value |
| :--- | ---: |
| `Kbar_2` | 2.0 |
| `Kbar_3` | 3.0 |
| `Kbar_4` | 4.0 |
| `P3` | 2.0 |
| `C4` | 2.0 |
| `P6` | 3.0 |
| `C9` | 4.35 |
| `Pet` | 4.30 |
| `C5` | 2.30 |
| `C7` | 3.29 |
| `Cbar7` | 2.15 |
| `C5_sq` | 5.29 ($=2.30^2$) |
| `C7_sq` | 10.8241 ($=3.29^2$) |
| `C7_x_Cbar7` | 7.0735 ($=3.29\cdot2.15$) |

Additional poset values checked (not gate keys): $f(\overline{C_9})=2.10$, $f(\overline{\mathrm{Pet}})=2.40$, $f(\overline{K_2})=2$, $f(\overline{P_6})=2$. All 55 P4 inequalities hold with zero violations; complement products are $2.30^2=5.29\ge5$, $3.29\cdot2.15=7.0735\ge7$, $4.35\cdot2.10=9.135\ge9$, $4.30\cdot2.40=10.32\ge10$. Gate margins (v6 relative strict margin 1e-9): $C_7$ below $\vartheta$ by $0.0276672074$; $\overline{C_7}$ above $\vartheta(\overline{C_7})$ by $0.0400837358$; $C_7$ above the certified $\Theta$ lower bound by $0.0311599338$; $C_5$ above $\sqrt5$ by $0.0639320225$; $C_7\overline{C_7}$ above 7 by $0.0735$; $C_7^2$ above 10 by $0.8241$; $C_7\boxtimes\overline{C_7}$ above 7 by $0.0735$. All strict inequalities clear the gate's $10^{-9}$ margin by more than 7 orders of magnitude.

**Honesty caveat.** The evaluator emits a finite table on the gate graphs; it is a feasibility witness for the finite necessary conditions, not a formula for a spectral point and not a proof that any point below $\vartheta$ exists. Pod 6 should treat it as provisional at best.

## 7. Specific asymmetric assignments: exact falsifiers

### 7.1 Odd-hole + clique LP $\phi_{\mathrm{OH}}$ (from the curvature-asymmetry campaign)

Exact LP values on the 11 graphs: $C_5=2$, $C_7=3$, $\overline{C_7}=7/3$, $C_9=4$, $\mathrm{Pet}=4$, $\overline{C_9}=9/4$, $\overline{\mathrm{Pet}}=5/2$.
It fails Gate 2 ($2<\sqrt5$). P4 violations:
- $\overline{C_7}\le C_5$: $7/3=2.3333>2$, witness hom $C_7\to C_5$ (70 homomorphisms);
- $\overline{C_9}\le C_5$: $9/4=2.25>2$, witness hom $C_9\to C_5$ (360 homomorphisms).
The **smallest falsifying graph relation** is the co-homomorphism $\overline{C_7}\le C_5$ with ordinary hom witness $C_7\to C_5$ (graphs of 7 and 5 vertices; 70 homomorphisms).

### 7.2 Rank-inequality corner homotopy $f_a$ at $a=2/5$

Values: $C_5=25/11=2.272727$, $C_7=21/6.4=3.28125$, $\overline{C_7}=35/16=2.1875$, $C_9=30/7=4.285714$, $\mathrm{Pet}=50/11=4.545455$, $\overline{C_9}=15/7=2.142857$, $\overline{\mathrm{Pet}}=25/11=2.272727$; perfect pins $P_6=3,\overline{P_6}=2$.
**All 55 P4 inequalities hold (0 violations) and all complement inequalities hold.** Its failure is strong-product submultiplicativity: $f_a(C_5^{\boxtimes2})=25/4.4=5.681818> (25/11)^2=5.165289$; $f_a(C_7^{\boxtimes2})=490/43.6=11.238532>3.28125^2=10.766602$; $f_a(C_7\boxtimes\overline{C_7})=49/6.4=7.65625>3.28125\cdot2.1875=7.177734$.

### 7.3 Complement-reflection mixture $F_t$ at $t=0.01$

$f_t(\overline{K_2})=2^{1-t}=1.986185<2=2f_t(K_1)$, a P3 failure on $\overline{K_2}=K_1\sqcup K_1$; and $f_t(P_6)=3^{1-t}2^t=2.987861<3=\alpha(P_6)$ (validity).

### 7.4 Falsifier catalogue for crossed target assignments

The complete catalogue (55 rows) is in `output.json` → `assignment_stress_tests.falsifier_catalogue`. The most useful minimal witnesses:
- $f(\overline{C_7})>f(C_5)$ falsified by $\overline{C_7}\le C_5$ (witness $C_7\to C_5$, 70).
- $f(C_5)>f(\overline{\mathrm{Pet}})$ falsified by $C_5\le\overline{\mathrm{Pet}}$ (witness $C_5\to\mathrm{Pet}$, 120).
- $f(C_7)>f(C_9)$ or $f(C_7)>f(\mathrm{Pet})$ falsified by $C_7\le C_9$ (witness $\overline{C_7}\to\overline{C_9}$, 7056) and $C_7\le\mathrm{Pet}$ (witness $\overline{C_7}\to\overline{\mathrm{Pet}}$, 2520).
- $f(\overline{C_9})>f(\overline{C_7})$ falsified by $\overline{C_9}\le\overline{C_7}$ (witness $C_9\to C_7$, 126).
- $f(C_7)<3$ falsified by $P_6\le C_7$ (witness $\overline{P_6}\to\overline{C_7}$, 168).
- $f(\overline{\mathrm{Pet}})>3$ falsified by $\overline{\mathrm{Pet}}\le P_6$ (witness $\mathrm{Pet}\to\overline{P_6}$, 8400).
- $f(C_9)<\sqrt{18}$ falsified by the product co-homomorphism $C_9\le\overline{K_2\boxtimes C_9}$ (witness hom $K_2\boxtimes C_9\to\overline{C_9}$).
- $f(C_7)f(\overline{C_7})<7$, $f(C_9)f(\overline{C_9})<9$, $f(\mathrm{Pet})f(\overline{\mathrm{Pet}})<10$, $f(C_5)^2<5$ falsified by complement duality.

## 8. Files and reproduction

- `script.py` — full computation; writes `output.json`. Runtime ≈34 s on the local CPU (`CUDA_VISIBLE_DEVICES=""`, `python3 -B -W error`).
- `output.json` — exact hom matrix, all P4 relations/covers, LP feasibility, candidate checks, product CSP results, assignment stress tests.
- `submission.json` — evidence-contract submission (status `computer-assisted (exact arithmetic)` for the poset/kills; the candidate table is flagged as a finite feasibility witness).
- `candidates/P2-W18-POSET-FEAS-01/` — `manifest.json`, self-contained `evaluate.py` emitting all 14 gate keys, captured `output.json`, `gate_result.json` from `checks/verify_candidate.py`.

Reproduce the candidate gate from the campaign root:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py \
  --manifest runs/round1/pod2_vrana/agents/p2-w18/candidates/P2-W18-POSET-FEAS-01/manifest.json \
  --json-out runs/round1/pod2_vrana/agents/p2-w18/candidates/P2-W18-POSET-FEAS-01/gate_result.json
```
