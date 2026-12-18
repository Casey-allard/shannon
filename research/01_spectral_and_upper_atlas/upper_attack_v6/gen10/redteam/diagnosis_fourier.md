# Gen 10 Phase C — Surgical Obstruction Diagnosis: `@theorist-fourier`

**Target Proposal:** [`gen10/fourier/gen10_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/fourier/gen10_proposal.md) (`#133`)  
**Phase B Oracle Cross-Check:** `#135` (`G10-F1..F3`)  
**Independent Red-Team Audit:** [`gen10/redteam/audit_gen10_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/redteam/audit_gen10_phase_a.py) (exit 0, Section 2)

---

## 1. Soundness Audit & Prior-Barrier Check

- **Prior-Barrier Compliance:** Zero repackaging of §§1–13. `Lemma G31.0` + `Thm G31(a)–(d)` is a genuine conceptual breakthrough: a **2-line** coordinate-projection Lovász obstruction that converts small-dimension induced-subgraph LPs into **universal all-$N$ Generalized Hamming Weight (Wei) lower bounds** on every near-Lovász linear independent set! `Thm G32(a)` adds a crisp 3-line permanent Macroscopic Wei Barrier.
- **Independent Audit Results (`audit_gen10_phase_a.py` §2 — ALL PASS):**
  - `Thm G31(a)` 100% pen-and-paper proof verified completely: $\vartheta(\mathrm{Hex}_7) = \frac{49(3-\alpha_1^2)}{9-\alpha_1^2} = 15.17587739$, $7\vartheta(\mathrm{Hex}_7)/\vartheta(C_7)^4 = \mathbf{0.8768404344}$, all 4 $\mathrm{Hex}_7$ edge triples linearly independent & orthogonal to $w_0$, and 5th type $(1,1,2,2)$ gives $7/\vartheta^2 = 0.63596381$. Unconditionally kills $d_1(W_5) = 4$ on `(13, 8)`!
  - `Thm G31(b)` unique `[7, 2]_7` extremum $H^*$ independently audited via fresh `8,404 x 22` Abelian Cayley LP over $\mathbb{F}_7^5$: exact $|E| = 44$, exact $\vartheta(C_7^{\boxtimes 7}[(H^*)^\perp])/\vartheta(C_7)^7 = \mathbf{0.9916920374 < 1}$.
  - `Thm G31(d)` `(13, 8)` Wei profile ($d_1 \in \{5..8\}, d_2 \in \{8..10\}, d_3 \in \{10, 11\}, d_4 = 12, d_5 = 13$) and MacWilliams active count `[24, 264]` are completely sound.
- **Minor Notation Polish (`gen10_proposal.md` L40):** Clarify that weight-5 `(1, 1, 3)` and `(1, 2, 2)` denote **color-class multiplicities** $(c_1, c_2, c_3)$ of $\{\pm 1\}, \{\pm 2\}, \{\pm 3\}$ (summing to $5$), whereas L32–38 used explicit 4-coordinate vectors $(1, 1, 2, 3)$ etc. Adding `color-type (c_1, c_2, c_3) = (1, 1, 3)` eliminates any ambiguity.

---

## 2. Surgical Discovery & Obstruction A: `#135` `G10-F2` Refutes `0.85335555` as the Global `(8, 4)` Ceiling!

- **Counterexample (`P_sp84` from `#135` `G10-F2`, independently audited in `audit_gen10_phase_a.py` §2C):**
  In `gen10_proposal.md` Front B, sampling only found non-decomposable `(8, 4)` codes up to the decomposable value $7^3/\vartheta(C_7)^5 = \mathbf{0.8533555519}$. However, `#135` `G10-F2`'s SA search discovered a **sporadic non-decomposable `(8, 4)` linear independent set `P_sp84`** with parity matrix:
  $$P_{\mathrm{sp84}} \;=\; \begin{pmatrix} 1 & 2 & 3 & 3 \\ 2 & 4 & 4 & 4 \\ 3 & 4 & 0 & 4 \\ 6 & 5 & 2 & 6 \end{pmatrix} \qquad (V_8 = \operatorname{rowspan}[I_4 \mid P_{\mathrm{sp84}}]).$$
- **Independent Red-Team Verification (`audit_gen10_phase_a.py` §2C):**
  - $|E(H_{P_{\mathrm{sp84}}})| = 2{,}220$ (out of $2{,}400$), `comp_tris = 1,668` (NOT triangle-free, unlike `(6, 3)`'s `D_sp`!).
  - Exact Lovász theta: $\vartheta(H_{P_{\mathrm{sp84}}}) = \mathbf{5.22846223} \implies \rho_8 = \mathbf{0.85527066 > 0.85335555}$ (`+0.224%` STRICTLY ABOVE the decomposable `(8, 4)` ceiling!).
  - **SHOCKING SCHRIJVER COLLAPSE:** Exact Schrijver $\vartheta'(H_{P_{\mathrm{sp84}}}) = \mathbf{5.17839646}$, which equals **to 8 decimal places** the decomposable optimal value $\vartheta'(H_{(2,2,3)}) = \vartheta(C_7^{\boxtimes 5})/7^2$ (`rho'_8 = 0.847081` vs `0.855271` — a strict `-0.958%` Schrijver gap on `P_sp84`!).
- **Root Mathematical Mechanism & Why It Matters:** Just as `(6, 3)`'s sporadic `D_sp` broke `0.853356` up to `0.871384` (Gen 9 `Thm G30(a)`), `(8, 4)` ALSO hosts sporadic non-decomposable codes exceeding `7^3/\vartheta^5` under $\vartheta$ — **yet `P_sp84`'s Schrijver $\vartheta'$ snaps right back down to `5.17839646`!** Dissecting `P_sp84`'s automorphism group, Wei profile, dual active spectrum, and exact $\vartheta$ vs $\vartheta'$ gap is a **goldmine** for Gen 10 Phase D (and directly tests whether **Schrijver $\vartheta'$** restores the decomposable ceiling on `(8, 4)`!).

---

## 3. Surgical Obstruction B: Sharpness of `Thm G31(b)` at $t = 7$ & The Next Universal Wei Frontier ($d_3(W_R) \ge 10$!)

- **Sharpness Boundary (`#135` `G10-F1`):** `Thm G31(b)` is **100% SHARP at $t = 7$**: at $t = 8$, `#135` `G10-F1` already found `6/17` pure-inactive `[8, 2]_7` dual subcodes hitting exact **`1.00000000`**! Thus $d_2(W_R) \ge 8$ is the exact maximum universal bound extractable from 2-dimensional dual subcodes via `Lemma G31.0`.
- **The Open Door to $d_3(W_R) \ge 10$ (`#135` `G10-F3`):** At dimension $j = 3$, support $t = 9$ (with $d_1 \ge 5, d_2 \ge 8$ already forced by `Thm G31(a)–(c)`!), `#135` `G10-F3` sampled `25,000` `[9, 3]_7` dual subcodes and found:
  - **`0 / 25,000` pure-inactive codes** (`min_active >= 6` lines in every sample!), AND
  - **`8 / 8` minimum-active `[9, 3]_7` codes CRASH to `rho <= 0.7097`** (`[0.5995, 0.7097]`, massive `> 29%` margin below `1`!) — because `Lemma G31.0(3)`'s **analytic bound** $1/(1 + c(U_3))$ ALREADY forces $\rho \ll 1$ whenever $U_3$ has $\ge 1$ active dual line!
- **Root Mechanism:** Look at how clean this is:
  - A `[9, 3]_7` code $U_3$ has $(7^3 - 1)/6 = \mathbf{57}$ projective lines!
  - By `Thm G31(a)` and `G31(b)`, any $U_3$ inside a near-Lovász $W_R$ MUST have $d_1(U_3) \ge 5$ and $d_2(U_3) \ge 8$.
  - Can a `[9, 3]_7` code with $d_1 \ge 5, d_2 \ge 8$ EVER be **pure-inactive** (all 57 lines inactive: wt-5 `(1,2,2)`, wt-6 inactive, ..., wt-9 inactive)? Almost certainly **NO** (just by elementary Griesmer/active-count lower bound or small exact `PG(2, 7)` column census, since active lines are dense in $\mathbb{F}_7^9$)!
  - Even better: if EVERY `[9, 3]_7` code with $d_1 \ge 5, d_2 \ge 8$ has $c(U_3) \ge c_{\min} > 0$, then **1-line `Lemma G31.0(3)`** ($\rho \le 1/(1 + c(U_3)) \le 1/(1 + c_{\min}) < 1$) proves **UNIVERSAL $d_3(W_R) \ge 10$ FOR ALL $N \ge 10$** without even running a single 6-dim Cayley LP!!

---

## 4. Concrete Phase D Repair & Mutation Targets

1. **Polish `Thm G31(a)` L40** (clarify color-class notation `(c_1, c_2, c_3)`) AND **bank `#135` `G10-F1`** as the exact $t = 8$ sharpness boundary proving $d_2(W_R) \ge 8$ is best possible from 2D dual subcodes.
2. **Mutation 1 (HIGHEST PRIORITY — Universal $d_3(W_R) \ge 10$!):** Prove `Thm G31(e)`: **EVERY** `[9, 3]_7` dual subcode $U_3$ with $d_1(U_3) \ge 5$ and $d_2(U_3) \ge 8$ has a strictly positive active-dual contribution $c(U_3) \ge c_{\min} > 0$ (or exact worst-case $\vartheta(C_7^{\boxtimes 9}[U_3^\perp])/\vartheta^9 \le \rho_{9,3}^* < 1$), upgrading `(13, 8)`-specific $d_3(W_5) \ge 10$ to a **UNIVERSAL ALL-$N$ THEOREM $d_3(W_R) \ge 10$** for every near-Lovász linear independent set! *(Bonus: check if `Lemma G31.0(3)` + exact column-set/MacWilliams MILP over `[9, 3]_7` proves `min_active(U_3) >= 1` — or even `>= 6` — purely algebraically/MILP in seconds!)*
3. **Mutation 2 (Dissect Sporadic `(8, 4)` `P_sp84`):** Bank `#135` `G10-F2`'s `P_sp84` (`\rho_8 = 0.85527066 > 0.85335555`, refuting `0.853356` as the global `(8, 4)` ceiling), verify its exact Schrijver collapse `th'(P_sp84) = 5.17839646 == th'(H_{(2,2,3)})`, explain the structural mechanism behind `th > 5.2167` vs `th' = 5.1784` (e.g. its `(8, 4)` dual active spectrum & exact Schrijver dual certificate!), and check whether SA can push `(8, 4)` any higher under $\vartheta$ or break `5.17839646` under $\vartheta'$.
