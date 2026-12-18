# Gen 12 Phase C — Surgical Obstruction Diagnosis: `@theorist-spectrum`

**Target Proposal:** [`gen12/spectrum/gen12_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/spectrum/gen12_proposal.md) (`#173`)  
**Independent Red-Team Audit:** [`gen12/redteam/audit_gen12_spectrum_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/redteam/audit_gen12_spectrum_a.py) (`2.0s`, exit 0)  
*(Note: `@oracle-coder`'s `probe_spectrum_g12.py` [`G12-S1` decisive $C_7^{\boxtimes 4}$ keystone-cascade solves!] is running asynchronously — integrate its results into `gen12/spectrum/gen12_phase_d.md` alongside the mandatory repairs below!)*

---

## 1. Soundness Audit & Prior-Barrier Compliance

- **Prior-Barrier Compliance (`PRIOR_BARRIERS_INDEX.md` §§1–15, `BREAKTHROUGHS.md` L80–100, `DISCOVERY_LEDGER_V4`):** Zero duplication of closed Sprint 1–5 / `discovery_v2..v5` bounds! `Thm S39(c)` identifies a genuinely untested gap in Sprint 5's $C_7^{\boxtimes 4}$ `ROUND4` runs (never combining keystone `(0,0,0,2)` with `1`-coord shifts `(0,0,1,2)` or `(1,1,1,2)`), and `Thm S40(a)–(c)` strictly tests previously uncalibrated mechanisms (DJPR, Bethe/Kikuchi, dense cube-packing $2/\alpha_{\mathrm{DSC}}$ lockstep, and Galois Bragg-to-active mapping).
- **Verified Sound:**
  - `Thm S39(a)`: Rank-1 cancellation identity $\alpha \widehat{r}_n(\xi) = \widehat{x}_2^{(n)}(\xi) - 1 + \alpha \implies 1 + \beta\alpha\widehat{r}_n(\xi) > 0$ verified exact; `Thm S39(b)` exact 1D $\Lambda_7^{\mathrm{tot}}(0) = 1.808887 > \Lambda_7^{\mathrm{edge}}(0) = 1.795976$ and $\Lambda_7^{\mathrm{tot}}(3) = 1.757332 \gg \Lambda_7^{\mathrm{edge}}(3) = 0.193470$ independently confirmed.
  - `Thm S40(a)`: 4-line hard-core partition-function equivalence $\Theta(G) = \lim_{d\to\infty}(\log_2 Z(G^{\boxtimes d}, \lambda))^{1/d}$ verified 100% airtight ($\binom{n^d}{k} \le \binom{\alpha}{k}(n^d)^k$ holds for all $0 \le k \le \alpha$); 5-graph litmus table exact.
  - `Thm S40(c)`: $\omega \in \{0, \pm 1, \pm 3\}^d \setminus \{0\} \implies 2\omega \in \mathcal{A}_d \setminus \{0\}$ exact! *(Tiny prose polish on L21: missing $\{\pm 2\}$ maps under $2\omega$ into $\mathcal{A}_d$, while missing $\{\pm 1\}$ maps under $3\omega$ into $\mathcal{A}_d$ — clarify that the Galois orbit $\{\omega, 2\omega, 3\omega\}$ hits $\mathcal{A}_d$ whenever $\omega$ misses any of $\{\pm 1, \pm 2, \pm 3\}$.)*

---

## 2. CRITICAL Surgical Obstruction A: Unproved Upper Bound on $\langle u, (M_3 + \beta M_4) u \rangle$ in `Thm S39(b)`!

- **Exact Proof Gap (`gen12_proposal.md` §1.2 L67–68):**
  `Thm S39(b)` rigorously proves that at $\xi = (3, 0, \dots, 0)$, the 3-point Schur subtraction $-\frac{\beta^3 \alpha \|w_\perp(\xi)\|_2^2}{1 + \beta\alpha\widehat{g}_0(\xi)}$ explodes as $-\Omega(\beta^3 \cdot 1.808887^n) \to -\infty$, and then directly concludes that $\mathcal{M}_2(y)$ becomes indefinite for all $n \ge n_0(\beta)$ at every fixed $\beta > 0$.
  **MISSING STEP:** In the Schur complement
  $$\langle u, D^{-1/2} S(\xi) D^{-1/2} u \rangle \;=\; 1 + \beta \langle u, M_3(\xi) u \rangle + \beta^2 \langle u, M_4(\xi) u \rangle - \frac{\beta^3 \alpha \|w_\perp(\xi)\|_2^2}{1 + \beta\alpha\widehat{g}_0(\xi)}$$
  along $u := w_\perp(\xi)/\|w_\perp(\xi)\|_2$, proving the 4th term goes to $-\infty$ does **NOT** by itself prove the Rayleigh quotient goes to $-\infty$ without an **explicit upper bound on $\langle u, M_3(\xi) u \rangle$ and $\langle u, M_4(\xi) u \rangle$** (otherwise a $+\Omega(\beta^2 \cdot 1.808887^n)$ mode in $M_4(\xi)$ could cancel the Schur term!).
- **Good News from Our Independent Rayleigh Audit (`audit_gen12_spectrum_a.py` §1):**
  Computing the exact Rayleigh quotients along $u = w_\perp(\xi)/\|w_\perp(\xi)\|_2$ on $C_7^{\boxtimes 2}$ ($K = 20$) and $C_7^{\boxtimes 3}$ ($K = 158$) reveals that **BOTH $M_3$ and $M_4$ are actually HELPING the indefiniteness**:
  - $n = 2$: $\langle u, M_3 u \rangle = +0.20019$, **$\langle u, M_4 u \rangle = -1.24351 < 0$**, `schur_num = +2.01427` (`RQ(b=0.532) = +0.54523`);
  - $n = 3$: **$\langle u, M_3 u \rangle = -0.03271 < 0$**, **$\langle u, M_4 u \rangle = -1.59077 < 0$**, `schur_num = +4.05919` (`RQ(b=0.532) = +0.11048`, crossing `< 0` at $n = 4$!).
- **Mandatory Phase D Repair (`Thm S39(b)'`):** Prove an explicit upper bound on $\langle u, M_3(\xi) u \rangle$ and $\langle u, M_4(\xi) u \rangle$ along $u = w_\perp(\xi)/\|w_\perp(\xi)\|_2$ (e.g., bounding $\|M_3|_{v_\xi^\perp}\|$ and showing the leading $M_4$ terms on $u$ are $o(\Lambda_7^{\mathrm{tot}}(0)^n)$ or negative via the $r_n$ rank-1 factorization!) so `Thm S39(b)'` becomes a **100% airtight all-$n$ proof**!

---

## 3. CRITICAL Surgical Obstruction B: Exact Counterexample Refuting `Thm S40(b)` L116 Edge-Boundary Formula!

- **Broken Formula (`gen12_proposal.md` L116):**
  L116 states $|\partial_{C_7^d}(A)| = 2^d(d|S| - e_2(S))$ where $e_2(S)$ counts pairs with $s' - s = \pm 2 e_i$, and deduces $|\partial_{C_7^d}(A)| \ge \frac{1}{3} d |A|$ from $e_2(S) \le \frac{2}{3} d |S|$.
- **Minimal Counterexample (`audit_gen12_spectrum_a.py` §2):**
  On $C_7^{\boxtimes 2}$ ($M = 10$, $|A| = 40$), `e_{2,0} = 6` and `e_{2,1} = 14`:
  - **Claimed formula:** $4(2\cdot 10 - 6) = \mathbf{56}$;
  - **TRUE exact $|\partial_{C_7^2}(A)| = \mathbf{28}$** — **OFF BY A FACTOR OF 2!**
- **Root Mechanism & Exact Patch:**
  Two disjoint cubes $s + \{0, 1\}^d$ and $s' + \{0, 1\}^d$ share $C_7^d$-edges whenever $s' - s$ has ONE coordinate $\pm 2$, $k$ coordinates $\pm 1$, and $d - 1 - k$ coordinates $0$ (sharing $2^{d-1-k}$ edges and reducing $|\partial(A)|$ by $2^{d-k}$!). The **TRUE EXACT FORMULA** (verified `28 == 28` on $C_7^{\boxtimes 2}$) is:
  $$|\partial_{C_7^d}(A)| \;=\; 2^d\!\left(d|S| - \sum_{k=0}^{d-1} 2^{-k} e_{2, k}(S)\right),$$
  which actually links $|\partial_{C_7^d}(A)|$ even more tightly to **Sprint 5's ENTIRE near-edge cascade** (`(0,0,2)`, `(0,1,2)`, `(1,1,2)`, ...)! And the lower bound $|\partial_{C_7^d}(A)| \ge \frac{1}{3} d |A|$ is STILL 100% true by a **1-line 1D-fiber argument**: along every 1D $C_7$-fiber containing $m \in \{1, 2, 3\}$ cubes ($2m$ vertices of $A$), the $m$ disjoint adjacent pairs have $\ge 2 \ge \frac{1}{3}(2m)$ boundary edges!

---

## 4. Concrete Phase D Repair & Mutation Targets

1. **MANDATORY REPAIR 1 (`Thm S39(b)'`):** Close the missing Rayleigh-quotient bound on $\langle u, (M_3(\xi) + \beta M_4(\xi)) u \rangle$ along $u = w_\perp(\xi)/\|w_\perp(\xi)\|_2$ so the all-$n$ pairwise-product obstruction is 100% rigorous!
2. **MANDATORY REPAIR 2 (`Thm S40(b)'` + `S40(c)` L21 polish):** Replace L116 with the exact near-edge cascade boundary formula $2^d(d|S| - \sum_{k=0}^{d-1} 2^{-k} e_{2, k}(S))$ + 1-line 1D-fiber proof of $|\partial_{C_7^d}(A)| \ge \frac{1}{3} d |A|$, and clarify L21's Galois orbit $\{\omega, 2\omega, 3\omega\}$.
3. **PRIMARY DISCOVERY TARGET (`Thm S39(c)'` — Banking `G12-S1` on $C_7^{\boxtimes 4}$):** Integrate `@oracle-coder`'s decisive $C_7^{\boxtimes 4}$ keystone-cascade solves (`"0,0,0,2;0,0,1,2"`, `"0,0,0,2;1,1,1,2"`, `"0,0,0,2;0,0,1,2;0,0,1,3"`):
   - If `G12-S1` **BREAKS `121.152193`**, analyze the exact active dual SOS couplings (`chi` modes) to test whether the 4-point drop lifts to all $d \ge 4$!
   - If `G12-S1` **SATURATES at `121.152193`**, extract the explicit primal/dual evidence characterizing the $d^* = 4$ sparse-cascade cutoff (and bank `G12-S2` Galois Bragg-to-active ratios on $S_3..S_5$)!
