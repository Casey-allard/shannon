# p1e-w3 — quantum information / non-signaling global-in-$d$ no-go audit

**Agent:** `p1e-w3` (`pod1_transplant`, subteam `quantum_information`)  
**Scope:** extract global-in-$d$ proof operations from non-signaling / entanglement-assisted / tracial quantum graph parameters and decide whether any yields an asymmetric spectral point for $\Theta(C_7)$ outside Buckets 1–28.

## Bottom line

No asymmetric classical spectral point is produced. Two standard quantum-information operations are formalized as global-in-$d$ functionals and **exactly killed**:

1. **Non-signaling zero-error assistance collapses to Bucket 1.** The non-signaling assisted independence number equals the fractional packing / fractional clique-cover number
   $$\alpha_{\mathrm{ns}}(G)=\bar\chi_f(G)=\text{fractional packing number},$$
   which is multiplicative under the strong product and equals $|V(G)|/\omega(G)$ on vertex-transitive graphs. On $C_7$ it is $7/2=3.5>\vartheta(C_7)=3.317667207\ldots$; on $C_7^d$ it is exactly $(7/2)^d$. This is the already-closed fractional clique cover / nonnegative packing bound.
2. **Entanglement-assisted / Schrijver–Szegedy upper bounds are capped pointwise by $\vartheta$.** Beigi's integer ceiling gives
   $$\alpha(G)\le\alpha^*(G)\le\lfloor\vartheta(G)\rfloor\le\vartheta(G),\qquad
   \Theta^*(G):=\sup_{d\ge1}\alpha^*(G^{\boxtimes d})^{1/d}\le\vartheta(G).$$
   Hence any Species-2 functional bounded above by $\vartheta$ fails the required strict Gate 3 on $\overline{C_7}$ (it cannot exceed $\vartheta(\overline{C_7})=2.109916264\ldots$).
3. **Integer-floor contraction cannot close the all-$d$ gap.** Even granting $\alpha^*(C_7^{\boxtimes d})\le\lfloor\vartheta(C_7)^d\rfloor$ for every $d$,
   $$r_d:=\lfloor\vartheta(C_7)^d\rfloor^{1/d}\longrightarrow\vartheta(C_7),\qquad
   0\le\vartheta(C_7)-r_d\le\frac{1}{d\,r_d^{\,d-1}}\to0.$$
   The cubic-irrational floor defect is additive $O(1)$ per power and its $d$-th root vanishes. This is a global-in-$d$ contraction no-go, with exact $d=1,2,3,\dots$ values below.

Both candidate evaluations are retained as **kills**; neither passed the shared 60-second gate. `gate_passed=false`, `is_candidate=false`.

## Exact values and residuals

Let $\rho=2\cos(\pi/7)$. In $\mathbb{Z}[\rho]$ with $\rho^3=\rho^2+2\rho-1$:

- $\vartheta(C_7)=\dfrac{7\cos(\pi/7)}{1+\cos(\pi/7)}=-1+6\rho-2\rho^2=3.317667207394095392733\ldots$
- $\vartheta(\overline{C_7})=1+\sec(\pi/7)=5+2\rho-2\rho^2=2.109916264174742382844\ldots$
- $\vartheta(C_7)\vartheta(\overline{C_7})=7$ **exactly** in $\mathbb{Z}[\rho]$.
- Rational isolating interval for $\rho$: $[1.80193773580483825247\ldots,1.80193773580483825248\ldots]$ (90 decimal digits, certified by $g(\rho)=0$, $g(x)=x^3-x^2-2x+1$, $g(\mathrm{lo})<0<g(\mathrm{hi})$, $g'>0$ there). All exact comparisons in `script.py` use exact `Fraction` interval arithmetic; the 80-digit Decimal values are display only.

### Theorem 1 table — non-signaling fractional packing

| graph $G$ | $\lvert V\rvert$ | $\omega(G)$ | $\alpha_{\mathrm{ns}}(G)=\bar\chi_f(G)$ exact | decimal |
|---|---:|---:|---:|---:|
| $\overline{K_2},\overline{K_3},\overline{K_4}$ | 2,3,4 | 2,3,4 | 2, 3, 4 | 2, 3, 4 |
| $C_5$ | 5 | 2 | $5/2$ | 2.5 |
| $C_7$ | 7 | 2 | $7/2$ | 3.5 |
| $\overline{C_7}$ | 7 | 3 | $7/3$ | 2.333333333333 |
| $C_5^{\boxtimes2}$ | 25 | 4 | $25/4$ | 6.25 |
| $C_7^{\boxtimes2}$ | 49 | 4 | $49/4$ | 12.25 |
| $C_7\boxtimes\overline{C_7}$ | 49 | 6 | $49/6$ | 8.166666666667 |

`script.py` enumerates all maximal cliques of these six graphs by Bron–Kerbosch with pivoting. For each graph it certifies: all maximal cliques have size $\omega(G)$; each vertex lies in the same number $r$ of maximal cliques; $(\#\text{cliques})\omega=|V|r$; uniform primal weight $1/\omega$ is feasible with objective $|V|/\omega$; uniform maximal-clique dual weight $1/r$ covers every vertex exactly once with the same objective. Exact primal=dual residual is `0`. This is a self-contained rational certificate that $\bar\chi_f(G)=|V|/\omega(G)$.

Exact gate outcome for `candidate/` (non-signaling fractional-packing functional):

- Gate 1: **PASS**. $K_m$ values $m$; $C_5^2=(5/2)^2=25/4$; $C_7^2=(7/2)^2=49/4$; $C_7\boxtimes\overline{C_7}=(7/2)(7/3)=49/6$ — all equalities.
- Gate 2: **PASS**, $5/2=2.5\ge\sqrt5$.
- Gate 3: **FAIL** at `gate3.C7_below_vartheta`: $7/2=3.5>\vartheta(C_7)=3.317667\ldots$.
- Complement duality: **PASS**, $(7/2)(7/3)=49/6\ge7$.

Numerical residuals (display only): $7/2-\vartheta(C_7)=0.182332792606$; $7/3-\vartheta(\overline{C_7})=0.223417069159$; $5/2-\sqrt5=0.2639320225$. Relative $C_7$-power slack $1-(\vartheta(C_7)/(7/2))^d$ equals $0.101476269468$ at $d=2$, $0.148284938328$ at $d=3$, and $0.312372193536$ at $d=7$; it tends to $1$ exponentially because $\vartheta(C_7)/(7/2)=0.947904916\ldots<1$.

Exact all-$d$ identity: $\alpha_{\mathrm{ns}}(C_7^{\boxtimes d})=(7/2)^d$ for every $d\ge1$.

### Theorem 2 table — entanglement-assisted ceiling

Lower bounds are explicit classical independent-set witnesses verified in `script.py` (no reliance on an external table): $C_5$: size 2; $C_7$: $\{0,2,4\}$ size 3; $\overline{C_7}$: $\{0,1\}$ size 2; $C_5^2$: $\{(i,2i\bmod5)\}$ size 5; $C_7^2$: explicit 10-set
`[(6,6),(2,0),(4,1),(4,5),(1,2),(5,3),(2,5),(0,4),(3,3),(6,1)]`.
Upper bounds are the exact integer floors of $\vartheta$.

| graph $G$ | lower witness $\le\alpha^*(G)$ | $\lfloor\vartheta(G)\rfloor$ upper | exact/status |
|---|---:|---:|---|
| $C_5$ | 2 | 2 | $\alpha^*(C_5)=2$ |
| $C_7$ | 3 | 3 | $\alpha^*(C_7)=3$ |
| $\overline{C_7}$ | 2 | 2 | $\alpha^*(\overline{C_7})=2$ |
| $C_5^{\boxtimes2}$ | 5 | 5 | $\alpha^*(C_5^2)=5$ |
| $C_7^{\boxtimes2}$ | 10 | 11 | $10\le\alpha^*(C_7^2)\le11$ (open bracket) |

With supermultiplicativity $\alpha^*(G\boxtimes H)\ge\alpha^*(G)\alpha^*(H)$ (tensor two EA codes on the shared entangled state), the Fekete limit exists and satisfies $\Theta(G)\le\Theta^*(G)\le\vartheta(G)$:

- $C_5$: $\alpha^*(C_5^{\boxtimes2})=5$ gives $\Theta^*(C_5)\ge\sqrt5=\vartheta(C_5)$, so $\Theta^*(C_5)=\sqrt5$ **exact**.
- $C_7$: $\Theta^*(C_7)\in[\sqrt{10},\vartheta(C_7)]$, or $[\sqrt{11},\vartheta(C_7)]$ if the open one-shot value $\alpha^*(C_7^{\boxtimes2})$ is 11.
- $\overline{C_7}$: $\Theta^*(\overline{C_7})\in[2,\vartheta(\overline{C_7})]$.

Gate-3 no-go: Species 2 requires $\phi(\overline{C_7})>\vartheta(\overline{C_7})$ (strictly). Any functional with $\phi(G)\le\vartheta(G)$ pointwise has $\phi(\overline{C_7})\le\vartheta(\overline{C_7})$, so the required strict margin is `0`: impossible. The same applies to Schrijver $\vartheta^-$ and Szegedy $\vartheta^+$, which equal $\vartheta$ on $C_5,C_7,\overline{C_7},C_7^{\boxtimes2}$ in the record (Bucket 10).

### Theorem 3 table — global-in-$d$ floor contraction

Exact floors of $\vartheta(C_7)^d$ certified in $\mathbb{Z}[\rho]$ with rational intervals:

| $d$ | $\lfloor\vartheta(C_7)^d\rfloor$ | $r_d=\lfloor\vartheta^d\rfloor^{1/d}$ (numerical) | $\vartheta-r_d$ |
|---:|---:|---:|---:|
| 1 | 3 | 3.000000000000 | 0.317667207394 |
| 2 | 11 | 3.316624790355 | 0.001042417039 |
| 3 | 36 | 3.301927248895 | 0.015739958499 |
| 4 | 121 | 3.316624790355 | 0.001042417039 |
| 5 | 401 | 3.316109589603 | 0.001557617791 |
| 6 | 1333 | 3.317454880556 | 0.000212326838 |
| 7 | 4424 | 3.317651249520 | 0.000015957874 |
| 8 | 14677 | 3.317643080150 | 0.000024127244 |

Proof of the rate statement: let $n_d=\lfloor\vartheta^d\rfloor$ and $r_d=n_d^{1/d}$. Then $n_d\le\vartheta^d<n_d+1$, so $r_d\le\vartheta$ and
$\vartheta-r_d=(\vartheta^d-n_d)/(\sum_{k=0}^{d-1}\vartheta^{d-1-k}r_d^k)\le(\vartheta^d-n_d)/(d\,r_d^{d-1})<1/(d\,r_d^{d-1})\to0$.
The script checks this bound against every row and the first four exact floors.

$C_5$ positive control: for even $d$ the floor is exactly $5^{d/2}$, so $r_d=\sqrt5=\vartheta(C_5)=\Theta(C_5)$ at every even $d$; for odd $d$ the deficit is $\sqrt5-\lfloor5^{d/2}\sqrt5\rfloor^{1/d}\to0$ (table in `output.json`). The difference at $C_7$ is only that cubic irrationality prevents any power from being an integer; the loss is still $O(1)$ in the exponent, not exponential.

## What is proved, what is exact arithmetic, what is numerical

- **Proved (written proof, standard external theorems invoked):**
  - Theorem 1 collapse: the equality of NS-assisted zero-error capacity with the fractional packing number is the main theorem of Cubitt–Leung–Matthews–Winter, [arXiv:1003.3195](https://arxiv.org/abs/1003.3195) (IEEE TIT 57(8):5509–5523, 2011); for a classical graph the channel hypergraph edges are cliques, and LP duality makes fractional packing equal fractional clique cover. Multiplicativity under $\boxtimes$ and the vertex-transitive formula $|V|/\omega$ are proved in the README (product of covers / uniform primal-dual with regular maximal-clique incidence).
  - Theorem 2 ceiling: Beigi, "Entanglement-assisted zero-error capacity is upper-bounded by the Lovász $\vartheta$ function", PRA 82, 010303 (2010); Cubitt–Mančinska–Roberson–Severini–Stahlke–Winter, [arXiv:1310.7120](https://arxiv.org/abs/1310.7120) (IEEE TIT 60(11):7330–7344, 2014) prove $\beta(G)=\lfloor\vartheta(G)\rfloor$ bounds $\alpha^*$ and $\alpha^*(G)\le\vartheta^-(G)\le\vartheta(G)$. Multiplicativity of $\vartheta$ under strong product is standard. Supermultiplicativity of $\alpha^*$ is tensor composition.
  - Theorem 3 rate squeeze: elementary inequality $x^d-y^d\ge d\,y^{d-1}(x-y)$ plus $\lfloor\cdot\rfloor$.
- **Computer-assisted (exact arithmetic):** all rational-interval certificates for $\rho$, exact floors of $\vartheta(C_7)^d$ for $d\le16$, exact equality $\vartheta(C_7)\vartheta(\overline{C_7})=7$, all maximal-clique primal/dual certificates for the six gate graphs, explicit independent-set witnesses, and every gate boolean. Verdicts never depend on floating point.
- **Numerical (display only):** 80-digit Decimal evaluations of $\vartheta$, float $d$-th roots $r_d$, and the displayed residuals.

## What was killed

- **`candidate/` — non-signaling fractional-packing functional (`POD1E-W3-NS-FRAC-PACK`).** Gate FAILED (`gate3.C7_below_vartheta`), exit code 2 from `verify_candidate.py`; all other checks passed. This is the exact NS collapse to Bucket 1. Retained as a kill.
- **`candidate_ea_floor/` — integer floor of Lovász theta / Beigi bound (`POD1E-W3-EA-FLOOR-KILL`).** Gate FAILED under final gate v5 on `gate0.known_lower_bound.C7` ($3<3.258840066218353$), `gate1.submultiplicative.C5_sq` ($5>2^2$), `gate1.submultiplicative.C7_sq` ($11>3^2$), `gate1.submultiplicative.C7_x_Cbar7` ($7>6$), `gate2.C5` ($2<\sqrt5$), `gate3.Cbar7_above_vartheta` ($2<2.109916$), and `complement_duality` ($6<7$). This explicitly shows why the one-shot EA integer bound is not a multiplicative functional. Retained as a kill.

## Closed-bucket audit (Buckets 1–28)

Closest buckets: **1** (Theorem 1 lands exactly on fractional clique cover), **2, 3** (Theorem 2 is the entanglement-assisted / Lovász–Schrijver–Szegedy Hilbert-space ceiling), **7** (classical channel / entropy reductions give the same fractional clique-cover value), **10** (non-self-dual matrix cone optima equal $\vartheta$; DSW operator-system $\tilde\vartheta=\vartheta$), **28** (UPB separability / entanglement-assisted catalytic bounds do not beat $\vartheta$).

Prior-art closure recalled, **not re-proposed**:

- Buckets 2/3/10/28 already close fractional Haemers $\mathcal{H}_f^{\mathbb F}(C_7)=7/2$, Lovász/Schrijver/Szegedy $\vartheta=\vartheta'=\vartheta^+=3.317667$, DNN/PPT cones $=\vartheta$, operator-system entanglement-assisted $\tilde\vartheta=\vartheta$, and UPB bound entanglement already on $C_5^2$.
- Prior gen24 record: single-party non-tracial $\mathrm{NPA}_k^{\mathrm{nontr}}(G)\equiv\vartheta(G)$; two-player synchronous/tracial $\mathrm{NPA}$ states are automatically tracial and collapse to $\alpha$ on $C_5$ ($2<\sqrt5$, Gate 1 fail). Prior gen22/cycle: CPSD and tracial projection packings collapse to $\alpha$ on odd cycles. These are not proposed as new candidates here.
- The 2026 entanglement-assisted spectrum constructions ($\vartheta_\alpha$ of Mghirbi–Douglas; $O_p$ of Yinan Li) are in the EA spectrum and dominate $\vartheta$ pointwise; they are not classical Vrana points.

**Which closed assumption is broken?** None is claimed broken. The audit proves that the natural global-in-$d$ quantum/non-signaling operations either reduce to Bucket 1 or are pointwise ceilinged by $\vartheta$ and therefore cannot satisfy the asymmetric Gate-3 requirement on $\overline{C_7}$. The only candidate-shaped outputs are documented kills. The November 2026 VP≠VNP tensor-spectrum "flat vs contracting" material was noted only as context and is not used: this report makes no claim about that dichotomy or about a classical graph-spectral analogue.

## Files

- `script.py` — exact-arithmetic no-go audit; writes `output.json`, prints deterministic summary.
- `output.json` — exact captured output JSON (all rational certificates and tables).
- `script_stdout.txt` — captured stdout summary of `script.py` (stderr empty).
- `submission.json` — machine-readable submission.
- `candidate/{manifest.json,evaluate.py,output.json,gate_result.json}` — NS fractional-packing candidate kill (shared gate: PASSED=false, only `gate3.C7_below_vartheta` failed).
- `candidate_ea_floor/{manifest.json,evaluate.py,output.json,gate_result.json}` — EA integer-floor kill (shared gate v5: PASSED=false, seven failed checks).
- Both evaluators were re-run after the final gate v5 schema extension (`P3,C4,P6,C9,Pet` added); the recorded `gate_result.json` files are gate version `2026-12-20-v5`.

## Reproduction

From the agent directory:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

From the campaign root (`research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/`):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  checks/verify_candidate.py \
  --manifest runs/round1/pod1_transplant/subteams/quantum_information/agents/p1e-w3/candidate/manifest.json \
  --json-out runs/round1/pod1_transplant/subteams/quantum_information/agents/p1e-w3/candidate/gate_result.json
```

Expected exit code is `2` (gate failure retained as kill); the JSON has `"passed": false` and `failed_checks: ["gate3.C7_below_vartheta"]`.

## Falsifiers

- **Theorem 1:** a finite graph with $\alpha_{\mathrm{ns}}(G)\ne\bar\chi_f(G)$, or a failure of strong-product multiplicativity of the fractional packing number, or a shared-gate run in which the NS candidate passes Gate 3 on $C_7$.
- **Theorem 2:** a graph with $\alpha^*(G)>\lfloor\vartheta(G)\rfloor$, or a valid entanglement-assisted/tracial/operator-system upper-bound functional $\phi$ with $\phi(G)\le\vartheta(G)$ that violates $\phi(C_7)<\vartheta(C_7)$ while satisfying $\phi(\overline{C_7})>\vartheta(\overline{C_7})$, or an explicit $\alpha^*(C_7^{\boxtimes2})=11$ witness would still leave Theorem 2's ceiling intact (it only increases the lower bound on $\Theta^*$).
- **Theorem 3:** a $d\ge1$ with $\lfloor\vartheta(C_7)^d\rfloor^{1/d}\ge\vartheta(C_7)$, or a uniform $\varepsilon>0$ with $\lfloor\vartheta(C_7)^d\rfloor^{1/d}\le\vartheta(C_7)-\varepsilon$ for all $d$.
