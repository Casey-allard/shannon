# c7-v-w1 — Exact calibration / verifier harness for Pod V

Self-contained, stdlib-only exact-arithmetic package for Pod V audits of
candidate upper/lower bounds on $\Theta(C_7)$.  No installs, no git, no
bytecode: every command below runs with the pinned interpreter:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
```

Directory (all writes confined here):
`<campaign_root>/runs/phase0/pod_v_verify/c7-v-w1/`

Reproduce everything (build certificates → selftest → SHA-256 manifest → check):

```bash
bash scripts/run_all.sh
# or individually:
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/build_certificates.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/selftest.py --json-out outputs/selftest.json
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/hash_manifest.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/check_hashes.py
```

Selftest status: **ALL_EXACT_SELFTESTS_PASSED** (captured in
`outputs/selftest.txt` / `outputs/selftest.json`; hashes in
`outputs/hashes.json`).

---

## 1. Certified exact facts

| Object | Exact statement | How certified here |
| :--- | :--- | :--- |
| $C_5$ | $\alpha=2$, $\vartheta(C_5)=\sqrt5$ | exact branch-and-bound with independent-set witness; primal $X$, dual $Y$ and orthonormal Gram all in $\mathbb{Q}(\sqrt5)$, exact PSD, trace/edge constraints |
| $C_7$ | $\alpha=3$, $\vartheta(C_7)=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}=\frac{7y}{2+y}=3.31766720739409539273320829807\ldots$ | minimal polynomial of $y=2\cos(\pi/7)$: $y^3-y^2-2y+1=0$ (from Chebyshev $P_7(y)+2=0$, factorisation verified exactly); $t=\vartheta(C_7)$ satisfies $t^3+7t^2-49t+49=0$; Sturm root count = 1 in $(3,4)$; 256-bit rational bisection bracket; exact SDP primal/dual/orthonormal certificates in $\mathbb{Q}(y)$ |
| $G_{27}$ | repo convention: 27-line intersection graph $=\mathrm{SRG}(27,10,1,5)$; $\alpha=6$, $\omega=3$, $\vartheta(G_{27})=9$, $\Theta(G_{27})\in[6,7]$ | exact B&B witness size 6; spectrum identity $(A-10I)(A-I)(A+5I)=0$ with trace data gives multiplicities $1,20,6$; exact rational primal/dual/orthonormal certificates for $\vartheta=9$; exact $\operatorname{rank}_{\mathbb Q}(I-A)=7$ (also nullity 20) gives Haemers bound $\Theta\le 7$ |
| Schläfli $=\overline{G_{27}}$ | $\mathrm{SRG}(27,16,10,8)$; $\alpha=3$, $\omega=6$, $\vartheta=3$ | exact B&B witness size 3; spectrum multiplicities $1,6,20$; exact rational certificates; $\alpha=\vartheta=3\Rightarrow\Theta=3$ |
| $C_5^{\boxtimes2}$ | $\alpha=5$, $\vartheta=5$ | exact B&B + independent 5-code $\{(t,2t\bmod 5)\}$ (the diagonal $\{(t,t)\}$ is **not** independent); exact Kronecker-product Gram tensor for $\vartheta\le (\sqrt5)^2=5$; $\alpha=5\Rightarrow\vartheta=5$. Hence $\Theta(C_5)=\sqrt5$ exactly |
| $C_5^{\boxtimes4}$ | keyed-flat nonlinear code of size 25, zero conflicts | coordinate-difference exact check (repo `calibration_suite.py` code), rate $25^{1/4}=\sqrt5$ |
| $C_7^{\boxtimes2}$ | $\alpha=10$; $\vartheta(C_7^{\boxtimes2})=\vartheta(C_7)^2$ | exact B&B with witness of size 10; exact Kronecker-product Gram tensor bound $\vartheta(C_7)^2$ in $\mathbb{Q}(y)$ |
| W32.3 window | $\Theta(C_7)\Theta(\overline{C_7})\ge 7$ gives window $\Phi(\overline{C_7})\in(\vartheta(\overline{C_7}),\sqrt5]$ for a multiplicative upper bound with $\Phi(C_7)<\vartheta(C_7)$ | exact $\vartheta(\overline{C_7})=(2+y)/y=\frac{7}{\vartheta(C_7)}=2.10991626417474238\ldots$; rational brackets certify strict order $< \sqrt5$; W32.3 consequence is prior-recorded, used only as a screen |

### Exact brackets (256-bit, 50 significant digits shown outward)

* $\sqrt5 \in [2.23606797749978969640917366873127623544\ldots,\; \ldots]$ (width $\le 2^{-256}$).
* $y=2\cos(\pi/7)\in(1,2)$ unique root of $y^3-y^2-2y+1$.
* $\vartheta(C_7)=\frac{7y}{2+y}= -1+6y-2y^2$ in $\mathbb{Q}(y)$; bracket
  $[3.31766720739409539273320829807238137146\ldots,\; \ldots]$ with width $\le 2^{-256}$ (float width $\approx 8.6\times10^{-78}$). Full numerator/denominator strings are in `outputs/selftest.json` and `certificates/theta_certificates.json`.
* $\vartheta(\overline{C_7})=(2+y)/y = 2.10991626417474238284438974201282096213\ldots$;
  strictly below $\sqrt5$ by rational brackets.
* Corridor: imported lower $3.2588407547461085$ (prior C23 d=700 audit) $<$ certified upper bracket; gap $\ge 0.05882645264798689$.

### Clarification of the assignment's G27 wording

`scripts/calibration_suite.py` defines **G27** as the 27-line intersection
graph $\mathrm{SRG}(27,10,1,5)$.  For this graph:

* $\alpha(G_{27})=6$, $\omega(G_{27})=3$, $\vartheta(G_{27})=9$ (exact rational SDP),
* $\operatorname{rank}_{\mathbb Q}(I-A_{G27})=7$ → Haemers/minrank bound $\Theta(G_{27})\le 7<9=\vartheta(G_{27})$,
* hence $6\le\Theta(G_{27})\le7$.

So the brief's "G27 theta=9/alpha=6" is correct for G27; there is **no**
$\alpha=3$ on G27.  The value $\alpha=3$ belongs to the **complement**
Schläfli graph $\mathrm{SRG}(27,16,10,8)$, where $\alpha=\vartheta=3$ and
$\Theta=3$.  The rational value $6$ is not $\vartheta(G_{27})$; the exact
rational theorem here is $\vartheta(G_{27})=9$.

### Honest scope / non-claims

* Nothing here decides whether $\Theta(C_7)<\vartheta(C_7)$ or equality; both remain open.
* The $\Theta(C_7)$ lower corridor $3.2588407547461085$ is **imported** from prior audits and used only as a necessary condition in screens; it is not re-derived.
* $\vartheta(G\boxtimes H)=\vartheta(G)\vartheta(H)$ is a known theorem not re-proved in general; for the sanity cases $C_5^2$ and $C_7^2$ the upper bound is certified directly by an exact Kronecker-product Gram orthonormal representation, and the matching $C_5^2$ lower bound comes from $\alpha(C_5^2)=5$.
* A `SCREEN_PASS_NO_VIOLATION_FOUND` is only the absence of a violated recorded necessary condition on the tested graphs; it is not a proof that a candidate satisfies a law on all graphs.
* Homomorphism monotonicity is **not** a law of $\vartheta$: explicit counterexamples are $C_7\to C_5$ (increasing fails: $3.3177>2.2361$) and $K_2\to C_5$ (decreasing fails: $1<2.2361$).  `lawcheck` offers it as a configurable optional law; the monotone law satisfied by $\vartheta$-like upper bounds is edge-monotonicity (decreasing as edges are added on a fixed vertex set).

---

## 2. Harness API

Import from another Pod V worker directory:

```python
import sys
CALIB = "<campaign_root>/runs/phase0/pod_v_verify/c7-v-w1"
if CALIB not in sys.path:
    sys.path.insert(0, CALIB)

from shannon_calib.graphs import library, Graph, cycle, complete, build_g27, homomorphism_examples
from shannon_calib.exact_search import max_independent_set, max_clique, alpha, omega
from shannon_calib.interval import Interval
from shannon_calib.fields import QRoot5, QSeven
from shannon_calib.lawcheck import LawChecker, KnownTheta, audit_claim
from shannon_calib.certificates import verify_theta_certificate, verify_all_certificates
```

### `shannon_calib.graphs`

* `Graph(adj_bitmasks, name=None)` — immutable simple graph, validated symmetric/loop-free. Methods: `complement()`, `relabel(perm)`, `induced(subset)`, `strong_product(H)`, `strong_power(k)`, `tensor_product(H)`, `or_product(H)`, `verify_independent(vertices)`, `verify_homomorphism_to(H, mapping)`, `edges()`, `neighbors(i)`, `has_edge(i,j)`, `to_json()`.
* `library()` → dict with `K1,K2,K3,K4,C4,C5,C6,C7,C7bar,G27,Schlafli`.
* `build_g27()` → exact 27-line SRG(27,10,1,5) (verified at construction). `schlafli()` → complement. `cycle(n)`, `complete(n)`.
* `homomorphism_examples()` → verified strict homomorphisms (C7→C5, C5→K3, K2→C5, K2→K3, C6→K3, C4→K2). `find_homomorphism(G,H)` → backtracking search for small graphs.

### `shannon_calib.exact_search`

* `max_independent_set(G, target=None)` → `{"alpha": int, "witness": [vertices], "nodes": int}` with witness re-verified by `G.verify_independent`.
* `max_clique(G)`, `alpha(G)`, `omega(G)` — exact bitmask branch-and-bound with greedy-colouring bound.  E.g. $\alpha(C_7^2)=10$ witness `[2,11,15,20,24,28,33,37,46,48]`; $\alpha(C_5^2)=5$ witness `[1,8,10,17,24]`; $\alpha(G_{27})=6$ witness `[0,6,18,21,24,25]`; $\alpha(\text{Schläfli})=3$.

### `shannon_calib.interval` / `shannon_calib.fields` / `shannon_calib.polynomial`

* `Interval(lo, hi)` with Fraction endpoints, exact outward-rounded `+ - * / **`, `le/lt/ge/gt/eq` returning `True/False/None` (None = interval overlap / inconclusive), `sqrt(bits)`, `contains`, `from_float` (one-ulp outward).
* `QRoot5(a,b)` = $a+b\sqrt5$, `QSeven(a,b,c)` = $a+by+cy^2$ with $y=2\cos(\pi/7)$: exact ring arithmetic, exact sign/order, rational `interval_enclosure(bits)`; immutable and JSON helpers; support mixed Fraction arithmetic and `float()`.
* `is_psd_ordered(M, field_zero=None)` → exact diagonal-pivoting PSD test over Q / QRoot5 / QSeven; returns `{"psd", "pivots", "rank", ...}`.
* Polynomials low-to-high: `poly_high([...])`, `poly_eval`, `sturm_sequence`, `root_count(p,a,b)`, `bisect_isolated_root(p,lo,hi,bits)` (Sturm-verified unique root + rational bracket), `theta_c7_derivation()`.

### `shannon_calib.certificates`

* `build_all_certificates()` → dict `C5,C7,G27,Schlafli`; saved in `certificates/theta_certificates.json` (JSON round-trippable).
* `verify_theta_certificate(cert)` → re-verifies from serialized data: symmetry, trace 1, zero on edges, exact PSD of $X$; dual form $Y=tI+\text{edge-supported}-J$ with exact PSD; orthonormal Gram unit-diagonal, orthogonal on non-edges, PSD, handle bound $=\max_j \frac{\alpha^\top G\alpha}{(\sum_i\alpha_iG_{ij})^2}=t$; primal objective $=\langle J,X\rangle=t$. Returns all exact booleans, PSD ranks, `ok`, `verdict`.
* `verify_all_certificates(certs)`.
* `verify_tensor_product_theta_certificate(cert, expected_value)` → exact Kronecker Gram PSD check + handle bound for $G\boxtimes G$; used for $C_5^2$ (rank 9) and $C_7^2$ (rank 25).

Certificate values: $C_5:\sqrt5=0+1\sqrt5$; $C_7:-1+6y-2y^2$; $G_{27}:9$; Schläfli: $3$.  PSD ranks (primal/dual/Gram): C5 3/2/3, C7 3/4/5, G27 7/20/21, Schläfli 21/6/7.

### `shannon_calib.constants`

* `sqrt5_fact(bits)`, `theta_c7_facts(bits)` (derivation, y/t brackets, $\vartheta(\overline{C_7})$, W32.3 window, corridor), `g27_spectrum_facts()`, `schlafli_facts()`, `core_graph_facts()`, `product_facts()`, `rank_q(M)`.
* Imported constants: `THETA_C7_LOWER_IMPORTED = 3.2588407547461085`, `THETA_C7_LOWER_LEAN_IMPORTED = 3.258840066218353`.

### `shannon_calib.lawcheck`

Candidate functional contract: `F(G: Graph) -> Fraction | int | Interval | float | QRoot5 | QSeven`.
Exact values (`Fraction/int/Interval/QRoot5/QSeven`) give exact verdicts; `float` is wrapped as a one-ulp interval and marked `approximate_float` (domain relabel checks become `INCONCLUSIVE`).

```python
ck = LawChecker(F, name="phi",
                normalization="above_alpha",   # or "below_alpha" / "equal_alpha"
                monotonicity="increasing",     # or "decreasing" (only used if you request hom check)
                product="submultiplicative")   # or "supermultiplicative" / "multiplicative"

ck.check_domain(graphs=None, relabel_trials=3, seed=20261221, relabel_invariant=True)
ck.check_normalization(graphs=None, direction=None)
ck.check_homomorphism_monotonicity(pairs=None, direction=None)
ck.check_edge_monotonicity(pairs=None, direction="decreasing")
ck.check_product_law(pairs=None, relation=None)   # G x H strong product
ck.screen_upper_candidate(lower_corridor=THETA_C7_LOWER_IMPORTED)
```

Each returns `{"law", "status": "PASS"|"FAIL"|"INCONCLUSIVE", "checks":[...]}`; every check records graph/pair, values (`describe_value`), relation and exact/interval outcome.  `check_domain` also reports `provenance` and `all_values_exact`.

`KnownTheta()` is a calibration-grade $\vartheta$ functional with exact values on the library and registered products (`C5^2=5`, `C7^2=theta(C7)^2`, `C5 x K2=sqrt5`, `C7 x K2=theta(C7)`, `C5 x K3=sqrt5`, complete graphs = 1, edgeless = n, relabelled copies recognised structurally).  It exists to exercise the law checker; the four core values are independently certified in `certificates/`.

`screen_upper_candidate()` returns `status`, `violations`, `warnings`, `notes`, `values`, `beats_vartheta_C7`, `W32_3_window_flag`, and exact θ brackets.  Checks: $F(C_5)\ge\sqrt5$; $F(C_7)\ge$ imported lower corridor; $F(G_{27})\ge6$; $F(C_7)F(\overline{C_7})\ge7$; if $F(C_7)<\vartheta(C_7)$ then $F(\overline{C_7})\in(\vartheta(\overline{C_7}),\sqrt5]$; warnings for $F(C_5)>\sqrt5$ (not tight) or $F(G_{27})>9$ (weaker than $\vartheta$).

### Finite-level-vs-all-n overclaim detector: `audit_claim(claim)`

Claim dict fields: `claim_id`, `graph` (Graph or library name), `kind` (`"upper"|"lower"|"equality"`), `level` (`"finite"|"all_n"`), `n` (finite level), `value`, `witness` (`{"vertices":[...]}` for finite lower; verified in $G^{\boxtimes n}$), `functional` (`{"name","value","laws":{"domain","normalization","submultiplicativity"}}` for all-n upper), `claims_limit` (default true for upper/equality, false for lower), `finite_data_only`, `argument`.

Returns `{"verdict", "overclaim", "valid_as_stated", "reasons", ...}` with verdicts:

* `VALID_FINITE_LOWER_BOUND` — verified independent set in $G^{\boxtimes n}$ gives $\Theta(G)\ge |S|^{1/n}$ (exact rational bracket in `certified_lower_bound_on_Theta`).
* `OVERCLAIM_FINITE_LEVEL_USED_AS_ALL_N_BOUND` — finite upper bound, or finite data claimed as equality/limit.
* `VALID_ALL_N_UPPER_BOUND_IF_FUNCTIONAL_CERTIFIED` — supplied functional laws domain + normalization $F\ge\alpha$ + strong-product submultiplicativity all `PASS`.
* `LAW_FAILURE`, `INCOMPLETE_EVIDENCE`, `UNPROVED_ALL_N_CLAIM`, `OVERCLAIM_FINITE_DATA_CLAIMED_AS_ALL_N`.

Example:
```python
audit_claim({"kind": "upper", "level": "finite", "n": 2, "graph": "C7"})
# verdict OVERCLAIM_FINITE_LEVEL_USED_AS_ALL_N_BOUND, overclaim True
audit_claim({"kind": "lower", "level": "finite", "n": 2, "graph": "C7",
             "witness": {"vertices": [2,11,15,20,24,28,33,37,46,48]}})
# verdict VALID_FINITE_LOWER_BOUND, rate 10^(1/2)=3.1622776601683795...
```

Rule of thumb: a finite $\alpha(C_7^{\boxtimes d})$ value is only a lower-bound datum
($\ge \alpha(C_7^{\boxtimes d})^{1/d}$); the only accepted route to an all-$n$ upper
bound is a certified normalized submultiplicative functional (or equivalent
all-$n$ theorem).

---

## 3. Files created

```
c7-v-w1/
├── README.md                     this file
├── submission.json               machine-readable summary + hashes
├── submission.md                 short report
├── certificates/
│   ├── theta_certificates.json   exact field-encoded SDP/orthonormal certificates
│   └── build_report.json         build + verification summary
├── shannon_calib/
│   ├── __init__.py
│   ├── interval.py               Interval, mixed exact numeric helpers
│   ├── polynomial.py             exact polys, Sturm, root brackets, Chebyshev derivation
│   ├── fields.py                 QRoot5, QSeven, exact ordered-field PSD test
│   ├── graphs.py                 Graph class, library, G27, homomorphisms
│   ├── exact_search.py           exact max clique / max independent set B&B
│   ├── certificates.py           theta certificates build + independent verifiers
│   ├── constants.py              exact constants, brackets, graph/product facts
│   └── lawcheck.py               LawChecker, KnownTheta, screen, audit_claim
├── scripts/
│   ├── build_certificates.py     build + verify + save JSON certificates
│   ├── selftest.py               full exact self-test (--json-out)
│   ├── hash_manifest.py          write outputs/hashes.json
│   ├── check_hashes.py           verify hashes + no pycache/pyc
│   └── run_all.sh                one-command reproduction
└── outputs/
    ├── build_certificates.txt    build script capture
    ├── selftest.txt              selftest capture (JSON)
    ├── selftest.json             machine-readable selftest report
    ├── hash_manifest_stdout.txt
    ├── hashes.json               SHA-256 of code/certs/outputs/docs
    └── check_hashes.txt          HASHES_AND_HYGIENE_OK
```

Selftest covers: algebraic derivations/brackets; all graph α/ω/spectrum facts; all
four θ certificates (reloaded from disk, rebuilt equality, JSON round-trip);
tensor-product θ checks; lawcheck tests on $\vartheta$ (passes domain, normalization,
product, edge-monotonicity, screen; fails both homomorphism directions with named
counterexamples), $\omega$ (homomorphism-increasing, product-multiplicative),
$\alpha$ (passes normalization but fails submultiplicativity at $C_5^2,C_7^2$),
bad W32-window and too-low candidates, non-relabel-invariant candidate caught,
float-only candidate flagged approximate; and nine overclaim-detector cases.
