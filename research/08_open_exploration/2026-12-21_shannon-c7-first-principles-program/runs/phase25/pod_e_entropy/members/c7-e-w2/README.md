# c7-e-w2 — Phase 25: slicing/entropy-chain decompositions of R_J/R2/R_phi

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-144`) |
| Target | test slices `p_a∈P_{n−1}` and slicing/entropy-chain decompositions; test `R_J(p)≥Σw_a R_J(p_a)` induction/amortized surplus at known points |
| Status | **slice-face test fails at H/p2/S62/S65/p***; entropy-chain identity holds to 6.7e−16; candidate induction `R_J(p)≥Σw_a R_J(p_a)` holds at all 10 tested points with positive surplus, but non-face slices block naive face induction; no proof, no counterexample |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_slicing_decomp.py`, `outputs/01_slicing_decomp.json` |

---

## 0. Slice membership `p_a∈P_{n−1}` (u1)

Slices fixing the **first coordinate**: `w_a=Σ_z p(a,z)`, `p_a(z)=p(a,z)/w_a`.
Membership residual `max|W_{n−1}p_a−θ^{-(n−1)}1|`; face iff `<1e−7`.

| point | slices | face count | max residual | comment |
| :--- | ---: | ---: | ---: | :--- |
| p1² (n2) | 5 nonzero | **5/5 face** | 1.7e−16 | slices p1∈P1 |
| p1³ (n3) | 5 | **5/5 face** | 8.3e−17 | slices p1²∈P2 |
| p1⊗p2 (n3) | 5 | **5/5 face** | 3.9e−16 | slices p2∈P2 |
| uniform n2 | 7 | **7/7 face** | 5.6e−17 | uniform P1 |
| uniform n3 | 7 | **7/7 face** | 1.4e−17 | uniform P2 |
| **H n3** | 7 | **0/7 face** | `.05200517` | slices uniform on affine lines `2x2+3x3=−a` (size7); `Λ=0`, `E C=[1,…]`, `R_J=R2=R_phi≈0` |
| **p2 n2** | 7 | **0/7 face** | up to `.423` | slice supports3, nonuniform; e.g. a=0 slice residual `.3014166` |
| **S62 s=.6** | 7 | **0/7 face** | up to `.200` | slices evaluated at u1; nonface |
| **S65 s=.6** | 7 | **0/7 face** | up to `.167` | nonface |
| **p* s=.6** | 7 | **0/7 face** | up to `.237` | nonface |
| H×H n6 | slice = uniform-affine-line(V2) × H(V3) | line factor **not** in P2; P5 not tested | — | analytic product slice (see §2) |

Thus **slices of global minimizers are NOT generally face points** (H, p2,
S62,S65,p*); only products of p1 / uniform give face slices. The tight point
H has 7 non-face line-uniform slices whose `R_J` is exactly 0, so a naive
induction `R_J(p)≥ΣwR_J(p_a)` loses all first-level cost into the surplus.

## 1. Entropy-chain identity and candidate induction

Entropy identity verified at all 10 points:
`H(p)−n lnθ = H(w)−lnθ + Σ_a w_a[H(p_a)−(n−1)lnθ]`, residual ≤**6.66e−16**.

Candidate weighted-slice inequality `R_J(p) ≥ Σ_a w_a R_J(p_a)` was tested
(with same formula for R2,R_phi); **it holds at all 10 points** (`no fail`):

| point | base `R_J` | weighted slice `R_J` | surplus `R_J` |
| :--- | ---: | ---: | ---: |
| p1² | .410000 | .205000 | +.205000 |
| p1³ | .615000 | .410000 | +.205000 |
| p1⊗p2 | .439696 | .234697 | +.205000 |
| **H n3** | .081251 | **0.0** | **+.081251** |
| uniform n2 | 1.407199 | .703599 | +.703599 |
| uniform n3 | 2.110798 | 1.407199 | +.703599 |
| p2 | .234697 | .110084 | +.124613 |
| S62 (u1 eval) | .173802 | .105855 | +.067947 |
| S65 (u1 eval) | .193706 | .113166 | +.080540 |
| p* (u1 eval) | .225176 | .156180 | +.068997 |

- Induction holds for R_J/R2/R_phi on all tested points (`no fail`); the
  R_J surplus table is above; minimum observed R_J surplus `+.067947` at
  S62; H has surplus `.081251` because its slice values are 0.
- **Caveat:** S62/S65/p* base values here are evaluated at **u1** for the
  slice test (not their window s=.6 values .210745/.232442/.252734); their
  slices are nonface. Weighted-slice inequality is only empirically checked,
  not proved; face induction fails because slices are not in `P_{n−1}`.
- **H×H n6 analytic:** slice = `(line-uniform P2-not-face) × H`; `R_J` of
  line slice =0; hence `R_J(H×H)=.16250242`, weighted slice `=0+.08125121`,
  surplus `.08125121`; induction holds equality of surplus. `H×H` slice not
  in P5 (line factor nonface).

## 2. Amortized interpretation / obstruction

Define observed amortized surplus `Φ(p)=R_J(p)−Σw_a R_J(p_a)`. It is
positive at all points (`≥.067947` sampled) and exactly pays the first-level
cost at H; but a proof by induction needs a **valid lower bound on
`R_J(p_a)` for non-face slices**. At H/p2/S62/S65/p* slices are non-face,
with H slices having `R_J=0`; so no face induction follows without an
additional potential/boundary-slack correction controlling non-face slices.
No counterexample to the induction inequality itself was found; no uniform
proof or exact amortized potential was obtained.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase25/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_slicing_decomp.py
```

| file | content |
| :--- | :--- |
| `scripts/01_slicing_decomp.py` → `outputs/01_slicing_decomp.json` | first-coordinate slices, P_{n−1} membership residuals, R_J/R2/R_phi/H/Λ for slices, entropy-chain residual, induction/surplus table, H/H×H details |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- **Slice-face test:** H/p2/S62/S65/p* have **0 face slices** (H line-uniform
  slices residual `.052005`, p2 max `.423`); p1 products and uniform have all
  face slices. Naive face induction fails at exactly the tight points.
- **Entropy identity:** residual ≤6.66e−16 all tested.
- **Candidate induction holds empirically:** `R_J(p)≥Σw_a R_J(p_a)` all 10
  points, with positive surplus (min S62 `.067947`, H `.081251`, p2
  `.124613`); same for R2/R_phi. H×H surplus `.081251`. No negative/fail,
  but no proof; non-face slices are the obstruction. No unconditional Theta
  claim; EOH out of scope; corridor unchanged.
