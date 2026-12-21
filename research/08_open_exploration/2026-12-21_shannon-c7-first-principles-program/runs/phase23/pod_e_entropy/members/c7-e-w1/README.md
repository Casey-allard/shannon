# c7-e-w1 — Phase 23: exact `P2` evaluator, algebraic `p2`, and vertex scan for `R_J`/`B2`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 23 (`task-138`) |
| Target | Exact/high-precision `R_J,B2,R2` on `P2`; verify p2/p1²/uniform/S20; enumerate P2 LP vertices; seek below-p2/negative; exact algebraic p2 in `Q(u1)` and KKT membership |
| Status | **Exact p2 evaluated in `Q(u1)` to 70 digits: `W_{u1}^{⊗2}p2=θ^{-2}1` on all 49 states; `R_J=.2346965314568119`, `B2=.2261146694122318`, matching lead.** 1200 random P2 LP vertices: p2-orbit vertices reproduce the minimum; next distinct vertex `R_J=.2710527`/`B2=.2521384`; **no vertex below p2 and no negative**. No proof over all P2; no unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior reports: [README_phase22.md](README_phase22.md),
[README_phase20.md](README_phase20.md), [README_phase18.md](README_phase18.md).
Natural logs. At u1: `P2=ker R2∩Δ`, `W=θ^{-1}J+R`, `W^{⊗2}p=θ^{-2}1`;
`R_J=Σ_i−ln(E C_i)−target`, `B2=Σ_i[z_i+z_i²/2]−target` with
`z_i=1−EC_i`, `target=2Λln(1/u1)`; `R2=Σ_i E[−ln C_i]−target`;
`B2≤R_J≤R2`. `u=u1`, `u^3−2u²−u+1=0`, `θ=7/(1+2u)`.

---

## 0. Outcome in one screen

1. **Exact algebraic p2 verified.** p2 support21 weights from
   `exact_p2_weights.json` are elements of `Q(u)` (e.g.
   `p2[(0,0)]=p2[(0,5)]=−1/49+(10/49)u−(4/49)u²`; full list in that file).
   In `scripts/p2_exact_search.py`, exact field arithmetic gives
   `W_{u1}^{⊗2}p2=θ^{-2}1` **for all 49 states** (not only support), exactly;
   sum weights=1, weights≥0, m=θ^{-2}. Since `P2=Argmin_2(u1)`, p2 is a
   certified global minimizer at u1 and a P2 vertex (support21).
2. **Exact E C_i in Q(u) and 70-digit values:**
   ```
   E C_0 = (-77739/49) + (174760/49) u + (-62372/49) u²
   E C_1 = (2799/7) + (-6276/7) u + 320 u²
   ```
   Decimal evaluation at the root u1 (70-digit bisection of u³−2u²−u+1=0):
   `E C0=.7397222877822244`, `EC1=.8506666526062364`,
   `target=.22851885825988036`,
   **`R_J=.23469653145681188`**, **`B2=.22611466941223177`**.
   Lead values `.2346965315` / `.226114669` confirmed; difference only
   display rounding. `R2=.311468746` (verified separately).
3. **Known values verified:**

   | point | n,s | `E C` | `R_J` | `B2` | `R2` |
   |---|---|---:|---:|---:|---:|
   | **p2** | 2,u1 | [.739722288,.850666653] | **.2346965315** | **.2261146694** | .311468746 |
   | p1² | 2,u1 | [.709737283,.709737283] | .4099998068 | **.3890568830** | .52792605 |
   | uniform n2 | 2,u1 | [.362993941,.362993941] | 1.4071988216 | **1.0602493856** | 1.40719882 |
   | S20 | 2,s=.6 | [.803039,.880569] | .1933887094 | .1897704214 | .26209752 |

   (p1 B2 `.19452844`; uniform n2 B2=2×uniform n1 `.5301246928`; matches.)
4. **P2 LP vertex scan (random objective LP over the 24-dimensional face
   parameterization):** 1200 unique LP vertices (out of 1200 trials);
   support histogram `21:2, 22:2, 23:52, 24:167, 25:977`. The minimum is the
   p2 orbit (support21, 2 cyclic/shift representatives):
   `R_J=.234696531456815`, `B2=.226114669412235` — equal to p2 to `3e-15`.
   **Next distinct vertex:** support24, `R_J=.271052725`, `B2=.252138412`.
   **No vertex strictly below p2; zero negative R_J/B2.** Top20 sorted lists
   in `outputs/p2_exact_search.json`. This is sampled LP-vertex coverage, not
   exhaustive enumeration of all P2 vertices.
5. **No analytic/SOS/interval proof obtained.** p2 is a boundary vertex with
   zero coordinates; `B2` depends on the two mean collisions `EC_i(p)` (each
   rational in p over the face), and no convexity/majorization argument is
   known; full P2 SOS/interval B&B not completed. All direct optimization
   (Phase-18/22 multistart, 17 starts; Phase-23 vertex scan) stays at p2 for
   n=2 and above; no negative R_J/B2.

---

## 1. Exact computation details

Artifacts: `outputs/p2_exact_search.json`, `scripts/p2_exact_search.py`;
input `outputs/exact_p2_weights.json` (Phase 12).
- Field `Q(u)` arithmetic with `u³=2u²+u−1`; p2 weights triples
  `(a0,a1,a2)` from the 21-support KKT solve.
- For each `x∈support`, `K_xy=p_y u^a/m` (`m=θ^{-2}`); rows sum1 exactly.
  `EC0=Σ_x p_x Σ_{y0}(Σ_{y1}K)^2`;
  `EC1=Σ_x p_x Σ_{y0}(Σ_{y1}K²)/(Σ_{y1}K)`. Exact Q(u) results printed above;
  `E[a]=Σ p_xK_xy a` exact, target `=E[a]ln(1/u)`.
- High-precision root `u1` by 250-step Decimal bisection (70 digits); logs via
  Decimal `.ln()`. Values reproducible to 50 digits in JSON.
- `B2=z0+z1+(z0²+z1²)/2−target` at exact EC; `R_J=−ln EC0−ln EC1−target`.
- Membership all49 states exact: for every `x∈F7²`,
  `Σ_y u^{a(x,y)}p_y = θ^{-2}` in `Q(u)`; no off-support exception.

---

## 2. P2 LP vertices

`build_face(2)` parameterizes `p=p0+B y`, `p0=uniform`, `B` orthonormal basis
of `ker R2∩1⊥` (dim24). For each random Gaussian objective `c`, solve LP
`min c^Tp` s.t. `p=p0+B y≥0` via HiGHS; get a vertex of P2. 1200 independent
objectives →1200 unique vertices (rounded dedup 1e-9). Each evaluated with
fast exact evaluator (`fast_rj.py`; EC levels/target); `B2` computed from EC.

- Minimum R_J `.234696531456815` / B2 `.226114669412235`, support21 (p2 orbit);
  matches exact p2 to rounding.
- Next distinct vertex support24 `.271052725/.252138412`.
- Counts with `R_J<0.2346965315` or `B2<0.226114669`: only the p2-orbit
  numerical rounding (one row; value above exact p2 by `3e-15`); no genuine
  below-p2.
- No vertex with negative R_J/B2; support sizes 21–25 only in sample.
- Full top20 tables, support histogram, and summary in JSON.

---

## 3. Status / missing lemma

**Verified exactly / high precision:**
- p2 ∈P2 exact in Q(u), Wp=θ^{-2}1 all49 states, support21, vertex;
- E C0,EC1 exact Q(u) triples and 70-digit R_J/B2;
- p2,p1²,uniform,S20 R_J/B2 values;
- 1200 P2 LP vertices: p2 minimum, next `.27105`, no below-p2/negative.

**Still open:** proof that `R_J≥R_J(p2)=.2346965315` or `B2≥.226114669` for
all p∈P2; no SOS/interval certificate. If proved at p2, it is an n=2 face
statement only—not an all-n/window proof of positivity. Missing all-n lemma
remains uniform `R_J≥c n>0` (or R2/Rphi/Rfull); no unconditional Theta claim;
EOH out of scope.

---

## 4. Reproduction

From `runs/phase23/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-23 script:
- `p2_exact_search.py` -> `outputs/p2_exact_search.json`
Uses copied `exact_p2_weights.json`, `fast_rj.py`, `optimize_rj.py`,
`collision_moments.py`. Copied Phase-0..22 scripts/outputs remain; no
pycache/network/installs/git; writes only this member directory.

---

## 5. Handoff to lead

- Exact p2 in Q(u1): `EC0=-77739/49+174760/49 u-62372/49 u²`,
  `EC1=2799/7-6276/7 u+320 u²`; 70-digit `R_J=.23469653145681188`,
  `B2=.22611466941223177`, target `.22851885825988036`; Wp=θ^{-2}1 all49
  states exact; support21; p2 P2 vertex.
- Known values: p1² B2 `.3890568830`; uniform n2 B2 `1.0602493856`; S20 B2
  `.1897704214`; all match.
- 1200 P2 LP vertices: p2 orbit minimum `.2346965315/.2261146694`, next
  distinct `.2710527/.2521384`; no below-p2, no negative. Sampled not
  exhaustive; no proof over all P2; no unconditional Theta claim.
