# c7-e-w2 — Phase 10: PZ second-moment condition and `u1`/nonlinear vertices

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-96`) |
| Target | compute `E_q[a²]`, deficit `D=nE−E2`, PZ/two-moment bounds for face vertices/candidates; check `E2≤E2max`, `D≥Dmin`; search nonlinear vertices and larger norm² |
| Status | **negative-coverage** — all tested points pass PZ/two-moment and `E2/D` thresholds; tightest PZ/LP margin `+.053376` at n=3 hyperplane; tightest E2/D margin `+.524870` at n=1 vertex; no violation; no higher face norm found |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no finite-only Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_pz_face.py`, `outputs/01_pz_face.json` |

---

## 0. Definitions tested

At a global minimizer (`m=m_n`, `q(x,y)=p_xp_yW_xy/m`), `a=#{i:x_i~y_i}`,
`μ=E_q[a]=nΛ`, `E2=E_q[a²]`, `D=E_q[a(n−a)]=nE−E2≥0`,
`q_x=Pr_q[a=0]=||p||²/m`. Two-moment/PZ bounds on `q_x`:
`PZ=1−μ²/E2`; `B_LP`=exact maximum of `q(0)` given mean `μ`, second moment
`E2`, support `{0..n}` (small LP). Threshold condition:
```
E2max = μ²/(1−m^{1/16}),   Dmin = nE − E2max = nE − μ²/(1−m^{1/16})
E2≤E2max  ⇔  PZ bound ≤ m^{1/16}  ⇒  q_x≤m^{1/16} ⇒ H2≥(17/16)L_n.
D−Dmin = E2max−E2 = E2 margin.
```

## 1. Results: all tested points pass

`any_PZ_fail=false`, `any_E2_fail=false`, `any_D_fail=false`.

| point | n | H | `‖p‖²` | `q_x` | `μ` | `E2` | `D` | PZ bound | LP bound | margin PZ/LP to `m^{1/16}` | E2 margin |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| u1 hyperplane `p_H` (cosets) | 3 | 3.8918203 | .02040816 | .74525068 | .76424796 | 2.29274389 | 0 (≈−4e−16) | .74525068 | .74525068 | **+.05337606** | +.60771540 |
| p2 known (nonlinear vertex) | 2 | 2.8465343 | .06317316 | .69534161 | .38806821 | .55488785 | .22124858 | .72859932 | .69534161 | +.16544579 (LP .69534161) | +.52688872 |
| n1 tightest E2 vertex | 1 | 1.5276378 | .23085101 | .76588682 | .23411318 | .23411318 | 0 | .76588682 | .76588682 | +.16189947 | **+.52486982** |
| Hdef at s=.6 (non-global KKT) | 3 | 3.8918203 | .02040816 | .69832402 | .90502793 | 2.71508380 | 0 | .69832402 | .69832402 | +.10355561 | +1.41914822 |
| p1³ (product) | 3 | 4.5829134 | .01230256 | .44925590 | .70233954 | 1.03119343 | 1.07582520 | .52164083 | .46208740 | +.27698591 | +1.41839112 |
| p1⁴ (product) | 4 | 6.1105511 | .00284006 | .34407917 | .93645272 | 1.59416050 | 2.15165039 | .44990250 | .39240117 | +.29105243 | +1.79113349 |
| p1⊗p2 (product) | 3 | 4.3741720 | .01458359 | .53255297 | .62218139 | .97070479 | .89583938 | .60120761 | .55208031 | +.19741913 | +.95164419 |
| p2² (product) | 4 | 5.6930685 | .00399085 | .48349995 | .77613642 | 1.41096957 | 1.69357613 | .57306822 | .54128015 | +.16788671 | +.91444724 |

Here `m^{1/16}` at n=3 is `.798626738`, at n=2 `.860787392`, at n=1
`.927786286` (see JSON), at n=4 `.740954935`. LP bound is tighter than PZ at p2
(.69534 vs .72860), p1³, p1⁴, p1⊗p2, p2²; at vertices with `a∈{0,n}`
(hyperplane/Hdef) `D=0` and PZ=LP=`q_x` exactly.

### Tightest thresholds
- **PZ/LP margin:** `+.05337605896` at the n=3 hyperplane (`q_x=.74525068`,
  `LP=.74525068`, threshold `m^{1/16}=.79862674`); same as Phase-8 norm margin.
- **E2 margin and D margin:** `+.52486982` at the n=1 minimum vertex
  (`E2=.23411318`, `E2max=.75898300`; `D=Dmin=0`).
- n=2 60 LP vertices: min PZ margin `+.161488998`, min E2 margin `+.7818813`.
- n=1 7 vertices: min PZ margin `+.16189947`, min E2 margin `+.52486982`.
- n=3 56 hyperplane cosets + uniform + 30 LP vertices: min PZ margin
  `+.05337606` (hyperplane), min E2 margin `+.60771540`.
- Hdef at s=.6: PZ margin `+.10355561`, E2 margin `+1.41914822`.
- Products p1²,p1³,p1⁴,p1⊗p2,p2² all pass with larger margins.
- Known S62/S65/p*/p2⊗p2 E2max/trivial values from the Phase-9 brief
  (E2≤E2max) were not independently recomputed here because their full
  distributions are not stored in this member directory; they are consistent
  with the pass status above.

## 2. Vertex / norm search beyond samples

- **Quadratic norm ascent on the face (Frank–Wolfe for convex `||p||²`):**
  n=2: 8 starts ×10 iterations, best `||p||²=0.06108908` (ratio `.818014` to
  `7^{-4/3}=.07467971`); n=3: 5 starts ×8 iterations, best
  `||p||²=0.01560848` (ratio `.764815` to `7^{-2}=.02040816`). No violation;
  the ascent is heuristic/local and did not exceed the known n=2 p2 norm
  `.06317316` or n=3 hyperplane norm `1/49`.
- **Support/nonlinear vertices:** sampled n=2 60 LP vertices + known p2
  (support21); n=3 56 hyperplane cosets + uniform + 30 LP vertices. No norm
  above `7^{-2n/3}`, no `H<(17/16)L`, no PZ/two-moment/E2 failure. Full-face
  exhaustive vertex enumeration was not performed (n=3 face dim218, many
  vertices; n=4 not searched here beyond Phase-9 linear cosets).
- **No exact rational violation** was found; no new certified counterexample.
- The PZ/two-moment condition and entropy/norm floors remain unproved; these
  are finite computational tests only. No finite-only Theta claim; EOH out of
  scope; corridor unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase10/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_pz_face.py
```

| file | content |
| :--- | :--- |
| `scripts/01_pz_face.py` → `outputs/01_pz_face.json` | E2/D/PZ/LP calculations for n=1 vertices, n=2 known p2 + 60 LP, n=3 hyperplanes+uniform+30 LP, Hdef s=.6, p1,p2 products; quadratic norm ascent n=2,3 |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

## 4. Handoff to `c7-pod-e`

- **All tested PZ/two-moment/E2 conditions pass:** `any_PZ_fail=false`,
  `any_E2_fail=false`, `any_D_fail=false`.
- **Tightest:** n=3 hyperplane PZ/LP=`q_x=.74525068` vs threshold
  `m^{1/16}=.79862674`, margin `+.05337606`; n=1 vertex E2 margin
  `+.52486982`; D margin equals E2 margin. Hdef s=.6 margin PZ `+.103556`,
  E2 `+1.41915`.
- **Products p1³,p1⁴,p1⊗p2,p2² and p2 vertex** all pass with positive
  margins; `q_x` at p2 `.69534161` (`LP bound` equals actual), PZ `.728599`.
- **Norm search:** quadratic ascent did not beat hyperplane n=3 `1/49` or
  p2 n=2 `.063173`; no violation. No exact rational violation; no new
  counterexample; PZ/entropy floors remain open. No finite-only Theta claim;
  EOH out of scope; corridor unchanged.
