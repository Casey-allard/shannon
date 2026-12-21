# c7-e-w2 — Phase 7: `u1` face search for ratio→0 / Δ<.098 and entropy floor `H≥(2/3)n ln7`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-84`) |
| Target | search non-linear `ker R_n∩Δ` points n=3,4 for lower Δ/TRMI ratio than hyperplane `.0934110919`; test entropy floor `H≥(2/3)n ln7`; linear-subgroup constructions n=3..6 |
| Status | **negative / coverage** — no face point with `Δ<.0980115451`, `H<(2/3)n ln7`, or TRMI ratio `<.09341109195` found; hyperplane/direct-sum points attain equality `H=(2/3)n ln7`, `Δ=delta0`, ratio `.09341109195`; linear-subgroup families n=4..6 give strictly larger ratios; no ratio→0 construction |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no finite-only Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/{01_linear_subgroups.py,02_face_nonlinear.py}`, `outputs/{01_linear_subgroups.json,02_face_nonlinear.json}` |

---

## 0. Outcome in one screen

1. **Best face point remains the n=3 hyperplane / direct-sum family.**
   For `p_H=uniform on H=ker(k·)` (support 49, `k` any of the 8 stable
   frequency lines), at `s=u1`:
   `H=ln49=(2/3)·3·ln7=3.8918202981`, `Δ=δ0:= (2/3)ln7−lnθ =
   0.09801154512348406`, `TRMI ratio=.09341109194701235`.
   Direct sums at `n=6` (two independent 3-blocks) give the same
   `H=4ln7`, `Δ=δ0`, ratio `.093411091947` (evaluated exactly numerically
   in `01_linear_subgroups.json`).
2. **Entropy floor `H≥(2/3)n ln7` [holds on all tested face points].**
   Minimum `H/((2/3)n ln7)` across families: `n=1` `1.1776` (n=1 face
   vertices; `H_min=1.527638`, `ln5=1.609` is not the minimum vertex);
   `n=2` `1.1275` (`H_min=2.924682` from 60 LP vertices);
   `n=3` `1.0000` attained by the hyperplane family (all 32 hyperplane coset
   points tested plus uniform/25 random LP vertices; `H_min=ln49`);
   `n=4` `1.044` on products (best linear-subgroup `H=3ln7=5.83773`, ratio
   `1.125`; floor `5.189`); `n=5` linear hyperplanes `H=4ln7` ratio `1.2`;
   `n=6` linear 2D subspaces attain equality `1.0` (`H=4ln7`). No tested
   point has `H < (2/3)n ln7`; no tested point has `Δ < δ0`.
3. **Non-linear / mixture / product search did not lower the ratio.**
   `n=3`: 58 face points (32 hyperplane coset points, uniform, 25 random LP
   vertices) min ratio `.093411091947`; 80 random convex mixtures min ratio
   `.1296542893` (`H_min=4.002982>ln49`); 3923 products (`n1×n3`, `n2×n2`,
   `n1²×n2`, `n1⁴`) min ratio `.1478708366`, min `Δ=.1556026`, min `H=5.419458`.
   `n=4`: all 128 stable 1D linear-subgroup hyperplanes have ratio
   `.25777–.27803` (`H=3ln7`, `Δ=.2601707`); products give min `H=5.419458`
   (`n1_vertex×n3_hyperplane`) ratio `.14787084`; no `H<5.189`, no
   `Δ<δ0=.0980`, no ratio below `.093411`.
4. **Linear subgroup classification `n=3,4,5,6` (task 2).**
   - Stable 1D frequency lines `K⊆A_n`, counts: `n=3:8`, `n=4:128`,
     `n=5:1360`, `n=6:12160`.
   - `n=4` 128 lines: ratio `.25777–.27803`; `n=5` 1360 lines:
     ratio `.36278–.38582`; `n=6` sampled 200 of 12160 1D lines:
     min ratio `.435674`; all have `H=(n-1)ln7>(2/3)n ln7` for `n≥4`? For
     `n=4,5,6`: `(n-1) > 2n/3`, yes strictly.
   - `n=6` 2D subspaces (`dim K=2=n/3` allowed by polynomial bound): all
     64 direct sums of two 3-block lines give ratio `.093411091947` and
     `Δ=δ0`; additionally 17 non-direct-sum random 2D subspaces were found
     all with min ratio `.0955735601 > .093411091947` (and no dim≥3 found;
     polynomial bound dim `K≤n/3` is consistent: max dim found `2`).
   - Thus linear `K^⊥` families cannot drive ratio→0: dim `K≤n/3` forces
     `H≥(2/3)n ln7` (equality at dim `n/3`), and no 2D `n=6` construction
     found beats the 3-block value. (Polynomial bound proof is lead-verified;
     we verified all dims/lines and sampled 2D `n=6` subspaces.)
5. **No exact rational counterexample below the hyperplane ratio was found.**
   Nonlinear face points in `n=3` sampled had `H≥ln49`, `Δ≥δ0`; no
   `ratio→0` or `Δ<.0980115451`; `n=4` sampled products/linear subgroups
   also above. This is finite/sampled coverage, not an all-`n` proof of the
   entropy floor `H≥(2/3)n ln7`; the floor and weak TRMI remain open.

---

## 1. Face/`u1` background used

At `s=u1`, `m_n(u1)=theta^{-n}` and every `p∈ker(R_n)∩Δ` is a global
minimizer. In Fourier terms `ker(R_n)` consists of the zero frequency plus
frequencies with at least one coordinate in `{3,4}`; allowed set size
`7^n−5^n+1`. For a linear subspace `K⊆F7^n` whose nonzero vectors lie in
the allowed set, `H=K^⊥` has `|H|=7^{n−dimK}`, and uniform `p` on `H` has
Fourier support `K` inside the allowed set, so it lies in the face. Exact
formulas used for such uniform-on-`H` points:
```
H(p)=(n-k) ln7,  Delta=(n-k)/n ln7 - ln theta,
E_q[a] = S / (|H| theta^{-n}),  S=sum_{h in H cap {0,+-1}^n} u1^{wt(h)} wt(h),
Lambda=E_q[a]/n,  I_q=n Lambda ln u1 + n ln theta,
TRMI ratio = n Delta / I_q .
```
For general sampled face points (`n=1,2,3` products/mixtures) moments were
computed from the `W_s` Kronecker matrices at `s=u1`; products use additivity
of `H`, `I_q`, `Λ` and weighted-average `Δ`.

---

## 2. What was searched (coverage and limits)

- `02_face_nonlinear.py`:
  - `n=1`: all 7 face vertices (SVD/kernel affine polytope; support size 5),
    min `H=1.5276378`, min ratio `.3093796`.
  - `n=2`: 60 random LP vertices of `{p≥0: W_2p=theta^{-2}1}`, min
    `H=2.9246825`, min `Δ=.2630793533`, min ratio `.2520123`.
  - `n=3`: 32 hyperplane/coset points (8 stable lines × `c=0,1,2,3`),
    uniform, 25 random LP vertices: 58 points; min `H=ln49`, min `Δ=δ0`,
    min ratio `.093411091947`.
  - Products: 3923 (`7×58` n1×n3; n2×n2; 7²×60 n1²×n2; 7 n1⁴): min
    ratio `.1478708366`, min `Δ=.1556026`, min `H=5.419458`.
  - Convex mixtures: 80 random mixtures of n=3 face points: min ratio
    `.1296542894`, min `H=4.002982`.
  - `n=4`: covered by linear subgroup hyperplanes in `01_linear_subgroups`
    and products; no full-face LP/random-vertex enumeration at n=4 (dimension
    1776 face, 2401 states) — explicitly a coverage limitation.
- `01_linear_subgroups.py`:
  - exhaustive stable 1D lines `n=3,4,5,6` (counts above);
  - `n=6`: all 64 direct-sum 2D subspaces plus 17 non-direct-sum 2D
    subspaces found by 1200 random pairs; exhaustive enumeration of all 2D
    subspaces not done; polynomial bound `dim K≤n/3` (lead verified) gives
    upper limit2 and we found max dimension2;
  - computed exact/70-digit Decimal moments from `H∩{0,±1}^n` weight counts.

---

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_linear_subgroups.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_face_nonlinear.py
```

| file | content |
| :--- | :--- |
| `scripts/01_linear_subgroups.py` → `outputs/01_linear_subgroups.json` | stable linear subspaces `n=3..6`; uniform-on-`K^⊥` Δ/H/Λ/I/ratio, direct sums and random 2D n=6 |
| `scripts/02_face_nonlinear.py` → `outputs/02_face_nonlinear.json` | n=1/n=2/n=3 face vertices, hyperplane cosets, products, mixtures, n=4 products; entropy-floor comparison |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

---

## 4. Handoff to `c7-pod-e`

- **Best ratio/Δ/H unchanged:** hyperplane `n=3` and direct sums `n=6`:
  ratio `.093411091947`, `Δ=δ0=.098011545123`, `H=(2/3)n ln7` equality.
- **Entropy floor `H≥(2/3)n ln7` holds on all tested face points**
  (min ratio to floor: n=1 1.1776, n=2 1.1275, n=3 1.0, n=4 products 1.044
  / linear 1.125, n=5 linear 1.2, n=6 2D equality); no `Δ<δ0` found.
- **Linear-subgroup families cannot drive ratio→0:** stable line counts
  8/128/1360/12160; `n=6` 2D direct sums equal hyperplane ratio; 17 other
  random 2D subspaces min ratio `.095574`; max dimension found2 = n/3;
  polynomial bound dim≤n/3 consistent.
- **Nonlinear search coverage:** n=3 hyperplanes/cosets/uniform/25 LP
  vertices/80 mixtures/products; n=1 all vertices; n=2 60 LP vertices;
  n=4 linear hyperplanes + products only. No `H<(2/3)nln7`, no `Δ<.0980115`,
  no ratio `<.0934111` found. Floor/weak TRMI still open (finite coverage
  only); no finite-only Theta claim; corridor unchanged.
