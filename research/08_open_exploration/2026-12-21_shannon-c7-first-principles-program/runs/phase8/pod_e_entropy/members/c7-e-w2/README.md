# c7-e-w2 — Phase 8: computational u1-face search for entropy-gap / H2-floor violations

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-88`) |
| Target | search `p∈ker R_n∩Δ` at `s=u1` (n=2,3,4, plus 1,5 structured) for `||p||²>7^{-2n/3}`, `H<(2/3)n ln7`, `H<(17/16)L_n`, low H2 margins, atom/support maxima, `q_x>m^{1/16}` |
| Status | **negative-coverage** — no violation found; hyperplane n=3 remains closest (norm/H2 ratio `.933165`, `H` floor equality, H2 vs `17/16 L_n` margin `+.06917`); no exact rational violation |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no finite-only Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_face_entropy_search.py`, `outputs/01_face_entropy_search.json` |

---

## 0. Outcome in one screen

At `s=u1`, every `p∈ker R_n∩Δ` is a global minimizer with `m=theta^{-n}`.
Sampled face points: none violate `H≥(2/3)n ln7`, `H≥(17/16)L_n`,
`H2≥(17/16)L_n`, `||p||²≤m^{17/16}`, or `q_x≤m^{1/16}`. Best (closest) points
and margins:

| family | #points | max `||p||²/m^{17/16}` | max `q_x/m^{1/16}` | min `H−(2/3)nln7` | min `H−(17/16)L` | min `H2−(17/16)L` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| n=1 face vertices | 7 | 0.82550 | 0.82550 | +0.23036 | +0.25342 | — |
| n=2 random LP vertices | 400 | 0.78032 | 0.78032 | +0.30648 | +0.35259 | +0.24805 |
| n=3 affine hyperplanes+uniform+LP | 357 | **0.933165** | **0.933165** | **0.0** (equality) | **+0.069173** | **+0.069173** |
| n=4 linear hyperplanes + products | 80,247 | 0.77033 | 0.77033 | +0.23036 | +0.32260 | +0.26094 |
| n=5 linear lines (sample) | 5 | 0.24352 | 0.24352 | +1.29727 | — | — |

No point with any violation; `any_violation=false` in
`outputs/01_face_entropy_search.json`.

---

## 1. Exact tight point and margins

For any of the 8 stable frequency lines `k`, `H={x:k·x=0}` (`|H|=49`),
`p_H=uniform on H` at `n=3,u1` is an exact rational global minimizer with
```
H = H2 = ln 49 = (2/3)·3 ln7 = 3.8918202981106266,
L_3 = 3 ln theta = 3.5977856627402388,
||p_H||² = 1/49 = 0.02040816326530612,
m = theta^{-3} = 0.0273842934215175,
q_x = (1/49)/m = theta^3/49 = 0.745250678962933,
H2 − (17/16)L_3 = +0.06917303144919 (>0),
||p_H||² / m^{17/16} = q_x / m^{1/16} = 0.9331651991812189 (<1, margin 6.68%),
H − (2/3)·3 ln7 = 0 (equality; H2 also equality to this floor).
```
Also the affine hyperplane cosets `k·x=c` (`c=0..6`) give the same `H`,
`H2`, `norm2`, ratios (translation symmetry of `W_{u1}`). Direct sums at
`n=6` from Phase 7 also give the same equality.

## 2. Coverages and negative findings

- **n=1:** all 7 face vertices (support5); max `||p||²=0.230851`, max atom
  `0.301417`, min `H=1.527638`; max norm ratio `.82550`.
- **n=2:** 400 random LP vertices of `{p≥0: W_2p=theta^{-2}1}`; max
  `||p||²=0.0610242`, max atom `0.090852` (=m, atom cap), min `H=2.901026`,
  max norm/qx ratio `.78032`, 0 violations.
- **n=3:** 357 points = 56 affine hyperplane coset points (8 stable lines ×
  7 cosets) + uniform + 300 random LP vertices. Min `H=ln49=3.8918203`
  (equality floor); max `||p||²=1/49=0.0204082`; max atom `0.0273843` (=m,
  atom cap reached by an LP vertex); min support 49, max support343; max
  norm/qx ratio `.9331652`; 0 violations.
- **n=4:** 40 sampled stable linear hyperplanes (out of 128; all linear ones
  have same `H=3ln7`, `||p||²=1/343`, ratio `.25777–.27803` from Phase 7)
  plus 80,207 products (`n1×n3`, `n2×n2`), total 80,247 points. Max
  `||p||²=0.00471125`, max atom `0.00291545`, min `H=5.419458`,
  max norm/qx ratio `.77033`, min entropy margin `+0.23036`, min H17 margin
  `+.32260`, 0 violations. No full-face LP/random-vertex enumeration at n=4
  (face dim1776, N=2401) — coverage limitation noted.
- **n=5:** 5 sampled linear hyperplanes: `H=4ln7`, norm ratio `.24352`,
  min entropy margin `+1.29727`, 0 violations.
- Products/mixtures from Phase 7 (not recomputed in full here) had no
  violations either; hyperplane n=3 is the tightest known face point.
- **No exact rational violation** of any of the five inequalities was found;
  hence no new certified counterexample. All rational hyperplane/coset points
  are exact (n=3 equality), LP vertices are numeric solutions of the linear
  face equations verified with residual `<1e-7`.

## 3. Consequences / status

- The H2 floor `||p||²≤7^{-2n/3}` (equivalently `H2≥(2/3)nln7`) is consistent
  with all tested face points; its closest tested margin is at n=3
  hyperplanes (`||p||²` at `93.3%` of the allowed bound; `q_x` at `93.3%` of
  `m^{1/16}`). A violation would need to exceed the n=3 hyperplane value;
  none found. The floor remains unproved.
- `H≥(17/16)L_n` holds on all tested points with smallest margin `+.06917`
  at the n=3 hyperplane; `H≥(2/3)nln7` is tight there.
- Entropy-gap/weak-TRMI proof remains open; no finite-only Theta claim;
  corridor unchanged; EOH out of scope.

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase8/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_face_entropy_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_face_entropy_search.py` → `outputs/01_face_entropy_search.json` | n=1/n=2/n=3/n=4/n=5 face/norm/H/H2/atom search and margins |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 5. Handoff to `c7-pod-e`

- **No violation found** of `||p||²≤m^{17/16}` / `q_x≤m^{1/16}` /
  `H≥(17/16)L_n` / `H≥(2/3)nln7` on tested u1 face points.
- **Tightest point:** n=3 hyperplane/coset `p_H`: `H=H2=ln49` equality
  `(2/3)nln7`; H17 margin `+.069173`; norm ratio `.933165`; qx ratio
  `.933165`; exact rational `p_H`. Atom max on face `.0273843=m`; support
  min49 at equality.
- **Coverage:** n=2 400 LP vertices; n=3 357 points (56 cosets+uniform+300
  LP); n=4 40 linear hyperplanes +80,207 products (no full-face LP);
  n=1 all vertices; n=5 5 linear lines. Negative/coverage only; floor and
  entropy-gap lemma remain open; no finite-only Theta claim; EOH out of scope.
