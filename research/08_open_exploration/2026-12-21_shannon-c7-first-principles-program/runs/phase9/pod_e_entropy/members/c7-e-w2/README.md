# c7-e-w2 — Phase 9: computational vertex/extreme-point attack on the `u1` face `P_n=ker R_n∩Δ`

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-92`) |
| Target | enumerate/sample exact vertices of `P_n` at n=2,3 (plus n=4 hyperplane cosets, n=1 exact), test `||p||²≤7^{-2n/3}`, `H≥(17/16)L_n`, `H≥(2/3)nln7`, support `≥7^{2n/3}`, norm/qx margins |
| Status | **negative-coverage** — no vertex violation found; hyperplane n=3 cosets remain tightest with `H=H2=ln49`, `||p||²=1/49`, norm/qx ratio `.933165`, `H17` margin `+.069173`; all sampled vertices satisfy support ≥ `7^{2n/3}` |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no finite-only Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_vertex_search.py`, `scripts/02_vertex_extra.py`, `outputs/01_vertex_search.json`, `outputs/02_vertex_extra.json` |

---

## 0. Outcome in one screen

No sampled/solved vertex of `P_n={p≥0: W_{u1}^{⊗n}p=theta^{-n}1}` has
`||p||²>7^{-2n/3}`, `q_x>m^{1/16}`, `H<(17/16)L_n`, or `H<(2/3)n ln7`;
no vertex has support below `7^{2n/3}` in the tested families.

| n | vertices counted | support range | max `‖p‖²/m^{17/16}` | min `H−(17/16)L` | min `H−(2/3)nln7` | support floor `7^{2n/3}` | violations |
| ---: | ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 1 | 7 (all) | 5 | 0.82550 | +0.25342 | +0.23036 | 3.66 | 0 |
| 2 | 825 LP/reweighted + known p2 | 21..25 | 0.78428 (LP) / 0.80780 (p2) | +0.35056 | +0.30445 | 13.39 | 0 |
| 3 | 470 random/reweighted + 149 extra = 619 listed | **49..125** | **0.933165** | **+0.069173** | **0.0** (equality) | 49 | 0 |
| 4 | 896 linear hyperplane cosets | 343 | 0.47670 | +0.64864 | +0.64864 | 179.4 | 0 |

**Coverage caveat (lead-requested):** random LP/reweighted enumeration
missed the known nonlinear n=2 vertex `p2` (support 21) and low-support n=3
vertices such as the hyperplane support-49 vertices (and `p1^3`-type points);
those known/structured vertices were added separately (p2 from Phase 0/7;
56 hyperplane cosets in `02_vertex_extra.py`). The enumeration is therefore
not exhaustive for n=2,3, and the vertex samples alone should not be read as
an all-vertex list. Lead's n=2 enumeration reports min H=2.89899 (our LP
sample min H=2.9010255; both > floor and no violation).

The n=3 minimum support 49 is attained exactly by the hyperplane-coset
vertices `p_H` (uniform on `{k·x=c}`, `|H|=49`), which also attain the entropy
and H2 floor equalities; their `(||p||²/m^{17/16}, q_x/m^{1/16})=(0.933165,0.933165)`.
No vertex below support 49 or above norm bound was found at n=3.

---

## 1. What was enumerated / sampled

- **n=1:** all 7 vertices of the affine face from the SVD kernel of
  `W_{u1}-theta^{-1}J`; support 5 each; `max ||p||²=0.230851`,
  `min H=1.527638`, `min H17 margin +.253422`.
- **n=2:** 800 random LP directions + 25 reweighted-`l1` starts (6 iterations
  each) of `{p≥0: W_2p=theta^{-2}1}`, giving **825 unique vertices**; support
  range **22..25**; max `||p||²=0.061024` (norm ratio `.784282`); min
  `H=2.901026`; min `H17` margin `+.350562`; min entropy margin `+.304447`.
  Also the known nonlinear u1 vertex `p2` from Phase 0/7 (support 21,
  nonuniform) was re-evaluated: support21, norm ratio `.807797`, H17 margin
  `+.298103`, zero violations. (Our LP sample did not hit this support21
  vertex; it is included from the prior exact candidate.)
- **n=3:** 450 random LP directions + 8 reweighted starts (470 unique
  vertices), support **123..125**; then supplementary sparse-objective LP
  (objectives with support 1,2,3,5,8,12,20,40; coordinate atoms; all 56
  hyperplane-coset points) gave 149 unique vertices, support **49..125**,
  including all 56 exact rational hyperplane cosets. Merged: support min49
  max125, max norm ratio `.933165`, min `H=ln49=3.8918203` (floor equality),
  min H17 margin `+.069173`, min H2-H17 margin `+.069173`, zero violations,
  zero vertices with support<49. Note: this is a sample of vertices, not an
  exhaustive vertex enumeration (the vertex count of `P_3` may be large).
- **n=4:** all 128 stable 1D linear-subgroup frequency lines ×7 affine
  cosets = **896 exact hyperplane-coset vertices**; support343 each,
  `H=3ln7=5.8377304`, `||p||²=1/343`, norm ratio `.47670`, min entropy margin
  `+.648637`; zero violations. No full-face vertex enumeration at n=4 (face
  dim1776, N=2401) — coverage limitation noted.
- Vertex solving: LP `A_eq=[W_n;1]`, `b_eq=[theta^{-n}1;1]`, nonnegativity;
  accepted if `max|W_np-theta^{-n}1|<1e-7`. Random/reweighted vertices are
  numeric; n=1 and all hyperplane-coset vertices are exact rational/
  structured (equality points at n=3).

## 2. Margins and negative findings

- The n=3 hyperplane vertices are the tightest tested: `H=H2=ln49`,
  `H17 margin +0.069173`, `norm ratio`/`qx ratio = 0.933165` (margin 6.68%
  below the `m^{17/16}`/`m^{1/16}` thresholds), support exactly49=`7^{2·3/3}`.
- All n=2 vertices have support≥21 > `7^{4/3}=13.39`; all n=3 sampled
  vertices support≥49=`7^2`; all n=4 hyperplane vertices support343 >
  `7^{8/3}=179.4`. No support-floor violation.
- No exact rational vertex violating any floor was found; no new certified
  counterexample. Entropy-gap/H2/norm floors remain open; finite sampled
  coverage only; no finite-only Theta claim; EOH out of scope.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase9/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_vertex_search.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_vertex_extra.py
```

| file | content |
| :--- | :--- |
| `scripts/01_vertex_search.py` → `outputs/01_vertex_search.json` | n=1 all vertices; n=2 825 LP/reweighted vertices; n=3 470 random/reweighted vertices; n=4 896 hyperplane cosets |
| `scripts/02_vertex_extra.py` → `outputs/02_vertex_extra.json` | n=3 sparse-objective LP + all hyperplane cosets (149 extra); known p2 n2 support21; merged ranges |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

## 4. Handoff to `c7-pod-e`

- **No vertex violation found** of any Phase-9 floor: all tested vertices
  satisfy `||p||²≤7^{-2n/3}`, `H≥(17/16)L_n`, `H≥(2/3)nln7`, support
  `≥7^{2n/3}`.
- **Ranges:** n1 support5 all7; n2 LP support22..25 (plus known p2 support21),
  max norm ratio `.784282` (LP) / `.807797` (p2); n3 merged support49..125,
  max norm ratio `.933165`, min H=ln49 equality, min H17 margin `+.069173`;
  n4 896 hyperplane cosets support343, max norm ratio `.47670`, min margin
  `+.64864`.
- **Tightest point:** n=3 hyperplane cosets (exact rational), support49
  equality, `H=H2=ln49`; no support<49; no `H<(17/16)L`; no norm/qx violation.
- Coverage: n=2 825+1, n=3 470+149 samples (not exhaustive), n=4 only
  linear hyperplane cosets (no full-face enumeration); floors remain unproved.
  No finite-only Theta claim; EOH out of scope; corridor unchanged.
