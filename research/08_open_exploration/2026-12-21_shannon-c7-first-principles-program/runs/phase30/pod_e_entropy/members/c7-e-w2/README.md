# c7-e-w2 — Phase 30: n15 5D hitting planes via shears/twists — R2/R_phi remain positive

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-158`) |
| Target | construct/search 5D hitting `K≤F7^15` via direct sums, shears/twists and random constructions; evaluate uniform `K⊥` `R2,R_phi` via n15 D-trie; seek ≤0 |
| Status | **negative for R2/R_phi** — 268 planes; `any_R2_le_0=false`, `any_Rphi_le_0=false`; min `R2=+.03703786674` at `K*⊕n9shear`; min `R_phi=+.80887981990` at `K*⊕K*⊕line`; no n15 counterexample |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_n15_hitting_search.py`, `outputs/01_n15_hitting_search.json` |

---

## 0. Evaluator / direct sums verified

5D `K≤F7^15` represented by 15 columns `c_i∈F7^5`; hitting iff every nonzero
`x∈F7^5` (16806 words) has some `x·c_i∈{3,4}`. `H=K⊥` size `7^10=282,475,249`;
`D=H∩{0,±1}^15` found by meet-in-the-middle split **7+8**:
3^7=2187 left states +3^8=6561 right states matched by 5-coordinate syndromes
in F7 (vs 3^15=14.3M naive). D-trie `D` sizes **363–507**; row weights
`q_h∝u1^{wt(h)}`; `E[a]`, target, `C_i` prefix recursion, `R2,R_phi,R_J,R_full`;
actual `H−L=10ln7−15lnθ=1.47017317685`.

Direct-sum additivity verified exactly:
- `lead K6 ⊕ n9shear`: `R2=.1965442318` (=.190253473+.006290759),
  `R_phi=.8452516253` (=.328820051+.516431575), D=507.
- `K* ⊕ n9shear`: **`R2=.0370378667`** (=.030747108+.006290759),
  `R_phi=.8446261533`, D=429.
- `K*⊕K*⊕line3`: `R2=.1427454270`, `R_phi=.8088798199`, D=363.
- `lead⊕lead⊕line3`: R2 `.4617581571`, Rphi `.8101307641`, D=507.

## 1. Search coverage / minima (268 planes)

Generated and evaluated:
- 8 direct-sum bases: `{lead,K*}⊗{n9shear}` in both block orders (4) and
  `{lead,K*}×{lead,K*}×line3` (4);
- 160 random upper-triangular shears of `n9shear⊕K6`/`K*` (adding arbitrary
  F7^2 components of last block to first9 columns; hitting preserved because
  last nonzero block hits);
- 100 random shears of `K6⊕K6⊕line` (first block columns mixed with later
  block coordinates, second block with line coordinate; hitting preserved).

Results:
- **min R2 = `+.037037866742`** at `direct_kstar_n9n6` (K*⊕n9shear),
  `R_J`? see JSON, `R_phi=.844626153`, D=429;
- **min R_phi = `+.808879819899`** at `direct_kstar_kstar_line`,
  `R2=.142745427`; both positive.
- **No `R2≤0` or `R_phi≤0`** in any of 268 planes.
- Shear/twist values stayed above direct-sum minima; the n9 baseline
  `R2=.006290758767` and `R_phi=.429682791149` remain lower than all sampled
  n15 planes. No n15 crossing.
- `Hcube_size` range 363–507. `R_J`/`R_full` tracked in JSON; R_full can be
  negative (already known as a relaxation issue), R2/R_phi positive.
- Coverage limitation: full greedy column cover search over all 16806 columns
  of F7^5 was **not** completed; searched planes are structured direct sums +
  random triangular shears/twists, not exhaustive/orbit-quotiented. No exact
  algebraic certificate; no unconditional Theta claim; EOH out of scope;
  corridor unchanged.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase30/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_n15_hitting_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_n15_hitting_search.py` → `outputs/01_n15_hitting_search.json` | meet-in-middle n15 D-trie; 8 direct sums +260 random shears; R2/Rphi/R_J/R_full per plane; minima/coverage |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff

- **No R2/Rphi negative** among 268 n15 planes; values positive:
  min R2 `.0370378667` (K*⊕n9shear), min R_phi `.8088798199`
  (K*⊕K*⊕line). n9 baseline remains lowest so far.
- Direct sums additive (K*⊕n9shear R2=.037037867, Rphi=.844626153; lead⊕n9shear
  R2=.196544232, Rphi=.845251625; K*⊕K*⊕line R2=.142745427,
  Rphi=.808879820).
- Random shears (260) no violation; no full greedy cover scan; nonexhaustive;
  no exact certificate; no finite-only Theta claim; EOH out of scope;
  corridor unchanged.
