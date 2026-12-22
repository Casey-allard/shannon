# c7-e-w2 — Phase 34: n18 6D hitting planes via direct sums/shears — R2/R_phi positive, no drop below n9

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-170`) |
| Target | construct/search n18 6D hitting `K≤F7^18` via direct sums/twists/shears; evaluate uniform `K⊥` `R2,R_phi` via MITM n18 D-trie; seek drop below n9 `.006290758767` or ≤0 |
| Status | **negative-coverage** — 48 planes; `any_R2_le_0=false`, `any_Rphi_le_0=false`; min `R2=+.012581517534` at `n9best⊕n9best`; min `R_phi=+.984583735418` at `n6K*^3`; no point below n9 R2 `.006290758767`; no R2/Rphi counterexample |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_n18_hitting_scan.py`, `outputs/01_n18_hitting_scan.json` |

---

## 0. n18 MITM D-trie / verified direct sums

6D `K≤F7^18` represented by 18 columns `c_i∈F7^6`; hitting iff every
nonzero `x∈F7^6` (117,648 words) has some `x·c_i∈{3,4}`. `H=K⊥` size
`7^12=13,841,287,201`; `D=H∩{0,±1}^18` found by **MITM split9+9**
(19,683 left +19,683 right), matching 6-coordinate syndromes `Kd` in F7;
D sizes **1287–2197**. Row weights `q_d∝u1^{wt(d)}`; sequential prefix
recursion over D; `E[a]`, target, `C_i`, `R2`, `R_phi`, `R_J`, `R_full`;
actual `H−L=12ln7−18lnθ=1.7642078122`.

Verified direct sums/additivity:
- `n9best⊕n9best`: D=1521, **R2=.012581517534** (=2×.006290758767),
  R_phi=1.032863149578 (=2×.516431574789).
- `n6K*^3`: D=1331, R2=.092241323925, **R_phi=.984583735418** (minimum
  sampled R_phi).
- `n6lead^3`: D=2197, R2=.570760419079, R_phi=.986460151678.
- `n9⊕n6lead⊕line`: D=1521, R2=.277795442882, R_phi=.997742288302.
- `n9⊕n6K*⊕line`: D=1287, R2=.118289077831, R_phi=.997116816215.
- `n6lead⊕n6K*⊕n6K*`: D=1573, R2=.251747688976, R_phi=.985209207505.
- `n6K*⊕n6lead⊕n6lead`: D=1859, R2=.411254054027, R_phi=.985834679591.
- `n15kstar_n9⊕line`: D=1287, R2=.118289077831, R_phi=.997116816215.
- `n12K*K*⊕n6lead`: D=1573, R2=.251747688976, R_phi=.985209207505.
- `n12K*K*⊕n6K*`: D=1331, R2=.092241323925, R_phi=.984583735418.

(Note some block constructions coincide in D/values; duplicate tags in
JSON.)

## 1. Search coverage / minima (48 planes)

Generated and evaluated:
- 18 block/direct-sum bases: `n9best⊕n9best`; `n6lead^3`, `n6K*^3`;
  `n9⊕n6lead/kstar⊕line` (block orders); `n6lead/kstar` mixed triples;
  `n15kstar_n9⊕line`; `n12K*K*⊕n6lead/kstar`.
- **10 triangular shears of `n9best⊕n9best`** (first block columns get
  arbitrary F7^3 components in last-block parameter dims; hitting preserved
  because last block unchanged hits).
- **12 triangular shears of `n9⊕n6⊕line`** (first block mixed with dims3–5,
  second block with line dim; hitting preserved).
- **12 triangular shears of `n6^3`** (first block mixed with dims2–5,
  second with dims4–5; hitting preserved).
Total **48 planes**.

- **No `R2≤0` or `R_phi≤0`** (`any_R2_le_0=false`, `any_Rphi_le_0=false`).
- **min R2 = `+.012581517534`** at `n9best⊕n9best`; no point below
  n9 baseline `.006290758767`; direct-sum lower bound at n18 is twice n9.
- **min R_phi = `+.984583735418`** at `n6K*^3`.
- Shears stayed above direct-sum values; no drop/counterexample.
- `Hcube_size` range **1287–2197**; R_J/R_full tracked in JSON (known
  relaxation failures only; R2/Rphi positive).
- **Coverage limitation:** full greedy/random 18-column cover search over
  F7^6 (117,648 columns/words) was **not** completed; only 48 structured
  planes (direct sums + triangular shears), not orbit-exhaustive. No exact
  algebraic certificate; no unconditional Theta claim; EOH out of scope;
  corridor unchanged.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase34/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_n18_hitting_scan.py
```

| file | content |
| :--- | :--- |
| `scripts/01_n18_hitting_scan.py` → `outputs/01_n18_hitting_scan.json` | MITM 9+9 n18 D-trie; 18 bases +34 triangular shears =48 planes; R2/Rphi/R_J/R_full; minima |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff

- **No R2/Rphi≤0** among 48 n18 planes; min R2 `+.012581517534`
  (`n9best⊕n9best`, D1521), min R_phi `+.984583735418` (`n6K*^3`, D1331).
- Direct sums remain additive/positive; n9 best `.006290758767` is **still
  the lowest tested R2**; shears/twists do not drop below it.
- Coverage 48 structured planes only; no full greedy F7^6 cover scan; no
  exact certificate; no unconditional Theta claim; EOH out of scope;
  corridor unchanged.
