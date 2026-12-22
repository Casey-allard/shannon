# c7-e-w2 — Phase 36: n21 7D hitting planes via direct sums/shears — R2/R_phi positive, no drop below n9

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-176`) |
| Target | construct/search n21 7D hitting `K≤F7^21` via direct sums/twists/shears; evaluate `R2,R_phi` via MITM n21 D-trie; seek drop below n9 `.006290758767` / Rphi `.429682791149` or negative |
| Status | **negative-coverage** — 18 planes; `any_R2_le_0=false`, `any_Rphi_le_0=false`; min `R2=+.050201623218` at `n9best⊕2·n6R2min`; min `R_phi=+1.011856245252` at `n9Rphimin²⊕line`; no drop below n9 baselines |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_n21_hitting_scan.py`, `outputs/01_n21_hitting_scan.json` |

---

## 0. n21 MITM D-trie / verified bases

7D `K≤F7^21` by 21 columns `c_i∈F7^7`; hitting iff all `7^7−1=823542`
nonzero words have some `x·c_i∈{3,4}`; `H=K⊥` size `7^14=678,223,072,849`;
`D=H∩{0,±1}^21` by **MITM split10+11** (59,049 left +177,147 right;
syndrome match in F7^7). D sizes **3993–9591**; row weights `u1^{wt}`;
prefix recursion depth21; actual `H−L=14ln7−21lnθ=2.0582424476`.

Direct-sum/additivity values (all positive):
- `n9best²⊕line`: D4563, R2=.093832728623, R_phi=1.185353812532.
- `n9Rphimin²⊕line`: D5043, R2=.604154186392, **R_phi=1.011856245252** (min sampled Rphi).
- `K*³⊕line`: D3993, R2=.173492535014, R_phi=1.137074398372.
- `n6lead³⊕line`: D6591, R2=.652011630167, R_phi=1.138950814632.
- `n9best⊕n6K*²`: D4719, R2=.067784974717, R_phi=1.172820731735.
- `n9best⊕n6lead²`: D6591, R2=.386797704819, R_phi=1.174071675908.
- `n9Rphimin⊕n6K*²`: D4961, R2=.322945703601, R_phi=1.086071948095.
- `n12K*K*⊕n9best`: D4719, R2=.067784974717, R_phi=1.172820731735 (same as n9⊕K*² by block tensor identity).
- **`n9best⊕2·n6R2min`**: D4719, **R2=.050201623218**, R_phi=1.171275675, R_J=−.015467806, R_full=.099518007 — minimum sampled R2 and equals `.006290759+2×.021955432`.

## 1. Search coverage / minima

Generated/evaluated **18 planes**:
- 9 block/direct-sum bases above (including n6 R2-min block, K*³⊕line, n12K*K*⊕n9best);
- 5 triangular shears of `n9best²⊕line` (block1 columns mixed with dims3–6,
  block2 with line dim6; hitting preserved as last nonzero block hits);
- 4 triangular shears of `K*³⊕line` (block1 with dims2–6, block2 with
  dims4–6, block3 with dim6).

Results:
- **No `R2≤0` or `R_phi≤0`**; no value below n9 R2 `.006290758767` or n9
  global Rphi `.429682791149`.
- **min R2 = `+.050201623218`** at `n9best⊕2·n6R2min`; **min R_phi =
  `+1.011856245252`** at `n9Rphimin²⊕line`.
- Shears all had higher R2/Rphi (R2 .40–.64, Rphi1.32–1.40); no drop.
- `Hcube_size` range **3993–9591**; `R_J/R_full` tracked in JSON (known
  relaxation failures only; R2/Rphi positive).
- **Coverage limitation:** full random greedy 21-column cover search over
  F7^7 (823,542 nonzero words) was **not** completed; only 18 structured
  planes (direct sums + triangular shears), not orbit-exhaustive. No exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_n21_hitting_scan.py
```

| file | content |
| :--- | :--- |
| `scripts/01_n21_hitting_scan.py` → `outputs/01_n21_hitting_scan.json` | MITM10+11 n21 D-trie; 9 bases +9 triangular shears; R2/Rphi/R_J/R_full; minima |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff

- **No R2/Rphi≤0** among 18 n21 planes; no drop below n9 baselines.
- **min R2 `+.050201623218`** (`n9best⊕2·n6R2min`); **min R_phi
  `+1.011856245252`** (`n9Rphimin²⊕line`); all blocks/additivity positive.
- Coverage 18 structured planes; no full greedy F7^7 cover scan; no exact
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
