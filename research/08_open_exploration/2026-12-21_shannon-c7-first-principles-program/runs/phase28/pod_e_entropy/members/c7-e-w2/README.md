# c7-e-w2 — Phase 28: n9 3D hitting-plane scan — R2/R_phi stay positive; R_J and R_full can be negative

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-152`) |
| Target | search/construct many 3D hitting `K≤F7^9` (not only direct sums); evaluate uniform `K⊥` `R2,R_phi` via D-trie; seek negative values |
| Status | **negative for R2/R_phi** — 5,064 hitting planes scanned; min `R2=+.0168677472`, min `R_phi=+.4326827373`; no `R2≤0`/`R_phi≤0`. But `R_J` negative at min-R2 plane (`−.0003156820`) and `R_full` negative (min `−.0771771448`); R2/Rphi not refuted. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_n9_hitting_scan.py`, `outputs/01_n9_hitting_scan.json` |

---

## 0. Column-cover representation / generation

A 3D subspace `K≤F7^9` is represented by 9 column functionals
`c_i∈F7^3`: `K={ (x·c_1,…,x·c_9): x∈F7^3 }`. Hitting `{3,4}` means every
nonzero `x∈F7^3` has some `i` with `x·c_i∈{3,4}`; i.e. the 9 column masks
cover all 342 nonzero `x` (bitset cover). `H=K⊥={y:Σ_i y_i c_i=0}`,
size `7^6=117649`; `H∩{0,±1}^9` enumerated by D-trie/bit mask
(size 27–43 per sampled K); uniform `p` on `H` is a u1 face global minimizer
(`K⊂A9`).

Generated:
- **64 distinct direct-sum column reps** from three n3 stable-line blocks
  (all 8³=512 choices deduped by sorted column tuple; coordinate perms/GL2
  reps, not signed-perm orbit quotient);
- **5,000 greedy random covers** (randomized set cover over the 342 column
  masks; padded to 9 columns; rank3 check) → **5,064 distinct hitting planes**
  (sorted column multiset keys; not complete orbit enumeration).
- For each: `H∩cube`; row weights `q_h∝u1^{wt(h)}`; sequential `C_i` via
  prefix recursion; `E[a]`, `Λ`, target, `C_full`, `R_full`, `R_J`, `R2`,
  `R_phi`; actual `H−L=ln117649−9lnθ=.8821039061`.

## 1. Results

- **No `R2≤0` or `R_phi≤0`** among 5,064 planes
  (`any_R2_le_0=false`, `any_Rphi_le_0=false`).
- **min R2 = `+.016867747180`** at columns
  `[(4,1,1),(2,4,4),(6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)]`:
  `Hcube_size=39`, wt counts `{0:1,3:2,4:4,5:6,6:4,7:10,8:10,9:2}`,
  `E[a]=2.801243956`, `Λ=.311249328`, target=`1.649547815`,
  `R2=.016867747`, `R_phi=.519132699`, `R_full=.003175785`,
  **`R_J=−.000315682`** (negative at the same plane; R2 still positive).
- **min R_phi = `+.432682737283`** at columns
  `[(5,3,1),(6,5,4),(3,6,2),(5,0,3),(1,3,0),(1,4,4),(6,2,0),(3,0,1),(2,0,0)]`:
  `Hcube_size=41`, `R2=.187077158`, `R_J=.137854739`,
  `R_full=.001273647`.
- **R_full can be negative:** `any_Rfull_le_0=true`; min
  `R_full=−.077177144824` at a plane with `Hcube_size=43`, `R2=.424640251`,
  `R_J=.309302366`, `R_phi=.680414990`.
- **R_J negative at min-R2 plane** (`−.000315682`); overall `any_RJ_le_0=true`.
  Thus n9 hitting planes also refute R_J positivity (n6 Phase 27 already had
  `R_J=−.020398`); R2 and R_phi remain positive on all sampled planes.
- Direct-sum subset (64 reps) is positive; the minima above come from
  coupled greedy planes, not direct sums.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase28/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_n9_hitting_scan.py
```

| file | content |
| :--- | :--- |
| `scripts/01_n9_hitting_scan.py` → `outputs/01_n9_hitting_scan.json` | column-cover generation (64 direct sums +5000 greedy), D-trie H∩cube, R2/R_phi/R_J/R_full stats for 5064 planes, minima/examples |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff

- **R2/R_phi still positive on all 5,064 n9 hitting planes:** min
  `R2=+.0168677472` (new lower than n6 min .021955, positive), min
  `R_phi=+.4326827373`; no negative beyond R_J/R_full.
- **R_J negative at min-R2 plane** `−.000315682`; `R_full` min
  `−.077177145`; these confirm R_J/R_full failures on n9 face candidates
  while R2/R_phi survive.
- Scan is 5,064 distinct sorted-column reps (64 direct sums +5000 greedy
  covers); **not orbit-exhaustive** and not random-uniform over all 3D K;
  no exact algebraic certificate; no n12 scan; no unconditional Theta claim;
  EOH out of scope; corridor unchanged.
