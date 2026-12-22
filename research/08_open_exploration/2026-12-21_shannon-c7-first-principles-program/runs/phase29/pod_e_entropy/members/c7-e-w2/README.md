# c7-e-w2 — Phase 29: n12 4D hitting-plane scan — R2/R_phi remain positive

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-153`) |
| Target | construct/search 4D hitting `K≤F7^12` via shears/twists and greedy column covers; evaluate uniform `K⊥` `R2,R_phi` via n12 D-trie; seek ≤0 |
| Status | **negative for R2/R_phi** — expanded scan **712 planes**: `any_R2_le_0=false`, `any_Rphi_le_0=false`; min `R2=+.06149421595` at `K*⊕K*`; min `R_phi=+.61607142276` at a greedy plane (initial 132-plane snapshot had min R_phi `.65638915695` at `K*⊕K*`); min `R_J=−.04079623992` at `K*⊕K*`; min `R_full=−.27455807979` at `greedy_66`; no R2/Rphi counterexample |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_n12_hitting_scan.py`, `outputs/01_n12_hitting_scan.json` |

---

## 0. Construction / evaluator

A 4D `K≤F7^12` is represented by 12 columns `c_i∈F7^4`;
`H=K⊥` size `7^8=5,764,801`. D-trie:
`D=H∩{0,±1}^12` from 3^12=531,441 vectors filtered by `h·C=0` mod7;
row weights `q_h∝u1^{wt(h)}`; sequential prefix recursion for `C_i`;
`E[a]`, target `=E[a]ln(1/u1)`, `R2=ΣE[−ln C_i]−target`,
`R_phi=ΣEφ(C_i)−target`, `R_J`, `R_full`; actual
`H−L=8ln7−12lnθ=1.17613854148`.

Generated **712 distinct plane reps**:
- 4 direct sums from n6 planes: `lead⊕lead`, `K*⊕K*`, `lead⊕K*`, `K*⊕lead`;
- 8 `Pod S n9 shear ⊕ n3 stable line` planes, shear rows
  `(4,5,0,2,5,1,1,0,0)`, `(5,3,4,5,5,6,6,1,1)`, `(0,0,0,0,0,0,1,2,3)`;
- 700 greedy random column covers of `F7^4\{0}` (12 columns covering all
  2400 nonzero x via `x·c_i∈{3,4}`, rank4; padded; sorted-column keys,
  not signed-permutation orbit quotient).
`Hcube_size` range **103–171**; exact timings ~32 s for 712 planes.

## 1. Minima / results

- **No `R2≤0`, no `R_phi≤0`:** `any_R2_le_0=false`, `any_Rphi_le_0=false`.
- **min R2 = `+.061494215950`** at **`K*⊕K*`** (columns
  `[(4,4,0,0),(2,3,0,0),(1,1,0,0),(4,1,0,0),(3,0,0,0),(0,2,0,0),(0,0,4,4),(0,0,2,3),(0,0,1,1),(0,0,4,1),(0,0,3,0),(0,0,0,2)]`):
  `Hcube_size=121`, `E[a]=3.5407831152`, `Λ=.2950652596`,
  target `2.0850347717`, `EC` repeated first-block `[.734697,.737685,.692843,.958264,1,1]`,
  `R2=.061494216`, `R_J=−.040796240`, `R_phi=.656389157`,
  `R_full=.096342222`.
- **min R_phi = `+.616071422755`** at greedy plane columns
  `[(2,6,2,3),(3,2,3,1),(1,3,1,5),(2,0,6,2),(1,5,2,3),(3,5,1,5),(2,5,1,0),(4,2,5,1),(1,0,1,6),(5,6,6,5),(4,5,5,6),(2,2,6,1)]`:
  `Hcube_size=123`, `R2=.278943577`, `R_J=.218101081`,
  `R_phi=.616071423`, `R_full=.082524858`.
  *Lead snapshot note:* the first 132-plane run (before expanding greedy
  covers) had min R_phi `.656389157` at `K*⊕K*`; the expanded 712-plane run
  found the lower greedy value `.616071423`, still positive.
- **min R_J = `−.04079623992`** at `K*⊕K*` (same min-R2 plane);
  `any_RJ_le_0=true` (R_J already refuted at n6/n9).
- **min R_full = `−.27455807979`** at greedy plane (tag `greedy_66` in
  JSON), columns begin `[(3,5,0,1),(2,1,0,3),...]`; `any_Rfull_le_0=true`;
  `R2=.657937526`, `R_J=.482522571`, `R_phi=.982157960` at that plane.
- Direct sums/shear9 are positive; min R2 `.061494` is K*⊕K*; no R2/Rphi
  negative found.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase29/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_n12_hitting_scan.py
```

| file | content |
| :--- | :--- |
| `scripts/01_n12_hitting_scan.py` → `outputs/01_n12_hitting_scan.json` | n12 D-trie, 4 direct sums +8 n9shear⊕line +700 greedy col covers; R2/R_phi/R_J/R_full minima/examples |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff

- **R2/R_phi positive on all 712 n12 hitting planes:** min `R2=+.06149421595`
  at `K*⊕K*`; min `R_phi=+.61607142276` at greedy (initial 132 snapshot
  `.65638915695` K*⊕K*); no `R2≤0`/`R_phi≤0`.
- **R_J min `−.04079623992` at K*⊕K*; R_full min `−.27455807979` at
  greedy_66;** both bounds already known nonpositive at n6/n9; R2/Rphi
  remain the live positive bounds.
- Coverage 712 distinct sorted-column reps: 4 direct6 +8 shear9⊕line +700
  greedy covers, Hcube 103–171; not orbit-exhaustive; no exact algebraic
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.
