# c7-e-w5 — Phase 36: independent n21 D-trie direct sums; all R2/Rφ positive, none beat n9; H−L=14ln7−21lnθ=2.0582424476

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-176`. **Harness PASS 3/3** (`outputs/ptc_phase36_report.json/.txt`).

## Independent n21 D-trie direct sums
D built as Cartesian products of component box sets; leaf weights `u1^wt/Z`; node masses; `R2=ΣE[−lnC_i]−Ea ln1/u`, `R_phi=ΣEφ(C_i)−Ea ln1/u`. All rank7, D orthogonal, `m=Z/7^14=θ^−21` error `<1e−11`.

| K (n=21) | D | R2 | R_phi | R_J | R_full |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **n9best²⊕line** | 4563 | **.093832728623** | **1.185353812532** | .039606070889 | .087602780826 |
| K6³⊕line | 6591 | **.652011630167** | **1.138950814632** | .398197511787 | −.114789791366 |
| K*³⊕line | 3993 | **.173492535014** | **1.137074398372** | .020056851209 | .225764544324 |
| **n12K*K*⊕n9best** | 4719 | **.067784974717** | **1.172820731735** | −.061618810019 | .099518007026 |
| **n9best+2×n6bestR2** | 4719 | **.050201623218** | **1.171275675179** | −.015467806188 | .099518007026 |
| H-line^7 | 2187 | **.568758477621** | **1.067434640676** | .568758477621 | .568758477621 |

Tensor additivity exact. n9best+2×n6bestR2 rows `[[2,5,5,1,0,4],[4,1,5,5,6,1]]` at offsets9,15 independently verified R2 `.050201623218`, Rphi1.171275675179, D4719. **All R2/R_phi positive; min tested R2 `.050201623218 >> n9 .006290758767` — no further drop below n9.** D-trie cost <0.2s each.

## H−L n21
`H(p)−L21=ln7^14−21lnθ=14ln7−21lnθ=2.058242447593` positive =7×n3 `.294034635370`; all direct-sum R_phi≤H−L.

## Phase-36 audit
- **w2 `01_n21_hitting_scan.json` (current 18 planes):** **min R2 `.050201623218`** at `n9_n6R2min2` = n9best+2×n6bestR2 (independently reproduced `.050201623218`, Rphi1.171275675179, D4719); earlier 17-plane run min `.067784974717` superseded. min R_phi `1.011856245252` at `n9rphi2_line`; min R_J `−.061618810019`; min R_full `−.987104745035` at `shear_kstar3_line_2`; **any_R2_le_0=False, any_Rphi_le_0=False**; Hcube range3993–9591. No R2/Rphi≤0; no drop below n9.
- **w3 `01_n21_theory.json`:** PG(6,7)=137257 points/823542 nonzero vectors, K⊥=7^14=678223072849; H−L matches; direct sums n9best²⊕line `.093832728623`, K*³⊕line `.173492535014`, K6³⊕line `.652011630167` match ours. **FLAG:** w3 lists `n12KstarKstar+n9best` R2 `.050201623218` and equates it to `n9best+2*n6R2min`; this is **wrong/mislabeled** for n12K*K*⊕n9best: n12 K*⊕K* R2 `.061494216` + n9 `.006290759` = **`.067784975`** (D121×39=4719), matching w2 and our evaluator. `.050201623218` is valid at n9best+2×n6bestR2 (independently reproduced); w3 theory wrongly equates the two. Other w3 direct sums/counts match. No all-n proof; theory qualitative.
- **w4 `hitting7d_n21.json` + log:** delivered 6 direct-sum rows (shears omitted at deadline); values match ours (`n9best²⊕line .093832729`, `n12K*K*⊕n9best .067784975`, `n9+K*² .067784975`, `n18+line .093832729`, `n15(K*+n9)+K* .067784975`, `K*³⊕line .173492535`); min R2 `.067784975`, min Rφ `1.137074398`; no drop/negative; no shears.
- **w1:** no new n21-specific JSON output at audit run; old outputs only; no w1 n21 claims accepted.
- **No R2/R_phi≤0** in our five direct sums, w2 17 planes, w4 log; no drop below n9; w3 mislabel flagged; no general n21 shear/exhaustive negative; no all-n proof; R_J/R_full positivity already refuted; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase36_harness.py`.
