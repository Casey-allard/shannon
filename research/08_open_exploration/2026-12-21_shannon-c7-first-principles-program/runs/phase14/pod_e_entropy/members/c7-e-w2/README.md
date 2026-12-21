# c7-e-w2 — Phase 14: sequential conditional entropy / `R_phi` search — all positive (no `R_phi≤0`)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-112`) |
| Target | search `R_phi=Σ_i E φ(C_i)−nΛ_n ln(1/s)≤0` on additional u1-face vertices/LP points, mixtures, products, and s=.6 candidates S62,S65,p*, n2 S20 |
| Status | **negative-coverage** — `R_phi>0` for all 76 tested points; no `R_phi≤0`; minimum overall `+.15249066` at n=3 hyperplane (u1); min per n: n1 `+.32795693`(p1), n2 `+.35922273`(S20 at s=.6), n3 `+.15249066`(hyperplane u1) |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_rphi_search.py`, `outputs/01_rphi_search.json` |

---

## 0. Implementation check against lead pilot

Sequential conditional rows computed from full `K_x(y)=p_yW_xy/m_n`:
for each x, prefix `y_{<i}` probability = sum of row over prefix; conditional
`q_i(y_i|x,y_{<i}) = group/total`; `C_i=Σ q_i²`; `φ(C)` by enumerating
two-level 7-symbol minimizers (`m≤7`, `k` atoms at `b>a`, `m−k` at `a`);
`R_phi=Σ_i E φ(C_i)−nΛln(1/s)`. Chain-rule `EH=Σ_i E H(q_i)` and
`gap=EH−target` verified.

All lead-pilot values reproduced to ~1e−9 (natural logs):
p1 `Ephi=.46581743 target=.13786050 R=.32795693 EH=.46623639 gap=.32837590`;
p2 `.66020421/.22851886/.43168535/.67652935/.44801049`;
p1² `.93163486/.27572100/.65591386/.93247279/.65675179`;
p1³ `1.39745229/.41358149/.98387080/1.39870918/.98512769`;
p1⊗p2 `1.12602164/.36637936/.75964228/1.14276574/.77638639`;
H n3 `Ephi=.60252771 target=.45003705 R=.15249066 EH=.74407168 gap=.29403464`;
uniform n1 `R=.73993289`, n2 `1.47986578`, n3 `2.21979867`.

---

## 1. Search results: 76 points, all `R_phi>0`

| point | n | s | `Ephi` | target `nΛln(1/s)` | `R_phi` | `R_phi/n` | `EH` | `gap=EH−target` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| hyperplane n3 | 3 | u1 | .60252771 | .45003705 | **+.15249066** | +.05083022 | .74407168 | .29403464 |
| p1 | 1 | u1 | .46581743 | .13786050 | +.32795693 | +.32795693 | .46623639 | .32837590 |
| p2 | 2 | u1 | .66020421 | .22851886 | +.43168535 | +.21584268 | .67652935 | .44801049 |
| p1² | 2 | u1 | .93163486 | .27572100 | +.65591386 | +.32795693 | .93247279 | .65675179 |
| p1³ | 3 | u1 | 1.39745229 | .41358149 | +.98387080 | +.32795693 | 1.39870918 | .98512769 |
| p1⊗p2 | 3 | u1 | 1.12602164 | .36637936 | +.75964228 | +.25321409 | 1.14276574 | .77638639 |
| S62 | 3 | .6 | .66529914 | .25781851 | +.40748063 | +.13582688 | .67685482 | .41903631 |
| S65 | 3 | .6 | .70813756 | .26848756 | +.43965000 | +.14655000 | .71848292 | .44999536 |
| p* | 3 | .6 | .68173771 | .19864022 | +.48309750 | +.16103250 | .68701083 | .48837061 |
| n2 S20 | 2 | .6 | .51237272 | .15314999 | +.35922273 | +.17961136 | .51622035 | .36307036 |
| uniform n3 | 3 | u1 | 3.14910785 | .92930918 | +2.21979867 | +.73993289 | 3.16925396 | 2.23994478 |

Additional tested points (all positive):
- n=2: 30 random LP vertices (`n2_LP_*`) and 10 random convex mixtures of
  p2/p1²/LP vertices; all `R_phi>0`; the minimum over n2 is S20 at s=.6
  `+.35922273`; among u1 n2 points the minimum is p2 `+.43168535`.
- n=3: 15 random LP vertices (`n3_LP_*`) and 8 random convex mixtures of
  p1³,p1⊗p2,H,LP vertices; all `R_phi>0`; minimum over n3 is H at u1
  `+.15249066`; minimum over s=.6 n3 is S62 `+.40748063`.
- n=1: p1 and uniform n1 (all positive).
- Products computed: p1², p1³, p1⊗p2. (H×H n6, p1⁴, p2² were not recomputed
  in full here; by q product factorization/lead pilot R_phi(H×H)=2R_phi(H)
  positive `+.30498133`; covered as expected, not claimed as computed.)
- S62/S65/KTT: distributions reconstructed by solving `W_SS p=m1` on the
  known supports at s=.6 (positive solutions, residuals small); p* from
  phase9 `n3_minimizers` grid s=.6; n2 S20 from phase0 `n2_minimizers` s=.6.

## 2. Per-level / scalar quantities

For each evaluated point the JSON stores `E_C_levels`, `Ephi_levels`,
`EH_levels`, `C_ranges`, `min_Hq_level`, `max_Hq_level`, support size, and
the chain-rule values. `φ(C)` was computed by exact enumeration of all
two-valued 7-symbol minimizer candidates; `φ(C)≥−ln C` and `φ(C)≥1−C` hold.
No point has `R_phi≤0`; hence this wildcard does not die at tested points.
Uniform/H-type points have larger scalar loss `EH−Ephi` (e.g. H n3
`.1415`, uniform n3 `.0201`), while p1/p1³ loss is tiny; R remains positive.

---

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase14/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_rphi_search.py
```

| file | content |
| :--- | :--- |
| `scripts/01_rphi_search.py` → `outputs/01_rphi_search.json` | 76-point `R_phi` search: vertices, LP samples, mixtures, products, s=.6 S62/S65/p*/S20; per-level C_i/H/φ data |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

## 4. Handoff to `c7-pod-e`

- **No `R_phi≤0` found** among 76 tested points (`any_R_le_0=false`).
- **Min overall:** n3 hyperplane u1 `R_phi=+.15249066` (`Ephi=.60252771`,
  target=.45003705, `R_phi/n=.05083022`, `EH=.74407168`, gap=.29403464).
  **Min per n:** n1 p1 `+.32795693`; n2 S20 s=.6 `+.35922273` (u1 min p2
  `+.43168535`); n3 hyperplane u1 `+.15249066` (s=.6 min S62 `+.40748063`).
- **s=.6:** S62 `+.40748063`, S65 `+.43965000`, p* `+.48309750`, n2 S20
  `+.35922273`; all positive. Lead pilot independently reproduced.
- Additional LP vertices/mixtures/products all positive; no negative point.
  This wildcard survives tested points (not a proof); true entropy gap remains
  `EH−target` positive; no unconditional Theta claim; EOH out of scope;
  corridor unchanged.
