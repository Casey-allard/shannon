# c7-e-w2 — Phase 33: robust 3-moment/Gaussian G3 envelope on crystals

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-167`) |
| Target | verify Chebyshev/Hermite two-point G3 formula; raw vs conservative G3_adj; evaluate all crystals; seek universal positive margin or failure |
| Status | **G3 formula verified; all tested crystals pass `R_J+ΣG3_adj>0`** — n9 baseline raw `ΣG3=.027085087272`, w5 dual-adjusted `ΣG3_adj=.0270850523742`, `R_J+ΣG3_adj=.006262482274>0`, `c3=.000695831364>0`. No universal all-crystal proof; all 7 tested crystals positive with conservative tolerance; no R2/Rphi counterexample. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/01_g3_crystals.py`, `outputs/01_g3_crystals.json` |

---

## 0. G3 derivation / verification

`Y=−ln C∈[0,L3]`, `L3=ln3`, `g=μ+ln E[e^{-Y}]`, moments `μ,v,m3`,
central third `κ3=m3−3μ(μ²+v)+2μ³`, skew `γ=κ3/v^{3/2}`.
The extended Chebyshev system `{1,y,y²,y³,e^{-y}}` has Wronskian
`12e^{-y}>0`, and minimizer is the two-point **Gaussian** law with same
first three moments. With `p=(1−γ/√(γ²+4))/2` (weight at upper node):
```
d=sqrt(v/(p(1-p))),  a=mu-p d,  b=mu+(1-p)d,
G3(mu,v,gamma)=mu+ln[(1-p)e^{-a}+p e^{-b}]
```
valid when `0≤a<b≤L3`; the cubic Hermite interpolant `q` to `e^{-y}` at
`a,b` has `f−q=e^{-ξ}(y-a)²(y-b)²/24≥0` since `f^{(4)}=e^{-y}>0`, so
`G3≤g` is rigorous given the moments. For `v=0`, `G3=0`. When nodes leave
`[0,L3]`, boundary principal representations are needed; our script falls
back to valid `G2(L3)` for those levels (flagged `nodes_inside=false`).

## 1. n9 baseline verification (w3/w5 values)

Per-level moments/distributions from Phase32; `R_J=−.020822570100`,
actual `Σg=.027113328867`; raw formula reproduces w3 exact
`ΣG3=.02708508727193` (to ~1e−14). w5 conservative dual-adjusted per-level
values:
`[0,.002319426185,.017264753809,.000726511930,0,.006774360450,0,0,0]`,
sum **`.0270850523742066`**; `R_J+ΣG3_adj=**.00626248227448>0**`,
`c3=**.0006958313638**`. **PASS** `ΣG3_adj≥−R_J`. Raw w3
`R_J+ΣG3=.006262517172>0`, `c3=.000695835241`.
(Our uniform 1e−8/active-level deduction gives `Σ=.027085047272`,
`R_J+=.006262477172`, `c3=.000695830796`, also positive; slightly more
conservative than w5's per-level dual slack subtraction.)

## 2. All crystals (raw and conservative G3)

Using per-level joint `C`/support distributions (Phase32 `05_support_conditioned`
data), formula `G3`; our conservative adj subtracts `1e−8` per active
(`v>0`) level; w5 dual-adj baseline shown separately.

| crystal | n | D | raw `ΣG3` | conservative `ΣG3_adj` | `R_J` | `R_J+ΣG3_adj` | nodes outside |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| H n3 | 3 | 3 | 0 | 0 | +.08125121 | **+.08125121** | none |
| n6 lead K | 6 | 13 | .0845768576 | .0845768276 | +.10564877 | **+.19022559** | none |
| n6 K* | 6 | 11 | .0511452279 | .0511451979 | −.02039812 | **+.03074708** | none |
| n9 best-R2 shear | 9 | 39 | .0270850873 | .0270850473 | −.02082257 | **+.00626248** | none |
| n12 K*⊕K* | 12 | 121 | .1022904559 | .1022903959 | −.04079624 | **+.06149416** | none |
| n15 K*⊕n9shear | 15 | 429 | .0782303152* | .0782302352* | −.04122069 | **+.03700955** | level10 fallback G2 |
| n15 lead⊕n9shear | 15 | 507 | .1116619449 | .1116618749 | +.08482620 | **+.19648807** | none |

`*` n15 K*⊕n9shear level10 has Gaussian nodes outside `[0,L3]`; raw sum
uses valid `G2(L3)` fallback there (flagged in JSON); conservative
`R_J+` still positive `.03700955`. All other levels have nodes inside
`[0,L3]`. Full per-level μ,v,κ3,γ,a,b,p,nodes_inside,loss are in
`outputs/01_g3_crystals.json`.

- **Worst tested margin:** n9 baseline `R_J+ΣG3_adj=.00626248` (c3
  `.00069583` per level), positivity survives conservative adjustment.
- **G3 captures 99.896% of actual Σg at baseline** (shortfall
  `.0000282416` vs actual gap); full R2 certification via G3 alone is short
  by that amount, but simple positivity `R_J+ΣG3>0` is certified.
- **No universal moment-only proof:** G3 is not jointly convex in
  `(μ,v,γ)`; node feasibility may fail at arbitrary crystals (observed at
  one n15 level); a uniform all-n/all-crystal positive margin remains open.
  Tested 7 crystals all pass after conservative adjustment; no failure
  found. No R2/Rphi counterexample; no exact algebraic/rational interval
  certificate; no unconditional Theta claim; EOH out of scope; corridor
  unchanged.

## 3. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase33/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_g3_crystals.py
```

| file | content |
| :--- | :--- |
| `scripts/01_g3_crystals.py` → `outputs/01_g3_crystals.json` | Hermite two-point G3 formula; per-level moments/skew/nodes/G3 raw/adj; all 7 crystals sums/margins |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 4. Handoff

- **Baseline n9 verified:** raw w3 `ΣG3=.027085087272`, w5 dual-adj
  `ΣG3_adj=.0270850523742`; `R_J+ΣG3_adj=.006262482274>0`, c3
  `.000695831364>0`; `ΣG3_adj≥−R_J` PASS.
- **All 7 crystals pass conservative `R_J+ΣG3_adj>0`** (min n9 `.00626248`);
  n15 K*⊕n9shear has one node-outside level using valid G2 fallback and
  still passes `.03700955`; details JSON.
- No universal distribution-free/moment-only positive-margin proof found;
  G3 nonconvex in moments and node-feasibility can fail; no counterexample
  to R2/Rphi; no exact global certificate; no unconditional Theta claim; EOH
  out of scope; corridor unchanged.
