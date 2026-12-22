# c7-e-w5 — Phase 33: base G2 short; barG crystal-specific closes n9 but distribution-free worst = G2; Hermite G3 local certifies n9

**Member:** `c7-e-w5`, timeline `tree-6be26c8968d658d3`, task `task-167`. **Harness PASS 2/2** (`outputs/ptc_phase33_report.json/.txt`).

## Independent n9 per-level recomputation
`Y_i=−ln C_i`; `g_i=μ_i+ln EC_i`; `Σg=.027113328867`; `R_J=−.020822570100`, `R2=.006290758767`.

| i | μ | v | c3 | g | G2(ln3) | barG_actual | G3_raw | G3_adj |
| :-: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .430449407 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2 | .201015804 | .004798711 | +.000480695 | .002319437 | .001819287 | .002319437 | .002319437 | .002319427 |
| 3 | .510114941 | .029922283 | −.012927570 | .017281464 | .012555849 | .017281464 | .017264762 | .017264752 |
| 4 | .200706920 | .001457489 | +.000012313 | .000726528 | .000552130 | .000723916 | .000726521 | .000726511 |
| 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 6 | .313551502 | .012613254 | −.002744899 | .006785900 | .004951196 | .006785900 | .006774367 | .006774357 |
| 7–9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

**Base G2:** Σ=.019878462865947; shortfall vs −R_J `.020822570099733` is **.000944107234**; `R_J+ΣG2=−.000944107234<0`.
**barG_actual:** Σ=.027110716433; `R_J+Σ=.006288146333>0` (crystal-specific support classes).
**Distribution-free barG worst-case:** adversary tags **all prefixes support size3** and uses two-point `{a,b}` (2-point Gauss/Hermite nodes matching μ,v,m3; a,b∈[0,ln3], realizable by 3-symbol q). Then all mass is in the s=3 class and **barG=G2**; Σworst=.019878462866, `R_J+worst=−.000944107234<0`. Thus no distribution-free barG improvement over G2; barG_good is crystal-specific (uses actual support-class masses/moments).
**Hermite two-node G3:** p=(1−γ/√(γ²+4))/2, d=√(v/(p(1−p))), a=μ−pd, b=μ+(1−p)d; cubic Hermite interpolant of e^{−y} at a,b with matching f,f' satisfies q(y)≤e^{−y} (f⁗>0), and E q uses moments up to m3; G3=μ+ln[(1−p)e^{−a}+p e^{−b}]. Independent: raw per-level [0,.002319437,.017264762,.000726521,0,.006774367,0,0,0], **Σ=.027085087272**; `R_J+Σ=.006262517172>0`. Conservative adjustment −1e-8 per non-det level: **Σ=.027085047272**, `R_J+=.006262477172>0`; capture vs R2=.006290758767 is 99.55%. All nodes inside [0,ln3]; Hermite cubic≤e^{−y} checked on 2001-grid; two-point matches μ,v,m3; actual g≥G3. Hankel `H0`, `H1`, `L H0−H1` all PSD (positive eigenvalues) at every non-det level.

## Phase-33 audit
- **w1 `barG_worstcase.json`:** sum_G2 `.019878462865947`, sum_barG_actual `.027110716433221`, sum_barG_worst `.019878462865947`, `RJ_plus_barG_worst=−.000944107234<0`; matches ours; adversary all-support3 matching μ,v,m3 via Gauss2 nodes; note distribution-free barG cannot exceed G2; actual crystal barG positive.
- **w2 `01_g3_crystals.json`:** 7 crystals; all `R_J+sum_G3_adj>0` (H .081251, n6 lead .190226, n6 K* .030747, n9best .006262, n12 K*K* .061494, n15 K*+n9 .037010, n15 K+n9 .196488). n9 raw Σ=.027085087272 (matches our Hermite exactly); w2 adj Σ=.027085047272, `RJ+raw=.006262517172`, `RJ+adj=.006262477172`. **One n15 level (level10 in K*+n9) has Hermite nodes outside [0,ln3]; w2 flags `nodes_outside_levels=[10]` and uses fallback; flagged, no counterexample.** No crystal has negative G3 lower.
- **w3 `01_distribution_free.json`:** all-support3 obstruction: `worst_case_barG_all_s3_sum=.019878462866` (matches G2), `RJ+sumG2=−.000944107<0`; actual barG `.027110716433`; G3adj R2 lower **`.006262482274`** (Σ=.027085052374), c3 `.000695831364`, capture `.9955050743`; differs from w2 adj/ours by ~5e−9 (tolerance/rounding convention; all positive). No universal constant: constant/degenerate Y gives G3=0; G3 is local moment-conditional.
- **w4:** only partial `adversarial_barG.log` (one line level1 adv_min 0; no JSON, lead reports overflow crash). No w4 results accepted; w1/w2/w3 cover adverse barG and G3.
- **Conclusion:** s=3 adversary collapses distribution-free barG to G2<need; Hermite G3 valid local n9 and all 7 w2 crystals; barG_actual crystal-specific; no all-n or distribution-free universal positive constant proved; no R2 counterexample; no unconditional Θ claim; corridor unchanged; EOH out of scope.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase33_harness.py` (stdlib+numpy).
