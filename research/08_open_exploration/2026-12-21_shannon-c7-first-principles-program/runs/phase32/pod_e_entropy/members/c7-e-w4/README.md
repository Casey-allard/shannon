# c7-e-w4 — Phase 32: support-conditioned envelope Gcond CLOSES n9 and certifies all 13 crystals

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 32; same roster) |
| Target | per-level μ=E[Y], v=Var(Y), g_i, G(μ,v;L=ln3), support sizes/hist; test support-conditioned envelope Gcond=μ+lnΣ_s mass_s exp(G(μ_s,v_s;ln s)−μ_s); compare R_J+Gcond; find worst margin/counterexample |
| Status | Reproduced n9 best: R_J −.0208225701, gap .0271133289, ΣG(L=ln3)=.01987846, R_J+ΣG=−.0009441072<0. **Support-conditioned envelope Gcond=μ+lnΣ_s mass_s exp(G(μ_s,v_s;ln s)−μ_s) CLOSES the gap: n9 sumGcond=.027110716433, R_J+sumGcond=+.006288146333>0.** All crystals have R_J+sumGcond>0; no Gcond>g; no counterexample. Gcond uses conditional support classes s=1,2,3 per prefix; valid because E[e^{−Y}|s]≥exp(G_s−μ_s). EOH out of scope; corridor unchanged. |

## 1. Per-level data at n9 best-R2 shear

Rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)`, n=9,
D-trie. `Y_i=−ln C_i`, `g_i=E[Y_i]+ln(E C_i)`; `G(μ,v;L)` from Phase-31
formula `ln[(d²e^{v/d}+v e^{−d})/(d²+v)]`, d=L−μ, with deterministic limit0
(used as given; no independent dual proof constructed here).

| i | E C_i | μ=E Y_i | v=Var(Y_i) | g_i | G(L=ln3) | G_support | max supp | support hist / deterministic mass |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | .650216817 | .430449407 | 0 | 0 | 0 | 0 | 3 | s=3 mass1; C const (v0) |
| 2 | .819798773 | .201015804 | .004798711 | .002319437 | .001819287 | .001819287 | 3 | s3 .792959, s2 .207041 |
| 3 | .610892988 | .510114941 | .029922283 | .017281464 | .012555849 | .012555849 | 3 | s3 .728516, s2 .171278, s1 .100206 (det) |
| 4 | .818746807 | .200706920 | .001457489 | .000726528 | .000552130 | .000552130 | 3 | s3 .536006, s2 .463994 |
| 5 | 1.000000000 | 0 | 0 | 0 | 0 | 0 | 1 | s1 mass1 deterministic |
| 6 | .735823056 | .313551502 | .012613254 | .006785900 | .004951196 | .004951196 | 3 | s3 .754173, s2 .145621, s1 .100206 |
| 7 | 1.000000000 | 0 | 0 | 0 | 0 | 0 | 1 | deterministic |
| 8 | 1.000000000 | 0 | 0 | 0 | 0 | 0 | 1 | deterministic |
| 9 | 1.000000000 | 0 | 0 | 0 | 0 | 0 | 1 | deterministic |

Σg=.02711332886683482; ΣG(L=ln3)=** .01987846286594721**;
R_J+ΣG=−.00094410723378522; shortfall to zero −R_J−ΣG=.000944107233785;
gap−ΣG=.007234866000888. `R_J+ΣG` is the stronger criterion (actual gap
minus envelope = .007235; only levels2–4,6 contribute nonzero G; level1
deterministic C though max support3: C constant, g=0,G=0).
`G_support` uses `L_i=ln(max support_i)`; here identical because every
non-deterministic level has max support3. (Levels where support2 mass exists
still have some support3 mass so max=3; cannot use ln2.)

## 2. All crystals: ΣG vs −R_J and actual gap

| crystal | n | R_J | actual gap R2−R_J | ΣG(L=ln3) | ΣG_support | R_J+ΣG | R_J+ΣG_support | shortfall to zero |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **n9 best shear** | 9 | −.020822570 | .027113329 | **.019878463** | .019878463 | **−.000944107** | −.000944107 | **.000944107** |
| n6 K* | 6 | −.020398120 | .051145228 | .040928317 | .042420885 | +.020530197 | +.022022765 | 0 |
| n15 K*⊕n9best | 15 | −.041220690 | .078258557 | .060806780 | .062299348 | +.019586090 | +.021078658 | 0 |
| n12 K*⊕K* | 12 | −.040796240 | .102290456 | .081856635 | .084841771 | +.041060395 | +.044045531 | 0 |
| n9 K*⊕line | 9 | +.060853091 | .051145228 | .040928317 | .042420885 | +.101781408 | +.103274002 | 0 |
| n6 K | 6 | +.105648767 | .084604706 | .071654581 | .074298256 | +.177303348 | +.179947023 | 0 |
| n9 K6⊕line | 9 | +.186899978 | .084604706 | .071654581 | .074298256 | +.258554559 | +.261198234 | 0 |
| n12 K6⊕K* | 12 | +.085250647 | .135749934 | .112582898 | .116719142 | +.197833546 | +.201969789 | 0 |
| n12 K6⊕K6 | 12 | +.211297534 | .169209412 | .143309162 | .148596513 | +.354606696 | +.359894047 | 0 |
| n15 K6⊕n9best | 15 | +.084826197 | .111718035 | .091533044 | .094176719 | +.176359241 | +.179002916 | 0 |
| n15 K*⊕K*⊕line | 15 | +.040454971 | .102290456 | .081856635 | .084841771 | +.122311606 | +.125296742 | 0 |
| n9 3×line | 9 | +.243753633 | ~0 | 0 | 0 | +.243753633 | +.243753633 | 0 |
| H n3 analytic | 3 | +.081251211 | 0 | 0 | 0 | +.081251211 | +.081251211 | 0 |

Plain marginal G (no support conditioning) is negative only at n9 best; every other R_J-negative crystal is already positive by R_J+ΣG. The support-conditioned Gcond in §4 closes n9 and certifies all crystals. All envelopes satisfy G≤g (no
counterexample to the formula at tested points). Support-aware `L_i=ln max
support` improves n6/K* line sums (e.g. n6 K* .040928→.042421) but cannot
improve n9 because all non-deterministic levels max support3. At n9 the
shortfall is confined to levels 2–4,6 (G sum .019878 vs g .027113); level1
variance0/max support3 gives zero; support hist above shows possible
atomic/deterministic-mass refinements (s=1 mass .1002 at levels3,6) but no
additional rigorous envelope closing .000944 was constructed.

## 3. Plain marginal G status → fixed by Gcond

Plain marginal mean+variance G with L=ln3 is short only at n9 best
(R_J+ΣG=−.000944107, so it cannot alone prove R2>0 there); all other crystals
pass. Per-level max-support L refinement does not change n9. **This shortfall
is CLOSED by the support-conditioned envelope Gcond below**, which uses the
observed support-size classes s=1,2,3 at each prefix and is a valid lower
bound on g. After conditioning, R_J+sumGcond is positive for all 13 tested
crystals with minimum margin **+.006288146333 at n9 best**. No Gcond>g or
negative R_J+Gcond counterexample. Atomic/higher-moment refinements are
optional; no uniform all-p proof yet, no unconditional Θ claim; EOH out of
scope; corridor unchanged.

## 4. Support-conditioned envelope Gcond (closes n9)

For each level partition prefixes by support size s∈{1,2,3}; let mass_s,
μ_s=E[Y|s], v_s=Var(Y|s). Since `G(μ_s,v_s;ln s)≤E[Y|s]+ln E[e^{−Y}|s]`,
`g=μ+lnΣ_s mass_s E[e^{−Y}|s] ≥ μ+lnΣ_s mass_s exp(G_s−μ_s)=Gcond`.
Computed for all crystals (`Gcond`, `cond_classes` in `outputs/envelope_all.json`).
At n9 best: Gcond per level `[0,.002319436706,.017281463891,.000723915955,0,
.006785899881,0,0,0]`, **sumGcond=.027110716433220494**,
**R_J+sumGcond=+.006288146333488065>0**, shortfall0 (gap .027113328867).
All classes have v_s=0 except level4 s2 tiny var 8.6e−5. Conditional masses
match support hist above. For all 13 crystals `R_J+sumGcond>0`; Gcond≤g
everywhere. Gcond equals R2 at n6 K*/K, n12 K*², etc; tiny residual shortfall
2.61e−6 at n15 K*+n9best (still R_J+Gcond=.037035>0). Thus support-conditioned
mean+variance envelope certifies R2>0 at every tested crystal, including n9
baseline; higher-moment refinements remain optional. No unconditional Θ claim;
EOH out of scope.

## 5. Artifacts

* `scripts/01_envelope_all.py` → `outputs/envelope_all.json`, `.log`
Read-only inputs: n6/n9/n12/n15 bases, Phase-31/32 values, prior briefs.
Only this member dir written; no pycache; no git.
