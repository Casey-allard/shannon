# Phase 75 / Pod S / worker `c7-s-w1` — NEW n24 record from CURRENT n21new(D7633)⊕L3

**Write scope:** only `runs/phase75/pod_s_spectral/w1_n24_build/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## HEADLINE — new n24 R_phi record

Independently constructed and validated **n24 = CURRENT n21new(D7633) ⊕ L3** (line row [0^21|1,2,3]). **R_phi=1.113170394695472**, **D=22899**, **rank8**, **hitting all5764800 nonzero coefficients bad0**, identity order, Z=10.509473441956603.
**Improves current n24 record 1.1169961080013877 by .0038257133059156.**
- **R2=.7010905112052273**; **R_J=.5174854656284005**; **R_full=−.412892279045729**; **E[a]=8.303733947128453**; **target=4.8897584096577775**; **C_full=.011368986302899894**.

## 1. Full K24 witness (identity order)

```
[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0,0,0,0]
[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0,0,0,0]
[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0,0,0,0]
[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1,0,0,0]
[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0,0,0]
[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4,0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0,0,0,0]
[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]
```
Equivalent construction: first7 rows = K21new rows padded with0,0,0; row8 [0^21 | 1,2,3].

## 2. Independent full-kernel validations

- **Factor n21new** independently verified with full-kernel MITM10+11 & full hitting823542 bad0: D=7633, Z=7.832192218161072, Rphi=.9606797317418145 (given .7418057; rounding), R2=.6198393001165234, RJ=.4362342545393334, Rfull=−.4941434901343835, Ea=7.5394859840172535, target=4.439721362652061, Cfull=.019340037063971798. Matches given values ~1e−14.
- L3 factor D=3, Z=1.3418303776543588, Rphi=.1524906629536505; all8 hitting line orbits equal (list in JSON).
- **Hitting K24**: full product hitting check over all coefficient tuples cA∈F7^7,cB∈F7: total7^8=5764801; **nonzero5764800 all hit bad0** (factor-exact outer OR; K24 block-diagonal). K21new itself full hitting823542 bad0 verified.
- **D full-kernel MITM split12+12**: D=22899, Z=10.509473441956603, direct p36 stats values above.
- **Independent full-kernel MITM split13+11**: D=22899, Z=10.509473441956604, Rphi=1.1131703946954712.
- **Direct Cartesian D21×D3**: D=22899, Z=10.509473441956604, Rphi=1.113170394695481.
- **Additivity**: direct vs factor-sum Rphi diff7.1e−15; R2 5.08e−14; RJ 4.15e−13; Rfull1.9e−15; Ea0; target−8.9e−16; Cfull−8.7e−18. D expected7633×3=22899 all three methods match; Z product10.5094734419566 match.
- No D-slicing/homogeneous shortcut: all D rebuilt from full K row spaces via full F7^8 syndrome matching over both coordinate halves; independent splits agree.

## 3. Order / line variants / comparison

- Order identity for K24; coordinate interleavings/block-order changes preserving within-block order leave Rphi additive/invariant as product theory; within-block reordering of n21new would change factor Rphi (current n21new identity is local-optimum order). No further n24 non-product anneal run in this constructive phase.
- All8 hitting lines L in F7³ give identical D=3, Z=1.3418303776543588, Rphi=.1524906629536505, so line choice yields same additive n24 Rphi.
- Previous current n24 record `1.1169961080013877`; new `1.113170394695472`; improvement `.0038257133059156`. No lower additive variant from this factor found; no non-additive search claimed.
- Caveats: numeric double; additivity floating rounding; no R_phi≤0; no finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n21_lib.py`, `01_n24_from_n21new.py` (23.14 s): factor full validation, K24 hitting all5764800, full MITM split12+12 &13+11, Cartesian D, additivity, lines.
- `outputs/01_n24_from_n21new.json` (full K24 rows, EC, all metrics, MITM/Cartesian stats, diffs, lines), `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
