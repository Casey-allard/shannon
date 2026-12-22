# Phase 54 / Pod S / worker `c7-s-w1` — φ7 characterization and lower-bound margins

**Write scope:** only `runs/phase54/pod_s_spectral/w1_phi_bounds/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

- φ7(C)=min H(p) for collision C=Σp² on 7 symbols; for hitting crystals conditional support≤3, C∈[1/3,1]. Validated φ table/curves and tested analytic, polynomial and piecewise-chord lower bounds on **22 known crystal configs** (n6/n9 C0,C1,bestgap; D141 identity/perm; D171/D149 all identity/minRphi/minR2 negative orders; n15 split; n18/n21 products).
- **Rényi b0=−lnC** (R_phi≥R2) is valid analytically but its margin is R2: **fails on negative-R2 n12** (min −.098152577 at D149_minR2_order; D171_minR2 −.091654325; D149_identity −.012314902). **b=1−C, lnC, (1−C)² are valid but all margins negative**; α-half mix valid but fails on negative-R2 and some n9. **C² invalid** (violation1 at C=1); least-squares quadratic fit invalid (violation.08182).
- **Piecewise chord bound b_chord2** (two chords on [1/3,1/2] and [1/2,1]) is valid on dense grid (min gap −2.2e−16) and gives **positive margins on all 22 known crystals**, min **.222930568** at D171_minR2_negative; rho at n9C1 .352176 (w3 corrected LP 4-basis rho .416840955 is higher there; lead 2-basis .409867).
- **b_chord_fine** (16-knot chord lower approximant, valid grid) is best tested scalar bound: all22 positive, min **.296452262** at n6_Rphi_min; n9C1 .426883; max 1.016112 at n21_D141+K6min+H3. It approaches φ as knots densify; this only certifies the finite known set and rests on numerically checked chord validity, **not a universal Rphi>0 proof**.
- **General bound fact:** for any valid b≤φ, M_b=Rphi−ΣE[φ−b]≤Rphi, with equality only b=φ. No valid bound can exceed Rphi; no uniform positive lower bound across all crystals/n was established. w3 LP bound rho .416840955 positive on 11 known incl negative-R2 n12 (.60754); our piecewise scalar chords positive on 22 known. No finite-only Θ claim.

## 1. φ7(C) definition / table

φ7(C)=min over 7-symbol distributions with collision C of Shannon entropy; computed via support m=1..7 and two-level k/(m−k) distributions (Phase47 w3 formula / Phase36 phi7). For C∈[1/3,1] (hitting conditional support≤3), φ is curved, not globally linear/concave; sample:

| C | 1/3 | .4 | .5 | .6 | .7 | .8 | .9 | 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| φ |1.098612|.980132|.693147|.589514|.477066|.352127|.206639|0|
| −lnC |1.098612|.916291|.693147|.510826|.356675|.223144|.105361|0|
| φ+lnC |0|.063841|0|.078689|.120391|.128983|.101277|0|

Dense grid (4001 points [1/3,1]) φ/curves saved in `01_phi_margins.json` (`phi_table`). Validated identities: φ≥−lnC≥1−C; φ≥lnC; φ≥(1−C)² on [1/3,1]; φ(1)=0, φ(1/3)=ln3; support m≤3 relevant.

## 2. Candidate lower bounds and validity on grid [1/3,1]

| bound | formula | valid grid? | min gap φ−b | outcome |
| :--- | :--- | :--- | ---: | :--- |
| b0_renyi | −lnC | Yes (analytic) | ~0 | margin=R2; fails negative-R2 |
| b1_linear | 1−C | Yes | 0 | all margins negative |
| b3_lnC | lnC | Yes | 0 | all margins negative |
| b2_C2 | C² | **No** | −1.0 (at C=1) | invalid, reject |
| one_minus_C2 | (1−C)² | Yes | 0 | all margins negative |
| alpha_half | .5(−lnC)+.5(1−C) | Yes | 0 | fails negative-R2/some n9 |
| chord2 | chords (1/3,ln3)-(1/2,ln2)-(1,0) | Yes grid | −2.2e−16 | **all22 positive, min .222931** |
| chord_fine | 16-knot chord lower interpolant | Yes grid | −2.5e−16 | **all22 positive, min .296452** |
| quad_fit | least-squares quadratic | **No** | −.081823 | invalid, reject |

Chord formulas: for C≤1/2, b=ln3+6(ln2−ln3)(C−1/3); for C≥1/2, b=2ln2(1−C). Chord validity rests on observed concavity of φ on [1/3,1/2] and [1/2,1]; numerically verified on grid, not rigorously proved here. All-simple-cycle/tangent candidates: tangents to concave φ lie above φ and are invalid except at contact; no valid tangent lower bound found. Support-class sharpening: all conditional supports are ≤3 and C∈[1/3,1]; global φ already uses support≤3 so class-specific bound does not give a simpler tighter formula; exact class bound coincides with φ lower envelope.

## 3. Per-crystal margins for selected bounds

M_b=Σ_i E[b(C_i)]−target. Full E_b/target/margins for all22 crystals and all9 bounds in JSON; key columns:

| crystal | Rphi | target | M(−lnC)=R2 | M_chord2 | M_chord_fine |
| :--- | ---: | ---: | ---: | ---: | ---: |
| n9_C0 | 0.516432 | 1.649548 | 0.006291 | 0.242081 | 0.515426 |
| n9_C1 | 0.429683 | 1.708460 | 0.261451 | 0.352176 | 0.426883 |
| n9_C4bestgap | 0.483798 | 1.492554 | 0.125286 | 0.301329 | 0.482470 |
| n6_Rphi_min | 0.296847 | 1.042517 | 0.171955 | 0.242095 | 0.296452 |
| D141_identity_orig | 0.573899 | 2.244910 | 0.348600 | 0.473134 | 0.572050 |
| D141_perm | 0.569253 | 2.244910 | 0.341589 | 0.465881 | 0.567358 |
| D141_ordered_identity | 0.569253 | 2.244910 | 0.341589 | 0.465881 | 0.567358 |
| D171_identity | 0.638259 | 2.430890 | 0.013283 | 0.294405 | 0.633717 |
| D171_minRphi | 0.587187 | 2.430890 | 0.096357 | 0.335109 | 0.585474 |
| D171_minR2_negative | 0.631184 | 2.430890 | -0.091654 | 0.222931 | 0.626501 |
| D149_identity_negative | 0.658238 | 2.315123 | -0.012315 | 0.295678 | 0.654627 |
| D149_minRphi | 0.606525 | 2.315123 | 0.101049 | 0.344665 | 0.605016 |
| D149_minR2_negative | 0.643256 | 2.315123 | -0.098153 | 0.224695 | 0.638981 |
| n15_split | 0.721744 | 2.694947 | 0.422840 | 0.587209 | 0.719660 |
| n18_n9phi2 | 0.859366 | 3.416920 | 0.522903 | 0.704352 | 0.853766 |
| n18_D141_plus_2H3 | 0.874235 | 3.144984 | 0.504092 | 0.708537 | 0.871962 |
| n18_D141_plus_K6Rphimin | 0.866101 | 3.287427 | 0.513544 | 0.707976 | 0.863810 |
| n21_n9phi2_plus_H3 | 1.011856 | 3.866957 | 0.604154 | 0.825680 | 1.006068 |
| n21_D141_plus_n9C1 | 0.998936 | 3.953370 | 0.603041 | 0.818057 | 0.994241 |
| n21_D141_plus_K6Rphimin_plus_H3 | 1.018591 | 3.737464 | 0.594795 | 0.829304 | 1.016112 |

- Negative-R2 rows (D171_minR2_negative, D149_identity_negative, D149_minR2_negative) have b0 margins negative as expected; chord2/chord_fine remain positive (e.g. D171_minR2 .222931/.626501; D149_minR2 .224695/.638981).
- Rphi min among listed crystals .296847 (n6_Rphi_min), then .429683 n9_C1, .483798 bestgap, .569253 D141_perm. Chord_fine min .296452 at n6; chord2 min .222931 at D171_minR2_negative.
- Largest margins are products n21 (chord_fine up to1.016112; chord2 up to.829304).

## 4. Proof-route assessment

- Analytic universal bounds b0=−lnC, b1=1−C, lnC, (1−C)², α-mix fail positivity on known negative-R2 n12 or all known; C²/quadratic invalid. Therefore no simple analytic relaxation tested proves R_phi>0 for all known crystals.
- Piecewise concave-chord b_chord2 and richer b_chord_fine pass all22 known margins, but (i) chord inequality is numerically verified, not a formal proof of concavity; (ii) positivity is only for the 22 finite known crystals; no uniform structural lower bound on ΣE[b(C_i)]−target for arbitrary hitting crystals/n; as knots densify b→φ and M_b→Rphi, so a positive known-set margin is nearly equivalent to checking Rphi>0 for those crystals, not a new uniform theorem.
- Any b≤φ obeys M_b≤Rphi (equality b=φ), so no relaxation can produce a bound above actual Rphi; w3 corrected LP4 bound rho=.416840955 (all11 known positive including negative-R2 n12 .60754) and our chord bounds are the best tested known-crystal certificates; a genuine proof needs a structural lower bound/universal margin absent here.
- No Rphi≤0 counterexample found in margins; no finite-only `Theta(C7)` claim.

## Files/reproduce

- `scripts/01_phi_margins.py` (3.15 s): builds factor trie C distributions (D≤171 direct), validates known Rphi/R2, evaluates grid validity, all margins.
- `outputs/01_phi_margins.json` (φ grid, bounds validity, factors, 22 crystal margins), `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
