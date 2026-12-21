# w5_phase6_audit — Phase 6 independent audit (Paley13, rho2(Q) certificate, H3 correction)

**Worker:** `c7-s-w5` · **task-80** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase6/pod_s_spectral/w5_phase6_audit/`. Prior phases and
other pods read-only. No git/installs/pycache/protected writes.

## Files

| Path | Purpose |
| :--- | :--- |
| `scripts/paley13_cert.py` | Independent Paley13: construction, SRG, self-complementarity, α=3, θ=√13 SDP, 13-set in P13², θ(P13²)=13 sandwich, w2 values/ratios. |
| `scripts/rho2_cert_verify.py` | Full independent check of w1 rigorous `certificate.json`: exact rational LDL of 25 dual blocks, trig enclosures, Wc/Wv recomputation, interval re-eval, U/C arithmetic, weak-duality logic + moment bound justification. |
| `scripts/phase6_audit.py` | Consolidated audit: Paley13, w1/w4 rho2 certificates, w2 P13 witness/cert summary, H3 C≤5/4 contradiction, anchors C5/C7/G27/Q. |
| `scripts/{graphs.py,number_field.py,verify_candidate.py,rho2_eval.py,verify_phase4.py,verify_phase5.py}` | Read-only helpers copied for reuse. |
| `outputs/paley13_cert.json`, `outputs/rho2_cert_verify.json`, `outputs/verify_phase6_audit.json` + logs | Results and audit. |

## Reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_s_spectral/w5_phase6_audit
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/paley13_cert.py
$PY -B -W error scripts/rho2_cert_verify.py
$PY -B -W error scripts/phase6_audit.py
```

## Certified results

### 1. Paley13 (`outputs/paley13_cert.json`)
- `P13=Cay(F13,QR)`, QR={1,3,4,9,10,12}; 13 vertices, 39 edges, 6-regular,
  SRG(13,6,2,3); self-complementary (x→2x sends QR→NQR); vertex-transitive.
- **α(P13)=3:** B&B confirms; witness `{0,2,7}` independent; Hoffman bound √13<4.
- **θ(P13)=√13 exact:** P13 vertex-transitive and self-complementary, so
  θ(P13)θ(P13bar)=13 and θ(P13bar)=θ(P13) ⇒ θ²=13. SDP cross-check CLARABEL
  `3.60555129911657`, SCS `3.60555981293002` vs √13=`3.60555127546399`.
- **α(P13²)=13 exact:** 13-set `{(x,2x mod13)}` has 13 distinct points and
  **0 conflicts** among 78 pairs in `P13⊠P13`; θ(P13²)=θ(P13)²=13 by
  vertex-transitive strong-product multiplicativity; 13≤α≤θ=13.
- w2's separate 13-set witness `[2,20,38,43,61,66,84,102,107,125,130,148,166]`
  independently checked: 13 distinct, 0 conflicts. w2 reports MILP status0,
  alpha=13 (81 s).
- **ρ₂(P13):** w2 SCS numeric `3.00000000006216`; w2 rigorous dual certificate
  reported `U=3000053/1000000=3.000053`, `C_lower=13/U²=1.4443934088`
  (their `exact_LDL_ok=true`; rational matrices were not persisted, so we did
  not independently re-run that 53×53 LDL). Numeric ratio with SCS value
  13/(3.000000000062)²=1.44444444; conservative w2 U gives **R≥1.4443934>5/4**.

### 2. w1 rigorous ρ₂(Q) certificate — fully independently verified
(`outputs/rho2_cert_verify.json`, PASS)
- **Exact LDL^T positive definiteness** of all 25 integer dual blocks
  (`Zints`, D=100000, eps=10) over Q (Fraction arithmetic), 13×13 + 24×24×24;
  matches reported ldl_exact_PD=true.
- **Trig enclosures:** cos1/cos2/cos3 intervals each enclose a root of
  `8x³+4x²−4x−1` (sign change; three disjoint roots); sin1..3 positive with
  exact squared bounds `s_lo²≤1−c²_hi` and `s_hi²≥1−c²_lo`.
- **Weights recomputed independently:** `Wc` and all 55 rows of `Wv` from
  `Zints` + Q translation-orbit incidence match certificate exactly.
- **Interval re-evaluation exact:** D∈[40001/10000, 40001/10000];
  residual abs sum exact fraction; **U_hi = 6750619937254401339278936914885698946979039 /
  1661534994731144841129758825350430720000000 = 4.062881587604917**;
  all match certificate fields; U_hi < 4.0987803.
- **Weak duality logic:** PSD blocks Z_b and B_b(x) give
  `D + Σ x_v T_v ≥0`; with `r_v=c_v+T_v`, `c·x = D −(D+Σx_vT_v)+Σx_vr_v
  ≤ D_hi + Σ|x_v|max(|r_lo|,|r_hi|) = U_hi`.
- **Moment bound |x_v|≤1:** x_U=μ_U for independent U, |U|≤4; moment matrix is
  PSD. For |U|=1,2, 2×2 principal minor `[[1,μ_U],[μ_U,μ_U]]` gives
  0≤μ_U≤1. For |U|=3,4 split U=A∪B with disjoint nonempty |A|,|B|≤2; minor
  `[[μ_A,μ_U],[μ_U,μ_B]]` PSD and 0≤μ_A,μ_B≤1 gives |μ_U|≤1.
- Exact corollary: `(5/4)U_hi² = 20.637… <21`; `C_lower=21/U_hi² =
  57974669313040735814451949243127013800589315366231247063365203479914086400000000000000 /
  45570869537256617474936505525012259545677920679611752711857670147371070537744305363521
  = 1.272187033114287 > 5/4`.

### 3. w4 independent ρ₂(Q) certificate cross-check (`phase6_audit.json`)
- D=100000, diagonal shift 2, 25 blocks; our own exact rational LDL on
  `Z_numerators+2I` is **PD for all blocks**.
- Arithmetic checked: dual objective hi `200001/50000` + residual sum
  `609879565423044961/50000000000000000000` = **U_hi
  `200610879565423044961/50000000000000000000 = 4.012217591308461`** < 4.0987803.
- `(5/4)U_hi² = 20.1223625000063 <21`; `C_lower=21/U_hi² =
  1.304518790971574 >5/4`; even **> θ(Q)/4 = 1.304188688185** (exact bracket
  check true), so if w4's reported residual enclosure is accepted, even the old
  sufficient theta-separation threshold C<θ(Q)/4 is below the necessary H3
  lower bound. w4's own `verification.json` reports verified=true; our exact
  LDL+final arithmetic agrees; we did not re-derive w4's residual intervals from
  scratch (w1 certificate was fully re-derived).
- **Pod V c7-v-w1 independently PASSED both certificates**
  (`runs/phase6/pod_v_verify/c7-v-w1/outputs/rho2_certificate_audit.json`,
  verdict=true; w1 all-pass, w4 arithmetic verdict=true), matching our values
  and residual re-evaluations. Recorded in `verify_phase6_audit.json`.
- **Stronger w4 consequence (exact):** with U2=4.012217591308461,
  `C >= 21/U2² = 1.304518790971574 > θ(Q)/4`; since `ρ₂(Q)>=α(Q)=4`,
  `C·ρ₂(Q) >= 4C >= 5.218075163886295 > θ(Q)=5.216754752740532`.
  H3 gives `F2(Q)=lim rho2(Q^n)^(1/n) <= C·ρ₂(Q)`; this upper bound is already
  `> θ(Q)`, so H3 with this certificate cannot yield `F2(Q)<θ(Q)`. (H3 itself
  remains open.)

### 4. H3 correction exact (`verify_phase6_audit.json`)
- Target `4.0987803`; exact `(4.0987803)² = 1679999994766809/100000000000000
  = 16.79999994766809 < 84/5 = 16.8` (so 4.0987803<√(84/5)).
- Both w1 U=4.06288159 and w4 U=4.01221759 are <4.0987803.
- If H3 held with C≤5/4:
  `21 ≤ α(Q²) ≤ ρ₂(Q²) ≤ C ρ₂(Q)² ≤ (5/4)U² <21` — exact contradiction.
  **H3 with C≤5/4 is rigorously FALSE.** Any H3 constant must satisfy
  C≥21/U²: w1-certified ≥1.272187>1.25; w4-reported ≥1.3045188>1.25.
  H3 itself (finite C) remains open; **no all-n Theta bound / no finite-only C7
  claim**.

### 5. Anchors re-run (`verify_phase6_audit.json`)
- C5: α=2, θ=√5; C7: α=3, θ=3.317667207… (cubic root);
- G27: α=6 exact B&B, rank_Q(I−A)=7 (mod-prime elimination), θ=9, H_f≤7;
- Q: α=4 exact (735 independent 4-sets, no independent 5-extension, witness
  recorded), ω=8 exact B&B, exact spectrum/inertia (21,28) and θ(Q)=
  θ(C7)^3/7=5.216754752740532… from Phase-4 q_cert.
- All anchors OK; discrepancies list empty.

## Discrepancies / tolerances
- w2 Paley13 `rho2` SCS `3.000000000062` is numerical (slightly above 3);
  theta SDP SCS `3.6055598` is +8.5e-6 above exact √13, CLARABEL +2.4e-8.
  w2's own rigorous P13 dual gives U=3.000053 and C_lower=1.4443934.
- w1 correlation: numerical CLARABEL primal 3.9999999895 below α=4 (tolerance,
  `optimal_inaccurate`); rigorous certificate only uses PSD/dual and gives
  U=4.06288. w1 U is weaker than w4 U=4.01222; both valid and below target.
- w4 certificate residual enclosure relies on w4's `rigorous_trig.py`;
  our independent check covers exact LDL on its blocks and final exact
  arithmetic; w1 certificate fully independently re-derived including trig and
  residual intervals.
- w2 Paley13 `min_eig_float` −2.2e-7 is float noise; reported exact LDL true
  (not re-run here). No contradictions found.
