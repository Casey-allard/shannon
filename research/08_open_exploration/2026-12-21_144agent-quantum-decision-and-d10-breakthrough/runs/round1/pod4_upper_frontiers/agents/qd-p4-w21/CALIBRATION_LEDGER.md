# Calibration Ledger — Pod-4 upper-frontier mechanisms (qd-p4-w21)

Generated: 2026-12-21T15:23:55.705664+00:00  |  Runtime: 47.23 s  |  Python 3.15.0 (numpy 2.5.4)

## Overall verdict

**GATE NOT CLEARED / NO CORRIDOR MOVE.** The calibration quartet and validity-axiom battery are built and pass all positive controls and synthetic failure-mode self-tests. No Pod-4 mechanism supplies a valid submultiplicative upper bound strictly below `vartheta(C7) = 3.3176672073940954`. The certified corridor is unchanged: `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.

## Baseline numeric anchors (high precision, Decimal)

| anchor | value | check |
|---|---|---|
| theta(C7) | 3.31766720739409539273320829807 | float match=True |
| theta(C7)^2 | 11.0069156990181355709568137194 | — |
| theta(C7)^3 | 36.5172832691837252472295105697 | true cube; assignment prompt's 36.517666... is WRONG by +3.83e-4 (prior tournament table 36.51728327 agrees with this) |
| theta(Cbar7)=7/theta(C7) | 2.10991626417474238284438974201 | product=7.00000000000000000000000000000 |
| sqrt(5)=theta(C5) | 2.23606797749978969640917366873 | — |
| certified lower | 3.2588407547461085 | lower<theta=True; Lean<lower=True |
| floor(theta^d), d=1..7 | [3, 11, 36, 121, 401, 1333, 4424] | matches §6 E3 [3,11,36,121,401,1333,4424] |
| minimal M > lower^d, d=7..12 | {'7': 3904, '8': 12721, '9': 41455, '10': 135093, '11': 440246, '12': 1434689} | matches TARGETS.md |
| 7/lower (W32.3 lower at certified) | 2.1480030866207083892 | > theta(Cbar7) |
| theta^3 - 35.127881 | 1.3894022691837252472 | Bucket 27 printed value |
| theta^3 - 35.127306891554696 | 1.3899763776290292472 | prior CLARABEL re-run |
| theta_3(C7^3)/theta^3 (Bucket 27 print / re-run) | 0.96195220058015058618 / 0.96193647902602861019 | both <1, ratio ~0.962 |
| Bucket 27 E1 lower (1-(3/7)^3)theta^3 | 33.642744936040983027 | rerun value >= lower: True |

**Anchor discrepancy flag (honest):** the value `theta_3(C7^3)=35.127881` printed in Bucket 27 is not reproduced by the prior exact CLARABEL re-run saved at `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w13/d123_exact_clarabel.json`, which gives `35.127306891554696` (difference 5.74e-4, relative 1.6e-5). Both are in [33, theta^3] and above the E1 lower bound 33.642745; the qualitative fixed-level-kill conclusion is unaffected. We report both, not a fabricated reproduction.

## Calibration quartet

- **C5 control:** theta(C5)=sqrt(5)=2.23606797749979; fractional Haemers H_f(C5;F_p)=5/2 for p in {2,3,5,7,11} (explicit d=2 block-circulant F_p witnesses searched here); alpha(C5^2)=5 explicit zero-conflict set; nonlinear keyed-flat C5^4 size 25 zero-conflict.
- **W32.3 complement-sacrifice window:** theta(C7)*theta(Cbar7)=7 exactly. At phi(C7)<theta(C7): 7/phi(C7) <= phi(Cbar7) <= phi(C5)=sqrt(5). At the certified lower: lower bound 2.148003...; window (2.109916264174742, 2.23606797749979].
- **Haemers G27 positive control:** SRG(27,10,1,5) exact audit PASS; rank_Q(I-A)=7; rank_Fp(I-A)={'2': 7, '3': 7, '5': 7, '7': 7, '11': 7}; theta(G27)=9 (CLARABEL); Theta(G27)<=7<9=theta(G27); alpha(G27)=6.
- **K2 / null / random controls:** theta(K2)=1=alpha(K2), theta(Kbar_m)=m; on random graphs G(8,.5), G(10,.5), G(12,.5), G(10,.75), G(14,.4) exact alpha <= SDP theta; negative control alpha itself fails submultiplicativity (alpha(C5^2)=5 > 4=alpha(C5)^2) and complement duality (3*2=6<7) and is caught.

## Co-homomorphism monotonicity maps (verified by exhaustive pair check)

| pair | map f: V(lower)->V(upper) | verified |
|---|---|---|
| Cbar7<=C5 | [0, 0, 0, 0, 0, 0, 0] | True |
| C5<=C7 | [0, 0, 0, 0, 0] | True |
| K2<=Cbar9 | [0, 0] | True |
| Cbar9<=Cbar7 | [0, 0, 0, 0, 0, 0, 0, 0, 0] | True |
| C7<=C9 | [0, 0, 0, 0, 0, 0, 0] | True |
| C7<=Pet | [0, 0, 0, 0, 0, 0, 0] | True |
| P3<=Kbar2 | [0, 0, 0] | True |
| C4<=Kbar2 | [0, 0, 0, 0] | True |
| P6<=Kbar3 | [0, 0, 0, 0, 0, 0] | True |
| P6<=C7 | [0, 0, 0, 0, 0, 0] | True |

## SDP values (CLARABEL)

| graph | theta (SDP) | closed form / expected | Schrijver theta' |
|---|---|---|---|
| K2 | 0.9999999999999951 | 1.0 | None |
| Kbar2 | 1.999999998303172 | 2.0 | None |
| Kbar3 | 2.9999999982526138 | 3.0 | None |
| Kbar4 | 3.9999999985560697 | 4.0 | None |
| P3 | 1.9999999977722813 | 2.0 | None |
| C4 | 1.9999999997617295 | 2.0 | None |
| P6 | 3.0000000133730773 | 3.0 | None |
| C5 | 2.2360679793419855 | 2.23606797749979 | 2.236067985352966 |
| C7 | 3.3176672104297276 | 3.317667207394096 | 3.3176672080021654 |
| Cbar7 | 2.109916267589569 | 2.109916264174742 | 2.10991626440111 |
| G27 | 9.000000092365854 | 9.0 | None |
| C5_sq | 5.0000000017824435 | 5.000000000000001 | None |
| C7_sq | 11.006915724697796 | 11.006915699018139 | None |

## Mechanism gate table

| mechanism | kind | required checks | required failed | diagnostic failed | target beat | required failures |
|---|---|---:|---:|---:|---|---|
| M0_Lovasz_theta_reference | spectral_point | 56 | 1 | 1 | False | target.C7_lt_theta |
| M1_fractional_Haemers_all_fields | spectral_point | 46 | 1 | 0 | False | target.C7_lt_theta |
| M1b_integer_Haemers_minrank_F2 | spectral_point | 30 | 1 | 1 | False | target.C7_lt_theta |
| M2_Schrijver_theta_prime | spectral_point | 43 | 1 | 0 | False | target.C7_lt_theta |
| M3_fixed_level_Terwilliger_Lasserre_3 | finite_d_relaxation | 5 | 0 | 7 | None | (none) |

### Closed-family floor screens

- **A1_fractional_Haemers_Fp_blowup_k>=3 (p=2,3,5,7,11)** (closed bucket(s) 16): H_f(C7^k;F_p) = (7/2)^k = 3.5^k for every k>=1 and every field — target_met=False. passes all validity axioms (valid, multiplicative) but value > theta(C7): cannot beat theta at any blowup.
- **A2_quantum_functionals_non_Lovasz** (closed bucket(s) [2, 3, 36]): Every Renyi/quantum functional >= theta(G): min_M 2^{H_alpha(M/n)} >= theta(G) for all alpha in [0,inf]; theta_alpha(C7) >= theta(C7) — target_met=False. valid upper bounds (entanglement-assisted spectrum) but provably >= theta(C7); no classical spectral point below theta in prior record.
- **A3_asymptotic_spectrum_SZV_duals** (closed bucket(s) [4, 16, 24, 30]): Any new spectral point must pass the 3-gate filter; no new point below theta(C7) in Bucket 1-37 prior record; all known points are theta, fractional clique cover=3.5, H_f=3.5, or >=theta. — target_met=False. gating harness ready; no candidate value supplied by Round-1 Pod-4 workers at harvest time.
- **B_symmetry_reduced_Schrijver_theta_prime_C7_cube** (closed bucket(s) [10, 27]): theta'(C7^3) >= alpha(C7^3)=33, theta'(C7^2)=theta(C7)^2=11.0069157, theta'(C7)=theta(C7); fixed-level theta_k ratio -> 1 — target_met=False. theta'=theta on C5,C7,Cbar7,C7^2 (Bucket 10); fixed-level Terwilliger kill (Bucket 27) applies to any fixed-level hierarchy. No certificate-producing value below theta^3 with all-d validity known.
- **B_higher_order_Lasserre_Terwilliger_level>=2_on_C7_cube** (closed bucket(s) [10, 26, 27]): theta_3(C7^3)=35.12730689 (CLARABEL rerun) / 35.127881 (Bucket 27 print); ratio 0.961936 -> 1 as d grows — target_met=False. beats theta^3 at finite d=3 but (i) not submultiplicative as a functional (10.2593 > 9.0), (ii) fixed-level ratio -> 1 by Bucket 27; no all-d upper bound below theta.
- **C_polynomial_tensor_rank_methods_C7_cube** (closed bucket(s) [8, 11, 16, 24, 28, 30, 31]): Asymptotic floors: H_f=3.5; Gamma_7(4/5)=3.4310782149 (k<=5 vars); Gamma_7(10/3)=7.0; Gamma_7(2)=6.156205; 3-tensor Clique3 F=7.0, P3 F=6.349; tensor projective norm >=7 — target_met=False. all recorded floors >= 3.431078 > theta(C7)=3.317667; non-asymptotic ranks are non-multiplicative (H(C5)=3, H(C5^2)<=8<9); tensor functors tested fail e.g. diagonal-slice lower bound 3.5.

## Harness self-test (synthetic failure modes)

```json
{
  "good_theta_passes": true,
  "alpha_as_spectral_fails": true,
  "alpha_failed_ids": [
    "validity.theta.C5",
    "validity.theta.C7",
    "validity.theta.C7_sq",
    "submultiplicative.C5_sq",
    "submultiplicative.C7_sq",
    "submultiplicative.C7_x_Cbar7",
    "complement_duality.C7_Cbar7",
    "gate.C5_ge_sqrt5",
    "gate.W32_3_window"
  ],
  "supermultiplicative_fails": true,
  "c5_gate_fails": true
}
```

## Runtime

47.23 s; outputs: `CALIBRATION_LEDGER.json`, `outputs/calibration_ledger_full.json`.

