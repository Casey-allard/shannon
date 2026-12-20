# A41-1 3-body bispectrum and the C7^5 3-point SDP frontier

| Field | Value |
| :--- | :--- |
| Status | closed (bispectrum completed; d=5 SDP dual value located and checked in Stage-23 receipt) |
| Started | 2026-12-19 |
| Question | Does the certified A41-1 C7^4 moment vector carry the champion 3-AP excess, and can its structure lift to a C7^5 3-point Terwilliger/Schrijver SDP bound? |
| Builds on | `2026-12-19_a41-1-c7pow4-unconditional/` (`ff84da89`), Stage-41 Las2 moment machinery, Cycle-6/Cycle-23/Cycle-32 full S3-3-point SDP |
| Assumption it breaks | Tests whether a certificate of the Las2 cone fixes the third-order additive invariants of a real code — and whether the d=4 block structure reaches d=5 |

## 1. 3-body bispectrum diagnostic (completed)

Let \(y_S\) be the Lasserre-2 moment of an independent subset \(S\).  For a linear
relation \(z=z(x,y)\), the implied ordered triple count is
\[
  C_\triangle(y)=\sum_{x,y\in \mathbb F_7^4} y_{\{x,y,z(x,y)\}},
\]
with \(y_{\{x,x,x\}}=y_{\{x\}}=y_0\).  The two relations are
\[
 \text{Fano-Galois: }x+2y+4z=0,\qquad
 \text{3-AP: }x+y=2z.
\]
Because \(y\) is indexed by \(B_4\ltimes\mathbb Z_7^4\) orbits of independent sets, a
triple must be looked up in the correct orbit.  The campaign verifier translates
one vertex of a triple to 0, writes the other two vertices as a shifted pair
state, and conjugates the shift by `triu_to_g`; it checks that the three root
choices agree (699/699 valid random triples for each sign).  The earlier naive
lookup (without that conjugation) is wrong and was discarded.

### Real champion calibration (independent raw set enumeration)

| d | M | Fano count | Fano/(M³/7^d) | 3-AP count | 3-AP/(M³/7^d) |
|---:|---:|---:|---:|---:|---:|
| 4 | 108 | 468 | 0.89200 | 772 | **1.47143** |
| 5 | 367 | 2,992 | 1.01731 | 4,487 | 1.52563 |
| 6 | 1,109 | 11,918 | 1.02801 | 17,991 | 1.55185 |
| 7 | 3,686 | 68,894 | 1.13293 | 104,994 | **1.72657** |

These reproduce the quoted growing 3-AP excess 1.47→1.73 (diagonal triples included,
as in \(M^3/7^d\)).  The Fano ratio is **not** zero on the real d=4 champion; it is
0.892, and rises above 1 for d=5–7.  I could not find a stored definition of the
phrase “vanish at the Lovász wall” or of \(S_2\) in the repository, so I report the
unambiguous triple counts and do not assert the \(S_2\) step-share number.

### A41-1 implied counts

| vector | M=N y₀ | baseline M³/7⁴ | Fano count | Fano ratio | 3-AP count | 3-AP ratio |
|---|---:|---:|---:|---:|---:|---:|
| `C7_4_pos` | 114.63027707743028 | 627.3441700526344 | 659.0467304509642 | **1.050535** | 876.5665037708206 | **1.397266** |
| `C7_4_sgn` | 114.9550852129364 | 632.6920873445591 | 653.1505762820323 | **1.032336** | 890.6333908845497 | **1.407689** |

**Answer to the first question:** the A41-1 fake moment does **not** cheat to 1.00×.
It carries a 1.3973× (pos) / 1.4077× (sgn) 3-AP excess, about 95% of the d=4
champion's 1.4714× raw ratio (or 84% of the centered excess 0.4714). It does not
match the champion exactly and it does not reproduce the champion's Fano deficit:
its Fano ratio is 1.05, slightly above baseline rather than 0.892. Thus the SDP
moment has a real third-order signal, but it is not a copy of the real champion
bispectrum.

Receipt: `checks/3body_bispectra.json`; verifier:
`checks/verify_3body_bispectra.py`.

## 2. C7^5 three-point SDP: full prior dual value 401.9426585

This SDP was already solved in **Stage 23 Cycle 2 Wedge D** for C7^5:
`research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d1_c75_full_las15_f32_woodbury.py`.
Its d=2 and d=3 values agree with the Cycle-6 `solve_3pt_irrep` values
(10.2592833673, 35.1273084265), so this is the same symmetry-reduced
3-point/Las1.5 object.  The stored full d=5 receipt (`d5_c3le5`, all 32 B5
irreps, `tot_dim=16564`, `nx_z=57238`, max_c3=5) gives:

| quantity | value |
|---|---:|
| certified dual upper bound `certified_las15_ub_f64` | **401.9426585028135** |
| \(\vartheta_7^5\) | 401.9426585010709 |
| UB − θ⁵ | +1.74259e−9 |
| `strictly_beats_theta_d` | false |
| `max_viol_f64` | 6.04e−14 |
| `min_eig_f64` | −3.55e−14 |
| `d5_full_simplex` exact-f64 LBFGS UB | 401.94265850146627 |

The Stage-23 verification summary `wd_c2_verify_all_out.json` has
`check4_d1_las15_d5.pass = true`, `all_checks_passed = true` for this run.  I read
and consistency-checked that stored receipt (plus its metadata) in
`checks/check_stage23_d5_receipt.py`; I did **not** rerun the 16,564-dimensional
SDP.  The receipt is not strictly below θ⁵ at the displayed precision: the full
C7^5 3-point SDP has **collapsed to the Lovász wall**, 401.9426585.

**Comparison with 378 and 401.94.** 378 is not this SDP's value: it is the
separate Stage-23 *waveguide* upper bound \(\alpha(H_{(1,1,2,2,3)})\le378\)
(3.2772^5) proved by clique branching.  The full 3-point SDP value is 23.94
above 378. It is also not strictly below 401.94; it is essentially θ⁵ (and in
this receipt slightly above θ⁵ by roundoff).  Hence the d=5 three-point SDP
does **not** push below either benchmark — it is theta-tight at d=5.

### Structural census and scale

The independent census in `checks/c7pow5_structure.json` matches the Stage-23
run: **56** B5 vertex orbits, **18,972** independent-triple orbits (our
enumeration reproduces the stored Cycle-6 values 35/406/3130 at d=2/3/4),
and **32** B5 isotypic blocks (dims sum 3367, max 405, \(\sum d_b^2=666{,}303\)).
The scalar Cycle-6 variable count is 19,023.  The direct dense coefficient
tensor for the Cycle-6-style assembly would have about 12.675B entries
(~101 GB per matrix), which is why the existing Stage-23 solver uses
mixed-precision Woodbury/ADMM rather than dense assembly.  A d=3 block-subset
ablation shows where the gain sits: w0-only 36.51514, w0+w1 36.12525,
w0+w2 36.46643, w0+w1+w2 35.16836, full 35.12731.

I did **not** obtain a valid d=5 lift of the A41-1 pos moment, nor identify a
failing d=5 block: the prior full d=5 SDP is already theta-tight, so there is
no strict finite-d5 gap to localize.  No claim about the d=4
`k=(0,0,0,3)` eigenblock being the obstruction at d=5 is made.

## Files

- `checks/verify_3body_bispectra.py`, `checks/3body_bispectra.json` — triple counts and champion calibration
- `checks/c7pow5_structure.json` — d=5 orbit and block dimensions, coefficient-size estimate
- `checks/check_stage23_d5_receipt.py`, `checks/c7pow5_prior_las15_receipt.json` — provenance/consistency check of the existing full d=5 dual bound
- `README.md`, `checks/README.md`

## Status of the two requested tests

1. **3-body bispectrum on A41-1:** completed.  It carries a large positive 3-AP
   excess (1.40×), not a 1.00× cheat, but only about 95% of the d=4 real champion
   ratio; its Fano ratio is near 1.05 instead of the champion's 0.892.
2. **C7^5 3-point SDP / lift:** the full prior Stage-23 dual bound is
   **401.9426585**, theta-tight and not below 378; the structural census and
   stored receipt checker are in `checks/`.  No A41-1 lift was obtained.
