# MASTER_OBSTRUCTION_MAP_APPEND_01 — reviewed impossibilities / errata candidates (proposed, NOT applied)

Round-1 hard-sync output of Pod 6 (`pod6-redteam`). The root integrates this append; **Pod 6 did not edit `MASTER_OBSTRUCTION_MAP_2026-12-20.md`**. Every entry below was reviewed against its evidence by Pod 6; gate v6 sha256 `d09b9a486826ac874b250b327030e2d8da8f55198d1dd5517b805c4cfc5f1396`, selftest 16/16. Only verified errata, refutations and candidate-specific kills are included; no unproved provisional table is listed as a theorem.

## A. Verified errata / benchmark corrections

### E1 — Master map Bucket 27 (line 46) parenthetical

Map prints (1-(3/7)^d)*vartheta(C7)^d 'giving 9.985, 34.643, 118.065 at d=2,3,4'. The displayed formula evaluates to 8.985237, 33.642745, 117.065010; each stated number is exactly +1.000000 larger. The asymptotic ratio-to-1 conclusion is unchanged; correct the three numbers or restore the missing +1 term.

Evidence: `runs/round1/pod6_redteam/p6-w14/prior_art_audit.json`

### E2 — Master map §5 Target (a) (line 97) Fourier description of records

The literal phrase '88–93% mass in 3 consecutive cosets' is NOT reproduced with a single-coordinate length-3 slab: the slab max shares of non-principal mass are 46.17%, 44.01%, 47.40%, 47.38%, 45.92% for (d,M)=(4,108),(5,367),(6,1109),(7,3670),(7,3686). The b=1..3 Hamming-shell reading gives 92.78%, 91.61%, 90.25%, 89.73%, 89.37%. Canonical b=1 non-principal shares: 63.4240%, 53.5650%, 35.3363%, 20.0494% (M3670), 24.1865% (M3686); max_{chi!=0}|xhat|/M = 0.684613, 0.674063, 0.679184, 0.740581, 0.692482; heavy b=1 counts 34,52,70,72,70 with exact F7 ranks 4/4,5/5,6/6,7/7,7/7.

Evidence: `runs/round1/pod3_globald/candidates_lead/P3-SLAB3/output.json`; `runs/round1/pod3_globald/POD_REPORT.json`; `runs/round1/pod3_globald/canonical_stats.json`; `runs/round1/pod6_redteam/sync_audit_results.json`

### E3 — Master map §5 Target (a) record-code list (line 97) and Bucket 18 record table

d=6 record is M=1118, not M=1109: two distinct zero-conflict independent sets in C7^boxtimes6 of size 1118 exist (intersection 718, union 1518, rate 3.2216149645731527). d=8 verified records: M=12143 (rate 3.2399682127669966), M=12119 (3.2391670664444128), M=12111 (3.2388997091597522), all 0-conflict; d8 periodic M=10633 has translation stabilizer order 49 (rank 2) and 217 cosets. The d8 M=12127 claim has no explicit coordinates and is not accepted. All are lower-bound benchmarks, not upper bounds. Exact rational floor(vartheta(C7)^d) for d=1..7 = [3,11,36,121,401,1333,4424].

Evidence: `runs/round1/pod4_witness/data/d6_stage25_1118.txt`; `runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt`; `runs/round1/pod4_witness/data/d8_stage21_12143.txt`; `runs/round1/pod4_witness/data/d8_venn_12119.txt`; `runs/round1/pod4_witness/data/d8_WIT_STRIKE3_12111_coords.txt`; `runs/round1/pod6_redteam/sync_witness_lean_results.json`

## B. Verified structural refutations / impossibility candidates

### R1 — Master map §5 Target (a) / Bucket 18 high-d Fourier structure claims

REFUTED as universal: 'every large independent set has heavy b=1 modes of full F7-rank d/d'. Exact zero-conflict counterexamples: F7-linear subspace codes d=5 M=343 (93.46% of record 367, rank 2/5), d=7 M=2401 (65.14% of record 3686, rank 3/7), d=8 M=2401 (rank 4/8); d=8 periodic M=10633 (translation stabilizer order 49 rank 2 -> Fourier support rank <=6/8); d=8 periodic M=10976 rank <=6/8. The claim remains true for the listed record codes at the reported thresholds.

Evidence: `runs/round1/pod4_witness/p4-w10/witnesses/d5_k3_343.txt`; `runs/round1/pod4_witness/p4-w10/witnesses/d7_k4_2401.txt`; `runs/round1/pod4_witness/p4-w10/output.json`; `runs/round1/pod6_redteam/sync_witness_lean_results.json`; `runs/round1/pod6_redteam/sync_extra_linear_results.json`

### R2 — Master map §5 Target (a) Bucket 18/§5 'heavy-peak / Bohr structure' reading (P8/P11 open)

Flat-spectrum large independent sets exist and refute any universal heavy-peak bound at record-like densities: exact zero-conflict sets d4 M=103 (95.4% of record 108), d5 M=314 (85.6%), d6 M=942 (84.9%), d7 M=2746 (74.5%) with max_{chi!=0}|xhat(chi)|/M = 0.34790, 0.27199, 0.15184, 0.14908 and zero non-principal modes above 0.5M (float64 DFT). This does not refute the open inverse-theorem statement for all larger sets.

Evidence: `runs/round1/pod4_witness/p4-w12/witnesses/flat_d4_M103.txt`; `runs/round1/pod4_witness/p4-w12/witnesses/flat_d5_M314.txt`; `runs/round1/pod4_witness/p4-w12/witnesses/flat_d6_M942.txt`; `runs/round1/pod4_witness/p4-w12/witnesses/flat_d7_M2746.txt`; `runs/round1/pod6_redteam/sync_witness_lean_results.json`

### R3 — Master map §5 Target (a) 'balanced/positive 1D slices' structural reading

Universal 1D-slice positivity/balance is false: embedding the verified d7 M=3686 record as {(0,v)} into d8 gives a zero-conflict 3686-set with six empty 1D slices; embedding the verified d6 M=1109 record at coordinate 0 first value 5 into d7 gives a zero-conflict 1109-set with six empty 1D slices. Larger records remain slice-positive (d8 12143 max/min 1.4877; d6 1109 record has max/min 44.875).

Evidence: `runs/round1/pod4_witness/data/seed_d7_3686.txt`; `runs/round1/pod4_witness/data/seed_d6_1109.txt`; `runs/round1/pod4_witness/POD_REPORT.json`; `runs/round1/pod6_redteam/sync_witness_lean_results.json`

## C. Verified candidate-specific kills (gate-passing tables rejected by proof-level audit)

These are **not** new general theorems; they are reviewed refutations of specific v6-gate-passing tables and must not enter the survivor pool.

### Pod2 (16 gate-passing kills; full reasons in `runs/round1/pod2_vrana/POD_REPORT.json`)

- **`P2-W01-BUDGETRAY`** (refuted): Uniform-ray corner control only: violates Vrana P3 disjoint-union entropy on C5 sqcup K1 at p=5/6 (mismatch 0.4561059663 bits); passes the 14-key numeric gate but is not a functorial/spectral point.
- **`P2-W01-DIAGTWIST`** (refuted): Positive clique-weighted diagonal twist on window rational rays is non-associative (C7^3 coordinate (0,0,2): left factor rho=9/5, right factor 1) and the generated C7^2 corner is not Aut(C7^2)-invariant, so C4 fails; refuted as spectral point.
- **`P2-W02-POSET-CLOSURE-01`** (control): Finite partial functional (311-value LP feasibility certificate on the <=13-vertex closure; C7=33/10, Cbar7=9/4): passes the 14-key numeric gate but is not a full graph functional/spectral point and no all-graph extension is proved.
- **`P2-W03-CLIQUE-OH-CUTS`** (refuted): v6 gate pass, killed by Vrana C3/P4 co-hom contravariance on K2 <= Cbar7 (hom bar(K2)=empty2 -> bar(Cbar7)=C7 constant): e_0 in C(Cbar7) pulls back to (1,1) on K2, sum 2 > 2/phi(K2)=1.972465. C5^2 tensor closure holds (62-vertex exact check).
- **`P2-W03-THETA-GEOM-CAP`** (refuted): v6 gate pass at lambda=0.0395267644; killed by C3/P4 on K2 <= Cbar7 (uniform sum 2 > 1.945948) and by C2 tensor closure on C5 x C5 (v=(3-sqrt5,3-sqrt5,sqrt5-2,sqrt5-2,sqrt5-2) in C(C5) but v tensor v has weight 10-4*sqrt5=1.055728>1 on an independent 5-set).
- **`P2-W06-LOOPED-HOM-MONOMIAL-V6-04`** (invalid): v6 gate pass (C7=3.3074708207 margin 0.0101964; submultiplicativity equalities hold; looped-hom-density monomial is strong-product multiplicative) but globally INVALID: phi(C6)=2.834974989140985 < 3 = alpha(C6) (exact rational 37837139753802046252294586250/13346551521171244873049750417).
- **`P2-W09-GATE-MIRAGE-ALPHAOMEGA`** (refuted): v6 gate pass (C7=3.2908720335, Cbar7=2.1270957755) but scalar-gate mirage F=F_theta+0.02*log2(omega/alpha)*1_{theta>alpha}: fails P2 on C7 x C7 (residual +0.0030400619 bits), P3 on C7 sqcup K1 at p=1/2 (signed residual -0.0141503750 bits), P4 at C5 <= C7 (residual +0.0116992500 bits).
- **`P2-W10-004`** (invalid): v6 gate pass (omega-power odd-hole LP with alpha/n floor: C7=3.27, Cbar7=2.333333) but globally INVALID off-gate: on K4 sqcup C5 (n=9, omega=4, alpha=3), phi=2.855249745158 < 3 = alpha (deficit 0.144750255); also K3 sqcup C7 gives 3.8 < 4.
- **`P2-W15-CHIBARF-RATIO-T016`** (invalid): v6 gate pass (C7=3.280148026) but globally falsified upper bound: phi(C9)=4.027612819 < sqrt(alpha(C9^2))=sqrt(18)=4.242640687 <= Theta(C9).
- **`P2-W15-THETA-RATIO-T004`** (invalid): v6 gate pass (C7=3.264293271, Cbar7=2.144415167) but globally falsified upper bound: phi(C9)=4.240862703 < sqrt(18)=4.242640687 <= Theta(C9) (deficit 0.001778).
- **`P2-W15-THETA-REFLECT-T097`** (invalid): v6 gate pass (C7=3.272923031, Cbar7=2.138760959) but globally falsified upper bound: phi(C13)=6.187187676 < sqrt(39)=6.244997998 <= Theta(C13).
- **`P2-W17-BULGE-THRESH`** (refuted): v6 gate pass (C7=125/38=3.2894736842, Cbar7=266/125=2.128) but tensor closure C2 fails on C7 (x) C7 -> C7^2 (fiber coordinate r=0.304 > max(1/theta7,r^2)=0.3014166) and on C7 (x) Cbar7 -> C7 boxtimes Cbar7 ((r1)(x)e0 column restricts to r*1_7 not in TH(Cbar7)).
- **`P2-W17-RAW-UNION`** (refuted): v6 gate pass same values as BULGE-THRESH; raw non-convex union killed by convexification gap F_union-H_conv=0.0021603249 nats at P_tilt and H-F_union concavity violation 0.0021787741 nats; C2 fails.
- **`P2-W18-POSET-FEAS-01`** (control): Explicit finite poset-consistency feasibility witness for the target window (C7=3.29, Cbar7=2.15, 38/38 v6 checks); explicitly NOT a construction of a spectral point (no all-graph functional or tensor closure).
- **`P2-W19-WINDOW-POINT`** (control): 14-number finite value-system feasibility witness (C7=3.30, Cbar7=7/3.30=2.1212121); explicitly only a feasibility reference, not a constructed cone/functional/spectral point.
- **`P2-W21-ENTROPY-MIXTURE-T0081`** (refuted): v6 gate pass (C7=3.308907409, Cbar7=2.134666151) but fails P1 concavity at K2: F_t(uniform)=-0.081 < (F_t(delta_1)+F_t(delta_2))/2=0; not spectral.

### Pod1 (gate-passing tables refuted/not spectral points)

- **`P1A-W2-AP-RADIAL-01`**: Refuted as Vrana spectral point: S2 multiplicativity fails at C7^2 (10.1548277428 vs 10.6284594845), C5^2 (5 vs 5.6468525061), C7 x Cbar7 (7 vs 7.0729635841); numeric v6 gate passes (gate-sensitivity record only).
- **`POD1F-W3-SHIFTRADIUS`**: Exact strong-product multiplicative phi(G)=rho(I+A_G) is NOT a valid Theta upper bound: phi(P6)=1+2cos(pi/7)=2.8019377358<3=alpha(P6), phi(C7)=3<3.258840066218353, phi(C9)=3<4, phi(C7^2)=9<10; fails v6 gate0 P6,C9,C7,C7_sq.

### Note on the two Pod2 provisional tables (NOT appended as theorems)

`P2-W04-CLOSEDWALK-FCC` and `P2-W22-MS-QUAD-47` pass the numeric v6 gate but lack a proof of global tensor closure (P2-W04) / global strong-product submultiplicativity (P2-W22). They are listed in `SYNC_01.md` §1 as gate-only with proof obligations PO-1/PO-2 and must not be cited as results.

### Excluded as unreviewed / unsupported

- `P2-W02-POSET-CLOSURE-01`, `P2-W18-POSET-FEAS-01`, `P2-W19-WINDOW-POINT`: explicit finite feasibility controls, no all-graph functional.
- Pod3 all 13 gate-passing candidates: finite d=4..7 diagnostics on fixed records, not all-d certificates or Θ bounds.
- `P1A-W3-SPECIES1-THREE-AP-SURPLUS`: finite diagnostic, not an upper bound; `POD1C-FINITE-POSET-ANSATZ`: finite-poset ansatz, no global closure.
- d8 M=12127: prose/metadata only, no explicit coordinates in checkout; not accepted.
- Pod4 flat-spectrum Fourier values are float64 DFT (exact zero-conflict membership verified); do not quote as exact algebraic values.

## D. Verification trail

- Gate: `checks/verify_candidate.py` v6 `d09b9a48…`; fresh-process reruns of all 135 candidate manifests: `runs/round1/pod6_redteam/sync_audit_results.json`.
- Witness/Lean: `runs/round1/pod6_redteam/sync_witness_lean_results.json`; linear/rank extra check: `sync_extra_linear_results.json`.
- File hash snapshot at barrier: `runs/round1/pod6_redteam/sync_snapshot.json`.
- Pod reports: `pod1_transplant/subteams/*/SUBTEAM_REPORT.json`, `pod2_vrana/POD_REPORT.json`, `pod3_globald/POD_REPORT.json`, `pod4_witness/POD_REPORT.json`, `pod5_lean/ROUND1_REPORT.md` + `LEAN_INVENTORY.json`.

