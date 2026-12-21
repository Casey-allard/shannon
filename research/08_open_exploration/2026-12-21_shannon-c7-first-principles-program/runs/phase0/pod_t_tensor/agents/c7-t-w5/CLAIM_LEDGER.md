# Claim ledger — c7-t-w5

Status labels: **proved** (self-contained written proof, exact verification scripts),
**prior-local** (quoted local theorem audited for scope; not re-proved from scratch),
**exact-check** (exact integer/modular computation), **numerical** (diagnostic only),
**conditional**, **open**, **audit-finding**.

| # | Claim | Status | Evidence / notes |
|---|---|---|---|
| 1 | Fact A: every (M1)–(M3) `H` satisfies `H(T)>=Θ(C7)` on every sound pattern-fitting `T` (any order/pattern/field) | proved | OBSTRUCTION.md §1; Λ_S identity exact in `outputs/verify_obstruction.json` (`lambda_identity_checks` all true) |
| 2 | Integer-valued (M1)–(M3) `H` (cut rank, tensor/border/slice/partition rank) `>=4` on every sound fitting `T` | proved | §1; `ceil(Θ)=4` since Θ>3.2588 |
| 3 | Every nontrivial cut flattening rank `>=minrank_F(C7)=4`; in fact `>=H_f^F(C7)=7/2` | proved using prior `minrank=4`,`H_f=7/2`; cut-floor self-contained | §2; ranks computed in `outputs/verify_obstruction.json`; minrank=4 explicit M=U U^T |
| 4 | Monotone functions of cut-rank multiset `>=4`; geometric/convex combinations `>=4`; limits on `T^{⊗n}` `>=3.5`; Gaussian cut integral (normalized) `>=4` | proved | §2 Cor B1–B3 |
| 5 | `T_cover` GL-equivalent to `⟨4⟩`; all spectral points value 4; every (M1)–(M3) H `>=4`; w06 `[3.396,4]` → exactly 4 | exact-check | §3.3; `outputs/verify_obstruction.json` (`T_cover_GL_to_unit4`, `T_cover_spectral_pinned`, entropy audit) |
| 6 | Stage-34 Thm 34-T2.2/T2.3: `sr>=3.5`, `sr~>=3.5`, `ρ^θ>=3.5`, `F_θ>=3.5` (C), cut ranks `>=4` on all graph-universal sound families | prior-local; proof audited | §3.2, §6; source `S34_2_DISCONNECTED_4TENSOR_W323.md` |
| 7 | Mergen inference `F_θ(T)>=7/2` for all clique-fitting `T` | conditional; no gap under weak-fitting class | §3.2; superseded by #6 |
| 8 | Adapted P3 certificate `D={(2,2,1),(3,4,2),(6,6,0),(4,5,5)}`, ω `α=(0,-60,60,0)`, `β=(60,59,-60,-59)`, `γ=(-60,1,0,59)`; seals generic P3 `>=4` (degeneration-monotone) | exact-check | §5.1; `outputs/verify_adapted_certificates.json` (`min_per_i [61,1,1,118]`, 0 violations) |
| 9 | K3 adapted certificate `D={(0,0,0),(4,5,4),(1,1,2),(5,6,5)}`, ω `(0,0,1,1),(-60,60,59,58),(60,-60,-60,-59)`; not valid under P3 | exact-check | §5.1; `outputs/verify_adapted_certificates.json` (two P3 violations) |
| 10 | S30 clique certificate valid for clique-fitting (clique validity true), invalid under P3 via `(4,5,3)` exp `-1` | exact-check | `outputs/verify_obstruction.json` (`S30_certificate`) |
| 11 | No universal true-diagonal monomial degeneration (`2401/2401` infeasible) | proved analytically + exact counts | §5.2; `outputs/verify_adapted_certificates.json` (`true_diagonal_universal_no_go_counts`) |
| 12 | w4 8470 coordinate-weight 4-matchings structurally valid; histogram `{0:5278,1:2800,2:378,3:14}`; lead certs in list | exact-check | §5.3; `outputs/audit_w4_escapes.json` |
| 13 | w4 weight certificate `α=(0,-2,-4,-6,2,10,10)`, `β=γ=(1,2,3,4,4,5,0)` unique minimisers `{(0,6,6),(1,0,0),(2,1,1),(3,2,2)}` | exact-check | §5.3; `outputs/audit_w4_escapes.json` |
| 14 | Hyperedges `E_D` (7952 distinct, sizes 1:14,2:322,3:2338,4:5278); minimum hitting set 36 (LP 35); `>=21` nonzero off-diag ⇒ monomial `⟨4⟩<=_deg T`; escape supports `<=20` nonzero off-diag | exact-check (MILP optimal) | §5.3; `outputs/audit_w4_escapes.json`, `outputs/certificate_supports_audit.json` |
| 15 | w4 `p3_hitting_set.json` stale (Z len 56, O empty); `p3_universal_witness.json` docstring overclaims (`D_e` has 47/9 with 0/1 true-diag, not 3) | audit-finding | §5.3; `outputs/audit_w4_escapes.json` |
| 16 | 9 D7-circulant P3 escape supports (sizes 0, 7×4, 14×4); flattening ranks 7; size-7 have `Q=7` char≠2 | exact-check / partial | §5.4; `outputs/audit_w4_escapes.json`; no size-14 exact `Q` |
| 17 | Equivalence `∃φ:φ(T)<θ ⇔ ∃(M1)–(M3)H:H(T)<θ ⇔ Q~(T)<θ` | proved | §4.2 |
| 18 | Winning `T`: `Q(T)=3`, `Q(T^{⊗k})<θ^k` (`Q(T^{⊗2})∈{10,11}`, `Q(T^{⊗3})∈{33..36}`); spectral direct-sum budget r≤3; `R~(T)>=4` | proved/conditional as stated | §4.2 |
| 19 | No known theorem forces `Q~(T)>=3.5` or `>=θ` for all fitting `T`; `Q~>=θ` all T ⇒ equality branch; `Q~>=4` all P3 T unresolved | status/open | §4.2, §5.5 |
| 20 | Calibration: α(C7)=3, support sizes; α(C7²)=10 MILP+witness; C5 ranks 5, K2 rank1, edgeless2 rank2; G27 SRG verified, `rank_Q(I−A)=7<9`; `T_P3_ones` mod-3 rank drop 7→6 | exact-check | §6; `outputs/calibration.json`, `outputs/verify_obstruction.json` |
| 21 | CVZ entropy values `T_clique 4.87122263`, `T_cover 3.39604645`, `T_P3_ones 4.49459399`, `T_E12+ 3.43926539` | numerical | `outputs/verify_obstruction.json` (`cvz_entropy_audit_numerical`) |
| 22 | Analytic rank/bias fails G3 (not (M1)–(M3)), low values not capacity bounds | prior-local W2-13, not re-verified | §3.2 |
