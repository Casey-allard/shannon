# Pod L — PHASE 1 LEDGER

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:** `tree-6be26c8968d658d3`,
`task-56`. Phase-0 ledger: `runs/phase0/pod_l_lower/LEDGER.md` (all entries
still valid unless updated below).
**Status symbols:** PROVED, EXACT, NUMERICAL, DEAD, LIVE/OPEN, REFUTED, EXTERNAL.

| id | object / idea | definition & laws | calibration / checks | falsifier / blocker | status |
|---|---|---|---|---|---|
| P1-01 | Vertex-weighted theta `θ_λ(G)` basis SDP | `max Σ√(λ_aλ_b)X_ab`, `X≽0`, `TrX=1`, `X_ab=0` edges | C5=√5, C7=θ, K2=max, edgeless=sum; agrees with blow-up all tested | — | **PROVED identity; numerical SDP calibrated** |
| P1-02 | **Compression ceiling** `θ_w(G_A)≤θ(C7)^m` | lead proof `Z=W X W^T`, `W_{v,a}=1_{v∈A_a}/√w_a`; w3 flat orthonormal rep proof | `Z=WXW^T` checks trace1, edge zeros ≤2e−11, `<J,Z>=spectral value`; excess ≤2.3e−7 (tolerance) | equality forces `θ_w=θ^m`; not sufficient | **PROVED (two proofs)** |
| P1-03 | Perfect-conflict-graph no-go | `G_A` perfect ⇒ `θ_w=α_w≤α_m<θ^m`; covers `s≤4`, bipartite, chordal, comparability, disjoint cliques | 68/72 m1 perfect types `θ_w=α_w≤3`; w3 fractional clique cover | only perfect class excluded | **PROVED** |
| P1-04 | `m=1` equality classification | `θ_w(G_A)=θ` iff all-7-singleton | exhaustive 1317 families / 72 types; unique max; second best `1+√5=3.236068`; analytic via unique `X*` | no other m1 tight system | **PROVED + EXACT** |
| P1-05 | Refuted no-go class `{sizes≤α_m/2}` | contains universal singleton system; `θ_w=θ^m`, `R_m=Θ` | w3 Prop. E; m1 singleton | excluding it would prove `Θ<θ` | **REFUTED as free no-go** |
| P1-06 | Umbrella equality architecture | `1−|S|/θ^n=‖C^{⊗n}−proj‖²`; `R_m=θ` requires `θ_w=θ^m` + vanishing handle defect | w3 Theorem D; `m=2` weights (3,3,3,3) verified error 1.7e−11, φ₄=0.03890 in bounds | defect gap unproved | **PROVED identity; OPEN gap** |
| P1-07 | Product-code defect identity | `D(C_W(A))=θ^{mN}|S|−|S|²` identically | w3 §4; verified | tautology; no new bound | **TAUTOLOGY (killed as route)** |
| P1-08 | Noninteger/real weights | `θ_λ(G_A)≤θ^m max_a(λ_a/w_a)`; λ=cw trivial; λ≤w strict below | w3 Prop. G; w5 Dirichlet 39/40 collapse; w1 reweighting up to root 5.29 (unrealizable) | no new realized tight system | **PROVED bound; no candidate** |
| P1-09 | Exact `m=2` catalog | all maximal codes: 83,181 `{7:28,8:9016,9:73157,10:980}`; 980 10-codes = 3 Aut orbits (392,392,196) | lead enumeration; w4 independent | finite only | **EXACT** |
| P1-10 | Disjoint max-code families at m=2 | sizes 2/3/4: 85,946 / 974,316 / 1,537,718; max size 4; all complete conflict ⇒ `R_2=√10`, `θ_w=10` | w4 Burnside orbits 244/2498/3993; rational PSD upper ~10.000002 | no θ gain | **EXACT / DEAD as θ route** |
| P1-11 | Induced singleton subsets `U⊂C7^2` | `θ_w` for `|U|=15,20,25,30,35,40,45,49`: 9.99999994, 9.99999990, 10.03713388, 10.04142323, 10.68803301, 10.90765621, 10.97384479, 11.00691584 | w4; exact `θ²>11.00646976`; only full 49 reaches θ² | proper subsets screen <θ | **NUMERICAL / EXACT comparison** |
| P1-12 | Single separated-pair merges (m=2) | merging 2 non-related points into weight-2 version keeps `θ_w≈θ²` | lead `11.00691572`; optimal-face block-constancy SDP `11.006915697` vs θ²`11.006915699`; w1/w3/w4 agree ≤2.3e−7 | equality θ_w=θ² not singleton-only; capacity unknown | **NUMERICAL (θ_w-tight)** |
| P1-13 | Merging larger codes (m=2) | one 10-code: `10.88362`; line7: `11.005058`; k=6,9 points roots 3.3166/3.3106; whole 10-code root 3.296932; 9 shapes roots 3.29693–3.31361 | lead; w4 C0/C1/C2 10.88361983/10.86976286/10.86133961 | all `<θ` | **NUMERICAL** |
| P1-14 | Random/small m=2 systems | 66 partial colourings max root 3.01693<θ; 60/66 `θ_w=α_w`; 10 small systems s=4..8 `θ_w=α_w`; exact N=1,2,3 = powers of α_w | w1; routes exact 3, 2.828427, 2.645751 | no near-θ | **NUMERICAL / exact MILP** |
| P1-15 | Pair-partition m=2 (24 pairs+1) | random partition 158/300 conflict edges; `θ_w=9.012767` root≈3.0021; N1 weighted MIS=9; N2 MILP time limit incumbent 6 | lead `pair_partition.py` | dense conflicts far below θ | **NUMERICAL / limited** |
| P1-16 | Orbits/cosets m=2 | line-coset `s=7,w=7`: `θ_w=7`, root √7; 24 translation-orbit systems max root 3.00000007 (23/24 SDP-tight); induced |U|=44 root 3.309963<θ | w5; w1 | gauge sectors below | **NUMERICAL** |
| P1-17 | Non-tight near cases m=2 | exact N=2 weighted MIS: s=17:52 root2.68535 vs θ_w^1/2 2.690829; s=19:65 root2.83941 vs2.85058; s=18:49; s=22 timeout | w1 `nontight_eval.txt` | finite near-tight only | **NUMERICAL/EXACT MILP** |
| P1-18 | **Coset lines m=3 / quotient target** | 44 independent lines; 8 tight `H=⟨(1,b,c)⟩`, `bc≡±1`: `(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)`; `θ_w=θ³`; `Q_H` on Z7²: degree26, `θ(Q_H)=θ³/7=5.2167547527`, `α=4` exact; conditional `Θ(Q_H)=θ(Q_H)⇒Θ(C7)=θ` | w5 `tight_candidates.json`; greedy 16-set in Q_H^2 lifts to 784-word C7^6 code rate 3.036589 | **θ(Q_H)-tightness open** | **EXACT/CONDITIONAL — prime finite target** |
| P1-19 | Recursive products | `H_{A×B}=H_A⊠H_B`; `θ_w` multiplicatively; root √(r_A r_B)≤max; fixed points constant | w5 21-version product `63=9·7`, root 2.817313; Phase-0 Lemma 2.1 | no product/re-encoding gain | **PROVED/CHECKED; DEAD as θ raiser** |
| P1-20 | Orthonormal/theta-primal weights | `X*` row, `M*X*=0`, `G=7X*` eigenvalues `(θ,y,y,0,0,0,0)`, handle `√(θ/7)`; all nonuniform derived weights collapse `θ_w=α_w` (values 2.603875, 3.682333, 3.207751, 11.996542) | w5; w3 flat rep | no tight weight | **PROVED/NUMERICAL; no candidate** |
| P1-21 | Fractional/Delsarte weights | random Dirichlet 39/40 collapse; Delsarte fractional m=2 roots 4.951005,1.859594,13.679818 | w5 | none θ-tight | **NUMERICAL; DEAD** |
| P1-22 | Gauge/orbit screens m=2,3 | signed-perm root3; sign-flip ≤3; coord-perm 3.234606 (m2), 3.168826 (m3) | w5 `block_systems.json` | all below θ | **NUMERICAL; DEAD** |
| P1-23 | Exact MILP/engine + rational PSD | exact per-point checks; Aut orders 14/392/16464; MILP weights C7 single 3,10,31(tl; 33 external), C5 2,5,10, edgeless 3,9,27, m2 10-code 10,100,1000, m3 splits 33,1089,35937; Fraction-LDL PSD certificates s≤12 | w4 | only small s certified | **EXACT engine** |
| P1-24 | Arithmetic systematic reduction | `H={(u,uB)}`; `uB∉B_m` for nonzero u∈{−1,0,1}^L | w2: (m,L)=(4,6) n=10; (5,7) n=12 verified | recovers known bounds only | **PROVED/EXACT** |
| P1-25 | `D_7(5)∈{12,13}` | still open; best nondegenerate residual R=8; MILP cutting-plane nonconvergent; 7×5 set-cover reduction INVALID (false negatives) | w2 `best_m5_L8_R8.json`; README warning | no proof; no 13-witness | **OPEN; invalid reduction recorded** |
| P1-26 | Density >2.5 / algebraic families | `D_7(7)≥18` residual 216/260; no improvement; affine tests weak; no line F7² avoids D2; 8/57 lines F7³ avoid D3 | w2 | no positive family | **OPEN / no improvement** |
| P1-27 | Finite θ_w-tight but capacity-open systems | list: single pair merges (m2), 8 coset lines (m3), full singleton systems all m | P1-12, P1-18 | need weighted capacity bound `<θ^m` | **OPEN (key gap)** |

---

## Summary changes from Phase 0

- **New proved:** compression ceiling `θ_w(G_A)≤θ^m` (P1-02); perfect-graph
  no-go (P1-03); `m=1` equality classification (P1-04); umbrella equality
  architecture + product-code tautology (P1-06/07); noninteger weight bound
  (P1-08); recursive product multiplicativity (P1-19).
- **New exact/numerical:** m=2 catalog/orbits/disjoint families (P1-09..11);
  θ_w-tight merges (P1-12); coset quotient target `Q_H` (P1-18); exact MILP
  weights and rational PSD small certificates (P1-23); systematic arithmetic
  reduction (P1-24).
- **Refuted/dead:** `{sizes≤α_m/2}` no-go (P1-05); product-code defect as new
  constraint (P1-07); fractional reweighting (P1-21); gauge/orbit sectors
  (P1-22); cyclic/nonlinear arithmetic (P1-26); row-type set-cover reduction
  for `D_7(5)` (P1-25).
- **Live/open:** L★ (θ-tight capacity), weighted-capacity gap for θ_w-tight
  candidates (P1-27), `Q_H` theta-tightness (P1-18), `D_7(5)` and density
  (P1-25/26), uniform Fourier-defect gap (Phase-0).
