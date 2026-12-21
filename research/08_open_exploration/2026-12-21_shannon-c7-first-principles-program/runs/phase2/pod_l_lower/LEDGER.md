# Pod L — PHASE 2 LEDGER: Q_H theta-tightness

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:**
`tree-6be26c8968d658d3`, `task-58`. Phase-0/1 ledgers:
`runs/phase0/pod_l_lower/LEDGER.md`, `runs/phase1/pod_l_lower/LEDGER.md`
(entries still valid unless updated).

| id | object / question | facts | calibration / checks | falsifier / blocker | status |
|---|---|---|---|---|---|
| P2-01 | The eight `Q_H` | quotient graphs on `F7²` from lines `H=⟨(1,b,c)⟩`, `bc≡±1`; `S_H=π(B3\{0})` size26 | all 8 GL(2,7)-isomorphic (explicit matrices, stabilizer6); lead/w3/w4/w5 independent | — | **EXACT** |
| P2-02 | Structure of `Q=Q_{1,2,3}` | 49 vertices, 637 edges, 26-regular, 3038 triangles, diameter2; `Aut=Z7²⋊C6` order294; rank-11 symmetric translation association scheme | spectra exact in cubic Galois groups; not SRG/edge-regular/distance-regular/PDS/Paley(49)/7-vertex product | no known-graph capacity theorem | **EXACT/computed** |
| P2-03 | Cube-frame structure | `S_H` union of 21 affine cube frames; 168 `M∈GL(2,7)` with `M(B2\0)⊆S_H`; `T=S∪{0}` bijective cube image, nonuniform diff distribution | w5 `q_structure.json` | not a difference set/tiling | **EXACT** |
| P2-04 | α(Q), ω(Q), χ | α=4 exact (735 max 4-sets, counts `1,49,539,1372,735,0,0`); ω=8 exact; `8≤χ≤15` | w4; lead; w5 | — | **EXACT / bounds** |
| P2-05 | θ(Q)=θ(C7)³/7 | 5.216754752740535 exact; rational upper cert `437986921/83956736=5.216816921` PSD-exact; CLARABEL 4.2e−8 | w4 `qh_exact.json`; Pod V exact proof | — | **EXACT** |
| P2-06 | Delsarte LP bound | = `θ(Q)` (5.216754752740533); 11 pair variables, 49 Fourier constraints | lead; w2 | no LP gap | **EXACT/numerical** |
| P2-07 | Schrijver θ′ | =`θ(Q)` on Q and `θ(Q)²` on Q²; `θ′(Q^n)=θ(Q)^n` all n (supermultiplicative + θ mult.) | lead; w2 | cannot separate Q | **PROVED/numerical** |
| P2-08 | Symmetry-reduced `θ(Q²)` | =`θ(Q)²=27.214530150240957`; 66 orbits, 20 edge orbits, 45 free vars; primal/dual diff 1.8e−12; unique invariant vertex | w3; w2; multiplicativity | no tightening | **EXACT + numerical LP** |
| P2-09 | Complement / clique cover | `θ(complement)=49/θ(Q)=9.392812644`; ω=8 ⇒ fractional clique cover `49/8=6.125`; Hoffman9.686066 | w2; w5; lead | weak bounds | **EXACT/numerical** |
| P2-10 | Haemers probes | const-diag `(42,49),(49,30),(49,49),(49,49)` F2,F3,F5,F7; local-search ranks 49,40,45,46; F2 CSP rules out symmetric rank-5 ansatz (15 odd vectors, 4816 nodes) | w2 `haemers_*` | no admissible rank≤5; fractional Haemers not implemented | **NEGATIVE search** |
| P2-11 | `α(Q²)` | ∈[20,27]; verified non-product 20-set (projection 17×10, 190 pairs 0 conflicts); corrected MILP timed out (1672 vars, 444,588 edges); theta upper floor27 | w5/w1; w4 audit | exact open | **EXACT lower + theta upper** |
| P2-12 | `α(Q³)` | ∈[80,141]; product 20×4=80 verified; direct greedy56; theta upper floor141 | w1; w5 | exact open | **EXACT lower + theta upper** |
| P2-13 | All-n lower rate | `Θ(Q)≥√20=4.472135955` via `W₂^k`; coset lift 980-word `C7^6` code rate3.151647805, 27440-word `C7^9`; linear lines 0/112/10808 admissible (rates ≤√7, 7^{1/3}) | w1; w5 | threshold B³/7≈4.9438; equality 5.21675 | **OPEN** |
| P2-14 | Homomorphisms/quotients | `C7²↠Q` bijective (168 maps); `C7³↠Q` quotient; `Θ(Q)≤Θ(C7)²` and `≤Θ(C7)³/7`; no Q→triangle-free/C7^m; no surjective Q↠C7^m; line quotients degenerate | w5 `q_maps.json` | no smaller reduction | **PROVED elementary** |
| P2-15 | Umbrella/Fourier defect on Q | flat rep rank17, handle `1/√θ=0.4378242272`; optimal invariant dual w `49^1,25.270744^2,14.024205^6,11.246539^6,2.227515^2,0^32`; max4-sets δ=.23324 φ∈[.093,.128]; 16-set Q² δ=.41208 φ=.05912 | w3 `q_theta_defect.json` | uniform gap missing | **PROVED identity; tests only** |
| P2-16 | **Q★: Θ(Q)=θ(Q)?** | positive ⇒ Θ(C7)=θ; negative ⇒ refutes Q target only | — | no proof / no strict bound | **OPEN** |
| P2-17 | w1 early invalid artifacts | q2_milp.json malformed constraints (not independent 10-set); q2_delsarte_lp.json infeasible n=1 (sign/allowed reversed) | Pod V `c7-v-w1`; w4 audit; w1 fixed scripts; old outputs overwritten/discarded; corrected MILP timeout | do not cite old values | **RETRACTED / corrected** |

## Status summary

- **Established:** structure/isomorphism/spectrum/Aut/association scheme of
  Q; α=4, ω=8; θ(Q)=θ³/7 exact; θ(Q²)=θ² exact; Delsarte LP=θ; Schrijver
  θ′=θ all n; α(Q²)∈[20,27], α(Q³)∈[80,141]; lower rate √20; homomorphisms.
- **Dead as separators:** Delsarte LP, Schrijver θ′ (equal θ), clique cover
  (6.125), complement theta, Haemers rank-5 symmetric F2 ansatz.
- **Open:** Q★ theta-tightness; strict upper obstruction (fractional Haemers
  or new functional); exact α(Q²)/α(Q³); all-n construction approaching
  θ(Q); uniform Fourier-defect gap.
- **Ledger bottom line:** no finite-only Θ claim; if `Θ(Q)=θ(Q)` then
  `Θ(C7)=θ(C7)`.
