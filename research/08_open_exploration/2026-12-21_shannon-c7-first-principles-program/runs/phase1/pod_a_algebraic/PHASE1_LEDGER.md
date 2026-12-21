# PHASE1_LEDGER.md — Pod A Phase 1 claim ledger

Status vocabulary: **proved** (all-n/written proof), **computer-assisted**
(exact integer/rational/MILP/LP certificate or exhaustive check),
**numerical** (local/random search only), **prior-art** (subsumed by recorded
Stage-27/18 work), **refuted** (explicit counterexample), **open**.

## A. Target 1 — Theta_box / PSD box-secant

| id | statement / object | status | evidence |
|---|---|---|---|
| A-P1 | `Θ_box(C₇)=liminf_n Φ_box(C₇^n)^{1/n}`, `Φ_box=1+r_+^neg`, sign-rank identity, cohom monotonicity, torus law | **prior-art** (Stage-27 `spectrum_proposals.md` L266–309; Stage-18 `geometry_r4b.md` G4B.1) | `c7-a-w2/outputs/prior_art_audit.json` |
| A-P2 | Block-simplex lift: clique cover `m` of `H₁`, strict Gram rank `s` of `H₂` with nonedge margin `−ε` ⇒ `r_+(H₁⊠H₂) ≤ m·s+(m−1)` (and `Φ_box(G⊠H) ≤ \barχ(H)Φ_box(G)`) | **proved** (prior Stage-18; re-derived) | `c7-a-w1/outputs/02_lift_C7_4.json`; `c7-a-w2` lift-rate |
| A-P3 | `\barχ(C₇²)=14` | **computer-assisted** exact MILP | w1/w5 outputs |
| A-P4 | `\barχ(C₇³)=49` exact | **computer-assisted** (exact: slice-counting lower bound + explicit 49-box cover) | `c7-a-w1/outputs/01_clique_cover_c7_3.json`, `c7-a-w5/outputs/clique_cover_c73.json` |
| A-P5 | `r_+(C₇³)=41` (prior block-simplex `V_41`, `Φ_box(C₇³)≤42`) | prior-art/computer-assisted | Stage-18; w1/w2 read |
| A-P6 | **`r_+(C₇⁴) ≤ 146`** via integer `V∈Z^{2401×146}`: positive diagonal, all 2,785,160 nonedges negative (max −1), rank 146 mod primes/float | **computer-assisted**, independently verified by lead and w5 | `agents/lead` check; `c7-a-w1/outputs/witness_C7_4_rank146.npy` + `02_lift_C7_4.json`; `c7-a-w5` receipt |
| A-P7 | `r_+(C₇⁴) ≥ 107` via `α(C₇⁴)=108` (prior anchor) | **proved** given prior α | Leaf; w2 lower-bound audit |
| A-P8 | `r_+(C₇⁴) ≤ 120` target | **not achieved**; rank≤120 neither constructed nor proved impossible | w1 truncation/optimization logs |
| A-P9 | Truncations to ranks 145,128,120,115,110,107 are not strict Grams; k=120 L-BFGS 20 iters not feasible (max +5.72e−6) | **numerical** | `c7-a-w1/outputs/03_truncation_probe.json`, `04_optimize_k120.log` |
| A-P10 | Aut(C₇^n)-symmetric (wreath) minimal strict-Gram ranks n=2,3,4 = 16,74,448 | **computer-assisted** exact MILP (status 0) | `c7-a-w2/outputs/symmetric_bounds_c7_4.json` |
| A-P11 | Explicit wreath-symmetric rank-16 strict Gram on C₇² (refutes recorded `D₇×D₇` floor 24; 24 was Lovász canonical rank) | **computer-assisted** | `c7-a-w2/scripts/verify_wreath_rank16.py` output |
| A-P12 | Translation+sign-flip symmetric C₇⁴ incumbent rank 312 (25 s MILP, time limit) | **numerical upper bound** | `c7-a-w2/outputs/symmetric_bounds_c7_4.json` |
| A-P13 | `q_b=\barχ(C₇^b)` submultiplicative; `ρ=lim q_b^{1/b}` exists; `ρ∈[7/2, 49^{1/3}]`; `q_b≥4(7/2)^{b−1}`; iterated block-simplex lift rate `≤ρ` | **proved** + exact q₂,q₃ | `c7-a-w2/outputs/lower_bounds_and_lift_rate.json`; w1 m₃=49 |
| A-P14 | Fractional clique cover lower bounds also miss target: rank ≥127.625 (split3+1) or ≥133.75 (split2+2) | **proved** (from `\barχ_f=(7/2)^n`) | PHASE1_BLOCKER |
| A-P15 | Lower bound audit: only `r_+(G)≥α(G)−1`; `n/χ−1≤28.64`, `n/χ_f−1≤80`, `ω_f(\bar)-1=11.25` invalid (contradicted by r_+(C₇²)≤10) | **proved/refuted** | `c7-a-w2` lower-bounds output |
| A-P16 | Rank-constrained SDP infeasibility at C₇⁴ for ranks 107..120 | **not run** (heavy: ~2.6–2.9e5 vars; `c7-a-w3` recorded honest status) | w3 `psd_lower_bound_screen.json` |
| A-P18 | Lower-bound screen: Forster bound on natural sign matrix 1.558,1.581,1.187,1.072 (n=1..4, useless); adjacency inertia gives independence upper bound not r_+; trace/CS trivial; fractional/vector-chromatic collapse to α−1 | **proved/refuted screen** | w3 `psd_lower_bound_screen.json` |
| A-P19 | Reconstructed V₄₁ rank 41 (all 54,194 nonedges negative, max −0.01317255); rank-10 C₇² witness re-verified; DP lift roots n=1..6: 3, 3.316625, 3.476027, 3.522737, 3.579938, 3.594249 | **computer-assisted** | w3 `lift_and_cover_bounds.json` |
| A-P17 | Missing power law `r_+(C₇^{2k})≤11^k−1` (or any c<θ) / falsifier `liminf≥θ` | **open** | — |

## B. Target 2 — G_p Schatten-p block functional

| id | statement / object | status | evidence |
|---|---|---|---|
| B-P1 | `G_p(G)=inf_{d,M} ||M||_p^p/d`; normalization `α≤G_p`, induced monotone, strong-product submultiplicative; `G_p=n` p≥1; `G_p→H_f` p→0⁺ | **proved** (Phase-0 w4, reproduced) | w4 README/submission |
| B-P2 | Phase-0 claim `G_p(G)≥n^p` for 0<p<1 is **open / not refuted**: w4's first-draft `M=UU*` counterexample is invalid (Pod V `c7-v-w1`: singular values n×d ⇒ value exactly n^p). Valid bound only `(1/d)Σσ_i^p≥n^p d^{p−1}` from `Σσ_i≥nd` | **open; invalid counterexample withdrawn** | Pod V `phase1_additional_audits.json`; w4 patched files |
| B-P3 | Exact clique witness `N_q` (d=2): symmetric integer, diag blocks `I₂`, nonedge blocks 0, `N_q²=2N_q`, trace `2q` ⇒ singular values 2 (q times), 0 (q times), rank q | **computer-assisted exact** | `c7-a-w4/outputs/clique_rep_certificate.json`; w5 verification |
| B-P4 | `G_p(C_q) ≤ (q/2)2^p`; for C₇ `G_p(C₇)≤3.5·2^p` for all p>0; rational interval width 2.8e−27 | **computer-assisted** | w4/w5 receipts |
| B-P5 | C₇ exact upper values: 3.512151 (p=1/200), 3.524344 (1/100), 3.548858 (1/50), 3.623427 (1/20), 3.751207 (1/10), 4.020444 (1/5), 4.309005 (3/10), 4.949747 (1/2), 5.685767 (7/10), 6.531231 (9/10), 6.761554 (19/20) — all >θ | **computer-assisted** | w4 outputs |
| B-P6 | Rigorous window `3.2588407547461085 ≤ G_p(C₇) ≤ 3.5·2^p` all p∈(0,1); lower from power bound `α(C₇^m)^{1/m}→Θ_lo` | **proved** | w4 `gp_lower_bounds.json` |
| B-P7 | Block-circulant/Z₇-Fourier ansatz d=1..5,7: best values 5.0632(d1), 3.51215(d2=clique), 5.8150(d3), 6.0236(d4), 6.0509(d5), 6.0115(d7) | **numerical** | `gp_blockcirculant.json`, `gp_blockcirculant_d7.json` |
| B-P8 | General d=2 Monte Carlo 7000 samples incl. similarities: best min-over-p 3.512637 (≈clique profile); d=3 1500 samples best 6.8854; diff ev worse 7.30/8.19/10.42 | **numerical** | `gp_global_scan.json`, `diffev_gp.json` |
| B-P9 | PSD weighted fractional-clique-cover subclass d=2 (301 LP vertices, 40 starts) best = 3.5·2^p; d=4 best worse (4.01–5.24) | **computer-assisted/numerical** | `gp_weighted_cliques*.json` |
| B-P10 | Seeded basin search d=2,d=4: no seed improves clique witness at p=.02,.1,.3,.5 | **numerical** | `gp_seeded_basin.json` |
| B-P11 | Lead general real d=2 multistart L-BFGS (60 starts/p, 56 params incl. perturbed witness) recovers exactly `3.5·2^p` at p=.005..0.5; no nonuniform dip | **numerical** | `agents/lead/outputs/gp_d2_general_search.json` |
| B-P12 | Abstract spectral relaxation (trace=7d, Fan top-3d product≥1, rank≥7d/2, σ≥0) admits `Σσ^p/d<θ` at d=2 for p∈[.05,.2] (SLSQP, nonconvex) ⇒ naive singular-value inequalities insufficient | **numerical** | `agents/lead/outputs/gp_spectral_relax.json` |
| B-P13 | `G_p(C₇) ≥ θ(C₇)` / `G_p≥H_f` theorem | **open** | — |
| B-P14 | Explicit d-representation with `Σσ_i^p/d<θ` | **not found** | all searches |

## C. Cross-cutting

- Certified corridor unchanged; no finite-level value promoted to a Θ bound.
- Prior-art duplicate acknowledged: Phase-0 `Θ_box` closure = Stage-27
  Mechanism 3; block-simplex = Stage-18 G4B.1. Phase-1 novelty is limited to
  exact finite computations (m₃=49, rank-146 witness, symmetric ranks,
  wreath rank-16, lift-rate theorem, G_p certificate/searches/correction).
- `c7-a-w3` delivered late (lower-bound screen, V₄₁ reconstruction, lift
  bounds); the rank-constrained SDP at ranks 107..120 on C₇⁴ remains not
  run and is a Phase-2 item. See PHASE1_RESULTS §4.
