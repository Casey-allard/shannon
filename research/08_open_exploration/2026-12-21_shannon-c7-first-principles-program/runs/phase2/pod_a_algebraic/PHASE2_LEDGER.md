# PHASE2_LEDGER.md — Pod A Round 2 ledger (G_p only)

Status: **proved** / **computer-assisted** / **numerical** / **refuted** / **open**.

## A. G_p definition, laws, exact anchor

| id | statement | status | evidence |
|---|---|---|---|
| P2-1 | `G_p(G)=inf_{d≥1,M d-rep} ‖M‖_p^p/d`, `M_vv=I_d`, `M_uv=0` ordered nonedges; `α≤G_p`; induced monotone; `G_p(G⊠H)≤G_p(G)G_p(H)` | **proved** | Phase-0/1 w4; w2 exact identities |
| P2-2 | `G_p(G)=7` for `p≥1` (C₇), `G_p→H_f(C₇)=7/2` as `p→0⁺` | **proved** | w2; w4/w5 |
| P2-3 | Exact d=2 clique witness `N₇`: `N²=2N`, trace14, rank7, σ=2(×7),0(×7) ⇒ `G_p(C₇)≤(7/2)2^p`; rational interval certificates width 2.8e−27; exact Fraction certifier (θ enclosure 3.73e−61) | **computer-assisted exact** | w5 `clique_rep_certificate`, `certify_clique_N7.json`; w4 |
| P2-4 | Rigorous window `3.2588407547461085 ≤ G_p(C₇) ≤ (7/2)2^p` (all p∈(0,1)); lower from tensor hierarchy/Θ_lo | **proved** | w3/w4 `gp_lower_bounds.json` |
| P2-5 | `G_p≥n^p` open/unrefuted; invalid `UU*` counterexample withdrawn; only fixed-d `(1/d)Σσ^p≥n^p d^{p−1}` | **open / correction** | w4 patched; Pod V audit |
| P2-6 | **Rank-7 d=2 classification:** every rank-7 d=2 rep of C₇ over C is block-diagonal similar to `N₇`; `M²=2M`; `spec={2⁷,0⁷}`; `∏σ_i≥2⁷`; `G_p≥(7/2)2^p` on rank-7 stratum; any counterexample has rank≥8 (d=2) or d≥3 | **proved** (w1; numerical confirmation: 58 corrected random starts M²−2M≤3e−11, P≥151.3) | w1 README §2/§3, `05_rank7_structure.json`, lead `gp_rank7_random_solutions_corrected.json` |
| P2-7 | Correctness correction: lead's first rank-7 script used an incomplete non-edge list (diffs 4,5 omitted); its low-P samples (`108.148`) are invalid; saved output marked INVALID; corrected script gives P≥151.3, confirming P2-6 | **refuted (lead bug)** | lead `gp_rank7_random_solutions.json` (INVALID), `gp_rank7_random_solutions_corrected.json` |

## B. Lower-bound screen

| id | statement | status | evidence |
|---|---|---|---|
| P2-8 | Trace/nuclear: `Σσ≥7d`, fixed-d `G_p≥7^p d^{p−1}` (→0 as d→∞) | **proved** | w3 |
| P2-9 | Rank `r≥3.5d` (H_f); alone no uniform p<1 bound | **proved** | w3/w4 |
| P2-10 | Fan: independent 3-set gives principal `I_{3d}` ⇒ `σ_i≥1` for i≤3d ⇒ `Σσ^p≥3d` ⇒ `G_p≥3` | **proved** | w3 |
| P2-11 | Frobenius `Σσ²=‖M‖_F²≥7d` ⇒ `7^{p/2}d^{p/2−1}` | **proved** | w3 |
| P2-12 | Tensor hierarchy: `M^{⊗m}` is d^m-rep of C₇^m ⇒ `G_p≥sup_m α(C₇^m)^{1/m}=Θ_lo=3.2588407547461085` | **proved** | w3 |
| P2-13 | PSD/Hermitian subclass: block PSD ⇒ `‖M_uv‖≤1`, block Gershgorin `λ∈[0,3]` ⇒ `Σλ^p/d ≥ (7−2/d)3^{p−1}`; exceeds θ only p≥0.3204; not general | **proved (subclass)** | w3 |
| P2-14 | Block-circulant lower bound `L_p(d)=(3d−1+(4d+1)^p)/d` (p<1) from rank/interlacing/nuclear; strictly below witness (e.g. p=.5: 4.0,3.8685,3.7165,3.5403,3.4 for d=2,3,5,10,20) | **proved** | w2 |
| P2-15 | Similarity-orbit theorem: `G_p(DN₇D^{-1})≥(7/2)2^p` for block-diagonal invertible D (product nonzero σ=2⁷, AM-GM) | **proved** | w2 `gp_exact_and_inequalities.json` |
| P2-16 | Insufficiency profiles: d=2 `(9,1^5,ε)` gives `(9^p+5)/2<θ` for p≤0.22; d=10 `(41,1×29,ε×5)` <θ up to p≈0.36; d=20 α₄-hierarchy profile 3.31672<θ at p=.1; relaxation DE 3.0009..3.6195 <θ for p≤.35 | **numerical/counterexamples to inequalities** | w3 `gp_lower_bounds_screen.json`; w4 `relaxation_global.json` |
| P2-17 | Product/nonzero-σ routes fail: valid d=2 rep with edge block tI₂, t=1.1 has nonzero σ product 0.0441<1; min σ₇ observed 0.617<1 | **proved / numerical** | w3 |
| P2-18 | Block-identity Schatten lemma `Σσ_i(M)^p≥d n^p` for diag blocks I_d, 0<p≤1 (open; numerically unrefuted for (2,2),(3,2),(2,3),(3,3),(4,2) at p=.1,.5,.9; J_n⊗I_d attains equality); would give G_p≥n^p, closing p≥log₇θ=0.6163 | **open/conjecture** | w4 `test_block_np.txt` |
| P2-19 | G_p(G)≥H_f(G) all G,p; and G_p(C₇)≥θ | **open** | no proof/counterexample |
| P2-20 | Explicit certified d-rep with Σσ_i^p/d<θ | **not found** | all searches |

## C. Structured search results (all ≥ witness / no improvement)

| id | family | result | status |
|---|---|---|---|
| P2-21 | block-circulant/Fourier d=1..5,7 analytic-gradient | d=1 5.0632 (min p=.05); d=2 witness exactly; d=3 5.815–6.37; d=4,6,7 worse; equality candidate conjecture `G_p^bc=(7/2)2^p` | numerical |
| P2-22 | d=2 full complex multistart (w4 ε-homotopy 19 seeds/p; w1 16 starts; lead complex analytic gradient) | best exactly N₇ values 3.512151, 3.548858, 3.623427, 3.751207, 4.020444, 4.949747, 5.685767, 6.531231; no improvement | numerical |
| P2-23 | d=3,4,5,6 seeded (identity, direct sums, padded witness, random) | d=4,6 reproduce witness; d=3 best 4.70–5.63; d=5 best 6.099 (p=.5) | numerical |
| P2-24 | Hermitian d=2, reflection B_-=B_+ | witness best at all p | numerical |
| P2-25 | rank-deficient alternating projection d=2 r=7..14, d=3 r=11..21 | exact r≥11 (d=2), r≥18 reached but huge profiles (5.755 at p=.02 …), no low-profile solution; w1 rank8 best 4.01072 | numerical |
| P2-26 | perfect-matching permutations (16,640), symmetric clique partitions (12,480), signed matchings (16,384+2,000 phases), 0/1 SA | N₇ unique best; exact formulas `7−k+k2^{p−1}` etc. | computer-assisted |
| P2-27 | PSD weighted fractional-clique covers d=2,4; D7-symmetric; random integer/rational 920; sparse 1120; similarity samples; diff ev; seeded basins | all ≥ witness or worse | numerical / exact certificates where rational |

## D. Conclusion

No sub-θ block representation; no `G_p≥θ` proof. The strongest new rigorous
result is the rank-7 d=2 classification (`N₇` — block-diagonal similarity —
is the whole rank-7 stratum; rank≥8 needed for any counterexample). The
sharpest remaining targets are P2-18 (block-identity lemma), P2-19
(`G_p≥H_f` / `G_p≥θ`), and P2-20 (explicit certified counterexample).
