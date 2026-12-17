# OPERATION C₇ CRASH — Phase 3 · seat `m1-global-cert` (task-55)

**Task.** Certify (or refute) global optimality of the n=2 coupling-constant minimiser for s∈[u₁,.60]. **Anchor** origin/main 9bdadb2 · wick, CPU only, no commits. Scripts live in `/tmp/m1-global-cert/` (not in repo; listed in §7). Tags [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. Corridor unchanged.

## 0. Bottom line (status at write time)

1. **[Proved] At s=u₁ the candidate is the global minimiser** (convex: W_{u₁}≽0 and W_{u₁}p*=m₁·1 on all 49 coordinates; then f_{u₁}(p)−m₁=(p−p*)ᵀW_{u₁}(p−p*)≥0). For s>u₁ the quadratic form is indefinite (20 negative eigenvalues at .56/.58/.60), so local KKT does not certify.
2. **[Numerical] Candidate re-verified** at s=u₁,.56,.58,.60: exact rational two-phase formula, KKT residual ≤1e−16, dual slacks >0, and **W_S≻0 on the candidate face** ⇒ unique global minimiser *on its face* (strictly convex there).
3. **[Numerical] DNN is frozen at θ⁻²=m(u₁) for every s∈[u₁,.60]** (recomputed; additive gaps 3.110e−4 / 1.413e−3 / 2.405e−3 at .56/.58/.60 — reproduces Phase 2's t*=2.405e−3). A DNN certificate cannot see any s>u₁.
4. **[Numerical, from Stage-30 receipts] K1 gap grows with s**: m_K1=.09108036/.09195463/.09276517 at .56/.58/.60 vs candidate .09116300/.09226539/.09325707 (rel. gap .091%/.337%/.527%). K1 also fails.
5. **Exact obstructions found** (for the natural certificates tried): (i) the KKT-Lagrangian diagonal shift cannot make the Hessian PSD — max_{μ≥0 on Sᶜ} λ_min(W−diag μ)=λ_min(W)<0; (ii) KKT-MILP is not closed in a 7-min run (dual bound .0777, incumbent .0941 — LP relaxation weak; a near-optimal 18-support KKT competitor at .093735 sits .000478 above the candidate); (iii) level-2 (K2) SOS SDP construction finished and its coefficient map is verified, but the final valid bound is **pending** (corrected run running).
6. **[Numerical] Independent global search finds the candidate as the best value at all three s**: SPDG multistart at .60 (120 starts): best .0932571 (25 hits), next best .0940619; .56 (80): best .0911630 (7), next .0912176; .58 (80): best .0922654 (19), next .0927417.

**No global-optimality certificate is claimed.** The remaining gap is exactly the relaxation gap of the degree-8 SOS relaxation (K2), which was constructed but whose corrected solve had not returned at write time (see §5).

## 1. Object and candidate (reconstruction)

C₇ on ℤ₇, A adjacency, W_s=I₇+sA, W_s^{⊗2}, m₂(s)=min_{p∈Δ₄₉} pᵀW_s^{⊗2}p, u₁=1/(2cos(π/7))=.5549581320873712.
Exact rational two-phase branch (from Phase 2): support S₂₁ on [u₁,s*], S₂₀=S₂₁∖{48} on [s*,.60], s*=.5635461759667169;
p_S = m W_{S,S}^{-1}1, m=1/(1ᵀW_{S,S}^{-1}1).
S₂₁={0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45,48}; S₂₀=S₂₁∖{48}.

| s | a phase | m₂(s) | u_min | dual-slack min | λ_min(W_S) | #neg eig W |
|---:|---|---:|---:|---:|---:|---:|
| u₁=.5549581321 | 21 | .090851972282 | 7.44e−3 | 0 (≤1e−17) | .1281 | 0 |
| .560000 | 21 | .091162998135 | 3.32e−3 | 3.80e−4 | .1243 | 20 |
| .580000 | 20 | .092265387711 | 4.66e−3 | 3.27e−3 | .1097 | 20 |
| .600000 | 20 | .093257070168 | 2.28e−3 | 6.69e−3 | .0963 | 20 |

- [Numerical] KKT condition (Wp*)_i=m on S, ≥m on Sᶜ holds at every point (the equality residual ≤1e−16); dual slacks are the listed min.
- **[Proved] face-uniqueness**: λ_min(W_S)>0 (≥.0963) ⇒ f is strictly convex on the face {p≥0: supp⊂S}, so any KKT point on that face is its unique global minimiser.
- [Proved] at u₁: λ_min(W)=0 and W_{u₁}p*=m₁1 on all 49 coordinates (dual slacks ≡0), hence f_{u₁}(p)−m₁=(p−p*)ᵀW_{u₁}(p−p*)≥0 for all p∈Δ. This is a complete global-optimality proof at the endpoint s=u₁.
- [Numerical] s>u₁: λ_min(W)=−.01926/−.09747/−.17856 at .56/.58/.60 (20 negative eigenvalues), so neither W nor W−mJ is PSD; the convex endpoint argument stops at u₁.

## 2. Relaxations that fail (measurements, s∈[u₁,.60])

**DNN (PSD+nonnegative; = Parrilo K₀, = Level-0).** Solved max m s.t. W_s^{⊗2}−mJ∈PSD+N (CLARABEL).
`m_DNN = .090851972` at s=u₁,.56,.58,.60 — **exactly m(u₁)=θ⁻² in every case** (numerically constant to 1e−9).
So DNN is blind to s>u₁ and its gap is the whole s-increment: .56: 3.110e−4, .58: 1.413e−3, .60: 2.405e−3 (=Phase-2 t*).
This reproduces the Phase-2 DNN failure and sharpens it: the number is θ⁻², not a loose bound.

**K1 (Parrilo level-1: (Σx²)·f_M SOS of cubics; equivalently, after sign-flip+translation averaging, (Σy)(yᵀMy)=Σ_i y_i(yᵀH_i y)+nonneg cubic, H_i≽0 — the Stage-30 `K1`).**
Stage-30 certified values (read from `s30_1_receipts.json`; not re-solved here):

| s | m_K1 | candidate | gap | rel. gap |
|---:|---:|---:|---:|---:|
| .560 | .091080357 | .091162998 | 8.26e−5 | .091% |
| .580 | .091954625 | .092265388 | 3.11e−4 | .337% |
| .600 | .092765171 | .093257070 | 4.92e−4 | .527% |

K1 leaves a gap that grows with s; no K1 dual certificate exists for the candidate at s>u₁.

**KKT-Lagrangian diagonal shift (a standard sufficient condition).** The exact identity
  f(p)−m = (p−p*)ᵀW(p−p*) + 2Σ_{i∉S}λ_i p_i  (λ_i=(Wp*)_i−m>0)
gives: if ∃μ_i≥0 (i∉S), μ_i=0 on S, with W−diag μ≽0, then f(p)−m=(p−p*)ᵀ(W−diag μ)(p−p*)+2Σλ_i p_i+Σμ_i p_i²≥0.
**This sufficient condition fails sharply**: max_{μ≥0 on Sᶜ} λ_min(W−diag μ) = λ_min(W) exactly (.56: −.019260; .58: −.097467; .60: −.178558) — the diagonal shift gives zero improvement. [Numerical, SDP solved with CLARABEL; SCS agrees].
(Also tested: 20 random log-normal diagonal scalings of the DNN problem; best value = m(u₁), never larger — DNN stays frozen; not a proof, an obstruction signal.)

**KKT-MILP (exhaustive local-minimum certificate attempt at s=.60).** Variables p,m,z∈{0,1}^49: Σp=1, Wp−m1≥0, Wp−m≤M(1−z), p≤Mz, p≤m, argmax p at 0; plus Stage-30 valid cuts (i)–(iv) (Hamming-1 pair, 2×2 clique, row/column fiber, p_i≤m). HiGHS:
- no cuts: 120 s → incumbent .09373481 (18-support KKT point; residual ~8e−7), dual bound .06449, gap 31%.
- with cuts: 419 s → incumbent .09408245, dual bound .07774234, gap 17.4% (killed).
**Not closed**: the LP relaxation with fractional z is weak. The incumbent also shows a near-optimal KKT competitor at .093735 only .000478 above the candidate (many KKT points lie in [.0933,.0943]: see §4).

## 3. Candidate is the best point found by independent global search [Numerical]

Spectral projected gradient (simplex projection, BB step), random Dirichlet starts (concs .1–3), at fixed s:

| s | starts | best value (hits) | candidate | next best local min | distinct local-min values |
|---:|---:|---:|---:|---:|---:|
| .56 | 80 | .0911630 (7) | .091162998 | .0912176 | 36 |
| .58 | 80 | .0922654 (19) | .092265388 | .0927417 | 19 |
| .60 | 120 | .0932571 (25) | .093257070 | .0940619 | 21 |

No start beat the candidate. At .60 the local minima cluster in [.09326,.09426]; at .56 the second-best is only 5.5e−5 above. This is evidence, not a proof. (T7 from Phase 2 is consistent.)

## 4. Parrilo level-2 (K2) SOS: construction and status

**What K2 is (after sign-flip averaging, with y_i=x_i²).** Parrilo level 2 is the cone
  (Σ_i x_i²)²·Σ_{ab}M_{ab}x_a²x_b² ∈ SOS of quartics in x.
Sign-flip averaging (Z₂)^49, then translation averaging (ℤ₇²), reduce it to a tractable exact form:
  (Σ_i y_i)²·(yᵀMy) = Σ_{α≤β} Q_{αβ} m_α(y)m_β(y) + Σ_{i<j} y_i y_j (yᵀ H_{ij} y) + Σ_{i<j<k<l} c_{ijkl} y_i y_j y_k y_l,
  m_α=y_i y_j (1225 degree-2 monomials), Q≽0 (1225×1225 PSD Gram), H_{ij}≽0 (49×49), c≥0.
The three pieces are exactly the parity-0 / parity-{i,j} / parity-4 blocks of the sign-flip-invariant quartic SOS (e.g. x_i³x_j·x_i x_j x_k² ↔ y_i y_j·y_k y_l).

**Size after block diagonalization (translation → Fourier; 24 momenta pairs, 24 difference classes).**
- Q: 49 momentum blocks 25×25 (k=0 real symmetric; 24 conjugate Hermitian pairs ⇒ 24 real 50×50 blocks); 15,325 real parameters.
- H: 24 symmetric 49×49 PSD blocks (one per difference class); 29,400 parameters.
- c: one nonneg variable per orbit (folded into the 4324 inequalities); total 44,726 parameters + m.
- Constraints: one per translation orbit of degree-4 monomials y^e — **5525 orbits**: 1201 equalities (types 4,31,22,211) + 4324 inequalities (type 1111).
- [Numerical] **coefficient map verified independently**: random Q,H blocks, coefficient vector via the 714,925-nonzero sparse map vs direct evaluation of the polynomial at random y — agreement 3.5e−11 (three trials).
- [Numerical] orbit/block counts: 5525 = 1+48+24+1128+4324 (types (4),(3,1),(2,2),(2,1,1),(1,1,1,1)); parameter counts as above.

**Status.** The K2 SDP was built and fed to CLARABEL/SCS. A first SCS run returned m=.098775 > candidate — impossible for a valid relaxation — which exposed a sign/index bug in my complex-Hermitian→real-symmetric block realification (the correct realification is [[A,−B],[B,A]], B skew; eigenvalues equal those of Q, each doubled — verified after the fix). That run is **invalid and discarded**. The corrected solve was launched at 22:56 ET and is **still running at write time**; no valid K2 bound is claimed. (Bug impact is *optimistic* bound only; the equality map was unaffected and is independently verified.)

**The exact obstruction (what would have to be certified).** Given the failure pattern above, the candidate's global optimality at s>u₁ is equivalent to
  W_s^{⊗2}−m₂(s)J ∈ COP  (copositivity), or (after K2) the SOS condition of §4;
the measured hierarchy values are m_DNN=m(u₁) <. m_K1 < m₂(s). The remaining question is whether level 2 closes: **K2 value pending**. If K2 also stops short, the obstruction is a genuine finite-degree SOS gap — the dual pseudo-moment (K2 dual) is the witness.

## 5. What is proved vs. not (honest ledger)

- [Proved] s=u₁: global optimality. [Proved] on the candidate's own face: unique global minimiser (W_S≻0, KKT).
- [Numerical] all candidate numbers, dual slacks, FFT checks; DNN values at 4 s (DNN=m(u₁) exactly); K1 gaps from receipts; diagonal-shift failure; multi-start search results; K2 construction/map verification.
- [Refuted] (as a certificate route) DNN: no s>u₁ certificate, bound frozen at θ⁻²; KKT-Lagrangian diagonal shift: no μ works; KKT-MILP in the tested formulation: not closed in 7 min.
- **Open**: valid K2 bound (running), hence no global-optimality proof for s∈(u₁,.60]. The rational two-phase candidate is consistent with every global test performed and is the best point found at all s.

## 6. Relations / prior art (cross-pollination)

- Phase 2 M1 (entropy-mechanism task-48): exact rational two-phase branch, s*, Sturm LC₂, DNN t*=2.405e−3; Phase 1 itgap-proof (task-46): Δ₂ values, conditional IT-GAP; Stage-30 (S30_1_COUPLING_LAMBDA): K1 envelope (m_K1), KKT-MILP for s≥.70.
- This seat confirms Phase-2's t* by an independent DNN solve, and pins its value to the θ⁻² constant; shows K1 fails with a growing gap; constructs (and verifies) the level-2 SDP that is the natural next gate. The IT-GAP chain (LC₂ conditional on global optimality) remains conditional on exactly this step.
- If K2 returns m_K2=m₂(s) at all four s, the conditional Sturm/LC proof of Phase 2 becomes unconditional after a rational SOS certificate is extracted; if m_K2<m₂(s), the dual K2 certificate is the exact obstruction.

## 7. Files (wick, /tmp/m1-global-cert/)

`inspect1–5.py` (support, spectra, Hessian, Fourier); `sdp_mu2.py` (Lagrangian diagonal-shift SDP); `dnn_check.py` (DNN); `scaled_dnn.py`; `multistart2.py`, `multistart_5658.py` (SPDG multistart); `kkt_milp.py`, `kkt_milp2.py` (KKT-MILP, logs milp060*.log); `k2_build1/2.py` (orbits, map), `k2_target.py`, `k2_verify.py` (map check), `k2_solve.py` + `k2_060*.log` (K2 SDP).

## 8. Repro one-liners

`CUDA_VISIBLE_DEVICES= PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B -W error <script>` from `/tmp/m1-global-cert/`.
`python -B -W error k2_solve.py 0.60 SCS` (K2; pending), `dnn_check.py` (DNN table), `multistart2.py`/`multistart_5658.py` (global-search table).
