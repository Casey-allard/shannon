# LEDGER.md — Pod A: object → definition → laws → calibration → falsifier → status

Status vocabulary: **proved** (all-n theorem/lemma, written proof),
**computer-assisted** (exact/interval or MILP/LP certified finite statement),
**numerical** (local/numerical evidence only), **collapsed** (reduces to a
recorded closure ≥θ or to an integer/known object), **refuted** (law fails, with
explicit witness/counterexample), **open** (well-defined but law/value missing).

## A. Lead / pod-level results

| id | object | definition (short) | laws | calibration | falsifier / blocker | status |
|---|---|---|---|---|---|---|
| A0 | integer obstruction (Lemma A) | any integer `F≥α` | — | `α(C7)=3`, `θ∈(3,4)`; `α(C5)=2`, `√5∈(2,3)` | none: proved | **proved** |
| A1 | `r_+`, `Φ_box=1+r_+` | PSD Gram `X_ii>0`, `X_ij<0` on non-edges; min rank | `α≤1+r_+` proved; induced-subgraph monotone | `r_+(C5)=r_+(C7)=2`; `Φ_box=3`; `Φ_box(C5²)=7`; `10≤Φ_box(C7²)≤11` (root≤√11<θ); `G27` numeric r=8 | NOT submultiplicative: `9=Φ_box(C7)^2<10≤Φ_box(C7²)`; Kronecker sign `(−)(−)>0` | **refuted as all-n bound**; finite-level object |
| A2 | `Θ_box(G)=liminf_n Φ_box(G^n)^{1/n}` | capacity closure | `Θ_box≥Θ` proved (L1.4); induced monotone | n=1:3, n=2:≤3.31662, n=3:≤3.4760 | MSL: `r_+(C7^{2k})≤11^k−1` (or any `c<θ`); open | **open (live)** |
| A3 | `Φ_op(G)=sup_H Φ_box(G⊠H)/Φ_box(H)` | semiring operator-norm closure | submultiplicative, induced monotone, `≥α` (via `E_n`, since `Φ_box(K1)=2`) | `Φ_op(C5)≥7/3>√5`, `Φ_op(C7)≥10/3>θ` | valid but overkills C7/C5 | **collapsed (overkill)** |
| A4 | `R(G)=limsup_n Φ_box(G^n)^{1/n}` | asymptotic sign rank | `≥Θ`, monotone | `R(C7)≥√10=3.1623` | submultiplicativity/all-n upper bound open; falsifier `R(C7)≥θ` | **open** |
| A5 | Schur-polynomial entrywise lifts | `f(X,Y)` with `c_ij≥0` | no-go proved | grid LP checks agree | cannot make strong-product strict Gram | **refuted** |
| A6 | rank-3 tensor-feature PSD contraction `Q∈S^9_+` | `G_pq=z_p^T Q z_q`, `z_{u,b}=a_u⊗a_b` | finite-level ansatz only | C7² SDP `m*=−(1−cos(π/7))/2<0` (dual certificate); C5² m*=0.25; 5 random C7 embeddings fail | Stage-19 escape falsified for this ansatz | **refuted (finite ansatz)** |
| A7 | sign-restricted θ SDP | θ SDP + `X_ij≥0` (or `≤0`) on non-edges | CLARABEL, `1e-10` tol | θ nonneg = θ on C5,C7,G27 to ≤1e-9; nonpos = 1 | sign constraints inside θ cone do not separate C7 | **collapsed to θ** |
| A8 | `R_PSD` | min PSD rank with zero non-edges | `α≤R_PSD`; submultiplicative proved | C5=3, C7=4 numerically (LS residuals 0.309,0.2525 at r=2,3 vs 6.9e-10,1.5e-8 at r=3,4) | integer ≥4>θ; closed negative | **collapsed (integer >θ)** |

## B. Worker objects

| id / member | object | laws summary | calibration | falsifier / blocker | status |
|---|---|---|---|---|---|
| W1-A / w1 | `r_+`, `Φ_box` (independent) | same as A1; α≤1+r_+ proved | same as A1 | submultiplicativity fails at C7² | **refuted as all-n bound** |
| W1-B / w1 | `Φ_op` | submult, monotone, ≥α proved | overkill C5,C7 | overkill | **collapsed** |
| W1-C / w1 | `R` | ≥Θ, monotone | lower √10 | open all-n | **open** |
| W1-D / w1 | Schur-polynomial lifts | no-go | grid LP | impossible | **refuted** |
| W1-E / w1 | PSD contraction lift | numerical/dual certificate | C7² infeasible; C5² feasible | falsified | **refuted (ansatz)** |
| W1-F / w1 | spectral box-θ variants (`W_uv≥1`, op-norm, PSD) | equals θ on C5,C7,G27; op-norm larger on C5²; PSD trivial n | θ | no separation | **collapsed** |
| W2-A / w2 | association-scheme/coherent-config Delsarte `LP_C(n)` | `LP_C≥LP_disc=θ'(C7^n)≥θ^n` proved; discrete LP =θ^n n=1..8 to 2.4e-10 | values 3.3176672, 11.0069157,… | none: proved collapse | **collapsed to θ** |
| W2-B / w2 | semisimple inner-rank `H_A` (noncommutative Haemers) | `α≤H_A`, submult via tensor; `H_A=max_i h_{d_i}≥H_f^C`; group algebra ≥minrank | `H_f(C5)=5/2`, `H_f(C7)=7/2`; F₂ minrank 3,4; G27 7<9 | all ≥7/2>θ; needs non-semisimple/derived rank<7/2 | **collapsed to 7/2** |
| W2-C / w2 | cyclotomic totally-positive Fourier profile `K_n` | sound; `α≤K_n≤θ^n`; K₁=3, K₂=10 (M=11,12 MILP-infeasible, float) | finite n≤2 | no all-n multiplicativity; exact `K_2` certificate pending; K₃ MILP timed out | **open / finite-level** |
| W2-D / w2 | full-support lemma + refined Delsarte `Λ_n` | proved `hat 1_I(y)=0⇒7\mid|I|`; `Λ_n=floor(θ^n)` n≤6 (LP) | no floor reduction n≤6 | needs independence-specific Fourier-support `c^n`, `c>2.1099` | **proved lemma; refinement θ-tight** |
| W3-A / w3 | Q-valuation translate rank `τ_d` | all-d weighted floor `τ_w(P)≥(q−2)^d`; product attains; submult rate | C7 `5^d`, C5 `3^d`; exact histograms d≤3 | value 5>θ; falsifier would be rank<5^d | **proved barrier (≥θ)** |
| W3-B / w3 | fractional clique cover `θ_f` | `≥α`, submult; vertex-transitive `n/ω` | C5 2.5, C7 3.5, C7² 12.25, C5² 6.25, G27 9 | 3.5 wall | **collapsed (3.5)** |
| W3-C / w3 | α-weighted cover `κ` | `κ≡α` proved; NOT submult | κ(C5)=2, κ(C7)=3; κ(C7²)≥10>9 | refuted multiplicativity | **refuted** |
| W3-D / w3 | Gowers `U^k` / analytic rank screen | `U²`=Delsarte=θ; no small-norm law k≥3; analytic rank of natural tensor ≥6.29 (C7) etc. | C5,C7,C5²,C7² | no all-n spectral law; collapses at U² | **collapsed/no law** |
| W3-E / w3 | tropical rank | exact 0/∞ values 3 (C5), 5 (C7); random integer 4–5 | integer ≥5 C7 | no submultiplicativity proof; far above θ | **open/integer≥5** |
| W4-A / w4 | Schatten-p `F_p` | `α≤F_p`, induced monotone, submult proved; `F_p=n` p≥1; `F_p→minrank` p→0 | C7 numeric 5.57–6.16 for p∈[0.1,0.75]; C5 ok; G27 limit 7 | open whether `inf_{0<p<1}F_p(C7)<θ`; sufficient `F_p≥minrank` (no counterexample, 10 small graphs) | **open; values >θ** |
| W4-B / w4 | fractional block Schatten `G_p` | same laws; `G_p=n` p≥1; `G_p→H_f` p→0; `G_p≤F_p` | explicit odd-cycle witness `H_f(C_q)≤q/2`; C7 `G_p≤3.5489` (p=.02) … `4.9497` (p=.5) | open `inf G_p<θ`; sufficient `G_p≥H_f`; window `[3.25884,3.5·2^p]` | **open; values >θ** |
| W4-C / w4 | Hermitian spectral `H_p` | `α≤H_p`, submult; `H_p≥F_p` | C7 numeric 5.88–6.40 | above θ | **open; values >θ** |
| W4-D / w4 | `H_a` (asymptotic minrank) + anisotropic orthogonal rank + noncommutative rank | `H_f≤H_a≤minrank`; anisotropic Gram rank ≥minrank pointwise ⇒ asymptotic closure ≥H_a≥H_f=7/2; nc-rank ≥generic rank; simultaneous minrank collapses | C7 `H_a∈[7/2,4]` | asymptotic closures ≥7/2=3.5>θ | **collapsed** |
| W4-E / w4 | stable/effective rank surrogates | normalization FAILS | explicit C7 fitting matrix `srank≈1+2e-11<3` | refuted | **refuted** |
| W5-A / w5 | fractional clique cover / `χ_f` / Körner / Marton | `θ_f` upper valid =3.5; `χ_f` fails normalization; Marton `max λ=log θ`; Körner upper ghost =θ_f | C5,C7,G27 exact/LP | 3.5 wall / θ-tight | **collapsed** |
| W5-B / w5 | FI-4 block-Marton / Shearer | at best `Θ≤θ`; missing code-aware defect charge | prior numerics on 33,108 codes | no strict gap | **open inequality, θ-strength** |
| W5-C / w5 | Shearerized/distributional clique-cover closure N1 | each `F_p` multiplicative, `F=inf_p F_p` submultiplicative, `α≤F`; proved `F=θ_f` | 3.5 C7 | collapse proved | **collapsed** |
| W5-D / w5 | hard-core partition function N2 | supermultiplicative, not submultiplicative | C5² λ² coefficient 200>35 | refuted as upper bound | **refuted** |
| W5-E / w5 | independent calibration & cross-check | exact enumeration/row-transfer/MILP + SDP + rational rank | α(C5)=2, α(C5²)=5, α(C7)=3, α(C7²)=10, α(C7³)=33 exact; θ SDP matches closed forms to ≤1e-11; minrank(G27)=7 exact + rational factorization; sibling rechecks w1..w4 all PASS | — | **verification PASS** (part_b_verification.json, sibling_rechecks.json) |

## C. Cross-cutting conclusions

1. **No admissible all-n invariant with rigorous `F(C7)<θ(C7)` was found.**
   The pod's strongest rigorous finite-level datum is the box-secant beat
   `Φ_box(C7²)≤11 ⇒ √11<θ` (gap `1.0424e-3`), which does **not** lift.
2. **All integer/rank-algebraic objects are closed above θ:** minrank 4,
   `R_PSD` 4, fractional Haemers 7/2, semisimple inner rank ≥7/2, anisotropic
   orthogonal-rank closure ≥H_f=7/2, Q-valuation 5, fractional clique cover 3.5.
3. **All conic/scheme/sign-theta objects collapse to θ** on C5/C7/G27.
4. **Surviving directions** (all with an explicitly named missing lemma):
   box-secant power law (A2/MSL); cyclotomic Fourier-support bound / `K_n`
   rate (W2-C/D); Schatten-p infimum below θ (W4-A/B/C); a genuinely
   non-fitting/non-polynomial tensor or hypergraph invariant
   (`Q̃<pr̃`, DIAGNOSIS Track T/P4-11); nonlinear entropy defect (W5-B).
5. **Prior-art status:** all new objects are positioned against the closed map
   in `DIAGNOSIS.md` and the prior campaign reports; none repeats a killed
   mechanism as a live candidate. The box-secant rank itself is Track H prior
   art; the new content here is its asymptotic closure, its exact C7²
   submultiplicativity obstruction in the `1+r_+` normalization, the
   sign-restricted θ collapse probe and `R_PSD` calibration, and the worker
   collapse/obstruction theorems.
