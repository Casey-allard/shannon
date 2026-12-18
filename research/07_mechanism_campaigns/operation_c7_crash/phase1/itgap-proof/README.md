# OPERATION C₇ CRASH — Phase 1 · seat `itgap-proof` (task-46)

**Seat:** itgap-proof · 2026-12-16 · anchor `c247351` · wick, CPU only, no commits.
**Question:** verify the IT-GAP numbers and the implication Δ_n(s)≥c ⇒ Θ<θ via Thm R30-1; prove/disprove the entropy–energy inequality; n=4 Δ and probe s₀; relate Λ_n and P1's two-coordinate molecule.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ = 3.3176672073940954.

## 0. Bottom line (one screen)

1. **[Refuted] The Phase-0 IT-GAP derivation is invalid as written.** Its step `Λ_n(s) ≥ Δ_n(s)/ln(1/s)` is false (a minus sign was dropped from the Stage-30-3 floor). The exact identity is `H(Y|X)=n(Δ_n+Λ_n ln(1/s))`, which only gives `Λ_n ≥ −Δ_n/ln(1/s)≤0`. The correct all-n entropy–slope floor is `Λ_n(s) ≥ F_s^{-1}(Δ_n(s))`, `F_s(x)=h₂(x)+x ln(2s)`; at u₁ it gives only Λ≥.0969/.0568/.0692 (n=1/2/3) vs actual .2341/.1940/.2074. The alleged floor Δ/ln(1/s)=.5576/.3804/.4395 is violated by factors 2–3.
2. **[Refuted] A single-point `Δ_n(s₀)≥c` does not imply CC-1 or `∫Λ>0` by itself.** CC-1 is an interval condition and Λ_n has no s-monotonicity. Repairs [Proved]: (P1) an interval IT-GAP `Δ_n≥c` on [u1,s0]; (P2) an integrated IT-GAP `∫_{u1}^{s0}Δ_n(s)ds/s≥c`; (P3) single-point IT-GAP **plus log-concavity of m_n(s)** on [u1,1] (equivalently `−ln m_n` convex). Log-concavity holds numerically for n=1..4 (strictly) and for all 63 four-vertex graphs tested; no proof yet.
3. **[Proved all n] The entropy–energy inequality is a one-line tautology, not an engine.** `W_s^{⊗n}` has diagonal 1 and nonnegative entries ⇒ `⟨p,W_s^{⊗n}p⟩ ≥ Σp² ≥ e^{−H(p)}` (Rényi H≥H₂). Equality ⇔ p uniform on an independent set. It only gives Δ_n≥0.
4. **[Numerical] n=4 minimiser is exactly `p₂(s)⊗p₂(s)` for s∈[u1,.60]** (n=3 is `p₁(s)⊗p₂(s)`). Hence Δ₄=Δ₂, Λ₄=Λ₂. At the true s=.60 minimiser: Δ₁=.3305, Δ₂=Δ₄=.1815, Δ₃=.2312 (not .2398 etc.). Δ₂ decays .2240→.1815 from u1 to .60. The Phase-0 .60 column evaluates the u₁ minimisers and is only an upper bound.
5. **P1 link.** Block saturation extends from the initial slope to the whole liquid window: p₄=p₂⊗p₂, p₃=p₁⊗p₂, and Λ_n, Δ_n are block averages. Under P1, IT-GAP reduces to the two-coordinate molecule p₂*(s); Δ_{2k}=Δ₂≥.1815, Δ_{2k+1} is a weighted average ≥min(Δ₁,Δ₂). At s=.62 n=3 breaks product (Δ₃=.1662 < product .2149).

## 1. The Phase-0 numbers: what reproduces, what changes

At s=u₁ (p₁, p₂*, p₃best loaded from phase0; m·θⁿ=1 to 1e−15):

| n | law | H(p) | m_n(u₁) | Δ_n | Λ_n | F_s(Λ)−Δ | F_s⁻¹(Δ) | Δ/ln(1/u₁) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | p₁ | 1.527638 | .301416609 | .328376 | .234113 | .24024 | .09692 | .5576 |
| 2 | p₂* | 2.846534 | .090851972 | .224005 | .194034 | .28825 | .05680 | .3804 |
| 3 | p₃best | 4.374172 | .027384293 | .258795 | .207394 | .27332 | .06921 | .4395 |

All reproduce to 1e−12. Directly computed `H(Y|X)=H(q)−H(p)` equals `n(Δ+Λln1/s)` to 1e−11: .466236, .676529, 1.142766. **But `Δ/ln(1/s)` exceeds Λ in every row**, refuting the Phase-0 claim `Λ_n≥Δ_n/ln(1/s)`.

**Δ_n(s) is not a state function — it needs a minimiser-selection convention.** At s=u₁, the uniform minimiser in M₁ has Δ=ln7−lnθ=.7466 while p₁ has .3284; at s=1 a uniform-on-max-IS minimiser has Δ=0 while our 4-point minimiser has .231. Below we write `Δ_n(s):=min_{p∈argmin m_n(s)}(H(p)+ln m_n(s))/n` (worst case for IT-GAP); the Phase-0 n=1,2 numbers equal this minimum (all M₁ vertices have H=1.5276; 400 random M₂ vertices had H≥2.8896>2.8465; 30 random M₃ vertices gave H≥4.479>4.374).

**The Phase-0 s=.60 column is not Δ_n(.60).** It evaluates the fixed u₁-optimisers: e.g. p₂*ᵀW_{.6}p₂*=.0937634 > m₂(.6)=.0932571. True minimiser values:

| s | Δ₁ | Δ₂ | Δ₃ | Δ₄ | Λ₁ | Λ₂ | Λ₃ | Λ₄ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .554958 | .328376 | .224005 | .258795 | .224005 | .234113 | .194034 | .207394 | .194034 |
| .56 | .328812 | .215676 | .253388 | .215676 | .233793 | .183389 | .200190 | .183389 |
| .58 | .330064 | .197340 | .241582 | .197340 | .232166 | .164687 | .187180 | .164687 |
| .60 | .330531 | .181535 | .231200 | .181535 | .229958 | .149904 | .176589 | .149904 |
| .62 | .330178 | .157282 | .166232 | .157282 | .227155 | .132001 | .136692 | .132001 |

(Projected-gradient from the u₁ optima; KKT residual ≤1.3e−12; not globally certified for n≥3. n=2 values agree with the Stage-30 certified primal: 1/m₂(.60)=10.722974, 1/m₂(.56)=10.969362.) **There is decay**: Δ₂=.2240→.1815 (−19%) from u₁ to .60, not “no decay”. It remains bounded well away from 0 for n≤4.

## 2. Implication audit of Thm R30-1 (exact quantifiers)

Thm R30-1 [Proved]: for each fixed n, `(1/n)ln α_n = lnθ − ∫_{u1}^{1}Λ_n(s)ds/s`, with m_n(u₁)=θ^{−n}, m_n(1)=1/α_n, m_n locally Lipschitz, and `Λ_n(s)=(s/n)m_n'(s)/m_n(s)=E_q[d_H]/n∈[0,1]` for a.e. s (Danskin: the value is the same for every minimiser a.e.). `(1/n)lnα_n→lnΘ` by Fekete. To reach Θ<θ one needs `I_n:=∫_{u1}^{1}Λ_n(s)ds/s≥C` **for all n**; a bound at a finite n, or at one s, gives nothing.

- **Gap (i): the used pointwise inequality is false.** From `H(Y|X)=n(Δ+Λln1/s)≥0` one gets only Λ≥−Δ/ln(1/s)≤0. From `H(Y|X)≤H(Y−X)≤n(h₂(Λ)+Λln2)` one gets the valid floor (Thm S30-3A, with its missing minus sign restored):
  `Δ_n(s) ≤ F_s(Λ_n(s))`, `F_s(x)=h₂(x)+x ln(2s)`, `F_s` strictly increasing on [0,2s/(1+2s)], hence `Λ_n(s) ≥ F_s^{-1}(Δ_n(s))`.
  The table in §1 confirms the floor (F(Λ)−Δ>0) and refutes the Phase-0 version in every row.
- **Gap (ii): a pointwise lower bound at s₀ is not CC-1.** CC-1 (`∃δ,c>0 ∀n∀s∈[u1,u1+δ]:Λ_n(s)≥c`) is an interval statement; the integral can in principle be tiny with large Λ at one point (early freezing at s_c(n)↓u1 is not excluded).

**Repairs [Proved].** Write Δ_n(s) for the worst case over minimisers.
- **(P1) Interval IT-GAP.** If ∃s0>u1,c>0 ∀n∀s∈[u1,s0]: Δ_n(s)≥c (c<F_s(2s/(1+2s))), then for a.e. s∈[u1,s0], Λ_n(s)≥F_s⁻¹(c)≥F_{s0}⁻¹(c), so I_n≥F_{s0}⁻¹(c)·ln(s0/u1)>0 ⇒ Θ<θ.
- **(P2) Integrated IT-GAP.** If ∫_{u1}^{s0}Δ_n(s)ds/s≥c>0 ∀n, then Δ≤F_{s0}(Λ) (since ln2s≤ln2s0) and F_{s0} is concave increasing; Jensen on the log-weight gives I_n≥ln(s0/u1)·F_{s0}⁻¹(c/ln(s0/u1))>0 ⇒ Θ<θ.
- **(P3) Single-point IT-GAP + log-concavity.** If m_n is log-concave on [u1,1] (equiv. H_n=−ln m_n convex), then for s≤s0, Λ_n(s)/s=m_n'(s)/(n m_n(s))≥m_n'(s0)/(n m_n(s0))=Λ_n(s0)/s0; hence I_n≥Λ_n(s0)(1−u1/s0)≥F_{s0}⁻¹(c)(1−u1/s0)>0 ⇒ Θ<θ. (Uses only (ln m_n)′=nΛ_n/s nonincreasing.)
- **Conditional illustration [Conditional on IT-GAP].** If Δ_n(.60)≥c=.1815 ∀n, then Λ_n(.60)≥.04189 and (P3) gives I_n≥.003145 ⇒ Θ≤θe^{−.003145}=3.3073. If the interval hypothesis holds on [u1,.60] with c=.1815, integrating F_s⁻¹(c) over ds/s gives I_n≥.003308 ⇒ Θ≤3.3067. Corridor unchanged (nothing is proved).

## 3. Entropy–energy inequality [Proved, all n]

For every n,s≥0 and every p∈Δ(ℤ₇ⁿ): **H(p) ≥ −log⟨p,W_s^{⊗n}p⟩**.
*Proof.* W_s^{⊗n}(x,x)=1 and all entries ≥0, so ⟨p,W_s^{⊗n}p⟩≥Σp². Rényi monotonicity H₁≥H₂ gives H(p)≥−logΣp². ∎
Equality needs H=H₂ (p uniform on its support) and ⟨p,W p⟩=Σp² (W=0 off the diagonal of the support), i.e. the support is an independent set of C₇^{⊠n} (any two distinct points non-adjacent). E.g. any 2-point non-adjacent law is an equality case — the Phase-0 numeric minimum 1.8e−8 is that equality, not evidence for a nontrivial inequality. At any minimiser this yields Δ_n≥0 only; the slack is exactly Δ_n. No SOS or counterexample is needed (or possible).

## 4. n=4, n=5, s₀ probe and structural checks [Numerical]

- **Products.** ‖p₄(s)−p₂(s)⊗p₂(s)‖∞ ≤1.1e−12 for s∈{u1,.56,.58,.60}; ‖p₃(s)−p₁(s)⊗p₂(s)‖∞≤4.2e−13. At .62 n=3 leaves the product branch (9.0e−3) and its Δ drops to .1662.
- **n=5.** p₁⊗p₂⊗p₂ is a KKT point at u₁,.56,.60 (residual ≤4.5e−15); PG does not move. Δ₅=.244879/.238303/.211334, equal to (Δ₁+4Δ₂)/5. Consistent with block saturation.
- **s₀ probe.** The min over n≤4 of the true Δ_n(s) is: u₁ .224005, .56 .215676, .58 .197340, .60 .181535. It is largest at the boundary u₁; inside (u1,.60), s₀=.56 gives c=.2157. (Under P1 this minimum is Δ₂(s).)
- **Log-concavity evidence.** Slope of ln m_n is strictly decreasing on the grids: n=2 (25 pts) max slope increase −1.71e−3; n=3 (13 pts) −8.92e−3; n=4 (9 pts) −1.08e−2; n=1 exact. Also all 63 nonempty labelled 4-vertex graphs are log-concave on [0,1] (11-pt grid, 5 restarts; no violation). m itself is concave on the C₇ grids but this is not a general graph fact (K₃⊔K₁: m₂ non-concave on [0,.2]).
- **Min-face entropy-minimality.** 400 random LP vertices of M₂ had min H=2.8896 (p₂*: 2.846534); 30 random vertices of M₃ had min H=4.479 (p₃best: 4.374). The tangent-cone LP at p₂* found no entropy-decreasing direction (first order). No lower-Δ minimiser was found.

## 5. Relation to Λ_n and the P1 two-coordinate molecule

P1 (block-product saturation) was stated for the initial-slope quadratic Q_n. The data show the stronger finite-s statement for s∈[u1,.60]:
- p₂(s) and p₁(s) are the only blocks; p₄=p₂⊗p₂, p₃=p₁⊗p₂, p₅=p₁⊗p₂⊗p₂.
- Hence Λ and Δ are block averages: Λ_{2k}=Λ₂, Λ_{2k+1}=((2k)Λ₂+Λ₁)/(2k+1); Δ_{2k}=Δ₂, Δ_{2k+1}=((2k)Δ₂+Δ₁)/(2k+1). Check .60: (2·.181535+.330531)/3=.231200=Δ₃. Λ_{2k}=Λ₂=.194034 at u1.
- **So under P1 the entropy gap is also carried by the two-coordinate molecule**: Δ_{2k}(s)=Δ₂(s)≥.1815 on [u1,.60], and all odd n are block averages above min(Δ₁,Δ₂). The four-coordinate law adds nothing (it is the square).
- Once P1 is assumed, IT-GAP reduces to the finite n=2 (49-variable) statement Δ₂(s)≥c on the liquid window. Falsifiers: s=.62 where n=3 leaves the product branch, and s=1 where Δ can be 0 (uniform max-IS minimiser).

## 6. What would close it / next tests

1. **Prove log-concavity of m_n(s)** (equivalently −ln m_n convex) on [u1,1]. This is the cleanest missing amplifier: it turns the single-point IT-GAP into Θ<θ by (P3). Evidence: n≤4 plus all 63 4-vertex graphs; no proof. (Fixed-p log f_p is not log-concave in general, so a minimiser-level argument is needed.)
2. Or prove the interval / integrated IT-GAP directly (e.g. from the entropy–slope floor): Δ_n(s)≥c on [u1,s0] for n≤4 data c≥.1815.
3. Or prove extended P1 (block saturation on the liquid window) — then IT-GAP is finite n=1,2. n=5 product is KKT and n=4 is exactly p₂⊗p₂ (no falsifier yet).
4. A finite-n=2 proof of IT-GAP (Δ₂(s)≥.18 on [u1,.60]) is a 49-variable problem; no certificate yet.
5. No numerical evidence against IT-GAP: Δ_n(s)≥.157 for n≤4,s≤.62. The Phase-0 “IT-GAP kills θ-tightness” remains a conjecture, now in the repaired form (P1)–(P3).

## 7. Files & reproduction (all in this seat dir; CPU only; no commits)

- `verify_all.py` → `verify_all.json`: u₁ table, H(Y|X) identity, entropy–energy tests, grid, product distances, concavity, conditional gaps. Run: `CUDA_VISIBLE_DEVICES= /home/callard/shannon/.venv/bin/python -B verify_all.py`.
- `itgap_numbers.py` → `itgap_numbers_numeric.json`: n=1..4 true-minimiser grids (Δ,Λ,KKT) on 25/13/9 points.
- `itgap_probe_s.py` → `minimizers_grid.npz`: minimisers at u₁,.56,.58,.60,.62 for n=1..4 (used by `verify_all.py`).
- `itgap_n5_check.py`: n=5 product KKT check; `_concavity*.py`, `_logconc_allgraphs.py` (+logs): graph scans; `q1_p1.npy`,`p2star.npy`,`p3_best.npy`: copies of Phase-0 optimisers.
- Source anchors: `S30_1_COUPLING_LAMBDA.md`, `S30_3_LINEAR_CONJD_IA.md` (entropy–slope floor), `BEAT2_ADVERSARIAL_REPAIR.md` (Thm R30-1 proof), `phase0/information-theory/README.md`, `phase0/proof-architect2/README.md`, Step-23 probabilist README.

**Honest negatives.** (i) The stated IT-GAP route is not valid as written (two gaps); (ii) the entropy–energy inequality is trivial, not a new inequality; (iii) the reported s=.60 Δ values and “no decay” claim are wrong (fixed-u₁ laws, upper bounds); (iv) Δ is not canonical without a minimiser selection; (v) no proof of IT-GAP, log-concavity, or extended P1 was found; all n≥3 numerics are local optimiser outputs, not certified.
