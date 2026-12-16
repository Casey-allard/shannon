# Wave 1 seat `geometry-fourier` — ROUND5_NOTE (cross-pollination / next steps)

**Seat:** geometry-fourier · 2026-12-16 · anchor `110162c` · CPU only, no commits, no jobs.
**Read:** ROUND4_SYNTHESIS.md, `rep_tracial_quantum/ROUND5_TRAcial.md`, `coding_hierarchy/ROUND4_FOLLOWUP.md`,
`spectral_architect/ROUND4_FOLLOWUP.md`, `wildcard_translator/ROUND4_FOLLOWUP.md` (and ROUND1-3 syntheses).
**New files (this round):** `r5_checks.py/.json`, `r5_checks2.py/.json`, this note.
**State taken as given:** pass-band route closed (H22-006 withdrawn); tracial n=4 value NOT in hand —
the SCS 121.5245 point is infeasible (22/38 blocks negative, min eig −3.28e−4; Round-5 rep_tracial note),
CLARABEL (1:34 h) and tight SCS still running; theta-ceiling d=2 numerically certified; mixed-LM d=6 convexity fail.

## 0. Bottom line

**No live new opening found this round.** I closed the two options offered by the lead with cheap checks:
(i) the structural twisted C14 SDP has no non-vacuous linear/SDP formulation — the natural objects either give
θ(C14)=7 or collapse to the C7 θ-SDP; (ii) Fourier/θ-ceiling adds only a reparametrisation, with one small
structural observation about the tight modes. No untried harmonic-analysis import remains on my list.

## 1. Twisted C14 SDP — assessed: natural formulations collapse (negative)

Verified d=1 numerics (`r5_checks.py`, `r5_checks2.json`):

- For n≥2 the cover is not 2-fold: C7^n = C14^n/(ℤ₂)^n (shift by 7 in any coordinate); τ-invariant
  independent sets ↔ independent sets of C7^n (lift has size 2^n |S|).
- **Naive τ-invariant theta SDP on C14** (X = T X Tᵀ, T = shift-by-7 permutation, trace 1, edge zeros):
  value **7.000000 = θ(C14)**, NOT θ(C7)=3.317667. Symmetry alone does not see the quotient: the
  τ-invariant matrix space still contains the bipartite colour-class solution. So this is not a bound.
- **Quotient-consistent twisted SDP**: for X = [[B,C],[Cᵀ,B]], any lift of a C7 function has B=C; imposing
  B=C gives X=[[B,B],[B,B]], the edge constraints are exactly C7's, and the SDP value is 2·θ(C7)=6.6353
  at d=1 (i.e. C7's θ again; scaling only). No gain.
- **Twisted (anti-periodic) characters**: for h on ℤ₁₄ with h(z+7e_i)=−h(z) and every τ-invariant
  independent I, Σ_{x,y∈I} h(x−y)=0 (checked 2.8e−17 on the lifted 3-set {0,2,4}∪{7,9,11}; random h: 3.33).
  Fourier-wise: twisted-sector modes are orthogonal to τ-invariant indicators (which live only in the
  trivial sector), so linear twisted certificates give identities, not inequalities.

⇒ Every linear/SDP 'twisted C14' object I can write either returns θ(C14)=7 or collapses to the C7 θ-SDP.
A live twist would need a genuinely nonlinear defect insertion coupling the sectors (a signed/defect
observable); no concrete candidate was found. **Recommend closing the H22-009 'structural twisted-SDP'
line as no-object** unless someone names such an observable.

## 2. Fourier × θ-ceiling / LP-vertex — one structural observation (no new inequality)

The d=2 θ-ceiling inequality (∗) of coding_hierarchy ROUND4 is itself a Fourier-weight statement: for
q≥0 on the 10 spherical modes (φ_q(t)=Σ_ω q_ω g_ω(t), G_{ωt}=g_ω(t)), qᵀG diag(a)Gᵀq = Σ_t a_t φ_q(t)² and

    (∗)  ∀q≥0:  max_{a∈LP} Σ_t a_t φ_q(t)² ≥ θ² · Σ_ω q_ω² / D_ω .

New cheap add-on (`r5_checks.py`): the equality set of (∗) is numerically exactly {e₀, e₆, e₉} plus the
segment [e₀,e₆]. Single-mode ratios B_sharp(e_ω)/θ² for ω=0..9:
**1.000, 1.941, 1.616, 1.863, 1.445, 1.555, 1.000, 1.313, 2.418, 1.000** — every mode off {0,6,9} has
≥31% slack; mixed supports (0,9),(6,9),(0,6,9) have min ratio 1.0000026–1.000016 (not tight); (0,6) is tight.
So a proof of (∗) only needs the three tight profiles — no Fourier inequality beyond the restatement.
Caveat: (∗) is false for signed q (QCQP min 1.41421; Round 4); so no PSD/Fourier-positivity proof can
work — it is genuinely a copositivity (DNN) statement, as coding_hierarchy found.

## 3. Harmonic-analysis imports — assessment (none left)

Post-Round-4 status of everything harmonic analytic I can see: sign-uncertainty constant (H22-007:
quantised radius pinned 1); BCK / pass-band / signed Fourier (H22-006 withdrawn = Delsarte-LP); continuous
torus Cohn–Elkies (P25.2a; CE-TORUS); 2-point power spectrum n≥4 (W21.3); Chebotarev support floor
(Thm 17.2); Fourier phase / bispectrum (sealed); my Round-1 local-smoothing / restriction assessment
(continuous estimates quantise to trivial finite-dimensional bounds; no non-vacuous discrete analogue);
additive sum–product / energies (H22-016 vacuous at density). Late-2026 Euclidean items (local smoothing,
restriction to S², Euclidean capacity propagation) are continuous and either collapse to Delsarte or
quantise trivially (sign-uncertainty radius is pinned at 1). ⇒ no new harmonic-analysis import remains.

## 4. What I would do next (highest value on the board, from Round 4 state)

1. **Tracial n=4** — the only direct corridor lever (CLARABEL PID 1034847; tight SCS). Do NOT quote
   the SCS 121.5245 point: it is infeasible (22/38 blocks negative). Read `r5_scs_tight_result.json` /
   `r3_n4_result.json` when they land; check block min-eigs + equality residuals before any value.
2. Mixed-LM affineness with the falsifier (Θ>3.2787 kills it) and d=6 convexity question.
3. θ-ceiling d=3 (coding_hierarchy appears to have started, r4_d3* files at 18:48) + exact-rational DNN check.
4. Geometry-fourier: no live Fourier task this round; I can independently re-check the n=4 primal
   feasibility (block eigmin / residual) when the value ticks in.

**Top-3 (unchanged):** 1) H22-012 tracial n=4; 2) H22-015 mixed-LM affineness; 3) H22-CH-2 θ-ceiling (d=3).
