# c7-a-w5 — Phase 12: Gibbs variational sign audit, n=3 P₃ constraints, Fourier-width tests, B&B audit

**Worker:** c7-a-w5 (Pod A; lead c7-pod-a). **Timeline:** tree-6be26c8968d658d3; **Phase-12 task:** task-107.
**Write scope:** `runs/phase12/pod_a_algebraic/agents/c7-a-w5/` only.
**Status:** FINAL. Gibbs identity and signs verified; **important direction/quantifier error flagged in the proposed lower-bound squeeze**; n=3 P₃ constraints independently reproduced (rank124); Fourier-width samples reproduce failures; w2 B&B bound audited as valid exact rational weak LB 1/16 (not a closure); w3 metadata inconsistency flagged.

## 0. One-screen results

- **Gibbs variational identity/signs PASS:** with `q_f(x)=e^{-f(x)}/Z`, `Z=Σ_x e^{-f(x)}`,
  `R_f(p)=E_p[f]+ln Z = H(p)+D(p‖q_f) ≥ H(p)`, equality iff `q_f=p` i.e.
  `f=−ln p+const`. Verified on 5 random p,f (n=2): `R−H=KL(q)` residual ≤1.7e-15; equality test `f=−ln p+3.7`: `R−H=0`, `q=p` max dev 2.8e-17. Correct sign in w1 code: `D=p·f+logZ`, gradient `p−q`, `optimize_f_given_p` minimizes over f correctly (full 2-body local class at p2 s=.56 reaches `D=H=2.82645729139` within 5e-15).
- **CRITICAL DIRECTION/QUANTIFIER ERROR in STATUS/WILDCARD wording:** `R_f(p)≥H(p)` makes `R_f` an **upper** variational bound on entropy. `U(f):=min_{p∈P}R_f(p)≥min_P H=:h*`; hence `inf_{f∈F}U(f)` is an **upper bound** on `h*` (full class equals `h*`), **not a lower-bound certificate**. Finding local f with `U(f)=ln49` only gives `h*≤ln49` (already known from p_H); to prove floor `h*≥ln49` one needs a lower-bound certificate, not this Gibbs supremum/infimum. What **would** be informative: if some explicit f has `U(f)<ln49`, then `h*≤U(f)<ln49`, a genuine floor counterexample (consistent with w1's comment). w1's `any D<target=false` therefore means no counterexample found, **not** a proof. `STATUS.md` sentence “if inf_f U(f) equals known upper bound ln49 ... squeezes min H=ln49” is logically wrong (direction reversed); WILDCARD “maximize ... dual; if strict below, entropy needs nonlocal terms” only makes sense as counterexample search, not proof.
- **Local-potential labels:** w1's `ti1` is actually n site-dependent one-body fields (n×6 features), not one shared translation-invariant φ; `ti2/ti12` include site-dependent 1-body plus a shared pair-difference ψ (plus extra per-pair shared differences for `ti_full12`); `full12` = all 1-body + all 2-body indicators (n=2: 14+49=63 features, spans all functions modulo constant, hence min_f D=H exactly). Naming is a definitional inaccuracy, not a sign error in D. Constants in f do not change R. w1 results (read-only): n=3 min D per class over seeds: ti1 4.582913 (seeds same), ti2 min 4.710719, ti12 min 4.622710, full12 min 4.573196; all **> ln49=3.891820**; H at best points 4.44–4.58. No dual value <ln49; no counterexample.
- **n=3 P₃ constraints independently reproduced:** `B={0,±1,±2}`; Fourier(p)_b=0 for all `b∈B³\{0}` (124 nonzero modes; real/imag 248 rows) has **exact real rank 124**, smallest nonzero singular value 18.5203; kernel dim 219, polytope dim after normalization 218. Equivalent to `W_{u1}^{⊗3}p=θ^{-3}1`. Verified samples (normalized): p1³ (support125) R3 residual 1.23e-15, W3p−θ⁻³1 max 2.1e-17; p1⊗p2 (support105) 2.41e-15 / 1.4e-16; hyperplane H (49) 1.02e-15 /1.0e-17; uniform (343) 8.5e-16 /1.4e-17; w3 counterexample vector (support125) residual 6.7e-13 /2.4e-13 (float membership approximate). All lie in P₃ numerically.
- **Fourier-width inequality `H₂(q)≤(n/3)ln7` is FALSE on samples (PASS for refutation; w3 brief confirmed):** using unnormalized DFT `F=fftn(p)`, `q=|F|²/||F||₂²`, `H₂(q)=−lnΣq²`:
  | point | n | H₂(q) | target (n/3)ln7 | fail margin | H₂(p)+H₂(q)−n ln7 |
  |---|---|---:|---:|---:|---:|
  | p1 |1| .7861523 | .6486367 | **+.137516** | +.306225 |
  | p1² |2| 1.5723046 | 1.2972734 | +.275031 | +.612450 |
  | p2 |2| 1.8068877 | 1.2972734 | +.509614 | +.676943 |
  | p1³ |3| **2.3584569** | **ln7=1.9459101** | **+.412547** | +.918675 |
  | p1⊗p2 |3| **2.5930400** | 1.9459101 | **+.647130** | +.983168 |
  | H hyperplane |3| 1.9459101 | 1.9459101 | ≈0 (equality) | ≈0 |
  | uniform |3| 0 | 1.9459101 | pass | 0 |
  Rényi-2 uncertainty `H₂(p)+H₂(q)≥n ln7` holds at all samples; the Fourier-width sufficient lemma fails on exact u1 face products p1³ and p1⊗p2 (and p1,p2,p1²). It is not necessary for collision.
- **w3 produced vector audit:** its `phase12_counterexample.json` p vector (support125, float constraint residual6.7e-13) gives by our recomputation `H₂(p)=4.320675`, `H₂(q)=2.934232`, `Σq²=.05311`, `R=sum_h c(h)^2/(49 S2²)=.372201<1`, target ln7 fail margin +.988322. **Metadata inconsistency:** stored scalar fields in that JSON say `R=.424600`, `H2q=2.802518`, `H=4.555808`, `H2=4.395159`, which do **not** match its own stored p vector; `.372201` matches w3's `random_LP_vertices min_R=.37220079`. Also w3 `phase12_fourier_width.json` notes say “random LP vertices all R>=1; no counterexample found” while its results block says `min_R=.3722`, `n_R_below_1=120`; notes are stale/contradictory. Nevertheless the inequality is false on w3's vector with wide margin.
- **w2 rational interval B&B audit (`outputs/repro_w2_bnb.json`):** reproduced exactly w2 `outputs/bnb_n2.json` with budget60: all three s have nodes60, open_boxes12, certified_LB=**1/16=0.0625**, leaves0. Bound derivation valid: `A=W_s⊗W_s` entrywise ≥0, `q(l+d)=lᵀAl+2(Al)ᵀd+dᵀAd ≥ lᵀAl+2 min_{0≤d≤w,Σd=R}(Al)ᵀd`; slice minimum is exact fractional knapsack sorting rational `(Al)_i`; all arithmetic Fraction; initial box `[0,1]^49`; rational midpoint splits; prune `lb≥mstar` exact; certified update uses float compare only for upgrading (can only understate; reported `certified` is Fraction) — **reported LB 1/16 is a valid rigorous lower bound**, though extremely weak (gap ~.0287–.0308). README table lists `open_boxes=61` but JSON/reproduction `open_boxes=12`; table stale/inconsistent. No open-box tree/certificate is saved, so exact per-box audit requires rerun; no finite closure achieved or claimed. PASS rigor/endpoints; FAIL as global certificate (not attempted).
- **No dual value <ln49 found in w1/w2/w3/w4 outputs; no rigorous proof of entropy floor; no sign errors in KL/R formulas, only direction/quantifier wording error in STATUS/WILDCARD and w1 class naming; w3 metadata/notes inconsistencies.**

## 1. Reproduction/artifacts

Run from this dir with `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`:
- `scripts/phase12_verify.py` → `outputs/phase12_verification.json` (+ `.log`): Gibbs random/equality tests, w1 results audit, P₃ matrix/rank/samples, Fourier-width sample table, w3 vector recomputation, w2 comparison.
- `outputs/repro_w2_bnb.json` (+ `.log`): independent rerun of w2 `scripts/bnb_n2.py` with output restricted to our dir, budget60.
- `outputs/phase12_verify.log`: run log.

## 2. Missing lemmas / blockers

- Gibbs variational with local potentials cannot prove a lower bound on min entropy; it only gives upper bounds/counterexample search. Need a genuine lower-bound entropy certificate (not this dual as misstated) or a certified local f with U(f)<ln49 (counterexample); w1 found none (all D≥4.57>ln49 at n=3).
- Fourier-width route is dead: false on exact face products p1³, p1⊗p2 and on w3's LP vector; true collision bound remains unrefuted.
- n=2 global certification not closed: w2 B&B LB 1/16 far below candidates; no finite certificate; w3 metadata issues do not affect the failure conclusion.
- No unconditional Theta bound claimed.
