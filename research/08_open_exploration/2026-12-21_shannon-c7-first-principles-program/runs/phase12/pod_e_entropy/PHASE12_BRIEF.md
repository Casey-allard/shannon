# Pod E — Phase 12 brief (goal round 11): n=3 Fourier-width extreme-ray test — immediate counterexamples

**Program:** Shannon C7 first-principles program · **Phase:** 12 (goal round 11)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-104` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase12/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Test the wildcard Fourier-width lemma (WILDCARD_IDEAS_2026-12-21.md): for
`p∈P_n=ker R_n∩Δ` at `s=u1`, let `q_ξ=|\hat p(ξ)|²/||\hat p||₂²`
(`\hat p(ξ)=Σ_x p_x ζ^{ξ·x}`, unnormalized DFT); claim
`H₂(q)≤(n/3)ln7` for every nonnegative `p∈P_n`, which with Rényi-2 uncertainty
`H₂(p)+H₂(q)≥n ln7` would imply collision `||p||²≤7^{-2n/3}`. At n=3 test
`H₂(q)≤ln7`; enumerate/examine extreme rays of `C3={p≥0: supp Fp⊆S3}`, seek
counterexample; cone tensor generation.

## IMMEDIATE LEAD FINDING — Fourier-width lemma is FALSE already at n=1,2,3

DFT conventions (numpy `fftn`; magnitudes unaffected) with natural logs:
`H₂(q)=−ln Σq_ξ²`; target `(n/3)ln7`: n=1 `.64863672`, n=2 `1.29727343`,
n=3 `1.94591015=ln7`.

Known exact u1 face global minimizers:
- `p1` n=1 (support {0,1,2,3,5}, exact `a=1/den,b=(1−u1)/den,c=(1+u1−u1²)/den`,
  `den=5−u1−u1²`; W_{u1}p1=θ^{-1}1): **H₂(q)=.78615230 > .64863672** (FAIL
  by .1375). Fourier support 3 frequencies, Σq²=.45559442, H₂(p)=1.465983.
- `p2` n=2 (stored n2 minimizer at u1 in phase0
  c7-e-w1/outputs/n2_minimizers.json; nonlinear vertex support21):
  **H₂(q)=1.80688767 > 1.29727343** (FAIL by .5096); Σq²=.16416428,
  H₂(p)=2.761876.
- n=3 face points: `p1^3` **H₂(q)=2.35845689 > ln7=1.94591015** (FAIL by
  .4125); `p1⊗p2` **H₂(q)=2.59303997 > ln7** (FAIL by .6471). Both are exact
  global minimizers at u1 and face vertices (`p1^3` T=125, `p1⊗p2` T=105;
  products of face points are face points, energy θ^{-3}). `p1^2` n=2
  `H₂(q)=1.57230459>1.29727343`; `p1^4` n=4 `3.14461>2.59455`; `p2^2` n=4
  `3.61378>`.
- By contrast hyperplane H (`u1` and s=.6) has Fourier support exactly a
  7-point line, q uniform on 7 frequencies ⇒ **H₂(q)=ln7 exactly** (equality);
  uniform p has q=δ0, H₂(q)=0. Other s=.6 points (not u1 face): S62
  H₂(q)=3.5868, S65 3.5677, p*=3.2608 (also >ln7).
- Rényi-2 uncertainty itself holds: p1 H₂(p)+H₂(q)=2.252135≥ln7=1.9459;
  p2 sum=4.5688≥2ln7=3.8918. But `H₂(q)≤(n/3)ln7` is NOT necessary for the
  collision bound; p1,p2,p1^3,p1⊗p2 have `H₂(p)` above target
  (`p1` 1.46598≥1.29727; p2 2.76188≥2.59455; p1^3 4.39795≥3.89182;
  p1⊗p2 4.22786≥3.89182) while q is wider than the Fourier-width lemma allows.
  The quartic inequality `Σ|p̂|⁴≥7^{5n/3}||p||²⁴` is exactly the false
  H₂(q) bound and fails on these points. The implication Fourier-width ⇒
  collision remains valid one-way, but the proposed sufficient lemma is false
  for all n≥1 already (p1,p2 and their tensor products), and at n=3 exact
  counterexamples `p1^3`,`p1⊗p2` lie in P_3. This kills the Fourier-width route
  as stated; true collision bound `||p||²≤7^{-2n/3}` remains open/unrefuted.

## Phase-12 tasks (short, confirm/refute and document)

1. **w1:** independently compute exact/high-precision H₂(q), Σq², q support for
   p1,p2,p1^3,p1⊗p2,H,uniform and products; verify membership in P_n/global at
   u1; confirm failures/targets; report exact rational/algebraic p1/p2
   normalizations and values.
2. **w2:** verify p1,p2,p1^3,p1⊗p2 are extreme rays/vertices (rank criterion:
   supports T=5/21/125/105; box-character ranks); enumerate/sample additional
   n=3 extreme rays of C3 (LP vertices) and compute H₂(q) distribution,
   count pass/fail, identify maxima; any larger counterexample.
3. **w3:** theory: Rényi-2 uncertainty vs Fourier-width, quartic inequality,
   tensor-product factorization `H₂(q_{p⊗r})=H₂(q_p)+H₂(q_r)` and
   `Σq²` multiplicative; why collision still holds at these points while q
   fails; whether any corrected Fourier statement could be true; cone tensor
   generation claim.
4. **w4:** computational scan/search extreme rays/random face points n=3,
   products/p1,p2 etc; H₂(q) range; check whether the wildcard's "quartic
   inequality" holds anywhere; verify true collision bound at all points.
5. **w5:** PTC audit: conventions (unnormalized DFT, normalization), exact
   counterexample verification, Rényi-2 values, equivalence direction, audit
   all claims; deterministic PASS/FAIL harness.

## Deliverables

Root (lead): `PHASE12_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief.
Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
No unconditional Theta claim; EOH out of scope; corridor unchanged
`3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
