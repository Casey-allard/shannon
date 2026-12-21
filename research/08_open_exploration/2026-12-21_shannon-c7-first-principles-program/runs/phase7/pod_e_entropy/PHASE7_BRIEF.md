# Pod E — Phase 7 brief (goal round 6): prove a weak TRMI(beta>0) on `[u1,3/5]`

**Program:** Shannon C7 first-principles program · **Phase:** 7 (goal round 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-84` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase7/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## KEY NEW REDUCTION (from root; verify rigorously)

Phase 6 refuted TRMI(1/8) on closed `[u1,3/5]` at `n=3,s=u1` (uniform on
`H={x0+2x1+3x2=0}`, ratio `.0934110919`), but this only caps `beta` at
`.0934110919`. **Any positive uniform `beta>0` on the closed window still gives
`Theta(C7)<vartheta`** via the Phase-1 integration formula: using
`Delta_n<=F_s(Lambda_n)`, `I_q/n>=L1(s)-Lambda_n ln(1/s)` and
`Lambda_n>=x_beta(s)` where `x_beta(s)` is the smaller root of
`G_s(x)=F_s(x)+beta x ln(1/s)=beta L1(s)`:
```
Theta(C7) <= vartheta * exp(- int_{u1}^{3/5} x_beta(s) ds/s) < vartheta.
```
Lead message: beta=1/16≈.0625 gives ~3.3143, beta=.05 ~3.31498, beta=.005
~3.31748<theta (numerical trapezoid; **verify rigorously**, all conditional on
unproved TRMI(beta)). Therefore a proof of TRMI(beta) for any positive uniform
beta (e.g. 1/16, 1/32, or arbitrarily small) solves `Theta(C7)<theta`.

**TRMI(beta):** for all `n>=1`, all global minimizers `p` at `s in [u1,3/5]`,
`Delta_n(s;p) >= beta * I_q(X;Y)/n`, equivalently `n Delta_n >= beta I_q`.
Since any code-supported uniform p has Delta=0 and I_q=ln k>0, TRMI(beta>0)
implies non-crystallinity on the window; no separate clause needed.

## Definitions / established facts

C7 on Z7; `W_s=I+sA(C7)`, `W_s^{otimes n}(x,y)=s^{a(x,y)}` if every coordinate
equal or adjacent else 0; natural logs. `u1=1/(2cos(pi/7))=.5549581320873712`,
`vartheta=7/(1+2u1)=3.3176672073940954`, `ln theta=1.19926188758`.
`m_n(s)=min p^T W_s^{otimes n}p`, `q=p_xp_yW_xy/m`, `K_xy=p_yW_xy/m`,
`n Delta_n=H(p)+ln m_n`, `Lambda_n=E_q[a]/n`, `I_q=2H(p)-H(q)=n Lambda_n ln s - ln m_n = L_n - n Lambda_n ln(1/s)`, `L_n=-ln m_n<=n ln theta`.
Universal: `I_q/n<=ln theta` (since `L_n/n<=ln theta` and `-Lambda ln(1/s)<=0`);
`Delta<=F_s(Lambda)=h2(Lambda)+Lambda ln(2s)`; `I_q/n>=L1(s)-Lambda ln(1/s)`
with `L1(s)=-ln m1(s)` (`m1(s)=(1+s-s^2)/(5-s^2-s)` for s<=s_A, else
`(1+s)/(4+2s)`); `q_x<=1-Lambda`, `Delta>=ln(1/q_x)/n>=...>=Lambda/n`;
`m_n(s)>=m_n(u1)=theta^{-n}` (DNN).

Phase-6 facts: TRMI(1/8) false on closed window (u1 hyperplane n=3 ratio
`.0934110919`; RENYI/LP/floors also fail); all-KKT/SOSC class refuted for s>u1
by same p_H (at s=.6 exact rational KKT m=179/6125, TRMI ratio `.116944948`);
stationary class s∈(u1,1] solved; remaining open was global-minimizer
TRMI/RENYI only on `(u1,3/5]`.

**u1 face structure:** `ker R_n=span(uniform)+{tensors with at least one
zero-mode factor}`; frequencies `{0} or some coordinate in {3,4}`. Every
`p in ker R_n cap Delta` is a global minimizer at u1 with m=theta^{-n};
affine dim `7^n−5^n` (2,24,218), kernel dim `7^n−5^n+1` (3,25,219).
Known: p1 n=1 ratio .309380; p2 n=2 .206456; p1⊗p2 n=3 .240263; uniform
.839410; hyperplane H (support49) n=3 fails TRMI(1/8) with Δ=.0980115451,
H=ln49, ratio .0934110919; direct sums of 3-blocks give same ratio.

**Lead polynomial-method addendum (verified):** for linear `K<=F7^n` with every
nonzero codeword hitting `{3,4}`, `k=dim K<=n/3`: `g_i=f_i^2−2` vanishes iff
`f_i∈{3,4}`, `g_i(0)=−2≠0`; `P=prod_i g_i` (degree 2n) vanishes on K\{0} and
is nonzero at 0, hence equals nonzero multiple of `delta_0(x)=prod_{j=1}^k(1−
x_j^6)` (degree 6k), so 2n>=6k. Direct sums of 3-block hyperplanes attain
k=n/3 and ratio .09341109; **linear K^⊥ family cannot drive ratio→0**.

**Potential weak-TRMI route:** if one proves `H(p)>=(2/3)n ln7` for all global
minimizers on `[u1,3/5]`, then with `L_n<=n ln theta`,
`Delta_n=(H−L_n)/n >= (2/3)ln7−ln theta = .0980115451 =: delta0`, and since
`I_q/n<=ln theta=1.1992619`, TRMI(beta) holds with `beta=delta0/ln theta=
.081732>1/16=.0625`. Bound is sharp at u1 hyperplanes (H=(2/3)n ln7 there).
`H>=(2/3)n ln7` is conjectural and fails at s=1 crystals; must use window/global
structure. Old `H>=(9/8)L` failed S62 and is different.

## Phase-7 tasks

1. **Rigorous conditional integration for small beta:** for beta=1/16,1/32,
   .05,.005 (and perhaps .09,.0817), certify root `x_beta(s)` bounds, that
   `G_s(x)>=beta L1(s)` on `[x_beta,1]`, and rigorous integral intervals so
   `Theta<=theta exp(-integral)<theta` is proved conditional on TRMI(beta).
   Use rational interval arithmetic/grid enclosures; no unproved numeric-only
   claims. Verify the Phase-1 formula chain and known-ratio table; compute
   minimum known ratio `.0934110919` at u1 hyperplane and how candidate betas
   compare.
2. **Prove a weak TRMI constant:** attack `H(p)>=(2/3)n ln7` or any
   `H−L_n>=c n>0` / `Delta>=c>0` / direct TRMI(beta) on global minimizers in
   window. Use polynomial/uncertainty/spectral/support/global-minimality
   arguments; if full proof unavailable, isolate the cleanest sufficient lemma
   and test it on all known candidates (including u1 hyperplane, p1,p2,p1⊗p2,
   p* S62 S65, n=4 products, crystals outside window).
3. **Check/search for counterexample with ratio→0 or Δ<.098:** non-linear
   distributions in `ker R_n cap Delta` at u1; higher-n subgroup codes;
   global minimizers at s>u1 near u1 singular perturbation; structured supports.
   Any exact rational counterexample with ratio below candidate beta must be
   certified global.
4. **u1 face entropy lower bound / classification:** try prove
   `H(p)>=(2/3)n ln7` for all `p in ker R_n cap Delta`, or find face point with
   lower H/Δ; exact/sampled verification n=3,4; polynomial-method consequences.
5. Record positive/negative steps; every numeric exact/certified or labelled.
   No finite-only Theta claim; EOH out of scope.

## Deliverables

Root (lead): `PHASE7_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief.
Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
