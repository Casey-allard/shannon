# Pod S — PHASE 7 RESULTS (task-85, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase7/pod_s_spectral/`. **Status:** Phase-7 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..6 inputs read-only.

**Task:** independently attempt to prove weak TRMI(beta) with any uniform
`beta>0` (target `1/16=0.0625` or smaller) on `[u1,3/5]`, or find
certified-global minimizers with ratio→0; assess whether non-global KKT
constants matter. Root observation: any uniform beta>0 gives Θ<θ; exact u1
counterexample only caps beta≤.09341109195.

**Definitions:** C7 on Z7, `W_s=I+sA(C7)`, `m_n(s)=min_{p∈Δ} p^T W_s^{⊗n}p`,
`q(x,y)=p_xp_yW_xy/m`, `nΔ_n=H(p)+log m_n=E_p[-log K_xx]`,
`I_q=2H(p)−H(q)=nΛ_n log s−log m_n`, `R:=nΔ_n/I_q`. TRMI(beta):
`nΔ_n≥beta I_q` ⇔ `R≥beta`. `u1=1/(2cos(π/7))=0.5549581320873712`,
`θ=7/(1+2u1)=3.3176672073940954`.

---

## 1. Bottom line

- **PROVED (new, exact):** TRMI(1/16) holds for **all u1 uniform-code global
  minimizers**: `p` uniform on `H=K^⊥` for a linear code `K≤F7^n` whose every
  nonzero codeword hits `{3,4}`. Rate bound `k/n≤1/3` (Alon–Füredi,
  polynomial `P(m)=∏((m·g_j)^2−9)`), hence
  **`R ≥ [(2/3)ln7−lnθ]/lnθ = 0.081726557091927 > 1/16`**.
  Direct sums of `K0=span(1,2,3)` attain `R=0.093411091947` (constant).
  This class cannot refute TRMI(β) for β≤1/16 and gives no ratio→0
  (R→0 would need rate→ρ*=1−lnθ/ln7≈.3837>1/3).
- **NOT PROVED:** any uniform beta>0 (including 1/16) for **general
  non-uniform u1 face points** or **s>u1 global minimizers**. No
  certified-global minimizer with ratio→0 found; no certified-global window
  point below 1/16 found. Target 1/16 remains open outside the uniform-code
  class.
- **Exact reductions:** for any global minimizer `R≥H/L−1` (`L=−log m`,
  `H=H(p)`); sufficient entropy-gap lemma `H≥(1+β)L` ⇒ TRMI(β) (for β=1/16:
  `H≥(17/16)L=1.27421576 n` at u1 since `L≤nlnθ`). At u1,
  `p∈ker R_n∩Δ` gives `p_x≤θ^{-n}` and `H≥L`, `nΔ≥0` (not yet β>0 for
  non-uniform face).
- **KKT assessment:** all recorded window KKT/global points pass 1/16; minimum
  recorded KKT ratio `.09341109195` at `p_H,u1` (uniform-code global), then
  `.11694495` at `p_H,s=.6` (KKT non-global); n1 `.291527`, n2 `.163601`,
  n3 scanned `.153319`, S62 `.127298`, S65 `.137190`, p* `.145288`. A
  KKT-only proof is not logically ruled out for β=1/16 by data, but
  code-supported KKT points (uniform on an independent support `S` with
  coverage; Δ=0, R=0) exist outside the window (s=.70-.95 crystals
  R=.0607-.0616), and any KKT-only route must exclude them inside the window;
  global optimality is essential for any complete proof. KKT-universal cap
  is `.0934110919` (including u1) or `.116945` at s=.6.

## 2. Coding interface: Alon–Füredi rate theorem (lead, w1, w3, w5)

**Theorem.** Let `K≤F7^n` be a linear code of dimension `k` with the hit
property: every nonzero codeword has at least one coordinate in `{3,4}`.
Then `k/n≤1/3`.

**Proof.** Write `K={mG:m∈F7^k}`, with generator columns `g_j∈F7^k`. The hit
property says: for every `m∈F7^k\{0}`, some `j` has `m·g_j∈{±3}`, i.e.
`(m·g_j)^2=9`. Define `P(m)=∏_{j=1}^n((m·g_j)^2−9)∈F7[m_1,...,m_k]`, degree
`2n`. Then `P(m)=0` for all `m≠0` (some factor zero), while
`P(0)=(−9)^n≠0` in F7. By the Alon–Füredi theorem, a nonzero polynomial
vanishing on all but one point of the grid `F7^k` has degree at least
`k(7−1)=6k`. Hence `2n≥6k`, i.e. `k/n≤1/3`. ∎

Tight: direct sums of `K0=span(1,2,3)≤F7^3` (rate1/3, `k=1`, `n=3`) attain
`n=3k`. Verified exactly for `k=1..5` (n=3,6,9,12,15; all nonzero messages
covered; P(0)≠0 and P(m)=0 for all m≠0); w5 independently enumerated k=3,n=9
(342 nonzero messages covered, P0=6). w3 exhaustive RREF n=3: k=1 count8 all
R=.093411, k=2 none; n=4: k=1 count128 best R=.25777, k=2,k=3 none. Lead
set-cover ILP found k=3 n=9 cover (n=9=3k) after timeout at 120s, consistent.
(An earlier SciPy/HiGHS set-cover integrality quirk reported by w1 is
superseded by the theorem and explicit direct sums.)

**Uniform-code corollary.** For `p` uniform on `H=K^⊥` at `s=u1`:
`|H|=7^{n−k}`, `H(p)=(n−k)ln7`; `p∈ker R_n` iff K has hit property; then
`W^{⊗n}p=θ^{-n}1`, `m=θ^{-n}`, `nΔ=(n−k)ln7−nlnθ`; also
`I_q=n(Λlnu1+lnθ)` with `Λ≥0`, `lnu1<0`, so `I_q≤nlnθ`. With `k/n≤1/3`:
`nΔ≥n[(2/3)ln7−lnθ]=n·0.098223...>0`, and
**`R=nΔ/I_q ≥ [(2/3)ln7−lnθ]/lnθ = 0.081726557091927 > 1/16=0.0625`.**
(The value 0.08196 in an early lead update was an arithmetic slip; corrected
by w1/w3/w5 and everywhere in this report.) Direct sums: `R=.093411091947`
constant; `R→0` would need `k/n→ρ*=1−lnθ/ln7≈0.3837`, impossible for
hit codes. So uniform-code minimizers cannot refute weak TRMI(β≤1/16) nor
give ratio→0.

## 3. Exact u1 certificate and the counterexample (w5, w3, w4)

- `u1=1/(2cosπ/7)` and `θ=7/(1+2u1)` in `Q(cosπ/7)`:
  `u1=0.55495813208737119142…`, `θ=3.31766720739409539273…`.
- `W_u1` eigenvalues: `7/θ=2.10991626417…` (mult1), `1.69202147163…` (2),
  `0.75302039628…` (2), `0` (2); rank5.
- `H={x0+2x1+3x2=0}≤F7^3`, `|H|=49`, `p` uniform on H. Exact sequential
  application verifies **`W_u1^{⊗3}p=θ^{-3}1` for all 343 states exactly in
  Q(cosπ/7)** ⇒ p∈ker R_3 exactly, m3=θ^{-3}, p exact global minimizer.
- `K=span(1,2,3)`: all 6 nonzero words `(t,2t,3t)` hit coordinate 3 or4.
- Exact `Λ=0.25474932103706683`; `nΔ=0.2940346353704522`;
  `I_q=3.1477486157344567`; **`R=0.09341109194701235<1/8`, `>1/16`**.
  (This is the Phase-6/lead exact global counterexample to TRMI(1/8) at u1;
  it caps a uniform beta at ≤.09341109.)
- Face facts: `W_u1` rank5, `R=W−θ^{-1}J` PSD rank4; `ker R_n` dims
  `7^n−5^n+1=3,25,219`; at u1 stationary=`ker R_n∩Δ`=all global minimizers.
  Non-uniform face ratios known: n1 .30938, n2 .20646, n3 p1⊗p2 .24026,
  uniform .83941, p_H .0934111 (min recorded). Random alternating-projection
  face sampling: n=2 60 samples min R=.58015, min H/n=1.75098; n=3 40 samples
  min R=.70048, min H/n=1.83598 (samples only). No face point below 1/16 found.

## 4. Universal reductions and missing entropy lemma (w2, w4)

For any global minimizer `p` (and any KKT point), `m=p^TWp`, `L=−log m>0`,
`H=H(p)`:
1. `m_n(s)` nondecreasing in s (W entries increase, p≥0) ⇒
   `m_n(s)≥m_n(u1)=θ^{-n}` ⇒ `L≤nlnθ`.
2. KKT `Wp≥m1`, equality on support; `W_xx=1`, `W_xy≥0` ⇒ `p_x≤m`, so
   `p_max≤m`.
3. `m=Σp_x²+2Σ_{x<y}W_xy p_xp_y≥Σp_x²` ⇒ `H(p)≥H_2(p)=−logΣp_x²≥L`.
4. `I_q=nΛlns+L≤L` (`s≤1,Λ≥0`), also `I_q≤H(p)`.
5. Hence **`R=nΔ/I_q=(H−L)/I_q ≥ (H−L)/L = H/L−1`**.
6. **Sufficient entropy-gap lemma:** `H(p)≥(1+β)L` ⇒ `R≥β` (TRMI(β)).
   For β=1/16: `H≥(17/16)L`; at u1 `L=nlnθ`, so
   `H(p)≥(17/16)nlnθ=1.27421576 n` suffices (equivalently
   `p_max≤m^{17/16}`).
   Equality `H=L` iff p uniform on an independent code support (crystal,
   Δ=0). At u1, `p∈ker R_n∩Δ` gives `W^{⊗n}p=θ^{-n}1` and nonnegativity
   gives `p_x≤θ^{-n}` ∀x ⇒ `H≥nlnθ=L`, `nΔ≥0` (not yet β>0 for non-uniform
   face).

**Exact missing lemma (main blocker):** prove a uniform entropy gap
`H(p)≥(1+β)L` (target β=1/16) for all `n`, all `s∈[u1,3/5]`, and all global
minimizers; in particular at u1 prove `H(p)≥(2/3)nln7` for all
`p∈ker R_n∩Δ` (linear-subspace case proved via Alon–Füredi; nonlinear face
open). Without global optimality the lemma fails: crystals (independent
supports) have H=L, R=0.

## 5. s>u1 global minimizers and KKT data (w4, w2, w3)

- Recorded window candidates all pass 1/16: p* n3 s=.6 R=.14528833
  (H/L−1=.13718); uniform n1 u1 R=.83941; n1 min KKT .291527; n2 min KKT
  .163601; n3 scanned KKT min .153319; S65 .13718986; S62 .12729784;
  p_H KKT at s=.6 .11694495.
- Outside-window n=2 crystals s=.70-.95: R=.0607058-.0616311 (<1/16), so a
  uniform positive beta for the *closed window* must use the upper end 3/5;
  any extension beyond 3/5 to s≥.70 fails β=1/16.
- Global optimality beyond u1 is only partially certified (K1 n=2
  m≥.092765173; n=3/4 open). No certified-global ratio→0 anywhere.

## 6. KKT-vs-global assessment (w4)

- For s∈(u1,1], W_s invertible ⇒ unique full-support stationary point is
  uniform (window ratio ≥.8394).
- Exact boundary-KKT hyperplane family `p_H` n=3: support H (49 points),
  `m_H(s)=(1+2s^3)/49`, `E_q[a]=6s^3/(1+2s^3)`, `Λ=2s^3/(1+2s^3)`,
  `nΔ=log(1+2s^3)`, `I_q=E_q[a]log s+log(49/(1+2s^3))`. Exact KKT at
  rational s=.56,.57,.58,.59,.6 with positive off-support slacks
  .0002364,.0007063,.0011773,.0016494,.0021224 and ratios
  .095906,.100961,.106154,.111483,.116945; at u1 ratio .093411 (global);
  401-point grid on [u1,.6] confirms KKT throughout and ratio increasing.
- All recorded window KKT points have R≥.093411 (actually p_H u1 global) and
  at s=.6 min .116945; so β=1/16 is not contradicted by recorded KKT data.
- However, **code-supported KKT points**: uniform p on an independent support
  S with coverage `Σ_{y∈S}s^{a(z,y)}≥1` for z∉S solves W_SS p=1, Δ=0,
  R=0 ⇒ any β>0 fails for KKT-only; such crystals exist outside window
  (s=.70-.95). Averaging gives |S|≥(7/(1+2s))^n; at u1 this is θ^n, impossible
  (α(C7^n)<θ^n), but near s=.6 RHS has rate 3.1818^n, compatible with known
  code rates >3.2588^n; whether such supports exist inside window is open.
  **A KKT-only proof of any uniform β>0 is not automatically valid; a proof
  must either exclude code-supported KKT in window or use global optimality.**
  For β=1/16 the recorded KKT evidence is positive but not a proof.

## 7. Certification, calibration, verdict

- w5 independently audited: exact u1 algebraic certificate
  `W^{⊗3}p=θ^{-3}1` all 343 states, Λ/nΔ/I_q/R match to ≤1e-15; hit-code
  theorem/polynomial verified; k=3,n=9 direct sum enumerated; w1 audit pass,
  only discrepancy the corrected lead typo .08196→.08172655709.
- Calibration C5/G27 not central to this phase; u1/θ exact values as above;
  corridor unchanged.
- **PROVED:** rate≤1/3; TRMI(1/16) for u1 uniform-code minimizers
  (R≥0.08172655709>1/16); universal reductions R≥H/L−1 and entropy-gap
  sufficient lemma; exact u1 hyperplane/global certificate.
- **OPEN:** TRMI(β) for any uniform β>0 over *all* window global minimizers
  (non-uniform u1 face, s>u1), absence of certified-global ratio→0, and
  KKT-only exclusion of crystals. No finite-level number is promoted to a Θ
  bound. **Files:** `PHASE7_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`, `POD_REPORT.md/json`, `README.md`, `lead/`,
  `w1_code_search/`, `w2_beta_proof/`, `w3_global_min/`, `w4_kkt_beta/`,
  `w5_phase7_audit/`.


## 8. Pod V corrections / qualifications (recorded)

- For a general hit-property linear code `K`, the proved uniform-code bound is
  **`R≥0.081726557091927`** (all `K`), NOT `.093411`; the value `.093411` is
  attained by direct sums of `K0=span(1,2,3)` (and the hyperplane n=3). The
  minimum of R over all such K is not proved (could be between the universal
  bound and .093411).
- **`p_H` global-tie at s≈.5552/.5560 is a numeric artifact.** `p_H` is an
  exact global minimizer at `s=u1` only (`W_u1^{⊗3}p=θ^{-3}1`); for `s>u1`
  it is boundary KKT non-global. No claim that `p_H` ties the global minimum
  at s>.5552/.5560 is made.
- The entropy floor **`H≥(2/3)n ln7` applies only to the u1 face**
  `p∈ker R_n∩Δ`; it is NOT automatic for s>u1 global minimizers (there
  `L≤nlnθ< (2/3)nln7`? note `(2/3)ln7=1.2973 > lnθ=1.1993`, so this floor
  would be stronger than needed and is not claimed for s>u1). For s>u1 the
  required target is `H≥(17/16)L` with `L≤nlnθ`.
