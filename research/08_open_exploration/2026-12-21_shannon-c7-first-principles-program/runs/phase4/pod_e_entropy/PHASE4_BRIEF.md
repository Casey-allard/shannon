# Pod E — Phase 4 brief (goal round 3): TRMI(1/8) — proof via spectral/log-Sobolev/Rényi(3/2), or certified-global counterexample

**Program:** Shannon C7 first-principles program · **Phase:** 4 (goal round 3)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-70` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase4/pod_e_entropy/` (lead owns root; each worker only
`members/<name>/`). Phases 0-3 are read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Continue **TRMI(1/8)** only (EOH stays out of scope; do not revive). Deliver one of:
1. an all-`n` proof of TRMI(1/8) (or a clean sufficient sublemma such as RENYI(3/2)
   or a new spectral/log-Sobolev/correlation inequality), or
2. a **certified-GLOBAL minimizer counterexample at n=3 or n=4** inside the stated
   window, or
3. an exact global classification / copositivity result that advances certification
   (e.g. completing n=2 global proof, K1/K2/KKT-MILP, B&B over supports), with
   honest negative results where incomplete.

## Definitions (fixed)

C7 on Z7; `W_s=I+sA(C7)`, `W_s^{otimes n}(x,y)=s^{a(x,y)}` if every coordinate equal
or C7-adjacent else 0; `a(x,y)=#{i:x_i~y_i}` (adjacent only). Natural logs.
`u1=1/(2cos(pi/7))=0.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`.

```
m_n(s)=min_{p in Delta(V_n)} p^T W_s^{otimes n} p; Argmin_n(s)=GLOBAL minimizers
q(x,y)=p_xp_y W_s^{otimes n}(x,y)/m_n(s); K_xy=p_y W_xy/m_n(s) (p-reversible, K1=1)
K_xx=p_x/m_n(s); n Delta_n(s;p)=H(p)+log m_n(s)=E_p[-log K_xx]
Lambda_n=E_q[a]/n; I_q=2H(p)-H(q)=H(p)-H(Y|X)=n Lambda_n log s - log m_n(s)
```

**TRMI(1/8):** for all `n>=1`, all `s in [u1,3/5]`, all global minimizers p:
`Delta_n(s;p) >= (1/8) I_q(X;Y)/n` (equiv. `8nDelta >= I_q`, or
`8H(p)+9log m_n-E_q[a]log s >=0`, or `7H(p)+H(Y|X)+8log m_n>=0`), plus
non-crystallinity on `(u1,3/5]` (crystals at s=1 fail). Conditional on TRMI:
`Theta(C7)<=3.3093664483` (NOT proved).

## Established phase-0..3 status (read phase-2/3 reports under runs/ for detail)

- No all-n proof; no certified-global counterexample inside `[u1,3/5]` at n=3/4.
  Only certified-global TRMI failures are outside the window: n=2 Stage-30 crystal
  S13 at s=.70,.75,.80,.85,.90,.95 (`beta=0.0607..0.0616 << 1/8`) and s=1 crystals.
- Empirical/sharp: window global-candidate min `beta=.1452883` at n=3 p* (global
  OPEN); n=2 s=.60 `.1636008`; n=1 exact window `.3097-.3108`; n=3 refined
  `.56..60`: `.234327,.192130,.164061,.154905,.145288`; n=4 p2⊗p2 `.163601`.
  Smallest anywhere in window exact local KKT S62 `.12729784` (S65 `.13718986`);
  no local KKT/SOSC TRMI violation found. Exact n=2 S16 crossing root
  `s=0.6594985658` (bracket 1e-8); n=3 continuation root `0.6154724588` (1e-7).
  n=1 Branch-A interval certificate `[277479/500000,3/5]`: G>=.1936053344.
- Proved spectral identities (w3): `Tr K=sum lambda_j=1/m`; `Tr M^2=1+chi^2=sum
  lambda_j^2`; `q_x=m sum d_x^2`; `Tr M^2>=q_x/m`; Schur–Horn
  `nDelta=m sum phi(d)>=H(pi)-L_n>=0`. K reducible on compute non-crystal
  candidates (spectral gap 0; within-class gaps shrink); no MTP2 order (0/5040),
  so standard FKG/HGR/Griffiths lattice route unavailable.
- Sufficient candidates: **S8** `nDelta >= (1/8)ln(1+chi^2)` (tensorizes; holds
  window candidates; FAILS exact S62 `.124248`; global-only). **RENYI(3/2)**
  `8nDelta >= D_{3/2}`, `D_alpha=1/(alpha-1)ln(p^T W_{s^alpha}p/m^alpha)=D_alpha(q||p⊗p)`
  (survives S62 1.004390, S65 1.081989; window min 1.153203 at p*; fails
  outside-window crystals; S62 alpha threshold `alpha*=1.693414985`).
- Negative routes: Rényi-2 `nDelta>=-ln q_x` insufficient at p*; stronger
  `H>=(9/8)(-lnm)` fails S62; water-filling short at S62 by .00419; cap+collision
  fails p*/S62; Shannon–Rényi2 gap `G=H-H2>=I_q/8+ln q_x` (p* .139673 vs .071476;
  S62 .063919 vs .056355; crystal s=.70 .050250 vs .196437 FAIL).
- Global certification: DNN exact `vartheta^{-n}`; n=2 s=3/5 candidate
  `m=143104/1534511=.093257070168`; K1 n=2 `.092765173` (w2/w4 agree; exact
  rational LDL^T cert `m_K1>=92765173/1e9` with reconstructible H0 in w2
  `04_k1_n2_rational_cert.py`/k1_lib); gap `.000491897` (0.527%); K1 n=3
  constructed (N=343, Kh=1536, 564 constraints) but SCS incomplete; KKT-MILP n=2
  case A infeasible, B cases incomplete; p*, n=2 s<1, n=4 global OPEN.

## Phase-4 tasks

1. **Prove RENYI(3/2) / TRMI / new sufficient inequality.** New ideas welcome:
   PSD of `W_{s^{3/2}}` when `s^{3/2} <= u1` (`s<=3/5` gives `s^{3/2}<=.4648<u1`!),
   operator/Hölder/interpolation inequalities for `p^T W_{s^alpha}p`, Rényi divergence
   inequalities, spectral/log-Sobolev/entropy-decay, correlation/HGR beyond MTP2,
   or an entropy consequence of outside-support copositivity. Test at exact S62/S65,
   n=1/n=2 exact, p*, crystals. Record negative steps precisely.
2. **Exact global classification/copositivity.** Push n=2 s=3/5 global certification
   (K1 rational cert reconstruction/verification; K2/higher copositive hierarchy;
   CLARABEL on deduplicated SDP; KKT-MILP with better cuts/symmetry/case handling;
   support-face B&B). Push K1 n=3 (symmetry block reduction / CLARABEL / SDP
   restart) and n=4 B&B. Any completed global certificate must be reproducible and
   independently checkable; otherwise record honest incomplete status.
3. **Certified-global counterexample at n=3/4.** Search for a global minimizer
   violating TRMI inside the window; also test any newly certified global point.
   A local KKT point is not a global counterexample.
4. **Sharp constants/boundaries** and exact rational brackets as needed; verify
   RENYI(3/2) against any new candidates.

## Deliverables

- Root (lead): `PHASE4_RESULTS.md/json`, updated `BLOCKER.md`, `LEDGER.md`,
  `ROSTER.json`, this brief.
- Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
- Every numeric claim exact/certified or labelled lab/numeric; no finite-only Theta
  claim; EOH out of scope; corridor unchanged.
