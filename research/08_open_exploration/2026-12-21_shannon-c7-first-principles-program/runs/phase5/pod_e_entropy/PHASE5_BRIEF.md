# Pod E — Phase 5 brief (goal round 4): TRMI(1/8) on stationary/KKT classes

**Program:** Shannon C7 first-principles program · **Phase:** 5 (goal round 4)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-72` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase5/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

**New clue from root:** random *non-stationary* p at n=1,2, s in [u1,.6] violate
TRMI(1/8) by large margins (many beta < .01), so TRMI is not universal.

**Test whether TRMI(1/8) holds for ALL stationary points `W_s^{otimes n} p = m 1`
(and/or all KKT points: `(Wp)_x=m` on supp p, `(Wp)_x>=m` off supp), in the
window, not only global minimizers. If true on the stationary class, seek a proof
using stationarity alone; if false, exact rational falsifier.** Also continue
all-n/RENYI-LP/global certification as needed. EOH remains out of scope.

## Definitions (fixed) and phase-0..4 facts

C7 on Z7; `W_s=I+sA(C7)`, `W_s^{otimes n}(x,y)=s^{a(x,y)}` if every coordinate
equal or C7-adjacent else 0; `a(x,y)=#{i:x_i~y_i}` (adjacent only). Natural logs.
`u1=1/(2cos(pi/7))=0.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`.

```
m_n(s)=min_{p in Delta} p^T W_s^{otimes n} p;  q(x,y)=p_xp_yW_s^{otimes n}(x,y)/m_n(s)
K_xy=p_yW_xy/m_n(s); K_xx=p_x/m_n(s); n Delta_n=H(p)+log m_n=E_p[-log K_xx]
Lambda_n=E_q[a]/n; I_q=2H(p)-H(q)=H(p)-H(Y|X)=n Lambda_n log s - log m_n(s)
```

**TRMI(1/8):** `Delta_n(s;p) >= (1/8) I_q(X;Y)/n` for all global minimizers
(equivalent `8nDelta>=I_q`, `8H(p)+9logm-E_q[a]log s>=0`, `7H+H(Y|X)+8logm>=0`),
plus non-crystallinity. **RENYI(3/2):** `8nDelta>=D_{3/2}` (implies TRMI);
**RENYI-LP:** `8nDelta>=B_LP=L_n+2log F_n`,
`F_n=q_x+eta[(1-theta)sqrt(s)+theta s^{n/2}]`, `theta=(nLambda/eta-1)/(n-1)`
(n=1 `F_1=q_x+eta sqrt(s)`), proved `D_{3/2}<=B_LP` (phase 4).

Phase 0-4 status (see runs/phase0..4/pod_e_entropy): no all-n proof of
TRMI/RENYI(3/2); no certified-global counterexample inside `[u1,3/5]` at n=3/4;
all computed *global candidates* and *local KKT/SOSC* points in window pass TRMI
(S62 exact ratio `.12729784` closest; S65 `.13718986`; no KKT/SOSC violation found
in n=1/n=2/n=3 scans); certified-global failures only outside window (n=2
Stage-30 crystals s=.70-.95: TRMI ratios `.0607-.0616`, RENYI `.486-.492`; s=1
crystals). RENYI(3/2) passes window global candidates, S62 `1.004390`, S65
`1.081989`, p* `1.153203`; S62 alpha threshold `1.693414965`; S8 fails S62.
Exact rational K1 n=2 certificate: `m_K1>=92765173/1000000000=.092765173`,
gap `.000491897` (0.52746%) to candidate `143104/1534511`; K1 n=3/KKT-MILP
incomplete; p*, n2 s<1, n4 global optimality OPEN. DNN floor `vartheta^{-n}`.

## Lead's stationary-class observation (verify/extend rigorously)

For `s in (u1,1]`, `W_s` has eigenvalues `1+2s cos(2pi k/7)`: at `k=3`,
`1-2s cos(pi/7)` is nonzero for `s != u1` (negative for s>u1), all other
eigenvalues nonzero for s in [u1,1]. Hence `W_s` is invertible, so
`W_s^{otimes n} p = m 1` has the unique solution `p = m (W^{otimes n})^{-1}1`;
since `1` is an eigenvector with eigenvalue `(1+2s)^n`, this gives
`p = uniform on V_n`, `m = (1+2s)^n/7^n`. At `s=u1`, writing
`W_{u1}=theta^{-1}J+R` (`R>=0, R1=0`), any stationary `p` satisfies
`R_n p=(m-theta^{-n})1`; since `1 in ker R_n`, solvability forces `m=theta^{-n}`
and `p in ker R_n cap Delta = Argmin_n(u1)` (all stationary points are global
minimizers at u1). For the uniform stationary point at any n>=1:
`q = q_1^{otimes n}` with `q_1(x,y)=W_1(x,y)/(7(1+2s))`, hence
`Delta_n = log(1+2s) >= log(1+2u1)=.74665` and `I_q/n = I_1 <= log 7 = 1.94591`,
so `8 Delta_n >= 5.97 >> I_q/n` — TRMI holds with huge margin (and RENYI/other
bounds likely too). Please verify this classification/proof, check the s=u1
face/global-minimizer case, and extend to KKT points.

## Phase-5 tasks

1. **Stationary class `W p = m 1`:** prove the classification above rigorously
   (invertibility/eigenvalues for s in (u1,1], uniqueness uniform, s=u1 face),
   derive exact TRMI ratio/inequalities for the uniform stationary point all n,
   and check s=u1 face (all p in Argmin_n(u1)); test TRMI/RENYI(3/2)/RENYI-LP on
   stationary points at n=1,2,3 exactly. If a stationary counterexample exists
   (e.g. on s=u1 face or n>=3), give exact rational falsifier.
2. **KKT class** (`(Wp)_x=m` on supp, `>=m` off supp): search for exact rational
   KKT counterexamples at n=1,2,3 (all supports/symmetry-reduced/support-face
   search); test whether TRMI holds for all KKT points in the window. If a
   counterexample is found, prove its KKT validity exactly with rational data and
   report exact ratio; if none, attempt a KKT-based proof of TRMI or characterize
   KKT supports that could be tight (S62 etc.).
3. **All-n proof / RENYI-LP / global certification:** any progress using
   stationarity/KKT structure, spectral/Rényi/entropy identities; K1 n=2/n=3,
   KKT-MILP/B&B/copositivity if feasible; no finite-only Theta claim.
4. Record both positive and negative steps; every numeric claim exact/certified
   or labelled. Update `PHASE5_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`.

## Deliverables

Root (lead): `PHASE5_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief.
Each member: `members/<name>/README.md`, `submission.json`, `scripts/`, `outputs/`.
No finite-only Theta claim; EOH out of scope; corridor unchanged.
