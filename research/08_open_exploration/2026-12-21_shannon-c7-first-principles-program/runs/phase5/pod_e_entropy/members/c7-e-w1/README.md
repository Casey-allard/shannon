# c7-e-w1 — Phase 5: TRMI(1/8) on the stationary and KKT classes

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 5 (`task-72`) |
| Target | TRMI(1/8) on all stationary points `W_s^{tensor n}p=m1` and all KKT points in the window `[u1,3/5]` |
| Status | **stationary class fully classified; TRMI(1/8), RENYI(3/2), RENYI-LP PROVED on the stationary class**; **KKT/global class still OPEN**, no KKT counterexample found |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; **no finite-only Theta claim**, EOH out of scope |

Notation and prior phases: [README_phase4.md](README_phase4.md),
[README_phase2.md](README_phase2.md), [README_phase1.md](README_phase1.md),
[README_phase0.md](README_phase0.md). All logs natural. `W_s=I+sA(C7)`,
`m_n(s)=min_p p^T W_s^{tensor n}p`, `q(x,y)=p_xp_yW_s^{tensor n}(x,y)/m`,
`K_xy=p_yW_{xy}/m`, `H(p)=-sum p ln p`,
`Delta_n=(H(p)+ln m)/n`, `Lambda_n=E_q[a]/n`,
`I_q=2H(p)-H(q)=H(p)-H(Y|X)=n Lambda_n ln s - ln m`,
`D_alpha=1/(alpha-1) ln(p^T W_{s^alpha}^{tensor n}p/m^alpha)`.
`u1=1/(2 cos(pi/7))=0.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`,
`Lambda(s)=1+2s`, `J` all-ones matrix.

---

## 0. Outcome in one screen

1. **Stationary class solved rigorously.** For `s in (u1,1]`,
   `W_s` has eigenvalues `1+2s cos(2*pi*k/7)`, all nonzero; `W_s` is invertible
   and the only stationary point `W_s^{tensor n}p=m1` is the uniform law
   `p=1/7^n`, with `m=(1+2s)^n/7^n`. For every `n>=1`:
   `Delta_n=ln(1+2s)`, `q=q_1^{tensor n}`,
   `I_q/n=I_1(s)=ln(7/(1+2s))+(2s/(1+2s))ln s <= ln 7`, hence
   `8 Delta_n >= 8 ln(7/vartheta)=5.97319... > ln 7 >= I_q/n`.
   This proves **TRMI(1/8) on all stationary points for s in (u1,1]**, in fact
   with enormous margin. It also proves RENYI(3/2) and RENYI-LP there (§1.3).
2. **At `s=u1` the stationary class is exactly the global-minimizer face**
   `M_n = Argmin_n(u1) = Delta_{7^n} cap ker(R_n)`,
   `R_n=W_{u1}^{tensor n}-vartheta^{-n}J^{tensor n} >=0`; all stationary points
   have `m=theta^{-n}` and are global minimizers. `M_1` has 7 vertices (shifts of
   `p1`); `M_2,M_3` are high-dimensional (dim 25,219). No violation of
   TRMI(1/8), RENYI(3/2), or RENYI-LP was found on `M_1,M_2,M_3`, including
   non-product vertices: best (smallest) ratios found are
   `n=1: TRMI .309380` (p1 vertex), `n=2: .206456` (p2, support 21),
   `n=3: .240263` (product p1⊗p2), all far above `1/8`; RENYI(3/2) ratios
   `2.441,1.6276,1.8947`; RENYI-LP `2.441,1.6276,1.8909`.
3. **KKT class is not solved; no counterexample found.** Full-support KKT points
   are stationary (solved). Boundary KKT supports remain open. Evidence:
   - n=1: all 15 KKT points at each of 9 rational `s in [.555,.6]` pass;
     minimum TRMI ratio `.291527` at s=3/5.
   - n=2 exact rational S20 at s=3/5: ratio `.163601`, RENYI32 `1.2977`.
   - n=3 exact p* at s=3/5: `.145288`, RENYI32 `1.1532`; exact strict-local KKT
     S62 is closest anywhere `.12729784` (G=+.007564>0), S65 `.13718986`.
   - Random support KKT search (no SOSC filter): 8000 n=2, 4000 n=3 at s=.6 and
     2500 n=3 at s=.58 found 0 feasible KKT supports; random local-KKT scans
     n=2/3 across the window (phase 2/4) also found no violation; 4000-proposal
     multi-swap search around S62 found 0 feasible new local KKT.
   Thus TRMI(1/8) on all KKT points remains plausible and unproved.
4. **Non-stationary p violate TRMI** (lead's clue), so stationarity/KKT is
   essential; random p is not a counterexample to the KKT/global statements.
   The exact missing lemma is unchanged: TRMI(1/8) (or RENYI(3/2)/endpoint-MGF)
   for all global minimizers, or a proof on the KKT class. No finite-only Theta
   claim; outside-window certified-global crystals still fail.

---

## 1. Stationary-class theorem (proved)

Artifacts: `outputs/stationary_class.json`, script `scripts/stationary_class.py`.

### 1.1 Eigenvalues and invertibility

`W_s=I+sA(C7)` is circulant; eigenvalues are `lambda_k(s)=1+2s cos(2*pi*k/7)`,
`k=0,...,6`. For `s in (u1,1]`:
- `k=0`: `1+2s>0`;
- `k=1,6`: `cos(2pi/7)>0`, so positive;
- `k=2,5`: `cos(4pi/7)>-1/2` (since `4pi/7<2pi/3`), so `1+2s cos(4pi/7)>1-1=0`
  for `s<=1`, positive;
- `k=3,4`: `cos(6pi/7)=-cos(pi/7)`, so
  `lambda_3(s)=1-2s cos(pi/7)=1-s/u1`, which is `<0` for `s>u1`, `=0` at
  `s=u1`, and `>0` for `s<u1`.
Hence `W_s` is invertible for `s in (u1,1]` (and for `s<u1`), and singular only
at `s=u1` on `(0,1]` (rank 5). Numerically at grid `.555,...,1`: min `|eig|` is
`.009085` at s=.56, `.081163` at s=.6, `0` only at s=u1 (`outputs/stationary_class.json`).

### 1.2 Unique stationary point for `s in (u1,1]`

`W_s^{tensor n}p=m1` with `W_s^{tensor n}` invertible gives
`p=m(W_s^{tensor n})^{-1}1`. Since `W_s 1=(1+2s)1=Lambda(s)1`,
`(W_s^{tensor n})^{-1}1=Lambda(s)^{-n}1`, so `p` is uniform:
`p_x=m Lambda(s)^{-n}` for all `x`; `sum p=1` gives `p_x=1/7^n` and
`m=Lambda(s)^n/7^n`. Uniqueness is exact; the same holds for `s in (0,u1)`.

### 1.3 Exact TRMI / RENYI ratios at the uniform stationary point

For uniform `p` on `V_n` (`H(p)=n ln 7`):
```
m=Lambda^n/7^n,  n Delta_n = H(p)+ln m = n ln Lambda,  Delta_n=ln Lambda=ln(1+2s).
q(x,y)=p_xp_yW_{xy}/m = W_{xy}/(7^n Lambda^n) = q_1(x,y)^{tensor n},
q_1(x,y)=W_1(x,y)/(7 Lambda): diagonal 1/(7Lambda) (7 pairs), adjacent s/(7Lambda) (14 pairs).
```
Therefore
```
I_q(X;Y)/n = I_1(s) = 2 ln 7 - H(q_1)
= ln(7/Lambda) + (2s/Lambda) ln s <= ln 7.
```
At s=.6 (`Lambda=2.2`): `Delta=.78845736`, `I_1=.87882063`, ratio
`Delta/I_1=.89717666`, `8 Delta/I_1=7.04706`.
At s=u1 (`Lambda=7/vartheta=2.1099163`): `Delta=ln(7/vartheta)=.74664826`,
`I_1=.88949216`, ratio `.83940960`, `8Delta/I_1=6.55574`.
For all `s in [u1,1]`, `Delta>=ln(7/vartheta)=.746648`, so
`8 Delta >= 5.97319 > ln 7 >= I_1 = I_q/n`. **TRMI(1/8) is proved for every
stationary point at every `s in (u1,1]` and every `n`, with margin
`8 Delta-I_1 >= 5.97319-1.94591=4.02728`.**

**RENYI(3/2) and RENYI-LP also hold there.** `D_{3/2} <= -ln m`
because `W_{s^{3/2}}<=W_s` entrywise and `p^TW_s^{tensor n}p=m`
(phase 2); hence `D_{3/2} <= n ln(7/Lambda) <= n ln vartheta = 1.1992 n`
while `8 n Delta >= 5.97319 n`. For RENYI-LP, `B_LP=L_n+2 ln F_n <= L_n=-ln m`
(since `F_n<=1`), so `8nDelta >= B_LP` as well. Numerically at s=.6:
RENYI32 ratio `8nDelta/D32=7.04706`; RENYI-LP ratio `7.04706` (n=1,2) and
`6.98585` (n=3, where F_n<1); at u1 `6.55574` / `6.48654`. All margins huge.

### 1.4 Singular point `s=u1`: stationary class = global-minimizer face

Write `W_{u1}=vartheta^{-1}J+R` with `R>=0`, `R1=0`
(`R` has eigenvalues `lambda_1,lambda_2` mult 2, and 0 on the constant and
k=3,4 modes). Expanding:
`W_{u1}^{tensor n}=vartheta^{-n}J^{tensor n}+R_n`, `R_n>=0`, `R_n1=0`.
If `W_{u1}^{tensor n}p=m1`, then `R_n p=(m-theta^{-n})1`. Multiplying by `1^T`
and using `1^T R_n=0` gives `0=(m-theta^{-n})7^n` ⇒ `m=theta^{-n}`, and then
`R_n p=0`, so `p in ker R_n cap Delta`. Conversely every such `p` satisfies
`W^{tensor n}p=theta^{-n}1`. Since `R_n>=0`, this is exactly
`Argmin_n(u1)`. Hence **all stationary points at u1 are global minimizers**;
the stationary set is the face `M_n` of dimension `7^n-5^n+1`
(n=1:3, n=2:25, n=3:219).

### 1.5 Tests on the `s=u1` face `M_n`

Artifacts: `outputs/u1_face_search.json`, `outputs/n1_face_min.json`,
`outputs/stationary_class.json`; scripts `u1_face_search.py`, `n1_face_min.py`,
`stationary_class.py`.

- **n=1:** `M_1` has 7 vertices (cyclic shifts of p1). All vertices give
  TRMI ratio `.30937956`; 3000 random convex combinations (Dirichlet(.5)) give
  min `.381654`; SLSQP over vertex weights converges to a vertex with min
  `.30937956`; uniform (interior) `.839410`. RENYI(3/2) min `2.441163`.
- **n=2:** `M_2` dim 24. 1200 random LP vertices: all TRMI pass, min ratio
  `.206456` attained at `p2` (support 21); RENYI(3/2) min `1.62759`,
  RENYI-LP min `1.62759`. Known points: p1⊗p1 ratio `.309380`, uniform
  `.839410`. 80 feasible interior/vertex samples in `stationary_class.json`
  min TRMI `.241124`, qx range `.2246-.6706`.
- **n=3:** `M_3` dim 218. 120 random LP vertices: min TRMI ratio `.288883`
  (support 125); 55 feasible samples: min `.291696`; known **non-product**
  vertex p1⊗p2 (support 105): TRMI `.240263`, RENYI(3/2) `1.89466`, RENYI-LP
  `1.89087`; p1^3 `.309380`; uniform `.839410`. All pass with large margin.
- Observed worst face ratios (`n=2` p2 `.206456`, `n=3` p1⊗p2 `.240263`,
  `n=1` p1 `.309380`) are far above `1/8`; **no stationary counterexample at
  u1** was found. An analytic proof on the entire face is not yet obtained.

**A sufficient route on `M_n`.** Since `I_q <= -ln m = n ln vartheta` at u1
(and trivially `I_q<=H`), TRMI(1/8) would follow from the entropy bound
`H(p) >= (9/8) n ln vartheta = 1.34917 n` (or from the weaker endpoint
conjecture `H(p)>=H(p2)/2*n=1.42327n` of W6_SP). Numerically the cap+collision
distributional lower bound (`minH(theta^-n, ||p||^2)`) exceeds this threshold at
the tested vertices: p1 `H>=1.50387 >1.34917`; p2 `2.76635 >2.69834`;
p1⊗p2 `4.22992 >4.04751`. Proving this entropy bound for all `p in M_n` would
prove TRMI at u1; not yet done.

---

## 2. KKT class and exact/rational searches

Artifacts: `outputs/n1_kkt_window_scan.json`,
`outputs/kkt_random_support_search.json`, plus Phase-2/4 outputs
(`all_kkt_evidence.json`, `local_kkt_trmi_scan.json`, `s62_s65_trmi_check.json`,
`local_trmi_multiswap.json`).

KKT definition: `(W_s^{tensor n}p)_x=m` for `x in supp(p)` and
`>=m` off support, `p in Delta`. If `supp(p)=V_n` then KKT is stationarity
`solved in §1`; boundary supports remain.

### 2.1 n=1 exact all-KKT scan

`scripts/n1_kkt_window_scan.py` solves the KKT equations over Q for all 127
nonempty supports at 9 rational `s in [.555,.6]` (`111/200,56/100,113/200,
57/100,29/50,117/200,59/100,119/200,3/5`). At each `s` there are 15 valid KKT
points; **zero violations** of TRMI(1/8). Min ratios:
`.309383,.309736,.310039,.310293,.310648,.310750,.310801,.310800,.291527`.
At s=3/5 all-KKT min is `.29152725` (interior full-support/uniform branch gives
higher), safely above `.125`.

### 2.2 n=2, n=3 exact rational KKT points and random local scans

- n=2, s=3/5, S20 (support 20): exact KKT point
  `m=143104/1534511`; TRMI ratio `0.1636008143`, RENYI(3/2) ratio `1.297702`
  (passes). S21 at s=.56 ratio `.197646`; all other computed n=2 window
  candidates pass (min `.163601`).
- n=3, s=3/5: exact p* (support 87) ratio `.1452883295`, RENYI32 `1.153203`;
  exact local KKT S62 (support 62) ratio `.1272978422`, `G=+.00756399`,
  RENYI32 `1.004390` (closest anywhere); exact local KKT S65 (support 65) ratio
  `.1371898634`, RENYI32 `1.081989` — all pass TRMI(1/8).
- Random local-KKT scans across the window n=2 (97/99/99 points at
  s=.56/.58/.60) and n=3 (50/50/50) pass with min TRMI ratios
  `.163601`/`.161465`, and min RENYI32 ratios `1.297702`/`1.193128`; no
  violation found.
- **Random-support KKT search without SOSC filter**
  (`scripts/kkt_random_support_search.py`): 8000 random supports n=2 s=.6,
  4000 n=3 s=.6, 2500 n=3 s=.58 produced **0 feasible KKT supports** (random
  supports almost never satisfy positivity + all off-slacks; feasible KKT
  supports are highly non-generic). This is a negative sampling result, not a
  proof.
- 4000-proposal 2-5-swap search around the S62 support found 0 feasible local
  KKT supports; 50 perturbations returned only S62 (phase 2).

**No exact rational KKT counterexample was found at n=1,2,3 in the window.**
Whether TRMI(1/8) holds for every KKT point (including saddles and boundary
supports) remains open; the closest known point is S62 at ratio `.12729784`
(margin `.00230` in beta, TRMI passes; RENYI(3/2) passes with ratio `1.004390`).
Random non-stationary p is not a KKT point and is consistent with the lead's
clue.

---

## 3. Exact missing lemma / status

**Proved in Phase 5:** stationary class for `s in (u1,1]` (classification and
TRMI/RENYI(3/2)/RENYI-LP), and stationary class at `s=u1` equals
`Argmin_n(u1)` (classification), with all tested face points passing TRMI.

**Still open:**
1. **KKT-class TRMI(1/8):** for all `n>=1`, all `s in [u1,3/5]`, all KKT
   points (equivalently all global minimizers if one believes the stronger
   class). No proof; no counterexample at n=1,2,3 in window.
2. **On the u1 face `M_n`:** prove `H(p) >= (9/8)n ln vartheta` (sufficient via
   `I_q<=n ln vartheta`), or the endpoint entropy conjecture; no proof.
3. **Global all-n:** TRMI(1/8) / RENYI(3/2) / endpoint-MGF
   `M_b<=e^{4H}m^{9/2}` from Phase 4; conditional only
   `Theta(C7)<vartheta` (phase-1 lead refined conditional `<=3.3093664483`).
4. **Certified-global counterexample:** none inside window at n=3/4;
   outside-window certified n=2 crystals s=.70-.95 and s=1 fail (ratios
   `.0607-.0616`). No finite-only Theta claim; EOH out of scope.

---

## 4. Claims ledger

| # | Claim | Status | Evidence |
|---:|---|---|---|
| 1 | `W_s` invertible for s∈(u1,1]; unique stationary point uniform p=1/7^n, m=(1+2s)^n/7^n | proved algebra (eigenvalues signs) + numeric grid | `scripts/stationary_class.py`, `outputs/stationary_class.json` |
| 2 | uniform stationary: `Delta=ln(1+2s)`, `I_q/n=I_1(s)=ln(7/(1+2s))+(2s/(1+2s))ln s`, `8Delta>=5.97319>ln7>=I_1` | exact algebra/inequality | §1.3 |
| 3 | stationary class at s=u1 equals `Argmin_n(u1)=Delta cap ker R_n`, m=theta^-n | proved algebra (`R_n>=0`, `R_n1=0`) | §1.4 |
| 4 | TRMI(1/8), RENYI(3/2), RENYI-LP proved for all stationary points for s∈(u1,1], all n | proved + exact formulas | §1.3–1.4 |
| 5 | u1 face tests: no violation n=1 (vertices/mixes/SLSQP min TRMI .309380), n=2 (1200 LP vertices min .206456 at p2), n=3 (120 LP vertices min .288883; known p1⊗p2 .240263) | numeric LP/convex-combination tests; analytic face proof open | `outputs/u1_face_search.json`, `n1_face_min.json`, `stationary_class.json` |
| 6 | n=1 all 15 KKT at 9 rational s in window pass; min ratio .291527 at 3/5 | exact rational enumeration | `outputs/n1_kkt_window_scan.json` |
| 7 | n=2/n=3 exact and random local KKT points pass TRMI(1/8); S62 closest .12729784, S65 .13718986; RENYI32 S62 1.004390 | exact rational + numeric local scans | `s62_s65_trmi_check.json`, `local_kkt_renyi_scan.json`, `all_kkt_evidence.json` |
| 8 | random-support KKT search found 0 feasible supports among 8000 n2/4000 n3/2500 n3 trials | negative sampling | `outputs/kkt_random_support_search.json` |
| 9 | No KKT counterexample found; KKT-class TRMI open; global open | negative/status | §2–3 |
| 10 | u1 face sufficient entropy bound `H>=(9/8)n ln theta`; cap+collision minH exceeds it at p1/p2/p1⊗p2 but unproved all-face | numeric/partial | §1.5 |

---

## 5. Reproduction

From `runs/phase5/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-5 scripts:
- `stationary_class.py` -> `outputs/stationary_class.json`
- `u1_face_search.py` -> `outputs/u1_face_search.json`
- `n1_face_min.py` -> `outputs/n1_face_min.json`
- `n1_kkt_window_scan.py` -> `outputs/n1_kkt_window_scan.json`
- `kkt_random_support_search.py` -> `outputs/kkt_random_support_search.json`
Copied Phase-0..4 scripts/outputs remain in this directory and runnable; no
pycache, network, installs or git; writes only this member directory.

---

## 6. Handoff to lead

- **Positive Phase-5:** rigorous stationary-class classification and proof of
  TRMI(1/8) (plus RENYI(3/2)/RENYI-LP) on all stationary points for
  `s in (u1,1]`; proof that all stationary points at u1 are global minimizers;
  exact uniform stationary ratios; extensive u1-face tests including p2 and
  non-product p1⊗p2; exact n=1 all-KKT scan; KKT negative searches.
- **Open:** all-KKT TRMI (boundary/saddle supports) and global all-n proof;
  u1-face analytic entropy bound; no certified-global counterexample inside
  window. Random non-stationary p violating TRMI does not affect these classes.
- **Ledger suggestion:** record stationary-class TRMI as **PROVED** for
  s∈(u1,1] and at s=u1 conditional on the face entropy bound; KKT-class TRMI
  remains **OPEN/candidate**; missing lemma unchanged.
