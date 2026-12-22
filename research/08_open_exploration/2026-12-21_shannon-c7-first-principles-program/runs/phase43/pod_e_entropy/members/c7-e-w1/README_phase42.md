# c7-e-w1 — Phase 42: full P4 face LP random-objective HiGHS vertices and R2/Rphi

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 42 (`task-194`) |
| Target | P4 full face LP `A=R^{⊗4}`, shape625×2401, nnz50625, b=θ^-4 1; verify rank/known feasibility; run many random-objective HiGHS vertices; evaluate n4 R2/Rphi; seek below n9/n3-H or ≤0 |
| Status | **P4 LP setup verified; 30/30 random-objective HiGHS solves succeeded with vertices support623–625.** Known p1^4/H⊗p1 feasible and R_J exact. Best sampled vertex (k22 sparse200): **R2=.906211034978, R_phi=1.119468084008**, R_J=.732580565275, R_full=.580119176638, H−L=1.246968415377. **Far above n9 `.006290758767/.429682791149` and n3 H `.081251211/.152490662`; no drop/≤0.** No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase41.md](README_phase41.md), [README_phase40.md](README_phase40.md).
Natural logs; `W1=tensor_W(u1,1)`; `R=W1[:5,:]`; `A=R^{⊗4}`; `b=θ^{-4}1`.

---

## 0. Outcome in one screen

1. **P4 face matrix verified** (`scripts/p4_lp_search.py`):
   - `R=W1[:5,:]` has rank5; `A=R^{⊗4}` shape **625×2401**, **nnz=50625**
     (each row81 nonzeros), sparse CSR small.
   - `b=θ^{-4}・1=.008254080867570459`; rank `5^4=625` by tensor
     independence; uniform point satisfies. Equivalent to
     `W1^{⊗4}p=θ^{-4}1`, `p≥0`; sum p=1 implied.
2. **Known crystals feasible & arbitrary-p evaluator validated:**
   - `p1^4` support625, sum1, `A p=b` residual `1.56e−17`; generic dense
     prefix DP gives R_J **`.8199996135999985`**, matching known
     `.8199996136`; R2 `1.055852104831`, Rphi `1.311827728785`,
     R_full `.8199996136`, Ea `.9364527225`, Cfull `.2537409019`,
     H−L `1.3135035889`.
   - `H⊗p1` support245, sum1, residual `6.94e−18`; R_J
     **`.2862511144886518`**, matching known `.2862511145`; R2
     `.34521423729631`, Rphi `.48044759514999`, R_full
     `.28625111448865`, Ea `.9983611437`, Cfull `.4172170625`,
     H−L `.6224105326`.
   - Thus the arbitrary-P4 evaluator (`eval_p`, dense prefix DP with
     `K=(p_yW_xy)/m`, weights `p_x·den`, C=num/den², E[−lnC], EH, Ephi,
     Ea, Cfull) is validated.
3. **30 random-objective HiGHS LP solves: all 30 success** (optimal
   vertices), total solve wall `71.82 s`, evaluator wall `26.80 s`, full
   script `100.51 s`.
   - Objectives: 20 Gaussian dense,5 sparse200,5 sparse20±1.
   - Vertex supports: **623 (1),624 (2),625 (27)**; sum1; `A p=b` residual
     max `3.4e−15`; minp0; basic support≤625 satisfied.
   - Sample vertex times: solves mostly1.2–2.9 s (sparse20pm up to6.9s),
     R2/Rphi eval `.55–1.88 s`.
4. **Vertex R2/Rphi ranges and best:**
   - Gaussian: R2 `.960603–1.020791`, Rphi `1.164910–1.213623`.
   - Sparse200: R2 `.906211–.934993`, Rphi `1.119468–1.145279`.
   - Sparse20±1: R2 `.919374–.962410`, Rphi `1.128958–1.171727`.
   - **Best (k22 sparse200, support625):**
     ```
     R2     = .9062110349778972
     R_phi  = 1.119468084007547
     R_J    = .7325805652749114
     R_full = .5801191766383865
     H-L    = 1.2469684153769416
     E[a]   = 1.4430861005570346
     target = .8497794415124765
     C_full = .23933318505469012
     ```
     This is also min R_J among sampled vertices.
   - Best R_phi is same k22; no other better.
5. **Positivity/seeking:** all vertices R2>0.9,Rphi>1.1, R_J>0.7,R_full>0.5,
   H−L>1.2. No vertex below n9 minima `.006290758767/.429682791149`, no
   vertex below n3 H `.081251211/.152490662`, and no R2/Rphi≤0. In fact
   P4 random vertices are far higher than the tight n9/n3 points.
6. **No P5 sampling in this w1 deliverable** (task w2); no proof; no
   unconditional Theta claim; EOH out of scope.

---

## 1. Formulation / evaluator

```
W1 = I + u1 A_C7 (7x7), rank5; R=W1[:5,:] (5x7, rank5)
A = R⊗R⊗R⊗R (625x2401); nnz=625*3^4=50,625; b=θ^-4 ones
LP: min c^T p  s.t. A p=b, p>=0
```
For any face p: `K_x(y)=p_yW_xy/m`, `m=p^TWp=θ^-4`, row sums1.
Dense `Kt=K.reshape(2401,7,7,7,7)`; at level i prefix counts=suffix sums;
`den=Σcounts`, `num=Σcounts²`, `C=num/den²`, `weights=p_x·den`;
`EC=Σp_x·den·C`, `EL=Σweights·(−lnC)`, `EH=Σweights·H(q)`,
`EP=Σweights·φ(C)`; `target=(p·(W*Acounts)p/m)ln(1/u)`,
`Cfull=Σ_x p_x Σ_y K_xy²`, `R2=ΣEL−target`, `Rphi=ΣEP−target`,
`RJ=Σ−lnEC−target`, `Rfull=−lnCfull−target`, `H−L=ΣEH−target`.
Evaluator validated on p1^4/H⊗p1 against known R_J exactly and feasibility.

---

## 2. Coverage / artifacts

Artifacts: `outputs/p4_lp_search.json` (A facts, known crystals, all30
vertex records: objective, solve/eval times, support, residual, full metrics),
`scripts/p4_lp_search.py`. Uses `phi_collision.py`, `entropy_lib.py`.
No pycache/network/installs/git; writes only this member directory.

**Not done:** P5 LP (w2), targeted objectives beyond sparse/Gaussian
(w4), theory (w3), independent audit (w5). Sampling non-exhaustive; no claim
global min of R2/Rphi over P4 or all faces. No proof; no unconditional Theta
claim.

---

## 3. Handoff to lead

- P4 matrix verified `A=R^{⊗4}` shape625×2401,nnz50625,b=θ^-4; R rank5.
- Known p1^4 R_J `.8199996136`, H⊗p1 R_J `.2862511145` exact; evaluator valid.
- 30/30 HiGHS random objectives success; supports623–625; solve total71.82s,
  eval26.80s. All vertices R2 `.906211–1.020791`, Rphi `1.119468–1.213623`.
- Best k22 sparse200 support625: R2 `.906211034978`, Rphi `1.119468084008`,
  R_J `.732580565275`, R_full `.580119176638`, H−L `1.246968415377`.
- No drop below n9 `.006290758767/.429682791149` or n3 H
  `.081251211/.152490662`; no ≤0. No P5 in w1; no proof; no unconditional
  Theta claim.
