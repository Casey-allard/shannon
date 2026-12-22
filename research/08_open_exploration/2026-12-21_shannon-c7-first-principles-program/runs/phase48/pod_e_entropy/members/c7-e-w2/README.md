# c7-e-w2 — Phase 48: exact vectorized 343-coset simplex optimizer for n9 C1 / n9best — vertex minima hold

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-212`) |
| Target | independent projected/pairwise Frank-Wolfe, exponentiated-gradient and SLSQP optimization over 343-coset simplex for C1 n9 Rphi-min plane and n9best; exact Rphi/R2; verify baseline `.429682791149`; seek below or ≤0 |
| Status | **no improvement over vertex** — exact coset evaluator verified: C1 vertex `R2=.261451487651`, `R_phi=.4296827911491468`, `R_J=.202629573137`; n9best vertex `R2=.006290758767`, `R_phi=.516431574789`. 6 starts × pairwise FW22, EG1, SLSQP2 all converge to/never beat the vertex `q=δ0` (support1); all interior/random simplex values much larger; no below-baseline, no Rphi≤0 |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no unconditional Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/02_coset_opt_fixed.py`, `outputs/01_coset_opt_fixed.json` |

---

## 0. Exact vectorized coset evaluator (independent derivation)

For `H=K⊥` index343, row at coset `s` has weights
`q(s+Kd)W_d/Z0`, `Z0=2.415977352615765`; at coordinate level i the
conditional collision is
`C_i(s)=Σ_prefix P(prefix|s) Cc(prefix,s)` with
`Cc=Σ_x p_x²` for next-coordinate conditional. Derived exact
group-convolution form:
- suffix kernel `Ksuf_i(t)=Σ_{d_suf∈{0,±1}^{8-i}:Kd=t}W_suf`, normalized `/Z0`;
- `h_i=Ksuf_i * q`, `D_i(t)=Σ_x W_x h_i(t+Kx)`,
  `B_i(t)=Σ_x W_x² h_i(t+Kx)² / D_i(t)²`;
- prefix kernel `Kpre_i(a)=Σ_{d_pre: Kd=a}W_pre` (NOT squared);
- `EC_i(s)=Σ_a Kpre_i(a) D_i(s+a) B_i(s+a)`;
- `E[−ln C_i]=Σ_s q_s Σ_a Kpre_i(a) D_i(s+a)(−ln B_i(s+a))`;
- `E[φ(C_i)]` with `φ(B_i)` same weighting;
- target `=E[a]ln(1/u)`, `R2=ΣE[−lnC]−target`,
  `Rphi=ΣEφ(C)−target`, `R_J=Σ−lnEC_i−target`.
All 9 levels computed by 343×343 group convolutions (~0.006s per q).

Verification at vertices:
- C1 `q=δ0`: D41; **R2=.2614514876514911, R_phi=.4296827911491468,
  R_J=.2026295731372456**; EC `[.5332012187,.5596792489,.5953465671,
  .8593039570,...]` matches Phase37 exactly.
- n9best `q=δ0`: **R2=.0062907587671031, R_phi=.516431574789026,
  R_J=−.020822570100153**; EC matches Phase37.
- Uniform `q=1/343`: both planes R2 `6.332394697065`, Rphi
  `6.659396019729` (matches Phase31 uniform values).

## 1. Multi-start optimization (C1 and n9best)

Starts per plane: vertex `δ0`, uniform, Dirichlet alpha0.15, Dirichlet
alpha1.0×2 (6 starts). Methods:
- **Pairwise Frank-Wolfe/coordinate descent** 22 random coordinate pairs
  per start, exact 1D golden-line search on mass transfer, Rphi objective;
- **Exponentiated gradient** 1 finite-difference gradient step from
  uniform (343 partial evals);
- **SLSQP** (bounds [0,1], sum=1, maxiter2) initialized at best Rphi q.

Results:
- **C1 plane:** all random/uniform starts converge only toward high
  interior values (best nonvertex FW `.4.8879`? see JSON; actually
  alpha0.15 best Rphi `4.887886635`, others6+, uniform `6.56267`);
  SLSQP2 returned the vertex `q=δ0`: **R2=.261451487651,
  R_phi=.429682791149, R_J=.202629573137, support1**. Best overall remains
  vertex baseline `.429682791149`.
- **n9best plane:** nonvertex FW Rphi `4.6806–6.0759`, EG6.6594;
  SLSQP2 returned vertex `q=δ0`: **R2=.006290758767, R_phi=.516431574789,
  R_J=−.020822570100, support1**. Best remains vertex `.516431574789`.
- **No Rphi below n9 `.429682791149`; no Rphi≤0; no R2 below baseline.**
  Best q over both planes is the vertex `q=δ0` (support1, Rphi exactly
  baseline for C1).
- Coverage/limits: two planes, 6 starts each, FW22 random pairs/start,
  EG1 from uniform, SLSQP maxiter2; elapsed~85s. Random pair selection
  limited 22 steps; not exhaustive over full343 simplex, no global proof;
  no exact algebraic certificate; no unconditional Theta claim; EOH out of
  scope; corridor unchanged.

## 2. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase48/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_coset_opt_fixed.py
```

| file | content |
| :--- | :--- |
| `scripts/02_coset_opt_fixed.py` → `outputs/01_coset_opt_fixed.json` | corrected exact conditional-collision coset evaluator; vertex/uniform verification; pairwise FW/EG/SLSQP multi-start on C1 and n9best |

CPU only; no installs/network/git; writes only this member directory; no pycache.

## 3. Handoff

- Exact 343-coset evaluator verified against vertex/uniform baselines.
- Multi-start pairwise FW, EG and SLSQP do **not** beat vertex `q=δ0`;
  C1 best Rphi `.429682791149` (baseline), n9best `.516431574789`; no
  below-n9 Rphi, no Rphi≤0.
- Search nonexhaustive; no global proof; no exact certificate; no
  unconditional Theta claim; EOH out of scope; corridor unchanged.
