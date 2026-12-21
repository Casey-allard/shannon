# w06 — Explicit 2×2 clique localizers at degree 4 (Pod 4 Upper, seat 6)

Status: **exact reduction, orbit/block counts, and validity/redundancy audit
completed; CLARABEL m=10/m=11 decision NOT obtained before the Round-1
wrap-up.** `alpha*(C7⊠²)` remains `∈ {10,11}` from this seat's work. No
certificate, no primal/dual vector, no exclusion of m=11.

Tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod4`, shared `task-25`.

## Files

- [`clique_localizers.py`](clique_localizers.py) — self-contained CPU script:
  D4(Q0) bases, orbit enumeration, degree-3 old-moment + new degree-4 moment
  parametrization, reduced `K_0(Q0)` block construction, full-vs-reduced
  validation, CVXPY assembly and a direct sparse Clarabel assembly
  (`assemble_direct_model`, `solve_direct_clarabel`).
- [`notes/DEFINITIONS.md`](notes/DEFINITIONS.md) — exact definitions sent to
  independent verifier `lq-p4u-w03`; includes the counterexample to
  `Σ_i B_i(Q) ⪯ H`.
- [`outputs/clique.json`](outputs/clique.json) — exact constraints, counts,
  block sizes, parameter layouts, validation values, honest solver status.
- [`outputs/attempt_m3_cvxpy_clarabel.log`](outputs/attempt_m3_cvxpy_clarabel.log)
  — captured stage log of the only CLARABEL attempt (m=3, CVXPY path; killed
  after ~6 min with no solver status).
- [`submission.json`](submission.json) — campaign template.

## 1. Definitions and corrections

Normalized trace `τ(X)=Tr(X)/d`, `τ(1)=1`, `τ(H)=1/d≤1`. Sites `a=(i,u)`,
`u∈Z7²`; `A_i^u⪰0`, `Σ_u A_i^u=H`, `A_i^u A_j^v=0` for `i≠j`, `u≈v`.

`Q0={(0,0),(0,1),(1,0),(1,1)}`; per the lead note
`B_i(Q) := A_i(Q) = Σ_{u∈Q} A_i^u`, complement `H-B_i(Q)`, and
`V_Q=Σ_i B_i(Q)`, `R_Q=H-V_Q`.

Two corrections (accepted by lead) are recorded in `notes/DEFINITIONS.md`:

1. **`τ(HX)=τ(X)` is false** under `τ=Tr/d`, `τ(1)=1` (`τ(H)=1/d`). Hence
   `τ(w† H B_i(Q) w')` for two site words `w,w'` is a *genuinely new*
   homogeneous degree-4 moment `T[b,c]=τ(A_b H B_0(Q0) A_c)` (four site
   factors; tracial/zero-product relations preserve degree). The
   `(H-B)^2` localizer therefore contains new degree-4 moments beyond those
   of `B^2`.
2. **`Σ_i B_i(Q) ⪯ H` (i.e. `R_Q ⪰ 0`) is false** for non-uniform `H`.
   Explicit full protocol on C7⊠C7 (m=2): `H=[[1,1/2],[1/2,1]]`; message 1
   effects at `(0,0)`: `diag(3/4,0)` and `(3,3)`: `H-diag(3/4,0)`; message 2
   at `(0,1)`: `diag(0,3/4)` and `(3,5)`: `H-diag(0,3/4)`. All PSD, each
   message sums to H, the only confusable cross-message pair `((0,0),(0,1))`
   has zero product; yet `V_Q0=diag(3/4,3/4)`, `H-V_Q0` has eigenvalue `-1/4`.
   Only `Tr V_Q ≤ Tr H` survives. `L_{R_Q}` is **not** imposed.
   `R_Q^2=(H-V_Q)^2⪰0` *is* valid (square of a Hermitian operator).

## 2. Degree-4 clique localizers and exact new constraints

Word space `W=span{1}∪{A_{j,x}}: dim W=1+49m` (540 at m=11).
`L_P[w,w']=τ(w†Pw')`, Hermitian PSD Gram matrix.

Requested/new localizers for representative `(message 0, clique Q0)`:

```
L_{B_0(Q0)^2}[w,w']        = τ(w† B_0(Q0)^2 w')
L_{(H-B_0(Q0))^2}[w,w']    = τ(w† (H-B_0(Q0))^2 w')
L_{H^2}[w,w']              = τ(w† H^2 w')
K_0(Q0) = [[L_{H^2}, L_{H B_0(Q0)}],
           [L_{B_0(Q0) H}, L_{B_0(Q0)^2}]] ⪰ 0.
```

`K_0(Q0)⪰0` is equivalent to `L_{(cH+dB_0(Q0))^2}⪰0` for all real `c,d`
(the complete cone of squares of linear combinations); the two requested
localizers and `L_{H^2}` are principal/compressed blocks:
`L_{B^2}` bottom-right, `L_{(H-B)^2}=[I,-I]K_0[I;-I]`.

New degree-4 moment functionals (`b=(j,x)`, `c=(k,y)`):

```
X[b,c] = τ(A_b H^2 A_c)
T[b,c] = τ(A_b H B_0(Q0) A_c)
E[b,c] = τ(A_b B_0(Q0)^2 A_c)
```
with `τ(A_b B_0(Q0) H A_c)=conj(T[c,b])`, `E[b,c]=conj(E[c,b])`,
`X[b,c]=conj(X[c,b])` and `X` real.

Also valid and derived (not assembled before wrap-up): `L_{(H-V_Q)^2}`,
`L_{V_Q^2}=Σ_i L_{B_i(Q)^2}` since `B_i(Q)B_j(Q)=0` (`i≠j`), the Gram block
of `{Hw,V_Qw}`; degree-4 zero-product matrices
`τ(w†B_i(Q)B_j(Q)w')=0` (`i≠j`) and the general degree-4 sum-rule identities
from `Σ_u A_i^u=H`.

### Redundancy / novelty audit

- **Degree 3:** `L_{B_i(Q)}=Σ_{u∈Q}L_{A_i^u}` and
  `L_{H-B_i(Q)}=Σ_{u∉Q}L_{A_i^u}` are sums of PSD site localizers;
  `B_i(Q)B_j(Q)=Σ_{u,v∈Q}A_i^uA_j^v=0` is a sum of imposed site zero
  products. Structurally redundant (re-confirmed).
- **Degree 4 vs degree-3 site system:** genuinely new; cross-site terms
  `τ(A_a A_i^u A_i^v A_b)` with `u≠v∈Q` and the H–B cross moments `T[b,c]`
  and `X[b,c]` are absent from the degree-3 system. `L_{B^2}` is not a sum of
  site-diagonal `L_{(A_i^u)^2}` localizers. (Whether the full cone of all
  site squared/complement degree-4 localizers implies the clique ones was
  not numerically decided before wrap-up; only the algebraic non-sum-of-
  diagonal statement and the `M_2` compression below are claimed.)
- **Full degree-4 NPA:** every `L_P` (`P⪰0` degree-2) is a compression of the
  full degree-4 moment matrix `M_2` (words degree≤2): `L_{A(U)^2}` is the
  principal submatrix of `M_2` on the span `{A_i(Q)w}`. Hence the full
  degree-4 moment matrix implies all clique localizers; the clique-only lift
  is the minimal lift and cannot outperform full degree-4 NPA.
- **Zero-product degree-4 consequences** are sums of individual site zero
  products (`A_i^uA_j^v=0` because all pairs of vertices of a 2×2 clique are
  confusable), hence valid but redundant with site zero-product relations.
- **Random moment tests:** full-vs-reduced `K_0(Q0)` spectrum validation at
  m=3 was run on random full-parameter points: union dimension 296 =
  `2(1+3·49)`, worst spectrum error `7.73e-12`, Hermiticity error 0.0
  (an earlier run gave `2.50e-12`). A random-point separation test of
  site vs clique constraints was not completed.

## 3. Symmetry-reduced counts (exact, m=10 and m=11)

Group `G=S_m×Aut(C7²)`; `Aut=(D14×D14)⋊S2`, order 392. Representative
`(msg 0, Q0)`; stabilizer `H0=S_{m-1}×D4(Q0)` with `D4(Q0)` order 8.
D4(Q0) multiplicities on 49 vertices: `(A1,A2,B1,B2,E)=(10,3,6,6,12)`.

- Plain blocks (`L_{B^2}`, `L_{(H-B)^2}`, `L_{H^2}`, one copy per irrep):
  `[21,10,6,3,12,6,12,6,24,12]`, sum 112.
- Doubled `K_0(Q0)` blocks: `[42,20,12,6,24,12,24,12,48,24]`, sum 224.
- Copies: triv `(1,1,1,1,2)`, std `(m-2,m-2,m-2,m-2,2(m-2))`.
  Weighted full `K` dimension: m=10 `982`; m=11 `1080`.
- Orbit/parameter counts (m-independent for m≥3; old slots included):
  `X`: 20 real orbits; `E`: 1625 H0-orbits, 1463 active (162 zero), 1463 real
  parameters; `T`: 1625 H0-orbits, 1541 active (84 zero), 1541 complex orbits
  = 3082 real parameters; old degree-3 slots = 392.
  **New real parameters 4565; total SDP variables 4957** at both m=10 and
  m=11. Offsets: old 0, X 392, E 412, T 1875.
- Zero orbits built into parametrization: `T[b,c]=0` when `msg(c)≠0` and
  `vertex(c)∈Q0`; `E[b,c]=0` when `msg(b)≠0 & vertex(b)∈Q0` or
  `msg(c)≠0 & vertex(c)∈Q0`.

## 4. SDP formulation and CLARABEL status (honest)

Minimal lift assembled in `assemble_clique_sdp` / `assemble_direct_model`:
old exact degree-3 NPA-2 system (392 vars: M2 blocks 50,49; ten site
localizers; sum identities 50 rows rank 24; scalar constraints) **plus** the
ten doubled Hermitian blocks of `K_0(Q0)` and new degree-4 variables, with
Hermiticity and zero-product orbits enforced by the parametrization. No
full degree-4 `M_2`, no site degree-4 blocks. A sparse direct Clarabel
assembly (`assemble_direct_model`, svec upper-triangle with √2 scaling,
modes `K` / `separate` / `B2only`, `solve_direct_clarabel`) is implemented.

**What actually ran:** the CVXPY route at m=3 reached `prob.solve(CLARABEL)`
and was killed after ~6 min 26 s with **no status, no primal/dual, no
residuals** (`outputs/attempt_m3_cvxpy_clarabel.log`). No m=10 or m=11
CLARABEL solve was completed before the root Round-1 wrap-up; the direct
sparse Clarabel path was written but not executed. Therefore:

- m=10 control: **not solved** (expected feasible classically).
- m=11: **not solved; undecided**; no exclusion, no dual certificate, no
  primal witness.
- No SCS-only claim is made; no faked status is recorded.

Reproduce (long, not run to completion in Round 1):

```bash
cd runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w06
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
clique_localizers.py --m 3 --stage validate
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
clique_localizers.py --m 11 --stage solve --out outputs/clique.json
```

`--stage validate` is the fast exact reduction check (~25 s under load);
`--stage solve` uses the CVXPY/CLARABEL path, which was slow at m=3 under
campaign load; `assemble_direct_model` + `solve_direct_clarabel` are provided
for a sparse direct run.
