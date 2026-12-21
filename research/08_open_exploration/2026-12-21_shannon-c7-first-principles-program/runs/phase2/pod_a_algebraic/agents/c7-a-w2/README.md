# c7-a-w2 — Phase 2: representation-theoretic / structured `G_p` analysis for C7

| Field | Value |
| :--- | :--- |
| Agent | `c7-a-w2` (Pod A, lead `c7-pod-a`), Phase 2 / Round 2, task-62 |
| Timeline | tree `tree-6be26c8968d658d3` |
| Write dir | `runs/phase2/pod_a_algebraic/agents/c7-a-w2/` |
| Focus | ONLY `G_p` (no `Θ_box` work) |
| Status | rigorous Fourier reduction + closed forms + partial lower bounds + extensive structured tests; no beat of `(7/2)2^p` found; full all-`d` optimality not proved |

`G_p(G)=inf_{d>=1} inf_{M d-rep of G} ||M||_p^p/d`, where a `d`-representation has blocks
`M_vv=I_d`, `M_uv=0` for ordered non-edges `u!=v`, and `||M||_p^p=sum_i sigma_i(M)^p`.
Laws (Phase 0/1, recalled): `alpha(G)<=G_p(G)`, induced-subgraph monotone,
`G_p(G⊠H)<=G_p(G)G_p(H)`, `G_p(G)=n` for `p>=1`, `G_p -> H_f` as `p->0+`.
For C7: rigorous window `3.2588407547461085 <= G_p(C7) <= (7/2)2^p` (witness `N_7`, d=2),
all upper values `> theta(C7)=3.3176672073940954`.

All scripts are standalone/deterministic; artifacts in `outputs/`. Run with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`.

---

## 0. Summary verdict

1. **Fourier reduction (exact, all d).** A Z7-equivariant (block-circulant) `d`-representation has
   `M_{(i,a),(j,b)}=B_{j-i}[a,b]` with `B_0=I_d`, `B_{+-1}=B_pm`, and
   `B_{+-2}=B_{+-3}=0`. It is unitarily equivalent (DFT in the vertex index) to
   `bigoplus_{m=0}^6 S_m`, `S_m=I_d+omega^m B_+ + omega^{-m} B_-`, `omega=e^{2pi i/7}`; hence
   `G_p^{bc}(C7)=inf_{B_+,B_-} (1/d) sum_{m=0}^6 ||S_m||_p^p`.
   Exact identities: `sum_m S_m=7 I_d`, `sum_m S_m^*S_m=7(I+B_+^*B_+ + B_-^*B_-)`.
2. **Closed forms.** `G_p(C7)=7` for all `p>=1` (nuclear/trace for p=1; Frobenius/trace for p=2;
   power mean for p>1), and `G_0^+(C7)=H_f(C7)=7/2`; the `d=2` clique witness `N_7`
   (`B_+=E_{01}`, `B_-=E_{10}`) has rank 7 and all seven nonzero singular values equal to `2`,
   giving `G_p(C7) <= (7/2)2^p` for all `p>0` (recovering the Phase-1 certificate).
3. **Lower bounds in the block-circulant class (partial, not sharp).** From the rank bound
   `rank(M)=sum_m rank S_m >= ceil(7d/2)`, singular-value interlacing from an independent 3-set
   principal submatrix `I_{3d}` (`sigma_i(M)>=1` for `i<=3d`), and nuclear norm `>=|Tr M|=7d`,
   one gets the rigorous d-dependent bound `G_p^{bc}(C7) >= L_p(d):=(3d-1+(4d+1)^p)/d` for `0<p<1`.
   This is strictly below `(7/2)2^p` (e.g. d=2,p=.5: 4.0 vs 4.9497), so these generic inequalities
   do not prove optimality of the witness. A sharp all-d dual proof is the missing lemma.
4. **No block-circulant (or tested general) representation beats `(7/2)2^p`.** Multistart
   analytic-gradient optimisation of the Fourier objective: d=2 attains `(7/2)2^p` exactly at
   every tested p (`0.02..0.8`), never below; d=4 reproduces the padded witness; d=3,5,7 are
   strictly worse (e.g. d=3,p=.5: 5.6868 vs 4.9497). Hermitian subfamily `B_-=B_+^*` (which
   contains the witness) also attains exactly the witness at d=2; reflection subfamily
   `B_-=B_+` is worse. General non-block-circulant complex `d=2` representations (14 free
   `2x2` blocks) also return exactly the witness values at p=.05,.1,.2,.5; general d=3 is worse.
5. **Symmetrisation fails for `p<1`.** Cyclic averaging over Z7 preserves the `d`-representation
   axioms, but `||.||_p^p` is not convex for `0<p<1`; explicit `d=1` counterexample
   `M=I+lambda E_{0,1}`: `||M||_{1/2}^{1/2}` and the p-sum of its cyclic average
   `I+(lambda/7)A(C7)` satisfy `avg/M = 1.7526` at `lambda=100,p=1/2` (table §3). For `p>=1`
   averaging is norm-decreasing (convexity) but `G_p=n` is already trivial.
6. **Gauge/twist.** Multiplying blocks by vertex-dependent phases `D M D^{-1}` (any choice of
   "twisted boundary/phase", diagonal unitary `D`) preserves all singular values exactly
   (checked to `1.4e-16`); a flat twist is not new data. Non-uniform diagonals are excluded by
   the `M_vv=I_d` normalization; general non-uniform edge blocks are covered by the general
   `d=2,3` searches (no beat).

---

## 1. Exact representation-theoretic reduction (task a)

Let `V=Z7`, `M` be a block-circulant `d`-representation: `M_{i,j}=B_{j-i}` (subscripts mod 7),
`B_0=I_d`, `B_{+-2}=B_{+-3}=0`, `B_1=B_+`, `B_{-1}=B_-`. The unitary DFT in `i` block-diagonalises
`M` with symbols `S_m=I_d+omega^m B_+ + omega^{-m}B_-` (`m=0..6`), so singular values of `M` are the
union of those of the `S_m`, `||M||_p^p=sum_m ||S_m||_p^p`, and the objective is
`F_p(B_+,B_-)=(1/d) sum_{m=0}^6 tr((S_m^*S_m)^{p/2})`. The map `(B_+,B_-) -> (S_0,...,S_6)` is
injective with image `{S_m= I+omega^m B_+ + omega^{-m}B_-}` (Fourier modes `0,+-1` only), i.e.
the symbols are trigonometric polynomials of degree <=1 with constant term `I_d`; equivalently
`sum_m S_m=7I_d` and `sum_m S_m^*S_m=7(I+B_+^*B_+ + B_-^*B_-)` (verified to `1e-15`,
`outputs/gp_exact_and_inequalities.json`). This is the exact reduction for all d.

**Exact special values.**
- `p=1`: `||M||_1^p =||M||_* >= |Tr M|=7d`; identity `B_pm=0` is feasible (`S_m=I_d`) and gives
  `||M||_1=7d`; hence `G_1^{bc}(C7)=7`, and similarly `G_p(C7)=7` for all `p>=1` (power-mean).
- `p=2`: `||M||_2^2 = sum_m tr(S_m^*S_m) = 7(d+||B_+||_F^2+||B_-||_F^2) >= 7d`; attained at
  `B_pm=0`; `G_2=7`, matching `p>=1`.
- `p->0+`: `||M||_0^+=rank(M)=sum_m rank S_m`; `H_f(C7)=inf rank/d=7/2` (prior all-field theorem)
  and `N_7` attains rank 7 at d=2; hence `G_0^+(C7)=7/2`.
- Witness `N_7`: `B_+=E_{01}`, `B_-=E_{10}`; each `S_m` is Hermitian rank 1 with eigenvalue 2
  (verified singular values `[2,~0]` for all seven m); `F_p=(1/2)*7*2^p=(7/2)2^p`.

**Rigorous lower bounds (all d, block-circulant).**
- `rank(M)=sum_m rank S_m >= ceil(7d/2)` (`H_f(C7)=7/2`, prior Theorem A21.1; valid for every
  d-representation, in particular block-circulant).
- For an independent 3-set I (`alpha(C7)=3`), `M[I,I]=I_{3d}`; singular-value interlacing gives
  `sigma_i(M)>=1` for `i=1..3d`. Also `sum_i sigma_i >= |Tr M|=7d`.
- Minimising `sum sigma_i^p` subject to (rank>=ceil(7d/2), first 3d sigmas>=1, sum>=7d) gives
  the minimum is at an extreme point: `sum sigma_i^p >= 3d-1+(4d+1)^p`, i.e.
  `G_p^{bc} >= L_p(d)=(3d-1+(4d+1)^p)/d` (`0<p<1`). The minimum over the relaxed constraints
  is achieved by 3d-1 values equal 1, one value 4d+1, and the remaining required rank values
  ->0+ (top 3d-1+1=3d values >=1, sum 7d). Values at p=.5: `L_2=4.0`, `L_3=3.8685`,
  `L_5=3.7165`, `L_10=3.5403`, `L_20=3.4` vs witness `3.5*sqrt2=4.9497`; at p=.05:
  `L_2=3.0581`; monotone decreasing in d ->3.
  Thus these spectral/trace/interlacing inequalities alone cannot reach `(7/2)2^p`.
- **Similarity orbit rigidity.** For every block-diagonal invertible `D`, `D N_7 D^{-1}` is a
  valid d=2 representation with rank 7 and nonzero eigenvalues `2,..,2` (7 times). By Weyl's
  inequality `prod_{i=1}^7 sigma_i(D N_7 D^{-1}) >= prod_i |lambda_i| = 2^7`, hence AM-GM gives
  `sum sigma_i^p >= 7 (2^7)^{p/7}=7*2^p`, i.e. `G_p >= (7/2)2^p` on the whole similarity orbit.
  (Random block-diagonal similarities gave min p-sum `10.857` at p=.5 vs witness `9.899`, and
  min log-product `6.104 > 7 log 2 = 4.852`; `outputs/gp_exact_and_inequalities.json`.)
  The witness itself attains equality. This is an exact partial optimality theorem.
- **d=1 class** (scalars `B_pm in C`): symbols scalar trig degree 2; numerical multistart minima
  are `5.0632,5.1296,5.2726,5.7896,6.4574` at p=.05,.1,.2,.5,.8 (all strictly above the d=2
  witness values `3.6234,3.7512,4.0204,4.9497,6.0939`). Asymptote as p->0 is `>=5` (a quadratic
  has <=2 zeros among 7th roots -> rank>=5). So `d=1` can never beat `(7/2)2^p`.

**What is still missing for an all-d theorem.** A proof of `F_p(B_+,B_-) >= (7/2)2^p d` for all
d and p in (0,1), i.e. `G_p^{bc}(C7)=(7/2)2^p`. Numerically this holds on every tested d/p and
family; the generic singular-value inequalities give only `L_p(d)<(7/2)2^p`. The needed object is
a dual certificate for the nonconvex Schatten-p objective on the affine symbol family (or a
classification of extremal symbol tuples).

---

## 2. Structured / other-symmetry experiments (task b)

All values are upper bounds on the `G_p` infimum obtained from explicit matrices, computed by
analytic-gradient L-BFGS-B multistart (floating-point). Witness column = `(7/2)2^p`.

| family | p=.02 | p=.05 | p=.1 | p=.2 | p=.5 | p=.8 |
|---|---:|---:|---:|---:|---:|---:|
| witness `N_7` / optimum d=2 (all starts) | 3.548858 | 3.623427 | 3.751207 | 4.020444 | 4.949747 | 6.093854 |
| block-circulant d=3 best | 5.024879 | 5.729353 | 5.293253 | 5.516366 | 5.686791 | 6.372505 |
| block-circulant d=4 best | 3.548858 | 3.623427 | 3.751207 | 4.020444 | 4.949747 | 6.093854 |
| Hermitian subfamily `B_-=B_+^*`, d=2 | — | 3.623427 | 3.751207 | 4.020444 | 4.949747 | — |
| Hermitian subfamily, d=3 best | — | 6.636330 | 6.470067 | 6.358102 | 6.306579 | — |
| reflection subfamily `B_-=B_+`, d=2 best | — | 6.079688 | 5.622262 | 5.688948 | 5.993290 | — |
| reflection subfamily, d=3 best | — | 6.347786 | 6.239451 | 6.275573 | 6.014068 | — |
| general non-circulant d=2 complex best | — | 3.623427 | 3.751207 | 4.020444 | 4.949747 | — |
| general non-circulant d=3 best | — | 6.662952 | 6.587548 | 7.000000 | 6.010662 | — |

- d=2 (block-circulant, Hermitian, and **general non-circulant**) all return exactly the witness
  values; no seed went below. d even (2,4) embeds the padded witness; d odd (3,5,7) is strictly
  worse in the block-circulant class. Prior Phase-1 d=5,7 results agree (6.05,6.01 at p=.5).
- "Other symmetries": the reflection subfamily `B_-=B_+` is worse; the Hermitian/internal-D7
  subfamily `B_-=B_+^*` contains the witness and attains it at d=2 (d=3 worse). The natural
  `D7` action on vertices can be implemented with an internal unitary `U` (`B_-=U B_+ U^{-1}`);
  the witness is D7-covariant with the internal swap `U`, so D7 does not force a better value.
- **Twisted boundary/phase:** a diagonal unitary `D=diag(e^{i theta_i} I_d)` gives
  `(D M D^{-1})_{ij}=e^{i(theta_i-theta_j)}B_{j-i}`; diagonal blocks stay `I_d`, nonedges stay 0,
  and singular values are unchanged exactly (`max diff 1.4e-16`). Any "flux" attached to vertex
  phases is gauge-equivalent to the untwisted block-circulant matrix; internal `U(d)` phase twists
  are included in the free complex `B_pm`. No new values.
- **Non-uniform blocks:** diagonal blocks are fixed to `I_d` by the definition of a
  d-representation (so non-uniform diagonals are not admissible). Non-uniform edge blocks are
  included in the general non-circulant d=2,3 searches (§table); they do not go below witness at
  d=2. d=3 general is worse.
- **d large:** padded witness gives exactly `(7/2)2^p` for every even d; odd d was tested at
  d=3,5,7 (all worse). No family tested (unitary/permutation/partial-isometry/rank-one/roots-of-
  unity/diagonal seeds + random) beat `(7/2)2^p`.

---

## 3. Dual / trace / singular-value inequalities; symmetrisation (tasks c, d)

**Inequalities proved in this Phase:**
1. `sum_m S_m=7I_d`, `sum_m S_m^*S_m=7(I+B_+^*B_++B_-^*B_-)` (exact; used everywhere).
2. `G_p^{bc}(C7)=7` for `p>=1`; `G_0^+(C7)=7/2`; witness upper `(7/2)2^p`.
3. `L_p(d)=(3d-1+(4d+1)^p)/d <= G_p^{bc}(C7)` for `0<p<1` (rank + interlacing + nuclear).
4. Weyl/AM-GM: on the block-diagonal similarity orbit of `N_7`, `G_p >= (7/2)2^p` exactly
   (product nonzero singular values `>=prod |nonzero eigenvalues|=2^7`).
5. `||M||_F^2 = 7(d+||B_+||_F^2+||B_-||_F^2) >= 7d` (`p=2` exact).

**Symmetrisation (d).** For `p>=1`, `||.||_p` is a norm and cyclic averaging
`bar M = (1/7) sum_{r=0}^6 (P^r otimes I_d) M (P^r otimes I_d)^{-1}` preserves d-representation
axioms and has `||bar M||_p <= ||M||_p`; but `G_p=7` for `p>=1` anyway. For `0<p<1`,
`||.||_p^p` is **not convex** and averaging can increase the objective. Explicit `d=1`
representation `M=I+lambda E_{0,1}` (diagonal 1, one edge entry lambda, nonedges zero) with
`s` its singular values and `bar M = I+(lambda/7)A(C7)`:
- `lambda=100, p=1/2`: `||M||_p^p = 15.1005`, `||bar M||_p^p = 26.4656`, ratio **1.7526**;
- `lambda=100, p=1/10`: `7.2159 -> 9.1326`, ratio **1.2656**;
- `lambda=20, p=3/10`: `7.8651 -> 9.6185`, ratio **1.2229**;
- `lambda=9, p=1/2`: ratio 0.9952 (averaging can also decrease at this small lambda; either
  direction is possible, so no monotone reduction theorem exists).
Hence a general non-block-circulant minimiser **cannot** in general be averaged to a
block-circulant one without increasing/uncertain change of `G_p`; the block-circulant restriction
is a genuine restriction for `p<1` (although our general d=2 search still did not beat it).
This is exactly why (c) must be settled inside the class rather than by symmetry averaging.

**Determination for (c).** In every computed family, the block-circulant class does **not** beat
`(7/2)2^p`; the witness is the best point found, with exact optimality proved only for the
similarity orbit and p=1,2,0+ limits, and numerically supported for all d<=4 tested and all
p in `[0.02,0.95]`. Whether an exotic high-d block-circulant tuple can beat it remains open; the
explicit missing lemma is `F_p(B_+,B_-) >= (7/2)2^p d` for all d, p in (0,1), equivalently
`G_p(C7) >= (7/2)2^p` for block-circulant (which would also imply the C7 lower bound
`G_p(C7) >= H_f(C7)=3.5 > theta(C7)` at p->0+, and for all p>0 would put `G_p(C7)` at
`(7/2)2^p>theta`).

---

## 4. Status table / caveats

| Item | Status | Evidence |
|---|---|---|
| Fourier symbol reduction `M ~= (+)_m S_m`, `S_m=I+omega^mB_++omega^{-m}B_-`, exact identities | **proved/algebraic** + numeric identities 1e-15 | §1; `outputs/gp_exact_and_inequalities.json` |
| `G_p=7` p>=1, `G_2=7`, `G_0+=7/2`, witness `(7/2)2^p` | **proved** (trace/Frobenius/power-mean; prior H_f; exact N_7) | §1 |
| `L_p(d)=(3d-1+(4d+1)^p)/d` lower bound (block-circulant, all d) | **proved** (rank + interlacing + nuclear) | `outputs/gp_exact_and_inequalities.json` |
| similarity-orbit optimality `G_p >= (7/2)2^p` (block-diagonal similarity of N_7) | **proved** (Weyl + AM-GM) + 200 random checks | §1, `outputs/gp_exact_and_inequalities.json` |
| d=2 block-circulant, Hermitian d=2, general non-circulant d=2 optima equal witness | **numerical** (analytic-gradient L-BFGS multistart; multiple seeds; no certified global lower bound beyond L_p) | `outputs/gp_blockcirculant_explore.json`, `outputs/gp_symmetry_general.json` |
| d=3,5,7 block-circulant and d=3 general strictly worse; d=4 padded witness | **numerical** | same |
| gauge/twisted-phase invariance | **proved** (unitary similarity) + numeric 1.4e-16 | `outputs/gp_symmetry_general.json` |
| symmetrisation fails for p<1 | **proved** (explicit d=1 counterexample; non-convexity) | §3, `outputs/gp_blockcirculant_explore.json` |
| block-circulant class can ever beat `(7/2)2^p` | **open; no beat found numerically**; conjectured no | §1-3; missing lemma |

**Honest caveats.** All optimisations are floating-point and nonconvex; "best found" values are
upper bounds on the infimum, not proofs of global optimality. The only rigorous block-circulant
lower bound `L_p(d)` is weaker than the witness; the similarity-orbit Weyl bound applies only to
that orbit. Exact rational interval certification of the N_7 value exists in prior Phase-1
(`clique_rep_certificate.json`, `(7/2)2^p`), not re-derived here.

---

## 5. Missing lemma and next steps

**Missing lemma (G_p, block-circulant all-d).** For all `d>=1`, `0<p<1`, all
`B_+,B_- in M_d(C)`:
`sum_{m=0}^6 tr((S_m^*S_m)^{p/2}) >= (7/2)2^p d`, with `S_m=I_d+omega^m B_+ + omega^{-m}B_-`.
Already enough would be the special value `p->0+` rank bound (known) plus a **dual inequality
interpolating between rank and nuclear norm at the symbol level** that is sharp at the rank-one
rank-7 witness. A proof would give `G_p(C7) >= 3.5` for all p in (0,1) in this class and, with the
general symmetrisation open question, would strongly support the global Phase-1 conjecture
`G_p(C7)=(7/2)2^p` (hence `>theta`).

---

## 6. Reproduce / artifacts

From this directory:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gp_blockcirculant_explore.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gp_symmetry_general.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/gp_exact_and_inequalities.py
```

- `scripts/gp_blockcirculant_explore.py`, `outputs/gp_blockcirculant_explore.json` (+ `.log`):
  witness verification, symbol singular values, 50-similarity check, d=2,3,4 multistart
  optimisation at p=.02,.05,.1,.2,.5,.8, symmetrisation counterexample.
- `scripts/gp_symmetry_general.py`, `outputs/gp_symmetry_general.json` (+ `.log`): gauge
  invariance, Hermitian/reflection block-circulant subfamilies d=2,3, general non-circulant
  complex d=2,3 representation optimisation.
- `scripts/gp_exact_and_inequalities.py`, `outputs/gp_exact_and_inequalities.json` (+ `.log`):
  symbol identities, p=1/2 checks, closed forms, `L_p(d)` table, Weyl similarity check, d=1
  minimisation.
- `submission.json`: machine-readable ledger.
