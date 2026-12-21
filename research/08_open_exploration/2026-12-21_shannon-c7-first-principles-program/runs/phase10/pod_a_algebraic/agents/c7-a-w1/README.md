# c7-a-w1 — Phase 10: u1 face of the entropy-gap / weak-TRMI problem

**Agent:** `c7-pod-a/c7-a-w1` (Pod A direct worker). **Tree/task:** tree-6be26c8968d658d3, Phase-10 task-98.
**Write scope:** this directory only.

## 0. Summary

No proof of the u1-face bounds and no counterexample were obtained.
Investigated u1 face
```
P_n = { p in Delta_{7^n} : p_hat(k)=0 for all k in B^n\{0} },
B={0,+-1,+-2},  at s=u1=1/(2cos(pi/7)),
```
where `m_n(u1)=theta^{-n}` and `L_n=n ln theta`.  Targets:
`||p||^2 <= 7^{-2n/3} <=> H2>=(2/3)n ln7` and
`H >= (17/16)L_n = (17/16)n ln theta`.

Results:

1. **Box-line/subgroup enumeration.** In F7^2 all 8 projective lines
   (6 nonzero vectors each) meet `B^2\{0}`; hence no uniform-line subgroup
   (size 7) lies in P_2.  In F7^3, 57 projective lines: **8 avoid
   `B^3\{0}`** (e.g. span(1,2,3)).  Their orthogonal hyperplanes `H` have
   size 49 and uniform distributions on `H` lie in P_3 with
   `||p||^2=1/49=7^{-2}` and `H=ln49=2ln7`, **attaining the floor with
   equality** at n=3.  This is consistent with the conjecture (no violation).
2. **Tensor Delsarte LP for the L2 bound** (`03_delsarte_lp_nd.py`):
   n=1 bound `||p||^2<=0.30142=theta^{-1}`; n=2 `S_min=4.451747`, bound
   `0.090852` (H2>=2.39852) vs floor `0.074680` (H2 floor2.59455);
   n=3 `S_min=9.392813`, bound `0.027384` (H2>=3.59779) vs floor `0.020408`
   (H2 floor3.89182).  Linear/tensor LP is insufficient (as expected from
   prior caps); no proof.
3. **n=2 nonlinear vertex analysis** (`04_n2_face_opt.py`): verified exact
   (to 1e-15) known p2: support21, `norm^2=0.06317316`, `H=2.84653426`;
   satisfies norm floor (<=0.0746797), H floor (>=2.5945469) and
   `H >= (17/16)L_2=2.5484315`.  Frank-Wolfe ascent for convex `||p||^2`
   and SLSQP multistart (120 LP-vertex samples + 6 SLSQP seeds) found best
   `norm^2=0.06317316` at p2, min H=2.846534 at p2; no violation.
4. **Sparse reweighted-L1 vertex search** (`05_sparse_reweighted_l1.py`,
   partial at close-out): n=2 converged to support24, `norm^2=0.05463205`,
   `H=3.008276`; n=3 iterations observed support125, `norm^2=0.01220214`,
   `H=4.564556` (uniform-like; floor norm0.020408, H floor3.89182).  No
   violation in observed iterates.

No certified proof of either u1-face bound was found.  No counterexample was
found.  Missing lemma is the weight-sensitive algebraic/Fourier inequality
`||p||^2 <= 7^{-2n/3}` for all p in P_n (or directly the entropy gap).

## 1. Definitions inherited

`W_s=I+sA(C7)`, `s in [u1,3/5]`, `u1=0.5549581320873712`,
`theta=7/(1+2u1)=3.3176672073940954`, natural logs.
`m_n(s)=min_{p in Delta_{7^n}} p^T W_s^{tensor n} p`, `L_n=-ln m_n(s)`,
`H=-sum p ln p`, `q_xy=p_xp_y(W^{tensor n})_{xy}/m_n`, `Lambda_n=E_q[a]/n`,
`a=#adjacent coordinates`, `H2=-ln||p||^2=L_n+ln(1/q_x)`,
`q_x=||p||^2/m_n`.  At `s=u1`, `W` has zero modes `k=+-3`; the global
minimizer face is `P_n=ker(R_n) cap Delta` with Fourier support in
`{0} union {modes with some coordinate +-3}` and affine dimension
`7^n-5^n`; `m_n(u1)=theta^{-n}`, `L_n=n ln theta`.

## 2. (a) Box-line / subgroup check (`02_lp_norm_certificate.py`, `01_box_line_check.py`)

- B = {0,1,2,5,6} = {0,±1,±2} mod 7.
- F7^2: 8 projective lines (each 6 nonzero points); **none** avoids
  B^2\{0}.  Thus every line subgroup of Z7^2 has some nonzero character
  frequency in B^2, so a uniform line (support7, which would have
  `norm^2=1/7 > 7^{-4/3}`) is **not** in P_2.  This removes the most
  dangerous subgroup counterexample.
- F7^3: 57 projective lines, **8 avoid B^3\{0}**:
  (1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),... .  For each such line L, the
  orthogonal hyperplane H=L^perp has |H|=49 and uniform p on H has Fourier
  support L (plus0), hence p in P_3.  `norm^2=1/49=7^{-2}` and
  `H=ln49=2ln7` are **exactly** the conjectured floors at n=3.  Thus the
  floor is attained (not violated) at n=3; these are the eight quotient lines
  of Phase 2/3.

## 3. Delsarte LP for collision bound

For p in P_n and a kernel `g:Z7^n→R` with Fourier support in B^n,
`p^T M_g p = hat g(0)/7^n` is constant (only frequency0 survives).  If
`g(0)=1` and `g(x)>=0` for x!=0, then
`hat g(0)/7^n = p^T M p >= ||p||^2`, giving a linear upper bound on
`||p||^2`:
```
||p||^2 <= (1 + sum_{x!=0} g(x))/7^n.
```
Solving the LP over g≥0 off-diagonal, g(0)=1, Fourier support in B^n:

| n | S_min=hat g(0) | bound ||p||^2 | H2 bound | floor ||p||^2 | floor H2 |
|---:|---:|---:|---:|---:|---:|
| 1 | 2.109916264 | 0.3014166 | 1.1989 | 0.367879? (not used) | 1.2973 |
| 2 | 4.451746642 | 0.0908520 | 2.398524 | 0.0746797 | 2.594547 |
| 3 | 9.392812644 | 0.0273843 | 3.597786 | 0.0204082 | 3.891820 |

The n=1 bound is exactly the known linear cap `theta^{-1}`; tensorization
does not reach the `(2/3)n ln7` floor.  These are **linear relaxations** and
are recorded only as insufficient evidence; they do not prove the target.

## 4. n=2 face: nonlinear vertex and optimization

Constraint rank for P_2 is 24 (Fourier zeros on `B^2\{0}`), affine dimension
25 before sum; with sum1 dimension24.  Known nonlinear vertex p2
(support21, from Phase-0 n2 minimizers at s=u1) verified:

- support 21; `sum p=1`; Fourier residual on B^2\{0} `1.5e-15`;
- `||p||^2 = 0.06317315631 <= 7^{-4/3}=0.07467970837`;
- `H(p)=2.84653426314 >= 2*(2/3)ln7=2.59454686541`;
- `H(p) >= 2*(17/16)ln theta = 2.54843151111`.

Frank-Wolfe-like linear-oracle ascent for convex `||p||^2` over the
polytope (120 random LP-vertex starts, 8 iterations each) plus 6 SLSQP
multistarts: best `||p||^2=0.06317315631` at p2; min H=2.84653426314 at p2.
No vertex with higher `||p||^2` or lower H was found.

## 5. Sparse reweighted-L1 vertex search (partial)

Iteratively solving
`min sum_x w_x p_x`, `p>=0`, `sum p=1`, Fourier zeros on B^n\{0}, with
`w_x=(p_x+eps p_max)^{-1}`:

- n=2 (40 iterations): final support 24, `||p||^2=0.05463205`,
  `H=3.008276`; passes both floors/target.
- n=3 (iterations 0..8 observed, static): support 125, `||p||^2=0.01220214`,
  `H=4.564556`; passes floors (`floor norm2=0.0204082`, floor H=3.891820).
  Run was stopped at Phase-10 close-out; recorded in
  `outputs/05_sparse_reweighted_l1_summary.json`.

No violation observed.

## 6. Missing lemma / blockers

**Missing lemma (u1 face).** For every n≥1 and every probability p on Z7^n
with Fourier transform vanishing on `B^n\{0}`, prove
```
||p||^2 <= 7^{-2n/3}     (equivalently H2 >= (2/3) n ln 7),
```
which implies `H >= H2 >= (2/3)n ln7 > (17/16)n ln theta` and closes the
entropy-gap target at s=u1.  All known/nonlinear vertices and searched
constructions satisfy it (equality at n=3 hyperplane subgroup); linear/tensor
Delsarte LPs are insufficient.

Alternative missing lemma: any explicit p in P_n with
`||p||^2 > 7^{-2n/3}` (or `H < (17/16)n ln theta`); none found.
The global entropy-gap TRMI for s>u1 and all n remains open; no
unconditional Θ(C7) bound is claimed.

## 7. Artifacts

Scripts (in `scripts/`):
- `01_box_line_check.py` — projective-line avoidance of B^n for n=2,3.
- `02_lp_norm_certificate.py` — 1-D Delsarte LP (n=1).
- `03_delsarte_lp_nd.py` — tensor Delsarte LP n=2,3.
- `04_n2_face_opt.py` — n=2 P2 constraint verification, p2 stats, Frank-Wolfe
  norm/entropy vertex search, SLSQP.
- `05_sparse_reweighted_l1.py` — sparse face vertex search (n=2, partial n=3).

Outputs: `outputs/01_box_line_check.py` log is stdout (not saved separately);
`outputs/02_lp_norm_certificate.py` stdout; `outputs/03_delsarte_lp_nd.json/.log`;
`outputs/04_n2_face_opt.json/.log`;
`outputs/05_sparse_reweighted_l1.log` and
`outputs/05_sparse_reweighted_l1_summary.json`.  (Scripts 01/02 were run
interactively and their outputs are quoted in this README; rerun commands
below.)

Reproduce with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
No finite/numerical value is promoted to an unconditional Θ(C7) bound.
