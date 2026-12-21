# c7-a-w1 — Phase 4: Haemers / fractional Haemers for Q_H

**Agent:** `c7-pod-a/c7-a-w1` (Pod A direct worker). **Tree/task:** tree-6be26c8968d658d3, Phase-4 task-67.
**Write scope:** this directory only.

## Verdict

No certified upper bound below `theta(Q_H)=5.216754752740535` was found.
Best exact minrank certificate is **rank 7 over every tested field and Q/R/C**
via an exact clique partition of Q_H into seven 7-cliques; no explicit
fractional `d`-representation with `rank/d < theta(Q_H)` was found.
The exact minrank over general (non-circulant) matrices remains unresolved
between proved lower bound 4 and upper bound 7. Fractional Haemers remains
open (`sqrt(21) <= Theta(Q_H) <= H_f(Q_H) <= 7`; prior fractional clique cover
also gives `<= 49/8 = 6.125`).

## 1. Q_H verification (`01_qh_basic.py`)

Reconstructed from the supplied `qh_common.py` with `B=(1,2,3)`:

- `|S0|=27` (including 0), connection set 26 nonzero differences.
- Q_H: `n=49`, 26-regular, `637` edges, symmetric, connected.
- Exact MILP: `alpha(Q_H)=4` (HiGHS optimal).
- CVXPY/CLARABEL theta: `5.2167547571` (target algebraic value
  `5.216754752740535`, difference `~4.3e-9`, solver tolerance).
- Adjacency Fourier eigenvalues over Z7²: spectrum values
  `26 (x1), 10.3448 (x2), 2.7409 (x6), 1.80194 (x6), 0.44504 (x6),
  -0.82908 (x2), -1.24698 (x6), -1.51573 (x2), -2 (x6), -2.33513 (x6),
  -6.40581 (x6)`; adjacency Fourier rank 47 over C (two zero modes).

## 2. (a) Minimum rank / Haemers over fields

### 2.1 Exact rank-7 fitting matrix from an exact clique partition

`02_clique_cover.py` enumerated all `1379` maximal cliques of Q_H:
`49` of size 8 and `1330` of size 7 (independently matching Phase-3 data).
Fractional clique-cover LP optimum = `6.125 = 49/8`; integer clique-cover
MILP optimum = `7` and gives an explicit partition of the 49 vertices into
seven 7-cliques (HiGHS optimal, gap 0).

Let `M = sum_{C in partition} 1_C 1_C^T` (integer 49x49 matrix, diag=1 at
every vertex because the cliques partition the vertices, zero off-diagonal
on every non-edge of Q_H). Exact ranks of this integer matrix:

| field | F2 | F3 | F5 | F7 | F11 | F13 | Q/R/C |
|---|---:|---:|---:|---:|---:|---:|---:|
| rank(M) | 7 | 7 | 7 | 7 | 7 | 7 | 7 |

(Modular ranks computed by exact Gaussian elimination; float SVD rank 7.)
Hence
```
minrank_F(Q_H) <= 7  for F=F2,F3,F5,F7,F11,F13 and for Q,R,C.
```
This is an explicit exact certificate, not a numerical ansatz. It also gives
`H_f(Q_H) <= 7` (d=1 representation).

### 2.2 Exact F2 group-circulant classification (`07_qh_f2_circulant.py`)

F2[Z7²] splits as `F2 x F8^16` (16 Frobenius orbits of size 3 on nonzero
characters). For a group-circulant fitting matrix (f supported on S0,
f(0,0)=1, 26 free bits), multiplication by f has F2 rank
```
1_{fhat(0)!=0} + 3 * #(nonzero size-3 Frobenius orbits).
```
Exhaustive enumeration over all subsets of `k<=3` allowed nonzero orbits
(697 subsets) gives:

- `k=0`: infeasible; `k=1`: infeasible;
- `k=2, trivial=1`: feasible, unique allowed orbit pair `(8,13)`; solving the
  F2 system gives both allowed orbits nonzero, trivial Fourier value nonzero,
  hence **actual F2 rank = `1 + 3*2 = 7`** (both lead and our corrected script
  confirm the actual 49x49 circulant matrix has rank 7, diagonal ones, zeros
  outside S0, weight 7);
- `k=2, trivial=0`: infeasible; `k=3` feasible supersets all have only the
  same two nonzero orbits (actual rank 7).

Thus the **minimum rank over F2 group-circulant fitting matrices is exactly
7**, not 1 (the earlier draft formula ignored that allowed orbits can be
nonzero). This gives another independent rank-7 certificate over F2, but no
rank-6 or smaller circulant representation.

### 2.3 Structured adjacency ranks (`06_qh_structures.py`)

The 49 size-8 cliques are the translates of a clique of size 8 found by
branch-and-bound; clique-incidence `K` and `K K^T` ranks:

- `rank_F(K)` / `rank_F(K K^T)`: F2 = 30, F3=F5=F7=F11=F13 = 49
  (note `K K^T` has diagonal 8=0 mod 2, so it is not a valid F2 fitting
  matrix; over char !=2 it is a rank-49 valid scaling example).
- `rank(A(Q))`, `rank(A(Q)+I)`:
  F2 `(42,49)`, F3 `(49,30)`, F5 `(49,49)`, F7 `(49,49)`,
  F11 `(49,49)`, F13 `(46,49)`; agrees with prior Phase-2 const-diagonal
  probes (F2,F3,F5,F7) and adds F11,F13.

### 2.4 Numerical rank search (partial, no rank≤6 witness)

`03_minrank_rank_probe.py` was started (projection onto affine pattern
intersected with rank≤r) but stopped at Phase-4 close-out after one r=4
trial (residual 4.495); no rank ≤6 witness was found or claimed. Prior
Phase-2 F2 CSP ruled out only the symmetric `M=B B^T` rank≤5 ansatz. Proven
lower bounds remain `rank >= alpha(Q_H)=4` (principal diagonal submatrix on
an independent set of size4); exact general minrank is open in `[4,7]`.

## 3. (b) Fractional Haemers d-representations

Definition used: `M` is a d-representation if blocks are `M_vv=I_d`,
`M_uv=0_d` on ordered non-edges, edges arbitrary; `H_f(Q_H)=inf_d minrank/d`.

- **Upper bounds:** `H_f(Q_H) <= 7` from the exact d=1 rank-7 clique-partition
  matrix; also `<= 49/8 = 6.125` from the fractional clique-cover theorem
  (prior Phase-2/3 record; verified fractional clique-cover LP = 6.125 here).
- **Explicit clique constructions:** the seven disjoint 7-cliques give rank 7
  at d=1; no rank<7 d=1 matrix found.
- **Fourier/group-circulant nuclear relaxation (`04`):** minimizing
  `sum_chi ||S_chi||_*` over translation-invariant d=2 and d=3 reps is trivial
  and returns the identity convolution (`B_s=0` for s!=0): objective `196`
  (d=2) and `294` (d=3), rank sum `98` and `147`, ratio `49`. Reason:
  `sum_chi ||S_chi||_* >= ||sum_chi S_chi||_* = ||49 I_d||_* = 49d`, attained
  by `S_chi=I_d`. So this relaxation does not promote sparse Fourier support.
- **Alternating-projection search for low-rank d-reps (`05`, partial):**
  at d=2 target r=10 (ratio 5.0 < theta): 24 trials, best residual `4.959`
  (a feasible point would have residual `<1e-7`), no convergence.
  d=2 r=11: partial 16 trials, best residual `4.347`, no convergence.
  d=2 r=12 and d=3 r=15/16, d=4 r=20 were not completed before close-out.
  Summary in `outputs/05_fractional_rank_probe_summary.json`.
- **Conclusion:** no explicit d=2,3,4,5 representation with rank/d <5.21675
  found; the best certified bound from this work is `H_f(Q_H) <= 7`;
  fractional Haemers remains compatible with theta-tightness
  (`Theta(Q_H) <= H_f(Q_H)`).

## 4. (c) Powers Q_H^k

No low-rank d-representation over Q_H^k was constructed. The fractional
Haemers bound is multiplicative (Bukh-Cox Thm 3), so
`H_f(Q_H^k)=H_f(Q_H)^k`; searching k=2,3 cannot yield a smaller rate than
H_f(Q_H) itself. The known finite bounds remain
`alpha(Q_H^2) in [21,23]`, `Theta(Q_H)>=sqrt(21)=4.5826`, and
`H_f(Q_H)>=Theta(Q_H)>=4.5826`. No finite-level claim of a Theta bound is made.

## 5. (d) Lower bounds / open exact minrank

- `minrank_F(Q_H) >= alpha(Q_H)=4` (diagonal principal submatrix on an
  independent 4-set).
- Trivially every d-representation has `rank(M)/d >= Theta(Q_H) >= sqrt(21)
  = 4.5826` (since `alpha(Q_H^2)>=21`; multiplicativity/alpha bound
  `alpha(G^m) <= H_f(G)^m`). This gives `H_f(Q_H) >= 4.5826`, not enough to
  separate from theta.
- Exact `minrank_F(Q_H)` is unresolved in `[4,7]`; exact `H_f(Q_H)` in
  `[4.5826, 6.125]` (using fractional clique cover upper; `<=7` from our
  explicit clique partition over all fields). Proving `minrank>=6 or7` over
  general non-circulant matrices, or finding a d-rep with rank/d<5.21675,
  remains open.

## 6. Files / reproduce

Scripts under `scripts/`: `01_qh_basic.py`, `02_clique_cover.py`,
`03_minrank_rank_probe.py`, `04_qh_fourier_fractional.py`,
`05_fractional_rank_probe.py`, `06_qh_structures.py`,
`07_qh_f2_circulant.py`, plus copied `qh_common.py`.

Outputs under `outputs/`: `01_qh_basic.json/.log`, `02_clique_cover.json/.log`,
`03_minrank_rank_probe.log` and `03_minrank_rank_probe_summary.json`,
`04_qh_fourier_fractional.json/.log`,
`05_fractional_rank_probe.log` and `05_fractional_rank_probe_summary.json`,
`06_qh_structures.json/.log`, `07_qh_f2_circulant.json/.log`.

Run with
`CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
All finite-level results are exact/computer-assisted as labeled; none is a
Theta(C7) or Theta(Q_H) bound. **Corrected F2 circulant minimum rank = 7.**
