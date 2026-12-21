# c7-l-w2 — Phase 2: upper-bound obstructions for the 49-vertex quotient Q_H

Worker `c7-l-w2`, Pod L (`task-58`). Read `PHASE1_SYNTHESIS.md`,
`runs/phase1/pod_l_lower/PHASE1_RESULTS.md`, and
`runs/phase1/pod_l_lower/members/c7-l-w5/outputs/tight_candidates.json`.
Wrote only under this Phase-2 member dir.

## 1. The object

For the eight theta-tight m=3 coset lines
`H=<(1,b,c)>`, `bc=±1 mod 7`, `Q_H` is the quotient conflict graph on
`Z7^2` (49 vertices). Its connection set is
`S_H = pi({-1,0,1}^3)\{0}`, `pi: F7^3 -> F7^2`, `ker pi = H`; explicitly we
use `H=<(1,2,3)>` with `pi=(b1.x,b2.x)`, `b1=(0,1,4)`, `b2=(1,0,2)`.
We verified `|S_H|=26` (degree 26) and reproduced the phase-1 spectrum
`[-6.4058132074, 26]` and `theta(Q_H)=5.216754752740535`,
`alpha(Q_H)=4`. For all 8 lines the same theta/theta' values are obtained
(`outputs/all8_Q1_theta.json`).

Target:
```
theta(Q_H) = theta(C7)^3 / 7 = 5.216754752740535...
Theta(Q_H) = theta(Q_H) ?    (open; a strict multiplicative upper bound
                               < 5.21675475274 refutes this candidate)
```
A strict bound on `Q_H` alone would **not** prove `Theta(C7)<theta`; it would
only refute the finite theta-tightness target.

## 2. (a) Schrijver theta' — NO improvement (Q_H and Q_H^2)

Because `Q_H` is a normal Cayley graph on the abelian group `Z7^2`, both the
Lovasz theta SDP and Schrijver theta' SDP have translation-invariant optimal
solutions, so they reduce exactly to LPs in the Fourier variables
`F(chi) >= 0` on the 49 characters (`scripts/qh_fourier_lp.py`). Schrijver
adds `f(x) >= 0` for all `x`, where `f = (1/49) C F`.

Results (`outputs/all8_Q1_theta.json`, `outputs/q2_sym_lp.json`):

| graph | vertices | theta | Schrijver theta' |
|:--|:--:|:--:|:--:|
| Q_H (any of 8 H) | 49 | 5.21675475274053 | 5.21675475274053 |
| Q_H^⊠2 | 2401 | 27.214530150240986 | 27.21453015024098 |

`theta'(Q_H)=theta(Q_H)` to `~1e-12` for all 8 lines; the optimal
translation-invariant `f` already satisfies `f>=0` (minimum `~ -1e-17`).
For the strong square the theta value is `theta(Q_H)^2` and Schrijver's
theta' again equals it (reduced LP: 66 Fourier orbits under the order-72
automorphism subgroup; min `f ~ -6e-19`). An unreduced 2401-variable LP for
theta gave the same value `27.214530150240538`.

**All-n consequence.** Schrijver theta' is supermultiplicative under the
strong product (the tensor product of two feasible nonnegative PSD matrices
is feasible), while theta is multiplicative. Hence `theta'(Q_H)=theta(Q_H)`
squeezes `theta'(Q_H^⊠n)=theta(Q_H)^n` for every n. So Schrijver theta'
cannot separate `Q_H` (or any power) from theta. No obstruction from (a).

## 3. (c) Delsarte LP / association scheme — equal to theta

For a normal Cayley graph on an abelian group, the Delsarte LP of the
translation association scheme is exactly the Fourier LP above (harmonic
analysis on `Z7^2`); its optimum is `theta(Q_H)=5.21675475274`. No
association-scheme improvement was found. (Adding Schrijver nonnegativity
is already covered in (a).)

## 4. (d) Complement / ratio bounds — no improvement

`theta(complement(Q_H)) = 9.392812643580513` (computed by the same Fourier
LP on the 22-element complement connection set). Then
`theta(Q_H) * theta(complement) = 49.00000000000003 = |V|` (the
vertex-transitive product identity is tight here). Hoffman ratio bound is
9.686066, far above theta. No orientation/ratio bound goes below
5.21675475274.

## 5. (b) Haemers minrank — no strict matrix found; restrictions tested

Haemers bound `h_F(G)=min rank_F(M)` over matrices with `M_ii != 0`,
`M_ij=0` on distinct nonedges, is a multiplicative/submultiplicative upper
bound: `h(G⊠H) <= h(G)h(H)`. If some admissible matrix of rank <=5 existed
over any field, `Theta(Q_H)<=5<5.21675475274`, refuting theta-tightness.
Exact computations attempted (`scripts/haemers_probe.py`,
`scripts/haemers_f2_csp.py`, outputs `haemers_probe.json`,
`haemers_f2_r5_csp.json`):

- Constant-diagonal/circulant matrices `A`, `A+I` over
  `F2,F3,F5,F7`: ranks
  `F2: rank A=42, rank(A+I)=49`; `F3: rank A=49, rank(A+I)=30`;
  `F5: 49,49`; `F7: 49,49`.
- Local search over arbitrary nonzero diagonal `d` for `M=A+diag(d)`:
  best ranks `F2:49, F3:40, F5:45, F7:46` (restricted ansatz, not a lower
  bound on the true minrank).
- Exact CSP for symmetric `M=B B^T` of rank <=5 over `F2`: `B_i` must be an
  odd-weight vector in `F2^5`; nonedges require `B_i.B_j=0`. Exhaustive
  backtracking with arc consistency over the 15 usable odd vectors: **no
  solution** (4816 nodes, complete). This rules out only that symmetric
  rank<=5 ansatz, not general non-symmetric Haemers matrices.
- Fractional Haemers bound was not implemented.

No admissible matrix of rank <=5 was found. Thus no Haemers strict
obstruction is proved. Best explicit admissible ranks found are much larger
than theta and give no useful bound (`Theta(Q_H)<=30` from F3 `A+I`).

## 6. (e) Other monotone multiplicative functionals / lower data

- No other functional below `theta(Q_H)` was found. Available exact finite
  data: `alpha(Q_H)=4` (phase-1 HiGHS exact), `alpha(Q_H^2) >= 16`
  (phase-1 greedy verified 16-set in `Q_H^⊠2`), upper `theta(Q_H)^2 =
  27.21453015024`. No new lower bound was computed in this pass.
- Summary: **`Q_H` theta-tightness remains OPEN**. All tested standard
  upper-bound routes (Schrijver theta', Delsarte/Fourier LP, complement
  theta, restricted Haemers ansatze) return the theta value or a much
  larger value; none gives a strict bound `< theta(Q_H)`. The only
  remaining simple outer bound is the Haemers minrank over general
  (non-symmetric) matrices over a small field, which is undecided.

## 7. Files

- `scripts/qh_fourier_lp.py` — exact Fourier/LP formulation for Q_H,
  theta, theta', complement, strong square (validated against phase-1
  theta values).
- `scripts/qh_q2_sym_lp.py` — symmetry-reduced theta/theta' LP for Q_H^2
  (66 character orbits under an order-72 Aut subgroup; fix of the
  contragredient character action is noted in the source).
- `scripts/haemers_probe.py` — constant-diagonal and diagonal local-search
  rank probes over F2,F3,F5,F7.
- `scripts/haemers_f2_csp.py` — exact CSP for symmetric `M=BB^T` rank<=5
  over F2.
- `scripts/verify_phase2.py` — consolidates/checks all numbers in
  `outputs/phase2_summary.json`.
- `outputs/` — raw JSON/stdout certificates:
  `all8_Q1_theta.json`, `q2_sym_lp.json`, `q1_complement.json`,
  `haemers_probe.json`, `haemers_f2_r5_csp.json`, `phase2_summary.json`.

All numerical SDP/LP values are labelled numerical (HiGHS/linprog,
tolerances ~1e-12); exact finite results are the graph construction,
spectra, and the exhaustive F2 symmetric CSP. Runs used
`CUDA_VISIBLE_DEVICES=""` and `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No installs, network, git, or writes outside this member dir.
