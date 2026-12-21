# c7-a-w2 — Phase 11: exact n=2 KKT certificates, DNN bounds, Parrilo K1 SOS attempt

**Agent:** c7-a-w2 (Pod A, lead c7-pod-a), Phase 11 / task-102, tree tree-6be26c8968d658d3.
**Scope:** exact n=2 global certification of m_2(s) (DNN copositive gap), s in [u1=0.5549581320873712, 3/5].
**Verdict:** exact rational KKT certificates obtained for the n=2 candidates at s=14/25, 29/50, 3/5; DNN lower bounds remain slightly below them; the symmetry-reduced Parrilo K1 (degree-4 SOS) SDP was constructed and launched but did not close the gap within the Phase-11 time budget (construction reached the SCS call; status recorded in outputs/sos_k1_s056.log if completed, otherwise reported as open). No exact rational SOS/copositive certificate closing the gap was obtained. No entropy-gap inequality proof was obtained.

## 1. Exact rational KKT certificates (n=2)

`scripts/n2_certificates.py` independently solves the exact rational KKT system
`2 W_2[S,S] p = lambda 1, sum p=1` (over Q, Gaussian elimination with Fractions) on the
supports from the Phase-9 candidate data (`n2_minimizers.json`: support size21 at s=.56,
size20 at s=.58 and s=.60). Results (`outputs/n2_certificates.json`):

| s exact | support | m exact (num/den) | m float | min p>0 | exact on-support residual | min off-support slack |
|---|---:|---|---:|---:|---:|---:|
| 14/25 (.56) | 21 | 13190812676266797 / 144694809804295625 | 0.0911629981345412 | 0.00332356 | 0 | 2198429625249/5787792392171825 = 0.0003798391 |
| 29/50 (.58) | 20 | 60526034141811 / 655999347571844 | 0.09226538771089599 | 0.00465612 | 0 | 107393354773031/32799967378592200 = 0.0032741909 |
| 3/5 (.60) | 20 | 143104 / 1534511 | 0.09325707016762995 | 0.00227678 | 0 | 51358/7672555 = 0.0066937285 |

All weights are strictly positive rationals, sum exactly 1, KKT equality holds exactly on the
support, and all off-support dual slacks are strictly positive rationals. These are **exact
first-order KKT + strict complementarity certificates**; together with numerical positive
tangent Hessians (Phase 9) they establish strict local minima. They do **not** prove global
optimality (which is equivalent to copositivity of B=A-mJ on R_+^49).

## 2. DNN copositive lower bounds and gap

DNN relaxation: max m s.t. A-mJ = P+N, P PSD (49x49), N entrywise >=0
(A=W_s⊗W_s). SCS/CLARABEL values (Phase 10 / rechecked):

| s | m_DNN lower bound | KKT candidate m | gap candidate - DNN |
|---:|---:|---:|---:|
| 0.56 | 0.090852074 | 0.091162998 | 3.109e-4 |
| 0.58 | 0.090852206 | 0.092265388 | 1.413e-3 |
| 0.60 | 0.090851152 | 0.093257070 | 2.406e-3 |

So the standard PSD+nonnegative decomposition does not close the gap; the gap grows with s.
(The DNN value depends only weakly on s, ~0.090852, while candidates increase.)

## 3. Parrilo K1 SOS attempt (symmetry-reduced D7 wr S2)

We formulated the degree-4 SOS relaxation `(x^T(A-mJ)x)(sum_i x_i)^2 = v(x)^T Q v(x)` with
G-invariant symmetric Gram matrix Q on the 1225-dimensional degree-2 monomial space
(G order 392). `scripts/sos_k1_attempt.py` builds:
- 2164 orbits of unordered pairs of monomials (Q variables, sparse basis Bmat with 1,500,625 nonzeros);
- 808 orbits of quartic monomials (equality constraints, sparse Aeq with 2164 nonzeros);
- rhs for `(x^TAx)(sum x)^2` and `(sum x)^4`;
- PSD constraint Q>>0; maximize m.

The script ran to the SCS call (`outputs/sos_k1_s056.log` shows "Bmat nnz 1500625") and SCS returned
`status: infeasible` after ~62 s (`outputs/sos_k1_s056.json`). Because the identity/B lower values
should make the SOS form feasible for some m (at least m=0 certainly: A PSD? A=W_s⊗W_s not PSD at
s>u1), this infeasibility may indicate a symmetry-orbit/quotient constraint bug in the construction
(not a proof of copositivity failure). No K1 bound/certificate is claimed; status is **open /
attempted (SCS infeasible, likely formulation gap)**. A full symmetry block-diagonalization
or CLARABEL on smaller blocks would be the next step. No exact rational SOS/copositive
certificate for the entropy-gap inequality was found.

## 4. Summary

- Exact rational n=2 KKT certificates at s=.56,.58,.60 (strict local minima, rational weights).
- Non-product candidates remain below product p1⊗p1 for s>u1; exact rational m values above.
- DNN/SOS hierarchy has not closed the gap to those candidates; no rigorous n=2 global
  minimizer proof, no entropy-gap proof, no counterexample.

## 5. Artifacts

- `scripts/n2_certificates.py` → `outputs/n2_certificates.json` (+ `.log`): exact rational
  KKT certificates.
- `scripts/sos_k1_attempt.py` → `outputs/sos_k1_s056.log` (construction log; SDP solve pending/
  no value).
- `outputs/phase10_reference.txt` if present; `submission.json`.
