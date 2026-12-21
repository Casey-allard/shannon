# c7-t-w1 — Phase 6: symmetric 40×40 Krawczyk audits (E77_10, E77_11, E77_0 ACCEPT)

Worker `c7-t-w1` (Pod T Phase 6, task-82, lead `c7-pod-t`); writes confined to
`runs/phase6/pod_t_tensor/agents/c7-t-w1/`.
Status: **three exact-rational Fraction-interval Krawczyk40 audits ACCEPT** (E77_0,
E77_10, E77_11); all 40 distinct symmetric equations cover all 64 target rows by exact
swap symmetry; the exact full 64×84 maps-only Jacobian at the persisted centers also has
rank 64. Remaining candidates (E77_6,13,16,24,28, F567_O34) did not get a symmetric
rank-40 pass in our bounded scan so far (E77_6 max converged rank 39; matches lead/w3),
no new corridor move.

Scripts: `scripts/sym_krawczyk40.py` (symmetric ansatz search + exact Fraction Krawczyk40
audit framework), `scripts/audit_krawczyk40_w3.py` (audit of w3 persisted certificates),
`scripts/sym_rank_scan.py` (diagnostic symmetric rank scan), `scripts/krawczyk_general.py`
(exact interval helpers copied from Phase 4/5).
Outputs: `outputs/audit_krawczyk40_w3_E77_{0,10,11}.json`, `outputs/audit_krawczyk40_w3.log`,
`outputs/sym_krawczyk40_priority.log`, `outputs/sym_rank_scan.{json,log}`.

---

## 1. Symmetry reproduction and 40-row coverage

For each of the 9 candidates, tensor `T = diag + all-ones(O)` is invariant under the
stated swap:

- `E77_0, E77_6, E77_10, E77_11, E77_13, E77_16, E77_24, E77_28`: swap modes `(0,1)`;
- `F567_O34`: swap modes `(1,2)`.

We verified exact integer tensor symmetry `T(i,j,k)=T(swap(i,j,k))` (`tensor_swap_symmetric_exact
= True` in audit JSON). Symmetric ansatz: `maps[swap[0]] = maps[swap[1]] = M` (4×7),
remaining mode map `C` (4×7): 56 variables. `D4` is invariant under the swap, so
`Φ_{ijk}(M,M,C) = Φ_{swap(i,j,k)}(M,M,C)`; the 64 output rows split into 40 distinct rows
`{o : o[a] ≤ o[b]}` and 24 partners, verified: `partner(partner(o))=o` and every row is
distinct or partner of a distinct row. For each audited candidate, w3's `selected_rows`
equals exactly our `sym_rows(swap)` (40 rows). Thus certifying the 40 distinct equations
covers all 64 target entries.

---

## 2. Exact-rational Fraction Krawczyk40 audits of w3 Phase-6 certificates (ACCEPT ×3)

Input: `runs/phase6/pod_t_tensor/agents/c7-t-w3/outputs/p6_krawczyk40_all.json`
(`xstar_maps_flat_float_56` = `[M.ravel()(28), C.ravel()(28)]`, w3 free/fixed partition
40/16, radius `1e-10`).

Method (`scripts/audit_krawczyk40_w3.py`): exact centers `xc = Fraction(float(xstar))`
(exact binary rationals); exact full 64×84 maps-only Jacobian at expanded maps
`[M,M,C]`; symmetric 56-var columns built as sum of full columns for swapped legs and
remaining-leg column; restricting to the 40 distinct rows gives a 40×56 Jacobian over `Q`;
rank computed modulo `1000003` and `1000033`. 40 free variables (w3 list) / 16 fixed at
exact centers. Rational preconditioner `Y` = float inverse of the 40×40 exact Jacobian
at `xc`, rounded via `Fraction.limit_denominator(10^7)`, rank 40 mod both primes. Exact
`fractions.Fraction` interval Jacobian `J(X)` over the box and exact Krawczyk operator
`K(X)=y_c − Y·G(y_c)+(I−Y·J(X))(X−y_c)` on the 40 distinct equations (no float arithmetic
in intervals). Inclusion `K(X) ⊂ int(X)` on all 40 rows at radius `r` certifies a real
solution of the 40 equations; by exact swap symmetry all 64 target rows hold, hence a real
`(A,B,C)` with `(A⊗B⊗C)T = D4`, `Q_C(T) ≥ 4`, and every admissible `(M1)-(M3)` `H`
satisfies `H(T) ≥ Q(T) ≥ 4 > θ(C7)=3.3176672073940954`.

| candidate | `exact rank 40×56` mod p1/p2 | `exact full 64×84 rank` mod p1/p2 | `Jsel cond` | `max |G(xc)|∞` | radius | exact Krawczyk inclusion (40 rows) | min exact margin (this audit) | w3 float margin |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| `E77_0_rank(7,7,6)_sz34` | 40 / 40 | 64 / 64 | 290.82 | 1.53e-15 | `1e-10` | **True** | `9.999910681917045e-11` | `9.99383908961704e-11` |
| `E77_10_rank(7,7,6)_sz34` | 40 / 40 | 64 / 64 | 2219.73 | 1.82e-15 | `1e-10` | **True** | `9.998524162628312e-11` | `9.988616668401684e-11` |
| `E77_11_rank(7,7,6)_sz34` | 40 / 40 | 64 / 64 | 95.59 | 2.52e-16 | `1e-10` | **True** | `9.999931378503973e-11` | `9.995604344226194e-11` |

For all three: `tensor_swap_symmetric_exact=True`, `selected_rows_match=True`,
`row_coverage` all 64 covered. Notice the exact full 64×84 maps-only rank at the persisted
centers is also **64**, so these points additionally satisfy the full general submersion
criterion of Phase 1/2 (not only Krawczyk40). **Verdict: ACCEPT** for E77_10, E77_11, and
E77_0. (Lead reported Pod V independently accepted E77_0; these audits are independent.)
Persisted JSON: `outputs/audit_krawczyk40_w3_E77_0.json`, `..._E77_10.json`,
`..._E77_11.json`, log `outputs/audit_krawczyk40_w3.log`.

---

## 3. Symmetric rank search for remaining candidates (diagnostics only)

Own symmetric 56-variable LS scan (`scripts/sym_rank_scan.py`, 12 random starts per
candidate, analytic Jacobian, `trf`, `max_nfev=250`, rank = float SVD of 40×56 distinct
Jacobian at solutions). E77_0 was also probed in `scripts/sym_krawczyk40.py`: it found
rank-40 numeric points (e.g. seed4) but some were singular/ill-conditioned (our exact
Krawczyk attempt on our own xstar failed; w3's well-conditioned seed1 xstar passes exact
audit above — illustrating that a rank-40 numeric point must be well-conditioned / the
Krawczyk inclusion is the certificate). E77_6 converged runs reach max distinct rank
**39** (matches lead/w3; no rank40 symmetric pass found). The remaining scan
(E77_13,16,24,28,F567_O34) was running as this report was finalized; any converged
results are in `outputs/sym_rank_scan.json` / `.log`. Prior Phase-5 general 84-var max
numeric ranks for these remain below 64 (E77_13 59, E77_16 59, E77_24 58 partial,
E77_28 56 prior; F567_O34 59), and they remain certificate-less unless a separate w3/w2
certificate appears. `E77_2` (Phase 5) is covered by w2's exact A=B block certificate
(moot).

---

## 4. Honest status / limitations
- **New exact results this phase:** exact-rational Fraction interval Krawczyk40 audits
  **ACCEPT** for E77_0, E77_10, E77_11: all 40 distinct symmetric equations + exact swap
  symmetry covering all 64 rows, 16 fixed vars, min exact margins ~1e-10 at r=1e-10.
  Hence `Q_C(T) ≥ 4` and every admissible `H(T) ≥ 4 > θ` for these hard sparse 77-support
  tensors. Additionally exact full 84-var maps-only rank is 64 at the persisted centers.
- **Remaining certificate-less set after these audits:** E77_6, E77_13, E77_16, E77_24,
  E77_28, F567_O34 (plus any candidates not reached); symmetric rank search so far gives
  E77_6 max 39, no rank-40 pass; no `Q=3`/`Q~<θ`/`H<θ` object.
- Criteria unchanged: combined/containment tangent criteria invalid; maps-only rank64 is
  the general dominance criterion; Krawczyk40 here certifies real existence on the
  symmetric ansatz and (verified) covers all 64 rows, and the persisted centers even have
  full 64×84 rank64.
- Arithmetic-geometry: unchanged (cut ranks/cut integral ≥4; additive functionals
  ≥3.5/4; no new evaluable point); calibrations C5=√5, G27 7<9, K2/edgeless unchanged.

## 5. Files
- `scripts/audit_krawczyk40_w3.py`, `scripts/sym_krawczyk40.py`,
  `scripts/sym_rank_scan.py`, `scripts/krawczyk_general.py`
- `outputs/audit_krawczyk40_w3_E77_0.json`, `...E77_10.json`, `...E77_11.json`,
  `outputs/audit_krawczyk40_w3.log`
- `outputs/sym_krawczyk40_priority.log`, `outputs/sym_rank_scan.json`, `...log`


---

## 6. Addendum: exact-rational Krawczyk40 audit of E77_24 (ACCEPT)

After the first draft, w3 added `E77_24_rank(7,7,6)_sz34` to
`p6_krawczyk40_all.json` (xstar56 + free/fixed persisted; w3 margin
`9.975826414931888e-11`, r=1e-10). Exact audit (`audit_krawczyk40_w3.py E77_24`,
output `outputs/audit_krawczyk40_w3_E77_24.json`):

- exact tensor swap symmetry True; `selected_rows` match the 40 distinct rows; all 64 rows
  covered by partner bijection;
- exact rank 40×56 at exact rational centers = **40** mod `1000003` and `1000033`;
  exact full 64×84 maps-only rank at centers = **64** mod both;
- `Jsel cond = 1118.3687867358544`, `max |G(xc)|∞ = 6.867164861664334e-16`;
- exact `Fraction` interval Krawczyk inclusion on all 40 distinct equations at radius
  `r = 1/10^10`: **True**, min exact margin `9.999801810966952e-11` (full-precision
  fraction stored in JSON; w3 float margin `9.975826414931888e-11`), max K width
  `2.204e-16`.
- **Verdict: ACCEPT.** A real `(A⊗B⊗C)T=D4` exists; `Q_C(E77_24) ≥ 4`, all admissible
  `H ≥ 4 > θ(C7)`. As with E77_0/10/11, the full general maps-only rank at the persisted
  center is 64 (so full submersion/generic-stratum dominance also holds there).

**Exact audited symmetric Krawczyk40 set (w1):** E77_0, E77_10, E77_11, E77_24 — all
ACCEPT with all 64 rows covered by exact swap symmetry, 16 fixed vars, min exact margins
`~1e-10` at `r=1e-10`. w3 status for E77_6, E77_13, E77_16, E77_28, F567_O34:
`RANK40_FOUND_HIGH_RESIDUAL_NO_PASS` (rank-40 numeric points only at residual ~1e-5, not
solutions).

**Own bounded symmetric scan (converged runs only, `residual<1e-9`; corrected summary in
`outputs/sym_rank_scan_converged_summary.json`):** E77_6 max converged rank 39 (9/12
converged); E77_13 max 39 (9/12); E77_16 max 39 (11/12); E77_24 max 40 (12/12, one
degenerate full84=40 component; w3's full84=64 xstar is the one audited); E77_28 max 39
(8/11 at time of summary); F567_O34 scan still pending/partial. These are diagnostics;
no symmetric rank-40 converged solution was found by our scan for E77_6/13/16/28.
