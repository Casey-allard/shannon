# c7-t-w2 — Phase 5: corrected exact ansatz scans for remaining hard sparse candidates

Write scope: only `runs/phase5/pod_t_tensor/agents/c7-t-w2/`.
Scripts: `scripts/phase5_exact_scan.py`, `scripts/phase5_partial_partitions.py`.
Outputs: `outputs/phase5_exact_scan.json`, `outputs/phase5_partial_partitions.json`,
`outputs/phase5_random_ab_extended.json`, `outputs/all_certificates_phase5.json`.

## 0. Retraction of the Phase-4 block scan

The Phase-4 `eval_M` bug is acknowledged and retracted: it iterated over 0/1
row entries instead of vertex indices. All Phase-4 block/random-AB negative
claims are invalid. The Phase-5 code fixes `eval_M` to use explicit block vertex
lists `rows_to_blocks(rows)` before summing tensors; all certificates below are
also independently re-verified by direct exact `Fraction` contraction. Phase-4
coordinate and LS screens were unaffected.

## 1. Candidates screened (20)

Remaining live hard candidates from the brief plus F567 O34 and
coordblock_p3_23_ones:
* P3: rec6,8,9,10,11,13,15.
* 77: E77_0,2,6,7,10,11,13,16,17,24,28.
* F567_O34_allones; coordblock_p3_23_ones (O7 list from w4 phase4 summary).

## 2. Fixed exact ansatz scans

For each candidate all-ones tensor `T` on diag(O)+O we tested:
1. **Coordinate projections** onto all 35 four-subsets W;
2. **Exhaustive A=B block partitions:** all unordered 4-block set partitions of
   the 7 vertices (`S(7,4)=350`, row order canonical; target-row permutations
   are a gauge symmetry of `<4>`) for **each of the three mode-pair placements**
   `(0,1,2),(0,2,1),(1,2,0)`: two modes share the same block-indicator map A,
   the third map C is solved linearly over Q (`M x = e_(c,c)` with modular
   consistency filter p=101 then exact rational solve and exact contraction);
3. **Partial 4-block partitions** (coordinate+block combinations): each of four
   blocks is a nonempty disjoint subset of vertices, unused vertices map to 0;
   `1050` unordered partial partitions × 3 mode placements, same C-linear solve;
4. **Random general distinct A,B ordered partitions** (full and partial), with
   independent target row labelings, same C-linear solve: 80 full pairs per
   candidate in the main scan, 300 partial pairs per remaining candidate, and
   an extended 5500 pairs per remaining candidate (4000 partial + 1500 full).
All accepted certificates are verified exactly over Q: `(A_p⊗B_q⊗C_r)T = <4>`.

### Exact certificates found (all persisted in `all_certificates_phase5.json`)

| candidate | ranks | size | ansatz | mode placement p,q,r |
|---|---|---|---|---:|
| P3rec6 | (7,6,7) | 18 | A=B full block partition | (0,2,1) |
| P3rec8 | (7,6,7) | 18 | A=B full block partition | (0,2,1) |
| P3rec9 | (7,6,7) | 18 | A=B partial block partition | (0,1,2) |
| P3rec10 | (7,6,7) | 17 | A=B full block partition | (0,2,1) |
| P3rec11 | (7,6,7) | 17 | A=B full block partition | (0,2,1) |
| P3rec13 | (7,6,7) | 17 | A=B full block partition | (0,2,1) |
| P3rec15 | (7,6,7) | 16 | A=B full block partition | (0,2,1) |
| E77_2 | (7,7,7) | 31 | A=B full block partition | (0,2,1) |
| E77_7 | (7,7,6) | 33 | A=B partial block partition | (0,2,1) |
| E77_17 | (7,7,7) | 32 | partial A=B block partition (random partial AB also found) | (0,1,2) |
| coordblock_p3_23_ones | (7,7,7) | 14 (7 offdiag) | A=B full block partition | (0,2,1) |

Every row of the table was independently re-verified by exact rational
contraction to the unit tensor `<4>` (diagonal 1, all off-diagonal 0) and full
maps `A_rows, B_rows, C_rows` (Fractions as strings), blocks and mode
placement are stored in `outputs/all_certificates_phase5.json` and in the
per-scan JSONs. Thus all seven remaining hard P3 candidates are now sealed by
exact rational `Q(T) ≥ 4` certificates, plus E77_2, E77_7, E77_17 and the
coordblock_p3_23_ones candidate. (Phase-4 coordinate certs P3rec0/1 remain valid;
w3/w4 earlier certs remain as previously audited.)

## 3. Remaining without a Phase-5 exact certificate

Fixed scans (coordinate, exhaustive full/partial A=B block partitions across all
3 mode placements, random full/partial general A,B pairs) found **no exact
certificate** for these 9 candidates:

`E77_0, E77_6, E77_10, E77_11, E77_13, E77_16, E77_24, E77_28, F567_O34_allones`.

For the 8 remaining E77 candidates the extended random scan tested 5500
ordered partial/full partition pairs each (none succeeded); F567 O34 also
received the same fixed/exhaustive A=B and partial-partition plus 5500 random
pairs without success. These remain open (numeric-only at the broader
maps-only/Krawczyk route; no `Q(T)=3` or `Q~<theta` claim).

## 4. Other checks and limitations

* LS residuals were not recomputed in Phase 5; Phase-4 LS residual screen
  (valid part) remains: all tested hard residuals tiny (`≤2.1e-13` for P3,
  `≤2.9e-11` for tested 77), no `Q(T)=3` flag.
* No exhaustive scan of all ordered general A,B partition pairs (350×8400 per
  mode placement) was performed; only exhaustive A=B (350 partitions × 3
  placements), exhaustive partial A=B (1050 × 3), and randomized general pairs.
* Rational reconstruction from high-precision numeric solutions was not
  completed; no Krawczyk certificate is claimed here.
* No covering theorem, no new spectral point, no exact `Q(T)=3` witness; no
  finite-level Theta claim.
