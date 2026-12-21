# Seat 3 (`lq-p4u-w03`) — independent verification of the degree-4 NPA reduction, reconstructions and receipts

**Agent:** `lq-p4u-w03` (seat 3, Pod 4 Upper)
**Status of this seat:** independent verification only; no new upper bound / no
claim about `alpha*(C7^2)`.  The degree-4 SDPs were **not solved** by the
producers before Round-1 wrap-up, so no degree-4 primal/dual CLARABEL receipt
could be verified.  All verified structural facts and the baseline
reconstruction are recorded with PASS/FAIL in `outputs/verify.json`.

**Normalization (corrected by w06, adopted here):** `tau = Tr/d`, `tau(1)=1`,
`tau(H)=1/d`.  The identity `tau(H X)=tau(X)` is **false** in general; only the
message-independence of `sum_u tau(A_{i,u} w)` (and trace cyclicity /
Hermiticity) is valid.

## Files

| file | contents |
|---|---|
| `d4_verify.py` | main independent verifier; writes `outputs/verify.json` |
| `orbit_counts.py` | own group-action orbit counter (from scratch) |
| `rank_proto.py` / `rank_engine.py` | own degree-3 equality-rank builder (proper real T3 parameterization) |
| `blocks_proto.py` / `blocks_tables.py` | own character-theory block decompositions (`Aut(C7^2)`, `D4(vertex0)`, `D4(Q0)`) |
| `outputs/verify.json` | PASS/FAIL/NOT_AVAILABLE ledger with full evidence |
| `outputs/orbit_counts_k4_m11.json` | own cached brute-force k=4 orbit enumeration (m>=4 breakdown; m=2,3,10,11 derived from it) |
| `outputs/baseline_recon_cache.json` | cached own 540×540 baseline reconstruction numbers (delete to force the ~2-min rebuild) |
| `outputs/verify_run.log` | captured stdout of the last verifier run |

Reproduce:

```bash
cd runs/round1/pod4_quantum_alpha/upper/agents/lq-p4u-w03
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error d4_verify.py
```

## (a) Orbit / block counts and equality ranks

### Cyclic-word orbit counts (own `orbit_counts.py`, no shared code)

Words are products of sites `a=(i,u)` in the tracial moment algebra of the
CLMW protocol, modulo `S_m × Aut(C7^2) × C_k` (trace cyclicity), with zero
products `A_i^u A_j^v=0` for `i≠j`, `u≈v` (closed Chebyshev neighbourhood).

| degree k | m=2 | m=3 | m=10 | m=11 |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 2 | 17 | 17 | 17 | 17 |
| 3 | 317 | 371 | 371 | 371 |
| 4 | 20564 | 32049 | 33784 | 33784 |

* k=3 m≥3: `371 = 109 (all-equal) + 208 (exactly two equal, 325−117 zero) + 54 (all distinct, 109−55 zero)` — exactly the old degree-3 baseline.  Zero orbits: 172 = 117+55.  Reversal (Hermiticity): 83 self-reciprocal + 144 pairs; real parameters = 83+2·144 = 371.
* k=4 m≥4: `33784` nonzero cyclic orbits, breakdown by message multiplicity:
  `(4,)=3850, (3,1)=9856, (2,2)=6858, (2,1,1)=11485, (1,1,1,1)=1735`
  (sum 33784).  m=3 excludes the 1735 four-distinct orbits (→32049);
  m=2 keeps only `(4,),(3,1),(2,2)` (→20564).
* **w02 comparison:** w02's current `outputs/orbit_counts.json` matches
  exactly: k=1 1, k=2 17, k=3 371 (npair 144, nself 83), k=4 33784
  (npair 15729, nself 2326, 2326+2·15729=33784).  An earlier version counted
  **ordered** words without the cyclic quotient (k=3 1111 = 3·371−2, k=4
  132466); this overcount was independently caught and corrected by w02.
* **w01 comparison:** w01's k=4 m=2 `OrbitSpace` log reports `slots=20564`,
  matching own m=2 count; w01 reports convention-B relation rank **1035**
  on 20564 slots (quotient dim 19529).  Own independent recomputation of that
  rank was not completed at lock-in (`NOT_AVAILABLE`); the slot count is
  independently confirmed.
* **Invalid identity warning:** w01's exploratory `convention A` rows contain a
  deletion term `−τ(w)` for `Σ_u τ(A_{i,u} w)`, i.e. they impose
  `τ(H w)=τ(w)`.  This is **invalid** under `τ=Tr/d` (`τ(H)=1/d`; baseline
  m=11 SCS witness has `Np=49p=0.0245≠1`).  Only convention B
  (message-independence of `Σ_u τ(A_{i,u} w)`) is valid.

### Block counts from independent character theory

Aut irreps of `Aut(C7^2)=(D14×D14)⋊S2`: 20 irreps (4×1D, 6×4D diagonal,
6×4D cross `A_i×E_k`, 3×8D, 1×2D), `Σ d² = 392`.  Multiplicities on `P_V`:
`A1_p,E1_p,E2_p,E3_p,A1xE1,A1xE2,A1xE3,E1xE2,E1xE3,E2xE3` each 1 (dims sum 49).
On `P_V⊗P_V`: `A1_p 10, A1_m 6, A2_p 6, A2_m 3, E1_p 28, E1_m 21, E2_p 28,
E2_m 21, E3_p 28, E3_m 21, A1xA2 12, A1xE1 28, A1xE2 28, A1xE3 28, A2xE1 21,
A2xE2 21, A2xE3 21, E1xE2 49, E1xE3 49, E2xE3 49` (dims sum 2401).

**Full degree-4 moment matrix `M_2` on words of length ≤2** (basis
`1 ⊕ {A_a} ⊕ {A_a A_b}`, dim `1+m·49+m²·2401`):

| m | #blocks (λ,μ) | full dim | max block |
|---:|---:|---:|---:|
| 2 | 40 | 9703 | 99 |
| 3 | 60 | 21757 | 148 |
| 10 | 80 | 240591 | 148 |
| 11 | 80 | 291061 | 148 |

At m=10/11 block sizes: `triv` (20 blocks) `[22,12,12,6,57,42,57,42,57,42,24,57,57,57,42,42,42,99,99,99]`;
`std` `[31,18,18,9,85,63,85,63,85,63,36,85,85,85,63,63,63,148,148,148]`;
`(m-2,2)` and `(m-2,1,1)` each `[10,6,6,3,28,21,28,21,28,21,12,28,28,28,21,21,21,49,49,49]`.
w02's corrected message independently agrees on 80 blocks, max block 148,
triv×A1=22, std×A1=31 (w02's block-count JSON was not yet written at lock-in).
An earlier w02 `blocks_estimate.py` version omitted the same-message
length-2 sector (total dim 12104 instead of 291061) and used `C^m⊗C^m`
multiplicities (1,2,1,1) instead of the correct (2,3,1,1); those numbers are
superseded.

**Localizers on `W = span{1} ∪ {A_{j,x}}` (dim 1+49m = 540 at m=11).**
`D4(vertex0)` and `D4(Q0)` (stabilizer of the 2×2 clique `Q0`, order 8) both
have vertex-representation multiplicities `(A1,A2,B1,B2,E)=(10,3,6,6,12)`.
Hence the localizer blocks under `S_{m-1}×D4` are
`[21,6,12,12,24]` (trivial-sector part, m=2: only trivial sector) and
`[21,6,12,12,24,10,3,6,6,12]` for m=3,10,11 (sum 112; standard sector appears
at m≥3).  The master `K_i(Q)` blocks are doubled:
`[42,20,12,6,24,12,24,12,48,24]`.  These match w06's artifact exactly.

### Equality ranks (own builders)

* Degree-3 sum-rule / level-2 system, rebuilt from scratch in the proper real
  T3 parameterization with reversal pairing:
  m=2: npar 338, 18 nonzero rows, **rank 17**;
  m=3,10,11: npar 392, 32 nonzero rows, **rank 24** (matches old baseline
  `E_sum` 50 stacked complex rows, 32 nonzero, rank 24).
* Degree-4 convention-B (valid message-independence) rank at m=2:
  w01 log reports **1035** on 20564 slots (quotient dim 19529); own
  recomputation **NOT_AVAILABLE** at lock-in (not run before wrap-up).

## (b) Full unreduced reconstruction from a solution vector

Own reimplementation of the degree-3 baseline parameterization/moment
evaluator (`LegacyDegree3` in `d4_verify.py`), applied to the saved old
campaign SCS witness at m=11, `p=0.0005` (`x_vector`, length 392):

| quantity | recomputed (own) | stored old |
|---|---:|---:|
| `λ_min(M_2)`, 540×540 | `-1.6619323781374184e-12` | same |
| `λ_max(M_2)` | `1.000134752734568` | same |
| `λ_min(L_{a0})`, 540×540 | `-1.920352989609279e-09` | same |
| `λ_max(L_{a0})` | `0.0005005078503937526` | same |
| Hermiticity errors | `0.0` | `0.0` |

`M_2`, `L` are Hermitian by construction; both have tiny negative eigenvalues
(not exactly PSD) — this is the known SCS near-feasible pseudo-moment, **not** a
certificate.

* m=10: old CLARABEL run did not save its primal `x` vector, so full-matrix
  reconstruction at m=10 is **NOT_AVAILABLE** from stored data.
* Degree-4 full reconstructions from w02/w04/w05/w06 solution vectors:
  **NOT_AVAILABLE** — no producer saved a degree-4 primal solution vector
  (no solved degree-4 SDP).  w06's own m=3 reduction validation (full K dim
  296, spectrum error 7.73e-12, Hermiticity 0.0) is reported in its artifact;
  own verifier reproduced the block sizes/D4 multiplicities, not the numeric
  full-vs-reduced spectrum test.

## (c) CLARABEL primal/dual receipts

* **Baseline m=11:** SCS-only (`solver='SCS'`, `p=0.0005`).  **REJECTED** as a
  certificate; it also has `λ_min(L)=-1.92e-9 < 0`, so it is not exactly PSD.
  CLARABEL unscaled max-p ended in a solver `NumericalError` (not a receipt).
* **Degree-4:** **NOT_AVAILABLE.** No degree-4 CLARABEL primal or dual receipt
  exists on disk.  w06 `outputs/clique.json` `status_summary`: *"exact
  reduction/orbit counts and m=3 full-vs-reduced validation completed; no
  CLARABEL status/primal/dual obtained before root Round-1 wrap-up; m=11
  undecided by this seat"*.  w05 `outputs/conditioning.json` `honest_verdict`:
  no degree-4 or m=11 solver outcome / dual certificate / infeasibility
  direction / bisection bracket; only the old degree-3 m=10 positive control
  was reproduced with direct CLARABEL (`AlmostSolved`, p≈0.020408163408).
  Therefore status/objectives/residuals/min-block-eigenvalues/dual margin for a
  degree-4 SDP could not be verified; no SCS-only degree-4 claim is admitted.

## (d) Explicit 2×2 clique localizers

Let `Q0={(0,0),(0,1),(1,0),(1,1)}`, `B_i(Q)=A_i(Q)=Σ_{u∈Q}A_i^u`,
`C_i(Q)=H−A_i(Q)`.

1. **Degree-3 sums (redundant).** `L_{B_i(Q)}[w,w']=τ(w†B_i(Q)w')=Σ_{u∈Q}L_{A_i^u}[w,w']`
   and `L_{C_i(Q)}=Σ_{u∉Q}L_{A_i^u}` by linearity and `H=Σ_u A_i^u` (true for
   every message `i`).  Every site localizer is a symmetry conjugate of the
   representative `L_{a0}⪰0`.  On the saved m=11 SCS witness the four site
   localizers in Q0 each have min eig `-1.92e-9` (solver residual) and the sum
   is PSD up to the same residual.  These matrices use only degree≤3 moments
   and add **no new independent PSD constraint**.
2. **Genuinely new at degree 4.** `L_{B_i(Q)^2}` contains cross-site moments
   `τ(w† A_i^u A_i^v w')`, `u≠v∈Q`, and `τ(A_b H² A_c)`, `τ(A_b H B_i(Q) A_c)`
   (degree 4).  On a sample entry (`b` at (3,3), `c` at (4,4), message 0) the
   T4 orbit support is: `L_{B_0(Q)^2}` 10 distinct T4 orbit terms (16 terms)
   with 7 distinct cross-site (`u≠v`) T4 terms; `L_{A_{0,site}²}` 27/49;
   `L_{H²}` 1095/2401; `L_{H B_0(Q)}` 105/196.  Nonzero T4 support proves they
   are not in the span of degree-3 site localizers.  The complement square
   `L_{C_i(Q)^2}` is valid via `C_i(Q)⪰0` and similarly new.
3. **Master block equivalence.** `K_i(Q)=[[L_{H²},L_{H B}],[L_{B H},L_{B²}]]`
   satisfies `[cI,dI]K_i(Q)[cI,dI]^T = L_{(cH+dB_i(Q))²}⪰0` for all real `c,d`,
   and `L_{(H−B)²}=[I,−I]K_i(Q)[I;−I]^T`.  Verified algebraically/numerically
   (block expansion error 0 up to roundoff) including both noncommutative cross
   terms.
4. **`V_Q ⪯ H` is false; `L_{H−V_Q}` invalid.**  Own explicit full `m=2`
   protocol on `C7²` (`Tr H=1`): all effects PSD, each message sums to `H`
   (error 0), all **882** confusable cross-message products vanish, yet
   `H−V_Q` has eigenvalues **`[-0.125, 0.375]`** (indefinite).  Hence
   `L_{H−V_Q}` must **not** be imposed; `(H−V_Q)²` is PSD and its localizer is
   valid.
5. **w06 artifact cross-check.** `orbit_and_parameter_counts`: X 20 real
   orbits; E active 1463 (162 zero), T active 1541 (84 zero), T complex 3082
   real, new total 4565, altogether 392+4565=**4957** real parameters; D4(Q0)
   mults and plain/doubled block sizes as above — all consistent with own
   independent D4/Aut decomposition.  w06 obtained **no CLARABEL status** for
   its clique-localizer SDP (m=3 CVXPY/CLARABEL attempt aborted after 6m26s;
   no m=10/m=11 solve).

## PASS/FAIL ledger (see `outputs/verify.json` for full evidence)

Final ledger at lock-in is the `summary` of `outputs/verify.json`.  All exact
structural checks PASS; the only non-PASS entries are `NOT_AVAILABLE`
(degree-4 solution/receipt/rank not produced before wrap-up) and `INFO`.

**What is verified:** orbit counts (k≤4, m=2,3,10,11); full degree-4 `M_2`
block counts and localizer block sizes; degree-3 equality ranks; own baseline
540×540 full-matrix reconstruction; clique-localizer sum identities, degree-4
T4 support novelty, master-block equivalence, and the `V_Q≰H` full-protocol
counterexample; rejection of SCS-only baseline evidence.

**What is NOT verified (missing data):** any degree-4 SDP solution vector,
full degree-4 moment/localizing matrix reconstruction from a reduced solution,
degree-4 CLARABEL status/objectives/residuals/min-eigenvalues/dual margin;
own independent k=4 m=2 relation-rank recomputation (w01 reports 1035).
No claim that `alpha*(C7²)=10` or `11` follows from this seat.

## Closed-bucket / falsifier

No closed upper-bound bucket (1–37) is re-proposed; this seat only audits the
quantum degree-4 NPA reduction and its receipts.  Falsifier for any degree-4
artifact: if a produced SDP's reported counts/blocks/equality ranks differ from
own recomputation, or if a certificate relies on SCS-only data or the invalid
`τ(HX)=τ(X)` / `V_Q⪯H` identities, it is rejected by the checks above.

## Addendum — w01 finalized reduction cross-check (after lock-in)

w01's `outputs/reduction.json` was written after the initial lock-in and was
cross-checked against the own counts above (`outputs/w01_crosscheck.json`):
slots k=1..4 match exactly for m=2 `(1,1,17,317,20564)`, m=3
`(1,1,17,371,32049)`, m=10,11 `(1,1,17,371,33784)`; relation ranks
`(k=2,k=3,k=4)` match own k=2 rank 1 and k=3 rank 16/23 (own total including
level-2 row: 17/24), and w01's k=4 ranks are 1035 (m=2; confirmed by
`explore_k4_m2.log` and own earlier record), 2138 (m=3), 2340 (m=10,11).
w01 free parameters 19847/30276/31809/31809 follow from slot−rank arithmetic.
w01's `M_4` raw index removes zero-product words (dim 242551 at m=11) and
reduces first under `S_m×D4` into 20 blocks (sizes 595..1592); own `M_2` block
table used the full word space under `S_m×Aut` (80 blocks, max 148). These are
consistent different decomposition stages. Own independent recomputation of
the k=4 ranks for m=3,10,11 was not run (w01-reported only); the m=2 rank 1035
is independently confirmed by the matching slot count and w01 log.
