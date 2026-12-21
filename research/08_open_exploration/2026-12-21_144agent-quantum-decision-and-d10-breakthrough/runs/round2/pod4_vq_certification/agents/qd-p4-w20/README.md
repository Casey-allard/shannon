# qd-p4-w20 — Round-2 model-validity cross-review of the V_Q Gram localizer (qd-pod2 perspective)

**Task:** `task-44` (R2-4), Pod 4 V_Q certification. **Status: complete.**
**Verdict:** the intended **V_Q Gram localizer `K_V ⪰ 0` is a valid necessary consequence**
of the CLMW protocol axioms for every `C7⊠2` entanglement-assisted protocol (no
operator-inequality, normalization, or positivity invalidity found).  However, an
**export sign erratum** was present in the first published model and would have made
the exported constraint enforce the *invalid* reversed cone `K_V ⪯ 0`; this is recorded
below (now corrected in the republished model).  No infeasibility certificate is
claimed by this seat.

---

## 1. What is valid: operator derivation of `K_V ⪰ 0`

Protocol (prior w06 + `VQ_MODEL_INTERFACE.md`): `H = H† ⪰ 0`, `Tr H = 1`; effects
`A_i^u = (A_i^u)† ⪰ 0` for messages `i=0..m-1`, vertices `u ∈ Z7×Z7`;
`Σ_u A_i^u = H`; `A_i^u A_j^v = 0` for `i≠j` and `u≈v` (equal or adjacent in `C7⊠2`).
`τ(X)=Tr(X)/d` is a normalized positive tracial state (`τ(X†X)≥0`, `τ(XY)=τ(YX)`,
`τ(1)=1`, `τ(H)=1/d`).

Fix the 2×2 clique `Q0={(0,0),(0,1),(1,0),(1,1)}` and define, with the **sum**
convention,
```
B_i(Q0) := Σ_{u∈Q0} A_i^u  =: A_i(Q0) ⪰ 0 ,      V_Q := Σ_i B_i(Q0) .
```
For the word space `W = span{1} ∪ {A_{j,x}}` (dim `540` at `m=11`) and
`L_{XY}[w,w'] := τ(w† X Y w')`, define
```
K_V = [[ L_{H²},   L_{H V_Q} ],
       [ L_{V_Q H}, L_{V_Q²} ]] .
```
**Theorem (validity).**  `K_V ⪰ 0` for every true protocol.

*Proof.*  `H` and `V_Q` are self-adjoint (`V_Q⪰0` since it is a sum of positive
`B_i(Q0)`).  Consider the Hilbert–Schmidt inner product
`⟨X,Y⟩_τ := τ(X†Y)`, positive semidefinite by positivity of `τ`.  The block
`K_V` is the Gram matrix of the `2·540` vectors `{H w : w∈W}` and
`{V_Q w : w∈W}`:
```
⟨H w, H w'⟩_τ = τ(w† H² w') = L_{H²}[w,w'],
⟨H w, V_Q w'⟩_τ = τ(w† H V_Q w') = L_{H V_Q}[w,w'],
```
and the other two blocks likewise.  A Gram matrix is PSD.  Equivalently,
`[c,d] K_V [c,d]^T = L_{(cH+dV_Q)²} ⪰ 0` for all real `c,d`.  ∎

**Conditions actually required.**  Only (i) `H`, `V_Q` self-adjoint (Hermitian),
(ii) `τ` a positive tracial state, (iii) the word space `W` arbitrary.  In particular:
- **No** `V_Q ⪯ H` and **no** `V_Q²` positivity assumption is needed for the Gram
  argument; `V_Q` is Hermitian even in protocol counterexamples where `V_Q ≰ H`.
- **No** commutation `[H,V_Q]=0` is needed (`H V_Q` and `V_Q H` are the two
  off-diagonal blocks).
- `K_V` is a *necessary* PSD constraint; a moment vector satisfying it (or all 32
  strengthened blocks) is a pseudo-moment relaxation, **not** a protocol.  `K_V PSD`
  alone never certifies infeasibility or a code.

### Why `V_Q²` is expressible in the existing degree-4 variables

`Q0` is a 2×2 clique, so every pair of its vertices is confusable (including
`u=v`).  Hence for `i≠j`,
`B_i(Q0)B_j(Q0)=Σ_{u,v∈Q0} A_i^u A_j^v=0`, and therefore
`V_Q² = Σ_i B_i(Q0)²`.  This is the condition that lets the bottom-right block be
written from the already-present single-message `E` moments; it uses only clique
zero-products, not `V_Q⪯H`.

### What must NOT be imposed (exact counterexample re-verified)

The prior notes (`DEFINITIONS.md`) and qd-pod2's warning are confirmed by exact rational
arithmetic.  For `m=2,d=2` (later normalized by /2):
```
H=[[1,1/2],[1/2,1]],  B_1=diag(3/4,0),  B_2=diag(0,3/4),
V_Q=diag(3/4,3/4),    R_Q:=H−V_Q=[[1/4,1/2],[1/2,1/4]].
```
All protocol axioms hold (`H⪰0`, all `A_i^u⪰0`, each message sums to `H`, all
`A_i^u A_j^v=0` for confusable `i≠j`; exact rational check).  But
`Tr R_Q=1/2`, `det R_Q=-3/16`, negative witness `(1,-1)`: `v^T R_Q v=-1/2<0`.
- Thus `R_Q=H−V_Q` is **not PSD**, and `V_Q⪯H` is **false** in general.
- `L_{R_Q}` is **not** a valid localizer: on the 5 spanning words
  `(1, D1, H−D1, D2, H−D2)` with weights `(1,−4/5)` on `(1,H−D1)` one gets
  `v^T L_{R_Q} v = −3/20 < 0` (exact).  **Do not impose `L_{R_Q}⪰0`.**
- What *is* valid: `R_Q` is Hermitian, so `R_Q²⪰0`, and
  `L_{R_Q²} = [I,−I] K_V [I;−I]^T ⪰ 0` is a compression of `K_V` (exact rational
  equality checked); hence it is redundant once `K_V⪰0` is imposed.
- `Tr V_Q ≤ Tr H` (equivalently `τ(V_Q)≤τ(H)`) is valid: `B_i(Q0)B_j(Q0)=0` gives
  pairwise orthogonal ranges, `B_i≤H`, so `Tr B_i ≤ Tr(P_i H P_i)` and summing
  orthogonal range projections gives `Tr V_Q ≤ Tr H`.  In the counterexample
  `Tr V_Q=3/2 ≤ 2=Tr H`.  The trace bound is a scalar consequence, not `V_Q⪯H`.
- For the explicit counterexample `W` has dimension 3 (`1=(4/3)(B_1+B_2)`), the 10×10
  `K_V` is PSD with exact rational Gram factorization and rank 4; `V_Q²=Σ_i B_i²`
  holds exactly.

**Naming ambiguity to flag.**  Prior `DEFINITIONS.md` line 30 defines
`B_i(Q):=H−A_i(Q)` (the complement), whereas `VQ_MODEL_INTERFACE.md` §2 and
`ROUND2_CONTEXT.md` define `B_i(Q0)=Σ_{u∈Q0}A_i^u` (`=A_i(Q0)`) and use
`V_Q=Σ_i B_i(Q0)`.  The Round-2 VQ code uses the **sum** convention (confirmed by
the moment formulas `τ(H V_Q)=m·cHA` with `cHA=τ(H A_0(Q0))`).  Any reader reusing
`DEFINITIONS.md`'s `B_i=H−A_i(Q)` would compute a different operator; the
`V_Q=Σ_{u∈Q0,i}A_i^u` convention is the valid one here.

---

## 2. Export sign erratum (CRITICAL; recorded and now corrected)

Conic form in the interface: `A x + s = b`, `s` in the PSD cone, with the coefficient
blocks `R_k x = svec(B_k(x))`.  The intended PSD row is `A_row = −R` with `b=0`:
then the slack is `s=b−Ax=+R x=svec(B(x))⪰0`, i.e. **`K_V(x)⪰0`**.
If the row is instead `A_row=+R` with `b=0`, the slack is
`s=−R x=−svec(B(x))`, so the cone enforces **`K_V(x)⪯0`** (invalid reversed inequality).

- **Initial published model** (`VQ_MODEL_SHA256.json` exported `2026-12-21T16:11:21Z`,
  rowmajor full A sha256 `d31132f7…`): the last 13,552 rows (= rows 19,496:33,048) of
  `VQ_full_Apsd_rowmajor.npz` were **+R**, not −R.  With the model's own `A x+s=b`
  convention this enforced `K_V(x)⪯0`, which is not a consequence of any protocol; the
  PSD relaxation was **invalid/over-constrained** in that publication.  This was
  reported by `qd-p4-w08`/`w12`/lead while this review was running and is confirmed
  by the sign algebra above.
- **Republished model** (`VQ_MODEL_SHA256.json` exported `2026-12-21T16:23:35Z`,
  rowmajor full A sha256 `51caee1a…`, manifest `VQ_MODEL_SHA256.json` sha256 `ab7f1a54…`): `sign_convention` field states "VQ rows
  corrected to -R (initial export had +R; erratum)".  Independent byte-level check
  on the current files: `(last 13552 rows of full row-major A) + (round-1 unsigned
  R blocks) == 0` with `nnz=0`, i.e. **A = −R** now; `VQ_blocks_rowmajor.npz`
  remains the unsigned coefficient blocks `R` (as documented in `extra_files` of the
  SHA manifest).  `b_psd` in the VQ row range is identically zero (checked).
- **Documentation note:** `VQ_MODEL_INTERFACE.md` line 86 still says `A=−R` without an
  erratum paragraph; `VQ_MODEL_SHA256.json` carries the erratum.  Consumers must use
  the 16:23:35Z `VQ_full_Apsd_*` files (or negate rows 19,496:33,048 themselves if
  they cached the 16:11:21Z export).
- This bug is about **export encoding only**; the abstract constraint `K_V(x)⪰0`
  derived in §1 is valid and unchanged.

---

## 3. Exported model structural checks (current republished files)

`model_validity_review.py` reads the published Round-2 model and round-1 VQ blocks:

- 10 `VQ:*` PSD blocks, labels after the 22 prior (`old:*` 12 + `clique_K:*` 10)
  blocks; total 32 blocks.  Realified svec dimensions
  `[84,40,24,12,48,24,48,24,96,48]` with row counts
  `[3570,820,300,78,1176,300,1176,300,4656,1176]`, total **13,552**; each row count
  equals `d(d+1)/2`.  (Doubled complex block sizes are `[42,20,12,6,24,12,24,12,48,24]`,
  `nreal = 2 × complex`.)
- Full `H0` dimension reconstruction: with `S_{m−1}=S10` irrep dims
  `(triv 1, std 9)` and `D4` irrep dims `(A1,A2,B1,B2,E)=(1,1,1,1,2)`,
  `Σ_blocks (nreal/2)·d_S·d_{D4} = 198 + 882 = 1080 = 2×540` ✓.  The 10 blocks thus
  account for the whole `2×540` Hermitian Gram matrix.
- No block label corresponds to `R_Q` / first-order `H−V_Q`; the exported VQ set is
  only the 10 `K_V` H0-isotypic blocks (compressions `L_{V_Q²}`, `L_{R_Q²}` are not
  separately imposed, consistent with redundancy).
- VQ rows are homogeneous: `b_psd[19496:33048] == 0` identically.
- Reproduced the Round-1 SCS-candidate VQ spectrum from `vq_blocks.npz` and
  `scs_probe_x.npz`: union minimum eigenvalue `−0.042622297525739636` (float64),
  matching the interface.  This is a *pre-V_Q* candidate violated by the valid
  constraint; it is a diagnostic, not a certificate.  Under the initial wrong `+R`
  export, that negative direction would have been accepted (`−K_V` PSD direction
  `+0.0426`); under the corrected `−R` export it is rejected, as intended.
- Random/operator sanity: for a random Hermitian `H` and mutually orthogonal-projection
  `B_i` family, `K_V` equals its Hilbert–Schmidt vector Gram to `~1.8e-12` and has
  float min eig `~−1.3e-14`; `V_Q²=Σ_i B_i²` residual `~2.9e-14`.  This random family
  is only an algebra-identity illustration, not a full protocol.

---

## 4. Other semantic overclaims / gaps to note (none invalidates `K_V⪰0`)

1. **"Not implied by the ten `K_i` blocks."**  The rigorous, proved statement is that
   *summing the ten `K_i`* gives the weaker matrix inequality
   `[[m L_{H²}, L_{H V_Q}],[L_{V_QH}, L_{V_Q²}]]⪰0`, i.e. Schur complement with
   `1/m` factor, not `K_V`.  It is true that the naive sum does not give `K_V`; the
   stronger claim that the *full* old K-lift (including zero-product equalities and all
   other blocks) fails to imply `K_V` is supported by the SCS candidate's spectra
   (`K_0≈0`, `K_V min eig≈−0.0426`) but is not proved algebraically in the interface.
   The "`m`-times stronger Schur complement" statement is formal shorthand: it needs
   `L_{H²}` positive definite (or a pseudoinverse/range condition) to write the Schur
   complement; as a matrix inequality `K_V⪰0` itself is exact.
2. **`p=τ(A_i^u)=1/(49d)` "for genuine protocols."**  From the protocol axioms alone,
   for each message `Σ_u τ(A_i^u)=τ(H)=1/d`; equality of all 49 site values to
   `1/(49d)` is obtained after symmetry averaging over `Aut(C7⊠2)×S_m` (the SDP is
   invariant; w.l.o.g. feasible point can be averaged).  It is not a pointwise
   consequence for an arbitrary non-symmetric protocol.  `τ(H)=1/d` (not `1`) is the
   correct normalized value; the model's normalization cap is `49p≤1` with `p` the
   symmetrized per-site trace.
3. **Boundary `L_{H²}` and Schur complements.**  `K_V` PSD is equivalent to
   `L_{(cH+dV_Q)²}⪰0 ∀c,d∈R`; no separate assumption that `L_{H²}≻0` is needed.
4. **Float representation.**  The published blocks are float32/float64 images of exact
   algebraic coefficients (basis factors `√2`, `√10`); interface §6 acknowledges this.
   Model validity is exact in algebra; a rational Farkas certificate must use the exact
   rational isotypic basis, not the float files.  This is a certification caveat, not a
   validity flaw.
5. **`K_V` is S_m-invariant**, stronger than the `H0=S_{m−1}×D4` symmetry used for
   the K blocks; reduction into the same `H0`-isotypic basis is valid (block-
   diagonalisation) but not necessarily minimal.  No overconstraint follows.

---

## 5. Bottom line

- `K_V = [[L_{H²},L_{H V_Q}],[L_{V_QH},L_{V_Q²}]] ⪰ 0` is a **sound** consequence of
  the protocol for every `m`, every `d`, and every `C7⊠2` clique `Q0`, given the
  definitions in §1.  The same applies to its `L_{V_Q²}` and `L_{R_Q²}` compressions.
- **Do not** impose `L_{R_Q}`, `R_Q⪰0`/`V_Q⪯H`; only `Tr V_Q≤Tr H` and squares survive.
- The **initial export sign error** (`+R` for VQ PSD rows ⇒ `K_V⪯0`) made the
  published strengthened SDP invalid; it is corrected in the 16:23:35Z republish
  (`A=−R`, verified `A_last + R == 0`).  No certificate can be claimed from the
  initial 16:11:21Z model; any SCS/pseudo-moment diagnostics from it must be
  recomputed with the corrected sign.
- This seat asserts **no** infeasibility proof, no corridor movement, and no accepted
  certificate.

## Evidence / reproduction

Run from this directory:
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error model_validity_review.py > model_validity_review.out
```
Files: `model_validity_review.py`, `model_validity_review.out` (PASS + JSON),
`model_validity_review.err` (empty), `outputs/model_validity_checks.json`,
`README.md`, `submission.json`.
No `__pycache__`/binaries; only wrote under this `agents/qd-p4-w20/` directory.
