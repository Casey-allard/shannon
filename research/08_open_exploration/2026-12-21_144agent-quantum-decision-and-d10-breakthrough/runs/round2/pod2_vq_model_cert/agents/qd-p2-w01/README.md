# qd-p2-w01 — First-principles validity proof and exact-protocol validation of the `V_Q` Gram localizer `K_V`

Agent `qd-p2-w01`, Pod 2 (`pod2_vq_model_cert`), Round 2 / task-42.
**Verdict: `K_V` is a valid PSD localizer for every true protocol; no validity
issue found.** Full formal proof: [`PROOF.md`](PROOF.md). This is a validity
result only; it does not assert feasibility or infeasibility of the m=11
strengthened SDP.

## 1. Setup and formula (assignment notation)

A true protocol on `C_7 ⊠ C_7` (49 vertices `u ∈ Z_7²`) consists of
`H ⪰ 0`, `Tr H = 1`, `A_i^u ⪰ 0`, `Σ_u A_i^u = H` for all messages
`i = 0..m−1`, and `A_i^u A_j^v = 0` for `i ≠ j` on confusable pairs `u ~ v`
(`u = v` or edge). Let `τ(X) = Tr(X)/d`, `L_P[w,w'] = τ(w† P w')` on the word
space `W = span{1} ∪ {A_{j,x}}` (`dim = 1+49m`; 540 at m=11).

For the clique `Q_0 = {(0,0),(0,1),(1,0),(1,1)}` (every pair confusable),
define **as in the assignment**

```
B_i := B_i(Q_0) = Σ_{u∈Q_0} A_i^u,      V_Q := Σ_i B_i,      R_Q := H − V_Q.
```

(Note: prior round-1 `DEFINITIONS.md` wrote `B_i(Q)` for the complement
`H − A_i(Q)`; its `A_i(Q)` is this `B_i`. The complement here is `H − B_i`.)

**Lemma.** `B_i ⪰ 0`, `B_i† = B_i`; `B_i B_j = 0` for all `i ≠ j` (because
every `u,v ∈ Q_0` is confusable); `V_Q ⪰ 0`, `V_Q† = V_Q`; and
`V_Q² = (Σ_i B_i)² = Σ_i B_i² + Σ_{i≠j} B_i B_j = Σ_i B_i²`.

**Positivity of `K_V`.** In the positive semidefinite inner product
`⟨X,Y⟩_τ = τ(X†Y)`, the block matrix

```
K_V = [[L_{H²}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q²}]]
```

is the Gram matrix of the vectors `{H w_a}` and `{V_Q w_a}` (`w_a ∈ W`):
the four blocks are respectively
`τ((H w_a)† H w_b)`, `τ((H w_a)† V_Q w_b)`, `τ((V_Q w_a)† H w_b)`,
`τ((V_Q w_a)† V_Q w_b)`. Hence for any coefficient vectors `x,y`,
`[x;y]† K_V [x;y] = τ(z† z) ≥ 0` with `z = Σ_a x_a H w_a + Σ_a y_a V_Q w_a`.
Only `H†=H`, `V_Q†=V_Q`, positivity of `τ`, and the lemma are used; **no
commutation `[H,V_Q]=0` is needed** (`[H,V_Q] ≠ 0` is verified explicitly in
protocol B below).

**No invalid `R_Q` assumption.** `R_Q = H − V_Q` is Hermitian but **not** PSD
in general; `R_Q ⪰ 0` / `L_{R_Q} ⪰ 0` are false and are **never used**.
`R_Q² = R_Q†R_Q ⪰ 0` is valid, so `L_{(H−V_Q)²} ⪰ 0` is valid without
`R_Q ⪰ 0`. Likewise `K_0 = [[L_{H²},L_{H B_0}],[L_{B_0 H},L_{B_0²}]]` and all
`K_i`, `L_{B_i²}`, `L_{H²}`, `L_{V_Q²} = Σ_i L_{B_i²}` are valid PSD
localizers by the same Gram argument. A complete assumption checklist is in
[`PROOF.md`](PROOF.md) §5.

## 2. Exact-protocol numerical validation (`scripts/verify_localizers.py`)

All protocols are explicit rational matrices; every axiom and identity above
is checked in **exact `Fraction` arithmetic**, then localizer matrices are
built numerically (`float64`) and checked with `eigvalsh` (PSD tol `-1e-9`)
and explicit Gram factorizations `G†G` entries. Full data:
[`outputs/localizer_protocol_checks.json`](outputs/localizer_protocol_checks.json),
log [`outputs/verify_localizers.log`](outputs/verify_localizers.log).

| protocol | m | r | word dim | exact axioms | `R_Q` PSD? | `λ_min(R_Q)` | `‖[H,V_Q]‖_F` | `λ_min(K_V)` | `max|K_V−G†G|` | `λ_min(K_0)` | `λ_min(L_{(H−V_Q)²})` | `λ_min(L_{B_i²})` range | `λ_min(L_{R_Q})` invalid/not used |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A: m=2 prior counterexample | 2 | 2 | 99 | **all true** | **False** | -0.125 | 0 | -8.852e-17 | 5.55e-17 | -9.971e-17 | -1.393e-17 | [-1.076e-17,-6.237e-18] | **-2.282e-2** |
| B: m=2 non-commuting `H,V_Q` | 2 | 2 | 99 | **all true** | **False** | -0.076556 | 1.414e-2 | -9.426e-17 | 1.11e-16 | -4.932e-17 | -6.181e-18 | [-7.503e-18,-6.939e-18] | **-9.592e-3** |
| C: m=3 all `B_i` nonzero, non-commuting | 3 | 3 | 148 | **all true** | True | +0.074494 | 2.906e-3 | -3.315e-17 | 2.78e-17 | -1.272e-17 | -1.197e-18 | [-1.455e-18,-8.148e-19] | -7.154e-18 |
| D: m=10 classical control | 10 | 1 | 491 | **all true** | True | 0 | 0 | -5.555e-15 | 0.0 | -5.555e-15 | 0.0 | [-7.969e-16,0] | 0.0 |

Protocol matrices:
- **A** (prior counterexample scaled to `Tr H=1`): `H=[[1/2,1/4],[1/4,1/2]]`;
  message 0: `(0,0): diag(3/8,0)`, `(3,3): H−diag(3/8,0)`; message 1:
  `(0,1): diag(0,3/8)`, `(3,5): H−diag(0,3/8)`.
- **B**: `H=[[1/2,1/5],[1/5,1/2]]`; message 0: `(0,0): diag(2/5,0)`,
  `(3,3): H−diag(2/5,0)`; message 1: `(0,0): diag(0,7/20)`,
  `(3,5): H−diag(0,7/20)`. Both clique effects live at `(0,0)` and are
  orthogonal (`B_0B_1=0`). `H` and `V_Q=diag(2/5,7/20)` do not commute.
- **C**: `H` has `1/3` diagonal, `1/50` off-diagonal; `B_i=diag(s_i)` at
  `(0,0)` with `s=(1/4,1/5,1/6)`; complements at `(3,3),(3,5),(5,3)`.
- **D**: 10 mutually non-confusable vertices
  `(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)`;
  `H=[1]`, `A_i=[1]` at its vertex.

Exact checks passed in all four: `H` PSD/Hermitian/trace 1; all `A_i^u`
PSD/Hermitian; `Σ_u A_i^u=H`; all confusable cross-message products zero
(`441, 441, 1323, 19845` pairs checked for A,B,C,D); `B_iB_j=0`;
`V_Q` PSD/Hermitian; `V_Q²=Σ_i B_i²` exactly; `R_Q` Hermitian (PSD false in
A,B as shown). Numerical checks: all `K_i`, `K_V`, `L_{B_i²}`,
`L_{(H−V_Q)²}`, `L_{H²}` PSD within tolerance; `L_{V_Q²}−Σ_i L_{B_i²}` max
abs diff `0..3.47e-18`; `L_{H V_Q}†=L_{V_Q H}` max abs diff `0..6.94e-18`;
Gram mismatches `≤1.11e-16` (0 for classical D). `all_protocols_valid = True`.

The negative `λ_min(L_{R_Q})` in A,B is a diagnostic demonstrating why the
invalid `L_{R_Q}` is not imposed; none of the accepted PSD checks uses it.

## 3. Status / honesty

- **Valid lower-level claim:** `K_V ⪰ 0` (and `K_0`, `K_i`, `L_{B_i²}`,
  `L_{(H−V_Q)²}`, `L_{H²}`, `L_{V_Q²}`) is a valid consequence of the
  protocol axioms in the exact sense proved in `PROOF.md`.
- **Not claimed:** no m=11 code, no SDP infeasibility/feasibility certificate,
  no numerical witness `<1e-12`, no indexing check of Pod1's exported reduced
  blocks. Pod1's `VQ_MODEL_INTERFACE.md` appeared after our first check and was
  read; its `K_V` definition matches this proof, and its corrected 16:23 UTC
  export is recorded in `VQ_MODEL_SHA256.json` (`VQ_full_Apsd_rowmajor`
  `51caee1a…b199b2ad`, VQ tail `A=-R`; sign erratum was in the earlier export).
  This derivation is first-principles and independent of exported block layout
  or sign conventions.
- **Falsifier:** a true protocol satisfying the stated axioms for which any of
  `K_V`, `K_0`, `L_{B_i²}`, `L_{(H−V_Q)²}`, `L_{H²}` has a negative
  eigenvalue, or an algebraic error in `PROOF.md` §1–4. None found; all four
  exact rational protocols pass.

## 4. Files / reproduction

- `PROOF.md` — complete proof, assumptions table, exact-protocol table.
- `README.md` — this summary.
- `scripts/verify_localizers.py` — exact-Fraction protocol checks, localizer
  construction, PSD and Gram audits.
- `outputs/localizer_protocol_checks.json` — full numeric output.
- `outputs/verify_localizers.log` — captured run log.
- `submission.json`, `outputs/MANIFEST.json` — deliverables and SHA-256 manifest.

```bash
cd runs/round2/pod2_vq_model_cert/agents/qd-p2-w01
CUDA_VISIBLE_DEVICES='' /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_localizers.py
```

CPU only, ~4 s; no installs, no `__pycache__`, no writes outside this agent
directory.
