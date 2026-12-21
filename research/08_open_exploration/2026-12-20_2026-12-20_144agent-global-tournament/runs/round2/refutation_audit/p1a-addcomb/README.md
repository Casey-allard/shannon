# p1a-addcomb — Round-2 refutation audit (PO-1 and PO-2)

**Scope:** independent verification of the Round-2 lead/Pod-6 refutations of PO-1
(`P2-W04-CLOSEDWALK-FCC`) and PO-2 (`P2-W22-MS-QUAD-47`) under shared gate **v7**
(`2026-12-20-v7`), plus the independent tensor-closure counterexample for PO-1 found by p1a-addcomb.

## Verified

1. **Explicit co-homomorphisms** (Vrana order: `G <= H` iff there is a map `V(G)->V(H)` sending
   non-edges of G to non-edges of H), checked by direct edge enumeration in `verify_refutations.py`:
   - `P3 <= Kbar_2`: map `(0,0,1)`
   - `C4 <= Kbar_2`: map `(0,0,1,1)`
   - `P6 <= Kbar_3`: map `(0,0,1,1,2,2)`
   - `P6 <= C7`: map `(0,0,2,2,4,4)` (maps non-edges of P6 to edges of the complement Cbar7 = C7^c)
   - `Cbar7 <= C5`: map `(0,2,0,2,4,1,3)`
   - `C5 <= C7`: map `(0,0,2,2,4)`
2. **Shared gate v7 reruns** on the Round-1 manifests (read-only inputs), captured here as
   `gate_v7_po1_P2-W04-CLOSEDWALK-FCC.json` and `gate_v7_po2_P2-W22-MS-QUAD-47.json`:
   - `P2-W04-CLOSEDWALK-FCC`: `passed=false`, failed exactly
     `gate0.monotonicity.P3_le_Kbar_2`, `gate0.monotonicity.C4_le_Kbar_2`,
     `gate0.monotonicity.P6_le_Kbar_3`, `gate0.monotonicity.P6_le_C7`.
     Observed: P3=2.43698>2=Kbar_2; C4=2.06851>2; P6=3.37372>3=Kbar_3; P6=3.37372>3.27860=C7.
   - `P2-W22-MS-QUAD-47`: `passed=false`, failed exactly
     `gate0.monotonicity.P6_le_Kbar_3`. Observed: P6=201/61=3.295081967>3=Kbar_3.
   These failures independently refute both candidates as Vrana spectral points before any closure or
   submultiplicativity question.
3. **Additional independent PO-1 refutation:** the explicit tensor-closure counterexample on
   `C7 ⊠ C7` in `../po1_closedwalk_fcc/contrib/p1a-addcomb/` (b ∈ C(C7), b⊗b has weight
   `4W²−8W+5 = 1+4(W−1)² ≈ 1.01824017 > 1` on an independent 10-set). This is recorded/hashed in
   `output.json` under `additional_PO1_tensor_closure_counterexample`.

## Files

- `verify_refutations.py` — deterministic, offline, stdlib-only; exits 0.
- `output.json` — exact captured stdout.
- `gate_v7_po1_P2-W04-CLOSEDWALK-FCC.json`, `gate_v7_po2_P2-W22-MS-QUAD-47.json` — shared gate v7 runs.
- `README.md`, `submission.json`.

No Round-1 file was modified; no commit was made.
