# Proof note — co-homomorphism refutation of `P2-W04-CLOSEDWALK-FCC` and `P2-W22-MS-QUAD-47`

**Author:** p3-w10 (Pod 3, `pod3_globald`), workstream `refutation_audit`  
**Scope:** logical audit of the gate-v7 (2026-12-20-v7) co-homomorphism refutation argument.  
**Status of this note:** proved (written proof), conditional only on the Vrana-type spectral-point axioms, the four complement-homomorphisms verified exhaustively below, and the candidates' own reported value tables. No new `Θ(C_7)` bound is produced.

## 1. Objects and axioms

Write `α(G)` for the independence number and `⊠` for the strong product. A
**Vrana-type upper-bound spectral point** on finite simple graphs is a map
`φ` assigning a finite real number to every finite simple graph such that:

- **(V) Validity (upper bound):** `φ(G) >= α(G)` for every `G`.
- **(M) Multiplicativity:** `φ(G ⊠ H) = φ(G) φ(H)` (at least the upper
  inequality `φ(G ⊠ H) <= φ(G) φ(H)` is required by the gate).
- **(C) Co-homomorphism monotonicity:** if `G <= H` in the co-homomorphism
  order, then `φ(G) <= φ(H)`.

Here `G <= H` means that there is a graph homomorphism from the complement
`\bar G` to the complement `\bar H` (edges of `\bar G` are mapped to edges of
`\bar H`). This order is the one used by gate v7; it is compatible with the
lower-bound anchor `α`: `G <= H ⇒ α(G) = ω(\bar G) <= ω(\bar H) = α(H)`.

The gate-v7 verifier (`checks/verify_candidate.py`, `GATE_VERSION =
"2026-12-20-v7"`) tests monotonicity in the direction

```
v[lower_key] <= v[upper_key] + 1e-12
```

on raw `φ` values (no `|V|` rescaling; a log transform would preserve the
order). The four new pairs are tested in the loop at
`checks/verify_candidate.py` lines 296–308.

## 2. Verified co-homomorphisms

All four maps below were checked exhaustively on every edge of the relevant
complement by `script.py` (`co_homomorphisms_verified` in `output.json`).

| relation `G <= H` | vertices of `G` | map `f: V(G) -> V(H)` | `\bar G` edges checked | `α(G)` | `α(H)` |
|---|---|---|---|---|---|
| `P3 <= Kbar_2` | `0-1-2` | `0->0, 1->0, 2->1` | 1 (`{0,2} -> {0,1}`) | 2 | 2 |
| `C4 <= Kbar_2` | `0-1-2-3-0` | `0,1,2,3 -> 0,0,1,1` | 2 (`{0,2},{1,3}`) | 2 | 2 |
| `P6 <= Kbar_3` | `0-1-2-3-4-5` | `0,0,1,1,2,2` | 10 (all `|i-j| >= 2`) | 3 | 3 |
| `P6 <= C7` | `0-1-2-3-4-5` | `0,0,4,4,2,2` | 10 (all `|i-j| >= 2`) | 3 | 3 |

Details:

- `\bar{Kbar_2} = K_2`; `\bar P3` has the single edge `{0,2}`, mapped to
  `{0,1}`.
- `\bar C4` is the two disjoint diagonals `{0,2}, {1,3}`; each maps to
  `{0,1}` in `K2`.
- `\bar P6` has the 10 edges `{i,j}` with `|i-j| >= 2`; under
  `0,0,1,1,2,2` they map to distinct vertices of `\bar{Kbar_3} = K3`.
- `\bar C7` has edges between pairs at cyclic distance `2,3,4`; the three
  image values `{0,4,2}` are pairwise at cyclic distances `4,2,2`, hence
  pairwise adjacent in `\bar C7`. Each of the 10 complement edges of `P6`
  maps to an edge of `\bar C7`.

Therefore axiom (C) forces, for any Vrana-type spectral point `φ`:

```
φ(P3) <= φ(Kbar_2),
φ(C4) <= φ(Kbar_2),
φ(P6) <= φ(Kbar_3),
φ(P6) <= φ(C7).
```

The lower-bound anchors are consistent with these directions: all four
relations have `α(G) <= α(H)` (in fact equality in each row).

## 3. Substitution of the reported values

### 3.1 `P2-W04-CLOSEDWALK-FCC` (frozen `output.json`)

Reported values: `φ(Kbar_2)=2.0`, `φ(Kbar_3)=3.0`, `φ(P3)=2.4369773604518072`,
`φ(C4)=2.068510089292281`, `φ(P6)=3.373720863910995`,
`φ(C7)=3.278602262107158`.

| forced inequality | left | right | left − right | result |
|---|---:|---:|---:|---|
| `φ(P3) <= φ(Kbar_2)` | 2.4369773604518072 | 2.0 | **+0.4369773604518072** | **FAIL** |
| `φ(C4) <= φ(Kbar_2)` | 2.068510089292281 | 2.0 | **+0.068510089292281** | **FAIL** |
| `φ(P6) <= φ(Kbar_3)` | 3.373720863910995 | 3.0 | **+0.373720863910995** | **FAIL** |
| `φ(P6) <= φ(C7)` | 3.373720863910995 | 3.278602262107158 | **+0.095118601803837** | **FAIL** |

All four new monotonicity checks fail; the violations are at least `0.0685`,
far above the gate tolerance `1e-12` and any float64 rounding. The two
pre-existing v6 monotonicity checks pass (`φ(Cbar7)=2.4062548822006633 <=
φ(C5)=2.5516105845956156 <= φ(C7)=3.278602262107158`), so the refutation is
specifically the four new small-graph co-homomorphisms.

### 3.2 `P2-W22-MS-QUAD-47` (exact rational table)

The manifest reports the table in exact rationals (and `output.json` matches
these to `1.8e-15`): `φ(Kbar_2)=2`, `φ(Kbar_3)=3`, `φ(P3)=2`, `φ(C4)=2`,
`φ(P6)=201/61`, `φ(C7)=201/61`.

| forced inequality | left | right | left − right | result |
|---|---:|---:|---:|---|
| `φ(P3) <= φ(Kbar_2)` | 2 | 2 | 0 | pass |
| `φ(C4) <= φ(Kbar_2)` | 2 | 2 | 0 | pass |
| `φ(P6) <= φ(Kbar_3)` | 201/61 | 3 = 183/61 | **+18/61 = 0.29508196721311475** | **FAIL** |
| `φ(P6) <= φ(C7)` | 201/61 | 201/61 | 0 | pass |

A single forced-inequality violation is enough to kill spectral-point status.
The exact rational violation is `18/61 > 0`.

## 4. Conclusion

Suppose `φ` is a Vrana-type spectral point (valid upper bound, strongly
multiplicative, co-homomorphism monotone) that restricts to the reported
values on the minimal poset. For `P2-W04-CLOSEDWALK-FCC`, the four inequalities
above give contradictory strict inequalities; for `P2-W22-MS-QUAD-47`, the
third gives `201/61 <= 3`, false. Hence:

> **No Vrana-type spectral point can restrict to either reported Round-1
> table. Both `P2-W04-CLOSEDWALK-FCC` and `P2-W22-MS-QUAD-47` are refuted as
> spectral points.**

The shared verifier rerun under gate v7 agrees: `P2-W04-CLOSEDWALK-FCC`
fails exactly the four checks `gate0.monotonicity.{P3_le_Kbar_2,
C4_le_Kbar_2, P6_le_Kbar_3, P6_le_C7}`; `P2-W22-MS-QUAD-47` fails exactly
`gate0.monotonicity.P6_le_Kbar_3` (see the two `gate_v7_*.json` files).

## 5. Loopholes and limitations (logical audit)

1. **They were never proved spectral points.** Both Round-1 objects were
   gate-only finite numeric tables; no global definition/closure/multiplicativity
   proof existed (see `SYNC_01.md` §1). The audit proves that the reported
   tables are not realizable as restrictions of any Vrana-type spectral point.
   It does not prove that no other spectral point exists, and it does not move
   the `Θ(C_7)` corridor. This is the correct reading of "refuted as spectral
   points": the provisional gate-only status is revoked, not upgraded.
2. **What survives as a finite value system?** As raw 14-key vectors both
   tables still pass the other gate-v7 checks; e.g. the legacy v6
   monotonicities and all lower-bound anchors hold. So they survive only as
   incomplete finite value assignments on the remaining keys, with no
   extension to a spectral point. Any repair would have to change the reported
   values (for `P2-W22`, `φ(P6)` would have to drop from `201/61` to at most
   `3`; for `P2-W04`, at least four entries would have to change), i.e. it
   would be a different candidate, not a proof of these manifests.
3. **The killed functions themselves also violate monotonicity, not merely
   their tables.** Both formulas are defined on all finite graphs and yield
   the reported values on the listed graphs; on the concrete pair
   `P6 <= Kbar_3` the formula gives `φ(P6) = 3.373720863910995` (W04) or
   `201/61` (W22) against `φ(Kbar_3)=3`. Hence the failure is on actual small
   graphs, not an extrapolation from missing data.
4. **Validity alone does not imply monotonicity.** A merely valid upper bound
   or a multiplicative formula can violate P4/co-hom monotonicity; such an
   object is not a Vrana spectral point and cannot enter Vrana's asymptotic
   sandwich. Conversely, co-hom monotonicity is not optional or a numerical
   artifact here: the four maps are explicit and exhaustively verified.
5. **Direction and normalization.** If one mistakenly used graph
   homomorphisms `G -> H` instead of complement co-homomorphisms `\bar G ->
   \bar H`, the order could reverse. The gate and this note use the
   complement order, verified above on all complement edges, with raw `φ` and
   an absolute tolerance `1e-12`. Log scalar functionals preserve the same
   direction, and no vertex-cardinality normalization is present.
6. **Numerical tolerance cannot rescue either table.** Minimum violation:
   `0.068510089292281` (W04), exact `18/61 ≈ 0.29508196721311475` (W22),
   against tolerance `1e-12`. The W22 table is exact rational; W04 margins are
   many orders of magnitude above float64 error.
7. **No new bound.** Neither the refutation nor the surviving finite keys
   establish an upper bound below `\vartheta(C_7)` or any new `Θ(C_7)` result.
   The corridor remains unchanged.
