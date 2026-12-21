# Pod S — PHASE 5 RESULTS (task-74, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase5/pod_s_spectral/`. **Status:** Phase-5 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim promoted. Phase-0..4 inputs read-only.

**Target:** attack H3 for the level-2 Lasserre bound `ρ₂`:
`ρ₂(G⊠H) ≤ C ρ₂(G)ρ₂(H)` for all finite graphs, especially the Phase-4
threshold `C≤5/4` / `C<θ(Q_H)/4=1.3041886882` proposed to get
`F₂(Q_H)≤5<θ(Q_H)`. Known: H2 cohom-monotone proved; supermultiplicativity
`ρ₂(G⊠H)≥ρ₂(G)ρ₂(H)` proved; C=1 false (C5²: 5>4).

---

## 1. Bottom line

1. **Phase-4 conditional `C≤5/4 ⇒ F₂(Q)≤5<θ(Q)` is dead (numerically rigorous
   status qualified below).** The exact 21-point independent set in `Q²`
   (independently re-verified: 21 distinct, 210 pairs, 0 conflicts) gives
   `ρ₂(Q²)≥α(Q²)≥21`; H3 for `G=H=Q` implies `C≥21/ρ₂(Q)²`. With the
   Phase-4 numerical bound `ρ₂(Q)≤4.0065661`, `C≥1.30820158>θ(Q)/4=1.30418869`
   (and `C≥21/16=1.3125` if `ρ₂(Q)=4`). So H3 with `C≤5/4` (or any
   `C<1.3041887`) is impossible.
   **Rigor nuance:** `ρ₂(Q)≤4.00657` is a numerical rounded-dual residual
   bound (floating cosine blocks, PSD margin 8.24e-6, objective 4.00001,
   residual sum 0.006556), not an exact rational PSD certificate. Exact
   statement: `[ρ₂(Q)≥√(21/(5/4))=4.0987803] OR [H3 C≤5/4 fails]`; numerical
   SDP ~4.000000 strongly contradicts the first alternative, but a fully
   rigorous refutation of C≤5/4 needs an exact/interval certificate of
   `ρ₂(Q)<4.09878`. **H3 itself remains OPEN.**
2. **Proved general finite size-dependent H3 bound (w3):**
   ```
   ρ₂(G⊠H) ≤ C(G,H) ρ₂(G)ρ₂(H),
   C(G,H)=min( |V(G)|/ρ₂(G), |V(H)|/ρ₂(H) ) ≤ min(|V(G)|,|V(H)|).
   ```
   Proof by slice marginal pseudoexpectations (fix v∈H: ν_v(S)=μ(S×{v}) is
   feasible on G with objective ≤ρ₂(G); symmetrically fix u∈G; sum objectives
   O≤|H|ρ₂(G) and O≤|G|ρ₂(H)). This is a valid finite bound per pair, linear in
   vertex counts, but **not a universal constant**; tight for the single-fiber
   method (K_n gives n).
3. **Unbounded-ratio falsifier: NONE found.** Best rigorous (modulo numerical
   rho₂(Q) upper) lower bound from Q²: `C≥1.30820` (or `21/16=1.3125`
   conditional on ρ₂(Q)=4). w2 additionally reports Paley(13):
   `α(P13)=3`, `ρ₂(P13)=3.00000000006` (SCS), `θ(P13)=√13`,
   `α(P13²)=13` (HiGHS MILP), `ρ₂(P13²)=13` by sandwich `α≤ρ₂≤θ²=13`, giving
   `R(P13,P13)=13/9≈1.444444` (conservative `ρ₂(P13)≤3.01` gives ≥1.43486).
   **Status: w2 report; not independently re-certified in this round** (w4's
   MILP timed out; w5 audit predates). If accepted, best numerical lower bound
   is C≥~1.4444.
4. **Necessary condition for constant C (w3):** iterating H3 on a fixed graph:
   `ρ₂(G^n)≤C^{n-1}ρ₂(G)^n`; with `α(G^n)≤ρ₂(G^n)` and nth roots,
   **`Θ(G)≤Cρ₂(G)` for every G**, so `C≥sup_G Θ(G)/ρ₂(G)`. Any family with
   `Θ(G)/ρ₂(G)→∞` refutes every finite C. No such family found; observed
   ratios: C5 √5/2=1.118, C7 1.106, Q √21/ρ₂(Q)≥~1.1438, Paley13 √13/3=1.202,
   Mycielski complements θ/ρ₂ 1.118→1.319 (Θ unknown; α(M_k²)=5 gives only
   Θ≥√5), G27 θ/ρ₂=1.5 (Θ unknown).
5. **Small/structured data (w1,w4):** all 207 unlabeled graphs 2≤n≤6: exact
   α(G²) MILP, max α(G²)/α(G)²=1.25; all 1,326 pairs |V|≤5 max R=1.25;
   45 structured pairs max R=1.25 (C5×C5); C7 10/9, C9 1.125, C11 1.08;
   Kneser/Paley9/perfect theta-tight graphs R=1. Mycielski complements:
   α=2, ρ₂=2, α(M_k²)=5 (exact k≤3; Ramsey R(3,3)=6 bound gives ≤5 all k),
   R=5/4 constant despite θ growing. Random α=2 complements n=8,10,12:
   α(G²)∈{4,5}. No pair R>1.3125 in w4's table; w2's Paley13 is exception
   (reported, unaudited).
6. **Exact partial equality theorem (w1):** if θ(G)=ρ₂(G) and θ(H)=ρ₂(H)
   (e.g. theta-tight `θ=α=ρ₂`: perfect graphs, Kneser, C5²), then
   supermultiplicativity plus `ρ₂≤θ` gives
   `ρ₂(G⊠H)=ρ₂(G)ρ₂(H)`, i.e. `R(G,H)=1`.

## 2. Lower bounds on C (summary)

| Witness | Statement | Value | Status |
| --- | --- | --- | --- |
| C5² | `ρ₂(C5²)=5`, `ρ₂(C5)=2` | `C≥5/4=1.25` exact | proved (exact rational certs/sandwich) |
| Q² 21-set | `ρ₂(Q²)≥α(Q²)≥21`, `ρ₂(Q)≤4.00657` | `C≥21/4.00657²=1.308199` | exact given numerical SDP upper; `21/16=1.3125` if ρ₂(Q)=4 |
| Q³ | `α(Q³)≥84` | `C≥√(84/ρ₂(Q)³)=1.1428` (or 1.1456 if 4) | weaker exact/q |
| Paley13 | α(P13)=3, ρ₂(P13)≈3.00000000006, α(P13²)=13, ρ₂(P13²)=13 | `R=13/9≈1.44444`; conservative `ρ₂≤3.01` gives ≥1.43486 | w2-reported; not independently re-certified |
| C7² | α(C7²)=10 | 10/9 | verified |
| Mycielski comp | α=2,ρ₂=2,α(M_k²)=5 | 5/4 (constant) | w2 |

## 3. Proof of the dimension-dependent H3 bound (w3)

For a feasible level-2 pseudoexpectation μ on `G⊠H`, fix `v∈V(H)` and define
`ν_v(S)=μ(S×{v})` for independent `S⊆V(G)`, `|S|≤2` (and unions up to size4
as needed). If `S` is independent in G, `S×{v}` is independent in G⊠H (two
cells with distinct non-adjacent G-coordinates and same H-coordinate are
non-adjacent), and edge-containing unions stay edge-containing. Hence the
moment matrix of `ν_v` is a principal submatrix of μ's moment matrix, so `ν_v`
is a feasible degree-4 pseudoexpectation on G; its objective
`a_v=Σ_u μ({(u,v)})≤ρ₂(G)`. Symmetrically, for fixed `u∈V(G)`,
`η_u(T)=μ({u}×T)` is feasible on H with objective
`b_u=Σ_v μ({(u,v)})≤ρ₂(H)`. The μ objective
`O=Σ_{u,v} μ({(u,v)})=Σ_v a_v=Σ_u b_u`; hence
`O≤|V(H)|ρ₂(G)` and `O≤|V(G)|ρ₂(H)`. Dividing by `ρ₂(G)ρ₂(H)>0` yields
`R(G,H)≤min(|V(G)|/ρ₂(G), |V(H)|/ρ₂(H))`; `ρ₂≥α≥1` gives the last inequality. ∎

Consequences: valid H3 with `C(G,H)≤min(|G|,|H|)`; not a universal constant;
does not give Fekete/spectral-point closure or a Θ bound; for fixed bounded
size it is finite. Tight for the single-fiber method (`K_n,K_n` gives n).

## 4. Phase-4 conditional correction (recorded nuance)

Phase-4 `BLOCKER`/`PHASE4_RESULTS` proposed: H3 with `C<θ(Q)/4=1.3041886882`
(specifically C=5/4) ⇒ `F₂(Q)≤4C≤5<θ(Q)`. Phase 5 shows this condition is
inconsistent with Q² 21-set: if H3 holds, `C≥21/ρ₂(Q)²`; numerical
`ρ₂(Q)≤4.006566` gives `C≥1.308202>1.3041887`. Exact disjunction without a
certified upper bound: `[ρ₂(Q)≥√(21/(5/4))=4.0987803]` or `[H3 C≤5/4 fails]`.
Hence the Phase-4 conditional F₂(Q)≤5 route is dead practically/numerically;
rigorously it is dead if the numerical SDP upper bound is certified to exact/
interval tolerance (not done here; the bound is a rounded dual with floating
blocks). H3 with larger C (≥1.3082, or ≥13/9 if Paley13 certified) remains
open; F₂(Q)<θ(Q) could still be possible with larger C using n≥2 bounds but
no such proof exists. No Θ(C7) claim.

## 5. Remaining blockers (`BLOCKER.md`)

1. **Universal finite C for H3** — prove `∃C` independent of sizes, or find an
   unbounded-ratio family. Equivalent necessary condition:
   `C≥sup_G Θ(G)/ρ₂(G)`; candidate family Mycielski complements (ρ₂=2, θ grows)
   still gives only R=5/4 since α(M_k²)=5; no family with Θ/ρ₂→∞ known.
2. **Rigor of `ρ₂(Q)≤4.00657`** — replace numerical rounded-dual residual
   certificate by an exact/interval PSD certificate to rigorously kill C≤5/4
   (exact disjunction needs `ρ₂(Q)<4.0987803`).
3. **Paley13 verification** — independently certify `α(P13²)=13` (MILP witness
   + dual) and `ρ₂(P13)≤3.01` (or exact 3) to establish C≥~1.4349/1.4444.
4. **Constant H3 upper proof** — marginalization gives only size-dependent
   `C≤min(|G|/ρ₂(G),|H|/ρ₂(H))`; need a rounding/conditioning construction
   giving product objectives with universal loss.
5. **F₂(Q) after H3 correction** — with C≥1.3082, n=1 bound gives
   `F₂(Q)≤4C≥5.2328>θ(Q)=5.21675`; a proof of F₂(Q)<θ(Q) now needs n≥2
   finite-level/asymptotic analysis, not small-C H3.

## 6. Calibration and files

Calibration: C5 `α=2,θ=√5,ρ₂=2,ρ₂(C5²)=5`; C7 `α=3,θ=3.317667,ρ₂=3`;
G27 `α=6,θ=9,H_f=7`; Q `α=4,θ=5.21675475,ρ₂(Q)≈4`; Q² `α≥21`.
Files: `lead/(H3_STATUS_NOTES.md,scripts/verify_h3_bounds.py,outputs/h3_c_bounds.json)`,
`w1_h3_theory/`, `w2_unbounded_search/`, `w3_h3_upper/`, `w4_h3_cert/`,
`w5_h3_verify/`. Each member dir has README/submission/scripts/outputs.
**No finite-level number is claimed as a Θ(C7) bound.**
