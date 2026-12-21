# pod1-opspace — PO-1b lead audit (Round 2)

Workstream: `po1b_finite_poset` (task-14), tree `c5f2cc0dd3e255de`, lead `pod1-opspace`.
Assigned: `pod1-opspace`, `p1c-w1`, `p1c-w3`; support `p2-w04`.
Artifacts: `submission.json`, `script.py`, `output.json`, `stderr.txt`, this README.
Replay: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` (exit 0, no warnings).

## Object (round-1 `POD1C-FINITE-POSET-ANSATZ`)

`c = 0.30685`, `x = 1/c = 3.258921297050676`, `y = 7c = 2.14795`, `xy = 7`.

- `C(C7) = conv_down( TH(Cbar7) ∪ {c·1_7} )`
- `C(Cbar7) = TH(C7) ∩ {b ≥ 0 : Σ_v b_v ≤ 1/c}`
- `C(C5) = TH(Cbar5)`; `C(G) = TH(Gbar)` for the other minimal-poset graphs.

The round-1 candidate gave a 14-key value tuple passing gate v5/v6; Round-2 gate v7 also accepts it **42/42** (rerun logged in `../ROUND2_REPORT.md`; provisional only, never a proof). What is missing: a definition of `C(G)` for **all finite graphs** and a proof of the Vrana axioms (body validity, Kronecker closure `C(G)⊗C(H)⊆C(G⊠H)`, contravariance), or an explicit counterexample.

## What was checked here (all numerical / computer-assisted)

1. **theta-body tensor lemma (from p1c-w3, written proof).**
   `TH(Gbar) ⊗ TH(Hbar) ⊆ TH(overline{G⊠H}) ⊆ STAB(G⊠H)◦` for all graphs `G,H`
   (orthonormal representations `u_i⊗v_j`, handle `c⊗d`). Since
   `C(Cbar7)⊆TH(C7)=TH(overline{Cbar7})`, `C(C5)=TH(Cbar5)`, and the unmodified corners are theta bodies,
   every product whose two factors are unmodified theta corners is valid automatically.
   Apex² on `C7²`: `c²·α(C7²)=c²·10=0.941569225<1`.
2. **Direct co-homomorphisms `Cbar7 → C7`** (lead's independent check).
   Enumerated all homs `C7 → Cbar7` (equivalently co-homs `Cbar7→C7`): **15806 maps**, **344 distinct multiplicity vectors**.
   For each multiplicity vector `m`, solved `max_{b∈TH(Cbar7)} m·b` (GLS SDP):
   max = **3.0000000444** at multiplicity `(1,1,0,2,0,1,2)`, threshold `1/c = 3.2589212971`.
   Hence every `b∈C(C7)` pulls back into `C(Cbar7)` for these direct co-homs: **passes**.
   (Round-1 had only screened `Cbar7→C5`, `Cbar7→P6`, `Cbar7→C9/Pet`.)
3. **Product-validity search** (`C(G)⊗C(H) ⊆ STAB(G⊠H)◦`).
   Alternating maximum-weight-independent-set (MILP, HiGHS) / theta-support SDP search on 10 base pairs:
   `C5|C5, C5|C7, C5|Cbar7, C7|C7, C7|Cbar7, C7|P6, C9|Cbar7, Cbar7|Cbar7, Cbar7|P6, Pet|Cbar7`.
   Maxima are all `1.0000000` within **≤2.8e-8** (solver tolerance), none above `1+1e-5`.
   Independently, p1c-w3 screened all 11 base pairs with `|V(G⊠H)|≤49` and apex with each base graph
   (`C5:0.980864, Cbar7:1.0 tight, C7:0.946286, P6:0.920550, C9:0.934825, Pet:0.989197`), plus
   apex records on `C7^⊗n` (`d=5: 0.9983819`, tightest; all <1). **No product-validity violation found.**
4. **Disjoint-union / monotonicity screening** (Vrana S1/S2/S3).
   Enumerated all `G,H` that are disjoint unions of `≤4` base graphs from
   `{P3,C4,C5,P6,C7,Cbar7,C9,Pet,K1}` with `θ(G)≤θ(H)` and `φ(G)>φ(H)`:
   **22 candidate pairs**. All are co-hom-infeasible:
   - 19 by the chromatic obstruction `χ(\bar G) > χ(\bar H)` (join chromatic numbers add; complement chromatic values of the base graphs: `Cbar7→C7` contributes 3, `C5→Cbar5` 3, `C7→Cbar7` 4, `C9→Cbar9` 5, `Pet→JP` 5, `P6→3`, `P3/C4→2`, `K1→1`; `P3` and `C4` are co-hom-equivalent);
   - the 3 equal-chromatic classes are `Cbar7⊔C9` against `{P3,C4}⊔C5⊔C5`, `C5⊔C7⊔K1`, `C5⊔C5⊔K1⊔K1`; exact binary MILP for `hom(\bar G→\bar H)` (HiGHS) is **infeasible** for each class.
   No finite monotonicity witness `φ(G)>φ(H)` with `G≤H` was found.
5. **Other necessary conditions.**
   - `c ≤ 1/3` (`3c=0.92055≤1`) for `c1∈STAB(C7)◦`; `Cbar7` sum cut valid.
   - `C7^⊗n` apex validity against verified independent-set records (108,367,1109,3670,3686) and d=700 lower bound: all `<1`.
   - `Cbar7^3`: MILP gives `8 ≤ α(Cbar7^3) ≤ 9`; uniform tensor weight `≤9/(7c)^3=0.908176<1`.
   - `C7⊠Cbar7` is exactly on the validity boundary (supremum = 1 at the diagonal independent set), so any `c'>c` fails there.

## Verdict

The POD1C `c=0.30685` ansatz is **NOT refuted** by the screened product/Kronecker, co-homomorphism or disjoint-union tests, but it is also **NOT globalized**: no definition of `C(G)` for all finite graphs and no proof of Vrana closure/contravariance was produced. It remains a gate-only finite-poset diagnostic (gate v7 42/42 formal, provisional), **not a spectral point and not an upper bound on Θ(C7)**. Per the lead's Round-2 time-box, PO-1b is reported as blocked/open with no counterexample witness. No finite-poset monotonicity kill was found.

## Status vocabulary

- theta-body tensor lemma: proved (written proof, p1c-w3 — included in `../p1c-w3/README.md`).
- All screens, MWIS/SDP bounds, MILP infeasibility, gate rerun: computer-assisted numerical/exact-arithmetic evidence.
- The ansatz itself: conjecture-level / unproved; no candidate admitted.
