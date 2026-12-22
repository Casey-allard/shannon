# c7-e-w3 — Phase 59: full 117649 F7^6 n21 shear family (Base1) theory; symmetry, D/Z facts, Rphi bounds/lowering

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-236`) |
| Phase-59 target | theory full117649 F7^6 shears Base1/D/Rphi bounds, symmetries, possible lowering; no overclaim; deliver promptly, do not block w1/w2 |
| Status | `partial` — **theory only**; full exact Rphi scan is w1/w2/w4. Base1 K18=n9C1²: rank6,D1681,R2 `.522902975303`,Rphi `.859365582298`; n21 K rows `[K18_i|s_i w]`+`[0^18|L]`, `s∈F7^6`=117649, `L=(1,2,3)`, `w=3^{-1}V=(5,5,2)`, `V=(1,1,6)`; s=0 product `D5043`, `Rphi1.011856245252`, `R2.604154186392`. Phase53 w3 exact convolution already enumerated D/Z for all117649: **D range4723–9873** (268 distinct), min4723 at `s=((3,5,0),(3,5,0))`, max9873 at `((0,0,3),(0,0,3))`, product D5043, **Z=7.832192218161 constant**. `s↔−s` symmetry exact (last-block sign flip; R2/Rphi/RJ/Rfull equal), canonical classes **58825**; Phase53 verified5 pairs maxdiff~1.8e−15. Block swap `(s1,s2)→(s2,s1)` preserves D/Z/Ea/target/Cfull/Rfull/H−L but is a coordinate permutation across sequential order, so **Rphi may change—do not quotient Rphi by block swap**; only sign symmetry is Rphi-invariant. Only general bounds `Rphi≥R2≥RJ`, `Rphi≥−target`, `Rphi≤H−L`; no monotonic D-size bound, no sharp lower bound/obstruction. Possible lowering via D-min shear/tails/target/order; no proof any shear/order beats s0 or n18 `.859365582298`/n9 `.429682791149`/0; all prior sampled≥s0 positive. **New absolute n21 product `.998936099358` =n12D141opt×n9C1 lies outside this Base1 shear family**; no claim full-family min beats it. No new Rphi eval/negative/partial claim; no Θ claim. |
| Corridor | unchanged; EOH out of scope. |

---

## 1. Family and prior exact D/Z facts (`scripts/01_full_family_theory.py` → `outputs/01_full_family_theory.json`)

Base1 `K18=n9C1×n9C1`: rank6, D1681, R2 `.522902975303`, Rphi `.859365582298`. n21 shear:
`K21` rows `[K18_i | s_i w]` (i=1..6) plus `[0^18 | L]`, `s∈F7^6` (**117649**), `L=(1,2,3)` hitting line, `w=3^{-1}V=(5,5,2)`, `V=(1,1,6)`, `D3={0,±V}`. Every shear rank7 hitting all823542 nonzero codewords structurally (first18 K18 hitting; tL hits). s=0 direct product gives D=3·1681=5043, Rphi `1.011856245252`, R2 `.604154186392`.

Phase53 w3 exact convolution over all117649 (D/Z only):
- D21 range **4723–9873**, 268 distinct values; min **4723** at `s=((3,5,0),(3,5,0))`; max **9873** at `((0,0,3),(0,0,3))`; product s0 D5043 is not min.
- **Z21=7.832192218161 constant** across all shears (float spread ~3e−15).
- No Rphi values from theory; full exact scan w1/w2/w4.

---

## 2. Symmetries

- **s↔−s exact:** last-block sign flip `d3→−d3` maps offsets/D(-s) to D(s); box/weights and every prefix collision invariant; `R2/Rphi/RJ/Rfull(s)=R2/Rphi/RJ/Rfull(−s)`. s=0 fixed ⇒ canonical classes `1+(117649−1)/2=**58825**`. Phase53 verified5 pairs maxdiff~1.8e−15; w1 may scan58825+mirror.
- **Block swap is not an Rphi symmetry:** `(s1,s2)→(s2,s1)` leaves D/Z (N_s=A_s1A_s2) and E[a], target, C_full, R_full, H−L invariant, but swaps the two 9-coordinate blocks, a coordinate permutation across sequential order; sequential R2/Rphi/RJ may change. Do not reduce canonical scan to unordered pairs unless each representative checked; only sign symmetry is safe for Rphi.

---

## 3. Rphi bounds and possible lowering; no overclaim

General bounds only: `Rphi≥R2≥RJ`, `Rphi≥−target`, `Rphi≤H−L`; no sharp positive lower bound, no obstruction theorem. Shear changes D profile (4723–9873), target `E[a]ln1/u`, conditional kernels; Z constant and no monotonic D-size→Rphi relation. Candidate lowering mechanisms: D-min shear at `s=((3,5,0),(3,5,0))` (D4723<product5043) may alter tails/target; non-product shear changes sequential collisions/phi; coordinate order changes R2/Rphi/RJ while invariants stay. No proof any shear or order beats s0 `1.011856245252`, n18 record `.859365582298`, n9 `.429682791149`, or zero; Phase53 sampled shears all ≥s0 and positive; full scan decides this finite family. Base1 s0 is above n18 record; Base2 s0 `1.018591375504` higher. **The new absolute n21 product record `.998936099358` (n12D141opt×n9C1) is outside this Base1 shear family**; this phase's full-family min need not beat it. No new Rphi evaluation/negative claim in theory member; w1/w2/w4 full results authoritative; no partial-as-final claim; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase59/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_full_family_theory.py` → `outputs/01_full_family_theory.json`, `outputs/01_run.log` | family/Base1 facts, prior D/Z range/Z constant, s↔−s and block-swap symmetry distinction, bounds/lowering/no-overclaim theory |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase53 synthesis/Phase53 w3 outputs, phase59 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Base1 family K21=[K18_i|s_iw]+[0|L], s∈F7^6=117649; s0 D5043,Rphi1.011856245252,R2.604154186392; every shear rank7 hitting | construction/prior verification | §1 |
| Prior exact D/Z all117649: D range4723–9873(268 values),min s=((3,5,0),(3,5,0)),max s=((0,0,3),(0,0,3)),product5043; Z constant7.832192218161 | Phase53 w3 exact convolution | §1 |
| s↔−s symmetry exact for R2/Rphi/RJ/Rfull; canonical58825; block swap preserves invariants but not Rphi | theory+Phase53 pair check | §2 |
| Bounds Rphi≥R2≥RJ,Rphi≥−target,Rphi≤H−L; no sharp lower/D monotonic; possible lowering heuristic; no proof/obstruction; new absolute n21 product .998936099358 outside family | theory/open | §3; blocker |
| Full117649 Rphi values/min/count below targets | **OPEN**, w1/w2/w4 | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
