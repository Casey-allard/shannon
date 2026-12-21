# c7-v-w3 — Phase-1 independent adversarial audit of Pod T

**Auditor:** `c7-pod-v/c7-v-w3` · **tree** `tree-6be26c8968d658d3` · **shared task** `task-57`
**Target:** `runs/phase1/pod_t_tensor/` (lead `c7-pod-t`; workers `c7-t-w1..w5`)
**Write scope:** `runs/phase1/pod_v_verify/c7-v-w3/` only. Phase-0 dirs read-only.
**Pinned env:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`
**Machine-readable ledger:** [`submission.json`](submission.json) — 11 candidates, 9 errata/scope notes.

> ## FINAL VERDICT
> **No complete proof exists in Pod T phase 1.** No `Q~(T) < theta(C7) = 3.3176672073940954`,
> no restriction-monotone multiplicative normalised `H` with `H(T) < theta`, no `Q(T)=3`
> witness, and **no corridor movement** (`3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`).
> Pod T phase 1 is a valid **obstruction + lower-bound round**: it proves `Q(T) >= 4`
> (hence `H(T) >= 4 > theta` for every admissible `H`) on a dense generic subset of each
> 77-support space, on 16 explicit sparse/structured sound tensors, and on dense P3/77
> supports via monomial degenerations; the only concrete candidates left open are sparse
> escape tensors (notably the three `O34_allones`) and untested sparse/higher-order supports.

## 1. Deliverables audited

Root: `COMMON_BRIEF_P1.md`, `PHASE1_RESULTS.md` (13:36 rev), `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`.
Lead: `agents/c7-pod-t/{README.md,submission.json,scripts/*,outputs/*}`.
Workers (all with README/submission/scripts/outputs): `c7-t-w1` (77 families, arithmetic geometry, dominance verification), `c7-t-w2` (77 enumeration, sparse invariants), `c7-t-w3` (CVZ intervals, exact `D4<=T` certificates, all-`H` theorem), `c7-t-w4` (exact monomial classification, sparse tensors, `T_Q4`), `c7-t-w5` (obstruction theory/audit, dominance witnesses, size-7 orbit theorem).

## 2. Per-candidate verdicts (full details in `submission.json`)

| id | Pod T claim | independent verdict |
|---|---|---|
| P1-A1 | 3 maximal sound 77-support families `{3,5,7},{3,6,7},{5,6,7}` (each 77=49+14+14, mode-isomorphic); P3 not maximal | **VALID / EXACT** — reproduced by full twin-partition enumeration (7 sound subsets, 3 maximal); w1/w5 agree |
| P1-A2 | 77 monomial classification: 90,727 matchings / 3,346 orbits / 139 feasible reps / 3,864 D / 3,752 hyperedges / min hitting set **36/70**; ≥35 nonzero offdiag sealed at `≥4`; escape ≤34 | **VALID / COMPUTER-ASSISTED EXACT** — all 139 weights verified exact integral (0 violations), w4 set = w2 set, independent MILP hitting set = 36 for all 3 families, max escape 34. LP caveat: 3,207 infeasible orbit reps filtered only by floating HiGHS LP |
| P1-A3 | Generic `Q(T)>=4` on nonempty Zariski-open dense subset of each 77-support space via exact submersion points | **VALID / EXACT COMPUTER-ASSISTED** (corrected justification) — lead F357 & w5 F567 rational points independently verified: exact `D4<=T`, **maps-only** Jacobian rank 64 over Q. Original "full Jacobian rank 64" argument was insufficient/wrong; actual witnesses pass stronger test |
| P1-A4 | 16 explicit rational `D4<=T` certificates (13 + 3 `O20_extraheavy`) | **VALID / EXACT COMPUTER-ASSISTED** — I independently reconstructed all 16 tensors and verified `(A⊗B⊗C)T=D4` entrywise in `Fraction` arithmetic: **16/16 pass**, including lead minimal `O20` all-ones, random sparse P3/77 tensors, `T_cover`, `T_Q4` |
| P1-A5 | All-`H` seal theorem `H(T)>=Q~(T)>=Q(T)` for any M1–M3 functional | **VALID / PROVED FRAGMENT** — proof checked; no additivity/continuity needed; seals all `Q(T)>=4` tensors for every admissible `H`, additive or not |
| P1-A6 | `T_Q4`: ranks (7,7,4), exact `D4<=T`, `Q(T)=Q~(T)=4` exactly, tensor rank 7 | **VALID / EXACT**; precision: its 7 offdiag triples are clique triples (mask 7), so it is a sparse **clique** tensor, not non-clique P3 (w1 correctly notes this) |
| P1-B1 | Sparse escape invariants: `O34_allones` ranks (7,7,6)/(7,7,7)/(5,7,7); `O20` ranks (7,7,7); Koszul/entropy values; numeric `D4` residuals ~1e-16; no exact `Q>=4` for `O34_allones`; no `Q=3` witness | **VALID EXACT INVARIANTS + OPEN/NUMERIC** — ranks/entropies exact; `O34_allones` `Q>=4` remains **numeric only** (correctly not claimed exact by w3/w4/w5); different `O34` choices per family explain rank differences |
| P1-B2 | Size-7 orbit hand theorem: diag + one of four size-7 escape orbits ⇒ `Q(T)>=4` over every field | **VALID / PROVED** — checked proof: induced shift matrix is triangular with nonzero diagonal since a proper subset of C7 has no directed cycle; these orbits are clique-supported |
| P1-B3 | Certified CVZ intervals for 24 candidates (upper ≥4, none in window), `T_cover=4`, `T_w4∈[5.3061,5.8088]`; new `H` candidates fail M1/M2/M3 | **VALID NEGATIVE/CERTIFIED FRAGMENT** — read outputs; consistent with my exact ranks; no window value |
| P1-B4 | Arithmetic-geometry floors on sparse tensors: cut ranks ≥4, `Φ_cut≥4` all sound tensors/placements; equilateral values 5.808786 (`T_Q4`), 7.0 (lead O20), 6.6494 (`star_677`), 7.0 (77 all-ones); no evaluable non-cut geometric point below theta | **VALID NEGATIVE FRAGMENT** — analytic floor ≥4 exact; floating evaluations labelled; no positive candidate |
| P1-C1 | ML-P1 (updated blocker): need sound `Q(T)=3` with `Q~<theta`, or prove `Q~>=4` (or `Q>=4`) for all sound tensors | **OPEN / CORRECT NEGATIVE STATUS** — no such construction/proof in Pod T phase 1; no complete chain to `Theta(C7)<theta` |

## 3. What I independently reproduced (receipts in `outputs/`)

1. **77 monomial enumeration/hitting set** — `scripts/audit_enum77.py`, `outputs/audit_enum77.{out,json}`:
   - fresh implementation: 3,864 distinct D, identical to w2's `matchings77_357/367/567` sets; all valid 4-tuples in support with 4 distinct coordinates per mode; hist `{0:2688,1:1064,2:112}`.
   - all 139 w4 representative weights are **integral** and satisfy `w(D)=0`, `w(other)>=1` exactly (0 violations) → all 139 orbit reps have exact certificates.
   - independent hypergraph: 3,752 distinct hyperedges sizes `{2:112,3:952,4:2688}`; independent HiGHS MILP min hitting set = **36** for all three families; complement = 34. Confirms the "≥35 nonzero offdiag sealed" theorem and escape bound ≤34.
2. **Generic plain-subrank dominance** — `scripts/verify_w5_dominance.py`, `scripts/check_dominance_cert.py`, `outputs/verify_w5_dominance.out`, `outputs/audit_lead_dominance.out`:
   - w5 F567: independently solved `Lx=b` over Q from integer `A,B,C`; rational `x` reduces mod 1000003 to recorded `x_mod_p`; exact `(A⊗B⊗C)T_Q=D4`, diag nonzero, 64 nnz; maps-only Jacobian rank = 64 mod P at `T_Q`.
   - lead F357: `dominance_lift.json` gives exact rational `T0` (64 nnz, diag nonzero), exact `D4` image, maps-only Jacobian rank = 64 mod P (independently computed; not merely the combined rank printed by the lead script).
   - Hence the IFT hypothesis holds; mode permutations transfer to all three 77-support spaces. **Caveat/erratum:** the lead's `dominance_d4.py` docstring argument ("full Jacobian rank 64 ⇒ open dominance") is not valid in general (needs maps-only rank 64). T_cover and `T_Q4` have maps-only rank **40** (singular); they are not covered by dominance.
3. **16 exact `D4<=T` certificates** — `scripts/verify_w3_certs.py`, `outputs/verify_w3_certs.{out,json}`, `outputs/audit_w3_d4_certs.out`:
   - 13 from `p1_d4_certificates.json` + 3 `O20_extraheavy` from `p1_extend77.json`, all verified entrywise in exact `Fraction` arithmetic: diagonal 1, all off-diagonal 0. 16/16 pass. Includes lead minimal `O20` all-ones (27 nnz), so that previously numeric escape candidate is now **exactly sealed** `Q>=4`, `H>=4` for every admissible `H`.
   - I also independently verified phase-0 late `T_Q4`: `Q=Q~=4` exactly; support mask7 clique; maps-only rank 40.
4. **All-`H` theorem** — proof checked (no gap).
5. **Phase-1 artifacts total:** no `Q(T)=3` witness found anywhere; no `Q~<theta`; no `H(T)<theta`; no new upper bound below theta.

## 4. Errata / scope notes (full list in `submission.json`)

1. **`dominance_d4.py` docstring** — full Jacobian rank 64 is NOT sufficient for open dominance; only maps-only 64×84 rank 64 is. Lead & w5 actual witnesses pass maps-only rank 64, so the theorem stands; fix scripts/docstrings to report maps-only rank (`dominance_fast.py` returns only combined rank).
2. **`PHASE1_RESULTS.md` §1 item 7** — "All tested sparse candidates have exact `Q(T)>=4`" is **false/contradictory**: the three `O34_allones` are numeric-only (residual ~1e-16, no exact certificate; cf. §1.4/§1.6 and LEDGER P1-C3). Rephrase to "all except the three `O34_allones` (numeric only)".
3. **w2/w4 README staleness** — both say no exact rational `D4` maps were extracted for lead `O20`/other sparse candidates; w3's 16 exact certificates (independently verified) supersede this. Reconcile (w4 itself re-verified the lead O20 block certificate).
4. **w3 P1-W3-7 misleading citation** — generic dominance does not cover all-ones dense tensors (singular points); they are sealed by the 77 monomial theorem (≥35 nonzero offdiag), not by dominance.
5. **`O34` rank profiles** — w4's single F357 `O34` gives ranks permuted (7,7,6)/(7,6,7)/(6,7,7) across families; w2's independent F567 `O34` has (5,7,7). Different supports; quote which one.
6. **LP caveat** — 77 monomial enumeration: feasible side has exact integer weight certificates; infeasible 3,207 orbit reps are only LP-filtered (no exact Farkas certificates). Label accordingly.
7. **`T_Q4` / size-7 orbit tensors are clique-supported (mask 7)** — they fit P3 but do not use the 14 extra non-clique triples; do not cite them as non-clique P3 evidence.
8. **w5 maximality** — early singleton-only check printed `maximal False`; corrected at 13:33 to `True`; current outputs (`audit_phase1.log`, `OBSTRUCTION_P1.md`) agree with the exact maximal classification. Resolved.

## 5. Bottom line

- **Complete proof? NO.** No `Theta(C7) < theta`, no `Q~(T) < theta`, no `H(T) < theta`, no `Q(T)=3` tensor, no new corridor bound.
- **Accepted new exact fragments:** 3 maximal 77-support sound families; 77 monomial classification (90727/3346/139/3864/3752/min hitting 36, escape ≤34); generic `Q(T)>=4` dominance on Zariski-open dense subsets of each 77-support space (maps-only rank 64 witnesses); 16 exact rational `D4<=T` certificates (all verified); all-`H` seal theorem `H>=Q~>=Q`; `T_Q4` `Q=Q~=4`; size-7 orbit theorem; negative CVZ/cut-integral/entropy results.
- **Remaining live locus:** sparse `P3` escape (`<=20` nonzero offdiag), sparse 77 escape (`<=34` nonzero offdiag, notably three `O34_allones` numeric-only), higher-order sparse patterns, and a genuine `Q(T)=3` tensor with a certified `Q~<theta` (ML-P1). Nothing in Pod T phase 1 settles either branch.
