# c7-e-w5 — Phase 24: independent B1 evaluator on P2; vertex/optimization audit; w3 p2 bug flagged

**Member:** `c7-e-w5` (Pod E, lead `c7-pod-e`).
**Timeline:** `tree-6be26c8968d658d3`, shared task `task-141` (phase 24).
**Harness status:** `PASS`, **5/5 checks** (`outputs/ptc_phase24_report.json/.txt`).
**Status:** `partial` — independent `B1=Σ_i(1−E C_i)−target` evaluator
matches known values and verifies phase-23 `LPvertex83` minimum
`.178777081` from stored EC/target. Hierarchy `B1≤B2≤R_J≤R2≤R_phi` verified.
Phase-24 searches find a **new numeric minimum B1 `.1703205176` at w2 LP_1**
(still positive; no negative/counterexample), improving the phase-23
`.17877708`; w4 min vertex `.171582642` at V125. **No exact/SOS/interval
proof and no certificate.** w3 fixed-p2 B1 is **wrong** (duplicated EC)
and flagged. No unconditional Θ claim; EOH out of scope.

---

## 0. Deliverables/run

`README.md`, `submission.json`, `scripts/{ptc_core,exact_cert,renyi_cert,phase24_harness}.py`,
`outputs/ptc_phase24_report.json/.txt`.
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/phase24_harness.py
```
Python 3.15.0, numpy 2.5.4, scipy 1.18.1. Writes only in this member dir.

Definitions: `q_i`, `C_i=Σq_i²`, `E C_i`, `z_i=1−E C_i`;
`target=μln(1/s)=2Λln(1/s)`; `B1=Σz_i−target`;
`B2=Σ(z_i+z_i²/2)−target`; `R_J=Σ−ln(E C_i)−target`;
`R2=ΣE[−ln C_i]−target`; `R_phi=ΣEφ(C_i)−target`;
`B1≤B2≤R_J≤R2≤R_phi≤H−L`.

---

## 1. Independent B1 values and hierarchy

| candidate | n,s | E C | B1 | B2 | R_J | R2 | R_phi |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| p1 | 1,u1 | [.709737] | .152402219 | .194528442 | .204999903 | .263963026 | .327956932 |
| **p1²** | 2,u1 | [.709737,.709737] | **.304804438** | .389056883 | .409999807 | .527926052 | .655913864 |
| **p2** | 2,u1 | [.739722,.850667] | **.181092201** | .226114669 | .234696531 | .311468746 | .431685351 |
| uniform n1 | 1,u1 | [.362994] | .327236333 | .530124693 | .703599411 | .703599411 | .739932891 |
| **uniform n2** | 2,u1 | [.362994,.362994] | **.654472666** | 1.060249386 | 1.407198822 | 1.407198822 | 1.479865782 |
| S20 | 2,s=.6 | [.803039,.880571] | **.163241744** | .189770421 | .193388709 | .262097522 | .359222727 |

- p2 `B1=.181092201` (z sum `.40961094` − target `.228518858`);
  p1² `.304804438`; uniform n2 `.654472666`; p1 `.152402219`;
  S20 s=.6 `.163241744`.
- All rows `B1≤B2≤R_J≤R2≤R_phi`; all B1 positive.

**Phase-23 LPvertex83 minimum (verified):** phase-23 w4 `p2_scan.json`
150 LP vertices; recomputing `B1=Σ(1−EC)−target` from its stored EC/target
gives **min `.178777081` at LPvertex83** (support24,
EC=[.64503877,.85512920], target=.321054944, R_J=.273892616,
B2=.252269592). LPvertex129 `.179495943`; LPvertex108 (=p2) `.181092201`.
p2 is not the B1 minimum (min-B1 vertex has larger R_J/B2 but lower B1).

---

## 2. Phase-24 member claim audit

- **w2 `01_p2_b1_search.json`:** 1488 points, 290 LP vertices, 115 edge
  pairs/575 edge points, 400 rays; `any_B1_le_0=False`; **new numeric minimum
  `B1=.1703205176` at LP_1 (support25)** (EC [.6639766,.84252001],
  target .323182866); p2 `.181092201`; S20 `.163241744`; slopes at p2 all
  positive `.8105–1.1238`; no negative/counterexample. This improves the
  phase-23 `.17877708` but remains strictly positive. Numeric/search only.
- **w4 `B1_search.json`:** 800 random LP vertices; `negative_B1=[]`;
  min vertex **`.171582642` at V125 support25**; 5 vertices B1≤p2; min mix
  `.248581728`, min ray `.186241073`; support histogram
  21:1,22:4,23:35,24:130,25:630; note explicitly "numeric/lab; random-objective
  LP vertices not exhaustive; no SOS/interval certificate." Positive only.
- **w3 `01_B1_structure.json` — BUG flagged:** its fixed p2 reports
  `B1=.292036566` with `EC=[.739722,.739722]`; true p2 is
  `EC=[.739722,.850667]`, `B1=.181092201`. p2 is asymmetric; w3's formula
  duplicated EC1 as EC2, so its p2 value and p2–uniform targeted segment
  (starting `.2920366`) are **wrong**; p1²/uniform match only because their
  two EC levels are equal. Therefore w3's "198 concave-like segments" and
  minima derived from the buggy fixed/segment values are not reliable for
  asymmetric points; no certificate/counterexample claim accepted.
- **w1:** no new B1 minimum below the above; inventory logged; its phase-23
  `LPvertex83` value verified.
- **No negative B1** found in w2 (1488 pts) or w4 (800 vertices/mixtures/rays)
  or our independent candidates; min numeric remains positive `.17032052`.
  **No SOS/interval/rational certificate** of B1≥0 on P2; vertex lists
  nonexhaustive. B1 is positive on all P2 samples; B1 fails at H (`−.037884`)
  and H×H (`−.075768`), which are not in P2; B2=B1+½Σz² flips those positive.
- No unconditional Θ claim; corridor unchanged
  `3.2588407547461085≤Θ≤3.3176672073940954`; EOH out of scope.

---

## 3. Provenance

Read-only: phase-24 brief, PHASE23 synthesis; phase-5 w1 n2_minimizers;
phase-0 pstar/W6; phase-23 w4 `p2_scan.json`; phase-24 w1 outputs, w2
`01_p2_b1_search`, w3 `01_B1_structure`, w4 `B1_search`. Writes only in this
member dir.
