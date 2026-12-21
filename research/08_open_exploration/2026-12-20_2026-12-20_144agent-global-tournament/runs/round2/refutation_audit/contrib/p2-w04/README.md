# p2-w04 — independent refutation-audit reproduction (PO-1 / gate v7)

**Agent:** `p2-w04` (PO-1 lead) · **Verdict:** `refuted`.

Independent, self-contained reproduction (no imports of any other evaluator; no Round-1 file modified) of the four gate-v7 co-homomorphism monotonicity failures of frozen `P2-W04-CLOSEDWALK-FCC`:

| Relation | hom on complements | required | observed candidate |
|---|---|---|---|
| `P3 <= Kbar_2` | `0->0, 2->1, 1->0` | φ(P3) ≤ 2 | **2.4369773604518072 > 2** |
| `C4 <= Kbar_2` | `0->0, 2->1; 1->0, 3->1` | φ(C4) ≤ 2 | **2.068510089292281 > 2** |
| `P6 <= Kbar_3` | `0->0, 1->0, 2->2, 3->2, 4->1, 5->1` | φ(P6) ≤ 3 | **3.373720863910995 > 3** |
| `P6 <= C7` | `0->0, 1->0, 2->4, 3->4, 4->2, 5->2` | φ(P6) ≤ φ(C7) | **3.373720863910995 > 3.278602262107158** |

Exact integer certificates: `21^223 > 729^100` (φ(P3)>2), `61^223 > 21^300` (φ(C4)>2). All four homomorphisms are checked edge-by-edge on the complement graphs in `output.json`.

**Files:** `script.py` (self-contained LP + exact certs), `output.json` (captured stdout), `submission.json`, `README.md`.

Reproduce: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json`.

Lead's full PO-1 refutation artifacts (C17 tensor counterexample, team audit, v7 shared-verifier recheck) remain in `runs/round2/po1_closedwalk_fcc/contrib/p2-w04/`.
