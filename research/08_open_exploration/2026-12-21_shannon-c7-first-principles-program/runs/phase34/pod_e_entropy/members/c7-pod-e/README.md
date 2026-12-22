# c7-pod-e — Phase 34 lead (n18 6D hitting-plane search: R2/Rphi positive, no drop below n9 .006290758767; n18 min R2 .012581517534)

**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-170` · **Phase:** 34 (goal round 33). Roster unchanged 6. Corridor unchanged; no unconditional Theta bound; EOH out of scope.

## What the lead did

1. Claimed task-170; created phase-34 dir + `PHASE34_BRIEF.md`; reactivated same five workers for n18 6D hitting K search via MITM D-trie.
2. w2 48 n18 planes (18 direct-sum bases+10 shears n9⊕n9+12 shears n9⊕n6⊕line+12 shears n6³; D1287–2197): no R2≤0/no Rphi≤0, no drop below n9 R2 .006290758767/global n9 Rphi min .429682791149. Min n18 R2 .012581517534 at n9best² D1521; min n18 Rphi .984583735418 at n6K*³ D1331. All shears above direct minima.
3. w1/w5 MITM split9+9 direct sums verified/additive: n9best² .012581517534/1.032863149578; n9 Rphi-best pair .522902975303/.859365582298; K*³ .092241323925/.984583735418; K6³ .570760419079/.986460151678; Hline^6 .487507266532/.914943977722; H−L 1.764207812223.
4. w3 PG(5,7)19608 points/117648 vectors; 2n=36 affine hyperplanes; dimension not monotone; corrections hyperplane count2n and Phase30 n6 orbit pairing (Rphi .843853625 corrected; R2 .028246190993 unchanged). w4 salvage docs perms40 min Rphi .973515619, >=50 shears min Rphi .961995953 at n9(K6+line)⊕n9(K*+line), min R2 unchanged .012581517534; no negative; killed deadline. w5 PTC PASS3/3 docs present.
5. Synthesized PHASE34_RESULTS.md/json, BLOCKER.md, LEDGER.md, ROSTER.json, POD_REPORT.md/json, outputs/lead_phase34_summary.json.

## Outcome

- **No n18 R2/Rphi≤0; no drop below n9; R2 fragile/Rphi robust; dimension not monotone; structured nonexhaustive search; no all-n proof; no R2/Rphi counterexample.**
- Missing full greedy F7^6 cover/exact cert/uniform proof. No invalid support-E L; no unconditional Theta bound; corridor unchanged.

## Files

`README.md`, `submission.json`, `outputs/lead_phase34_summary.json`. Root: `PHASE34_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, `PHASE34_BRIEF.md`.
