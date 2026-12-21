# Round 2 report — Refutation audit — gate v7 co-homomorphism certificates (PO-1/PO-2 redirected)

**Pod:** pod3_globald · **tree:** c5f2cc0dd3e255de · **tasks:** r2-po1, r2-po2, r2-t4, reallocate, task-19  
**Generated (UTC):** 2026-12-21T00:33:51.907828+00:00  
**Agents:** 8 (p3-w04, p3-w05, p3-w07, p3-w09, p3-w10, p3-w11, p3-w13, p3-w16); complete: 8/8  
> Species-1 gate v6 passes are provisional finite-level numerical screen results; all-d proof is mandatory for survivor status. No Θ(C7) bound may be quoted unless an all-d proof is written and independently verified.

## Contributors

| agent | status | complete | candidate(s) | claim (truncated) |
|---|---|---|---|---|
| p3-w04 | computer-assisted (exact arithmetic) | Y | — | Independent exhaustive verification of the gate-v7 co-homomorphism order G <= H iff there exists a graph homomorphism bar(G) -> bar(H): P3 <= Kbar_2 is witnessed by bar(P3) edge {0,2} mapping to the bar(Kbar_2)=K2 edge { |
| p3-w05 | computer-assisted (exact arithmetic) | Y | — | Gate v7 uses the co-homomorphism (Vrana C3/P4) order: X <= Y iff there exists f: V(X) -> V(Y) mapping every pair of distinct non-adjacent vertices of X to a distinct non-adjacent pair of Y (equivalently a graph homomorph |
| p3-w07 | refuted | Y | — | Reproduced the P2-W04-CLOSEDWALK-FCC refutation under gate v7: fresh evaluator values are Kbar_2=2.0, Kbar_3=3.0, P3=2.4369773604518072, C4=2.068510089292281, P6=3.373720863910995, C7=3.278602262107158; gate v7 fails all |
| p3-w09 | refuted | Y | — | Under shared gate v7 (2026-12-20-v7), the frozen Round-1 candidate P2-W22-MS-QUAD-47 is refuted by the newly added Vrana co-homomorphism monotonicity check P6 <= Kbar_3. A fresh run of a byte-identical copy of its evalua |
| p3-w10 | proved (written proof) | Y | — | Logical audit of gate-v7: from the exhaustively verified complement homomorphisms P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3, P6<=C7 and Vrana-type co-homomorphism monotonicity, any spectral point must satisfy phi(P3)<=phi(Kbar_ |
| p3-w11 | computer-assisted (exact arithmetic) | Y | — | Gate v7 (checks/verify_candidate.py, sha256 428ac55187d00454b28110b98a46e638d3e57de164c382c2a1875ca41b5313d8) passes its bundled selftest 17/17 and adds exactly four Species-2 co-homomorphism monotonicity checks (P3<=Kba |
| p3-w13 | numerical | Y | — | Gate v7 adds four co-homomorphism checks only to _checks_species2; it has no semantic effect on Species-1 candidates, and the copied representative P3-BOHR-LINF still passes v7 (21/21, values identical). Among the 20 Rou |
| p3-w16 | refuted | Y | — | Adversarial rescue attempt and independent confirmation: gate v7's co-homomorphism refutations of P2-W04-CLOSEDWALK-FCC and P2-W22-MS-QUAD-47 are correct. Fresh v7 verifier runs exit 2 with passed=false: P2-W04 fails 4 m |

## Candidates (gate v6 evidence)

- none produced in this workstream by Pod-3 contributors


## Status tally

{
  "computer-assisted (exact arithmetic)": 3,
  "refuted": 3,
  "proved (written proof)": 1,
  "numerical": 1
}

## Paths

- Contributions: `runs/round2/refutation_audit/contrib/<agent>/`
- Aggregate JSON: `runs/round2/pod3_globald/ROUND2_REPORT.json`
- Round-1 artifacts remain frozen.
