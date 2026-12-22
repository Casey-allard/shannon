# LEDGER (Phase 49) - Pod E, task-215

**Timeline:** tree-6be26c8968d658d3. **Lead:** c7-pod-e. **Roster:** unchanged6. Corridor unchanged. No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-49 results | Status |
| :--- | :--- | :--- | :--- |
| E1 | extraction all six | exact six Rphi minimizers: n6 .296847404341 D11, n9 C1 .429682791149 D41, n12 .569253308209 D141, n15 .726530195490 D451, n18 .859365582298 D1681, n21 1.011856245252 D5043. Patterns/transitions counts 5/7,13/23,28/59,16/29,13/24,14/26; global30 fine probability-pattern shapes (support1:1,support2:6,support3:23),75 transitions; no support≥4; all transitions inside union trivially. | extracted/reconstructed |
| C1 | four-pattern closure | FALSE exactly: n9 alone13 patterns,n12 28; patterns support1/2/3 not four states. Coarse support shapes singleton/adjacent±1/gap2±2/triple close empirically (w4 counts n9C1 218/4/6/15;n12A994/32/34/52); patterns not four-state (rounded6,6,14,11,25,16>4); shapes transition to multiple shapes. Support-shape closure != finite pattern/Markov/KKT closure. | exact four-pattern closure FALSE; coarse shape closure true |
| P1 | per-type phi | Σmass phi before target: support1 phi0 deterministic mass large (n6 mass3.83617); triple dominates >90%: n6 1.232611,n9 1.971019,n12 2.678312,n15 3.203630,n18 3.942038,n21 4.544566; support2 .106754,.167124,.135852,.273877,.334247,.334247. Shared symmetric triple p2=p3 dominant. Rphi=sumphi−target. | computed |
| T1 | w3 theory | Phase35 four normalized support shapes singleton,adjacent,gap2,triple; state includes probability/KKT parameters; support shape alone coarser; closure of shapes not sufficient for Markov/KKT; docs present. | theory partial |
| A1 | audit | w2/w3/w4 docs present; w1 output present docs missing; w5 PASS3/3 docs present. | partial |
| M1 | Missing | w5 audit; exact algebraic/rational shape closure proof; no Rphi<=0/lower-bound; no all-n proof; no unconditional Theta. | open |

## Verdict

All six minimizers extracted; 30 fine probability-pattern shapes/75 transitions; exact four-state pattern closure FALSE; coarse four support shapes close empirically (all support singleton/adjacent/gap2/triple, no counterexample), but patterns are not four-state and shapes have multiple outgoing shapes. Triples dominate phi; deterministic singletons phi0. w2/w3/w4 docs present,all w1-w5 docs present,w5 PASS3/3 docs present. No Rphi<=0/lower bound/all-n proof; corridor unchanged; EOH out of scope.
