# Pod E — Phase 81 brief (goal round80; timeline solve-phase81, team board full): PRODUCT-ORDER optimization of CURRENT n27=n21 D7721⊕n6best (rank9,D84931,Rphi1.2437452145094772 identity block order); materialize D set84931 and search27-coordinate orders exhaustively single swaps/insertions/beam/SA/ILS, block interleavings; avoid frozen n21 order limitation; seek lower Rphi; exact D stays84931; also test few candidate orders for n33/n36 if cheap

Write ONLY under `runs/phase81/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## CURRENT n27 = n21 D7721 ⊕ n6best (Phase79 verified exact; identity block order)

n21 D7721 canonical RREF K7 (rank7,piv[0,1,2,3,4,7,11],bad0/823542,D7721):
`[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]`
n6best K2=[[1,0,3,4,6,2],[0,1,0,3,2,0]] rank2,piv[0,1],bad0/48,D11,Rphi .29684740434135826,R2 .17195478994956326,RJ .14589101945006488,Rfull .04817111107854677,HminusL .5880692707409045,Ea .? target .? Z?; line not needed.
n27 block diag K27 (rank9,pivots[0,1,2,3,4,7,11,21,22],hitting bad0 all7^9−1=40,353,606,D84931=7721×11):
rows1–7 = n21 rows + [0,0,0]; row8=[0^21,1,0,3,4,6,2]; row9=[0^21,0,1,0,3,2,0].
Identity block order Rphi Decimal80 **1.2437452145094772325434042297237070194669462092620277167148984092490606068025087** (float1.2437452145094772),R2 .7755337971462546,RJ .5620598867419434,Rfull−.4200042080601213,HminusL2.64631171833407,Ea9.265642064456992,target5.456190130131174,Cfull .006498486846214766,Z14.10193071756908. Order affects Rphi/R2/RJ; Rfull is permutation-invariant. Positive above n9 .429682791149.

## Task

Materialize D27 = D21×D6 exact (size84931) — can enumerate from RREF free vars/MITM or Cartesian product; D must stay exact size84931. Build fast order evaluator for n=27,D=84931 (C++ trie/vectorized if needed; reuse phase77/78/80 `order_eval`/w1/w2 scripts from members; compile within your member dir, clean/leave allowed only within current phase dirs). Search 27-coordinate orders:
- exhaustive one-move families: all adjacent swaps (26), transpositions C(27,2)=351, insertions (27×26=702 ordered, ≤702 unique), reversals C(27,2)=351; maybe block transpositions/3-cycles if cheap;
- block interleavings of n21 block (7 generator pivots? coordinate blocks length21 &6) and interleavings of groups/orderings; DO NOT freeze n21's internal order — reorder all27 coordinates;
- SA/ILS/beam/evolution over permutations; multi-start seeds; time budgets several minutes with checkpoint/archive; aim exhaustive single-move + many SA/beam evals.
Seek Rphi strictly below 1.2437452145094772 (Decimal below .12437452145094772325…); report exact best order, resulting permuted K/RREF, rank/hitting proof/D84931 and exact Rphi/R2/RJ/Rfull/H−L/Ea/target/Cfull/Z. D set should remain D27 under coordinate relabeling: K[:,order] or equivalent; Rphi order-dependent; R2/RJ order-dependent; Rfull order-invariant.
Also if cheap test a few candidate orders (e.g. block interleavings/SA seeds) for n33=n21⊕n12D153 (D1,181,313, identity Rphi1.5059860904577344) and n36=n21⊕n15D563 (D4,346,923, identity1.6343827662191055); do not let heavy n36 block main n27 search; report any lower order values.

## Deliverables

Root `runs/phase81/pod_e_entropy/PHASE81_RESULTS.md/json` etc; members README/submission/scripts/outputs. w1 materialize D27 + deep order search (C++ if needed); w2 independent D27/order search/beam/ILS/block interleavings; w3 baseline/D verification/theory + n33/n36 candidate orders if cheap; w5 PTC audit any new best. Report fresh seeds/order eval counts/best exact.
