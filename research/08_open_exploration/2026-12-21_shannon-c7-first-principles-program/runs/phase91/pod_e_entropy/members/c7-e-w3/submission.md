# c7-e-w3 Phase 91 submission (COMPLETE)

**All executed checks PASS 88/88**: baseline 42/42, order/interleaving 11/11, feasibility/guidance 6/6, propagation 29/29. No new n27 record; no lower R_phi≤0; corridor unchanged.

## Baseline n27 (independently verified)
K27=K18 D2069 ⊕ K_ORDER D47; rank9, RREF=K, piv[0,1,2,3,5,9,18,20,22]; full 40,353,606 nonzero hit scan bad0; D97243 by factor MITM + Cartesian + two direct full MITM splits (13/14,14/13) equal; D digest cd1f409f…36dd946 matches PodV w5. Exact Decimal220 Rphi 1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689…, R2 .663764922297322901…>0, RJ .458759679784670336…>0, Rfull −.490657790070623319…; direct full-D Decimal120 agrees additive <1e-105; matches Phase90 AUTH27 <1e-170.

## Order/interleaving
Exact n9 9! DP: identity global Rphi optimum, 120 ties. Exact grid DP over all 4,686,825 interleavings (190 states): min=max=additive (spread 2.4e-13), state costs factorize. 12 random full perms verify Rphi27=Rphi18+Rphi9 <1.2e-12. n18 heuristic: all 306 insertion moves (0 lower,72 ties), 153 transpositions (0 lower,36 ties), 6 fresh-seed SA ×1,800 steps: no lower; exact 18! not exhausted.

## Feasibility/guidance
Critical single-hit words: 476 n18 + 66 n9 (n27 total 542). Exact: single-entry edits feasible 1006 (358 inside-block, 648 cross-block); shears 2992/4212 feasible (1048 same-block,1944 cross-block); single-column replacements 83,351,744 feasible vectors; all 108 non-sign column scalings break hitting; ±1 sign scalings and all row GL(9,7)/row shears/row swaps are exact gauge ties. Heavy structural probe script prepared but NOT executed; no candidate claimed.

## Propagation & n57/n60 definitions
n48=n21⊕n27 (n21⊕n18⊕n9) rank16 D750813203 rank/piv additive unchanged; n51 unchanged; any lower n27 lowers n48 automatically by Δ. PodV ledger definitions: **n57=n21²⊕n15** (rank19,D33562592483,Rphi 2.581280576387224736359533788862168234480593472088…), **n60=n21²⊕n18** (rank20,D123341037029,Rphi 2.713944323996266582825927697286675651931207108336…). Both are newly recorded additive minima (no prior explicit records), NOT strict improvements, independent of n27; match PodV authoritative <1e-160. Brief guesses n30⊕n27=2.6049770882615693 (worse; n27-new threshold 1.2154174790023945) and n30²=2.7317261947696604 (worse) are not best. Other thresholds in outputs/04_propagation.json; n51 via n27+n24 requires n27_new<1.2133724344311798629; n60 via n27+n33 requires <1.2079582335385322.

**Limitations:** finite/search-only; no global or all-n proof; huge product D not materialized (factor kernels + direct-sum theorem + rank/pivots/K + samples); n57/n60 not prior records; heavy structural probes unexecuted.
