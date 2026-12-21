# Phase-2 claim ledger — c7-t-w5

| # | Claim | Status | Evidence |
|---|---|---|---|
| 1 | Retraction: `im(L_T)⊆im(J)` / combined=maps rank is only first-order necessary, NOT dominance; `generic_on_stratum_proved` false for all 16 sparse points | corrected/retracted | `OBSTRUCTION_P2.md` §0.1; `outputs/stratum_dominance_exact.json` |
| 2 | Krawczyk O34 validates only 36×36 square subsystem (36 of 64 rows; 20/56 vars fixed); under A=B symmetry 40 distinct equations; 36 selected orbits, 4 distinct unenforced; PodV unselected residual ~1e-6; O34 stays numeric-only | audit-finding/corrected | `OBSTRUCTION_P2.md` §0.2; `outputs/audit_O7_escape_krawczyk.json`; PodV `audit_krawczyk.json` |
| 3 | All 16 Phase-1 exact D4 certificates verified exactly over Q; exact Fraction ranks maps-only/L_T/combined computed | exact-check | `outputs/stratum_dominance_exact.json`; `scripts/verify_stratum_dominance.py` |
| 4 | 11 of 16 certificate supports are coordinate-sealed: every tensor in support stratum with nonzero diagonal has Q(T)>=4 (including all of T_cover = 4-clique block-diagonal support stratum) | proved + exact-check | `OBSTRUCTION_P2.md` §2; JSON `all_T_sealed_support_strata_via_coordinate` |
| 5 | Other 5 supports have block-ansatz certificates only at specific all-ones point; all-ones points have Q>=4 exact, no all-T claim | exact-check | JSON `block_ansatz_only_points` |
| 6 | O7: size 7 P3-offdiag; blocks all 35 coordinate 4-subsets W; inclusion-minimal; MILP min coordinate blocker = 7; escapes P3 (7952) & F357 (3752) hyperedges; lead block certificate exact D4 | exact-check | `outputs/audit_O7_escape_krawczyk.json:O7` |
| 7 | w4 escape77_milp: 31 supports, hist {31:1,32:1,33:5,34:24}; all escape-free and inclusion-maximal | exact-check | `outputs/audit_O7_escape_krawczyk.json:escape77_milp` |
| 8 | w4 hard sparse candidates: 7 P3 rank-(7,6,7)+4 rank-(7,7,7) with no coord/block cert; 77: 15/31 escape coord+block tests, four rank-(7,7,5); Koszul LBs T_Q4 7, O20 8, O34 9, O7 8, new rank5/6 8 | reported by w4; supports partly re-audited; ranks/Koszul not re-derived | `OBSTRUCTION_P2.md` §4 |
| 9 | w3 p2_o34_probe: symmetric numeric residual ~1e-16, rational round false; w2 block scan 8400/family found none; O34 numeric-only | numeric/audit | `OBSTRUCTION_P2.md` §4; w3/w2 JSONs |
| 10 | Rigorous lower bounds remaining: Phase1 generic full-77 Q>=4; 11 all-T coordinate strata; 16 exact points; T_Q4 Q=Q~=4; Phase0 size-7 orbit etc. No Q~>=7/2, no Q=3 witness, no Q~<theta/H<theta | proved/exact/ open | `OBSTRUCTION_P2.md` §5 |
| 11 | ML-P2 blocker unchanged in spirit: exact certificate/structural Q>=4 for remaining sparse escape supports (O34, hard P3/77 rank-drop) or sound T with Q(T)=3 & H(T)<theta | open | `OBSTRUCTION_P2.md` §5 |
| 12 | Phase-1 errata: full twin-partition maximality fixed (final maximal true); maps-only criterion; O34 numeric-only; S30 scope | corrected | `OBSTRUCTION_P2.md` §0.3; Phase1 audit JSON |
