# Phase-1 claim ledger — c7-t-w5

Status: proved / exact-check / prior-local / conditional / numerical / audit-finding / open.

| # | Claim | Status | Evidence |
|---|---|---|---|
| 1 | Three maximal 77-support sound families {3,5,7},{3,6,7},{5,6,7}: support 77 = 49 clique + 28 non-clique; sound via full Stage-34 twin-partition criterion; inclusion-maximal (full criterion); mode-permutation isomorphic | exact-check | `audit_phase1.json:families_77`; `audit_phase1.log` |
| 2 | w5 exact dominance point (F567): integer T LCM 529247470752, 64 nonzero, diag nonzero; `(A⊗B⊗C)T=den D4` over Q; maps-only Jacobian rank 64 mod 2 primes | exact-check | `exact_dominance_witness.json`; `audit_phase1.json:w5_dominance_witness` |
| 3 | lead dominance_lift (F357): rational T LCM 253562400, 64 nonzero, diag nonzero; exact `(A⊗B⊗C)T=D4` over Q; maps-only rank 64 mod 1000003 and 1000033 | exact-check | `audit_phase1.json:lead_dominance_lift` |
| 4 | Generic dominance: `Q(T)>=4` on nonempty Zariski-open dense subset of each 77 support space; `Q<4` locus contained in proper Zariski-closed subset; all three families by mode permutations | proved + exact witness | `OBSTRUCTION_P1.md` §2 |
| 5 | Caveat: T_cover / sparse T_4 have maps-only rank 40 (singular); dominance does not cover sparse escape tensors; holds over C/Q not small F_p; gives >=4 not >=7/2 | exact-check/caveat | `OBSTRUCTION_P1.md` §2; lead check |
| 6 | w4 77 enumeration audit: 3864 feasible D, structural defects 0, diag hist {0:2688,1:1064,2:112}; 3752 hyperedges sizes {2:112,3:952,4:2688}; 139 representative weights all valid; MILP min hitting set 36 on 70 offdiag; complement O size34 no E_D | exact-check (raw orbit enumeration not repeated) | `audit_phase1.json:w4_77_enum_audit` |
| 7 | Consequence: 77-fitting tensor with >=35 nonzero offdiag triples admits coordinate-weight `<4> <=_deg T`; escape supports <=34 nonzero offdiag (support<=41) | exact-check (MILP optimal) | §3; `hitting77.json` |
| 8 | w3 coordinate D4 certificates: 8/8 exact (`T\|_{W^3}` diagonal nonzero) ⇒ Q>=4 for those candidates | exact-check | `audit_phase1.json:w3_coordinate_D4_certificates` |
| 9 | w4 sparse P3 `T_4`: P3-fitting, ranks [7,7,4], exact `D4<=T_4`, `Q(T_4)=Q~(T_4)=4` | exact-check | `audit_phase1.json:w4_rank4_P3` |
| 10 | New: any tensor on true diagonals + one size-7 escape orbit ((x,x,x±1) or (x,x±1,x)) with nonzero diagonal has Q>=4 over any field | proved (hand) | `OBSTRUCTION_P1.md` §4 |
| 11 | No Q=3 witness found; no Q~<θ proof; Q~>=7/2 on a class not proved | open/status | `OBSTRUCTION_P1.md` §5 |
| 12 | Corrected maximality field: final `audit_phase1.json` has maximal true for all three families; previous transient false was a singleton-test-only bug, fixed to full Stage-34 criterion | audit-finding/corrected | `scripts/audit_phase1.py:twin_partition_ok_set`; final JSON |
