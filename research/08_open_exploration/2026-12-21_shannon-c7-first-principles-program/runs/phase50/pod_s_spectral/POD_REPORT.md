# Pod S — POD_REPORT (Phase 50)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-219` |
| Phase | 50 — broad n12 R_phi scan over n9 bases/all343 shears + edits/orders/local moves |
| Write scope | `runs/phase50/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-50 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**No genuine Rphi below n12 record .5692533082091198 and no Rphi≤0 counterexample; no new record.** Best remains D141 Phase47 Rphi record **.5692533082091198** (R2 .341589235681, D141, Rfull−.047301849339), from prior phase; Phase50 searches did not improve it. w2 eval .5692533081966 differs by **1.25e−11 rounding noise**, not genuine. No R2≤0 in Phase50 (R2≤0 already known n12/n15 Phase46/47; their Rphi .631–.842 positive).

## w1 n9 base screen + multi-base all343 shears
Screen: **2405/2400 unique n9 hitting bases, 16.92 s**; best n9bestRphi Rphi .429682791149, R2 .261451487651, RJ .202629573137, D9=41; next random_phi r84/r127/r189/r214 Rphi **.449338067295008**, R2 .2532060010382162, RJ .227142230539, D9=33. All343 s∈F7³ on3 bases:
- **n9bestRphi D9=41: min Rphi .5821734541027817** s[0,0,0], R2 .3427026987401347, RJ .283880784226318, Rfull .03410676856809536, Ea 3.665535821364907, target 2.1584969752817176, Cfull .11162572511117327, D123; minR2 .27832965803957244 s[1,4,5] (Rphi .66832075708587); D12 range119–169.
- random r84/r127 D9=33: min Rphi **.6018287302486593** s0, R2 .33445721212686874, RJ .30839344162736926, Rfull .21067353325585336, Ea 3.2988874838282793, target 1.9425914798417112, Cfull .11610445567617998.
Other2397 bases not n12-sheared. No lower/no Rphi≤0. w1 docs fallback (outputs present).

## w4 independent exhaustive shear matrix (21,952 n12 evals, ~75s)
**All343 s ×8 hitting L3 lines ×8 n9 bases =21,952 n12 evaluations.**
- **Best Rphi .5821734541027817** — n9Rphibest, h3=(1,2,3), s[0,0,0], R2 .287143139921. Does NOT beat Phase47 record .5692533082091198; above n9 .429682791149.
- Best R2 shear family .04967530089528038 (n9base,h3,s[1,6,6]); above Phase46 negative-R2.
- Per-base best Rphi (all h3 line): n9Rphibest .582173454103; n9base .616756646360; n6bestR2+line .624269454536; n6orbit5+line .624269454536; n6star+line .625041982814; n6lead+line .625667454901; n6Rphimin+line .593694808683; shear(1,2)+line .629585777993.
No Rphi<.569253/no Rphi≤0/no R2≤0. w4 docs present.

## w2 local moves around D141 Rphi record
D141 ordered Kperm rows in w2 outputs; perm [0,1,8,4,5,3,6,7,2,9,10,11]; D141, rank4, hitting2400 bad0; **Rphi .5692533082091198, R2 .3415892356811643, RJ .26834323051312214, Rfull−.047301849339272284, Ea3.812281431596304, target2.2449099777066657, Cfull.11106850250167995** (w2 eval rounding1.25e−11).
**288 single-entry edits** (104 hitting) best Rphi stayed baseline; best R2 edit R2 .3279016816290796 but Rphi .6472661966181676 (worse), D125, rank4/hitting. Greedy multi-edit none; **66 coordinate swaps** after greedy best Rphi unchanged, identity optimal. Sign flips invariant; GL4 row ops K unchanged. No Rphi<target/no Rphi≤0. Docs present. Coverage gap: D141 underlying n9 base all343 not run by w2.

## w3 D141 structure/theory (complete)
D141, Z3.241831803464918, hist {0:1,3:4,4:2,5:6,6:10,7:14,8:32,9:32,10:22,11:14,12:4}; Ea3.8122814315963, target2.2449099777067, Cfull.11106850250168, Rfull−.04730184933927. **Ranks: rankK4, rank first9=4 (=k injective), rank last3=3 (full); MI(9|3)=(4+3−4)ln7=3ln7=5.837730447 maximal. D141 is not a 9+3 shear extension (those first9 rank3/line kernel,MI ln7/2ln7) and not a product (MI0): general non-block rank4 graph over4D first9 into all last3; high entanglement correlates with lower Rphi.**
- Identity order: R2 .348599872351, Rphi .573899143626, RJ .272202479484, Rfull−.047301849339; EC [.533201219,.559679249,.595989478,1,.563522366,.870575466,.924794925,1,1,1,1,1]; Elog2.593509423, Ephi2.818809121, gap.225299271.
- Perm order: R2 .341589235681, Rphi .569253308209, RJ .268343230513, Rfull−.047301849339; EC [.533201219,.559679249,.595346567,.561310722,.862438010,.941838808,1,1,1,1,1,1]; Elog2.586499213, Ephi2.814163286, gap.227664073.
- Per-level h=Ephi_i−Epnz_i·L identity: [.481944520,.467678798,.446547287,−.150012349,.473909191,−.001560461,−.093012914,−.228943355,−.227378138,−.259375307,−.185885778,−.150012349], sum=Rphi; deterministic forced-nonzero tail levels4,8–12 negative h offset by positive first3/5. Rphi/n12 .047437776 slightly below n9 .047742532 per symbol.
- **Rigorous Rphi≥R2; strict positive gap; equality iff conditional uniform on support a.s.** Rphi≤0 needs avg h≤0; negative-h tail exists but positive levels dominate; abstract deterministic cycles unweighted/unrealizable (Phase49). No structural lower bound relating n12 Rphi to n9 proved; no all-n proof.
- 200 random permutations best Rphi .593746>.569253, minR2 .255109 at Rphi .679; record order strongly optimized relative to random sample, not exhaustive12!. w3 docs present.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true** (updated with w1/w4): baseline remains best; w4 min .5821734541027817; w1 min .5821734541027817/.6018287302486593; w2 rounding noise flagged; no genuine Rphi<.5692533082091198/no Rphi≤0/no Phase50 R2≤0; semi-audit only (values from outputs/summaries, no full independent recomputation). w2/w3/w4/w5 docs present; w1 fallback. **Open:** no genuine lower/no≤0; other2397 bases n12 shears untested; D141 edits/swaps no improvement; order optimization not exhaustive; no structural lower bound/no all-n proof; float64 only; no exact/interval cert; no finite-only Θ claim; corridor unchanged.

Files: PHASE50_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_multi_base_shears/ (docs fallback),
w2_local_Rphi/, w3_Rphi_structure/, w4_independent_Rphi/, w5_phase50_audit/.
