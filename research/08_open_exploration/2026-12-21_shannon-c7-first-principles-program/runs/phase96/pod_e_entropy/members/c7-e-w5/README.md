# c7-e-w5 — Phase 96 independent PTC audit — **PASS**

**Generated:** 2026-12-22T13:16:32Z. **Role:** p96-w5. **Pod:** pod_e_entropy.

**Write scope:** `runs/phase96/pod_e_entropy/members/c7-e-w5/` only. **Pinned python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Bottom line

**PASS** — independent factor audit 82/82, nested-F2 candidate audit 134/134, propagation 8/8. Independent rank1 (20 pairs) and multi-column U SA (8 pairs) searches found no lower candidate beyond the audited nested-F2 family. Corridor unchanged.

| Item | Independent verdict |
|---|---|
| factor / hitting / D / Z-constancy audit | PASS 82/82; exact Z(s) constant over all syndromes for n3,n6,n9,n12,n15,n18,n21 (K12 2401/2401, K21 823543/823543) |
| rank1 ℓ∈F7^nB exhaustive/SA (A=n21,n12; B=n3..n30) | 20 pairs; no lower than Phase95 records |
| multi-column U SA (A=n21 B=n9..n30, A=n12 B=n21) | 8 pairs; no lower candidate |
| w1 nested-F2 candidates (Phase95 records as B, single-col j) | **PASS 134/134; 9 candidates, 8 distinct n; all strictly lower than Phase95 records** |
| propagation with audited blocks | **PASS 8/8; 84 improved lengths** (all multiples of 3 in [45,300] except 48,51); Phase95 DP reproduced 100/100 |
| independent rank2+ bound (w2) | excludes rank2+ vs coord for all B except (A=n12,B=n21); no found improvement there |

## 1. Exact Z(s) constancy and mixture formula

For hitting K_A, Z_A(t)=Σ_{x∈C_A(t)}u^{wt(x)} is constant over all syndromes t. Verified by exact integer DP using u^3=2u^2+u-1: triples (a,b,c) with Z=a+bu+cu² are equal at all 7^r syndromes and match independent Decimal trie Z at prec230. Therefore for K_new=[[U,K_A],[K_B,0]] (y=B first, x=A last) and arbitrary U:

```
D_new = {(y,x): y in D_B, K_A x = -U y}
R_phi(new) = R_phi_B + Σ_y p_B(y) R_phi_A(-U y),  p_B(y)=u^{wt(y)}/Z_B
R2(new) = R2_B + Σ_y p_B(y) R2_A(-U y)
Ea(new) = Ea_B + Σ_y p_B(y) Ea_A(-U y)
C_full(new)=Σ_y p_B(y)^2 C_full_A(-U y)
```

Rank(K_new)=rA+rB and hitting holds for every U by the triangular factor proof. D size = Σ_{y∈D_B}|C_A(-Uy)|.

## 2. Audited nested-F2 records (strictly lower)

Construction: B = independently rebuilt Phase95 record, A ∈ {n21,n12}, U has a single nonzero column j: U[:,j]=-t_A. Nodes were built recursively from pinned factors (not from peer code); Phase95 records were rebuilt first and matched Phase95 R_phi at 200 digits and R2/R_J/R_full/C_full/Ea at 180 digits. Exact Decimal230:

| n | key16 | rank | D | R_phi (Decimal230, prefix) | delta vs Phase95 |
|---|---|---|---|---|---|
| 45 | `9019ab934afb0493` | 15 | 172312299 | `2.0458388268806996319480274017409063504029158931375522004428…` | `-0.00015166150799924978897267541…` |
| 54 | `23f970948833394f` | 18 | 8791677369 | `2.4507313918908053541860502578877181666386701980666563321297…` | `-0.00038773716496374384859185406…` |
| 57 | `ba696c9262bdc652` | 19 | 32345284499 | `2.5806834795243087768600445007105275292321092858280441586279…` | `-0.00030130196172610023420937659…` |
| 60 | `82ecdeb6caeed75b` | 20 | 118867596917 | `2.7133373236709108705246178883112955021366424804063494651392…` | `-0.00031120542416585303602989742…` |
| 63 | `5cca42191177a993` | 21 | 443581757513 | `2.8400864301790019131509299025945620108826344324050824450144…` | `-0.00031120542416585303602989742…` |
| 66 | `d08b8bbbc2b2c81a` | 22 | 1330745272539 | `2.9925770931326522371850500835872851727828809261993959309483…` | `-0.00015954391616660324705722201…` |
| 69 | `60ff6778b22d7c5e` | 23 | 5586777055099 | `3.1323026108876218489295918400978475121945984349934685597611…` | `-0.00007338763891250589713327352…` |
| 72 | `22df1d82ba765660` | 24 | 20466715513399 | `3.2588129997531830549848225572856006416519114733265286490666…` | `-0.00031210528144234246821457061…` |

Full exact R_phi/R2/R_J/R_full/Ea/target/Z/C_full strings and rank/pivots/keys are in `outputs/ptc_phase96_nested_audit.json`. The second n=54 candidate (B=n33,A=n21,j31) is `2.45080833796885001375…`, also strictly lower but worse than the best n54 = `2.45073139189080535418…` (B=n42,A=n12,j34).

## 3. Propagation (audited blocks)

Independent min-plus DP over base blocks {3,6,9,12,15,18,21,30}, the 8 Phase95 record blocks and the 8 distinct audited nested blocks. Pre-Phase95 DP reproduces 100/100 Phase95 old records; Phase95-final DP reproduces 100/100 `new_DP_records`. **84 lengths improved** relative to Phase95 final: every multiple of 3 in [45,300] except 48 and 51.

| n | composition | rank | D | R_phi (Decimal230, prefix) | delta |
|---|---|---|---|---|---|
| 45 | [45] | 15 | 172312299 | `2.04583882688069963194802740174090635040291589313755220044…` | `-0.000151661507999249788972675…` |
| 54 | [54] | 18 | 8791677369 | `2.45073139189080535418605025788771816663867019806665633212…` | `-0.000387737164963743848591854…` |
| 57 | [57] | 19 | 32345284499 | `2.58068347952430877686004450071052752923210928582804415862…` | `-0.000301301961726100234209376…` |
| 60 | [60] | 20 | 118867596917 | `2.71333732367091087052461788831129550213664248040634946513…` | `-0.000311205424165853036029897…` |
| 63 | [63] | 21 | 443581757513 | `2.84008643017900191315092990259456201088263443240508244501…` | `-0.000311205424165853036029897…` |
| 66 | [66] | 22 | 1330745272539 | `2.99257709313265223718505008358728517278288092619939593094…` | `-0.000159543916166603247057222…` |
| 69 | [69] | 23 | 5586777055099 | `3.13230261088762184892959184009784751219459843499346855976…` | `-0.000073387638912505897133273…` |
| 72 | [72] | 24 | 20466715513399 | `3.25881299975318305498482255728560064165191147332652864906…` | `-0.000312105281442342468214570…` |

All R2 additive values positive; full 84-length table in `outputs/ptc_phase96_propagation_audit.json`.

## 4. Independent searches and peer poll

- **Rank1:** 20 (B,A) pairs via exhaustive F7^{nB} for n3,n6 and multistart SA for n9..n30. All best values match the Phase95 records within float noise; no lower candidate. (`outputs/ptc_phase96_rank1_search.json`, log 02.)
- **Multi-column U:** SA on A=n21 × B∈{n9,n15,n18,n21,n24,n27,n30} and A=n12 × B=n21 using independently cross-checked full spectra (w1 vs w3 max diff 5.3e-15/2.2e-15). No lower candidate; best stays rank1. (`outputs/ptc_phase96_multicol_search.json`.)
- **Peer poll:** 66 peer files. w1 02_nested_coord (9 improvements) matches w2 03_nested_predict exactly (max float diff 0.0) and our exact values. w3 03_rank1_analysis: all pairs beats_coord/beats_record False. w2 04_bounds: rank2+ excluded vs coordinate for all B except (A=n12,B=n21); no improvement found there by our SA. `outputs/ptc_phase96_peer_poll_final.json`.

**Pending / not certified:** w1 `05_nested_closure.json` recursively applies F2 closure (floating only; its exact replay failed with float+Decimal TypeError) and claims further/lower records beyond the 9 one-step nested candidates (e.g. n66 = f2 n21 B=n45 j13, R≈2.9924254). Those were not audited; w1 `06_nested_candidates` did not finish exact Decimals and `07_pairwise_generalU` crashed. w3 `05_nested_verify` has its own R_full/C_full mismatch vs Phase95 and then crashed in materialize_D. Nested records were not re-run at Decimal300; D>1.3M records are proved structurally, not materialized.

## 5. Files

- `scripts/`: `p96_lib.py`, `p96_nodes.py`, `audit_lib.py`, `dec_fast.py`, `p95_lib.py`; `01_factor_audit.py`, `02_rank1_search.py`, `03_audit_candidates.py`, `04_multicol_search.py`, `05_nested_audit.py`, `06_propagate_phase96.py`, `07_poll_final.py`, `08_final_docs.py`.
- `outputs/`: `ptc_phase96_factor_audit.json`, `ptc_phase96_rank1_search.json`, `ptc_phase96_multicol_search.json`, `ptc_phase96_nested_audit.json`, `ptc_phase96_propagation_audit.json`, `ptc_phase96_peer_poll_final.json`, `ptc_phase96_coset_cache.json` plus logs.
