"""Generate ROUND2_REPORT.md/json and README.md from Round2 inventory."""
import os, json
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
with open(os.path.join(ROOT, 'LEAN_INVENTORY.json')) as f: inv = json.load(f)
with open(os.path.join(ROOT, 'ROSTER.json')) as f: roster = json.load(f)
tot = inv['totals']; agents = {a['agent']: a for a in inv['agents']}

notes = {
 'qd-pod5': 'LEAD FULL d10 M=134753 kernel certificate: exact 9-rectangle decomposition S=⊔ RC_i×F_i; 9 class + 9 fiber bitset packing checks + 36 crossOK pair checks; generic rectPacking/rectCross/unionPacking/p5CrossFast_sound; 132 axiom-audited decls; compile exit 0 (real 201.47s/user 104.79s); verifier accepted.',
 'qd-p5-w01': 'Generic O(M) bucket checker + d=10 prefix-bucket instantiations + kernel-proved 9-point scoped subset of M=134753; full M=134753 not claimed; audit stats.',
 'qd-p5-w02': 'Scoped compiled component: five small d5 gadget factors + rectangle-count arithmetic; remaining candidate counts recorded (master pairs I 12185 + X 12165; 36 separations 13474 k=2 pairs); full d10 not claimed.',
 'qd-p5-w03': 'All 18 exact d5 factor sets of M=134753 kernel-proved packings (p5FastCheck by decide) + p5CrossFast soundness/symmetry + all 36 cross-free theorems; 99 decls; 27s real; verified.',
 'qd-p5-w04': 'Generic pairwise d10 checker soundness + first 8 points of M=134753 certified; d10 measurements (k=5..8 candidates 5.3M..29.4M; trie design 7,480 candidate pairs / 35,495 close evals); full not claimed.',
 'qd-p5-w05': 'Generic cross-trie extension soundness (trie_sep5 etc.) + exact d10 stats: 9-rect reconstruction; factor depth-3 leaf pairs 26,069; 36 separations 5,487 trie candidates vs 75,977 direct; full instantiation not claimed.',
 'qd-p5-w06': 'Round-2 composition library: n-ary rectangle-union theorem z7Packing_rectUnion_of_blocksSeparated (Pairwise blocksSeparated) + helpers/length; 64 theorems; verified with --rerun-lean.',
 'qd-p5-w07': 'Independent exact structure audit (490/490 checks): 9 classes, 9 fibers, 9 rectangles reconstruct all 134753, 18 packings, 36 separations, containments; Lean generic rectangleUnion/decomposition_packing theorems (32 decls; verified --rerun-lean).',
 'qd-p5-w08': 'Independent scoped Lean certificate for M=134753: exact 9-rectangle length 134753, small-factor packings, fully proved conditional reduction qdP5W08_d10_reduction; verified.',
 'qd-p5-w09': 'Independent full d10 M=134753 Lean attempt/pipeline; deliverables and honest scope recorded in submission (lead master is the verified full concrete certificate).',
 'qd-p5-w10': 'Compiled 512-point subset of d10 M=134753 via recursive prefix-trie checker; full-depth trie work 7,974,401 digit comparisons measured; 7-block decomposition (128881,2576,208,152,2576,208,152) audit; full not claimed; compiler extended rect mode.',
 'qd-p5-w11': 'Generic Bucket d k certificate format + scoped d10 M=134753 instantiation (N=32 points, k=7, 240 candidate pairs) kernel-proved; full-witness bucket counts (min 713,276 candidates at k=9; B² scan 17.76B) recorded; verified --rerun-lean.',
 'qd-p5-w12': 'Cyclic coverage extended to d=10 arbitrary prefix k≤10 + named k=1,3,5 theorems; generic coordinate/wrap canonical bucket-pair coverage; nine-fiber weight 134753/shortfall 340; verified --rerun-lean.',
 'qd-p5-w13': 'Exact rational matrix algebra extended for rational_farkas system/pairing; corrected VQ model binding/hash audit; readiness interface; verified.',
 'qd-p5-w14': 'Exact rational LDL/PSD + GramCert + farkas_sum_identity/farkas_contradiction/farkas_infeasible; farkas_to_lean.py compiler turning accepted rational_farkas exclusion manifest into standalone Lean cert; fixture end-to-end compiled; verified --rerun-lean.',
 'qd-p5-w15': 'Weighted rank-one sums + LDL factor PSD + exact Frobenius pairing + Farkas bridge; emit_lean_obligations.py tested on Pod6 weights/vectors and L/D fixtures; 113 decls; verified --rerun-lean.',
 'qd-p5-w16': 'General rational_farkas infeasibility semantics (B PSD blocks, L equations, free vars, y with S_b PSD via weights/vectors or LDL, stationarity, y.rhs<0) + kernel fixtures; fixture manifest accepted by verify_rational_farkas.py; verified --rerun-lean.',
 'qd-p5-w17': 'Executable exact-rational pivoting PSD checker retained + p5BlockPSD obligations + dense/sparse block embeddings; kernel fixtures incl. Pod4 exact PSD blocks 6x6/12x12 accepted and tampered/indefinite rejected; verifier 7/7 agreement; verified --rerun-lean.',
 'qd-p5-w18': 'Executable LDL/Gram checker retained + Frobenius bilinear nonneg + farkas_infeasible_of_ldl/_of_gram + multi-block fixture (3 equations, blocks 2/2/1, y.rhs=-1/2) accepted by verify_rational_farkas; bridge/emitter; verified --rerun-lean.',
 'qd-p5-w19': 'rational_farkas SDP semantics mapping + corrected VQ model-binding audit (hash/ordering/conventions); no pre-fix claims; verified.',
 'qd-p5-w20': 'Exact Q(zeta7) core carried forward + Vec7/Mat7 Hermitian/dot/outer/trace/hsInner/qform/sum7; rank-one effect PSD and hsInner self sum-of-squares; 139 decls audited; no new m11 claim; verified --rerun-lean.',
 'qd-p5-w21': 'Exact cyclic Q(zeta7) arithmetic readiness fixture (sum-zero 7-vector convolution ring + conjugation), Pod2 audit read-only (no exact m11 POVM; any_exact_m11_pass=false); 127 receipts; verified --rerun-lean.',
 'qd-p5-w22': 'Rational Schur-complement/Farkas bridge + concrete good/tampered rational_farkas fixtures; verifier good accepted and tampered rejected; 30-decl manifest verified --rerun-lean.',
 'qd-p5-w23': 'End-to-end manifest_to_lean.py compiler: verifies rational_farkas manifest, reconstructs y/S_b, emits standalone Lean obligations/proofs; 3-block 2-free-var fixture accepted by Pod6 verifier & compiled; 7 tampered variants rejected; POD1_VQ_HANDOFF.md documents corrected 32-block VQ handoff; verified --rerun-lean.',
}

mi = {
 'd10_M134753_full_kernel_certificate': {
   'status': 'KERNEL-PROVEN: lead Pod5LeadR2Master.lean (full concrete 134753-point d10 packing, 132 decls, verifier accepted)',
   'supporting': 'qd-p5-w03 certifies all 18 factor packings + 36 cross-free pairs independently; qd-p5-w07 independent structure audit 490/490 + generic theorem; qd-p5-w06 n-ary rect-union theorem; qd-p5-w08 scoped conditional; qd-p5-w10 512-point subset; qd-p5-w04/w05/w11 scoped/stats; w09 independent attempt recorded.',
   'scope': 'Verified intermediate record M=134753 (equal prior BPZ recovery; below baseline threshold 135093; no corridor move). No newer d10 record arrived during Round 2.'
 },
 'rational_farkas_psd_cholesky_verifier': {
   'status': 'READY/VERIFIED INTERFACE; NO produced Pod-1/Pod-2/Pod-4 rational dual or exact POVM existed to certify.',
   'pod1_status': 'Pod1 reports corrected VQ model is numerically FEASIBLE at p~1/49 (SCS p=0.02040740 vs dual bound +0.02040739; Pod2 independent p=0.02040828): no dual Y>=0 with D<=0, hence no rational Farkas certificate exists. Early +R sign-flipped VQ export was withdrawn and NOT certified. Corrected exact rational VQ dual-feasibility system exists at runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w10/outputs/vq_exact_package/vq_system.json (canonical system_sha256 8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3; 32 PSD blocks up to 96 + 44 1x1 lambda + 749 free y + 4958 equations; feasibility_primal orientation; diagnostic template only, no certificate).',
   'modules': ['w13 rational_farkas system/pairing core + VQ binding audit','w14 LDL/Gram PSD + farkas_contradiction/farkas_infeasible + farkas_to_lean.py compiler + compiled fixture','w15 weighted rank-one/LDL PSD + emit_lean_obligations.py','w16 general B-block/L-equation rational_farkas infeasibility semantics + verifier-accepted fixture','w17 pivoting exact PSD checker on dense/sparse blocks incl. Pod4 PSD blocks; 7/7 verifier agreement','w18 LDL/Gram bridge farkas_infeasible_of_ldl/_of_gram + verifier-accepted multi-block fixture + emitter','w19 SDP semantics + corrected VQ model binding audit','w20/w21 Q(zeta7) and POVM-gram readiness incl. Pod2 audit (no exact m11)','w22 Schur/Farkas bridge good+tampered fixtures','w23 end-to-end manifest_to_lean.py compiler + 3-block fixture + tampered rejection + POD1_VQ_HANDOFF'],
   'scope': 'Kernel proves exact rational checker soundness/compilers and concrete deterministic fixtures; no live VQ/m11 certificate exists, none claimed.'
 },
}
rep = {
 'pod':'pod5_lean','round':2,'task':'task-45','timeline_tree':'tree-a7e8c2de89848c9d',
 'campaign':'2026-12-21_144agent-quantum-decision-and-d10-breakthrough','headcount':len(inv['agents']),
 'summary': tot,
 'milestones': mi,
 'open_items': [
   'No rational Farkas/exclusion certificate existed in Round 2: corrected VQ SDP numerically feasible p~1/49; early +R sign-flipped VQ export withdrawn and not certified. Pod5 verifier/compiler interface is ready for a future rational dual (e.g. Round-3 M3 Gram localizer target).',
   'No exact m=11 POVM/cyclotomic certificate exists from Pod2 (any_exact_m11_pass=false); Q(zeta7) and POVM Gram readiness modules delivered only.',
   'No d10 witness larger than verified M=134753 was produced during Round 2; M=134753 is below baseline threshold 135093 (no corridor move). Generic bucket/cert compilers remain ready for any new Pod3 record.',
   'Lead manifest verification is a no-rerun pass over all delivered manifests; workers recorded --rerun-lean receipts in individual dirs where present.'
 ],
 'agent_notes': notes,
 'agent_rows': [{'agent': m['agent'], 'primary_module': agents[m['agent']]['primary_module'],
                 'declarations': agents[m['agent']]['declarations'],
                 'axiom_free': agents[m['agent']]['axiom_free'],
                 'axiom_union': agents[m['agent']]['axiom_union'],
                 'manifest_ok': agents[m['agent']]['manifest_ok'],
                 'complete': all(agents[m['agent']]['required'].values()) and agents[m['agent']]['primary_exists']}
                for m in roster['members']],
}
with open(os.path.join(ROOT,'ROUND2_REPORT.json'),'w') as f: json.dump(rep,f,indent=1)

md=[]
md.append('# Pod 5 Round-2 report — full d10 M=134753 kernel certificate & rational Farkas readiness\n')
md.append('Campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough` · tree `tree-a7e8c2de89848c9d` · shared task `task-45`\n')
md.append('## Executive summary\n')
md.append('- **Roster:** same 24 agents (lead `qd-pod5` + 23 existing workers), no new agents.')
md.append('- **Artifacts:** %d/24 complete dirs, %d/24 manifests verified (lead no-rerun pass), %d declarations with `#print axioms` (%d axiom-free), axiom union `{%s}`, compile errors %d/warnings %d.' % (tot['complete_agents'], tot['manifests_verified'], tot['declarations_printed'], tot['axiom_free_declarations'], ', '.join(tot['axiom_union']), tot['compile_log_errors'], tot['compile_log_warnings']))
md.append('- **d10 M=134753: FULL KERNEL CERTIFICATE PASSED** — lead `Pod5LeadR2Master.lean` proves `QdLead.d10_M134753_exists` for all 134,753 points via exact 9-rectangle decomposition; strict verifier accepted (0 failed). Independent ingredients: w03 (all 18 factors + 36 cross-free bitset facts), w07 structure audit, w06 n-ary theorem, w08 scoped conditional, w10 512-point subset.')
md.append('- **Rational Farkas:** NO certificate candidate existed. Pod1 reports corrected VQ SDP numerically feasible at p≈1/49 (SCS 0.02040740); no dual Y⪰0 with D≤0. Early +R sign-flipped VQ export withdrawn and not certified. Pod5 delivered verified compilers/semantics/bridges (w13–w23) and concrete kernel-checked fixtures; ready for a future rational dual.')
md.append('- **Honest scope:** d10 M=134753 equals prior BPZ recovery and remains 340 below threshold 135093; no new record, no corridor move, no α*(C7⊠²) or Θ(C7) claim.\n')
md.append('## Milestones\n')
for k,v in mi.items():
    md.append('### `%s`\n' % k)
    for kk,vv in v.items(): md.append('- **%s:** %s' % (kk, vv))
    md.append('')
md.append('## Open items / blockers\n')
for x in rep['open_items']: md.append('- '+x)
md.append('')
md.append('## Agent summary\n')
md.append('| agent | primary module | decls | axioms | manifest verified | complete | note |')
md.append('|---|---|---:|---|---|---|---|')
for m in roster['members']:
    a=agents[m['agent']]
    md.append('| `%s` | `%s` | %d | %s | %s | %s | %s |' % (m['agent'],a['primary_module'],a['declarations'],', '.join(a['axiom_union']) if a['axiom_union'] else 'none',a['manifest_ok'],all(a['required'].values()) and a['primary_exists'],notes.get(m['agent'],'').replace('|','/')))
md.append('')
md.append('## Evidence files\n- `ROSTER.json`, `LEAN_INVENTORY.json/.md`, `ROUND2_REPORT.json/.md`, `tools/verify_all_r2.json/.txt`\n- `agents/<agent>/`: primary `.lean`, `compile.log`, `axioms.log`, `exit_code.txt`, strict `lean_manifest.json`, `README.md`, `submission.json`\n- `agents/qd-pod5/tools/`: `gen_lead_r2.py`, `certificate_data_M134753.json`, `verify_M134753.json`')
with open(os.path.join(ROOT,'ROUND2_REPORT.md'),'w') as f: f.write('\n'.join(md))
readme='''# Pod 5 Round-2 — d10 M=134753 full kernel certificate & rational Farkas readiness

Campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough` · shared task `task-45` · tree `tree-a7e8c2de89848c9d`.

- Same 24 roster (no new agents); all writes under `runs/round2/pod5_lean_round2/`.
- **FULL kernel certificate for d10 M=134753:** lead `agents/qd-pod5/Pod5LeadR2Master.lean` (exact 9-rectangle decomposition; verifier accepted). Independent ingredients from w03/w06/w07/w08/w10/w04/w05/w11 + w09 status recorded.
- **Rational Farkas:** no candidate dual existed (corrected VQ SDP numerically feasible p≈1/49; pre-fix +R export withdrawn). Readiness modules w13–w23 with exact rational LDL/Gram/Farkas semantics, compilers, Pod6-verifier-accepted fixtures and corrected VQ binding audit.
- Honest scope: M=134753 < 135093 threshold; no corridor move; no α*(C7⊠²) claim.

See `ROUND2_REPORT.md/json`, `LEAN_INVENTORY.md/json`, `ROSTER.json`, `agents/<name>/`.
'''
with open(os.path.join(ROOT,'README.md'),'w') as f: f.write(readme)
print('r2 report written', tot['complete_agents'], tot['manifests_verified'])
