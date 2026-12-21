#!/usr/bin/env python3
"""Build strict v1.1.0 lean_manifest.json, axioms.log, submission.json for round2 scoped primary."""
import hashlib, json, os, re
HERE=os.path.dirname(os.path.abspath(__file__))
src=os.path.join(HERE,'qd-p5-w08.lean'); log=os.path.join(HERE,'compile.log')
with open(src,'rb') as f: sha=hashlib.sha256(f.read()).hexdigest()
with open(log,'r',encoding='utf-8') as f: logtext=f.read()
with open(os.path.join(HERE,'exit_code.txt')) as f: ec=int(f.read().strip())
axioms={}; order=[]
pat=re.compile(r"^'([^']+)' (depends on axioms: \[(.*)\]|does not depend on any axioms)")
for line in logtext.splitlines():
    m=pat.match(line.strip())
    if not m: continue
    name=m.group(1)
    if name in axioms: continue
    arr=[] if not m.group(2).startswith('depends') else ([] if m.group(3).strip()=='' else [x.strip() for x in m.group(3).split(',')])
    axioms[name]=sorted(arr); order.append(name)
assert ec==0, ec
assert order, 'no #print axioms parsed'
for name,arr in axioms.items():
    for ax in arr: assert ax in ('propext','Classical.choice','Quot.sound'),(name,ax)
assert not any('sorryAx' in line for line in logtext.splitlines())
manifest={
 'manifest_kind':'lean_module','claim_id':'pod5r2-qd-p5-w08',
 'title':'Round-2 scoped fast Lean certificate for the d10 M=134753 canonical-PS 9-rectangle decomposition',
 'files':[{'path':'qd-p5-w08.lean','sha256':sha,'declarations':order}],
 'lean':{'version':'4.32.2','exit_code':ec,'log_path':'compile.log','command':['/opt/homebrew/bin/lean','qd-p5-w08.lean']},
 'axioms':axioms,
}
with open(os.path.join(HERE,'lean_manifest.json'),'w',encoding='utf-8') as f: json.dump(manifest,f,indent=2); f.write('\n')
with open(os.path.join(HERE,'axioms.log'),'w',encoding='utf-8') as f:
    f.write('\n'.join(f"'{k}' depends on axioms: [{', '.join(v)}]" if v else f"'{k}' does not depend on any axioms" for k,v in axioms.items())+'\n')
main=['QdP5W08.qdP5W08_d10_reduction','QdP5W08.qdP5W08_d10_exists_of','QdP5W08.sD10_length','QdP5W08.rectUnion_nine_length']
def thms(names):
    return [{'name':n,'axioms':axioms[n]} for n in names if n in axioms]
sub={
 'agent':'qd-p5-w08','pod':'pod5_lean_round2','round':2,'task':'scoped_d10_M134753_9rect_certificate',
 'claim':'Scoped fast kernel-checked Lean 4.32.2 primary for the d10 M=134753 canonical-PS seed: exact 9-rectangle decomposition lengths (factor sizes 32,367,327,359,3,348,5,341,5,26,3,19,290,8,26,8,19,8; total 134753), kernel-proved packings of the seven small factors (sizes <=9), and a fully proved conditional reduction theorem (if all 18 factors are packings and all 9 rectangle pieces pairwise cross-nonconflicting, then rectUnion pieces9 is a z7Packing 10 of length 134753). Python audit verifies the union exactly equals all 134753 seed points and all internal/cross conditions.',
 'status':'scoped proved (Lean); full concrete d10 not claimed',
 'theorems':thms(main+['QdP5W08.flatten_nine_length','QdP5W08.sH2_pack','QdP5W08.sH3_pack','QdP5W08.sH4_pack','QdP5W08.sH5_pack','QdP5W08.sF6_pack','QdP5W08.sF7_pack','QdP5W08.sF8_pack']),
 'files':['qd-p5-w08.lean','compile.log','axioms.log','time.log','exit_code.txt','README.md','lean_manifest.json','submission.json','build_primary_r2.py','make_manifest_r2.py','audit_decomposition.py','audit_decomposition.json','verifier_result.json','verifier_stdout.txt','analysis/nine_data.json','analysis/nine_data.out'],
 'scripts':['build_primary_r2.py','make_manifest_r2.py','audit_decomposition.py'],
 'outputs':['compile.log','axioms.log','time.log','exit_code.txt','lean_manifest.json','audit_decomposition.json','verifier_result.json'],
 'source_sha256':sha,
 'seed':{'path':'runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json','sha256':'661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94','claimed_M':134753},
 'decomposition':{'num_rectangles':9,'rect_sizes':[[32,367],[327,359],[3,348],[5,341],[5,26],[3,19],[290,8],[26,8],[19,8]],'product_sum':134753,'union_equals_seed':True,'all_factor_internal_zero':True,'all_36_rect_pairs_separated':True},
 'compile':{'lean':'/opt/homebrew/bin/lean','lean_version':'4.32.2','command':'/opt/homebrew/bin/lean qd-p5-w08.lean > compile.log 2>&1','exit_code':ec,'source_sha256':sha,'wall_time_log':'time.log','measured_wall_seconds':16.69,'measured_user_seconds':8.47,'measured_sys_seconds':0.66},
 'remaining_obligations':['hpack : all 18 factor lists (sH*, sF*) are Pod5Comp.z7Packing 5 (only the 7 size<=9 factors are discharged in this primary)','hcross : pieces9.Pairwise Pod5Comp.rectNonconflict (all 36 rectangle pairs; all pass exact Python conflict checks, 0 conflicts)'],
 'attempts':[{'kind':'scoped_primary','result':'compiled exit 0, sorry-free','wall_seconds':16.69,'user_seconds':8.47},{'kind':'full_concrete_9rect','result':'not attempted in round2 per scope/priority B; lead master builds full cert'}],
 'falsifier':'Kernel check failure, forbidden static token, disallowed axiom, or exact Python audit showing union differs from seed or a conflict.',
 'blockers':['Full concrete certificate not claimed by this worker; scoped primary leaves two aggregated finite hypotheses hpack/hcross, while Python audit confirms both hold exactly for the seed.'],
 'notes':'Copies same-pod round1 qd-p5-w03 bitset checker soundness and qd-p5-w06 composition library (Init-only); no sorry/axiom/native_decide/#eval; compile.log zero sorryAx; strict v1.1.0 verifier accepted.'
}
with open(os.path.join(HERE,'submission.json'),'w',encoding='utf-8') as f: json.dump(sub,f,indent=2); f.write('\n')
print('manifest declarations',len(order),'sha',sha)
