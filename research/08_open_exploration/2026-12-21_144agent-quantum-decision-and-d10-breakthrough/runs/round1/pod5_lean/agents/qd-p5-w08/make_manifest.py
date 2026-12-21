#!/usr/bin/env python3
"""Build strict v1.1.0 lean_manifest.json, axioms.log, submission.json from
the compiled qd-p5-w08.lean and compile.log."""
import hashlib, json, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(HERE, 'qd-p5-w08.lean')
log = os.path.join(HERE, 'compile.log')
with open(src, 'rb') as f: src_bytes = f.read()
sha = hashlib.sha256(src_bytes).hexdigest()
with open(log, 'r', encoding='utf-8') as f: logtext = f.read()
with open(os.path.join(HERE, 'exit_code.txt')) as f: ec = int(f.read().strip())

axioms = {}
order = []
pat = re.compile(r"^'([^']+)' (depends on axioms: \[(.*)\]|does not depend on any axioms)")
for line in logtext.splitlines():
    m = pat.match(line.strip())
    if not m: continue
    name = m.group(1)
    if name in axioms: continue
    if m.group(2).startswith('depends'):
        rest = m.group(3).strip()
        arr = [] if rest == '' else [x.strip() for x in rest.split(',')]
    else:
        arr = []
    axioms[name] = sorted(arr)
    order.append(name)
assert ec == 0, ec
assert order, 'no #print axioms parsed'
for name, arr in axioms.items():
    for ax in arr:
        assert ax in ('propext', 'Classical.choice', 'Quot.sound'), (name, ax)

manifest = {
  'manifest_kind': 'lean_module',
  'claim_id': 'pod5r1-qd-p5-w08',
  'title': 'Scoped fast-compiling five-rectangle reduction and small-factor certificate for the d10 M=134705 seed',
  'files': [{
     'path': 'qd-p5-w08.lean',
     'sha256': sha,
     'declarations': order,
  }],
  'lean': {
     'version': '4.32.2',
     'exit_code': ec,
     'log_path': 'compile.log',
     'command': ['/opt/homebrew/bin/lean', 'qd-p5-w08.lean'],
  },
  'axioms': axioms,
}
with open(os.path.join(HERE,'lean_manifest.json'),'w',encoding='utf-8') as f:
    json.dump(manifest, f, indent=2)
    f.write('\n')
with open(os.path.join(HERE,'axioms.log'),'w',encoding='utf-8') as f:
    f.write('\n'.join(f"'{k}' depends on axioms: [{', '.join(v)}]" if v else f"'{k}' does not depend on any axioms" for k,v in axioms.items()))
    f.write('\n')

# submission.json
main_names = ['QdP5W08.qdP5W08_d10_reduction', 'QdP5W08.sD10_length', 'QdP5W08.rectUnion_five_length']
def thms(names):
    out=[]
    for n in names:
        if n in axioms:
            out.append({'name': n, 'axioms': axioms[n]})
    return out
sub = {
  'agent': 'qd-p5-w08',
  'pod': 'pod5_lean',
  'round': 1,
  'task': 'scoped_d10_M134705_reduction_certificate',
  'claim': 'Fast compiled scoped primary: the exact five-rectangle factor lists for the d10 M=134705 seed have kernel-checked lengths (363,4,358,358,4,9,9), the small factors sE,sF,sG,sGp are kernel-proved packings, the small cross pairs sE-sG and sF-sGp are kernel-proved zero-conflict, and a kernel-proved conditional reduction theorem states that the remaining large factor-packing and cross-nonconflict hypotheses imply Pod5Comp.z7Packing 10 (rectUnion pieces) with length 134705. The exact Python audit verifies the five-rectangle union equals all 134705 seed points.',
  'status': 'scoped proved (Lean); full concrete d10 attempt not claimed',
  'theorems': thms(main_names + ['QdP5W08.sE_pack','QdP5W08.sF_pack','QdP5W08.sG_pack','QdP5W08.sGp_pack','QdP5W08.EG_cross','QdP5W08.FGp_cross']),
  'files': ['qd-p5-w08.lean','compile.log','axioms.log','time.log','exit_code.txt','README.md','lean_manifest.json','submission.json','build_primary.py','build_module.py','make_manifest.py','audit_decomposition.py','audit_decomposition.json','verifier_result.json','verifier_stdout.txt','analysis/full_d10_attempt.lean.txt'],
  'scripts': ['build_primary.py','build_module.py','make_manifest.py','audit_decomposition.py'],
  'outputs': ['compile.log','axioms.log','time.log','exit_code.txt','lean_manifest.json','audit_decomposition.json','verifier_result.json'],
  'source_sha256': sha,
  'decomposition': {
     'seed': 'seeds/d10_M134705.json',
     'seed_sha256': 'c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b',
     'rectangles': [['H','H'],['E','C1'],['B0','E'],['F','G'],['Gp','F']],
     'factor_sizes': {'H':363,'E':4,'C1':358,'B0':358,'F':4,'G':9,'Gp':9},
     'size_sum': 134705,
     'python_union_equals_seed': True,
  },
  'compile': {
     'lean': '/opt/homebrew/bin/lean',
     'lean_version': '4.32.2',
     'command': '/opt/homebrew/bin/lean qd-p5-w08.lean > compile.log 2>&1',
     'exit_code': ec,
     'source_sha256': sha,
     'wall_time_log': 'time.log',
     'wall_time_seconds': 1.37,
     'user_time_seconds': 3.51,
  },
  'remaining_obligations': [
     'Pod5Comp.z7Packing 5 sH', 'Pod5Comp.z7Packing 5 sC1', 'Pod5Comp.z7Packing 5 sB0',
     'cross sH-sE', 'cross sH-sF', 'cross sE-sB0', 'cross sC1-sG', 'cross sC1-sF', 'cross sB0-sGp'
  ],
  'full_attempt': {
     'file_preserved': 'analysis/full_d10_attempt.lean.txt',
     'module_bytes': 110008,
     'result': 'terminated exit 143 after 312.39 s wall (user 74.96 s, sys 49.42 s); no complete #print axioms output; not claimed',
     'note': 'Lead master and same-pod w09 independently kernel-certified full d10 M=134705; this agent stopped retrying the full 110KB module per wrap-up.'
  },
  'falsifier': 'A kernel-check failure of any claimed theorem, a static-scan forbidden token, non-allowed axiom, or exact Python audit showing the five-rectangle union differs from the seed point set.',
  'blockers': ['Full concrete 110KB module compile did not complete under load (exit 143 at 312s wall); it is not claimed here. The scoped reduction theorem is proved; its remaining concrete factor/cross hypotheses are recorded above and were independently discharged in the lead master and qd-p5-w09 certificates.'],
  'notes': 'Scoped primary reuses the same-pod qd-p5-w03 bitset checker definitions/soundness and qd-p5-w06 generic composition lemmas (Init-only), then adds the explicit factor lists, small kernel checks, lengths, and conditional reduction theorem. Confirmed exit 0, compile.log has zero sorryAx and only allowed axioms.',
}
with open(os.path.join(HERE,'submission.json'),'w',encoding='utf-8') as f:
    json.dump(sub, f, indent=2)
    f.write('\n')
print('manifest declarations', len(order), 'sha', sha)
