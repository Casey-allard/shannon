"""Compile and standalone-check the remaining three cycle-3 physical books."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


HERE=Path(__file__).resolve().parent
BASE='Cycle5Books'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(argv, **kwargs):
    return subprocess.run(argv, check=True, text=True, **kwargs)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ('frozen','previous_objects','ahmed','sparks','packets','output','lean_bin','report'):
        parser.add_argument(n,type=Path)
    args=parser.parse_args()
    frozen,previous,ahmed,sparks,packets,out,binary,report=[getattr(args,n).resolve() for n in vars(args)]
    start=time.monotonic()
    run([sys.executable,'-B',HERE/'prepare.py',frozen,ahmed,sparks,packets,out])
    checker=HERE.parent/'kernel700/check_role_extension.py'
    run([sys.executable,'-B',checker,frozen,out,binary,'--reuse-objects',previous,'--target',BASE+'.Complete'])
    env=dict(os.environ,PATH=str(binary)+os.pathsep+os.environ['PATH'],LEAN_NUM_THREADS='1')
    path=run([binary/'lake','env','printenv','LEAN_PATH'],cwd=frozen,env=env,stdout=subprocess.PIPE).stdout.strip()
    external=[previous]+[(frozen/p).resolve() for p in path.split(os.pathsep) if p]
    env['LEAN_PATH']=os.pathsep.join(map(str,[out/'objects',*external]))
    pending=[BASE+'.Complete']; sources={}; externals={}
    while pending:
        m=pending.pop()
        if m in sources or m in externals:
            continue
        rel=Path(*m.split('.'))
        if not m.startswith(BASE+'.'):
            f=next(root/rel.with_suffix('.olean') for root in external if (root/rel.with_suffix('.olean')).exists())
            externals[m]=sha(f)
            continue
        f=out/'lean'/rel.with_suffix('.lean')
        sources[m]=sha(f)
        pending.extend(re.findall(r'^import ([\w.]+)$',f.read_text(),re.M))
    claims=[BASE+'.'+b+'.'+t for b in ['Shared9','Role7A','Role9'] for t in ['independent','size','farSize']]
    gate=out/'CheckAxioms.lean'
    gate.write_text('import '+BASE+'.Complete\n'+'\n'.join('#print axioms '+c for c in claims)+'\n')
    obs=run([binary/'lean','-j','1',gate],env=env,cwd=out,stdout=subprocess.PIPE).stdout
    inv={m:sorted(i.strip() for i in s.split(',')) for m,s in re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]+)\]",obs)}
    assert set(inv)==set(claims) and all(set(v)=={'Classical.choice','propext','Quot.sound'} for v in inv.values()),obs
    recheck=time.monotonic()
    (out/'axioms.log').write_text(obs)
    with (out/'standalone.log').open('w') as stream:
        run([binary/'leanchecker','-v',*sorted(sources)],env=env,cwd=out,stdout=stream,stderr=subprocess.STDOUT)
    replayed=re.findall(r'^replaying ([\w.]+)$',(out/'standalone.log').read_text(),re.M)
    assert sorted(replayed)==sorted(sources)
    release={'lean':run([binary/'lean','--version'],stdout=subprocess.PIPE).stdout.strip(),
        'target':BASE+'.Complete','preparation':json.loads((out/'preparation.json').read_text()),
        'transitive_axioms':inv,'standalone_replays':sorted(replayed),'source_sha256':sources,
        'object_sha256':{m:sha(out/'objects'/Path(*m.split('.')).with_suffix('.olean')) for m in sources},
        'external_olean_sha256':externals,
        'sources':{p.name:sha(p) for p in [HERE/'prepare.py',HERE/'Counts.lean',HERE/'Patch.lean']},
        'input_certificate_sha256':{p.name:sha(p) for p in [packets/'cycle3_appended_rows.json',
            packets/'cycle3_role_masks.json',packets/'cycle3_physical_extension.json',HERE.parent/'cycle4_kernel/side_books_report.json']},
        'standalone_seconds':round(time.monotonic()-recheck,3),'total_seconds':round(time.monotonic()-start,3)}
    report.write_text(json.dumps(release,indent=2)+'\n')
    print('Standalone physical book audit passed:',len(sources),'modules.',flush=True)


if __name__=='__main__':
    main()
