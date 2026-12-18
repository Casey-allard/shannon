"""Compile the current factor universe, check the theorem inventory and replay every new module."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


HERE=Path(__file__).resolve().parent


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def run(args,**kwargs):
    return subprocess.run(args,check=True,text=True,**kwargs)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('frozen','previous_objects','previous_physical','ahmed','sparks','work','lean_bin','report'):
        parser.add_argument(name,type=Path)
    a=parser.parse_args()
    fml,previous,prev_source,ahmed,sparks,work,bin,report=(getattr(a,n).resolve() for n in vars(a))
    work.mkdir(parents=True,exist_ok=True)
    inv=work/'current-inventory.json'
    run([sys.executable,'-B',HERE/'next_inventory.py',fml,ahmed,sparks,inv])
    run([sys.executable,'-B',HERE/'prepare_current_factors.py',fml,ahmed,inv,work])
    run([sys.executable,'-B',HERE/'current_relations.py',fml,ahmed,inv,work,'--previous-physical-source',prev_source])
    start=time.monotonic()
    target='Cycle5Atoms.Physical'
    run([sys.executable,'-B',HERE.parent/'kernel700/check_role_extension.py',fml,work,bin,
         '--reuse-objects',previous,'--target',target])
    env=dict(os.environ,PATH=str(bin)+os.pathsep+os.environ['PATH'],LEAN_NUM_THREADS='1')
    lp=run([bin/'lake','env','printenv','LEAN_PATH'],cwd=fml,env=env,stdout=subprocess.PIPE).stdout.strip()
    roots=[previous]+[(fml/v).resolve() for v in lp.split(os.pathsep) if v]
    env['LEAN_PATH']=os.pathsep.join(map(str,[work/'objects',*roots]))
    sources={}; external={}; tocheck=[target]
    while tocheck:
        module=tocheck.pop()
        if module in sources or module in external:continue
        rel=Path(*module.split('.'))
        source=work/'lean'/rel.with_suffix('.lean')
        if module.startswith('Cycle5Atoms.'):
            sources[module]=sha(source)
            tocheck.extend(re.findall(r'^import ([\w.]+)$',source.read_text(),re.M))
        else:
            obj=next(r/rel.with_suffix('.olean') for r in roots if (r/rel.with_suffix('.olean')).exists())
            external[module]=sha(obj)
    claims=['Cycle5Augmented.'+c for c in ('allSizes','histMatches','factorIndependent','crossSound','realisation',
        'Physical.transformedRealisation','Physical.transformedSize','Physical.rowHist','Physical.codeFarCard')]
    audit=work/'Axioms.lean'
    audit.write_text('import '+target+'\n'+'\n'.join('#print axioms '+c for c in claims)+'\n')
    obs=run([bin/'lean','-j','1',audit],cwd=work,env=env,stdout=subprocess.PIPE).stdout
    (work/'axioms.log').write_text(obs)
    axioms={c:sorted(t.strip() for t in v.split(',')) for c,v in re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]+)\]",obs)}
    assert set(axioms)==set(claims) and all(set(v)=={'Classical.choice','propext','Quot.sound'} for v in axioms.values()),obs
    replay=time.monotonic()
    # These modules already carry matching fingerprints and immutable imports.
    # Partition them into two standalone invocations; verify exact coverage.
    lanes=[[],[]]
    loads=[0,0]
    sizes={m:(work/'objects'/Path(*m.split('.')).with_suffix('.olean')).stat().st_size for m in sources}
    for m in sorted(sources,key=lambda n:(-sizes[n],n)):
        i=min(range(2),key=lambda j:loads[j])
        lanes[i].append(m)
        loads[i]+=sizes[m]
    def replay_lane(i):
        log=work/f'standalone-{i}.log'
        with log.open('w') as stream:
            run([bin/'leanchecker','-v',*lanes[i]],env=env,cwd=work,stdout=stream,stderr=subprocess.STDOUT)
        return log.read_text()
    with ThreadPoolExecutor(max_workers=2) as pool:
        output=''.join(pool.map(replay_lane,range(2)))
    (work/'standalone.log').write_text(output)
    actual=re.findall(r'^replaying ([\w.]+)$',output,re.M)
    assert sorted(actual)==sorted(sources)
    data=json.loads(inv.read_text())
    report.write_text(json.dumps({'target':target,'alphabet':110,'targetRoot':data['cycle5Root'],'inputSHA256':data['inputs'],
        'sources':sources,'externalImports':external,'objects':{m:sha(work/'objects'/Path(*m.split('.')).with_suffix('.olean')) for m in sources},
        'claims':axioms,'standaloneModules':sorted(actual),'standaloneLanes':lanes,'factors':json.loads((work/'preparation.json').read_text()),
        'separation':json.loads((work/'relation-preparation.json').read_text()),
        'standaloneSeconds':round(time.monotonic()-replay,3),'buildAndReplaySeconds':round(time.monotonic()-start,3),
        'lean':run([bin/'lean','--version'],stdout=subprocess.PIPE).stdout.strip()},indent=2)+'\n')


if __name__=='__main__':
    main()
