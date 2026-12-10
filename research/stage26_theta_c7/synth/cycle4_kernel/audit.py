"""Compile and independently replay the concrete factor and side-book extension."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
BASE = 'Cycle4Factors'
APPROVED = {'propext', 'Classical.choice', 'Quot.sound'}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command, **kwargs):
    return subprocess.run(command, check=True, text=True, **kwargs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ['formalization', 'one_role_objects', 'ahmed', 'packet_dir', 'output', 'lean_bin', 'report']:
        parser.add_argument(key, type=Path)
    parser.add_argument('--factor-only', action='store_true', help='audit the relation, rectangles and general append theorem')
    parser.add_argument('--reuse-factor-report', type=Path,
                        help='reuse standalone checks only when source and object digests match')
    args = parser.parse_args()
    frozen, reuse, ahmed, packet, output, binary, report = (
        getattr(args, k).resolve() for k in vars(args) if k not in {'factor_only', 'reuse_factor_report'})
    output.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    run([sys.executable, HERE / 'prepare_factors.py', frozen, ahmed, packet, output])
    target = BASE + ('.Append' if args.factor_only else '.Complete')
    compiler = HERE.parent / 'kernel700/check_role_extension.py'
    run([sys.executable, compiler, frozen, output, binary, '--reuse-objects', reuse,
         '--target', target])
    sources = sorted((output / 'lean' / BASE).glob('*.lean'))
    if args.factor_only:
        sources = [p for p in sources if p.stem not in {'Complete','BookCounts','BookRole7','BookShared7','BookShared8'}]
    imports = {i for p in sources for i in re.findall(r'^import ([\w.]+)$', p.read_text(), re.M)
               if not i.startswith(BASE+'.')}
    env = dict(os.environ, PATH=str(binary)+os.pathsep+os.environ['PATH'], LEAN_NUM_THREADS='1')
    lake = run([binary/'lake', 'env', 'printenv', 'LEAN_PATH'], cwd=frozen, env=env,
               stdout=subprocess.PIPE).stdout.strip()
    roots = [reuse] + [(frozen/p).resolve() for p in lake.split(os.pathsep) if p]
    env['LEAN_PATH'] = os.pathsep.join(map(str,[output/'objects', *roots]))
    externals = {}
    for name in sorted(imports):
        rel = Path(*name.split('.')).with_suffix('.olean')
        obj = next(root/rel for root in roots if (root/rel).is_file())
        externals[name] = sha(obj)
    factor_inputs = json.loads((output/'factor-inputs.json').read_text())
    claims = ['realisation', 'factorIndependent', 'crossSound', 'allSizes', 'histMatches',
              'Physical.transformedRealisation', 'Physical.codeFarCard', 'separatesFromBook']
    for i in range(len(factor_inputs['rectangles'])):
        claims.extend(f'{p}{i}' for p in ['rectIndependent','rectSize','rectFarSize'])
    for b in ([] if args.factor_only else factor_inputs['sideBooks']):
        claims.extend(b['name']+'.'+p for p in ['separated', 'independent', 'size', 'farSize'])
    claims = [BASE+'.'+c for c in claims]
    assert len(claims) == len(set(claims))
    gate = output/'AuditClaims.lean'
    gate.write_text('import '+target+'\n'+'\n'.join('#print axioms '+c for c in claims)+'\n')
    checked = run([binary/'lean', '-j', '1', gate], cwd=output, env=env,
                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT).stdout
    (output/'audit-axioms.log').write_text(checked)
    inventory = {k:sorted(t.strip() for t in v.split(',')) for k,v in
                 re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]",checked)}
    if set(inventory) != set(claims) or any(set(a) != APPROVED for a in inventory.values()):
        raise ValueError(checked)
    compile_seconds = round(time.monotonic()-started,3)
    modules = [BASE+'.'+p.stem for p in sources]
    reused = []
    new_modules = list(modules)
    if args.reuse_factor_report is not None:
        if args.factor_only:
            raise ValueError('Factor-only audit cannot reuse its own release report')
        previous = json.loads(args.reuse_factor_report.read_text())
        assert previous['target'] == BASE+'.Append'
        for module in previous['standalone_modules']:
            rel = Path(*module.split('.'))
            assert module in modules
            assert sha(output/'lean'/rel.with_suffix('.lean')) == previous['sources_sha256'][rel.name+'.lean']
            assert sha(output/'objects'/rel.with_suffix('.olean')) == previous['objects_sha256'][module]
            reused.append(module)
            new_modules.remove(module)
        assert all(externals[k] == h for k,h in previous['external_imports_main_olean_sha256'].items())
    with (output/'standalone.log').open('w') as stream:
        run([binary/'leanchecker','-v',*new_modules], env=env, cwd=output,
            stdout=stream, stderr=subprocess.STDOUT)
    # '-' with no compile target is not sufficient evidence for a transitive proof.
    # Explicitly pass each newly introduced module to the standalone kernel above.
    print('All',len(modules),'new modules independently accepted by leanchecker.',flush=True)
    release = {
        'lean':run([binary/'lean','--version'],env=env,stdout=subprocess.PIPE).stdout.strip(),
        'target':target,
        'prepare_compile_and_axioms_seconds_with_existing_objects':compile_seconds,
        'standalone_seconds':round(time.monotonic()-started-compile_seconds,3),
        'sources_sha256':{p.name:sha(p) for p in sources},
        'objects_sha256':{m:sha(output/'objects'/Path(*m.split('.')).with_suffix('.olean')) for m in modules},
        'external_imports_main_olean_sha256':externals,
        'standalone_modules':modules,'freshly_replayed_modules':new_modules,'reused_modules':reused,
        'reused_report_sha256':sha(args.reuse_factor_report) if reused else None,
        'claims_transitive_axioms':inventory,
        'input_sha256':{name:sha(f) for name,f in {
            'ahmed-improved-books':ahmed/'data/improved-books.json',
            'frozen-mixed-certificate':frozen.parent/'updates/stage26-mixed/certificate.json',
            'frozen-physical-theorem-source':frozen/'FalsifaiC7/Mixed700/Physical.lean',
            **{p.stem:p for p in [packet/'cycle3_appended_rows.json',packet/'cycle3_physical_extension.json',
                                  packet/'cycle3_role_masks.json']}}.items()},
        'finite_data':{k:v for k,v in factor_inputs.items() if k!='sideBooks' or not args.factor_only},
    }
    report.write_text(json.dumps(release,indent=2)+'\n')


if __name__ == '__main__':
    main()
