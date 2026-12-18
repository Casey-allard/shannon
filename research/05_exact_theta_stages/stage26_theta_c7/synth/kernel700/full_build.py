"""Build and audit the generated mixed physical endpoint in its isolated project."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import time


def mathlib_roots(project):
    """Walk the two proof libraries to find the mathlib input modules actually used."""
    paths = {'FalsifaiC7': project, 'ShannonBounds': project / '.lake/packages/ShannonBounds'}
    pending = ['FalsifaiC7.Mixed700.ReleaseGate']
    seen, needed = set(), set()
    while pending:
        name = pending.pop()
        if name in seen:
            continue
        seen.add(name)
        package = name.split('.')[0]
        if package == 'Mathlib':
            needed.add(name)
        if package not in paths:
            continue
        file = paths[package].joinpath(*name.split('.')).with_suffix('.lean')
        pending.extend(re.findall(r'^(?:(?:public|private|meta)\s+)*import\s+([\w.]+)', file.read_text(), re.M))
    return sorted(needed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('project', type=Path, help='formalization directory emitted by prepare_physical.py')
    parser.add_argument('lean_bin', type=Path)
    parser.add_argument('--resume', action='store_true', help='reuse the initialized dependency checkout and downloaded cache')
    parser.add_argument('--source-only', action='store_true', help='build missing dependencies from source without fetching mathlib cache')
    args = parser.parse_args()
    fml = args.project.resolve()
    env = {**os.environ, 'MATHLIB_NO_CACHE_ON_UPDATE': '1', 'PATH': str(args.lean_bin.resolve()) + os.pathsep + os.environ['PATH']}
    def run(*cmd, capture=False):
        print(' '.join(map(str, cmd)), flush=True)
        p = subprocess.run(cmd, cwd=fml, env=env, check=True, text=True, stdout=subprocess.PIPE if capture else None,
                           stderr=subprocess.STDOUT if capture else None)
        return p.stdout
    started = time.monotonic()
    version = run('lean', '--version', capture=True).strip()
    if 'version 4.32.2,' not in version:
        raise ValueError(f'Expected Lean 4.32.2, found {version}')
    if not args.resume:
        run('lake', 'update')
    pin = run('git', '-C', '.lake/packages/ShannonBounds', 'rev-parse', 'HEAD', capture=True).strip()
    if pin != 'aa21eeb12b75b0413d3fa9fb4208b5d0bf2c4d65':
        raise ValueError(f'Unexpected ShannonBounds revision {pin}')
    if not args.source_only and not args.resume:
        run('lake', 'exe', 'cache', 'get', *mathlib_roots(fml))
    run('node', 'test_focused_axioms.cjs')
    run('bash', 'evidence/scalar_overlay_gate.sh')
    target = 'FalsifaiC7.Mixed700.ReleaseGate'
    run('lake', 'build', target)
    reports = run('lake', 'env', 'lean', 'FalsifaiC7/Mixed700/ReleaseGate.lean', capture=True)
    allowed = {'propext', 'Classical.choice', 'Quot.sound'}
    claims = ['FalsifaiC7.Mixed700.GeneratedDAG.c7LowerBound', 'FalsifaiC7.Mixed700.certifiedLowerBound']
    axioms = {}
    for claim in claims:
        matches = re.findall(re.escape("'" + claim + "' depends on axioms: [") + r'([^\]]*)\]', reports)
        if not matches or any({x.strip() for x in found.split(',')} != allowed for found in matches):
            raise ValueError(f'Unexpected or absent transitive axiom report for {claim}\n{reports}')
        axioms[claim] = sorted(allowed)
    standalone = ['FalsifaiC7.Mixed700.GeneratedDAG.Final', target]
    for module in standalone:
        run('lake', 'env', 'leanchecker', '-v', module)
    cert = json.loads((fml.parent / 'updates/stage26-mixed/certificate.json').read_text())
    record = {'lean': version, 'dimension': cert['dimension'], 'M': cert['M'], 'root': cert['root'],
              'seconds': round(time.monotonic()-started, 2), 'axioms': axioms, 'target': target, 'standaloneKernelReplays': standalone}
    (fml.parent / 'updates/stage26-mixed/kernel-release.json').write_text(json.dumps(record, indent=2) + '\n')
    print(reports)
    print(json.dumps(record))


if __name__ == '__main__':
    main()
