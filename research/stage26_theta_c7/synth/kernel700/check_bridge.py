"""Check the capacity bridge against the built, pinned physical project's libraries."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess


HERE = Path(__file__).resolve().parent
REPOSITORY = HERE.parents[3]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('formalization', type=Path)
    parser.add_argument('lean_bin', type=Path)
    parser.add_argument('output', type=Path, help='separate writable directory for bridge artifacts')
    parser.add_argument('--endpoint', action='store_true', help='also import the completed physical release gate')
    parser.add_argument('--role-seven-objects', type=Path, help='compiled role-specific extension to check and transport')
    opts = parser.parse_args()
    output = opts.output.resolve()
    project = opts.formalization.resolve()
    binary = opts.lean_bin.resolve()
    env = dict(os.environ, PATH=str(binary) + os.pathsep + os.environ['PATH'])
    lean_path = subprocess.check_output([binary / 'lake', 'env', 'printenv', 'LEAN_PATH'],
                                        cwd=project, env=env, text=True).strip()
    roots = [str(output)]
    if opts.role_seven_objects:
        roots.append(str(opts.role_seven_objects.resolve()))
    env['LEAN_PATH'] = os.pathsep.join([*roots, lean_path])
    version = subprocess.check_output([binary / 'lean', '--version'], env=env, text=True).strip()
    if 'version 4.32.2,' not in version:
        raise ValueError(f'Unexpected Lean version {version}')
    print(version, flush=True)
    inputs = [('ShannonC7.Defs', REPOSITORY, None),
              ('CapacityBridge', HERE, 'ShannonC7.shannonCapacity_eq_shannonBounds')]
    if opts.endpoint:
        inputs.append(('RepositoryEndpoint', HERE, 'ShannonC7.mixed700_lower'))
    if opts.role_seven_objects:
        inputs.append(('RepositoryRoleSevenEndpoint', HERE, 'ShannonC7.mixed700_role_seven_lower'))
    source_digests = {}
    axioms = {}
    endpoints = {}
    physical_objects = {}
    for module, root, theorem in inputs:
        relative = Path(*module.split('.'))
        target = (output / relative).with_suffix('.olean')
        target.parent.mkdir(parents=True, exist_ok=True)
        source = (root / relative).with_suffix('.lean')
        raw = source.read_bytes()
        source_digests[str(source.relative_to(REPOSITORY))] = hashlib.sha256(raw).hexdigest()
        if module in ('RepositoryEndpoint', 'RepositoryRoleSevenEndpoint'):
            lower, = re.findall(r'\(([0-9]+\.[0-9]+) : ℝ\) < shannonCapacity \(SimpleGraph.cycleGraph 7\)', raw.decode())
            gate, = re.findall(r'^import ([\w.]+\.ReleaseGate)$', raw.decode(), re.M)
            logical = Path(*gate.split('.')).with_suffix('.olean')
            import_roots = [project / path for path in env['LEAN_PATH'].split(os.pathsep) if path]
            physical_object = next(root / logical for root in import_roots if (root / logical).is_file())
            physical_objects[gate] = hashlib.sha256(physical_object.read_bytes()).hexdigest()
            endpoints[theorem] = {'strict_lower_endpoint': lower,
                                  'capacity': 'ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)',
                                  'physical_release_module': gate}
        result = subprocess.run([binary / 'lean', '--root', root, '-o', target, source], env=env,
                                cwd=output, check=True, stdout=subprocess.PIPE, text=True)
        print(result.stdout, end='', flush=True)
        if theorem:
            pattern = re.escape(f"'{theorem}' depends on axioms: [") + r'([^\]]*)\]'
            inventories = re.findall(pattern, result.stdout)
            allowed = {'propext', 'Classical.choice', 'Quot.sound'}
            if not inventories or any({a.strip() for a in x.split(',')} != allowed for x in inventories):
                raise ValueError(f'Unexpected axiom inventory for {theorem}')
            axioms[theorem] = sorted(allowed)
    standalone = [module for module, _, _ in inputs]
    subprocess.run([binary / 'leanchecker', '-v', *standalone], env=env, cwd=output, check=True)
    report = {'lean': version, 'endpoints': endpoints, 'transitive_axioms': axioms,
              'standalone_kernel_replays': standalone, 'source_sha256': source_digests,
              'physical_release_objects_sha256': physical_objects}
    (output / 'bridge-report.json').write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
