"""Kernel-check the six-book physical theorem in the repository's capacity convention."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
MODULE = 'RepositoryAppendedEndpoint'
THEOREM = 'ShannonC7.mixed700_appended_lower'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('formalization', 'lean_bin', 'output', 'objects'):
        parser.add_argument(key, type=Path)
    parser.add_argument('--reuse-objects', action='append', default=[], type=Path)
    args = parser.parse_args()
    project, binary = args.formalization.resolve(), args.lean_bin.resolve()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    # The bridge rechecks the unmodified repository definitions and the equality
    # with the external library against the same compiler and project dependencies.
    subprocess.run([sys.executable, '-IB', HERE.parent / 'kernel700/check_bridge.py',
                    project, binary, output], check=True)
    env = dict(os.environ, PATH=str(binary) + os.pathsep + os.environ['PATH'])
    inherited = subprocess.check_output([binary / 'lake', 'env', 'printenv', 'LEAN_PATH'],
                                        cwd=project, env=env, text=True).strip()
    roots = [output, args.objects.resolve(), *(p.resolve() for p in args.reuse_objects),
             *((project / p).resolve() for p in inherited.split(os.pathsep) if p)]
    env['LEAN_PATH'] = os.pathsep.join(map(str, roots))
    source = HERE / (MODULE + '.lean')
    result = subprocess.run([binary / 'lean', '--root', HERE, '-o', output / (MODULE + '.olean'),
                             source], env=env, cwd=output, check=True, text=True, stdout=subprocess.PIPE)
    approved = ['propext', 'Classical.choice', 'Quot.sound']
    expected = f"'{THEOREM}' depends on axioms: [" + ', '.join(approved) + ']'
    if result.stdout.strip() != expected:
        raise ValueError(result.stdout)
    print(result.stdout, end='', flush=True)
    subprocess.run([binary / 'leanchecker', '-v', MODULE], env=env, cwd=output, check=True)
    report = json.loads((output / 'bridge-report.json').read_bytes())
    report['endpoints'][THEOREM] = {
        'strict_lower_endpoint': '3.258840750512030026069398059684',
        'capacity': 'ShannonC7.shannonCapacity (SimpleGraph.cycleGraph 7)',
        'physical_release_module': 'Stage26AppendedPhysical.ReleaseGate',
    }
    report['transitive_axioms'][THEOREM] = sorted(approved)
    report['standalone_kernel_replays'].append(MODULE)
    report['source_sha256'][str(source.relative_to(HERE.parents[3]))] = sha256(source.read_bytes()).hexdigest()
    gate = args.objects / 'Stage26AppendedPhysical/ReleaseGate.olean'
    report['physical_release_objects_sha256']['Stage26AppendedPhysical.ReleaseGate'] = sha256(gate.read_bytes()).hexdigest()
    (output / 'appended-repository-report.json').write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
