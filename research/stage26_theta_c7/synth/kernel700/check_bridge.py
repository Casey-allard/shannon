"""Check the capacity bridge against the built, pinned physical project's libraries."""
import argparse
import os
from pathlib import Path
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
    for module, root, theorem in inputs:
        relative = Path(*module.split('.'))
        target = (output / relative).with_suffix('.olean')
        target.parent.mkdir(parents=True, exist_ok=True)
        source = (root / relative).with_suffix('.lean')
        result = subprocess.run([binary / 'lean', '--root', root, '-o', target, source], env=env,
                                cwd=output, check=True, stdout=subprocess.PIPE, text=True)
        print(result.stdout, end='', flush=True)
        if theorem and f"'{theorem}' depends on axioms: [propext, Classical.choice, Quot.sound]" not in result.stdout:
            raise ValueError(f'Unexpected axiom inventory for {theorem}')
    subprocess.run([binary / 'leanchecker', '-v', *(m for m,_,_ in inputs)], env=env, cwd=output, check=True)


if __name__ == '__main__':
    main()
