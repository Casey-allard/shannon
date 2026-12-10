"""Regenerate and independently kernel-replay the exact arithmetic and terminal proofs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
GEOMETRY_SHA = '2bf618a46b1539257003129220ad598cf49be8c2b04f03df28d090b6ff22b08b'
EXPECTED = {
    'Mixed700.strictMass': [], 'Mixed700.strictRootBracket': [], 'Mixed700.strictCrossPower': [],
    'Mixed700.Terminal.terminalMass': ['propext'], 'Mixed700.Terminal.encoderOfTokens': ['propext', 'Quot.sound']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness', type=Path)
    parser.add_argument('ahmed', type=Path)
    parser.add_argument('sparks', type=Path)
    parser.add_argument('lean_bin', type=Path, help='directory containing Lean 4.32.2 and leanchecker')
    parser.add_argument('build', type=Path, help='isolated build directory')
    parser.add_argument('--roles', type=Path)
    parser.add_argument('--extension', type=Path, help='audited physical-factor extension packet')
    parser.add_argument('--append', type=Path, help='audited additional physical rectangles')
    parser.add_argument('--namespace', default='Mixed700')
    args = parser.parse_args()
    t0 = time.monotonic()
    b = args.build.resolve()
    b.mkdir(exist_ok=True, parents=True)
    bins = args.lean_bin.resolve()
    env = {**os.environ, 'PATH': str(bins) + os.pathsep + os.environ['PATH'], 'LEAN_PATH': str(b), 'LEAN_NUM_THREADS': '1'}
    version = subprocess.check_output([bins / 'lean', '--version'], env=env, text=True).strip()
    if 'version 4.32.2,' not in version:
        raise ValueError(f'Expected Lean 4.32.2, found {version}')
    geometry = args.ahmed / 'lean/Geometry.lean'
    if hashlib.sha256(geometry.read_bytes()).hexdigest() != GEOMETRY_SHA:
        raise ValueError('Physical geometry source does not match the pinned Ahmed module')
    shutil.copyfile(geometry, b / 'Geometry.lean')
    shutil.copyfile(HERE / 'TerminalGrammar.lean', b / 'TerminalGrammar.lean')
    arithmetic = args.append or args.extension or args.roles or args.witness
    subprocess.run([sys.executable, HERE / 'generate_numbers.py', arithmetic, args.ahmed, args.sparks, b / 'MixedNumbers.lean'], check=True)
    terminal = [sys.executable, HERE / 'generate_terminal.py', args.witness, args.ahmed, b / 'MixedTerminal.lean']
    if args.roles:
        terminal += ['--roles', args.roles]
    if args.extension:
        terminal += ['--extension', args.extension]
    if args.append:
        terminal += ['--append', args.append]
    subprocess.run(terminal, check=True)
    if not re.fullmatch(r'[A-Z][A-Za-z0-9_]*', args.namespace):
        raise ValueError('Expected one capitalized Lean namespace identifier')
    if args.namespace != 'Mixed700':
        for file in ['MixedNumbers.lean', 'MixedTerminal.lean']:
            path = b / file
            src = re.sub(r'^(namespace |end )Mixed700\b', lambda m: m[1]+args.namespace, path.read_text(), flags=re.M)
            path.write_text(src)
    expected = {name.replace('Mixed700.', args.namespace+'.', 1): axs for name, axs in EXPECTED.items()}
    result = {'lean': version, 'M': json.loads(arithmetic.read_text())['M'], 'modules': {}, 'axioms': {}}
    for name in ['MixedNumbers', 'Geometry', 'TerminalGrammar', 'MixedTerminal']:
        source = b / (name + '.lean')
        stamps = {}
        for key, cmd in [('compile', [bins / 'lean', '-o', name+'.olean', source.name]), ('replay', [bins / 'leanchecker', '-v', name])]:
            start = time.monotonic()
            p = subprocess.run(cmd, cwd=b, env=env, check=True, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            stamps[key+'Seconds'] = round(time.monotonic()-start, 2)
            print(p.stdout, end='', flush=True)
            if 'warning:' in p.stdout or 'error:' in p.stdout:
                raise ValueError(f'Compiler diagnostic in {name}')
            for claim, deps in re.findall(r"'([^']+)' (?:does not depend on any axioms|depends on axioms: \[([^\]]*)\])", p.stdout):
                result['axioms'][claim] = deps.split(', ') if deps else []
        result['modules'][name] = {**stamps, 'sourceSHA256': hashlib.sha256(source.read_bytes()).hexdigest()}
    if result['axioms'] != expected:
        raise ValueError(f'Unexpected transitive axiom inventory: {result["axioms"]}')
    result['totalSeconds'] = round(time.monotonic()-t0, 2)
    (b / 'report.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
