"""Render the dimension-700 integer comparisons from frozen certificate files."""
import argparse
import json
from pathlib import Path


def read(path):
    return json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path)
    parser.add_argument('ahmed', type=Path)
    parser.add_argument('sparks', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    witness = read(args.certificate)
    if witness.get('dimension', 700) != 700:
        raise ValueError('This comparison uses common dimension 700')
    endpoint = witness.get('strictLowerEndpoint') or witness.get('root') or witness['lower']
    whole, frac = endpoint.split('.')
    if len(frac) != 30:
        raise ValueError('The integer bracket has denominator 10^30')
    values = {'mass': int(witness['M']), 'lowerNumerator': int(whole + frac)}
    refs = {'ahmedH012': args.ahmed / 'results/certificate.json',
            'sparksX002': args.sparks / 'updates/2026-12-07/certificate.json',
            'lvfa': args.ahmed / 'third_party/lvfa/data/claim.json'}
    for name, path in refs.items():
        data = read(path)
        if data['dimension'] != 700:
            raise ValueError(f'Wrong comparator dimension at {path}')
        values[name] = int(data['M'])
    lines = ['import Std', '', 'namespace Mixed700', 'set_option exponentiation.threshold 50000', '']
    lines.extend(f'def {name} : Nat := {value}' for name, value in values.items())
    lines.extend(['', 'theorem strictMass : lvfa < sparksX002 ∧ sparksX002 < ahmedH012 ∧ ahmedH012 < mass := by',
                  '  decide +kernel', '', 'theorem strictRootBracket :',
                  '    lowerNumerator ^ 700 < mass * 10 ^ 21000 ∧',
                  '      mass * 10 ^ 21000 < (lowerNumerator + 1) ^ 700 := by',
                  '  decide +kernel', '', 'theorem strictCrossPower : ahmedH012 ^ 700 < mass ^ 700 := by',
                  '  decide +kernel', '',
                  '#print axioms strictMass', '#print axioms strictRootBracket',
                  '#print axioms strictCrossPower', 'end Mixed700', ''])
    args.output.write_text('\n'.join(lines))


if __name__ == '__main__':
    main()
