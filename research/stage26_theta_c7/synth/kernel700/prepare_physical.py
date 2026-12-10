"""Instantiate Sparks' pinned physical proof generators in a fresh local checkout.

The 88-label interface can be retained by replacing unreferenced nonlegacy labels
with the extra five-letter factors. Every row is remapped by its actual point set.
"""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path


PROOF = 'f0fdcc5380c365a5a0fe04267d1c9cfbaa9cf380'
AHMED = '312ee77f931dfef8236a60d63e6828c9f71e71d8'
SPARKS = '708730d9ba17032513c8e515c315d2201c7fe967'
BOOK = 'e431c24180b686c67d6ef218597ed5525a0fe7e92059c49122d92f016f4ecb95'
X002 = 'e50245bf8d594265c91cc90c134feca20cec0a47618e0d6f308c0d1d8c73fcf1'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pin(path, rev):
    if subprocess.check_output(['git', '-C', path, 'rev-parse', 'HEAD'], text=True).strip() != rev:
        raise ValueError(f'Expected {rev} at {path}')
    subprocess.run(['git', '-C', path, 'diff', '--exit-code', 'HEAD'], check=True, stdout=subprocess.DEVNULL)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('result', type=Path)
    parser.add_argument('ahmed', type=Path)
    parser.add_argument('sparks', type=Path)
    parser.add_argument('proof', type=Path, help='read-only source checkout at the X002 proof commit')
    parser.add_argument('out', type=Path, help='new directory for an isolated derived proof project')
    parser.add_argument('--masks', type=Path)
    args = parser.parse_args()
    for path, rev in [(args.ahmed, AHMED), (args.sparks, SPARKS), (args.proof, PROOF)]:
        pin(path, rev)
    files = [args.ahmed / 'data/improved-books.json', args.sparks / 'updates/2026-12-07/certificate.json']
    assert [digest(path) for path in files] == [BOOK, X002]
    witness = json.loads(args.result.read_text())
    ahmed, sparks = [json.loads(path.read_text()) for path in files]
    if args.masks:
        assert digest(args.masks) == witness['maskSHA256']
        selection = json.loads(args.masks.read_text())['selection']
    else:
        selection = {str(k): [hex((1 << len(rows[str(k)])) - 1 if k in widths else 0) for rows, widths in
                    [(ahmed['books'], witness['ahmedWidths']), (sparks['rows'], witness['sparksWidths'])]] for k in range(3, 10)}
    sys.path.insert(0, str(args.ahmed.resolve() / 'src'))
    import verify_final as api
    base = api.F.seed_families(api.read(api.DATA / 'bpz_seed.json'))[0]
    orig = [sorted(base[x]) for x in 'BNADOHVZ'] + sparks['factors']
    assert len(orig) == 88
    physical = {}
    for width in range(3, 10):
        k = str(width)
        selected = []
        for q, rows, bank in zip(selection[k], (ahmed['books'], sparks['rows']), (ahmed['factors'], orig), strict=True):
            bits = int(q, 16)
            assert 0 <= bits < 1 << len(rows[k])
            selected.extend([frozenset(bank[i]) for i in row] for j, row in enumerate(rows[k]) if (bits >> j) & 1)
        assert len(selected) == witness['physicalSideRows'][k]
        physical[k] = selected
    used = {x for rows in physical.values() for row in rows for x in row}
    names = {frozenset(f): i for i, f in enumerate(orig)}
    missing = sorted(used - names.keys(), key=lambda x: tuple(sorted(x)))
    slots = [i for i in range(21, 88) if frozenset(orig[i]) not in used]
    if len(slots) < len(missing):
        raise ValueError('The unchanged 88-label format has insufficient unused slots for this selection')
    bank = orig.copy()
    for i, f in zip(slots, missing):
        bank[i] = sorted(f)
    remapped = {frozenset(f): i for i, f in enumerate(bank)}
    rows = {k: [[remapped[x] for x in row] for row in selected] for k, selected in physical.items()}
    assert all(frozenset(bank[i]) == f for k in rows for row, selected in zip(rows[k], physical[k], strict=True)
               for i, f in zip(row, selected, strict=True))
    endpoint = witness.get('root', witness.get('strictLowerEndpoint'))
    candidate = {'M': witness['M'], 'dimension': 700, 'root': endpoint, 'factors': bank[8:],
                 'rows': rows, 'sideCounts': witness['sideCounts']}
    if args.out.exists():
        raise FileExistsError(f'Choose a fresh output directory: {args.out}')
    subprocess.run(['git', 'clone', '--quiet', '--no-hardlinks', str(args.proof.resolve()), str(args.out)], check=True)
    root = args.out.resolve()
    fml = root / 'formalization'
    dest = root / 'updates/stage26-mixed'
    dest.mkdir()
    candidate_file = dest / 'certificate.json'
    candidate_file.write_text(json.dumps(candidate, separators=(',', ':')) + '\n')
    halos = [api.F.neighborhood(set(f)) for f in bank]
    edges = sum(halos[i].isdisjoint(bank[j]) for j in range(88) for i in range(j))
    factor_pairs = sum(len(f)*(len(f)-1)//2 for f in bank)
    q = int(endpoint.replace('.', ''))
    digits = 31
    while (q * 10 ** (digits-30) + 1) ** 700 > int(candidate['M']) * 10 ** (digits*700):
        digits += 1
    qplus = q * 10 ** (digits-30) + 1
    replacements = {X002: digest(candidate_file), 'updates/2026-12-07/certificate.json': 'updates/stage26-mixed/certificate.json',
                    'X002': 'Mixed700', '==791484': f'=={factor_pairs}', '==1479': f'=={edges}', '==2958': f'=={2*edges}',
                    '[22,59,177,530,1443,4151,14250]': str([len(rows[str(k)]) for k in range(3,10)]),
                    sparks['M']: witness['M'], '32588407466449751076625407765741': str(qplus),
                    '3258840746644975107662540776574': str(q), sparks['root']: endpoint, '10 ^ 31': f'10 ^ {digits}'}
    steps = ['generate_x002_cross.py', 'generate_x002_histograms.py', 'generate_x002_independent_arithmetic.py',
             'generate_x002_side_integration.py', 'generate_x002_fast_terminal.py', 'generate_x002_physical_dag.py',
             'generate_x002_fast_scan.py', 'prepare_x002_legacy_factor_transport.py']
    files = [fml / name for name in steps + ['generate_x002_factors.py', 'generate_x002_side_codes.py']]
    mod = fml / 'FalsifaiC7/Mixed700'
    mod.mkdir()
    for path in (fml / 'FalsifaiC7/X002').glob('*.lean'):
        new = mod / path.name
        new.write_bytes(path.read_bytes())
        files.append(new)
    for path in files:
        text = path.read_text()
        for a, b in replacements.items():
            text = text.replace(a, b)
        if path.name == 'generate_x002_histograms.py':
            # New-mask checks use HistogramKernel directly. The pinned generator
            # opens FactorMasks before importing it when a genuinely new point occurs.
            old = '+opens+opt+body+'
            if text.count(old) != 1:
                raise ValueError('Unexpected histogram generator header')
            text = text.replace(old, '+(opens[:-1] if name.startswith("NewMasks") else opens)+opt+body+')
        path.write_text(text)
    with (dest / 'generation.log').open('w') as log:
        for step in steps:
            print(step, flush=True)
            cmd = [sys.executable, str(fml / step)] + (['--factors'] if step == 'generate_x002_fast_scan.py' else [])
            subprocess.run(cmd, cwd=fml, stdout=log, stderr=subprocess.STDOUT, check=True,
                           env={**os.environ, 'PYTHONINTMAXSTRDIGITS': '10000'})
    gate = mod / 'ReleaseGate.lean'
    final = mod / 'GeneratedDAG/Final.lean'
    for path in [gate, final]:
        assert endpoint in path.read_text() and 'shannonCapacity (cycleGraph 7)' in path.read_text()
    print(json.dumps({'project': str(fml), 'target': 'FalsifaiC7.Mixed700.ReleaseGate', 'candidateSHA256': digest(candidate_file),
                      'root': endpoint, 'factorSlotsReplaced': slots[:len(missing)], 'factorPairs': factor_pairs, 'factorEdges': edges,
                      'leanSourcesMixed': len(list(mod.rglob('*.lean'))), 'status': 'generated, kernel build pending'}))


if __name__ == '__main__':
    main()
