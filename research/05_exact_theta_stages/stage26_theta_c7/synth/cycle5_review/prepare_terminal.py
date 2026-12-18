"""Assemble the six physically enlarged side books into the 700-coordinate terminal proof."""
import argparse
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
STAGE = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / 'kernel700'))
import prepare_role_extension as generator

BASE = generator.BASE
MODULE = 'Stage26AppendedPhysical'
NAMESPACE = BASE + '.AppendedPhysical'
SHARED = {'7': 'Cycle4Factors.Shared7', '8': 'Cycle4Factors.Shared8', '9': 'Cycle5Books.Shared9'}
ROLES = {
    (7, 33, 0, 0): 'Cycle5Books.Role7A',
    (7, 33, 15, 0): 'Cycle4Factors.Role7',
    (9, 155, 15, 0): 'Cycle5Books.Role9',
}
PINS = {
    'cycle3_role_masks.json': '2c481c9800e5284f1a90f1fe5b70e986765ce497c6ffddaaeae6659a01a77941',
    'cycle3_physical_extension.json': '0dd5628da1ec5f4ac89b56d097357b1f78fcaa98b9ab2393c4b024924e6f63c3',
    'cycle3_appended_rows.json': 'c1c8b8f9f3049302a426983987f51de9378aa8459fbf6a77b85dab414e5ffe1b',
}


def updated_certificate(original):
    inputs = [generator.load(STAGE / 'primal/mixed700' / path, digest) for path, digest in PINS.items()]
    roles, extension, appended = inputs
    shared = deepcopy(original['sideCounts'])
    overrides = {tuple(key): list(counts) for key, counts, _ in roles['exceptions']}
    assert set(overrides) == set(ROLES)
    for book in extension['books']:
        key = (9, 155, 15, 0)
        counts = shared['9'] if book['target'] == 'shared' else overrides[key]
        assert list(map(int, counts)) == book['beforeSideCounts']
        counts[:] = book['afterSideCounts']
    for name, book in appended['books'].items():
        counts = shared[name[6:]] if name.startswith('shared') else overrides[tuple(json.loads(name[1:]))]
        counts[:] = [int(x) + int(y) for x, y in zip(counts, book['addProfile'], strict=True)]
    return dict(original, M=appended['M'], root=appended['root'], sideCounts=shared,
                roleMap={','.join(map(str, key)): i for i, key in enumerate(ROLES)},
                bookCounts=[overrides[key] for key in ROLES],
                bookNamespaces=list(ROLES.values()), sharedPhysical=SHARED)


def generate(formalization, output):
    original = generator.load(formalization.parent / 'updates/stage26-mixed/certificate.json', generator.BASE_CERT)
    candidate = updated_certificate(original)
    if output.exists():
        raise FileExistsError(output)
    work = output / 'work'
    isolated = work / 'formalization'
    raw = isolated / 'FalsifaiC7/Mixed700'
    raw.mkdir(parents=True)
    for name in ('certificate.json', 'upstream'):
        (work / name).symlink_to(formalization.parent / name)
    certificate_path = work / 'updates/stage26-mixed/certificate.json'
    certificate_path.parent.mkdir(parents=True)
    data = (json.dumps(candidate, separators=(',', ':')) + '\n').encode()
    certificate_path.write_bytes(data)
    digest = sha256(data).hexdigest()
    read = lambda filename: (formalization / filename).read_text().replace(generator.BASE_CERT, digest)
    recursive = 'generate_recursive.py'
    (isolated / recursive).write_text(generator.patch_recursive(read(recursive)))
    factor = 'generate_x002_factors.py'
    (isolated / factor).write_text(read(factor).split('ns="FalsifaiC7.Mixed700"')[0])
    numeric = 'generate_x002_independent_arithmetic.py'
    (isolated / numeric).write_text(generator.edit(read(numeric), 'for k in range(3,10):', 'for k in ():'))
    physical = 'generate_x002_physical_dag.py'
    dag = generator.patch_dag(read(physical), NAMESPACE).replace(original['root'], candidate['root'])
    dag = generator.edit(dag, '            else:\n                P=f"FalsifaiC7.Mixed700.Side{k}Code"',
                         '''            elif book_id is not None or str(k) in cert['sharedPhysical']:
                P = cert['bookNamespaces'][book_id] if book_id is not None else cert['sharedPhysical'][str(k)]
                S, hi, hj, hq = [f"{P}.{field}" for field in ("side", "independent", "size", "farSize")]
            else:
                P=f"FalsifaiC7.Mixed700.Side{k}Code"''')
    (isolated / physical).write_text(dag)
    for script in (numeric, physical):
        generator.execute(script, isolated)

    core = formalization / 'FalsifaiC7/Mixed700'
    final = output / 'lean' / MODULE
    (final / 'GeneratedDAG').mkdir(parents=True)
    def rename_terminal(source):
        return source.replace(BASE + '.TerminalNumeric', NAMESPACE + '.TerminalNumeric')
    def emit(path, source):
        source = re.sub(r'^import ' + re.escape(NAMESPACE) + r'(?=\.|$)', 'import ' + MODULE, source, flags=re.M)
        (final / path).write_text(source)
    for p in raw.glob('TerminalNumeric*.lean'):
        emit(p.name, rename_terminal(p.read_text()))
    original_dag = BASE + '.GeneratedDAG'
    target_dag = NAMESPACE + '.GeneratedDAG'
    def body(path):
        return path.read_text().split('set_option exponentiation.threshold 50000\n', 1)[1]
    first = 0
    while body(raw / f'GeneratedDAG/Nodes{first}.lean') == body(core / f'GeneratedDAG/Nodes{first}.lean'):
        first += 1
    for path in (raw / 'GeneratedDAG').glob('*.lean'):
        node = re.fullmatch(r'Nodes(\d+)', path.stem)
        if node and int(node[1]) < first:
            continue
        source = rename_terminal(path.read_text()).replace(original_dag, target_dag)
        source = source.replace('namespace ' + target_dag + '\n', 'namespace ' + target_dag + '\nopen ' + original_dag + '\n')
        imports = set()
        if node and int(node[1]) == first:
            if first:
                source = generator.edit(source, f'import {target_dag}.Nodes{first-1}', f'import {original_dag}.Nodes{first-1}')
            imports.add(NAMESPACE + '.TerminalNumericData')
        for ns in (*SHARED.values(), *ROLES.values()):
            if ns + '.side' in source:
                imports.add('Cycle4Factors.Complete' if ns.startswith('Cycle4Factors.') else ns)
        source = ''.join(f'import {p}\n' for p in sorted(imports)) + source
        source = source.replace(BASE + '.TerminalFinal', NAMESPACE + '.TerminalFinal').replace(
            BASE + '.capacityFromPhysical', NAMESPACE + '.capacityFromPhysical')
        emit(Path('GeneratedDAG') / path.name, source)
    def move(source):
        return source.replace('namespace ' + BASE + '\n', 'namespace ' + NAMESPACE + '\n').replace(
            'end ' + BASE + '\n', 'end ' + NAMESPACE + '\n').replace(original['root'], candidate['root'])
    terminal = rename_terminal((core / 'TerminalFinal.lean').read_text()).replace(BASE + '.Endpoint', NAMESPACE + '.Endpoint')
    emit('TerminalFinal.lean', move(terminal))
    old_q, q = original['root'].replace('.', ''), candidate['root'].replace('.', '')
    digits = 31
    while (int(q) * 10 ** (digits - 30) + 1) ** 700 > int(candidate['M']) * 10 ** (700 * digits):
        digits += 1
    plus = str(int(q) * 10 ** (digits - 30) + 1)
    endpoint = move((core / 'Endpoint.lean').read_text()).replace(original['M'], candidate['M'])
    endpoint = endpoint.replace(old_q + '1', plus).replace(old_q, q).replace('10 ^ 31', f'10 ^ {digits}')
    emit('Endpoint.lean', endpoint)
    emit('ReleaseGate.lean', f'''import {target_dag}.Final
namespace {NAMESPACE}
theorem certifiedLowerBound : ({candidate['root']} : ℝ) < ShannonBounds.shannonCapacity (SimpleGraph.cycleGraph 7) :=
  GeneratedDAG.c7LowerBound
#print axioms certifiedLowerBound
end {NAMESPACE}
''')
    metadata = {'module': MODULE, 'namespace': NAMESPACE, 'root': candidate['root'], 'M': candidate['M'],
                'first_new_node_chunk': first, 'certificate_sha256': digest,
                'generated_sources': len(list(final.rglob('*.lean')))}
    (output / 'preparation.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(json.dumps(metadata))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('formalization', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    generate(args.formalization.resolve(), args.output.resolve())
