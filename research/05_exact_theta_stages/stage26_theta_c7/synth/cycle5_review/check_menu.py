"""Certify the best simultaneous uses of the final width-seven and width-nine profiles."""
import argparse
from functools import reduce
import json
from operator import add, mul
from pathlib import Path
import sys
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'mixed700'))
import replay as geometry


class Bound(NamedTuple):
    """Enclosures of a nonnegative value and one signed partial derivative."""
    low: int
    high: int
    derivative_low: int
    derivative_high: int

    def __add__(self, other):
        return Bound(*(x + y for x, y in zip(self, other)))

    def __mul__(self, other):
        a, b, c, d = self
        e, f, g, h = other
        # Bound f'g + fg' using nonnegativity of f and g.
        return Bound(a * e, b * f,
                     min(c * e, c * f) + min(g * a, g * b),
                     max(d * e, d * f) + max(h * a, h * b))


def constant(n):
    return Bound(n, n, 0, 0)


def total(values):
    return reduce(add, values, constant(0))


def product(values):
    return reduce(mul, values, constant(1))


def expand(rule, children):
    return {port: total(product(child[letter] for child, letter in zip(children, row, strict=True))
                        for row in rows) for port, rows in rule.items()}


def addresses(archive):
    ids, structural_keys, widths, selectors = [], {}, [], set()
    for opcode, *args in archive['nodes']:
        arity = {'b': 0, 'f': 1, 'p': 2, 'h': 3}[opcode]
        key = opcode, *(ids[i] for i in args[:arity]), *args[arity:]
        ids.append(structural_keys.setdefault(key, len(structural_keys)))
        if opcode == 'b':
            width = 1
        elif opcode == 'f':
            width = widths[args[0]]
        else:
            width = widths[args[0]] + widths[args[1]]
        widths.append(width)
        if opcode == 'h':
            left, right = args[:2]
            for axis, mode in enumerate(args[3:]):
                if mode == 'flat' and widths[left] in (7, 9):
                    selectors.add((widths[left], ids[left], ids[right], axis))
    return ids, widths, selectors


def bound_terminal(archive, rules, seed, metadata, shared, exceptional, current, derivative):
    ids, widths, selectors = metadata

    def side(key, old, new):
        if derivative is None:
            return constant(new if key in current else old)
        slope = new - old if key == derivative else 0
        return Bound(min(old, new), max(old, new), slope, slope)

    nodes = []
    for opcode, *args in archive['nodes']:
        if opcode == 'b':
            node = {port: constant(count) for port, count in seed.items()}
        elif opcode == 'f':
            node = {port: nodes[args[0]][geometry.FLIP[port]] for port in geometry.PORTS}
        else:
            left, right = args[:2]
            x, y = nodes[left], nodes[right]
            node = expand(rules['S2a'], [x, y])
            if opcode == 'h':
                for port in 'NAD':
                    node[port] = nodes[args[2]][port] * y['N']
                for axis, (mode, port, opposite) in enumerate(zip(args[3:], 'AD', 'DA', strict=True)):
                    if mode == 'own':
                        inside, outside = x['N'], x['A'] + x['D']
                    else:
                        width = widths[left]
                        key = width, ids[left], ids[right], axis
                        j, q = shared[width]
                        new_j, new_q = exceptional[width] if key in selectors else (j, q)
                        inside = side(key, j - q, new_j - new_q)
                        outside = side(key, q, new_q)
                    node['N'] += outside * y[opposite]
                    node[port] += inside * y[opposite]
        nodes.append(node)
    representations = [nodes[indices[0]] if len(indices) == 1 else
                       expand(rules['S3b'], [nodes[i] for i in indices])
                       for indices in archive['representations']]
    weights = [representations[i][port] for i, port in archive['tokens']]
    triples = [product(weights[t] for t in triple) for triple in archive['tail_triples']]
    tails = [total(triples[t] for t in template) for template in archive['templates']]
    return total(product(weights[t] for t in p[:-1]) * tails[p[-1]] for p in archive['parents'])


def audit(ahmed):
    raw = ahmed / 'third_party/lvfa/data'
    archive = geometry.load(raw / 'rectangles.json.gz')
    rules = geometry.load(raw / 'rules.json')
    seed = geometry.load(raw / 'bpz_seed.json')
    centers = {a for a, _ in seed['private_pairs']}
    h, v, main, auxiliary = map(set, (seed['PH'], seed['PV'], seed['I0'], seed['X']))
    a, d = auxiliary & geometry.around(v), auxiliary & geometry.around(h)
    regions = [main - centers, auxiliary - a - d, a, d, centers, h, v]
    seed_counts = dict(zip(geometry.PORTS, map(len, regions), strict=True))
    result = json.loads((HERE / 'result.json').read_bytes())
    width_two = json.loads((HERE.parent / 'mixed700/mincut-books.json').read_bytes())['books']['2']
    profiles = result['side_profiles']
    shared = {int(k[6:]): v for k, v in profiles.items() if k.startswith('shared')}
    shared[2] = width_two['size'], width_two['outside']
    current = {tuple(json.loads(k[1:])) for k in profiles if k.startswith('H')}
    exceptional = {k[0]: profiles['H' + str(list(k))] for k in current}
    if any(exceptional[k[0]] != profiles['H' + str(list(k))] for k in current):
        raise ValueError('Different exceptional profiles at the same width')
    metadata = addresses(archive)
    def evaluate(derivative):
        return bound_terminal(archive, rules, seed_counts, metadata, shared, exceptional, current, derivative)
    if evaluate(None) != constant(int(result['M'])):
        raise ValueError('Incumbent mass mismatch')
    signs = {'positive': [], 'negative': [], 'zero': []}
    for key in sorted(metadata[2]):
        bound = evaluate(key)
        if bound.derivative_low > 0 and key in current:
            signs['positive'].append(key)
        elif bound.derivative_high < 0 and key not in current:
            signs['negative'].append(key)
        elif bound.derivative_low == bound.derivative_high == 0:
            signs['zero'].append(key)
        else:
            raise ValueError(f'Uncertified coordinate {key}')
    print(json.dumps(signs, separators=(',', ':')))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ahmed', type=Path)
    audit(parser.parse_args().ahmed)
