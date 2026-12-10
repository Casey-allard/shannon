"""Replay the bounded quotient searches, checking the status of each chart."""
import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from triangles import check as check_partial_sites

HERE = Path(__file__).resolve().parent


def one_conflict(positions, case):
    checks = np.asarray(case['rows'], dtype=np.int16)
    trits = np.asarray(list(product((-1, 0, 1), repeat=7)), dtype=np.int16)
    enc = np.asarray([343, 49, 7, 1], dtype=np.int16)
    bad = set(((trits @ checks.T) % 7) @ enc)
    coords = [np.array([p//343, p//49%7, p//7%7, p%7]) for p in positions]
    return sum(((a-b)%7) @ enc in bad for a, b in combinations(coords, 2)) == 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-checkpoint', action='store_true')
    args = parser.parse_args()
    cases = json.loads((HERE / 'classes.json').read_text())
    input_rows = [' '.join(map(str, [i] + sum(c['rows'], []))) for i, c in enumerate(cases)]
    with TemporaryDirectory(dir=HERE) as tmp:
        def compile_source(name):
            binary = Path(tmp) / name
            subprocess.run(['c++', '-O3', '-std=c++20', str(HERE / (name+'.cpp')), '-o', binary], check=True)
            return binary

        def run(binary, options, ids, extra=None):
            rows = [input_rows[i] + ('' if extra is None else ' '+' '.join(map(str, extra[i]))) for i in ids]
            output = subprocess.run([binary, *map(str, options)], input='\n'.join(rows)+'\n', text=True,
                                    capture_output=True, check=True).stdout
            parsed = {int(line.split()[0]):line.split()[1:] for line in output.splitlines()}
            assert list(parsed) == list(ids)
            return parsed

        def unresolved(table):
            assert all(row[0] in ('excluded', 'unresolved') for row in table.values()), 'inspect positive witness'
            return [i for i, row in table.items() if row[0] == 'unresolved']

        exact = compile_source('exact')
        heuristic = compile_source('search')
        all_ids = range(len(cases))
        baseline = run(heuristic, [11, 1000, 1961], all_ids)
        first = run(exact, [20000, 11], all_ids)
        open_first = unresolved(first)
        near = {i:list(map(int,row[2:])) for i,row in baseline.items() if row[1]=='1'}
        assert all(one_conflict(near[i], cases[i]) for i in near)
        assert check_partial_sites(cases, near) == json.loads((HERE / 'triangles.json').read_text())
        local_ids = sorted(set(near).intersection(open_first))
        local = run(exact, [200000, 11, 'cores'], local_ids, near)
        assert all(r[:3] == ['core_results','156','0'] for r in local.values())
        second = run(exact, [500000, 11], open_first)
        pair = run(exact, [100000, 11, 'pairs'], unresolved(second))
        remaining = unresolved(pair)
        last = run(exact, [5000000, 11, 'pairs'], remaining)
        assert not unresolved(last)
        result = dict(chart_count=len(cases),
                      one_conflict_charts=len(near),
                      heuristic_conflict_histogram=dict(sorted(Counter(int(r[1]) for r in baseline.values()).items())),
                      first_excluded=len(first)-len(open_first),
                      triple_cores_checked=sum(int(r[1]) for r in local.values()),
                      local_core_nodes=sum(int(r[3]) for r in local.values()),
                      second_excluded=len(second)-len(pair),
                      pair_excluded=len(pair)-len(remaining),
                      last_classes=[dict(id=i, chart=cases[i]['chart'], degree=cases[i]['degree'],
                                         open_pair_types_after_first_pair_pass=int(pair[i][1]),
                                         final_search_nodes=int(last[i][2])) for i in remaining],
                      final_unresolved=0,
                      root_nodes_first=sum(int(r[1]) for r in first.values()),
                      root_nodes_second=sum(int(r[1]) for r in second.values()),
                      pair_nodes=sum(int(r[2]) for r in pair.values()),
                      final_pair_nodes=sum(int(r[2]) for r in last.values()))
    target = HERE / 'checkpoint.json'
    formatted = json.dumps(result, indent=2) + '\n'
    if args.write_checkpoint:
        target.write_text(formatted)
    else:
        assert formatted == target.read_text()
    print(formatted, end='')


if __name__ == '__main__':
    main()
