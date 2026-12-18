"""Replay physical seven-coordinate words, their payloads, and signed sum layers."""

from collections import defaultdict, deque
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[5]
STAGE22 = ROOT / 'research/02_discovery_stages/stage22/cycle2'
SOURCES = {
    'stage22_function': STAGE22 / 'witness_wa_c2_d7_func.txt',
    'stage22_release': STAGE22 / 'witness_wa_c2_d7_release_from_func.txt',
    'gao': ROOT / 'external/c7_proof_bundle/certificates/witness_k7_3686.json',
}


def read(path):
    if path.suffix == '.json':
        return sorted(map(tuple, json.loads(path.read_text())['words']))
    return sorted(tuple(map(int,line.split())) for line in path.read_text().splitlines() if line.strip())


def rectangle(words):
    for axis in range(6):
        by_row = defaultdict(dict)
        for word in words:
            prefix = word[:axis] + word[axis+1:6]
            by_row[prefix][word[axis]] = word
        seen = {}
        for table in by_row.values():
            for x,y in combinations(sorted(table),2):
                left, right = table[x], table[y]
                difference = (left[-1]-right[-1]) % 7
                if (x,y) in seen:
                    former, a, b = seen[x,y]
                    if former != difference:
                        return {'axis_one_based':axis+1, 'fixed_axis_values':[x,y],
                                'rows':[a,b,left,right], 'check_differences':[former,difference]}
                seen[x,y] = difference,left,right
    return None


def pool_certificate(base, edition):
    # Each outside word will be paired to a different incumbent with which it
    # cannot coexist, by either confusability or repeated six-letter input.
    outside = sorted(set(edition)-set(base))
    x = np.asarray(base)
    candidates = []
    for word in outside:
        diffs = np.abs(x-word)
        physical = np.all((diffs <= 1) | (diffs == 6), axis=1)
        repeat = np.all(diffs[:,:6] == 0, axis=1)
        candidates.append(np.flatnonzero(physical | repeat).tolist())
    partner = {}
    paired_to = {}
    for root in range(len(outside)):
        queue = deque([root])
        seen = {root}
        parents = {}
        free = None
        while queue and free is None:
            left = queue.popleft()
            for right in candidates[left]:
                if right in parents:
                    continue
                parents[right] = left
                if right not in paired_to:
                    free = right
                    break
                following = paired_to[right]
                if following not in seen:
                    queue.append(following)
                    seen.add(following)
        assert free is not None
        while free is not None:
            left = parents[free]
            old = partner.get(left)
            partner[left] = free
            paired_to[free] = left
            free = old
    assert set(partner) == set(range(len(outside))) and len(set(partner.values())) == len(outside)
    for left,right in partner.items():
        a,b = outside[left],base[right]
        assert a[:6] == b[:6] or all((u-v)%7 in (0,1,6) for u,v in zip(a,b))
    return {'united_words':len(base)+len(outside), 'new_words_matched':len(partner),
            'possible_matching_edges':sum(map(len,candidates)), 'exact_maximum_single_valued':len(base)}


def physical_neighborhood(occupied):
    counts = occupied.copy()
    for axis in range(occupied.ndim):
        counts = counts + np.roll(counts,1,axis=axis) + np.roll(counts,-1,axis=axis)
    return counts


def check_components(initial):
    inputs = np.asarray([word[:-1] for word in initial])
    base = bytes(word[-1] for word in initial)
    payloads = np.zeros((7,)*6, dtype=np.int16)
    payloads[tuple(inputs.T)] = 1
    degrees = physical_neighborhood(payloads)[tuple(inputs.T)] - 1
    todo = deque([base])
    seen = {base}
    moved = set()
    directed_moves = 0
    while todo:
        assignment = todo.popleft()
        check = np.frombuffer(assignment,dtype=np.uint8)
        occupied = np.zeros((7,)*7, dtype=np.int16)
        occupied[(*inputs.T,check)]=1
        # For each alternate, subtract any contribution of its own old word.
        counts = physical_neighborhood(occupied)[tuple(inputs.T)]
        for new_digit in range(7):
            dist = (new_digit-check.astype(np.int16)) % 7
            eligible = (dist!=0) & (counts[:,new_digit] == ((dist==1)|(dist==6)))
            for index in np.flatnonzero(eligible):
                changed = assignment[:index]+bytes([new_digit])+assignment[index+1:]
                directed_moves += 1
                moved.add(index)
                if changed not in seen:
                    seen.add(changed)
                    todo.append(changed)
    assert len(moved)==1 and len(seen)==3
    index = moved.pop()
    assert set(base[:index]+base[index+1:])==set(range(7))
    return {'distinct_nearby_input_pairs':int(degrees.sum()//2), 'component_size':len(seen),
            'directed_single_input_changes':directed_moves,'variable_input':inputs[index].tolist(),
            'possible_checks':sorted({table[index] for table in seen}), 'disjoint_dihedral_copies':14}


def investigate(words):
    x = np.asarray(words,dtype=np.int64)
    assert len(set(words))==len(words) and x.shape==(len(words),7) and x.min()==0 and x.max()==6
    occupied = np.zeros((7,)*7,dtype=np.int16)
    occupied[tuple(x.T)]=1
    neighborhood = physical_neighborhood(occupied)
    assert np.all(neighborhood[tuple(x.T)]==1)
    fibers=[]
    for axis in range(7):
        sizes = np.bincount(occupied.sum(axis=axis).ravel(),minlength=4)
        assert len(sizes)==4
        fibers.append(sizes.tolist())
    received = occupied.copy()
    for axis in range(6):
        received = received + np.roll(received,1,axis=axis)
    assert received.max()==1
    list_sizes=np.bincount(received.sum(axis=6).ravel(),minlength=4)
    assert len(list_sizes)==4 and sum(int(i*size) for i,size in enumerate(list_sizes))==len(words)*64
    maxima={d:{'count':0} for d in range(4)}
    for signs in product((-1,1),repeat=6):
        orientation=signs+(1,)
        counts=np.bincount((x@orientation)%7,minlength=7)
        for d in range(4):
            for offset in range(7):
                size=int(counts[offset]) if d==0 else int(counts[offset]+counts[(offset+d)%7])
                if size>maxima[d]['count']:
                    maxima[d]={'count':size,'signs':orientation,'first_layer':offset,'histogram':counts.tolist()}
    additive_obstruction=rectangle(words) if fibers[-1][2:]==[0,0] else None
    return {'words':len(words),'unordered_pairs':len(words)*(len(words)-1)//2,
            'physical_one_word_additions':np.argwhere(neighborhood==0).tolist(),
            'exact_payload_multiplicities_by_deleted_axis':fibers,
            'six_channel_observation_list_sizes':list_sizes.tolist(),
            'attained_signed_layer_maxima':maxima,'separable_checksum_counterexample':additive_obstruction,
            'check_assignment_component':check_components(words) if additive_obstruction else None}


if __name__=='__main__':
    witnesses = {name:read(path) for name,path in SOURCES.items()}
    results = {name:investigate(words) for name,words in witnesses.items()}
    results['function_release_pool'] = pool_certificate(witnesses['stage22_function'], witnesses['stage22_release'])
    print(json.dumps(results,indent=2))
