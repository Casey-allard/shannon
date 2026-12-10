"""Exact finite controls for the determinantal rounding and motif bounds."""
from fractions import Fraction
from itertools import islice, product
from hashlib import sha256
from pathlib import Path
import json


def projection_examples():
    results = []
    for n,rank in [(2,13),(3,37),(4,121),(5,403),(6,1333)]:
        # Project onto the zero character and complete six-point frequency
        # lines. In physical space N*K(x,y) has an integer Fourier sum.
        lines = islice((p for p in product(range(7),repeat=n)
                        if next((x for x in p if x),0) == 1), (rank-1)//6)
        selected = list(lines)
        assert 1+6*len(selected) == rank
        ordered = 0
        for x in product((0,1,-1),repeat=n):
            coefficient = 1+sum(6 if sum(i*j for i,j in zip(x,y))%7 == 0 else -1
                                for y in selected)
            ordered += rank**2 - coefficient**2
        degree = Fraction(ordered, rank*7**n)
        lower = Fraction(rank*3**n,7**n)-1
        assert lower <= degree < lower+1
        results.append({'n':n,'rank':rank,'orderedEdgesPerExpectedSize':str(degree)})
    return results


def motif_control():
    base = {(0,0),(2,3),(3,0)}
    center = (2,1)
    cube = [(x,y) for x,y in product(range(7),repeat=2)
            if all((i-j)%7 in {0,1,6} for i,j in zip((x,y),center))]
    possible = [z for z in cube if all(z == a or any((i-j)%7 not in {0,1,6} for i,j in zip(z,a))
                                       for a in base)]
    assert possible == [(3,0)]
    return possible


def additive_tree(parents, increments):
    allowed = (0, 1, 6)
    children = [[] for _ in range(len(parents)+1)]
    for child,parent in enumerate(parents,1):
        children[parent].append(child)
    def message(vertex):
        values = {d:Fraction(1) for d in allowed}
        for child in children[vertex]:
            subset = increments[child-1]
            subtree = message(child)
            for d in allowed:
                values[d] *= sum(
                    subtree[q]*sum((x+q-d)%7 in subset for x in subset)
                    for q in allowed)/len(subset)**2
        return values
    collision = sum(message(0).values())/7
    words = []
    for root in range(7):
        for steps in product(*increments):
            symbols=[root]
            for v,step in enumerate(steps):
                symbols.append((symbols[parents[v]]+step)%7)
            words.append(symbols)
    def near(a,b):
        return all((i-j)%7 in allowed for i,j in zip(a,b))
    direct = Fraction(sum(near(a,b) for a in words for b in words),len(words)**2)
    assert collision == direct >= Fraction(3,7)**(len(parents)+1)
    return collision


def main():
    here = Path(__file__).resolve().parents[1]
    data = json.loads((here/'mixed700/role_mincut_result.json').read_bytes())
    mass = int(data['M'])
    sizes = [3**700,10**350]
    necessary = [(mass+x-1)//x for x in sizes]
    code = {0,2,4}
    translates = [{(x+t)%7 for x in code} for t in range(7)]
    joint = Fraction(sum({0,2}<=s for s in translates),7)
    assert joint == Fraction(2,7) > Fraction(3,7)**2
    result = {'fourierProjections':projection_examples(),'twoCoordinateMotifSurvivor':motif_control(),
              'uniformCodeInverseParticipationLowerCeilings':necessary,
              'additiveTreePairProbabilities':{
                'path':str(additive_tree([0,1,2],[(0,2,4),(2,3),(0,2,5)])),
                'fork':str(additive_tree([0,1,1],[(0,2,4),(2,3),(0,2,5)])),
                'uniform':str(additive_tree([0,1],[tuple(range(7))]*2))},
              'sourceMassSHA256':sha256((here/'mixed700/role_mincut_result.json').read_bytes()).hexdigest(),
              'translateMixtureJointInclusion':str(joint)}
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
