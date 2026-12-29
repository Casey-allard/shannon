"""Build exact one-label replacement domains from the pinned Ocean input."""
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

src = Path(sys.argv[1]).read_bytes()
assert sha256(src).hexdigest() == 'da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e'
seed = json.loads(src)['seed']
edges = ('BH BV TH TV TI TG IG IH GV IX XV JH KV JG KI JK LH LR LI LV '
         'RI RV GL JR KL YH YK YR YZ YW ZH ZV ZK ZR WV').split()


def hood(i):
    axes = [[(i//p+d) % 7*p for d in (-1, 0, 1)] for p in (1, 7, 49, 343, 2401)]
    return {sum(t) for t in product(*axes)}


words = set().union(*seed.values())
escape = {i for i in words if len(words.intersection(hood(i))) == 1}
assert len(escape) == 32 and {700, 11554} <= escape
for turned in [False, True]:
    s = {k: set(t)-escape for k, t in seed.items()}
    if turned:
        s.update(A=s['D'], D=s['A'], H=s['V'], V=s['H'])
    s.update(T=s['N'], I=s['A'], G=s['D'], X=s['N'] | s['D'], J=s['N'] | s['A'])
    s.update(L=s['T'], R=s['G'], K=s['G'], Y=s['I'], Z=s['T'], W=s['X'])
    for role in 'BHVTIGXLJRKYZW':
        targets = {j for pair in edges for i, j in (pair, pair[::-1]) if i == role}
        reserved = escape.union(*(s[j] for j in targets))
        avail = set(range(7**5)).difference(*(hood(i) for i in reserved))
        assert s[role] <= avail
        assert all(hood(i) & s[role] == {i} for i in s[role])
        print(role.lower() if turned else role, len(s[role]), len(avail))
        print(*sorted(s[role]))
        print(*sorted(avail))
