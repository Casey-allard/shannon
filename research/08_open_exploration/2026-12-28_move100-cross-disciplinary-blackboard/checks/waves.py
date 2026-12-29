"""Independently check the fifteen-note instrument against pinned iter.json."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import cos, pi, sqrt, prod
import json
from pathlib import Path
import sys
from cover import library

if not __debug__:
    raise RuntimeError('Assertions required')


def notes(x):
    return tuple(x//7**k % 7 for k in range(5))


def apart(x,y):
    return any((a-b)%7 in (2,3,4,5) for a,b in zip(notes(x),notes(y)))


def check(data):
    seed = data['seed']
    patterns = data['inner'][0]
    payload = json.loads(Path(__file__).with_name('waves.html').read_text()
                         .split('id="score">')[1].split('</script>')[0])
    assert payload == [seed,patterns]
    groups = dict(seed)
    for role,body in zip('TIGYLJKZ',('N','A','D','A','N','NA','D','N')):
        groups[role] = sum((seed[c] for c in body),[])
    for g in groups.values():
        assert all(apart(x,y) for x,y in combinations(g,2))
    sep = {(i,j) for i,j in product(groups,repeat=2)
           if all(apart(x,y) for x,y in product(groups[i],groups[j]))}
    assert len(patterns)==18 and all(len(p)==3 for p in patterns)
    assert all(any(t in sep for t in zip(p,q)) for p,q in combinations(patterns,2))
    assert all(apart(x,y) for x,y in combinations(seed['N']+seed['A']+seed['D'],2))
    assert sum(len(seed[k]) for k in 'NAD') == 367
    total = sum(prod(len(groups[k]) for k in p) for p in patterns)
    assert total == 49496015 == 367**3+65152
    print('PASS all 153 pattern pairs, total',total,'rate',total**(1/15))


def sound():
    u = 1/(2*cos(pi/7))
    p = [(1+2*u)/7]+[2*(1+2*u*cos(2*pi*j/7))/7 for j in (1,2)]
    def wave(t):
        return sum(sqrt(2*w)*cos(2*pi*k*t) for w,k in zip(p,(7,1,2)))
    for d,target in enumerate([1,u,0,0,0,0,u]):
        actual = sum(wave(i/105)*wave(i/105+d/7) for i in range(105))/105
        assert abs(actual-target)<1e-13
    print('PASS discrete quadrature, powers 7,1,2',p)


def compare(data):
    sets = {a:list(map(notes,g)) for a,g in data['seed'].items()}
    body = dict(zip('TIGYLJKZQ',('N','A','D','A','N','NA','D','N','NAD')))
    @lru_cache(None)
    def counts(a,b):
        dist = Counter()
        for x,y in product(sets[a],sets[b]):
            ds=[min((i-j)%7,(j-i)%7) for i,j in zip(x,y)]
            dist[tuple(ds.count(i) for i in range(4))]+=1
        return dist

    # w = 2cos(2pi/7), x = 2cos(pi/7). Multiply each kernel by
    # (x+2)*den^4, which cancels between energy and mass.
    from melody import add, scale, mul, cos2, one, zero
    x = scale(cos2[3], -1)

    def positive(v):
        # Refine the unique root in [1,2] until sign is certified.
        assert v != zero
        lo,hi,D = 1,2,1
        while True:
            def bound(a):
                return sum(c*(lo if c>=0 else hi)**j*D**(2-j)
                           for j,c in enumerate(a))
            if bound(v)>0:
                return True
            if bound(scale(v,-1))>0:
                return False
            mid = lo+hi
            lo,hi,D = 2*lo,2*hi,2*D
            if mid**3+mid**2*D-2*mid*D**2-D**3 < 0:
                lo = mid
            else:
                hi = mid

    def evaluate(num,den):
        kernel=[]
        for d in range(4):
            base=scale(add(x,cos2[0]),den**4)
            a=scale(mul(add(x,cos2[1]),cos2[d]),num*den**3)
            b=scale(mul(add(x,cos2[2]),cos2[min(2*d,7-2*d)]),num**4)
            kernel.append((add(base,a,b),add(a,scale(b,4))))
        @lru_cache(None)
        def pair(a,b):
            v=e=zero
            for i,j in product(body.get(a,a),body.get(b,b)):
                for ds,f in counts(*sorted((i,j))).items():
                    z,w=scale(one,f),zero
                    for (k,h),d in zip(kernel,ds):
                        for _ in range(d):
                            z,w=mul(z,k),add(mul(w,k),mul(z,h))
                    v=add(v,z)
                    e=add(e,w)
            return v,e
        def rate(patterns):
            v=e=zero
            for p,q in product(patterns,repeat=2):
                z,w=one,zero
                for a,b in zip(p,q):
                    k,h=pair(a,b)
                    z,w=mul(z,k),add(mul(w,k),mul(z,h))
                v=add(v,z)
                e=add(e,w)

            assert positive(v)
            return e,v
        ep,vp=rate(['QQQ'])
        ec,vc=rate(data['inner'][0])
        return positive(add(mul(ec,vp),scale(mul(ep,vc),-1)))

    assert evaluate(1,1) and evaluate(19,20) and not evaluate(4,5)
    print('PASS coordinated minus repeated angular response at exp(-s)=1,19/20,4/5 has signs +,+,-')
    for t in range(5):
        lifts=sorted(a*a+c*c for a,c in product((-1,0,1),repeat=2) if (a+2*c)%5==t)
        assert lifts == ([1,2] if t else [0])


if __name__=='__main__':
    sound()
    data = library(sys.argv[1])
    check(data)
    compare(data)
