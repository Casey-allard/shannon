"""Independent rational checks of the C7 mixed-pair proof constants and small cases."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import sys
sys.path.insert(0, str(next(p for p in Path(__file__).resolve().parents
                         if (p/'lakefile.toml').exists())/'scripts'))
from calibration_suite import c5_nonlinear_keyed_flat_4d


def lee(a,b,v=7):
    return min((a-b)%v,(b-a)%v)


def valid(pair):
    ds = {lee(i,j) for i,j in zip(*pair)}
    return 3 in ds or 1 not in ds


def check_constants():
    # A cubic bracket and a rational sqrt(2) bracket, no float thresholds.
    lo = Q("1.8019377358048382")
    hi = Q("1.8019377358048383")
    root = Q("1.4142135623730950")
    top = Q("1.4142135623730951")
    def polynomial(x):
        return x**3-x**2-2*x+1
    assert polynomial(lo)<0<polynomial(hi) and root**2<2<top**2
    assert lo>Q(9,5) and 1+hi-lo*lo<0 and 1+lo-hi*hi > -lo
    # R = 7 (1+x+sqrt(2))/(2 x^2+x+1)
    lower = 7*(1+lo+root)/(2*hi**2+hi+1)
    upper = 7*(1+hi+top)/(2*lo**2+lo+1)
    assert Q("3.174847921341") < lower < upper < Q("3.174847921342")
    assert lower**2>10 and upper**3<33
    assert (hi+Q(7,3))/(3*lo-1)<1
    # Raise all log inequalities to the 400th power to avoid transcendental
    # rounding. The root rates and r are replaced by rational lower bounds.
    r = 1+root/(1+hi)
    for m,t,z,target in [(Q("3.25884"), Q(3,40), Q(3,40), Q("1.375")),
                         (7*lo/(lo+2), Q(1,8), Q(9,100), Q("1.5905"))]:
        def exp_entropy(f):
            assert (400*f).denominator==1
            return f**(-int(400*f)) * (1-f)**(-int(400*(1-f)))
        g400 = (m/upper)**400
        assert z<=t and 2**int(200*t) < g400
        assert exp_entropy(z)*4**int(400*z) < r**400*g400
        assert target**400 < g400 * min(r**400/(hi-1)**int(400*z),
                                         exp_entropy(t)*2**int(200*t),
                                         (1+lo)**200)
    # In the basis 1,x,x^2, the relation x^3=x^2+2x-1 gives
    # xy=x+x^2-x^3=1-x. Check that A^2=T+2I by two-step counts.
    for i,j in product(range(7),repeat=2):
        assert sum(lee(i,k)==lee(k,j)==1 for k in range(7)) == 2*(i==j)+(lee(i,j)==2)
        assert sum(i in (k,(k+2)%7) and j in (k,(k+2)%7)
                   for k in range(7)) == 2*(i==j)+(lee(i,j)==2)


def check_fibers():
    for mask in range(1,128):
        s = [i for i in range(7) if mask & (1<<i)]
        if any(lee(i,j)==1 for i,j in combinations(s,2)):
            continue
        edges = sum(lee(i,j)==2 for i,j in combinations(s,2))
        assert len(s)<=3 and edges<3 and 6*edges<=4*len(s)
    # Exact common-neighbor construction in every one-letter case.
    for i,j in product(range(7),repeat=2):
        if lee(i,j)==3:
            continue
        k = i if lee(i,j)<=1 else next(k for k in range(7) if lee(i,k)==lee(j,k)==1)
        assert lee(i,k)==(lee(i,j)==2) and lee(j,k)==(i!=j)
    for code in ([(i,2*i%5) for i in range(5)],c5_nonlinear_keyed_flat_4d()):
        assert any({1,2} <= {lee(i,j,5) for i,j in zip(x,y)}
                   for x,y in combinations(code,2))


def check_sharp_pair():
    # Inner products within the four disjoint first-axis components:
    # e0, e1, and the e2 and e3 components of the two auxiliary vectors.
    s = Q(3,5)
    t = s/(1+s)
    def pieces(i,j):
        def at_zero(l):
            return Q(1) if l in (1,3,6) else s
        other = 1-s*s
        both = i in (4,5) and j in (4,5)
        return (at_zero(i)*at_zero(j),
                other*int(i in (0,2) and j in (0,2)),
                other*(t**(int(i==5)+int(j==5))) if both else Q(0),
                other*(1-t*t)*int(i==j==5))

    def gram(x,y):
        ans = Q(0)
        for pattern in product(range(4),repeat=len(x)-1):
            value = Q(1)
            for i,k in enumerate(pattern):
                value *= pieces(x[i],y[i])[k]
            def translated(w):
                if 1 in pattern and w[pattern.index(1)]==2:
                    return (w[-1]-1)%7
                return w[-1]
            ans += value*(1 if translated(x)==translated(y) else s)
        return ans

    for x in product(range(7),repeat=2):
        for shift in product((-1,0,1),repeat=2):
            y = tuple((i+j)%7 for i,j in zip(x,shift))
            assert gram(x,y)==s**sum(a!=0 for a in shift)
    for j in (1,2,3):
        assert gram((0,)* (j+1), (2,)*j+(1,)) == 1-s**(2*j)*(1-s)


def square_test(localized=False):
    # Exhaustive maximum clique of the allowed-pair graph. Translation lets
    # us insist on the origin. The alphabet cube {0,2,4}^2 supplies nine.
    words = list(product(range(7),repeat=2))
    def allowed(x,y):
        if not localized:
            return valid((x,y))
        # J = {first coordinate}. Swapping coordinates handles the other J.
        d = tuple(lee(i,j) for i,j in zip(x,y))
        return max(d)>=2 and d!=(2,1)
    def max_extra(xs):
        best = 0
        while len(xs)>best:
            x,*xs = xs
            best = max(best,1+max_extra([y for y in xs if allowed(x,y)]))
        return best
    answer = 1+max_extra([y for y in words[1:] if allowed(words[0],y)])
    assert answer==9
    return answer


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    check_constants()
    check_fibers()
    check_sharp_pair()
    print("PASS: cubic, rational rate interval, P3 fibers, common neighbors, sharp pair, C5 controls")
    print("Maximum avoiding set in the square:",square_test())
    print("Maximum with localized avoidance on one coordinate:",square_test(localized=True))
