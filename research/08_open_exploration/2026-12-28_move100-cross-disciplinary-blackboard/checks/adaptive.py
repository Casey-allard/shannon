"""Interval check of ADAPTIVE. The file of candidate scores has no trusted bounds."""
from functools import lru_cache
from itertools import combinations, product
from math import prod
from pathlib import Path

from history import D, I, K, canon, dist, factor, u, verify, weight


def histories(d):
    if d == 0:
        return [()]
    if d == 1:
        return [(0,)]
    return sorted({canon(h+(x,)) for h in histories(d-1) for x in factor(h)[0]})


def child(h, x, y):
    if not h:
        return (0,), (y-x+3) % 7-3
    t = h+(x,)
    return canon(t), y if canon(t) == t else -y


def read():
    new, tasks = {}, {}
    for line in Path(__file__).with_name("adaptive_dual.txt").read_text().splitlines():
        tag, key, *entries = line.split()
        if key == "prices":
            assert tag not in tasks
            rows = tasks[tag] = {}
            k = "prices"
        else:
            h = () if key == "*" else tuple(map(int, key.split(",")))
            if tag == "V":
                assert h not in new
                new[h] = list(map(I, entries))
                continue
            k = tag, h
        assert k not in rows
        rows[k] = [I(int(v))/10000000 for v in entries]
    assert set(new) == set(histories(2)+histories(3))
    return new, tasks


channels, jobs = read()
slope = I("4.25")
center = slope-I(2).log()-(slope*(slope-2*I(2).log())).sqrt()
slack = (-I("1.95")*slope).exp()


@lru_cache(None)
def observation(h, modified):
    xs, p, _, _, _, base = factor(h)
    if modified:
        raw = iter(channels[h])
        mat = [[next(raw) if not a.zero() else I(0) for a in row] for row in base]
        assert next(raw, None) is None
        assert all(v.l > 0 for v in channels[h])
        V = [[v/sum(row) for v in row] for row in mat]
    else:
        V = base
    marginal = list(map(sum, p))
    m = [sum(a*b for a, b in zip(marginal, col)) for col in zip(*V)]
    H = [[I(0) for _ in m] for _ in xs]
    for j, z in enumerate(m):
        ids = [i for i in range(len(xs)) if not V[i][j].zero()]
        assert 1 <= len(ids) <= 3
        assert all(dist(xs[i], xs[k]) <= len(ids)-1 for i in ids for k in ids)
        for i in ids:
            H[i][j] = (z/(marginal[i]*V[i][j])).log()
            if len(ids) == 3:
                H[i][j] -= slack
                if all(dist(xs[i], xs[k]) <= 1 for k in ids):
                    H[i][j] -= center
    return xs, p, V, marginal, m, H


def blend(t, left, right):
    assert left.keys() == right.keys()
    return {k: t*v+(1-t)*right[k] for k, v in left.items()}


def certify(job, loss, thresholds):
    task, kind = job
    assert kind in "+01"
    rows = jobs[job].copy()
    first, second, third = rows.pop("prices")
    assert min(first.l, second.l, third.l) >= 0
    rho = thresholds[2]

    def scores(d, tag, mode, future=None, price=None):
        out = {}
        for h in histories(d):
            xs, p, V, marginal, m, H = observation(h, mode)
            data = iter(rows.pop((tag, h)))
            r = [next(data) for _ in m]
            norm = sum(v*x.exp() for v, x in zip(m, r)).log()
            r = [x-norm for x in r]
            if future is None:
                # Posterior surprise less the entropy price for the target radius.
                g = [[x-loss-slope*rho for x in row] for row in H]
            else:
                # Normalize the hidden-frame test separately at each node.
                g = [[next(data) if not v.zero() else I(0) for v in row] for row in V]
                err = D(0)
                for i, x in enumerate(xs):
                    for j, y in enumerate(xs[:i+1]):
                        if p[i][j].zero():
                            assert all(a.zero() or b.zero() for a, b in zip(V[i], V[j]))
                            continue
                        mass = sum(a*b/z*((s+t)/2).exp() for a, b, z, s, t in zip(
                            V[i], V[j], m, g[i], g[j]))
                        excess = (mass*marginal[i]*marginal[j]/p[i][j]).log()
                        if future:
                            excess -= (future[child(h, x, y)]+future[child(h, y, x)])/2
                        if price is not None and dist(x, y) == 2:
                            excess += price
                        err = max(err, excess.u)
                g = [[v-err for v in row] for row in g]
            assert next(data, None) is None
            for i, x in enumerate(xs):
                out[h, x] = sum(a*(b+c) for a, b, c in zip(V[i], r, g[i]))
        return out

    modified = kind != "0"
    if task == "E":
        assert third.zero()
        target = scores(2, "E", modified)
    else:
        if task == "D":
            continuation = scores(3, "D", True)
        else:
            assert task in "FG"
            policy = task == "G"
            entropy = scores(3, "U", policy)
            saving = scores(3, "A", policy, {})
            continuation = blend(I(".6"), entropy, {k: v/2 for k, v in saving.items()})
        target = scores(2, "P", modified, continuation, third)

    if kind == "0":
        # Pure unmodified score at the reference three-letter marginal.
        assert average(2, target).l > D(".012")
    t = I(1)
    if kind != "+":
        t = I(dict(E=".55", D=".55", F=".72", G=".65")[task])
        # The two witnesses MUST be feasible separately before the mask is chosen.
        target = blend(t, target, scores(2, "S", modified, {}))
    for d, price in [(1, second), (0, first)]:
        target = scores(d, "R", False, target, price)
    assert not rows
    root = I(min(x.l for x in target.values()))
    # No distance credit for a subset of the stage-three coordinates.
    return (root+first*thresholds[0]+second*thresholds[1]).l


def average(d, target):
    total = mass = I(0)
    for h in histories(d):
        for x in factor(h)[0]:
            # Translation cancels. Nonconstant canonical histories have two orientations.
            v = sum(weight(h+(x,)+r) for r in product(range(7), repeat=4-d))
            w = v*(2 if any(h) else 1)
            total += w*target[h, x]
            mass += w
    return total/mass


def nonsingular(matrix):
    if not matrix:
        return True
    row = matrix[0]
    for j, a in enumerate(row):
        if a.u < 0 or a.l > 0:
            return nonsingular([
                [e-(v[j]/a if a.l > 0 else (-v[j])/(-a))*b
                 for k, (e, b) in enumerate(zip(v, row)) if k != j]
                for v in matrix[1:]])
    return False


def check_ranks():
    for d in range(4):
        for h in histories(d):
            xs, p, L, _, _, V = factor(h)
            if not h:
                assert nonsingular([row[:7] for row in V])
            for i in range(len(xs)):
                ys = [j for j, a in enumerate(p[i]) if not a.zero()]
                zs = [k for k, a in enumerate(L[i]) if not a.zero()]
                assert any(nonsingular([[L[j][k] for k in sub] for j in ys])
                           for sub in combinations(zs, len(ys)))
    print("Original initial observation and all conditional frame ranks verified")


def run(loss, thresholds):
    for i in [1, 2]:
        verify(i, thresholds[i-1], "theta", thresholds[:i-1], loss=loss)
    assert set(jobs) == {t+k for t in "EDFG" for k in "+01"}
    bounds = {job: certify(job, loss, list(map(I, thresholds))) for job in jobs}
    final = {}
    for h in histories(3):
        xs, _, V, _, _, H = observation(h, False)
        for i, x in enumerate(xs):
            final[h, x] = sum(a*b for a, b in zip(V[i], H[i]))-loss-slope*I(thresholds[2])
    assert average(3, final).l > D(".05")
    print("Original third-step scores above .012 and final above .05 at reference")
    for job, v in bounds.items():
        print(job, "lower margin", v.quantize(D("0.0000001"), rounding="ROUND_FLOOR"))
    assert min(bounds.values()) > D("0.000001")
    print("All direct and blended tests passed for", thresholds)


check_ranks()
run((1+2*u).log(), [".02925", ".01315", ".011"])
run((I(7)/I("3.30")).log(), [".0274", ".0116", ".01"])
# TRANSCRIPT deletes up to 3% of sites and retains the original absolute target.
run((I(7)/I("3.306")).log(), [".0274", ".0116", ".01031"])
assert (I(".97")*I(".01031")).l > D(".01")
assert (I("3.315").log()-I(".03")*I("1.28")-I(".97")*I("3.306").log()).l > 0

theta = 7/(1+2*u)
ambient = sum(weight(x) for x in product(range(7), repeat=5))/7**5
gamma = (prod([K[0]]*10)/ambient).log()/4
assert D("1.2782297593") < gamma.l < gamma.u < D("1.2782297594")
assert (I(".12")*(gamma-theta.log())).l > D(".00947")
# TREE_LAWS and SHUFFLED. One repeated pair, then four shared prefixes.
diagonal = 7*factor(())[1][0][0]
assert D(".45498") < diagonal.l < diagonal.u < D(".45499")
assert (7*diagonal/I("3.25")).u < D(".98")
assert (1+2400*I(".03")/I(".97")).u < D("3.25")**4
assert (4*I(7).log()-5*theta.log()).l > 0
assert (I("1.25")*I("3.25").log()).l > D("1.47")
print("Adaptive transcript gain, tree contraction and fifth-moment thresholds verified")
menu = 5*theta.log()-4*gamma
assert D(".8833904") < menu.l < menu.u < D(".8833905")
assert (theta.log()*(1+I(".97")*(1-theta.log()/I(7).log()))).l > D("1.645")
print("Site menu exponent and seeded Shannon entropy verified")
