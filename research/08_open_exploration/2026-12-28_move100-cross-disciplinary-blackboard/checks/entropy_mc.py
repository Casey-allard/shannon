"""Monte Carlo and transfer checks for the seven-cycle typewriter channel."""
import argparse
from bisect import bisect_right
from itertools import product, accumulate
from math import cos, pi, log, exp, sqrt, isclose
from random import Random
from statistics import mean, stdev

if not __debug__:
    raise RuntimeError("enable assertions")

Z = range(7)
pairs = [(x,y) for x in Z for y in Z if (x-y)%7 in (0,1,6)]
ten = {(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)}


def model(n, strength, drift=(0,)):
    # Open chain. One unary and two factors per incident edge.
    wave = [1-strength*cos(6*pi*j/7) for j in Z] if strength is not None else None
    first = wave if wave else [1.]*7
    def edge(t,x,y):
        if wave is None:
            return float(t%2 == 1 or (x,y) in ten)
        return wave[y]*wave[(y-x-drift[t%len(drift)])%7]*wave[(x+y-1)%7]
    steps = [[[edge(t,x,y) for y in Z] for x in Z] for t in range(n-1)]
    # Backward normalization gives an exact sequential sampler.
    h = [1.]*7
    for t in reversed(range(n-1)):
        rows = [[a*b for a,b in zip(row,h)] for row in steps[t]]
        h = list(map(sum, rows))
        steps[t] = [[a/s if s else 1/7 for a in row] for row,s in zip(rows,h)]
        h = [a/max(h) for a in h]
    p = [a*b for a,b in zip(first,h)]
    return [a/sum(p) for a in p], steps


def cdf(row):
    s = sum(row)
    if s == 0:
        return [], 0.
    c = list(accumulate(x/s for x in row))
    c[-1] = 1.
    return c,s


def ordinary(p,steps,draws,rng):
    n = len(steps)+1
    init = cdf(p)[0]
    tables = [[cdf(row)[0] for row in step] for step in steps]
    info, unresolved = [], []
    for _ in range(draws):
        x = bisect_right(init,rng.random())
        logp = log(p[x])
        a = (x+rng.getrandbits(1))%7
        b = (a-1)%7
        f,g = p[a],p[b]
        log_output_mass = log(f+g)
        f,g = f/(f+g),g/(f+g)
        for step,table in zip(steps,tables):
            j = bisect_right(table[x],rng.random())
            logp += log(step[x][j])
            x = j
            c = (x+rng.getrandbits(1))%7
            d = (c-1)%7
            f,g = f*step[a][c]+g*step[b][c], f*step[a][d]+g*step[b][d]
            log_output_mass += log(f+g)
            f,g = f/(f+g),g/(f+g)
            a,b = c,d
        info.append(-logp/(n*log(2)))
        unresolved.append((log_output_mass-logp)/(n*log(2)))
    return [(mean(v),stdev(v)/sqrt(draws)) for v in (info,unresolved)]


def split_mass(p,steps):
    # Separate identical words from distinct rivals without subtractive cancellation.
    same = [a*a for a in p]
    diff = [p[x]*p[y] if x != y else 0. for x,y in pairs]
    scale = 0.
    for step in steps:
        d = [sum(t*step[x][a]*step[y][b] for t,(x,y) in zip(diff,pairs))
             + (sum(t*row[a]*row[b] for t,row in zip(same,step)) if a != b else 0.)
             for a,b in pairs]
        s = [sum(t*row[a]**2 for t,row in zip(same,step)) for a in Z]
        z = sum(s)+sum(d)
        same,diff = [v/z for v in s],[v/z for v in d]
        scale += log(z)
    return scale, sum(diff)


def rare(p,steps,draws,rng,look):
    # q_t(j|i) proportional to pair transition times future survival hint h_t(j).
    # A separate full backward recursion supplies a deterministic reference.
    n = len(steps)+1
    start = [p[a]*p[b] for a,b in pairs]
    matrices = [[[s[x][a]*s[y][b] for a,b in pairs] for x,y in pairs] for s in steps]
    def back(mat,h):
        return [sum(x*y for x,y in zip(row,h)) for row in mat]
    unit = [1.]*len(pairs)
    v,scale = unit,0.
    for mat in reversed(matrices):
        v = back(mat,v)
        s = max(v)
        scale += log(s)
        v = [x/s for x in v]
    truth = scale+log(sum(a*b for a,b in zip(start,v)))
    tables = []
    for t,mat in enumerate([[start]]+matrices):
        h = unit
        for later in reversed(matrices[t:t+look]):
            h = back(later,h)
            s = max(h)
            h = [x/s for x in h]
        tables.append([(c, [log(s/a) if a and s else 0. for a in h])
                       for c,s in (cdf([a*b for a,b in zip(row,h)]) for row in mat)])
    weights = []
    for _ in range(draws):
        i,total = 0,0.
        for table in tables:
            c,ratio = table[i]
            if not c:
                total = float('-inf')
                break
            i = bisect_right(c,rng.random())
            total += ratio[i]
        weights.append(total)
    top = max(weights)
    if top == float('-inf'):
        return truth,None,None,0.
    w = [exp(x-top) for x in weights]
    estimate = top+log(mean(w))
    relative_se = stdev(w)/sqrt(draws)/mean(w)
    ess = sum(w)**2/sum(x*x for x in w)
    return truth,estimate,relative_se,ess


def check():
    for strength in (None,0,.5,1):
        p,steps = model(4,strength)
        law = {}
        output = {}
        for x in product(Z, repeat=4):
            a = p[x[0]]
            for j,s in enumerate(steps):
                a *= s[x[j]][x[j+1]]
            if a:
                law[x] = a
                for b in product(range(2),repeat=4):
                    y = tuple((i+j)%7 for i,j in zip(x,b))
                    output[y] = output.get(y,0)+a/16
        assert isclose(sum(law.values()),1)
        direct = sum(a*sum(law.get(tuple((i+j)%7 for i,j in zip(x,b)),0)
                           for b in product((-1,0,1),repeat=4)) for x,a in law.items())
        exact,mc,_,_ = rare(p,steps,50,Random(10),4)
        total,share = split_mass(p,steps)
        assert isclose(exp(total)*(1-share),sum(v*v for v in law.values()))
        assert isclose(exp(total),direct)
        assert isclose(exp(exact),direct) and isclose(exp(mc),direct)
        if strength is None:
            # With one step of lookahead a ten-square pair must start identically.
            assert isclose(exp(rare(p,steps,50,Random(3),1)[1]),direct)
        entropy = lambda f: -sum(a*log(a,2) for a in f.values())/4
        hx = entropy(law)
        ambiguity = hx+1-entropy(output)
        for value,(avg,se) in zip((hx,ambiguity),ordinary(p,steps,4000,Random(2))):
            assert abs(value-avg) < 6*se+1e-10
        if strength is None:
            assert isclose(direct,.01) and abs(ambiguity)<1e-10
        if strength == 0:
            assert isclose(direct,(3/7)**4) and isclose(ambiguity,1)
    print("Four-site enumeration passed for all four laws.")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--n',type=int,default=64)
    parser.add_argument('--draws',type=int,default=4096)
    parser.add_argument('--seed',type=int,default=236)
    parser.add_argument('--look',type=int,default=8)
    parser.add_argument('--drift', type=int, nargs='+', default=[0],
                        help='cyclic sequence of edge phase shifts, e.g. 1 -1')
    args = parser.parse_args()
    if args.n<2 or args.n%2 or args.draws<2 or args.look<0:
        parser.error("use even n >= 2, draws >= 2 and look >= 0")
    check()
    for j,strength in enumerate((None,0,.5,1)):
        p,steps = model(args.n,strength,args.drift)
        rng = Random(args.seed+j)
        (hx,sx),(amb,sa) = ordinary(p,steps,args.draws,rng)
        true,mc,err,ess = rare(p,steps,args.draws,rng,args.look)
        total,share = split_mass(p,steps)
        assert isclose(total,true)
        if mc is None:
            print(f"{str(strength):>4} H={hx:.6f} amb={amb:.6f} pair={exp(true):.6g}"
                  " MC unavailable: no survivors, increase --look")
            continue
        print(f"{str(strength):>4} H={hx:.6f}±{sx:.6f} amb={amb:.6f}±{sa:.6f}"
              f" pair={exp(true):.6g} MC={exp(mc):.6g} relSE={err:.3g}"
              f" ESS={ess:.1f} distinct={exp(total)*share:.6g} root={exp(-true/args.n):.6f}")
