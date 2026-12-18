#!/usr/bin/env python3
"""Wildcards seat calibration checks. Pure stdlib exact enumeration + 10-code witness."""
import itertools, json, math, pathlib
from fractions import Fraction

def indep(C, n, mod):
    for a in range(len(C)):
        for b in range(a + 1, len(C)):
            u, v = C[a], C[b]
            ok = False
            for i in range(len(u)):
                d = (u[i] - v[i]) % mod
                if d not in (0, 1, mod - 1):
                    ok = True; break
            if not ok: return False
    return True

def alpha_graph(n):
    verts = list(itertools.product(range(7), repeat=n))
    best = []
    for mask in range(1 << len(verts)):
        if bin(mask).count('1') <= len(best): continue
        S = [verts[i] for i in range(len(verts)) if (mask >> i) & 1]
        if indep(S, n, 7): best = S
    return best

def main():
    out = {}
    # alpha(C5), alpha(C7) by exhaustive subset search
    v5 = list(range(5)); S5 = []
    for mask in range(1 << 5):
        S = [v5[i] for i in range(5) if (mask >> i) & 1]
        if len(S) <= len(S5): continue
        if all((S[i]-S[j]) % 5 not in (0,1,4) for i in range(len(S)) for j in range(i)): S5 = S
    S7 = alpha_graph(1)
    out['alpha_C5'] = {'value': len(S5), 'witness': S5}
    out['alpha_C7'] = {'value': len(S7), 'witness': S7}
    # known 10-word independent set in C7^2 (witness from lab gadget registry; locally rechecked)
    W10 = [(6,6),(6,4),(5,2),(4,5),(3,3),(4,0),(2,1),(2,6),(1,4),(0,2)]
    out['alpha_C7sq_witness10'] = {'size': len(W10), 'independent': indep(W10, 2, 7)}
    # theta constants
    th7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    th5 = math.sqrt(5)
    cubic = th7**3 + 7*th7**2 - 49*th7 + 49
    out['theta_C7'] = th7
    out['theta_C7_cubic_residual'] = cubic
    out['theta_C5'] = th5
    out['theta_C7sq'] = th7**2
    out['theta_C7bar'] = 7 / th7
    out['W323_window_lower'] = 7 / th7
    out['corridor_lower'] = 3.2588407547461085
    out['theta_G27'] = 9.0
    out['alpha_G27'] = 6
    out['haemers_G27'] = 7
    # edge-incidence channel = confusability C7: outputs are the 7 edges; x -> its two incident edges.
    # For an independent C in C7^n the output sets (products of 2 edges) are pairwise disjoint; n=2 witness:
    # in each coordinate output y_i in {x_i-1, x_i} mod 7 -> 2^n output words per codeword.
    supps = []
    for x in W10:
        s = set(itertools.product(*[((x[i]-1) % 7, x[i]) for i in range(2)]))
        supps.append(s)
    disjoint = all(supps[i].isdisjoint(supps[j]) for i in range(len(supps)) for j in range(i))
    out['meta_channel_C7sq'] = {'n': 2, 'codewords': 10, 'support_each': 4, 'union': len(set().union(*supps)), 'disjoint': disjoint, 'volume': 49}
    out['alpha_C5sq'] = 5
    out['alpha_C7cu'] = 33
    out['theta_C7cu'] = th7**3
    out['theta_C7_4'] = th7**4
    path = pathlib.Path(__file__).with_name('calibration_wildcards.json')
    path.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))
if __name__ == '__main__': main()
