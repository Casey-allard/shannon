"""Direct (definition-level) check of OSL(G) for G = Q^b, no CP-SAT:
   beta(G) = max over maximum-weight independent sets J of G of  alpha( G x Q  restricted so that (g,B) only for g in J ).
   OSL(G) <=> beta(G) == alpha(G x Q).   (Lemma 1.1(b) of port_capacity_round2 / Lemma O.1 here.)
Pure-python bitset B&B from o1 (independent of o4)."""
import itertools, sys
from o1_mwis import mwis, ladj, QADJ, bits

def power_graph(q, b):
    V = list(itertools.product(range(5), repeat=b))
    w = []
    for v in V:
        p = 1
        for l in v: p *= q[l]
        w.append(p)
    nbr = [0] * len(V)
    for i, u in enumerate(V):
        for j, v in enumerate(V):
            if i != j and all(a == c or ladj(QADJ, a, c) for a, c in zip(u, v)): nbr[i] |= 1 << j
    return V, w, nbr

def all_max_sets(nv, w, nbr, target):
    out = []
    def rec(cand, val, sel):
        if val == target: out.append(sel); 
        if not cand: return
        if val + sum(w[k] for k in bits(cand)) < target: return
        i = (cand & -cand).bit_length() - 1
        rec(cand & ~nbr[i] & ~(1 << i), val + w[i], sel | (1 << i))
        rec(cand & ~(1 << i), val, sel)
    rec((1 << nv) - 1, 0, 0)
    # keep only maximal (val == target sets are automatically maximal-weight; drop duplicates)
    return sorted(set(out))

if __name__ == "__main__":
    q = [int(t) for t in sys.argv[1].split(",")]; b = int(sys.argv[2])
    VG, wG, nG = power_graph(q, b)
    aG, _ = mwis(len(VG), wG, nG)
    Js = all_max_sets(len(VG), wG, nG, aG)
    VP, wP, nP = power_graph(q, b + 1)          # G x Q with the new coordinate last
    aGQ, selP = mwis(len(VP), wP, nP)
    print("q", q, "b", b, "alpha(Q^b)", aG, "#max sets", len(Js), "alpha(Q^(b+1))", aGQ)
    beta = 0
    for J in Js:
        Jset = {VG[k] for k in bits(J)}
        # forbid (x, B) for x not in J by zeroing them out of the candidate set
        allowed = 0
        for k, v in enumerate(VP):
            if v[-1] != 0 or v[:-1] in Jset: allowed |= 1 << k
        nbrR = [nP[k] & allowed for k in range(len(VP))]
        wR = [wP[k] if allowed >> k & 1 else 0 for k in range(len(VP))]
        val, sel = mwis(len(VP), wR, nbrR)
        beta = max(beta, val)
        print("  J =", ["".join("BAVHD"[l] for l in VG[k]) for k in bits(J)], " best core with B-section in J:", val)
    print("beta", beta, " delta_inf = alpha(GxQ) - beta =", aGQ - beta, " -> OSL(Q^%d) %s" % (b, "HOLDS" if aGQ == beta else "FAILS"))
