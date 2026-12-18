"""Search for OSL failures with the baseR5 core q=(37,19,8,8,26) and G = weighted C5 / C7 / random.
Uses n-independence of OSL (Lemma O.1): deficit(G) = alpha(GxQ) - beta(G), computed as
alpha(GxQ) + N*alpha(G) - alpha(GxH_N) with N large (N > total core weight)."""
import random, sys, itertools
from o1_mwis import osl_check, bits

def cyc(k):
    return [{(i - 1) % k, (i + 1) % k} for i in range(k)]

if __name__ == "__main__":
    q = [37, 19, 8, 8, 26]
    random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
    mode = sys.argv[2] if len(sys.argv) > 2 else "c5"
    trials = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    found = 0
    for t in range(trials):
        if mode == "c5":
            base = random.randint(20, 100)
            Gw = [base + random.randint(-base // 4, base // 4) for _ in range(5)]
            Gn = cyc(5)
        elif mode == "c7":
            base = random.randint(20, 60)
            Gw = [base + random.randint(-base // 4, base // 4) for _ in range(7)]
            Gn = cyc(7)
        else:
            k = random.randint(5, 8); p = random.uniform(0.25, 0.6)
            Gn = [set() for _ in range(k)]
            for i in range(k):
                for j in range(i + 1, k):
                    if random.random() < p: Gn[i].add(j); Gn[j].add(i)
            base = random.randint(10, 60)
            Gw = [base + random.randint(-base // 3, base // 3) for _ in range(k)]
        Nbig = 10 ** 6
        aH, rhs, aQ, aG, sQ, V = osl_check(Gn, Gw, q, Nbig)
        d = rhs - aH
        if d:
            found += 1
            print("FAIL deficit", d, "Gw", Gw, "G", [sorted(s) for s in Gn], "alpha(GxQ)", aQ, "alpha(G)", aG,
                  "core code", [V[k] for k in bits(sQ)], flush=True)
    print(mode, "trials", trials, "failures", found)
