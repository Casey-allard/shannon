"""rt7: which structural property separates m=2 PP successes from failures?
P1: B lies in a maximum-weight independent set of Q.  P2: some optimal Q^2 code contains BB
(test: alpha_w(Q^2 - N[BB]) + q_B^2 == alpha_w(Q^2)). Exact by brute force over Q^2 (25 vertices)."""
import sys, random, itertools, math
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/redteam')
from rt_lib import *
A = adjacency(5, QE)
def best(q, forced=None):
    V = list(itertools.product(range(5), repeat=2)); W = {v: q[v[0]] * q[v[1]] for v in V}
    if forced: V = [v for v in V if v == forced or not conf_words(A, v, forced)]
    # exact MWIS by branch on 25 vertices
    nb = {v: [u for u in V if u != v and conf_words(A, u, v)] for v in V}
    bestv = [0]
    def rec(cand, val):
        if not cand: bestv[0] = max(bestv[0], val); return
        if val + sum(W[c] for c in cand) <= bestv[0]: return
        v = max(cand, key=lambda c: W[c]); rest = [c for c in cand if c != v]
        rec([c for c in rest if c not in nb[v]], val + W[v]); rec(rest, val)
    if forced: rec([v for v in V if v != forced], W[forced])
    else: rec(V, 0)
    return bestv[0]
def _main():
  rng = random.Random(9); tab = {}
  for t in range(int(sys.argv[1])):
      qb = rng.randint(3, 50); q = [qb] + [rng.randint(1, qb) for _ in range(4)]; n = rng.randint(qb, 12 * qb)
      aq = alpha_w_highs(5, QE, q, 1)[0]; P1 = q[0] + max(q[2], q[3]) == aq
      a2 = best(q); P2 = best(q, (0, 0)) == a2
      v = alpha_w_highs(6, HE, H_weights(q, n), 2)[0]; ok = v == Z(2, [1, aq, a2], n)
      tab.setdefault((P1, P2), [0, 0])[0 if ok else 1] += 1
  for k, (o, f) in sorted(tab.items()):
      print(f"B in max set of Q={k[0]!s:5}  BB in some optimal Q^2 code={k[1]!s:5}: PP(m=2) holds {o}, fails {f}")
  q = [37, 19, 8, 8, 26]; print("baseR5: P1 =", q[0] + 8 == 45, " P2 =", best(q, (0, 0)) == best(q))

if __name__ == "__main__":
    _main()