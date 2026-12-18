"""rt9: for a B-dominant m=3 PP failure, locate the failing OSL(G) with G in K = {H^a Q^b}."""
import sys
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/redteam')
from rt5_osl_search import prod_graph, mwis, mwis_cpsat, QH
def asG(nv, E, w):
    A = [[False] * nv for _ in range(nv)]
    for i, j in E: A[i][j] = A[j][i] = True
    return (nv, A, w)
for q, n in [([32, 21, 10, 10, 18], 189), ([23, 13, 7, 6, 16], 25), ([37, 19, 8, 8, 26], 322)]:
    Qg, Hg = QH(q, n)
    al = lambda G: mwis(G[0], [(i, j) for i in range(G[0]) for j in range(i + 1, G[0]) if G[1][i][j]], G[2])
    HQ = asG(*prod_graph(Hg, Qg)); HH = asG(*prod_graph(Hg, Hg)); QQ = asG(*prod_graph(Qg, Qg))
    for name, G in (("Q", Qg), ("H", Hg), ("Q^2", QQ), ("HxQ", HQ), ("H^2", HH)):
        lhs = al(asG(*prod_graph(G, Hg))); rhs = al(asG(*prod_graph(G, Qg))) + n * al(G)
        extra = ""
        if lhs != rhs:
            nv, E, w = prod_graph(G, Hg); extra = f" CP-SAT lhs {mwis_cpsat(nv, E, w)}"
        print(f"q={q} n={n} OSL({name}): lhs={lhs} rhs={rhs} {'FAIL deficit '+str(rhs-lhs) if lhs != rhs else 'ok'}{extra}", flush=True)
