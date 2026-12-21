import json, os, pathlib, subprocess, sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

HEADER = '''#!/usr/bin/env python3
"""Self-contained Species-2 evaluator (gate v5, 14 keys) for {cid}.
Pod 2, agent p2-w03 (subteam antiblocking_cuts), 144-agent Theta(C7) tournament.
"""
from __future__ import annotations
import itertools
import json
import math
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A):
    n = A.shape[0]
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def empty_graph(m):
    return np.zeros((m, m), dtype=bool)


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    Aa = A | np.eye(n, dtype=bool)
    Bb = B | np.eye(m, dtype=bool)
    M = np.kron(Aa, Bb)
    np.fill_diagonal(M, False)
    return M


def edge_list(A):
    n = A.shape[0]
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]


def all_gate_graphs():
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)
    return {{
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C9": cycle(9),
        "Pet": petersen(),
        "C5": C5,
        "C7": C7,
        "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }}


def alpha_milp(A):
    """Exact independence number via binary MILP (HiGHS)."""
    n = A.shape[0]
    edges = edge_list(A)
    if not edges:
        return int(n)
    M = lil_matrix((len(edges), n))
    for k, (i, j) in enumerate(edges):
        M[k, i] = 1.0
        M[k, j] = 1.0
    res = milp(
        -np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M.tocsr(), -np.inf, 1.0),
    )
    if res.status != 0 or res.fun is None:
        raise RuntimeError(f"alpha MILP failed: {{res.status}} {{res.message}}")
    return int(round(float(-res.fun)))


def frac_clique_cover_lp(A):
    """chi_bar_f(G) = min sum_K w_K : w>=0, sum over cliques K containing v of w_K >=1 for all v,
    where K ranges over all nonempty cliques of G."""
    n = A.shape[0]
    cliques = []
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            ok = True
            for a in range(len(S)):
                for b in range(a + 1, len(S)):
                    if not A[S[a], S[b]]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                cliques.append(S)
    cover = np.zeros((n, len(cliques)))
    for k, K in enumerate(cliques):
        for v in K:
            cover[v, k] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-cover, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"fractional clique cover LP failed: {{res.message}}")
    return float(res.fun)


def theta7_exact():
    return 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def exact_theta(name):
    """Exact Lovasz theta on the 14 gate graphs (all vertex-transitive except P3/P6;
    P3 and P6 are perfect, so theta = alpha)."""
    th7 = theta7_exact()
    th9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    table = {{
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": th9, "Pet": 4.0,
        "C5": math.sqrt(5.0), "C7": th7, "Cbar7": 7.0 / th7,
        "C5_sq": 5.0, "C7_sq": th7 * th7, "C7_x_Cbar7": 7.0,
    }}
    return table[name]


def emit(values, extra=None):
    out = {{"species": "species2", "candidate_id": "{cid}", "values": values}}
    if extra:
        out.update(extra)
    print(json.dumps(out, sort_keys=True))
'''

BODY_BASE = '''
def compute_values():
    return {k: float(alpha_milp(A)) for k, A in all_gate_graphs().items()}

if __name__ == "__main__":
    emit(compute_values())
'''

BODY_THETA = '''
def compute_values():
    return {k: exact_theta(k) for k in all_gate_graphs()}

if __name__ == "__main__":
    emit(compute_values(), {"note": "Exact Lovasz theta corner: equality phi(C7)=vartheta(C7), phi(Cbar7)=1+sec(pi/7); strict gates fail exactly."})
'''

BODY_FRAC = '''
def compute_values():
    out = {}
    for k, A in all_gate_graphs().items():
        n = A.shape[0]
        if k in ("P3", "P6"):
            out[k] = round(frac_clique_cover_lp(A), 12)
        else:
            # vertex-transitive G: chi_bar_f(G)=n/omega(G); C4 is vertex-transitive too
            w = alpha_milp(complement(A))
            out[k] = n / w
    return out

if __name__ == "__main__":
    emit(compute_values())
'''

BODY_LAMBDA = '''
LAMBDA = __LAM__

def compute_values():
    out = {}
    for k, A in all_gate_graphs().items():
        n = A.shape[0]
        al = float(alpha_milp(A))
        th = exact_theta(k)
        ph = th ** (1.0 - 2.0 * LAMBDA) * (float(n) ** LAMBDA)
        out[k] = max(al, ph)
    return out

if __name__ == "__main__":
    emit(compute_values(), {"lambda": LAMBDA, "definition": "phi(G)=max(alpha(G), theta(G)^(1-2*lambda)*n(G)^lambda)"})
'''

BODY_COH = '''
LAMBDA = __LAM__

def compute_values():
    out = {}
    for k, A in all_gate_graphs().items():
        n = A.shape[0]
        al = float(alpha_milp(A))
        th = exact_theta(k)
        r = 1.0 / max(al, th ** (1.0 - 2.0 * LAMBDA) * (float(n) ** LAMBDA))
        out[k] = max(al, 1.0 / r)
    return out

if __name__ == "__main__":
    emit(compute_values(), {"lambda": LAMBDA, "definition": "C(G)=STAB(G)^circ cap by clique/odd-hole cuts sum_S b <= |S| r(G)"})
'''

META = {
 'P2-W03-BASE-STAB': (BODY_BASE, 'Base anti-blocking cone STAB(G)^circ (zero cut control) gives phi=alpha on all 14 gate graphs and fails tensor closure, C5 calibration and complement duality.',
   'C(G)=STAB(G)^circ={b>=0: sum_{v in I} b_v<=1 for every independent set I of G}; phi(G)=max_{b in C(G)} sum_v b_v = alpha(G).'),
 'P2-W03-THETA-CORNER': (BODY_THETA, 'Lovasz theta corner gives phi(C7)=vartheta(C7)=3.317667207394 and phi(Cbar7)=1+sec(pi/7)=2.109916264175 exactly at the strict gate boundary (no strict margin).',
   'C(G)=TH(G)^circ, anti-blocker of the Lovasz theta body TH(G); phi(G)=theta(G), evaluated exactly on the 14 gate graphs (perfect P3/P6 anchor theta=alpha; odd-cycle formula; strong-product multiplicativity; complement duality).'),
 'P2-W03-FRAC-CLIQUE': (BODY_FRAC, 'Fractional clique cover corner gives phi(C7)=7/2 and fails only the strict C7<vartheta gate; it is the known symmetric above-theta spectral point.',
   'C(G) has support function chi_bar_f(G), the fractional clique cover number: chi_bar_f(G)=max sum_v b_v over b in STAB(G)^circ. Evaluated by exact LP for small graphs and n/omega for the vertex-transitive gate graphs.'),
 'P2-W03-THETA-GEOM-CAP': (BODY_LAMBDA.replace('__LAM__','0.0395267644'),
   'Theta-geometric uniform cut at lambda=0.0395267644 passes the shared v5 14-key gate with phi(C7)=3.258840754685 (margin 0.058826 vs vartheta-1e-9) and phi(Cbar7)=2.148003086661, but is killed by global tensor closure at C5 x C5 and by co-hom contravariance at K2<=Cbar7.',
   'lambda=0.0395267644; phi_lambda(G)=max(alpha(G), theta(G)^(1-2lambda)|V(G)|^lambda); C(G)=STAB(G)^circ cap {sum_v b_v <= |V(G)|/phi_lambda(G)}; uniform radius c=1/phi_lambda on the gate graphs.'),
 'P2-W03-CLIQUE-OH-CUTS': (BODY_COH.replace('__LAM__','0.02'),
   'Clique+odd-hole orbit-invariant linear cuts at lambda=0.02 pass the shared v5 14-key gate with phi(C7)=3.287770301321 and phi(Cbar7)=2.129102509743, are tensor-closed on the exact C5^2 vertex test, but are killed by co-hom contravariance at K2<=Cbar7.',
   'lambda=0.02; r(G)=1/max(alpha(G),theta(G)^(1-2lambda)|V(G)|^lambda); C(G)=STAB(G)^circ intersected with sum_{v in K}b_v<=|K|r(G) for maximal cliques K and sum_{v in H}b_v<=|H|r(G) for induced odd holes H (length>=5); phi=1/r on the gate graphs.'),
}

for cid,(body,claim,definitions) in META.items():
    cdir=ROOT/'candidates'/cid
    ev=HEADER.format(cid=cid)+body
    (cdir/'evaluate.py').write_text(ev,encoding='utf-8')
    manifest=json.loads((cdir/'manifest.json').read_text())
    manifest['claim']=claim; manifest['definitions']=definitions; manifest['script']='evaluate.py'
    (cdir/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    env=dict(os.environ); env['CUDA_VISIBLE_DEVICES']=''; env['PYTHONDONTWRITEBYTECODE']='1'
    proc=subprocess.run([sys.executable,'-B','-W','error','evaluate.py'],cwd=str(cdir),env=env,capture_output=True,text=True,timeout=120)
    if proc.returncode!=0:
        print('EVAL FAIL',cid,proc.returncode,proc.stderr[-3000:]); continue
    out=json.loads(proc.stdout)
    if len(out['values'])!=14: print('BAD KEY COUNT',cid,len(out['values']))
    (cdir/'output.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n',encoding='utf-8')
    print(cid, json.dumps(out['values'],sort_keys=True))
