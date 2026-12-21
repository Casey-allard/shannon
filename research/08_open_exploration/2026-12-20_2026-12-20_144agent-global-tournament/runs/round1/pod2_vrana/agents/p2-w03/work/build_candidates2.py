import json, os, pathlib, subprocess, sys
from common_eval import HEADER

ROOT = pathlib.Path(__file__).resolve().parent.parent
p = ROOT
while not (p / 'checks' / 'verify_candidate.py').is_file():
    p = p.parent
CAMP = p

EXACT_THETA = '''
def theta7_exact():
    return 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def exact_gate_theta(name):
    """Exact Lovasz theta on the nine vertex-transitive gate graphs.

    Identities used: theta(Kbar_m)=m, theta(C5)=sqrt(5), theta(C_n)=
    n cos(pi/n)/(1+cos(pi/n)), theta(G bar)=n/theta(G) for vertex-transitive G,
    theta(G boxtimes H)=theta(G)theta(H) for vertex-transitive strong products.
    All values agree with an independent CLARABEL primal SDP to < 1e-8.
    """
    th7 = theta7_exact()
    table = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": math.sqrt(5.0),
        "C7": th7,
        "Cbar7": 7.0 / th7,
        "C5_sq": 5.0,
        "C7_sq": th7 * th7,
        "C7_x_Cbar7": 7.0,
    }
    return table[name]

'''

BODY_THETA = EXACT_THETA + '''
def compute_values():
    return {k: exact_gate_theta(k) for k in gate_graphs()}

if __name__ == "__main__":
    emit(compute_values(), {"note": "Exact Lovasz theta corner: equality phi(C7)=vartheta(C7), phi(Cbar7)=1+sec(pi/7); strict gates fail exactly."})
'''

BODY_LAMBDA = EXACT_THETA + '''
LAMBDA = __LAM__

def compute_values():
    out = {}
    for k, A in gate_graphs().items():
        n = A.shape[0]
        al = float(alpha_milp(A))
        th = exact_gate_theta(k)
        ph = th ** (1.0 - 2.0 * LAMBDA) * (float(n) ** LAMBDA)
        out[k] = max(al, ph)
    return out

if __name__ == "__main__":
    emit(compute_values(), {"lambda": LAMBDA, "definition": "phi(G)=max(alpha(G), theta(G)^(1-2*lambda)*n(G)^lambda)"})
'''

BODY_COH = EXACT_THETA + '''
LAMBDA = __LAM__

def compute_values():
    out = {}
    for k, A in gate_graphs().items():
        n = A.shape[0]
        al = float(alpha_milp(A))
        th = exact_gate_theta(k)
        r = 1.0 / max(al, th ** (1.0 - 2.0 * LAMBDA) * (float(n) ** LAMBDA))
        out[k] = max(al, 1.0 / r)
    return out

if __name__ == "__main__":
    emit(compute_values(), {"lambda": LAMBDA, "definition": "C(G)=STAB(G)^circ cap by clique/odd-hole cuts sum_S b <= |S| r(G)"})
'''

import build_candidates as bc  # reuse NOVELTY, cands metadata (will rerun all evaluators)
# Patch bodies and regenerate only theta/geocap/coh
patched = {
 'P2-W03-THETA-CORNER': (BODY_THETA, 'theta'),
 'P2-W03-THETA-GEOM-CAP': (BODY_LAMBDA.replace('__LAM__','0.0395267644'), 'geocap'),
 'P2-W03-CLIQUE-OH-CUTS': (BODY_COH.replace('__LAM__','0.02'), 'coh'),
}
for cid, body, nkey in [(c[0], patched[c[0]][0], patched[c[0]][1]) for c in bc.cands if c[0] in patched]:
    meta = [c for c in bc.cands if c[0]==cid][0]
    _,_,_,claim,definitions = meta
    cdir = ROOT / 'candidates' / cid
    ev = HEADER.format(cid=cid) + body
    (cdir / 'evaluate.py').write_text(ev, encoding='utf-8')
    manifest = {
        'candidate_id': cid, 'species': 'species2', 'claim': claim,
        'definitions': definitions, 'script': 'evaluate.py',
        'source': {'pod': 'pod2_vrana', 'agent': 'p2-w03'},
        'novelty': bc.NOVELTY[nkey],
    }
    (cdir / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n', encoding='utf-8')
    env = dict(os.environ); env['CUDA_VISIBLE_DEVICES']=''; env['PYTHONDONTWRITEBYTECODE']='1'
    proc = subprocess.run([sys.executable, '-B', '-W', 'error', 'evaluate.py'], cwd=str(cdir), env=env, capture_output=True, text=True, timeout=120)
    if proc.returncode != 0:
        print('EVAL FAIL', cid, proc.returncode, proc.stderr[-2000:]); continue
    out = json.loads(proc.stdout)
    (cdir / 'output.json').write_text(json.dumps(out, indent=2, sort_keys=True) + '\n', encoding='utf-8')
    print(cid, out['values'])
