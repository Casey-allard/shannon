import json, os, pathlib, subprocess, sys
from common_eval import HEADER, BODY_BASE, BODY_THETA, BODY_FRAC, BODY_LAMBDA, BODY_COH

ROOT = pathlib.Path(__file__).resolve().parent.parent
CAMP = ROOT.parents[4]  # agent dir -> agents -> round1 -> runs -> campaign
# compute campaign root robustly: find dir containing checks/verify_candidate.py
p = ROOT
while not (p / 'checks' / 'verify_candidate.py').is_file():
    p = p.parent
CAMP = p
print('campaign root', CAMP)

NOVELTY = {
 'base': {
   'closest_buckets': [1, 9, 16],
   'why_not_any_closed_bucket': 'Base anti-blocking cone STAB(G)^circ with alpha values; included as the zero-cut control and to record the tensor-closure failure b tensor c notin STAB(C5^2)^circ (not a closed engine).',
   'prior_art_queries': ['STAB(G)^circ tensor closure strong product', 'tensor-closed anti-blocking cone counterexample C5^2', 'fractional clique cover anti-blocking polar']
 },
 'theta': {
   'closest_buckets': [3, 10],
   'why_not_any_closed_bucket': 'Lovasz theta corner is the boundary self-dual spectral point (exact equality phi(C7)=vartheta); included only as the strict-inequality calibration baseline, not a new PSD claim.',
   'prior_art_queries': ['Lovasz theta corner convex corner strong product', 'Vrana quadratically closed corner theta body']
 },
 'frac': {
   'closest_buckets': [1, 16],
   'why_not_any_closed_bucket': 'Fractional clique cover point chi_bar_f (symmetric above-vartheta spectral point) as cut calibration; not a new bound, known bucket 1/16 value 7/2 on C7.',
   'prior_art_queries': ['fractional clique cover number strong product multiplicativity', 'chi_bar_f C7 7/2 anti-blocking corner']
 },
 'geocap': {
   'closest_buckets': [3, 10, 18, 26],
   'why_not_any_closed_bucket': 'Not a fixed-level PSD/Lasserre or rank relaxation: it is an orbit-invariant uniform linear cut capping STAB(G)^circ by phi_lambda(G)=max(alpha, theta^(1-2lambda) n^lambda), a crossed theta-geometric corner. It is killed globally by an explicit non-uniform C5 x C5 product witness, showing the 9-graph gate is only a finite shadow.',
   'prior_art_queries': ['theta geometric mean reflection mixture spectral point', 'curvature asymmetry complement reflection mixture F_t', 'minimal pyramid cap STAB(C7)^circ r_0=1/Theta(C7)', 'tensor-closed anti-blocking cuts strong product closure counterexample']
 },
 'coh': {
   'closest_buckets': [1, 2, 10, 26],
   'why_not_any_closed_bucket': 'Not a PSD/rank/entropy engine: an orbit-invariant clique+odd-hole linear cut family on STAB(G)^circ (polar adds only clique/odd-hole-scaled vectors). It passes the 9-graph gate at lambda=0.02 but fails tensor closure on C5 x Cbar7 with an explicit product witness.',
   'prior_art_queries': ['odd hole clique LP stable set anti-blocking cut', 'clique odd-hole inequalities anti-blocker cone', 'minimal pyramid cap K(r0) C7', 'C7 x Cbar7 tensor closure counterexample']
 }
}

def write_file(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding='utf-8')

cands = [
 ('P2-W03-BASE-STAB', BODY_BASE, 'base',
  'Base anti-blocking cone STAB(G)^circ gives phi=(2,3,4,2,3,2,5,10,7) on the nine gate graphs and fails tensor closure at C5^2 and the C5/C7 gate inequalities.',
  'C(G)=STAB(G)^circ={b>=0: sum_{v in I} b_v<=1 for every independent set I of G}; phi(G)=max_{b in C(G)} sum_v b_v (uniform radius c=1/phi for vertex-transitive graphs, equal to alpha(G)).'),
 ('P2-W03-THETA-CORNER', BODY_THETA, 'theta',
  'Lovasz theta corner gives phi(C7)=vartheta(C7)=3.317667207394 and phi(Cbar7)=1+sec(pi/7)=2.109916264175 exactly at the strict gate boundary (no strict margin).',
  'C(G)=TH(G)^circ, the anti-blocker of the Lovasz theta body TH(G); equivalently phi(G)=theta(G) computed by the standard primal SDP max <J,X>, Tr X=1, X_ij=0 on edges, X>=0. Tensor-closed and complement-dual with equality.'),
 ('P2-W03-FRAC-CLIQUE', BODY_FRAC, 'frac',
  'Fractional clique cover corner gives phi=(2,3,4,5/2,7/2,7/3,25/4,49/4,49/6) and fails only the strict C7<vartheta gate because phi(C7)=7/2=3.5.',
  'C(G)=QSTAB-compatible anti-blocking corner whose support function is chi_bar_f(G), the fractional clique cover number; on vertex-transitive G, chi_bar_f(G)=|V(G)|/omega(G) and phi(G)=chi_bar_f(G).'),
 ('P2-W03-THETA-GEOM-CAP', BODY_LAMBDA.format(lam=0.0395267644), 'geocap',
  'Theta-geometric uniform cut C(G)=STAB(G)^circ cap sum_v b_v<=n/phi_lambda(G), phi_lambda=max(alpha,theta^(1-2lambda)n^lambda) at lambda=0.0395267644 passes the 9-graph gate with phi(C7)=3.258840755, phi(Cbar7)=2.148003087, but fails tensor closure at C5 x C5.',
  'For lambda=0.0395267644 define phi_lambda(G)=max(alpha(G), theta(G)^(1-2lambda)*|V(G)|^lambda) and C(G)=STAB(G)^circ cap {sum_v b_v <= |V(G)|/phi_lambda(G)}; the uniform radius is c(G)=1/phi_lambda(G) and phi(G)=phi_lambda(G) on the nine vertex-transitive gate graphs.'),
 ('P2-W03-CLIQUE-OH-CUTS', BODY_COH.format(lam=0.02), 'coh',
  'Clique+odd-hole orbit-invariant linear cuts at lambda=0.02 pass the 9-graph gate with phi(C7)=3.28778..., phi(Cbar7)=2.12907..., but fail tensor closure at C5 x Cbar7 with explicit vertex product weight 1.20613.',
  'For lambda=0.02 put r(G)=1/max(alpha(G),theta(G)^(1-2lambda)|V(G)|^lambda). Define C(G)=STAB(G)^circ intersected with sum_{v in K} b_v<=|K|r(G) for every maximal clique K and sum_{v in H} b_v<=|H|r(G) for every induced odd hole H (length>=5). Uniform radius is r(G), hence phi(G)=1/r(G) on the nine gate graphs.'),
]

if __name__ == "__main__":
    for cid, body, nkey, claim, definitions in cands:
        cdir = ROOT / 'candidates' / cid
        cdir.mkdir(parents=True, exist_ok=True)
        ev = HEADER.format(cid=cid) + body
        write_file(cdir / 'evaluate.py', ev)
        manifest = {
            'candidate_id': cid,
            'species': 'species2',
            'claim': claim,
            'definitions': definitions,
            'script': 'evaluate.py',
            'source': {'pod': 'pod2_vrana', 'agent': 'p2-w03'},
            'novelty': NOVELTY[nkey],
        }
        write_file(cdir / 'manifest.json', json.dumps(manifest, indent=2) + '\n')
        env = dict(os.environ); env['CUDA_VISIBLE_DEVICES']=''; env['PYTHONDONTWRITEBYTECODE']='1'
        print('running evaluator', cid, flush=True)
        proc = subprocess.run([sys.executable, '-B', '-W', 'error', 'evaluate.py'], cwd=str(cdir), env=env, capture_output=True, text=True, timeout=120)
        if proc.returncode != 0:
            print('EVAL FAIL', cid, proc.returncode, proc.stderr[-2000:]); continue
        # validate json
        out = json.loads(proc.stdout)
        write_file(cdir / 'output.json', json.dumps(out, indent=2, sort_keys=True) + '\n')
        print('values:', out['values'], flush=True)
    print('done')
