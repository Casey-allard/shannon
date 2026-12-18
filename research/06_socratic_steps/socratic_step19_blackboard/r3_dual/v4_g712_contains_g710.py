"""v4: G710 (Step-18 vertex list) is a subset of Track M's G712 vertex list. Adjacency is a function of the
words (C_7^5 confusability), so G710 is an induced subgraph: phi(G712) >= phi(G710) for every spectral point."""
P18 = '/home/callard/shannon/research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic/g710_verts.txt'
PM = '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m/frames/U_closure_k2.txt'
def load(p):
    with open(p) as fh:
        return {tuple(int(t) for t in l.split()) for l in fh if l.strip()}
a, b = load(P18), load(PM)
extra = sorted(b - a)
print(f"|G710|={len(a)} |G712|={len(b)} G710 subset of G712: {a <= b}; extra vertices: {extra}")
assert a <= b and len(b - a) == 2
