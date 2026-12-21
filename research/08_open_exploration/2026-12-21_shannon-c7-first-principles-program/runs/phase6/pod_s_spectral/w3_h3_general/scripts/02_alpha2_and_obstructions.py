#!/usr/bin/env python3
"""Phase 6: alpha=2 complements, Mycielski complements, and constant-H3 obstructions."""
import json
import math
import os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)

out = {}
out['fixed_alpha_ramsey_caps'] = {
    'identity': 'For G=bar H with H triangle-free (alpha(G)<=2), alpha(G^2)=omega(H OR H)<=R(3,3)-1=5.',
    'alpha2': {
        'alpha_G_sq_upper': 5,
        'alpha_ratio_upper': '5/4 = 1.25',
        'sharp_examples': 'C5 and Mycielski complements M_k (w2 exact alpha(M_k^2)=5 for all k)',
        'rho2_note': 'rho2(M_k)=2 for k=0..3; alpha(M_k^2)=5 exact => R(M_k,M_k)>=5/4, bounded at n=2. Higher powers open.'
    },
    'alpha3': {
        'alpha_G_sq_upper': 17,
        'alpha_ratio_upper': '17/9 = 1.888888...',
        'sharp_example': 'Paley17 (alpha=3, alpha(P17^2)=17 exact by line code + theta=sqrt17)',
        'rho2_note': 'rho2(P17)=3 (our SCS 3.000000000008) => R(P17,P17)=17/9 numerically; rho2(P17^2)=17 exact by sandwich.'
    },
    'alpha4': {
        'alpha_G_sq_upper': 'R(5,5)-1 (unknown, >=43)',
        'example': 'Paley37: alpha=4 exact (our MILP), alpha(P37^2)=37 exact by line code + theta=sqrt37',
        'rho2_note': 'rho2(P37)=4.018854971 (our SCS eps=1e-6, optimal); R(P37,P37)=37/rho^2 = 2.29085 (conservative rho<=4.02: 2.28955)'
    }
}
out['mycielski_complements'] = {
    'definition': 'M_k = complement of the k-th iterated Mycielski graph H_k of C5; H_k triangle-free.',
    'known': 'alpha(M_k)=2; rho2(M_k)=2 (Phase1 for k=0..3); alpha(M_k^2)=5 exactly for all k (w2/Ramsey).',
    'theta_data_phase1': [2.236068, 2.399708, 2.529419, 2.638749],
    'higher_powers': (
        'For G=bar H, alpha(G^n)=omega(H^{OR n}). Edges of a clique are n-coloured with each color class '
        'triangle-free, so alpha(G^n)<=R_n(3) (n-colour triangle Ramsey). Known multicolor triangle Ramsey numbers '
        'grow superexponentially in n (recent breakthrough), so this gives no finite exponential bound on '
        'Theta(G); it does not bound sup_n R_n(3)^{1/n}. Conversely no lower bound growth for fixed H is proved.'
    ),
    'open_context': (
        'Whether sup{Theta(G): alpha(G)<=2} is finite is a well-known open question (Alon, ISIT 2009 talk); '
        'Xu-Radziszowski show the supremum over alpha=2 is not attained by any finite graph power. Hence the '
        'alpha=2 (Mycielski complement) route cannot presently be resolved and gives no falsifier.'
    ),
    'links': ['https://uat.itsoc.org/resources/videos/isit2009/alon/Alon2009.pdf',
              'https://ar5iv.labs.arxiv.org/html/1201.0304']
}
out['other_alpha2_vertex_transitive'] = {
    'Clebsch_complement': 'alpha=2; alpha(G^2)=5 by R(3,3) cap',
    'HoffmanSingleton_complement': 'alpha=2; alpha(G^2)=5 by R(3,3) cap',
    'Gewirtz_complement': 'alpha=2; alpha(G^2)=5 by R(3,3) cap',
    'conclusion': 'At n=2 no alpha=2 graph can exceed alpha(G^2)/rho2(G)^2=5/4 (rho2>=2); cannot beat Paley37. Higher powers all fall under the open alpha=2 capacity question.'
}
out['paley_conditional_falsifier'] = {
    'proved': 'Theta(P_q)=theta(P_q)=sqrt(q) for all Paley prime powers q=1 mod4 (line code of size q in P_q^2).',
    'implication': 'If rho2(P_q)=o(sqrt q) along a sequence of Paley orders, then Theta(P_q)/rho2(P_q)->infinity, refuting finite-constant H3.',
    'numerics_rho2_over_sqrtq': {'13': 3 / math.sqrt(13), '17': 3 / math.sqrt(17),
                                 '29': 4.003817 / math.sqrt(29), '37': 4.018855 / math.sqrt(37)},
    'known_clique_upper_bound': 'Hanson-Petridis: alpha(P_q)=omega(P_q) <= sqrt(q/2)+1 for prime q=1 mod4; this only forces q/alpha^2 >= ~2, not unbounded.',
    'status': 'No proof of o(sqrt q) for rho2(P_q); Paley gives improved lower bounds but not yet an unbounded-ratio falsifier.'
}
with open(os.path.join(OUT, '02_alpha2_and_obstructions.json'), 'w') as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))
