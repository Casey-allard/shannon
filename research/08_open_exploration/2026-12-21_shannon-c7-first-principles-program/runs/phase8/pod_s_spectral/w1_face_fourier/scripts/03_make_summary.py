import json,os
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
with open(os.path.join(OUT,'01_face_vertices.json')) as fh: f=json.load(fh)
with open(os.path.join(OUT,'02_renyi2_collision.json')) as fh: g=json.load(fh)
s={
 'worker':'c7-s-w1','phase':'phase8','topic':'u1-face entropy floor H(p)>=(2/3)n ln7, Renyi-2 collision target ||p||2^2<=7^{-2n/3}',
 'face_reformulation':'P_n={p>=0,sum=1: p_hat supported in {0} union Z}, Z=F7^n\\B^n, B={0,+-1,+-2}; dim kernel R_n=7^n-5^n+1. Equivalent Fourier zeros on B^n\\{0}.',
 'linear_code_class':'Uniform on H=K^perp with K hit {3,4}: Alon-Furedi rate<=1/3 => H>=(2/3)n ln7; direct sums attain equality; R>=0.08172655709>1/16.',
 'proved_general':'none for non-subgroup p; exact missing lemma: ||p||2^2<=7^{-2n/3} for all p in P_n (sufficient via H>=H2), or H(p)>=(2/3)n ln7 directly.',
 'n1_samples':f['n_results']['1'],'n2_samples':f['n_results']['2'],'n3_samples':f['n_results']['3'],
 'hyperplane_n3':f['hyperplane_n3'],'adaptive_collision':g['n_results'],'hyperplane_collision':g['hyperplane_n3'],
 'observations':f['conclusion'],
 'evidence':{'n2_max_collision_seen':0.06317315630984963,'n2_max_collision_source':'lead/w5 and earlier seed11 adaptive run; script seed20261221 found 0.0615977; 01 sample 0.0608271','n2_target':7**(-4/3),'n3_random_min_H':4.478590780871947,'n3_floor':2*__import__('math').log(7),'n3_hyperplane_equality':True},
 'status':'No proof of general entropy/Renyi2 floor; no counterexample found. n=2 and n=3 samples/vertices satisfy both. n=2 vertices are non-uniform (support 21, unequal weights) and no dimension-1 hitting code exists, so P_2 is not convex hull of subgroup/code uniforms. Remaining exact lemma open.'
}
with open(os.path.join(OUT,'summary.json'),'w') as fh: json.dump(s,fh,indent=1)
print('wrote summary')
