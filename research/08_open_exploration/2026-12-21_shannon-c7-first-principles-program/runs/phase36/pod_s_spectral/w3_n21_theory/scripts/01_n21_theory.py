#!/usr/bin/env python3
"""Phase 36: n21 7D hitting-space structure, 18+3 shear theorem/effective dimension, direct sums."""
import itertools,json,math,os,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));TH=7/(1+2*U);H3_R2=0.08125121108865319;H3_Rphi=0.1524906629536501
# D3 cap Lperp for L=(1,2,3)
L=[1,2,3];D3=list(itertools.product((0,1,6),repeat=3));sols=[d for d in D3 if sum(d[i]*L[i] for i in range(3))%7==0]
out={'theta':TH,'HminusL21':14*math.log(7)-21*math.log(TH),
     'D3_cap_Lperp':[list(x) for x in sols],'D3_cap_Lperp_size':len(sols),'v':[1,1,6],
     'distinct_shears_dim':'Hom(K18,F7^3)/Hom(K18,L): dim=6*3-6=12 => 7^12',
     'distinct_shears_7pow12':7**12,
     'effective_dim':'D3 cap Lperp={0,+-v}, v=(1,1,6), v.L=0; D21 depends on phi only via s(k)=v.phi(k) in K18* (dim6) => 7^6 effective',
     'effective_shears_7pow6':7**6,
     'direct_sums':{
       'n9bestR2_x2_plus_L3':{'R2':2*0.006290758767102833+H3_R2,'Rphi':2*0.516431574789006+H3_Rphi,'D':39*39*3},
       'n12bestR2_plus_n9bestR2':{'R2':0.043910864451+0.006290758767,'note':'=.050201623218'},
       'n15best_plus_n6bestR2':{'R2':0.028246191+0.021955432225,'note':'matches .050201623218 (rounding)'},
       'seven_lines':{'R2':7*H3_R2,'Rphi':7*H3_Rphi},
       'n18bestR2_plus_L3':{'R2':0.012581517534205666+H3_R2,'note':'same as n9bestR2^2 xor L3 .093832728623'}
     },
     'shear_lessons':{
       'n9':{'base_R2':0.04403495279187153,'split_product_R2':0.12528616388052471,'shear_R2':0.006290758767102833,
             'split_Rphi':0.4837978495669021,'shear_Rphi':0.516431574789006,
             'R2_reduction_vs_split_pct':100*(1-0.006290758767102833/0.12528616388052471),'Rphi_change_vs_split_pct':100*(0.516431574789006/0.4837978495669021-1)},
       'n18_n15best_plus_line':{'split_R2':0.10949740208865319,'shear_R2':0.040017,
                                'R2_reduction_pct':100*(1-0.040017/0.10949740208865319),
                                'still_above_n18_direct_best_0.012581517534':0.040017>0.012581517534,
                                'note':'w2 Phase34 shear value .040017; not computed by w3 here'}
     },
     'structure':{
       'extension':'K18 hitting dim6 in F7^18; L=<l> hitting line in F7^3; phi:K18->F7^3 linear; K21={(k,phi(k)+tL)} dim7 hitting for all phi (first nonzero block argument).',
       'effective_proof':'Orthogonality: d3.L=0; since D3 cap Lperp={0,+-v}, d3=0 gives (d18 in D18 cap K18perp,d3=0); d3=+v gives d18.k=-v.phi(k)=-s(k); d3=-v gives d18.k=+s(k). Thus D21 and all weights/Z/C/E,target,R2,Rphi depend only on linear functional s in Hom(K18,F7) (7^6 values); each s has 7^6 phi fibers with same metrics (7^12 total distinct K21 shears).',
       'D21_shear_formula':'D21(s)={(d18,0):d18 in D18 cap K18perp} union {(d18,+v):d18 in D18, d18.k=-s(k) for all k in K18} union {(d18,-v): d18.k=+s(k)}. s=0 gives product D18capK18perp x (D3capLperp).',
       'general_block_triangular':'Any diagonal blocks hitting and arbitrary off-diagonal maps from earlier blocks into later blocks preserve hitting by first nonzero diagonal component; direct sums are zero maps.',
       'prefix_junction':'C_i in[1/3,1]; Y in[0,ln3]; support types s1,s2_d1(adjacent),s2_d2(distance2),s3. Shear modifies D18 conditional on d3=+-v through s, changing early trie prefix probabilities and junction levels; can decrease sum Elog relative to target (R2) while Rphi may rise. Coordinate order changes R2/Rphi; target/D invariant under permutations.'
     },
     'candidate_s':['s=0 split/product baseline',
       'all 7^6-1 nonzero s in Hom(K18,F7) effective scan (117,649 values) rather than 7^12 shears',
       'rank1/coordinate-projection s (extend n9/n18 optimal coupling pattern), random/hillclimb from best n18 shears',
       'apply to K18=n9bestR2^2, n15best+line shear .040017, n12best+n6best, six lines, and general block triangular maps',
       'coordinate permutations/interleavings; monitor R2 and Rphi; R2<=Rphi']}
# random hitting verification for K18=6 lines, random phi 3x6
kbase=[]; 
for b in range(6):
 row=[0]*18;row[3*b:3*b+3]=[1,2,3];kbase.append(row)
params=np.array([a for a in itertools.product(range(7),repeat=7) if any(a)],dtype=np.int64)
rng=np.random.default_rng(36);checks=[]
for t in range(3):
 phi=rng.integers(0,7,size=(3,6));rows=np.zeros((7,21),dtype=np.int64)
 for i in range(6):rows[i,:18]=kbase[i];rows[i,18:]=phi[:,i]
 rows[6,18:]=L
 vals=(params@rows)%7;hit=np.any((vals==3)|(vals==4),axis=1)
 checks.append({'nonzero_elements':int(len(params)),'violations':int(np.sum(~hit))})
out['tests_18plus3']={'K18':'six direct-sum hitting lines dim6','checks':checks}
with open(os.path.join(OUT,'01_n21_theory.json'),'w') as f:json.dump(out,f,indent=2)
print('HminusL21',out['HminusL21']);print('D3cap',sols);print('direct',out['direct_sums']);print('checks',checks)
