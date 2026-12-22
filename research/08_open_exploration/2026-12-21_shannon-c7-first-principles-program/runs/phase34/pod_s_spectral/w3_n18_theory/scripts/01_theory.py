#!/usr/bin/env python3
"""Phase 34: n18 6D hitting-space structure, block-triangular shear theorem verification, direct-sum arithmetic."""
import itertools,json,math,os,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));TH=7/(1+2*U)
# n9 lesson numbers (Phase28/30)
base_R2=0.04403495279187153; n9shear_R2=0.006290758767102833
base_Rphi=0.331307186613252; H3_RJ=0.08125121108865319; H3_Rphi=0.1524906629536501
out={'theta':TH,'U':U,'HminusL18':12*math.log(7)-18*math.log(TH),
     'HminusL9':6*math.log(7)-9*math.log(TH),'rate':'dim6=n/3=1/3 tight (Alon-Furedi)'}
# direct sums
out['direct_sums']={
 'n9bestR2_x2':{'R2':2*n9shear_R2,'Rphi':2*0.516431574789006,'Rfull':2*0.003175784868793885,'RJ':2*(-0.020822570099733095)},
 'n6bestR2_x3':{'R2':3*0.02195543222542118,'Rphi':3*0.312163109,'note':'Rphi uses order-min orbit5 table .312163109; R2 matches task .065866297'},
 'n12bestR2_plus_n6bestR2':{'R2':0.043910864+0.021955432,'note':'matches .065866296 (rounding)'},
 'n15bestR2_plus_line':{'R2':0.028246191+H3_RJ,'Rphi_note':'needs n15 Rphi','RJ_plus':None},
 'six_lines':{'R2':6*H3_RJ,'Rphi':6*H3_Rphi},
 'n9_split_product':{'split_R2':base_R2+H3_RJ,'split_Rphi':base_Rphi+H3_Rphi,'shear_best_R2':n9shear_R2,'shear_best_Rphi':0.516431574789006,
                     'base_split_R2':base_R2,'base_Rphi':base_Rphi,
                     'R2_reduction_vs_split_pct':100*(1-n9shear_R2/(base_R2+H3_RJ)),
                     'R2_reduction_vs_base_pct':100*(1-n9shear_R2/base_R2),
                     'Rphi_change_vs_split_pct':100*(0.516431574789006/(base_Rphi+H3_Rphi)-1),
                     'Rphi_change_vs_base_pct':100*(0.516431574789006/base_Rphi-1)}
}
# block-triangular hitting verification: five n3 hitting lines + last n3 hitting line, random phi 3x5
kbase=[]
for b in range(5):
 row=[0]*15; row[3*b:3*b+3]=[1,2,3]; kbase.append(row)
L=[1,2,3];rng=np.random.default_rng(34);checks=[]
# all nonzero parameter vectors in F7^6
params=np.array([a for a in itertools.product(range(7),repeat=6) if any(a)],dtype=np.int64)
for t in range(10):
 phi=rng.integers(0,7,size=(3,5)) # columns are last3 lifts of five basis rows
 # generator rows: [kbase_i, phi[:,i]]; plus [0...,L]
 rows=np.zeros((6,18),dtype=np.int64)
 for i in range(5):
  rows[i,:15]=kbase[i]; rows[i,15:]=phi[:,i]
 rows[5,15:]=L
 # K elements = params @ rows mod7; verify every nonzero has coordinate3 or4
 vals=(params@rows)%7; hit=np.any((vals==3)|(vals==4),axis=1)
 checks.append({'phi':phi.tolist(),'nonzero_elements':int(len(params)),'violations':int(np.sum(~hit))})
out['block_triangular_Hitting_check']={'K15':'5 direct-sum hitting lines (1,2,3) on five 3-blocks; last block L=(1,2,3)','phi_shape':'3x5 arbitrary columns','checks':checks,
 'theorem':'For any k15 in hitting K15, t in F7, nonzero (k15,phi(k15)+tL): if k15!=0 hits in first15; if k15=0,t!=0 then tL hits last3. Hence hitting preserved for any linear phi; dim6 tight rate1/3.'}
out['structure']={
 'general_extension':'Partition 18=n+3 with K_n hitting dim n/3 and L hitting line in last3. K18={(k,phi(k)+tL):k in K_n,t in F7} has dim n/3+1=6 for n=15; arbitrary linear phi:K15->F7^3 preserves hitting.',
 'distinct_shears':'phi modulo L-valued functionals: Hom(K15,F7^3)/Hom(K15,L) dimension 5*(3-1)=10 => 7^10=282,475,249 distinct K18 shears per K15,L.',
 'general_block_triangular':'K built from hitting diagonal blocks K1,...,Km via upper/lower block triangular off-diagonal maps phi_{ij}: for any nonzero vector take first nonzero diagonal component, which lies in hitting K_i; hence arbitrary off-diagonal maps preserve hitting. Direct sums are zero maps; n18 n9best xor n9best allows arbitrary 9x3 map from first K9 into second block (distinct huge).',
 'D18_shear_formula':'D18(phi)={(d15,d3) in D15xD3: d3.L=0 mod7, d15 + phi^T d3 in K15^perp}. phi=0 gives D15capK15perp x (D3capLperp) product; nonzero phi couples factors.',
 'prefix_junction':'R2=sum_i E[-ln C_i]-target; split product adds R2; shear changes allowed d15 conditional on d3 and all prefix groups at/after junction; C_i in[1/3,1], Y_i in[0,ln3], support classes s=1,2,3. Elog_i can decrease under coupling while Rphi=E[phi(C)] sum-target may increase (nonmonotone).',
 'n9_lesson':'n9 shear of K6base+L: split product R2=.125285421 (base .044035+H3 .081251); shear best R2=.006290759; Rphi split .483798 vs shear .516432 (increases ~6.7% vs split). Thus shear lowered R2 far below split (and below base) while Rphi rose; optimizing R2 not monotone in Rphi.',
 'candidate_phi':['phi=0 split baseline per block decomposition',
                  'random 3x5 phi (282M distinct) / hillclimb from split and from n15best/shear patterns',
                  'rank1 outer-product phi=w lambda, rank2, column-sparse supports on one/two blocks',
                  'extend n9 best shear coupling pattern to last block (phi columns mimicking n9 optimal)',
                  'general block triangular map from first n9 block into second n9 block for n9best xor n9best',
                  'coordinate permutations/interleaving to change prefix junction and order-dependent R2/Rphi']}
with open(os.path.join(OUT,'01_theory.json'),'w') as f:json.dump(out,f,indent=2)
print('HminusL18',out['HminusL18'])
print('direct',json.dumps(out['direct_sums'],indent=1)[:1000])
print('hit checks',checks[:3])
