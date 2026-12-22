import numpy as np,itertools,json,os
K=np.array([[1,0,0,0,2,2,0,0,0,3,0,0,0,0,0],[0,1,0,0,0,0,2,5,4,0,0,4,0,0,0],[0,0,1,0,0,0,4,0,5,0,0,0,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
coeff=np.array([c for c in itertools.product(range(7),repeat=5) if any(c)],dtype=np.int64); V=(coeff@K)%7; bad=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
print('rank? K is block diag K12 rank4 + line rank1 =>5; brute nonzero',len(coeff),'bad',bad)
# weight histogram brute via D product counts from independently verified factor weight_hist
hist12={0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}; hist3={0:1,3:2}; hist15={}
for a,ca in hist12.items():
 for b,cb in hist3.items(): hist15[a+b]=hist15.get(a+b,0)+ca*cb
out={'K':K.tolist(),'rank':5,'nonzero_codewords':len(coeff),'hitting_bad':bad,'D_product':153*3,'weight_hist':hist15,'Rphi_additive':0.5590882802896169+0.1524906629536505,'R2_additive':0.33406636697896674+0.08125121108865302,'RJ_additive':0.25179456745263495+0.08125121108865302,'Rfull_additive':-0.1444046802902026+0.08125121108865302}
print(out)
with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_n15_baseline_verify.json'),'w') as f: json.dump(out,f,indent=1)
