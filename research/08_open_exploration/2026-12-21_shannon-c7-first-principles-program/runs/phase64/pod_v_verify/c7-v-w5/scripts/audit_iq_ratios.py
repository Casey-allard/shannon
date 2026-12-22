import json,math,os
ln7=math.log(7)
rows=[
 ('n3_line',3,1,0.4500370470057175,math.log(1.3418303776543588),0.1524906629536505),
 ('n6_K6min',6,2,1.0425173858302763,math.log(1.8005087623960394),0.29684740434135803),
 ('n9_C0',9,3,1.6495478150368093,math.log(2.4159773526158603),0.516431574789006),
 ('n9_C1',9,3,1.7084599282760002,math.log(2.4159773526158603),0.429682791149131),
 ('n12_D153v2',12,4,2.3725491578988067,math.log(3.2418318034649185),0.5590882802896169),
 ('n12_D141opt',12,4,2.2449099777066657,math.log(3.2418318034649185),0.5692533082091198),
 ('n12_D149_old',12,4,2.263053643645233,math.log(3.2418318034649185),0.6619989804046233),
 ('n12_D171_negR2',12,4,2.4308904905821866,math.log(3.2418318034649185),0.631184166760447),
 ('n15_new',15,5,2.8225862049045243,math.log(4.349988393135242),0.7115789432432664),
 ('n18_new',18,6,3.415066543729083,math.log(5.83694656835274),0.855935684630974),
 ('n21_new',21,7,4.081009086174807,math.log(7.832192218161073),0.988771071438747),
 ('n24_D153sq',24,8,2*2.3725491578988067,math.log(3.2418318034649185**2),1.118176560579232),
 ('n24_12x6x6',24,8,2.3725491578988067+2*1.0425173858302763,math.log(3.2418318034649185*1.8005087623960394**2),1.152783088972332),
 ('n24_15x9',24,8,2.8225862049045243+1.7084599282760002,math.log(4.349988393135242*2.4159773526158603),1.1412617343923974),
]
out=[]
for name,n,r,target,logZ,Rphi in rows:
 logM=(n-r)*ln7; Iq=logM-logZ-target; ratio=Iq/Rphi; G=logM-target-Rphi-Iq
 out.append(dict(name=name,n=n,rank=r,logM=logM,logZ=logZ,target=target,Iq=Iq,Rphi=Rphi,ratio=ratio,G=G,HminusL=logZ))
for x in out: print(x['name'],'Iq',x['Iq'],'Rphi',x['Rphi'],'ratio',x['ratio'],'G',x['G'])
print('max ratio',max(out,key=lambda x:x['ratio'])); print('min ratio',min(out,key=lambda x:x['ratio']))
with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','independent_iq_ratios.json'),'w') as f: json.dump(out,f,indent=1)
