#!/usr/bin/env python3
"""Phase 22 / w4: classify K=<k> lines in F7^6 with K^perp uniform in P6; compute Q margins."""
import itertools,json,math,pathlib
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_hyperplane_lines.json'
P=7;U1=1/(2*math.cos(math.pi/7));TH=7/(1+2*U1);LN1U=math.log(1/U1);C0=.40488174868787347
D6=list(itertools.product(range(P),repeat=6)); D6=[d for d in D6 if all(x in(0,1,6) for x in d)]
def magclass(x):
    x%=P
    if x==0:return 0
    if x in(1,6):return 1
    if x in(2,5):return 2
    if x in(3,4):return 3
def acount(d): return sum(1 for x in d if x!=0)
# enumerate line patterns (z,n1,n2,n3) n1,n2,n3>=1 sum=6-z up to cyclic rotation
patterns=[]
for z in range(0,4):
    s=6-z
    for n1 in range(1,s-1):
      for n2 in range(1,s-n1):
        n3=s-n1-n2
        if n3<1:continue
        cyc=[(n1,n2,n3),(n2,n3,n1),(n3,n1,n2)]
        canon=min(cyc)
        if (n1,n2,n3)==canon: patterns.append((z,n1,n2,n3))
print('patterns',len(patterns),patterns,flush=True)
rows=[]; total_lines=0
for pat in patterns:
    z,n1,n2,n3=pat
    # representative: z zeros, then n1 ones,n2 twos,n3 threes
    k=[0]*z+[1]*n1+[2]*n2+[3]*n3
    # orbit size under signed coordinate perms for this line pattern:
    # multinomial positions * 2^(nonzero coords) /? stabilization scalar? We'll count by enumerating orbit sizes via formula later.
    # weights of d in D6 orthogonal to k
    vals=[]
    for d in D6:
        if sum(k[i]*d[i] for i in range(6))%P==0:
            vals.append((U1**acount(d),acount(d)))
    Z=sum(w for w,a in vals); C=sum((w/Z)**2 for w,a in vals); Ea=sum((w/Z)*a for w,a in vals)
    T=Ea*LN1U; R=-math.log(C)-T; L=1-math.log(C0)-C/C0-T
    rows.append({'pattern':list(pat),'k_rep':k,'D6_Kperp_count':len(vals),'Z':Z,'C_full':C,'Ea':Ea,'T':T,'R_full':R,'L_C0star':L})
    print(pat,'count',len(vals),'C',C,'T',T,'R',R,'L',L,flush=True)
# orbit sizes under signed coord perms: choose positions of zeros/classes: multinomial 6!/(z!n1!n2!n3!) * 2^(6-z) /? Wait each line has 2 directions? Projective line modulo global scalar; signed flips can change vector to scalar multiples; each vector with given classes has 2^(nonzero) sign assignments; line vector considered up to F7* scalar; scalar2 cycles classes, not stabilizing a pattern unless counts equal; for pattern distinct classes no scalar stabilizer mapping count pattern to itself except if n1=n2=n3? Even then scalar permutes class labels; may stabilize pattern set; orbit size under signed perms on lines = (#vectors with this multiset counts? or pattern orbit)/? Let's compute raw admissible lines count and patterns via enumeration over projective normalized lines perhaps later.
out={'u1':U1,'theta':TH,'C0star':C0,'condition':'p_K uniform on K^perp in P6 iff K nonzero multiples hit zero-mode set {3,4}; for dim1 line k this means magnitude classes {1,2,3} all present among nonzero coords; i.e. z zeros, n1,n2,n3>=1 sum6-z, up to cyclic rotation under scalar.',
 'patterns_count':len(patterns),'rows':rows,
 'product_line':None,'note':'Every line pattern listed has K^perp dim5, |K^perp|=7^5=16807; p_K uniform; Wp=theta^-6 1.'}
# add specific p_outer/product rows matching patterns
for name,k in [('p_outer',[1,2,3,1,2,3]),('product',[1,2,3,0,0,0])]:
    vals=[]
    for d in D6:
        if sum(k[i]*d[i] for i in range(6))%P==0:
            vals.append((U1**acount(d),acount(d)))
    Z=sum(w for w,a in vals);C=sum((w/Z)**2 for w,a in vals);Ea=sum((w/Z)*a for w,a in vals);T=Ea*LN1U
    out[name]={'k':k,'D6_Kperp_count':len(vals),'Z':Z,'C_full':C,'Ea':Ea,'T':T,'R_full':-math.log(C)-T,'L_C0star':1-math.log(C0)-C/C0-T}
rows_sorted=sorted(rows,key=lambda r:r['L_C0star'])
out['lowest_L_patterns']=rows_sorted[:5]
out['lowest_L_others_than_HxH_pouter']=rows_sorted[:10]
OUT.write_text(json.dumps(out,indent=2)+'\n')
print('specific',out['p_outer'],out['product']);print('lowest',[(r['pattern'],r['L_C0star']) for r in rows_sorted[:5]]);print('wrote',OUT)
