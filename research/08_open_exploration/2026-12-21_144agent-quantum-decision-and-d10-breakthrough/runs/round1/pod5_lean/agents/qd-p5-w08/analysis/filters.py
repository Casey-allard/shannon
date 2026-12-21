import json, os
root=os.getcwd()
prior='../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json'
with open(prior) as f: g=json.load(f)
with open(os.path.join(root,'seeds/d5_M367.txt')) as f: d5=[tuple(map(int,l.split())) for l in f if l.strip()]
T=lambda L:[tuple(x) for x in L]
I=T(d5); I_set=set(I); R=T(g['R']); PH=T(g['P_H']); PV=T(g['P_V']); X=T(g['X']); X0=T(g['X0']); XH=T(g['XH']); XV=T(g['XV'])
c=tuple(g['shift']); print('shift',c)
Xtr=[tuple((x[i]+c[i])%7 for i in range(5)) for x in I]
print('X equals translate?',Xtr==X, set(Xtr)==set(X))
def near(a,b): return all(min((a[i]-b[i])%7,(b[i]-a[i])%7)<=1 for i in range(5))
nPH=lambda x: any(near(x,p) for p in PH)
nPV=lambda x: any(near(x,p) for p in PV)
H=[x for x in X if nPH(x)]
V=[x for x in X if nPV(x)]
O=[x for x in X if not nPH(x) and not nPV(x)]
print('filtered sizes',len(O),len(H),len(V),'overlap H,V',len(set(H)&set(V)))
print('H==XH',set(H)==set(XH),'V==XV',set(V)==set(XV),'O==X0',set(O)==set(X0))
print('PH==R',PH==R,'PV==Q?',PV==T(g['P_V']))
# check if R subset I, B=I-R, sizes
print('R subset I',set(R)<=I_set,'R len',len(R))
# Verify I is packing with bucket count already; X translate
# blocks and needed cross all verified?
print('PV label Q points',PV)
# check I+shift maybe ordered differently, verify every X member equals unique I member + c
