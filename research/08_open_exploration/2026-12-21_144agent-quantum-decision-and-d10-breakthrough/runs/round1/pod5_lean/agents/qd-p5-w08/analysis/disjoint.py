import json, os
root=os.getcwd()
prior='../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w07/gadget.json'
with open(prior) as f: g=json.load(f)
with open(os.path.join(root,'seeds/d5_M367.txt')) as f: d5=[tuple(map(int,l.split())) for l in f if l.strip()]
T=lambda L:set(tuple(x) for x in L)
I=T(d5); R=T(g['R']); Q=T(g['P_V']); X=T(g['X']); X0=T(g['X0']); XH=T(g['XH']); XV=T(g['XV'])
B=I-R
S={'B':B,'R':R,'Q':Q,'X0':X0,'XH':XH,'XV':XV}
names=list(S)
print('I∩X',len(I&X),'B∩X',len(B&X),'R∩X',len(R&X),'Q∩X',len(Q&X))
for i in range(len(names)):
  for j in range(i+1,len(names)):
    print(names[i],names[j],len(S[names[i]]&S[names[j]]))
