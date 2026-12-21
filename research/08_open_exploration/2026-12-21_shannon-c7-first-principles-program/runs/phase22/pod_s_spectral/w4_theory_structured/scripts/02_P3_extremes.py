#!/usr/bin/env python3
"""Phase 22 / w4: Q_C0* margins at P3 extreme/face points p1p2, uniform, p1^3, H."""
import importlib.util,json,math,pathlib
import numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'02_P3_extremes.json'
spec=importlib.util.spec_from_file_location('core',ROOT.parents[2]/'phase16/pod_s_spectral/w4_theory_deriv/scripts/01_core_R.py')
core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)
P=7;N=343;U1=core.U1;TH=core.TH;M=core.M;W=core.W;pH=core.pH;C0=.40488174868787347;LN1U=math.log(1/U1)
import itertools
Aadj=np.zeros((P,P))
for i in range(P): Aadj[i,(i+1)%P]=Aadj[i,(i-1)%P]=1.0
A3=np.zeros((N,N));O7=np.ones((P,P))
for coord in range(3):
    mats=[Aadj if j==coord else O7 for j in range(3)];term=np.array([[1.0]])
    for mat in mats:term=np.kron(term,mat)
    A3+=term
W2=W*W;WA=W*A3
def calc(p):
    C=float(np.sum((p**2)*((W2@p))))/M**2  # sum_y p_y^2 (W2 p)_y ; W symmetric
    T=float(np.dot(p,WA@p))*LN1U/M
    R=-math.log(C)-T;L=1-math.log(C0)-C/C0-T
    return {'C_full':C,'T':T,'R_full':R,'L_C0star':L}
# p1
p1=np.array([(1/7)*(1+2*U1*math.cos(2*math.pi*3*x/7)) for x in range(P)],dtype=float);p1=np.maximum(p1,0);p1/=p1.sum()
p1cube=np.array([p1[v[0]]*p1[v[1]]*p1[v[2]] for v in core.verts])
# p2 from phase6
path=ROOT.parents[2]/'phase6/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json'
d=json.loads(path.read_text()); p2=np.array(d[0]['p'],dtype=float); p2=np.maximum(p2,0); p2/=p2.sum()
p1p2=np.array([p1[v[0]]*p2[v[1]*7+v[2]] for v in core.verts])
u=np.ones(N)/N
out={'C0star':C0,'points':{}}
for name,p in [('H_n3',pH),('uniform_n3',u),('p1cube',p1cube),('p1xp2',p1p2)]:
    out['points'][name]=calc(p)
    out['points'][name]['min_p']=float(p.min())
out['p1p2_note']='p1 (n1 vertex)*p2 (n2 phase6 point); support21*5? check; in P3 face';out['p1p2_support']=int((p1p2>1e-12).sum())
out['lowest_L']=min(out['points'].items(),key=lambda kv:kv[1]['L_C0star'])
OUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));print('wrote',OUT)
