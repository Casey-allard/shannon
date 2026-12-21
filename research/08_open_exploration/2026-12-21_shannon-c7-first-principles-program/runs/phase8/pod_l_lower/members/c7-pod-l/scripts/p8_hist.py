import json,time,sys,os,random,numpy as np,highspy
from build_cuts import build, orbit_images, cut_for
OUT='outputs'
S,V,idx,maxc,cliques,perms=build()
reps=json.load(open(os.path.join(OUT,'known_union_all.json')))['reps']
def build_model(a):
    h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('mip_rel_gap',0.0)
    for i in range(98): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
    def addrow(inds,vals,lb,ub): h.addRow(float(lb),float(ub),len(inds),np.array(inds,dtype=np.int32),np.array(vals,dtype=float))
    for C in cliques:
        inds=C+[49+i for i in C]; addrow(inds,[1.0]*len(inds),-highspy.kHighsInf,4.0)
    for i in range(49): addrow([i,49+i],[-1.0,1.0],-highspy.kHighsInf,0.0)
    addrow(list(range(98)),[1.0]*98,22.0,22.0)
    h.changeColBounds(0,1.0,1.0)
    if a is not None: addrow([49+i for i in range(49)],[1.0]*49,float(a),float(a))
    ncuts=0
    for m in reps:
        for (u,w) in orbit_images(m,perms):
            if u[0]:
                r,b=cut_for(list(u),list(w)); addrow(list(range(98)),[float(x) for x in r],-highspy.kHighsInf,float(b)); ncuts+=1
    return h,ncuts
a=int(sys.argv[1]); tl=float(sys.argv[2]) if len(sys.argv)>2 else 30.0
h,ncuts=build_model(a); h.setOptionValue('time_limit',tl); t=time.time(); h.run(); st=str(h.getModelStatus()); sol=h.getSolution()
x=sol.col_value if sol.value_valid and sol.col_value is not None else None
print("a",a,"cuts",ncuts,"status",st,"time",round(time.time()-t,1),"x?",x is not None,flush=True)
if x is not None:
    u=[int(round(x[i])) for i in range(49)]; w=[int(round(x[49+i])) for i in range(49)]; m=[u[i]+w[i] for i in range(49)]
    print("m",m,"sum",sum(m),"a",m.count(2),flush=True)
