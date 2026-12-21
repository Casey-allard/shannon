"""Phase7 lead enumerator: continue Aut(Q)-orbit enumeration of size-22 row-fibre patterns from 90 known orbits.
Uses highspy incremental MILP; random objectives to find new orbits fast; zero objective for infeasibility certificate.
Exact lift test via C++ AC+MRV hom H_m -> complement(Q) (scripts/hom_pattern.bin)."""
import json,time,sys,os,subprocess,random
import numpy as np, highspy
from build_cuts import build, orbit_images, cut_for
HERE=os.path.dirname(os.path.abspath(__file__)); MEM=os.path.dirname(HERE); OUT=os.path.join(MEM,'outputs')
S,V,idx,maxc,cliques,perms=build()
def canon(m):
    best=None
    for p in perms:
        im=[0]*49
        for i in range(49):
            if m[i]: im[p[i]]=m[i]
        t=tuple(im)
        if best is None or t<best: best=t
    return best
def lift(m):
    inp=" ".join(map(str,m))+"\n"
    try:
        out=subprocess.run([os.path.join(MEM,'hom_pattern.bin')],input=inp,capture_output=True,text=True,timeout=120).stdout.strip().splitlines()
    except Exception as e:
        return {"sat":None,"error":str(e)}
    if not out: return {"sat":None,"error":"empty"}
    first=out[0].split()
    if first[0]=='SAT':
        pts=[]; bad=0
        for line in out[1:]:
            if line.startswith('PT'):
                _,x,y=line.split(); pts.append((int(x),int(y)))
        for a in range(len(pts)):
            for b in range(a+1,len(pts)):
                xa,ya=pts[a]; xb,yb=pts[b]
                if (((xb-xa)%7,(yb-ya)%7) in S) or (xa==xb and ya==yb): bad+=1
        return {"sat":True,"pts":pts,"bad":bad,"nodes":first[2] if len(first)>2 else None}
    elif first[0]=='UNSAT': return {"sat":False,"nodes":int(first[2]) if len(first)>2 else None}
    else: return {"sat":None,"raw":out[:3]}
def main():
    knownpath=os.path.join(OUT,'known_union_all.json')
    d=json.load(open(knownpath)); reps={canon(m):m for m in d['reps']}
    print("seed orbits",len(reps),flush=True)
    statep=os.path.join(OUT,'p7_state.json')
    new=[]
    if os.path.exists(statep):
        st=json.load(open(statep)); new=st.get('new_orbits',[])
        for x in new: reps[canon(x['m'])]=x['m']
        print("resumed new",len(new),flush=True)
    h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('mip_rel_gap',0.0)
    nv=98
    for i in range(nv): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
    for C in cliques:
        inds=C+[49+i for i in C]; h.addRow(-highspy.kHighsInf,4.0,len(inds),np.array(inds,dtype=np.int32),np.ones(len(inds)))
    for i in range(49): h.addRow(-highspy.kHighsInf,0.0,2,np.array([i,49+i],dtype=np.int32),np.array([-1.0,1.0]))
    h.addRow(22.0,22.0,nv,np.arange(nv,dtype=np.int32),np.ones(nv))
    h.changeColBounds(0,1.0,1.0)
    # add cuts for all known orbits, images with u0=1
    ncuts=0
    for m in reps.values():
        for (u,w) in orbit_images(m,perms):
            if u[0]:
                r,b=cut_for(list(u),list(w)); h.addRow(-highspy.kHighsInf,float(b),nv,np.arange(nv,dtype=np.int32),r); ncuts+=1
    print("cuts",ncuts,"known",len(reps),flush=True)
    rng=random.Random(20261221); t0=time.time(); trials=0; idle=0; max_trials=int(sys.argv[1]) if len(sys.argv)>1 else 100000
    costs=np.zeros(nv)
    while trials<max_trials and idle<40:
        trials+=1
        # random objective; every 5th trial zero objective (attempt infeasibility)
        if trials%5==0:
            costs[:]=0.0
        else:
            costs=np.array([rng.randint(-20,20) for _ in range(nv)],dtype=float)
        try:
            h.changeColsCost(nv,np.arange(nv,dtype=np.int32),costs)
        except Exception:
            for i in range(nv): h.changeColCost(i,float(costs[i]))
        h.setOptionValue('time_limit', 20.0 if trials%5 else 60.0)
        h.setOptionValue('random_seed', rng.randint(1,100000))
        t=time.time(); h.run(); dt=time.time()-t
        st=str(h.getModelStatus())
        sol=h.getSolution(); x=sol.col_value if sol.value_valid and sol.col_value is not None else None
        if "Infeasible" in st:
            print("INFEASIBLE status",st,"trials",trials,"known",len(reps),"time",round(time.time()-t0,1),flush=True)
            json.dump({"completed":True,"status":st,"known_orbits":len(reps),"new_orbits":new,"cuts":ncuts,"elapsed":round(time.time()-t0,1)},open(os.path.join(OUT,'p7_final.json'),'w'),indent=1)
            return
        if x is None:
            idle+=1
            print("trial",trials,"no solution",st,"dt",round(dt,1),"idle",idle,flush=True)
            continue
        u=[int(round(x[i])) for i in range(49)]; w=[int(round(x[49+i])) for i in range(49)]; m=[u[i]+w[i] for i in range(49)]
        if sum(m)!=22 or max(m)>2 or m[0]<1:
            print("bad sol",sum(m),max(m),m[0]); continue
        key=canon(m)
        if dt>0 and x is not None and key in reps:
            idle+=1
            # add cut if missing? should not happen; report
            print("known orbit returned (cut bug?) trial",trials,"idle",idle,flush=True)
            continue
        idle=0
        lr=lift(m); dtl=0
        new.append({"m":m,"lift":lr,"trial":trials,"status":st,"milp_time":round(dt,1)})
        reps[key]=m
        print("NEW orbit",len(reps),"m",m,"hist",{k:m.count(k) for k in sorted(set(m))},"lift",lr.get('sat'),"nodes",lr.get('nodes'),"milp",round(dt,1),"trial",trials,"elapsed",round(time.time()-t0,1),flush=True)
        json.dump({"completed":False,"known_orbits":len(reps),"new_orbits":new,"cuts":ncuts,"elapsed":round(time.time()-t0,1)},open(statep,'w'),indent=1)
        if lr.get('sat') is True:
            print("FOUND 22-SET bad",lr.get('bad'),flush=True)
            json.dump({"found":True,"m":m,"lift":lr,"known_orbits":len(reps)},open(os.path.join(OUT,'M22_FOUND.json'),'w'),indent=1)
            return
        for (uu,ww) in orbit_images(m,perms):
            if uu[0]:
                r,b=cut_for(list(uu),list(ww)); h.addRow(-highspy.kHighsInf,float(b),nv,np.arange(nv,dtype=np.int32),r); ncuts+=1
        h.setOptionValue('time_limit',600.0)
    print("END trials",trials,"known",len(reps),"idle",idle,"elapsed",round(time.time()-t0,1),flush=True)
    json.dump({"completed":False,"status":str(h.getModelStatus()),"known_orbits":len(reps),"new_orbits":new,"cuts":ncuts,"elapsed":round(time.time()-t0,1)},open(os.path.join(OUT,'p7_final.json'),'w'),indent=1)
if __name__=='__main__': main()
