#!/usr/bin/env python3
"""Phase 93 c7-e-w3: fast exact feasibility / guidance counts on n27.

Uses the only single-hit (critical) words of the product K18 (+) K9:
476 pure-n18 words and 66 pure-n9 words (mixed nonzero words have >=2
hits).  A modification changing only column j can make a codeword bad only
if it is a baseline single-hit word at column j; this gives exact
feasibility counts.  Also verifies rowspace gauge ties and non-sign scaling
infeasibility.  Heavy structural MITM probes are in the separate
03_guidance_probes_full_unexecuted.py (prepared, not run in final window).

Writes outputs/03_feasibility_guidance.json.
"""
import itertools, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import own_lib as L, hit_lib as H, baseline_data_93 as A
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs")); os.makedirs(OUT, exist_ok=True)
CHECKS = []
def chk(name, cond, detail=None):
    CHECKS.append({"check": name, "ok": bool(cond), "detail": detail})
    if not cond: print("FAIL", name, detail, flush=True)
    return bool(cond)
def main():
    t_all=time.time()
    K18=np.array(A.K18,dtype=np.int64); K9=np.array(A.K_ORDER,dtype=np.int64); K27=A.K27.astype(np.int64)
    h18=H.scan_hitting(K18,chunk=200000,collect=True); h9=H.scan_hitting(K9,chunk=200000,collect=True)
    c18=h18["crit_coeff"].astype(np.int64); col18=h18["crit_col"].astype(np.int64); val18=h18["crit_val"].astype(np.int64)
    c9=h9["crit_coeff"].astype(np.int64); col9=h9["crit_col"].astype(np.int64); val9=h9["crit_val"].astype(np.int64)
    n18=len(val18); n9=len(val9)
    E18=np.hstack([c18,np.zeros((n18,3),dtype=np.int64)]); E9=np.hstack([np.zeros((n9,6),dtype=np.int64),c9])
    V18=(E18@K27)%7; V9=(E9@K27)%7
    ok18=all(int((((V18[r]==3)|(V18[r]==4)).sum()))==1 and V18[r,col18[r]]==val18[r] for r in range(n18))
    ok9=all(int((((V9[r]==3)|(V9[r]==4)).sum()))==1 and V9[r,18+col9[r]]==val9[r] for r in range(n9))
    cat=np.convolve(np.concatenate([[1],h18["hit_hist"][1:]]),np.concatenate([[1],h9["hit_hist"][1:]]))
    chk("critical_counts_476_66_embedded_unique_and_hist542",n18==476 and n9==66 and ok18 and ok9 and int(cat[1])==542)
    # single-entry feasibility
    allowed={}; single=[]
    for i in range(9):
        for j in range(27):
            if j<18:
                sel=col18==j; cc=c18[sel]; vv=val18[sel]; ai=(np.zeros(len(vv),dtype=np.int64) if i>=6 else cc[:,i])
            else:
                sel=col9==(j-18); cc=c9[sel]; vv=val9[sel]; ai=(np.zeros(len(vv),dtype=np.int64) if i<6 else cc[:,i-6])
            vs=[]
            for v in range(7):
                if v==int(K27[i,j]): continue
                delta=(v-int(K27[i,j]))%7; nz=ai!=0
                ok=True if not np.any(nz) else bool(np.all((((vv[nz]+ai[nz]*delta)%7)==3)|(((vv[nz]+ai[nz]*delta)%7)==4)))
                if ok: vs.append(v); single.append((i,j,v))
            allowed["%d,%d"%(i,j)]=vs
    n_in=sum(1 for i,j,v in single if (i<6)==(j<18)); n_cross=len(single)-n_in
    chk("single_entry_feasible_1006_inside358_cross648",len(single)==1006 and n_in==358 and n_cross==648,
        {"total":len(single),"inside":n_in,"cross":n_cross})
    # column replacements
    V6=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int64)
    V3=np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int64)
    cnt6={}; cnt3={}
    for j in range(18):
        sel=col18==j; E=c18[sel]; vv=val18[sel]
        ok=np.ones(len(V6),dtype=bool) if len(vv)==0 else np.all((((V6@E.T)%7)==3)|(((V6@E.T)%7)==4),axis=1)
        cnt6[str(j)]=int(ok.sum())
    for j in range(9):
        sel=col9==j; E=c9[sel]; vv=val9[sel]
        ok=np.ones(len(V3),dtype=bool) if len(vv)==0 else np.all((((V3@E.T)%7)==3)|(((V3@E.T)%7)==4),axis=1)
        cnt3[str(j)]=int(ok.sum())
    total_col=sum(cnt6.values())*7**3+sum(cnt3.values())*7**6
    chk("column_replacement_counts_exact_expected",cnt6=={"0":294,"1":4802,"2":9604,"3":4,"4":9604,"5":84,"6":9604,"7":4,"8":98,"9":33614,"10":2,"11":33614,"12":4802,"13":4802,"14":294,"15":33614,"16":56,"17":14} and cnt3=={"0":2,"1":2,"2":28,"3":2,"4":98,"5":98,"6":14,"7":28,"8":14})
    # shears
    sh=[]
    for j in range(27):
        for k in range(27):
            if j==k: continue
            for s in range(1,7):
                if j<18:
                    cc=c18[col18==j].astype(np.int64); vv=val18[col18==j].astype(np.int64); contrib=(cc@K27[:6,k])%7
                else:
                    cc=c9[col9==(j-18)].astype(np.int64); vv=val9[col9==(j-18)].astype(np.int64); contrib=(cc@K27[6:,k])%7
                nv=(vv+s*contrib)%7
                if bool(np.all((nv==3)|(nv==4))): sh.append((j,k,s))
    same=[x for x in sh if (x[0]<18)==(x[1]<18)]; cross=[x for x in sh if (x[0]<18)!=(x[1]<18)]
    chk("shear_feasible_2992_same1048_cross1944",len(sh)==2992 and len(same)==1048 and len(cross)==1944)
    # non-sign scalings
    bad={}
    for j in range(27):
        for s in [2,3,4,5]:
            vv=val18[col18==j] if j<18 else val9[col9==(j-18)]
            nv=(vv*s)%7; bad["%d,%d"%(j,s)]=int(np.sum(~((nv==3)|(nv==4))))
    chk("nonsign_scalings_all_break_hitting",min(bad.values())>=1)
    # gauges
    R0=L.rref_gf7(K27)[0]; rng=np.random.default_rng(930067); glok=0
    for _ in range(20):
        while True:
            M=rng.integers(0,7,size=(9,9),dtype=np.int64)
            if L.rank_gf7(M)==9: break
        if np.array_equal(L.rref_gf7((M@K27)%7)[0],R0): glok+=1
    shok=0
    for i in range(9):
        for k in range(9):
            if i==k: continue
            for s in range(1,7):
                Kp=K27.copy(); Kp[i]=(Kp[i]+s*Kp[k])%7
                if np.array_equal(L.rref_gf7(Kp)[0],R0): shok+=1
    swok=0
    for i in range(9):
        for k in range(i+1,9):
            Kp=K27.copy(); Kp[[i,k]]=Kp[[k,i]]
            if np.array_equal(L.rref_gf7(Kp)[0],R0): swok+=1
    chk("row_GL20_rowshears432_rowswaps36_exact_gauges",glok==20 and shok==432 and swok==36)
    out={"phase":93,"member":"c7-e-w3","script":"03_feasibility_guidance.py","seconds":round(time.time()-t_all,2),
         "critical_words":{"n18":n18,"n9":n9,"n27_total":542,"n18_by_col":[int((col18==j).sum()) for j in range(18)],"n9_by_col":[int((col9==j).sum()) for j in range(9)]},
         "single_entry":{"total_feasible":len(single),"inside_block":n_in,"cross_block":n_cross,"allowed_values_by_i_j":allowed},
         "single_column_replacements":{"feasible_v6_counts_block1":cnt6,"feasible_v3_counts_block2":cnt3,"total_feasible_v9_vectors":int(total_col)},
         "shears":{"total_candidates":27*26*6,"total_feasible":len(sh),"same_block_feasible":len(same),"cross_block_feasible":len(cross)},
         "nonsign_scalings":{"candidates":108,"min_bad":int(min(bad.values())),"max_bad":int(max(bad.values())),"all_break_hitting":True},
         "gauges":{"row_GL_ties":glok,"row_shears_ties":shok,"row_swaps_ties":swok,"sign_scalings":"exact_d_relabel_ties_by_theorem"},
         "heavy_probe_script_status":"structural probes are w1/w2 search scope; w3 reports exact feasibility counts only",
         "checks_total":len(CHECKS),"checks_passed":int(sum(1 for c in CHECKS if c["ok"])),"all_checks_ok":bool(all(c["ok"] for c in CHECKS)),"checks":CHECKS}
    with open(os.path.join(OUT,"03_feasibility_guidance.json"),"w") as fh:
        json.dump(out,fh,indent=1)
    npass=sum(1 for c in CHECKS if c["ok"]); print("CHECKS %d/%d PASS seconds=%.1f"%(npass,len(CHECKS),time.time()-t_all))
    if npass!=len(CHECKS): raise SystemExit(1)
if __name__=="__main__": main()
