#!/usr/bin/env python3
"""Phase100 c7-e-w5 PTC audit: independent exact D/Z/masses/threshold base.
Own implementation using own prior w5 libraries (audit_lib/p95_lib)."""
from __future__ import annotations
import json, math, sys, time, hashlib
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as L
import p95_lib as P95

P = 7
TSTAR = np.array([0,0,3,0,0,6,0], dtype=np.int64)
CHECKS = []
def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:900]})
    print(("PASS " if ok else "FAIL ") + name + (" | " + str(detail)[:300] if detail else ""), flush=True)
    return bool(ok)

def wt_hist(D):
    wt = (np.asarray(D, dtype=np.int8) != 0).sum(axis=1)
    u,c = np.unique(wt, return_counts=True)
    return {int(a):int(b) for a,b in zip(u,c)}

def hist_conv(h1,h2):
    out={}
    for a,ca in h1.items():
        for b,cb in h2.items():
            out[a+b]=out.get(a+b,0)+ca*cb
    return dict(sorted(out.items()))

def dec_str(d, n=80):
    s = format(d, 'f')
    return s

def compare_prefix(dec, pref, tol_digits=70):
    """True if decimal string agrees with prefix to at least tol_digits after decimal."""
    s = format(dec, 'f')
    if '.' in s:
        a = s.split('.')[1]
    else:
        a = ''
    if '.' in pref:
        b = pref.split('.')[1]
    else:
        b = ''
    m = min(len(a), len(b), tol_digits)
    ok = a[:m] == b[:m]
    # also integral part
    ok = ok and s.split('.')[0] == pref.split('.')[0]
    return ok, m

def main():
    t0=time.time()
    res={"member":"c7-e-w5","phase":100,"audit":"base D/Z/masses/thresholds","timestamp":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())}
    # ---- kernels
    K21 = np.array(P95.K21_ROWS, dtype=np.int64) % P
    K24 = np.zeros((8,24), dtype=np.int64)
    uvec = [0,0,4,0,0,1,0]  # -t* = -tstar mod7 = (0,0,4,0,0,1,0)
    for i in range(7):
        K24[i,0] = uvec[i]
        K24[i,3:] = K21[i]
    K24[7,0:3] = [1,2,3]
    K30 = np.array(P95.K30_NEW_ROWS, dtype=np.int64) % P
    K9 = np.array(P95.K9_KORDER_ROWS, dtype=np.int64) % P
    K3 = np.array([[1,2,3]], dtype=np.int64)
    info={}
    for name,K in [("n3",K3),("n9",K9),("n21",K21),("n24new",K24),("n30new",K30)]:
        R,piv = L.rref_mod7(K.tolist())
        rank=len(R); info[name]={"n":int(K.shape[1]),"rank":rank,"pivots":piv,"is_rref":R==K.tolist()}
        print(name, info[name])
    chk("n24new_rank8", info["n24new"]["rank"]==8 and info["n24new"]["n"]==24, info["n24new"])
    chk("n30new_rank10", info["n30new"]["rank"]==10 and info["n30new"]["n"]==30, info["n30new"])
    chk("n21_rank7", info["n21"]["rank"]==7, info["n21"])
    res["kernels"]=info

    # ---- n21 cosets via MITM
    D21 = P95.build_coset_mitm(K21, np.zeros(7,dtype=np.int64), split_left=10)
    chk("D21_size_7721", len(D21)==7721, len(D21))
    val21=L.D_valid(K21,D21); chk("D21_valid", val21["all_valid"], val21)
    h21=wt_hist(D21)
    Dp = P95.build_coset_mitm(K21, TSTAR, split_left=10)
    Dm = P95.build_coset_mitm(K21, (-TSTAR)%P, split_left=10)
    vp=L.D_valid(K21,Dp); vm=L.D_valid(K21,Dm)
    chk("coset_plus_size_7517", len(Dp)==7517, len(Dp))
    chk("coset_minus_size_7517", len(Dm)==7517, len(Dm))
    chk("cosets_negation_equal", L.D_sets_equal(Dp, -Dm), "D+ == -D-")
    hp=wt_hist(Dp); hm=wt_hist(Dm)
    chk("coset_pm_equal_hist", hp==hm, (hp,hm))
    res["n21"]={"D0":len(D21),"Dplus":len(Dp),"Dminus":len(Dm),"hist0":h21,"hist_plus":hp,"valid":val21}

    # ---- D3 brute
    D3 = P95.box_chunk(0,27,3)
    D3 = D3[(D3.astype(np.int64) @ K3.T % P).ravel()==0]
    h3=wt_hist(D3); chk("D3_size3", len(D3)==3, len(D3))
    # ---- D24new structural & MITM
    D24 = P95.box_chunk(0,3**12,12)  # not whole n24, placeholder
    D24 = L.build_D_mitm(K24, split_left=12) if hasattr(L,'build_D_mitm') else None
    chk("D24_size_22755_mitm", D24 is not None and len(D24)==22755, None if D24 is None else len(D24))
    if D24 is not None:
        v24=L.D_valid(K24,D24); chk("D24_valid", v24["all_valid"], v24)
        h24=wt_hist(D24)
        # structural expected: D3 rows times cosets
        exp_hist={}
        for row in D3:
            hh = wt_hist(Dp) if row[0]!=0 else h21
            sh = int(np.count_nonzero(row))
            for w,c in hh.items():
                exp_hist[w+sh]=exp_hist.get(w+sh,0)+c
        exp_hist=dict(sorted(exp_hist.items()))
        chk("D24_hist_structural_match", h24==exp_hist, (h24,exp_hist))
        res["n24new"]={"D":len(D24),"hist":h24,"valid":v24}
    # ---- D9 brute and D30 structural
    T9 = P95.box_chunk(0,3**9,9)
    D9 = T9[(T9.astype(np.int64) @ K9.T % P == 0).all(axis=1)]
    h9all=wt_hist(D9)
    chk("D9_size47", len(D9)==47, len(D9))
    groups={"0":[],"p":[],"m":[]}
    for row in D9:
        key = "0" if row[5]==0 else ("p" if row[5]==1 else "m")
        groups[key].append(row)
    counts={k:len(v) for k,v in groups.items()}
    chk("D9_y5_counts_11_18_18", counts=={"0":11,"p":18,"m":18}, counts)
    hist_blocks={}
    for k,rows in groups.items():
        hh={}
        for row in rows:
            sh=int(np.count_nonzero(row))
            hbase = h21 if k=="0" else hp
            for w,c in hbase.items():
                hh[w+sh]=hh.get(w+sh,0)+c
        hist_blocks[k]=dict(sorted(hh.items()))
    h30=hist_conv(hist_conv(hist_blocks["0"],{}) if False else hist_blocks["0"],{})
    # D30 = concat blocks hist (sum)
    h30={}
    for hh in hist_blocks.values():
        for w,c in hh.items(): h30[w]=h30.get(w,0)+c
    h30=dict(sorted(h30.items()))
    D30_n = sum(h30.values())
    chk("D30_size_formula_355543", D30_n==11*7721+36*7517==355543, D30_n)
    # Z9 class polynomials sanity (counts)
    res["n30new"]={"D_formula":D30_n,"hist":h30,"D9_counts":counts,"hist_blocks_total":{"0":sum(hist_blocks["0"].values()),"p":sum(hist_blocks["p"].values()),"m":sum(hist_blocks["m"].values())},
                   "D9_hist":h9all}
    res["n9"]={"D":len(D9),"hist":h9all}

    # ---- exact Decimal Z, R
    prec=140
    pi, cosv, uD, ln1u = L.dec_constants(prec)
    getcontext().prec=prec
    def Z_dec(hist):
        mx=max(hist)
        up=[Decimal(1)]
        for _ in range(mx): up.append(up[-1]*uD)
        return sum((Decimal(c)*up[w] for w,c in hist.items()), Decimal(0))
    # n3, n9, n21, n24, n30
    hist_d3 = h3
    Zs={}
    for name,h in [("n3",h3),("n9",h9all),("n21",h21),("n21_plus",hp),("n24new",h24),("n30new",h30)]:
        Z=Z_dec(h); R=Z.ln()
        Zs[name]=(Z,R)
        print(name,"Z=",dec_str(Z)[:90],"R=",dec_str(R)[:90])
    res["Z_R"]={k:{"Z":dec_str(v[0],120),"R":dec_str(v[1],120)} for k,v in Zs.items()}
    # ---- R_phi (prefix-trie functional) independently on explicit D sets
    import time as _t
    tt=_t.time(); rf21=L.trie_float(D21); print("trie n21",round(_t.time()-tt,2), flush=True)
    tt=_t.time(); rf24=L.trie_float(D24); print("trie n24",round(_t.time()-tt,2), flush=True)
    tt=_t.time(); rf_dp=L.trie_float(Dp); print("trie n21plus",round(_t.time()-tt,2), flush=True)
    # n30: materialize exact structural D30 for independent trie
    tt=_t.time()
    D30 = np.vstack(blocks30) if False else None
    # build in chunks from D9 rows and cosets
    bl=[]
    for row in D9:
        key = "0" if row[5]==0 else ("p" if row[5]==1 else "m")
        Cc = D21 if key=="0" else (Dp if key=="p" else Dm)
        b=np.empty((len(Cc),30),dtype=np.int8)
        b[:,:9]=row[None,:]; b[:,9:]=Cc
        bl.append(b)
    D30=np.vstack(bl)
    chk("D30_materialized_size", len(D30)==355543, len(D30))
    v30=L.D_valid(K30,D30); chk("D30_valid", v30["all_valid"], v30)
    hist30_check=wt_hist(D30); chk("D30_hist_matches_structural", hist30_check==h30, "hist check")
    rf30=L.trie_float(D30); print("trie n30",round(_t.time()-tt,2), flush=True)
    res["Rphi"]={"n21_0":repr(rf21["R_phi"]),"n21_plus":repr(rf_dp["R_phi"]),"n24new_0":repr(rf24["R_phi"]),"n30new_0":repr(rf30["R_phi"])}
    print("Rphi n21",repr(rf21["R_phi"]),"n24",repr(rf24["R_phi"]),"n30",repr(rf30["R_phi"]),flush=True)
    # checks against leading pinned strings
    r21_known="0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405733255882985517493402052689799205973312655834548107503372442905813473099734154921679470902151405929882440642273066444435949078292453465848080275014631861107657609335621486864910977929813"
    r24_known="1.0992368116137702827292274094384518782140527388852955470126782117976754348558730738663067189431737037469477481885113764378822598384354669817883471716916737155753324548030958322636671479962575141792660781178237381592915361272461547"
    r30_known="1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050906680662375217734313214606605392728556886601059"
    z30_known="18.922399020411323030148533499400959568905055262424668702201229941672696663758977300438559431117571589751073616811351510523305613064876156301950492010439974430029923424547365459452521553917459664613241"
    def cmp_float_repr(val, known, nd=13):
        a=format(val,'.15g'); return a
    ok21=abs(rf21["R_phi"]-float(r21_known))<1e-12; chk("R21_0_matches_pinned_float_tol_1e-12",ok21,f"diff={rf21['R_phi']-float(r21_known):.3e}")
    ok24=abs(rf24["R_phi"]-float(r24_known))<1e-12; chk("R24new_0_matches_phase95_float_tol_1e-12",ok24,f"diff={rf24['R_phi']-float(r24_known):.3e}")
    ok30=abs(rf30["R_phi"]-float(r30_known))<1e-12; chk("R30new_0_matches_phase95_float_tol_1e-12",ok30,f"diff={rf30['R_phi']-float(r30_known):.3e}")
    okz30,m4=compare_prefix(Zs["n30new"][0],z30_known,70); chk("Z30new_matches_phase95",okz30,f"digits={m4}")
    # Z identities from structural mixtures
    Z24_mix = Zs["n21"][0] + Decimal(2)*uD**3*Zs["n21_plus"][0]
    chk("Z24_mix_identity", abs(Z24_mix-Zs["n24new"][0]) < Decimal(10)**(-120), (dec_str(Z24_mix)[:40],dec_str(Zs["n24new"][0])[:40]))
    # Z9 classes exact from hist of rows by y5 class
    def Z_rows(rows):
        h=wt_hist(np.array(rows,dtype=np.int8)) if len(rows) else {}
        return Z_dec(h)
    Z9c={k:Z_rows(v) for k,v in groups.items()}
    Z30_mix = Z9c["0"]*Zs["n21"][0] + Z9c["p"]*Zs["n21_plus"][0] + Z9c["m"]*Zs["n21_plus"][0]
    chk("Z30_mix_identity", abs(Z30_mix-Zs["n30new"][0]) < Decimal(10)**(-120), (dec_str(Z30_mix)[:40],dec_str(Zs["n30new"][0])[:40]))
    res["Z9_classes"]={k:dec_str(v,80) for k,v in Z9c.items()}

    # ---- thresholds/inequalities
    def Dd(x): return Decimal(str(x))
    loss21=Dd("0.05588606702368182"); loss12=Dd("0.04854721834766851")
    delta21=Dd("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
    delta12=Dd("0.0035518952554371985")
    # use exact Delta R0 - Rmin for exact algebra; verify float values
    thr21=loss21/(delta21+loss21); thr12=loss12/(delta12+loss12)
    res["thresholds"]={
      "loss_min_n21":str(loss21),"loss_min_n12":str(loss12),
      "delta21":str(delta21),"delta12":str(delta12),
      "H_thr_n21":dec_str(thr21,60),"H_thr_n12":dec_str(thr12,60),
      "outside_required_n21":dec_str(Decimal(1)-thr21,60),
      "outside_required_n12":dec_str(Decimal(1)-thr12,60),
      "Bmax_n21":dec_str((Decimal(1)-thr21)*Decimal(7721)/Decimal(2),60),
    }
    print("H_thr21",dec_str(thr21)[:50]); print("1-H_thr21",dec_str(Decimal(1)-thr21)[:50])
    print("H_thr12",dec_str(thr12)[:50]); print("1-H_thr12",dec_str(Decimal(1)-thr12)[:50])
    chk("H_thr21_gt_0.989", thr21>Dd("0.989") and thr21<Dd("0.99"), dec_str(thr21)[:20])
    chk("H_thr12_gt_0.9318", thr12>Dd("0.9318") and thr12<Dd("0.9319"), dec_str(thr12)[:20])
    # inequality at Hmax .909081
    Hstar=Dd("0.909081")
    gains={"n21":delta21*Hstar-loss21*(1-Hstar),"n12":delta12*Hstar-loss12*(1-Hstar)}
    res["gain_at_Hstar"]={k:dec_str(v,40) for k,v in gains.items()}
    chk("gain_at_909081_negative_n21", gains["n21"]<0, dec_str(gains["n21"])[:30])
    chk("gain_at_909081_negative_n12", gains["n12"]<0, dec_str(gains["n12"])[:30])
    # threshold definitions consistency: at H=thr gain==0; H=Hstar positive margin
    chk("thr21_definition", abs(delta21*thr21-loss21*(1-thr21))<Decimal(10)**(-50), "zero at threshold")
    # penalty/gain budget numbers from brief
    # coordinate mass primed
    # compute coordinate masses for each B; exact via hist with coord zero
    def coord_mass(D, j):
        D=np.asarray(D,dtype=np.int8)
        wt=(D!=0).sum(axis=1)
        m=(D[:,j]==0)
        num=sum((uD**int(w) for w in wt[m]), Decimal(0))
        return num/(Zs["n21"][0] if False else Decimal(0))
    # exact using Decimal weights directly; for n30 use structural hist not per-row -> handle separately later
    # n21 coordinate masses exact
    wt21=(D21!=0).sum(axis=1)
    Z21=Zs["n21"][0]
    # membership in rowspace K21: rref already; a is dual iff rref of stacked [K;a] has same rank
    K21list=K21.tolist()
    def in_rowspace(K, a):
        R,_=L.rref_mod7(K)
        R2,_=L.rref_mod7(K+[list(a)])
        return len(R2)==len(R)
    cm21={}
    for j in range(21):
        e=[0]*21; e[j]=1
        if in_rowspace(K21list, e): continue
        m=(D21[:,j]==0)
        num=sum((uD**int(w) for w in wt21[m]), Decimal(0))
        cm21[j]=num/Z21
    pmax21=max(cm21.items(), key=lambda kv: kv[1])
    res["n21_coord_zero_mass"]={"max_j":int(pmax21[0]),"max_mass":dec_str(pmax21[1],50),"min":dec_str(min(cm21.values()),40),"allowed_coords":sorted(cm21.keys())}
    print("n21 coord max allowed",pmax21[0],dec_str(pmax21[1])[:40])
    # weight2 functionals e_i +- e_j on n21: enumerate all 21*20/2*2=420, find max P(a.y=0), excluding rowspace
    best=[]
    for i in range(21):
        for j in range(i+1,21):
            for sgn in (1,-1):
                aa=[0]*21; aa[i]=1; aa[j]=sgn
                if in_rowspace(K21list, aa): continue
                z=(D21[:,i].astype(np.int64)+sgn*D21[:,j].astype(np.int64))%7
                m=(z==0)
                num=sum((uD**int(w) for w in wt21[m]), Decimal(0))
                best.append((num/Z21,i,j,sgn))
    best.sort(key=lambda x:-x[0])
    res["n21_weight2_max_excl_rowspace"]=[{"mass":dec_str(b[0],40),"i":b[1],"j":b[2],"sgn":b[3]} for b in best[:8]]
    print("n21 weight2 top excl dual", [(dec_str(b[0])[:22],b[1],b[2],b[3]) for b in best[:5]])

    # set equality/digests
    res["D21_digest_lex"]=L.D_digest_lex(D21)
    res["D24_digest_lex"]=L.D_digest_lex(D24) if D24 is not None else None
    (OUT/"01_base_audit.json").write_text(json.dumps({"checks":CHECKS,"result":res},indent=1))
    print("checks",sum(c["pass"] for c in CHECKS),"/",len(CHECKS),"elapsed",round(time.time()-t0,1))

if __name__=="__main__":
    main()
