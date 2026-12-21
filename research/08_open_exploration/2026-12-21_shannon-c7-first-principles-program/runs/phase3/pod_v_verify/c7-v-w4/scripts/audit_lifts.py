#!/usr/bin/env python3
"""Phase-3 independent audit of lifts Q_H^2 -> C7^6 (980 words) and Q_H^3 -> C7^9 (27440 words).
Builds exact coordinates from the verified 20-set in Q^2 and a 4-set in Q;
checks distinctness and zero conflicts with my exact checker; rate arithmetic."""
import itertools, json, math, os, sys
sys.path.insert(0,'scripts')
import check_witness as CW
import auditlib as AL
CR=os.environ.get("C7_CAMPAIGN_ROOT","/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program")
P=7
B=(1,2,3)
def conn(b,c):
    S=set()
    for x in itertools.product((-1,0,1),repeat=3):
        if x==(0,0,0): continue
        S.add(((x[1]-b*x[0])%P,(x[2]-c*x[0])%P))
    return S
S=conn(*B[1:]); S0=S|{(0,0)}
def qrel_add(a,b):
    return ((a[0]+b[0])%P,(a[1]+b[1])%P)
def word_indep(words,n):
    # words: tuples length 2n in Q^n = Z7^{2n}; independent iff no distinct diff in S0^n \ {0}
    for i in range(len(words)):
        for j in range(i+1,len(words)):
            ok=False
            for k in range(n):
                d=((words[j][2*k]-words[i][2*k])%P,(words[j][2*k+1]-words[i][2*k+1])%P)
                if d not in S0:
                    ok=True; break
            if not ok: return False,(i,j)
    return True,None
def lift_q(u):
    # preimage of u=(u0,u1) in Z7^3 under pi(x)=(x1-2x0,x2-3x0)
    return [(t,(u[0]+2*t)%P,(u[1]+3*t)%P) for t in range(P)]
def main():
    with open(CR+"/runs/phase2/pod_l_lower/members/c7-l-w1/outputs/q2_ils.json") as f: d=json.load(f)
    q2pts=[(tuple(p[0]),tuple(p[1])) for p in d["points"]]
    assert len(q2pts)==20 and len(set(q2pts))==20
    def indep_pts(pts,n):
        for i in range(len(pts)):
            for j in range(i+1,len(pts)):
                same=True
                for k in range(n):
                    d=((pts[j][k][0]-pts[i][k][0])%P,(pts[j][k][1]-pts[i][k][1])%P)
                    if d not in S0: same=False; break
                if same: return False,(i,j)
        return True,None
    ok2,conf2=indep_pts(q2pts,2)
    # a 4-set in Q (from phase2 q_theta_defect example; verify)
    four=[(0,0),(0,2),(2,0),(4,1)]
    ok4,conf4=indep_pts([(c,) for c in four],1)
    # 80-set in Q^3 = 20-set x four
    q3pts=[(a,b,c) for (a,b) in q2pts for c in four]
    assert len(q3pts)==80 and len(set(q3pts))==80
    ok3b,conf3b=indep_pts(q3pts,3)
    # build lifts
    words6=[]; words9=[]
    for (a,b) in q2pts:
        la=lift_q(a); lb=lift_q(b)
        for x in la:
            for y in lb:
                words6.append(x+y)
    for (a,b,c) in q3pts:
        la=lift_q(a); lb=lift_q(b); lc=lift_q(c)
        for x in la:
            for y in lb:
                for z in lc:
                    words9.append(x+y+z)
    words6=list(dict.fromkeys(words6)); words9=list(dict.fromkeys(words9))
    ok6,info6=CW.check(words6,6)
    ok9,info9=CW.check(words9,9)
    th=AL.theta_c7_float(); thQ=th**3/7; B=3.2588407547461085
    out={
      "q2_20set_independent":ok2,"q2_conflict_if_any":conf2,"four_set_independent":ok4,
      "q3_80set_independent":ok3b,"q3_conflict_if_any":conf3b,
      "lift6_words":len(words6),"lift6_all_distinct":len(words6)==980,"lift6_check":{k:info6.get(k) for k in ("M","error","conflicts")} ,"lift6_zero_conflict":ok6,
      "lift6_rate":980**(1/6),"lift6_rate_minus_certified_B":980**(1/6)-B,"lift6_rate_minus_theta":980**(1/6)-th,
      "lift9_words":len(words9),"lift9_all_distinct":len(words9)==27440,"lift9_check":{k:info9.get(k) for k in ("M","error","conflicts")},"lift9_zero_conflict":ok9,
      "lift9_rate":27440**(1/9),"lift9_rate_minus_certified_B":27440**(1/9)-B,"lift9_rate_minus_theta":27440**(1/9)-th,
      "theta_Q":thQ,"(7*20)^(1/3)_from_Q2":(7*20**(1/2))**(1/3) if False else None,
      "rate_from_alphaQ2_sqrt20_via_lift":(7*math.sqrt(20))**(1/3),
      "rate_from_alphaQ3_80_via_lift":(7*80**(1/3))**(1/3),
      "rate_980_root_vs_7sqrt20_root":980**(1/6)-(7*math.sqrt(20))**(1/3),
      "rate_27440_root_vs_7_80root":27440**(1/9)-(7*80**(1/3))**(1/3),
    }
    print(json.dumps(out,indent=2))
if __name__=="__main__": main()
