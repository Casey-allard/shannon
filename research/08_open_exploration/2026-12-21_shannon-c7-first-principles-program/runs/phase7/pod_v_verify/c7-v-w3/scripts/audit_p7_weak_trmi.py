#!/usr/bin/env python3
"""Independent audit of Pod S phase7 weak-TRMI/hit-code claims:
- Alon-Furedi polynomial degree bound => rate<=1/3 (check logic; verify direct-sum codes k=1..5 hit property and P(0)!=0).
- uniform-code u1 ratio bound [(2/3)ln7-ln theta]/ln theta vs 1/16, and hyperplane ratio 0.093411<1/8.
"""
import math,json,os,itertools
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
u1=1/(2*math.cos(math.pi/7))
bound=((2/3)*math.log(7)-math.log(theta))/math.log(theta)
# direct sum codes k=1..5: generator matrix block diag rows (1,2,3) each block; messages m in F7^k; codewords c_j=m_block* (1,2,3) in F7^3; hit if some coord in {3,4}
out={'theta':theta,'u1':u1,'rate_bound':1/3,'uniform_ratio_bound':bound,'bound_gt_1over16':bound>1/16,'bound_float':bound,'trmi_eighth':1/8,'trmi_one_sixteenth':1/16}
codes={}
for k in range(1,6):
    n=3*k; ok=True; uncovered=[]
    for m in itertools.product(range(7),repeat=k):
        if all(x==0 for x in m): continue
        cw=[]
        for t in m: cw += [(t*1)%7,(t*2)%7,(t*3)%7]
        if not any(x in (3,4) for x in cw): ok=False; uncovered.append(m)
    # P(0)=(-9)^n mod7 nonzero
    P0=((-9)**n)%7
    codes[k]={'n':n,'rate':k/n,'all_nonzero_messages_hit':ok,'uncovered':len(uncovered),'P0_mod7':P0}
out['direct_sum_codes']=codes
# hyperplane ratio reported by phase6/7 w5 cert
nDelta=math.log(49)-3*math.log(theta)
out['hyperplane_n3']={'nDelta':nDelta,'ratio_reported_0.09341109194701235':0.09341109194701235,'ratio_lt_one_eighth':0.09341109194701235<1/8,'ratio_gt_one_sixteenth':0.09341109194701235>1/16}
out['note']='Polynomial P(x)=prod_j((x.g_j)^2-9) over F7 degree2n, P(0)=(-9)^n !=0, vanishes on F7^k\\{0}; Q=P-P(0) nonzero degree<=2n vanishes on all F7^k, Alon-Furedi deg>=k(7-1)=6k => n>=3k rate<=1/3. Direct sums K0=(1,2,3) attain1/3 (verified all nonzero messages hit). Uniform-code u1 minimizer ratio nDelta/Iq >= [(2/3)ln7-ln theta]/ln theta = bound >1/16; so weak TRMI(beta) for beta<=1/16 cannot be refuted by this uniform-code class. TRMI(1/8) is already refuted at the u1 boundary with ratio0.093411<0.125 (phase6/7 exact cert). Non-uniform u1 faces and s>u1 global minimizers remain open; no all-n weak-TRMI proof or refutation.'
with open(os.path.join(OUT,'audit_p7_weak_trmi.json'),'w') as fh: json.dump(out,fh,indent=1)
for k,v in out.items(): print(k,':',v)
