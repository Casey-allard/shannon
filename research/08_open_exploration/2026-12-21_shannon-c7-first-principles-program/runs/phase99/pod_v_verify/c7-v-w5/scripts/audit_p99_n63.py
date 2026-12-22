import json,os,math
from decimal import Decimal,getcontext
getcontext().prec=80
R='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'; W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
q=json.load(open(R+'/runs/phase96/pod_e_entropy/members/c7-e-w1/outputs/02_nested_coord.json'))['q']; q0=[float(x) for x in q['n21']['0']]; qp=[float(x) for x in q['n21']['1']]
P10=0.5031465054091664; P34=0.47726109574424375
mix10=[P10*q0[k]+(1-P10)*qp[k] for k in range(21)]; mix34=[P34*q0[k]+(1-P34)*qp[k] for k in range(21)]
q0_63=q0+mix10+mix34; qlow_63=qp+mix10+mix34
def H63(p):
 vals=[(1-p)*q0_63[k]+p*qlow_63[k] for k in range(63)]; m=max(vals); k=vals.index(m); return (m if m>p else p, k)
p=0.0
for i in range(10000):
 pn,k=H63(p)
 if abs(pn-p)<1e-16: p=pn; break
 p=pn
print('H63 fixed p*',repr(p),'iters',i,'active k',k,'q0',q0_63[k],'qlow',qlow_63[k])
print('max g at p*',max((1-p)*q0_63[j]+p*qlow_63[j] for j in range(63)),'active ks',[j for j in range(63) if abs((1-p)*q0_63[j]+p*qlow_63[j]-p)<1e-13])
# exact known R values PodS structured
R0=Decimal('2.84008643017900191315092990259456201088263443240508244501443908539893073986153220120184895406094399012855166976605785479331744838658421026710420829715554871227591612009616218180882')
Rlow=Decimal('2.8394910939225193') # float structured min w2; more precision from delta or use PodV w1 numeric
delta=Decimal('0.00059533625648261315092990259456201088263443240508244501443908539893073986153220120184895406094399012855166976605785479331744838658421026710420829715554871227591612009616218180882')
pstar=Decimal('0.52604754180084351532382738598965980407686699685761751725992123971346079495581361'); gamma=Decimal('0.045075458809145327895062104727267680710067109733613033441707377264347585586202270')
rate=(R0-delta*pstar)/Decimal(63); preq=(R0-Decimal(63)*gamma)/delta
print('delta',delta,'rate_eff',rate,'diff',rate-gamma,'required_p',preq,'p*',pstar,'req-p*',preq-pstar)
print('blockdiag ideal Rmin',R0-delta,'ideal rate',(R0-delta)/63,'blockdiag rate at p*',(R0-delta*pstar)/63)
print('Rlow check',R0-delta)
out={'q_n21_0':q0,'q_n21_plus':qp,'P10':P10,'P34':P34,'q0_63':q0_63,'qlow_63':qlow_63,'H63_fixed_pstar':p,'active_k':k,'lead_active':[j for j in range(63) if abs((1-p)*q0_63[j]+p*qlow_63[j]-p)<1e-13],'R0_exact':str(R0),'delta_structured':str(delta),'Rmin_structured':str(Rlow),'rate_eff_at_pstar':str(rate),'gamma21':str(gamma),'rate_minus_gamma':str(rate-gamma),'required_p':str(preq),'required_p_minus_pstar':str(preq-pstar),'blockdiag_ideal_Rmin':str(R0-delta),'blockdiag_ideal_rate':str((R0-delta)/63),'blockdiag_rate_at_pstar':str((R0-delta*pstar)/63),'note':'H63 q vectors derived from PodV w1/PodS w2 structured formula; active outer n21 coordinate means H63 fixedpoint same pstar as H21; required p .55855>pstar so no rate beat; finite structured recurrence only noTheta.'}
json.dump(out,open(W+'/outputs/independent_phase99_n63_rate.json','w'),indent=1)
