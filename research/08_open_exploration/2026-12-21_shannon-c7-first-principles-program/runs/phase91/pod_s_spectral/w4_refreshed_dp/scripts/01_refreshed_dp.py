#!/usr/bin/env python3
"""Phase91/w4: independent refreshed additive DP up to240; n57/n60; n27-new vs noC; periodic n27-driven improvements."""
import json,pathlib,re,time
ROOT=pathlib.Path(__file__).resolve().parent.parent
OUT=ROOT/'outputs'/'01_refreshed_dp.json';t0=time.time()
# primitive factors: Rphi from lead specified values; other metrics from verified full-kernel outputs
F={
 'L3':dict(n=3,R_phi=0.1524906629536505,R2=0.08125121108865302,R_J=0.08125121108865235,R_full=0.08125121108865258,E=0.7642479631112007,target=0.4500370470057176,C_full=0.5878471827791364,Z=1.3418303776543588,D=3,rank=1),
 'F6':dict(n=6,R_phi=0.2968474043413578,R2=0.17195478994956304,R_J=0.14589101945006377,R_full=0.04817111107854677,E=1.7703915576058786,target=1.0425173858302763,C_full=0.33598508935985066,Z=1.8005087623960394,D=11,rank=2),
 'C9new':dict(n=9,R_phi=0.41896528721671098,R2=0.14275656579235101,R_J=0.08720945371309408,R_full=-0.12452324283567855,E=3.0431395869292004,target=1.7919911068556502,C_full=0.18872433680952677,Z=2.4159773526158603,D=47,rank=3),
 'A12':dict(n=12,R_phi=0.5590882802896151,R2=0.3340663669789663,R_J=0.25179456745262874,R_full=-0.1444046802902026,E=4.029036883450887,target=2.372549157898806,C_full=0.10772813676838937,Z=3.2418318034649185,D=153,rank=4),
 'B15':dict(n=15,R_phi=0.6874849560509868,R2=0.425035448063415,R_J=0.30796384157477,R_full=-0.27497497505775,E=5.228641366336081,target=3.078951379573974,C_full=0.0605687373390242,Z=4.349988393135243,D=563,rank=5),
 'N18':dict(n=18,R_phi=0.8201487036600299,R2=0.5210083565049737,R_J=0.3715502260715797,R_full=-0.3661345472349429,E=6.359843424194515,target=3.7450739710074648,C_full=0.03408358381113028,Z=5.836946568352741,D=2069,rank=6),
 'M21':dict(n=21,R_phi=0.9468978101681191,R2=0.6035790071966929,R_J=0.4161688672918826,R_full=-0.46817531913866617,E=7.4952505068511135,target=4.4136727443008965,C_full=0.019341592981391726,Z=7.832192218161073,D=7721,rank=7),
}
C9old=dict(n=9,R_phi=0.429682791149131,R2=0.26145148765148174,R_J=0.20262957313767194,R_full=-0.047144442520557606,E=2.9012878582537067,target=1.7084599282760002,C_full=0.18988901942754208,Z=2.4159773526158603,D=41,rank=3)
def zero():return {'R_phi':0.0,'R2':0.0,'R_J':0.0,'R_full':0.0,'E':0.0,'target':0.0,'C_full':1.0,'Z':1.0,'D':1,'rank':0,'decomp':[]}
def addm(prev,f):
    return {'R_phi':prev['R_phi']+f['R_phi'],'R2':prev['R2']+f['R2'],'R_J':prev['R_J']+f['R_J'],'R_full':prev['R_full']+f['R_full'],'E':prev['E']+f['E'],'target':prev['target']+f['target'],'C_full':prev['C_full']*f['C_full'],'Z':prev['Z']*f['Z'],'D':prev['D']*f['D'],'rank':prev['rank']+f['rank'],'decomp':prev['decomp']+[f['_name']]}
def dp_run(factors,N=240):
    fs=[]
    for k,v in factors.items():x=dict(v);x['_name']=k;fs.append(x)
    dp=[None]*(N+1);dp[0]=zero()
    for n in range(1,N+1):
        best=None
        for f in fs:
            l=f['n']
            if l<=n and dp[n-l] is not None:
                c=addm(dp[n-l],f)
                if best is None or c['R_phi']<best['R_phi']-1e-15:best=c
        dp[n]=best
    return dp
newF=dict(F);noCF={k:v for k,v in F.items() if k!='C9new'};oldCF={k:v for k,v in F.items() if k!='C9new'};oldCF['C9old']=C9old
dpnew=dp_run(newF,240);dpnoc=dp_run(noCF,240);dpoldc=dp_run(oldCF,240)
# helper decorated metrics
def slim(x):
    if x is None:return None
    return {k:x[k] for k in ('R_phi','R2','R_J','R_full','E','target','C_full','Z','D','rank','decomp')}
# explicit n27 old/new
n27old=addm(zero(),dict(F['M21'],_name='M21'));n27old=addm(n27old,dict(F['F6'],_name='F6'))
n27new=addm(zero(),dict(F['N18'],_name='N18'));n27new=addm(n27new,dict(F['C9new'],_name='C9new'))
# explicit targets
targets=[57,60]
tinfo={}
for n in targets:
    tinfo[str(n)]={'newC_min':slim(dpnew[n]),'noC_min':slim(dpnoc[n]),'same_as_noC':abs(dpnew[n]['R_phi']-dpnoc[n]['R_phi'])<1e-13,'decomp_same':dpnew[n]['decomp']==dpnoc[n]['decomp']}
# periodic n27-driven k=2..10 (n69..237)
n27_list=[]
for k in range(2,11):
    n=27+21*k
    dec=['N18','C9new']+['M21']*k
    # compute expected additive via direct
    x=zero()
    for p in dec:x=addm(x,dict(F[p],_name=p))
    dn=dpnew[n];oc=dpnoc[n];old=dpoldc[n]
    n27_list.append({'n':n,'k':k,'decomp_expected':dec,'dp_decomp':dn['decomp'],'matches_pattern':sorted(dn['decomp'])==sorted(dec),'metrics':slim(dn),'noC_min':slim(oc),'oldC_min':slim(old),'improvement_vs_noC':oc['R_phi']-dn['R_phi'],'improvement_vs_oldC':old['R_phi']-dn['R_phi'],'same_noC_Rphi_delta':dn['R_phi']-oc['R_phi']})
# C9-driven n30+M^k: n=30+21j j=1..10 ->n51..240? actually C9 + (k)M with n=9+21k; k=3..10 n72..219
c9_list=[]
for k in range(1,11):
    n=9+21*k
    dec=['C9new']+['M21']*k
    x=zero()
    for p in dec:x=addm(x,dict(F[p],_name=p))
    dn=dpnew[n];oc=dpnoc[n];old=dpoldc[n]
    c9_list.append({'n':n,'k':k,'decomp_expected':dec,'dp_decomp':dn['decomp'],'matches_pattern':sorted(dn['decomp'])==sorted(dec),'metrics':slim(dn),'noC_min':slim(oc),'oldC_min':slim(old),'improvement_vs_noC':oc['R_phi']-dn['R_phi'] if oc else None,'improvement_vs_oldC':old['R_phi']-dn['R_phi'] if old else None})
# search prior phase69-90 outputs for n57/n60/n69/n90 explicit mentions/keys
prior=[]
pat=re.compile(r'\b(n57|n60|n69|n90)\b')
base=ROOT.parents[2]
for ph in range(69,91):
    pd=base/f'phase{ph}'
    if not pd.exists():continue
    for p in pd.rglob('*'):
        if not p.is_file() or p.suffix.lower() not in ('.json','.md','.txt'):continue
        try:txt=p.read_text(errors='ignore')
        except Exception:continue
        hits=sorted(set(pat.findall(txt)))
        if hits:prior.append({'phase':ph,'file':str(p.relative_to(base)),'tokens':hits,'count':len(pat.findall(txt))})
# compact DP table selected (all multiples3 up to240)
dp_table=[]
for n in range(3,241):
    if dpnew[n] is not None:
        dp_table.append({'n':n,'metrics':slim(dpnew[n]),'noC_Rphi':dpnoc[n]['R_phi'] if dpnoc[n] else None,'oldC_Rphi':dpoldc[n]['R_phi'] if dpoldc[n] else None})
# explicit blockdiag K27new dimensions/rank/hitting theorem
K27_meta={'blocks':['N18 K 6x18','C9new K 3x9'],'shape':[9,27],'rank':6+3,'D':2069*47,'blockdiag_rank_additive':'rank9 = rank6+rank3','hitting':'If first block coefficients nonzero, N18 hitting hits first18; if first block zero and second nonzero, C9new hitting hits last9; hence every nonzero F7^9 coefficient pair hits; count=7^27-1=65712362363534280139542.','nonzero_count':7**27-1}
out={'primitive_factors':F,'old_C9':C9old,'n27_old_M_F':slim(n27old),'n27_new_N_C':slim(n27new),'n27_improvement_old_minus_new':n27old['R_phi']-n27new['R_phi'],'targets_57_60':tinfo,'n27_driven_periodic':n27_list,'C9_driven_periodic':c9_list,'explicit_n57_identity':{'decomp':dpnew[57]['decomp'],'R_phi':dpnew[57]['R_phi']},'explicit_n60_identity':{'decomp':dpnew[60]['decomp'],'R_phi':dpnew[60]['R_phi']},'prior_output_search_phase69_90':{'pattern':'n57|n60|n69|n90','hits_count':len(prior),'hits':prior[:30],'interpretation':'Phase84 n57 hits are candidate-audit count n57 (not additive length); Phase89 n60 hit explicitly says n60+ not targeted; no prior explicit n57/n60/n69/n90 additive-min report found.','explicit_prior_additive_min_report_found':False},'K27new_meta':K27_meta,'dp_table_3_240':dp_table,'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('DONE wall',time.time()-t0)
print('n57',dpnew[57]['R_phi'],dpnew[57]['decomp'],'noC',dpnoc[57]['R_phi'],dpnoc[57]['decomp'])
print('n60',dpnew[60]['R_phi'],dpnew[60]['decomp'],'noC',dpnoc[60]['R_phi'],dpnoc[60]['decomp'])
print('n27 old/new',n27old['R_phi'],n27new['R_phi'],'diff',n27old['R_phi']-n27new['R_phi'])
print('n27-driven:');
for z in n27_list:print(z['n'],z['dp_decomp']==z['decomp_expected'],z['metrics']['R_phi'],z['improvement_vs_noC'],z['improvement_vs_oldC'])
print('C9-driven:');
for z in c9_list:print(z['n'],z['dp_decomp']==z['decomp_expected'],z['metrics']['R_phi'],z['improvement_vs_noC'],z['improvement_vs_oldC'])
print('prior hits',len(prior),prior[:5])
