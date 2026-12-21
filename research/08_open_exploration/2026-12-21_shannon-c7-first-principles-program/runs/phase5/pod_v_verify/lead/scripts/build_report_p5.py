#!/usr/bin/env python3
import json, datetime, hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; PHASE5=ROOT.parent; CAMPAIGN=PHASE5.parents[1]
def load(p):
    with open(p) as f: return json.load(f)
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for c in iter(lambda:f.read(1<<20),b''): h.update(c)
    return h.hexdigest()
def main():
    L=load(ROOT/'CLAIM_LEDGER.json'); now=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    roles={'c7-v-w1':'exact verifier: E77_17 Krawczyk64, 11 block-ansatz D4 certs, H3 nuance, no exact alpha',
      'c7-v-w2':'Pod E TRMI stationary/KKT audit: stationary class all-n, u1 face, KKT class open',
      'c7-v-w3':'Pod L exact alpha/H3 audit: alpha interval [21,22], H3 arithmetic/Paley13, size-dependent bound; final 8 candidates integrated',
      'c7-v-w4':'Pod S H3 constant/size-dependent bound audit + Pod A G_p pinching/B(p) audit',
      'c7-v-w5':'Pod T Q~ audit: 11 block-ansatz seals, E77_17 redundant, remaining9 numeric; prior art'}
    workers={}
    for w,role in roles.items():
        wd=ROOT/w; sub=wd/'submission.json'; n=0
        if sub.exists():
            try:
                d=load(sub)
                for k in ('audited_candidates','candidates','entries','claims'):
                    if isinstance(d.get(k),list): n=len(d[k]); break
            except Exception: pass
        workers[w]={'role':role,'dir':f'runs/phase5/pod_v_verify/{w}','has_README':(wd/'README.md').exists(),
          'has_submission_json':sub.exists(),'has_submission_md':(wd/'submission.md').exists(),
          'has_scripts':(wd/'scripts').is_dir(),'has_outputs':(wd/'outputs').is_dir(),'reported_items':n}
    roster={'pod':'pod_v_verify','phase':'phase5','role':'independent adversarial verification and synthesis',
      'timeline_tree':'tree-6be26c8968d658d3','shared_task':'task-77','tasks':['solve-p5-v'],
      'campaign':'2026-12-21_shannon-c7-first-principles-program','generated_utc':now,'headcount':6,'lead_count':1,
      'names':['c7-pod-v']+list(roles),'direct_children':list(roles),'no_further_spawning':True,'members':workers,
      'lead_dir':'runs/phase5/pod_v_verify/lead','deliverables':['PHASE5_VERIFICATION.md','CLAIM_LEDGER.md','CLAIM_LEDGER.json','ROSTER.json','POD_REPORT.md','POD_REPORT.json'],
      'write_scope':'runs/phase5/pod_v_verify','environment':{'python':'/opt/homebrew/opt/python@3.15/bin/python3 -B -W error','env':'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1','no_git':True,'no_installs':True,'no_pycache':True}}
    (ROOT/'ROSTER.json').write_text(json.dumps(roster,indent=2)+'\n')
    pods=['pod_s_spectral','pod_t_tensor','pod_l_lower','pod_e_entropy','pod_a_algebraic']
    root_files={p:(sorted(f.name for f in (PHASE5/p).iterdir() if f.is_file()) if (PHASE5/p).exists() else []) for p in pods}
    summary=L.get('summary',{}); C={}
    C['QH']='Carried rigorous finite 21<=alpha(Q_H^2)<=22 (Phase4 audited upper22 chain w1/w2/w3/w4/w5; lower21 verified). Phase5: no 22-set found (ILS/deletion/multi-orbit samples UNSAT), no completed exact alpha<=21 proof; w3 orbit enumeration incomplete at snapshot (64 orbits all lift=False); w1 size22_orbits_m012 completed=True orbits=[] suspicious/not evidence. Exact alpha OPEN {21,22}; alpha(G\') in [20,21]; theta-tightness OPEN; no strict multiplicative upper bound below theta(Q)=5.216754752740535; one-way implication only. Pod L phase5 root docs absent at final snapshot.'
    C['H3']='Universal H3 constant C OPEN; no upper C proven/claimed. Phase-4 C<=5/4 conditional route dead only CONDITIONALLY on rho2(Q)<=4.006566105809835 (numerical rounded-dual; min eig8.243e-6, obj4.00001, residual .006556; NOT exact rational PSD). Exact alpha(Q^2)>=21 => C>=21/rho2(Q)^2; with r_upper: C>=1.3082015799109814 > theta(Q)/4=1.3041886882 gap .0040128917; if rho2(Q)=4 exact C>=21/16=1.3125. Exact disjunction [rho2(Q)>=sqrt(21/(5/4))=4.09878] OR [H3 C<=5/4 fails]; C<1.3041887 numerically excluded not proven; H3 larger C open; even larger C gives no F2(Q)<theta when C rho2(Q)>=theta. Paley13 strongest recorded lower C>=13/9=1.44444 if rho2(P13)=3 exact (conservative rho2(P13)<=3.01 gives >=1.43486); alpha(P13)=3 and alpha(P13^2)=13 exact audited; rho2(P13) SCS 3.00000000006 NUMERIC; theta(P13^2)=13 sandwich. NEW PROVED size-dependent bound: rho2(G box H)<=min(|G|/rho2(G),|H|/rho2(H)) rho2(G)rho2(H)<=min(|G|,|H|)rho2(G)rho2(H) by slice marginals; not universal constant; tight K_n. C5^2 forces C>=5/4; census207 graphs max alpha(G^2)/alpha(G)^2=1.25; 1326 pairs max1.25. H3 open; no F2(Q)<theta; corridor unchanged.'
    C['E']='Pod E phase5 TRMI(1/8) only (EOH out; weighted-C5 not revived). STATIONARY CLASS SOLVED all n: W_s eigen 1+2s cos(2pik/7); invertible s in (u1,1]; W_s^{⊗n}p=m1 unique uniform p=7^{-n}1, m=(1+2s)^n/7^n. On uniform point TRMI(1/8), RENYI(3/2), RENYI-LP PROVED all n: Delta=ln(1+2s), Iq/n=I1(s)<=ln7, 8Delta>=5.973186>ln7; RENYI D32<=1.199262n<<5.973n<=8nDelta; LP 9ln(1+2s)>=ln7 min4.774>0. At s=u1: W=theta^{-1}J+R, R>=0,R1=0; R_n=W^{⊗n}-theta^{-n}J^{⊗n}>=0,R_n1=0; stationary => R_np=(m-theta^{-n})1 => m=theta^{-n}, p in kerR_n cap Delta=Argmin_n(u1): all stationary at u1 are global minimizers. Kernel dim=7^n-5^n+1 (3,25,219); affine dim M_n=7^n-5^n (2,24,218) (minor slip calling kernel dim dim M_n). u1 face known/sampled points pass big margins (n1 .30938, n2 .206456, n3 .240263); all-n entropy/collision floor OPEN. KKT class NOT REFUTED and NOT PROVED: n=1 exhaustive all127 supports at11 rational s: exactly15 KKT each, 0 violations, min TRMI .29152725 at s=3/5 m=83/270 exact, min RENYI2.310645; n=2 w2 40/40/40/39/39 exact rational KKT 0 violations min .1636008 at .6; independent exact S20 m=143104/1534511 offslack51358/7672555 ratio .1636008 RENYI1.2977019; n=3 7/11/12 exact rational KKT 0 violations min .153319; S62 tightest exact rational KKT anywhere: s=.6 only, TRMI .1272978422 (margin +.00229784 over1/8), RENYI1.00438962, LP margin .01176522; S65 .13718986; TRMI(1/7) fails S62; any KKT-universal constant <=.1272978422. Nonstationary random p violate by large margins (motivation; stationarity/KKT essential). No new global cert; K1 n2 exact rational LB .092765173 gap .000491897; KKT-MILP n2 s=.6 dual .09276517 incumbent .09325707; K1 n3 incomplete; endpoint-MGF/RENYI-LP all-n unproved; conditional Theta<=3.3093664483. NO complete proof.'
    C['A']='Pod A phase5 G_p(C7) only. NEW PROVED LOWER: G_p(C7)>=B(p)=2^{p-1}(5+2^p)>=theta(C7) for p>=p*=log2((sqrt(25+8theta)-5)/2)=0.12381820485186351. Proof: arbitrary orthogonal-projection pinching k^{1-p} (Z=Σω^iP_i unitary, Z^k M Z^{-k} same singular values, E(M)=average, Rotfel\'d-Thompson subadditivity; no equal-rank assumption; classical theorem cited, not formalized) + vertex partition {0,2,4,5}=K2⊔2K1 value 2+2^p, {1,3,6}=independent3 value3, component additivity, G_p(K2)=2^p, independent=m, block-identity phase4. Supersedes phase4 p>=0.6162986961. Remaining OPEN 0<p<p*=0.1238182048518635; best lower max(B(p),3.2588407547461085), upper3.5*2^p (N7); limsup p->0<=7/2, liminf>=7/2=G_p>=H_f open. No subtheta d-representation; small-p d2 multistart best=N7; rank>=8 d2 open. New open conjecture w3: product top ceil(7d/2) singular values>=1 => AM-GM G_p>=7/2 all p (numerical d1,2,3 only; product all nonzero can be<1 so cutoff essential). No monotonicity/interpolation proof; paths P_{2m}=m2^p exact; P3/P5 open. FALSE-POSITIVE resolution: naive pinching test violation due float ~1e-16 zero singular values^p; zeroing below relative1e-9 gives max ratio<=.99999924 (w4 4000 samples p=.01-.9); Pod A w4/w5 tests 0 violations; pinching proof valid. Rank-sharpened candidate sum m_i^p/N^p separately false (ranks[1,2],p=.5 ratio1.414214 vs1.393847). w1 interim claim pinching numerically false max2.217 is artifact/misreading, superseded. G_p(Q_H) best explicit6.398402>theta_Q; box etc unchanged. No strict G_p<theta; no Theta change; NO complete proof.'
    C['T']='Pod T phase5: ELEVEN exact A=B block-ansatz D4 certificates over Q: P3rec6,8,9,10,11,13,15, E77_2,7,17, coordblock_p3_23_ones; independently verified by w1 own contraction (phase5_block_cert_audit.json) and w5 Fraction recomputation 11/11; mode_pair caveat most [0,2,1] (T transposed (a,c,b)), P3rec9/E77_17 literal [0,1,2], E77_7 [0,2,1]; supports canonical; soundness invariant. Hence Q(T)>=4, Q~>=4, H(T)>=4>theta every admissible H on all 11. ALL hard P3 escape candidates sealed. E77_17 additionally full64 Krawczyk64 exact-rational audits: w1 own r=1/500000 margin2.183927373e-7; w5 r=1e-8 margin7.396319e-9; w1-w3 r=1e-8 margin7.714887e-9; redundant. Phase4 E77_9,20,8,30 Krawczyk seals carried. Remaining certificate-less hard9: E77_0,6,10,11,13,16,24,28,F567_O34_allones numeric only (max ranks w1 61,59,59,60,59,59,58,56,59; F567 sym37-39/gen58-59; no rank64 beyond E77_17); no Q(T)=3, no Q~<theta, no H<theta, no new spectral point. w4 extend flags provisional 55 all dropped on refine (best RMS<=2.17e-10; most<=1e-12), false positives not D4 failure; screen incomplete; no |O|=7 all-T theorem. Root PHASE5_RESULTS matches; root bonus all-T Q>=4 over F2 size-21 slice strata NOT independently audited (reported-unverified). w3 README stale; Pod T lead wrote rank64_E77_17.npy hygiene violation redundant. NO complete proof.'
    corrections=[
      'w1 interim claim general arbitrary unequal-rank pinching numerically false (max ratio2.217 p=.01 etc) is WRONG/artifact (float ~1e-16 zero singular values^p); zeroing relative1e-9 gives max ratio<=.99999924; w4/w5/Pod A tests 0 violations; arbitrary-projection pinching k^{1-p} PROVED (w4 phase5; Z unitary, averaging, Rotfel\'d-Thompson subadditivity); rank-sharpened candidate sum m_i^p/N^p separately false. Pod A B(p) lower bound valid; remaining p<p*=0.1238182048518635 only.',
      'H3 C<=5/4 route dead only CONDITIONALLY on rho2(Q)<=4.0065661058 NUMERICAL rounded-dual (not exact rational PSD; min eig8.243e-6, obj4.00001, residual .006556); exact disjunction [rho2(Q)>=sqrt(21/(5/4))=4.09878] OR [H3 C<=5/4 fails]; C<1.3041887 numerically excluded not proven; C>=21/16=1.3125 if rho2(Q)=4 exact; Paley13 C>=1.44444 (conservative1.43486) lower NUMERICAL in rho2(P13) SCS (alphas exact); size-dependent H3 bound valid but not constant.',
      'Pod E dim slips: kernel dim R_n=7^n-5^n+1 (3,25,219); affine dim M_n=kerR_n cap Delta=7^n-5^n (2,24,218); root/w1/w4 call kernel dim dim M_n. w2 02 summary min_TRMI_ratio_all_exact_KKT=.153319 excludes own S62/S65 rows; true min S62 .1272978422. w4 initial kkt_search int64 crash fixed; w5 harness narrative partly stale; root README absent; S62/S65 KKT only at s=.6; KKT class n>=2 nonexhaustive not refuted/proved.',
      'Pod L phase5 root report absent at final snapshot; w3 exhaustive 22-orbit enumeration incomplete (66 orbits at close, all lift False, completed=None; no completed=true); w1 size22_orbits_m012.json completed=True orbits=[] suspicious/empty bug not evidence; no exact alpha(Q_H^2)=21 proof; rigorous interval remains [21,22]; theta-tightness open.',
      'Pod T root bonus "all-T Q>=4 over F2 for size-21 slice strata" NOT audited by w1/w5 — reported-unverified; w3 README stale (coordblock/E77_17/14 numeric); w4 extend_screen killed/incomplete; provisional55 flags all algebraic refined dropped to<=2.17e-10, false positives not D4 failure; 31 unrefined open; no |O|=7 all-T theorem; Pod T lead wrote rank64_E77_17.npy violating brief no-.npy (redundant).',
      'w1 phase5_claim_audit baseline interval [21,23] historical only; current carried [21,22]. n^p proved p<=1 carried; G_p threshold improved .6163 -> p*=.1238182; G_p>=H_f and top-k singular product conjecture open. No finite-level Theta claim; one-way implication only; lead alpha=24 retraction carried; w3 final submission/README received and integrated (8 candidates).']
    report={'campaign':'2026-12-21_shannon-c7-first-principles-program','phase':'phase5','pod':'pod_v_verify',
      'role':'independent adversarial verification and synthesis','timeline_tree':'tree-6be26c8968d658d3','shared_task':'task-77',
      'generated_utc':now,'status':'Phase 5 audit complete: NO complete proof; alpha(Q_H^2) in {21,22} open; theta-tightness OPEN; H3 constant open; corridor unchanged',
      'answer_complete_proof_exists':False,
      'certified_corridor':{'lower':'3.2588407547461085 (prior-audited; Lean floor 3.258840066218353)','upper':'vartheta(C7)=3.3176672073940954','unchanged':True},
      'headcount':6,'solution_claims_accepted':0,'ledger_summary':summary,'phase5_results':C,'corrections':corrections,
      'pod_root_files':root_files,'worker_summaries':workers,
      'deliverables':{'PHASE5_VERIFICATION.md':sha(ROOT/'PHASE5_VERIFICATION.md') if (ROOT/'PHASE5_VERIFICATION.md').exists() else None,
        'CLAIM_LEDGER.md':sha(ROOT/'CLAIM_LEDGER.md'),'CLAIM_LEDGER.json':sha(ROOT/'CLAIM_LEDGER.json'),'ROSTER.json':sha(ROOT/'ROSTER.json')}}
    (ROOT/'POD_REPORT.json').write_text(json.dumps(report,indent=2)+'\n')
    md=[]; md.append('# POD_REPORT — Pod V: Phase-5 independent audit and synthesis'); md.append('')
    md.append(f'- Campaign: `2026-12-21_shannon-c7-first-principles-program`; **phase 5**; pod `pod_v_verify`; lead `c7-pod-v`; same 6-member roster; tree-6be26c8968d658d3; **shared task-77**.')
    md.append(f'- Generated (UTC): {now}. Companions: `POD_REPORT.json`, `PHASE5_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`.')
    md.append(''); md.append('## 0. Answer: does any complete proof exist?'); md.append('')
    md.append('**NO.** Pod V independently audited Phase-5 results from Pods E, S, A, T, L. No complete proof of Theta(C7)<theta, Theta(Q_H)=theta(Q_H), a strict multiplicative upper bound below theta(Q_H), Q(T)=3/Q~<theta, universal H3, or all-n TRMI(1/8) exists. **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. '
              f'Phase-5 ledger: **{summary.get("n_candidates")} entries, 0 solution claims**; classes: '+', '.join(f'`{k}`={v}' for k,v in sorted(summary.get('by_verdict_class',{}).items()))+'.')
    md.append(''); md.append('## 1. Phase-5 results by target'); md.append('')
    for k in ['QH','H3','E','A','T']:
        md.append(f'### {k}'); md.append(''); md.append(C[k]); md.append('')
    md.append('## 2. Adversarial corrections and superseded claims'); md.append('')
    for x in corrections: md.append(f'- {x}')
    md.append(''); md.append('## 3. Worker deliverables'); md.append('')
    for w,v in workers.items(): md.append(f"- `{w}`: README={v['has_README']}, submission.json={v['has_submission_json']}, submission.md={v['has_submission_md']}, scripts={v['has_scripts']}, outputs={v['has_outputs']}, reported_items={v['reported_items']}")
    md.append(''); md.append('## 4. Pod root files present at final snapshot (Phase 5)'); md.append('')
    for p,f in root_files.items(): md.append(f'- `{p}`: '+', '.join('`'+x+'`' for x in f))
    md.append(''); md.append('## 5. Open obligations')
    md.append('- Q_H: exact alpha(Q^2) in {21,22}; no 22-set/no complete alpha<=21 proof; theta-tightness open; no strict multiplicative upper below theta(Q); theta(G\') unsolved; H_f(Q_H) unknown.')
    md.append('- S/H3: universal C unproved/no upper C; small-C route dead only numerically conditional on rho2(Q)<=4.0065661; Paley13 lower numeric; size-dependent bound valid; F2(Q)<theta(Q) conditional only, separates Q not C7.')
    md.append('- A/G_p: p<p*=0.1238182048518635 open; G_p>=H_f/top-k product conjecture open; no subtheta matrix; G_p(Q_H) no strict.')
    md.append('- T: 9 hard candidates numeric-only: E77_0,6,10,11,13,16,24,28,F567_O34_allones; no Q=3/Q~<theta/H<theta; all hard P3 sealed; no |O|=7 all-T theorem; F2 size21 slice bonus unverified.')
    md.append('- E: global TRMI(1/8) unproved; u1 face entropy/collision floor open; KKT class not refuted/not proved (n>=2 nonexhaustive); S62 tightest .1272978422; endpoint-MGF/RENYI-LP all-n unproved; K1 gap .000491897.')
    md.append(''); (ROOT/'POD_REPORT.md').write_text('\n'.join(md)+'\n')
    print('wrote ROSTER.json POD_REPORT.json POD_REPORT.md', summary.get('n_candidates'), summary.get('by_verdict_class'))
if __name__=='__main__': main()
