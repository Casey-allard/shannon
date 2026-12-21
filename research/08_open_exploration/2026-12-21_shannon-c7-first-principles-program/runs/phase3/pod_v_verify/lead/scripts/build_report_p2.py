#!/usr/bin/env python3
"""Generate Phase-2 ROSTER.json, POD_REPORT.json and POD_REPORT.md for Pod V."""
from __future__ import annotations
import json, datetime, hashlib
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
PHASE2 = ROOT.parent
CAMPAIGN = PHASE2.parents[1]
def load(p):
    with open(p) as f: return json.load(f)
def sha256(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for c in iter(lambda:f.read(1<<20),b''): h.update(c)
    return h.hexdigest()
def main():
    ledger=load(ROOT/'CLAIM_LEDGER.json'); now=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    roles={
      'c7-v-w1':'Phase-2 calibration/verifier harness + independent exact reproduction (Q_H exact theta Q(y), Krawczyk40 exact rational interval audit, reflexive densities, G_p certifier)',
      'c7-v-w2':'Phase-2 independent adversarial audit of Pod S',
      'c7-v-w3':'Phase-2 independent adversarial audit of Pod T (repaired Krawczyk40, sparse Q~, dominance retraction)',
      'c7-v-w4':'Phase-2 independent adversarial audit of Pod L (Q_H) and Pod E (TRMI)',
      'c7-v-w5':'Phase-2 independent adversarial audit of Pod A (G_p) + prior art',
    }
    workers={}
    for w,role in roles.items():
        wd=ROOT/w; sub=wd/'submission.json'; n=0
        if sub.exists():
            try:
                d=load(sub)
                for k in ('audited_candidates','candidates','entries','claims','phase2_claim_audits','exact_reproductions'):
                    if isinstance(d.get(k),list): n=len(d[k]); break
            except Exception: pass
        workers[w]={'role':role,'dir':f'runs/phase2/pod_v_verify/{w}',
                    'has_README':(wd/'README.md').exists(),'has_submission_json':sub.exists(),
                    'has_submission_md':(wd/'submission.md').exists(),'has_scripts':(wd/'scripts').is_dir(),
                    'has_outputs':(wd/'outputs').is_dir(),'reported_items':n}
    roster={'pod':'pod_v_verify','phase':'phase2','role':'independent adversarial verification and synthesis',
            'timeline_tree':'tree-6be26c8968d658d3','shared_task':'task-63','tasks':['solve-p2-v'],
            'campaign':'2026-12-21_shannon-c7-first-principles-program','generated_utc':now,
            'headcount':6,'lead_count':1,'names':['c7-pod-v']+list(roles),'direct_children':list(roles),
            'no_further_spawning':True,'members':workers,'lead_dir':'runs/phase2/pod_v_verify/lead',
            'deliverables':['PHASE2_VERIFICATION.md','CLAIM_LEDGER.md','CLAIM_LEDGER.json','ROSTER.json','POD_REPORT.md','POD_REPORT.json'],
            'write_scope':'runs/phase2/pod_v_verify',
            'environment':{'python':'/opt/homebrew/opt/python@3.15/bin/python3 -B -W error',
                           'env':'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1','no_git':True,'no_installs':True,'no_pycache':True}}
    (ROOT/'ROSTER.json').write_text(json.dumps(roster,indent=2)+'\n')
    pods=['pod_s_spectral','pod_t_tensor','pod_l_lower','pod_e_entropy','pod_a_algebraic']
    root_files={p:(sorted(f.name for f in (PHASE2/p).iterdir() if f.is_file()) if (PHASE2/p).exists() else []) for p in pods}
    expected={'pod_s_spectral':['PHASE2_RESULTS.md','BLOCKER.md','LEDGER.md','POD_REPORT.md','ROSTER.json'],
              'pod_t_tensor':['PHASE2_RESULTS.md','BLOCKER.md','LEDGER.md','ROSTER.json'],
              'pod_l_lower':['PHASE2_RESULTS.md','BLOCKER.md','LEDGER.md','POD_REPORT.json','ROSTER.json'],
              'pod_e_entropy':['PHASE2_RESULTS.md','BLOCKER.md','LEDGER.md','POD_REPORT.json','ROSTER.json'],
              'pod_a_algebraic':['PHASE2_RESULTS.md','PHASE2_BLOCKER.md','PHASE2_LEDGER.md','POD_REPORT.json','ROSTER.json']}
    missing={p:[f for f in expected[p] if f not in root_files[p]] for p in pods}
    summary=ledger.get('summary',{})
    pv=[
     {'pod':'T','verdict':'NO complete proof; ML-P2 open','new':[
       'Original 36x36 Krawczyk O34_allones withdrawn/invalid (36 of 64 equations; omitted residual ~1e-6). Repaired 40x40 interval-Krawczyk on all 40 distinct symmetric equations (all 64 rows covered by exact mode-swap symmetry): independently audited by w3 (binary64 outward nextafter) and w1 (exact rational Fraction interval) => F357 min margin 2.14694e-6, F367 min margin 3.36652e-6; O34_allones F357/F367 Q(T)>=4 certified (computer-assisted exact; IEEE float interval not proof-assistant formalized). F567 NO_RANK40_SYMMETRIC_POINT (best rank 39) stays numeric-only.',
       'w5 retracted containment dominance im(L_T) subset im(J_maps) (tangent necessary not sufficient; maps-only ranks 40..56 at 16 exact points <64); phase-1 full-77 maps-only rank64 dominance remains valid. Root PHASE2_RESULTS combined-rank64 clause false and unused; remove wording.',
       'Exact O7 sparse escape (7 offdiag clique-supported) block-ansatz D4<=T over Q => Q(T)>=4; 11/16 coordinate-sealed strata all-T Q>=4; 31 77 escape supports enumerated exact; hard P3 records; no Q=3, no Q~<theta, no Q~>=7/2, no H<theta.'],
       'no_solution':'No Q(T)=3, no Q~<theta/H<theta; F567 O34 numeric only; 7 hard P3 rank-(7,6,7), 15 hard 77 escape supports and higher patterns open.'},
     {'pod':'S','verdict':'NO complete proof; reflexive hom-density hypothesis refuted; F2/H3 conditional/open','new':[
       'Reflexive closure/homomorphism density t(F,G^refl) exactly strong-product multiplicative (I+A_{G box H}=(I+A_G) tensor (I+A_H)); t(K2,C5)=3/5, C5^2=9/25, C7=3/7, C7^2=9/49; complement densities nonmultiplicative (2/5 vs 16/25).',
       'Main Phase-2 reflexive hom-density monomial algebra hypotheses refuted as sub-theta mechanism (finite-F class extremals fail on disconnected graphs and monotonicity); asymmetric-corner lambda and tensor-root corners refuted; single-corner rigidity and ESH hierarchy valid fragments; inertia prior art; closure-other hypotheses refuted.',
       'Exact F<=5 identity (w2): all 31 connected F<=5 satisfy hom(F,C7^refl)/7=hom(F,C6^refl)/6 => any valid monomial has f(C7)>=3*(7/6)=3.5>theta exactly; larger-F LP subtheta extremals invalid on disconnected/random/monotonicity (root count slip 31+7 extras, not 38); F_{theta\'} Schrijver type refinement CONDITIONAL: graph-level cohom monotonicity valid, first finite type-class separation theta\'(H5(U))=29.0018117<30 (independent SCS theta\'=29.0018386 vs theta 29.999992), P1-P4/G27/open, no f(C7)<theta; ESH/inertia/theta\'/chi_bar_f/H_f/Phi_box/G_p theta-tight/prior; Pod S phase2 has zero Q_H mentions; F2/rho2 status unchanged: H2 proved, rho2 supermultiplicative -> F2 exists >=Theta without H3; H3 open/C>=5/4; F2 theta-tight only numerical evidence (not theorem; not proved non-spectral); rho_OC/rho_clq refuted; VSC prior; no strict all-n bound.'],
       'no_solution':'No new admissible monotone multiplicative invariant with strict value below theta; H3 open; F2 no strict bound.'},
     {'pod':'L','verdict':'NO complete proof; Q_H theta-tightness OPEN','new':[
       'All eight Q_H are one GL(2,7) isomorphism class (49 vertices, 637 edges, 26-regular connected, Aut order 294, rank-11 translation association scheme, alpha=4 exact, omega=8, 735 max 4-sets), 11-eigenvalue cyclotomic spectrum, lambda_min=-1-3y, lambda_max=26.',
       'NEW EXACT certificate (w1): theta(Q_H)=theta(C7)^3/7=-35+98y-42y^2 in Q(y) for ALL 8 via translation-symmetry-reduced circulant primal/dual SDP LP (11/14 vars, all 49 Fourier eigenvalues >=0 exact); upgrades Pod L numeric SDP to exact-algebraic proof. theta(Q^2)=theta^2; Delsarte/Schrijver theta\' equal theta on Q/all powers; fractional clique cover 49/8; complement theta 9.3928; Haemers probes no rank<=5.',
       'Finite codes: alpha(Q^2) in [20,27] (verified 20-set in Q^2; 980-word lift into C7^6 zero-conflict rate 3.1516478045), alpha(Q^3) in [80,141]; Theta(Q_H) in [sqrt20=4.472135955, theta(Q)=5.216754753]; threshold B^3/7~4.9438 not reached. Conditional: Theta(Q)=theta(Q) => Theta(C7)=theta; Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q).',
       'Invalid early drafts q2_milp.json (claimed 10-set has 3 exact conflicts; malformed matrix) and q2_delsarte_lp.json (sign/difference reversed; n=1 infeasible impossible) retracted; corrected n1 LP=theta; MILP timeout no bound.'],
       'no_solution':'Theta(Q_H)=theta(Q_H) unproved; no strict upper obstruction below theta(Q_H); alpha(Q^2) exact open [20,27]; no equality construction.'},
     {'pod':'E','verdict':'NO complete proof; TRMI(1/8) OPEN','new':[
       'No all-n proof of TRMI(1/8); no certified-global counterexample inside [u1,3/5] at n=3/4; EOH not revived. Min global-candidate beta=0.1452883 at p*; S62 smallest anywhere .12729784 (+.00230), S65 .13718986; KKT+SOSC proof nearly sharp.',
       'Outside-window exact boundaries: n=2 strict-local S16 crosses 1/8 at s=.6594985658 (bracket width 1e-8), n=3 continuation root .6154724588 (width 1e-7); true S13 crystals s=.70-.95 fail TRMI .0614716-.0616311 (and EOH .3019-.3062); window essential.',
       'New partial candidates: S8 sublemma nDelta >= (1/8)ln(1+chi^2) implies TRMI but fails S62 (.124248) and crystals; RENYI(3/2) 8nDelta>=D_{3/2} survives S62/S65, window min 1.153203 at p*, fails crystals, unproved; alpha=7/4 fails S62. Spectral/LSI/Renyi-2/waterfill/linear/MTP2 diagnostics negative; symmetry averaging invalid.',
       'Global cert gap: DNN floor theta^{-n}; K1 n=2 exact rational lower bound m>=92765173/1000000000=.092765173 (gap .000491897=.52746%; closes 79.5% DNN gap; no global cert); K1 n=3 incomplete; p* global optimality open. Data-label correction: w3 row n=2 crystal was uniform max-code distribution not true S13 crystal; conclusion crystals fail remains true via true crystals. Weighted-C5 NOT A PROOF ROUTE.'],
       'no_solution':'TRMI(1/8) unproved all-n; non-crystallinity/p* global optimality open; no global certificate; conditional bounds (TRMI 3.3093664483, EOH 3.3165633946) conditional only.'},
     {'pod':'A','verdict':'NO complete proof; G_p open/no sub-theta value','new':[
       'G_p only in Phase 2; Theta_box explicitly not revisited (prior art). Best explicit still d=2 clique-partition N7: G_p(C7)<=3.5*2^p = 3.512151(.005), 3.548858(.02), 3.623427(.05), 3.751207(.1), 4.020444(.2), 4.309005(.3), 4.949747(.5), 6.531231(.9), 6.761554(.95), exact 7 p>=1; limit H_f=3.5; all >theta. C5<=2.5*2^p; C5^2<=(2.5*2^p)^2.',
       'New negative searches: w4 eps-homotopy/dims/hermitian/rank targets no improvement; w5 exact certifier enclosures (theta width 3.73e-61; clique certified above theta; new rational similarity d2 rank7 p=1/200 [3.51583760712,3.51583760722], p=1/20 [3.6618251116,3.6618251117], integer rank14 d2 p=1/200 [7.0055344589,7.0055344654] >theta); w1 exhaustive all 16,640 perfect matchings of C7[K2] (16 cycle types), best per p equals N7 clique exactly; w2 symmetrization counterexample (Hermitian averaging can increase sum sigma^p).',
       'n^p status: trace derivation insufficient for d>1; n^p NOT disproved; open conjecture sum sigma_i(M)^p >= d n^p tested 15 points + 4000 random matrices/point no violation. If proved G_p(G)>=|V|^p; C7 7^p>=theta for p>=ln(theta)/ln7=0.61645..., small p still need H_f/continuity. Valid lower bounds only C5 sqrt5, C5^2 5, C7 corridor.',
       'Reporting bugs (negative conclusion unchanged): lead gp_d2_complex_search worse than clique because starting witness value not retained; gp_rank7_manifold 4.164 inflated by tiny zero singular values (thresholded 3.623456); lower_bound_relaxation sum sigma=14 equality not valid lower bound; relaxation_global d2 minima below theta at p<=.35 for one-large limit but not shown realizable; w4 general_d2_gradient worse than clique. No dual >=theta; G_p>=H_f open.'],
       'no_solution':'No explicit G_p(C7)<theta block matrix or rigorous dual lower bound >=theta; n^p conjecture open; Theta_box prior art/no power law.'}
    ]
    live=[
      {'id':'Q_H theta-tightness','pod':'L','status':'OPEN; all 8 Q_H one GL(2,7) class; exact theta(Q_H)=theta^3/7=-35+98y-42y^2 in Q(y) all 8 (w1 circulant LP); alpha=4, omega=8; alpha(Q^2) in [20,27], alpha(Q^3) in [80,141]; Theta(Q_H) in [sqrt20,5.216754753]; standard screens theta-tight; no upper obstruction; no equality construction',
       'obligation':'Prove Theta(Q_H)=theta(Q_H) (equality branch => Theta(C7)=theta) or find strict upper bound <theta(Q_H) (refutes quotient route); compute alpha(Q^2) exact'},
      {'id':'Sparse Q~','pod':'T','status':'OPEN; ML-P2 unresolved; O7 exact Q>=4 (7 offdiag); 11 coordinate-sealed strata all-T Q>=4; repaired 40-row Krawczyk certifies O34_allones F357/F367 Q>=4 (F567 numeric only); 31 77 escape supports exact; generic full-77 Q>=4 open dense; hard P3/77 and higher patterns unscreened; no Q=3/Q~<theta/Q~>=7/2',
       'obligation':'Explicit sparse sound T with Q(T)=3 and Q~(T)<theta (or H(T)<theta), or prove Q~(T)>=7/2 (or Q>=4) for all sparse escape sound tensors; repair/persist hard-screen certs'},
      {'id':'TRMI(1/8)','pod':'E','status':'OPEN; no all-n proof; no in-window global counterexample; exact/lab window points pass; S62 smallest .12729784; exact outside-window roots .6594985658 (n2), .6154724588 (n3); true S13 crystals s>=.70 fail; S8 and RENYI(3/2) sufficient candidates unproved; K1 n2 exact lower bound .092765173 (no global cert); p* global open',
       'obligation':'Prove all-n global-minimizer TRMI(1/8)+non-crystallinity, or certified-global counterexample inside [u1,3/5] at n>=3/4'},
      {'id':'Closure F2/rho2','pod':'S','status':'CONDITIONAL/OPEN; H2 proved, rho2 supermultiplicative => F2 exists >=Theta without H3; H3 open/C>=5/4; F2 theta-tight only strong numerical evidence; not proved non-spectral; rho_OC/rho_clq refuted; reflexive hom-density hypothesis refuted as sub-theta mechanism; no new admissible closure',
       'obligation':'Prove/refute H3 or any all-n rho2(C7^n) exponential absolute deficit below theta, or construct genuinely new monotone multiplicative invariant with window value'},
      {'id':'G_p','pod':'A','status':'CONDITIONAL/OPEN; best explicit G_p(C7)<=3.5*2^p>theta; exhaustive matching class best=N7; many negative searches; no sub-theta matrix or dual>=theta; G_p>=H_f open; n^p open conjecture (trace derivation insufficient)',
       'obligation':'Explicit d-representation with sum sigma_i^p/d<theta or rigorous dual lower bound >=theta; prove n^p conjecture or G_p>=H_f'},
      {'id':'Theta_box','pod':'A (closed prior art)','status':'PRIOR_ART Stage-27/Stage-18; not revisited Phase 2; r_+(C7^4)<=146 finite only (3.482>theta), r_+<=120 unreachable by lift, lift rate>=3.5>theta; no power law r_+(C7^{2k})<=11^k-1',
       'obligation':'No new Phase-2 route; power law open if ever revisited'},
      {'id':'Weighted-C5','pod':'S/E','status':'NOT A PROOF ROUTE (PV-CORR-WC5-01 carried; Pod E compliance confirmed); open separate weighted-pentagon question only',
       'obligation':'Requires NEW upper-bound reduction from weighted C5 to C7; primary Step-19 gives only lower bound Theta(C7)^5>=Theta_w(H6) and D2'}]
    corrections=[
      'Pod T w3 original 36x36 Krawczyk O34_allones Q>=4 INVALID/withdrawn (36 of 64 equations; omitted residuals ~1e-6; Jsym ranks 36/39/39). Repaired 40x40 Krawczyk audited and accepted ONLY for F357/F367 O34_allones (w3 binary64 outward interval; w1 exact rational Fraction interval, margins 2.14694e-6/3.36652e-6); F567 NO_RANK40 numeric only; IEEE binary64 interval not proof-assistant formalized.',
      'Pod T w5 containment dominance im(L_T) subset im(J_maps) RETRACTED (tangent necessary not sufficient; maps-only ranks 40..56<64 at 16 exact points; phase-1 full-77 maps-only rank64 dominance stands); root PHASE2_RESULTS combined [L_T|J] rank64 criterion FALSE and unused; remove wording.',
      'Pod L w1 early q2_milp.json invalid (malformed matrix; claimed 10-set has 3 exact conflicts in Q_H^2; corrected did_not_complete; alpha(Q^2) only [20,27]); q2_delsarte_lp.json sign/difference reversed/infeasible at n=1 (correct n1=theta; n2 incomplete); withdrawn.',
      'Pod A n^p: trace derivation insufficient for d>1; n^p NOT disproved; open conjecture sum sigma_i(M)^p >= d n^p (15 points + 4000 random matrices/point no violation); valid lower bounds only C5 sqrt5, C5^2 5, C7 corridor.',
      'Pod A lead reporting bugs: gp_d2_complex_search worse than feasible clique (starting witness value not retained); gp_rank7_manifold 4.164 inflated by tiny numerical-zero singular values (thresholded 3.623456); lower_bound_relaxation equality sum sigma=14 not valid lower bound; general_d2_gradient worse than clique; negative conclusion unchanged.',
      'Pod E w3 README row n=2 crystal s=.7/.8/.9 mislabeled uniform max-code distribution (support10,m=.1,Delta=0,Iq=ln10) not true S13 crystal (support13,m=.09630123,Delta=.070727,ratio .061472); conclusion crystals fail remains true via true crystals.',
      'Pod T w3 hard-screen records 2,3,4 exact per log but maps not persisted/reported-unverified; 6,8,9 numeric only; 10-15/hard77 unscreened; Laurent 1-PS log only preliminary; border-rank lower bounds do not lower-bound subrank Q~.',
      'Hygiene: Pod A worker c7-a-w5 created __pycache__ in Pod A phase2 dir 13:53-13:57 (w5 reported); none remained at lead final check 14:13. Q_H subgroup quotient concept prior art cycle18 Thm S18.1 (k=1,2 exhaustive); 49-vertex theta-tightness specialization new. F2 wording cautions from Phase 1 still apply (not proved non-spectral; theta-tight numerical only).']
    report={'campaign':'2026-12-21_shannon-c7-first-principles-program','phase':'phase2','pod':'pod_v_verify',
      'role':'independent adversarial verification and synthesis','timeline_tree':'tree-6be26c8968d658d3','shared_task':'task-63',
      'generated_utc':now,'status':'Phase 2 audit complete: NO complete proof of Theta(C7) exists in any Phase-2 material; corridor unchanged',
      'answer_complete_proof_exists':False,
      'certified_corridor':{'lower':'3.2588407547461085 (imported prior-audited C23/d700; Lean floor 3.258840066218353)',
        'upper':'vartheta(C7)=3.317667207394095392733208298072381371... (exact cubic root bracket)','unchanged':True},
      'headcount':6,'solution_claims_accepted':0,'ledger_summary':summary,'phase2_pod_verdicts':pv,
      'live_candidates_status':live,'corrections_register':corrections,
      'pod_root_files':root_files,'pod_expected_missing':missing,'worker_summaries':workers,
      'deliverables':{'PHASE2_VERIFICATION.md':sha256(ROOT/'PHASE2_VERIFICATION.md') if (ROOT/'PHASE2_VERIFICATION.md').exists() else None,
        'CLAIM_LEDGER.md':sha256(ROOT/'CLAIM_LEDGER.md'),'CLAIM_LEDGER.json':sha256(ROOT/'CLAIM_LEDGER.json'),'ROSTER.json':sha256(ROOT/'ROSTER.json')}}
    (ROOT/'POD_REPORT.json').write_text(json.dumps(report,indent=2)+'\n')
    L=[]
    L.append('# POD_REPORT — Pod V: Phase-2 adversarial proof audit and synthesis')
    L.append('')
    L.append(f'- Campaign: `2026-12-21_shannon-c7-first-principles-program`; **phase 2**; pod `pod_v_verify`; lead `c7-pod-v`; same 6-member roster `c7-pod-v` + `c7-v-w1..w5`; tree-6be26c8968d658d3; **shared task-63**.')
    L.append(f'- Generated (UTC): {now}. Machine-readable companion: `POD_REPORT.json`; ledger: `CLAIM_LEDGER.md/json`; detailed verification: `PHASE2_VERIFICATION.md`; roster: `ROSTER.json`.')
    L.append('')
    L.append('## 0. Answer: does any complete proof exist in Phase-2 materials?')
    L.append('')
    L.append('**NO.** Pod V independently audited every Phase-2 candidate/claim delivered by Pods S, T, L, E, A (all five pods filed final Phase-2 reports). '
             'No complete proof of `Theta(C7)<theta`, `Theta(C7)=theta`, any all-n strict upper bound below theta, or any all-n lower construction reaching theta exists in the audited material. '
             '**Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. '
             f'The Phase-2 ledger has **{summary.get("n_candidates")} entries**, **0 solution claims**; canonical classes: ' + ', '.join(f'`{k}`={v}' for k,v in sorted(summary.get('by_verdict_class',{}).items())) + '. '
             'New Phase-2 results are rigorous fragments: exact Q_H theta certificates/structure, repaired Krawczyk40 for two O34 tensors, O7/11-strata exact seals, exact TRMI boundaries/K1 lower bound, exhaustive G_p matching-class negatives, and retractions/corrections — not a solution.')
    L.append('')
    L.append('## 1. Phase-2 pod verdicts')
    L.append('')
    for x in pv:
        L.append(f'### Pod {x["pod"]} — {x["verdict"]}')
        for y in x['new']: L.append(f'- {y}')
        L.append(f'- **No-solution check:** {x["no_solution"]}')
        L.append('')
    L.append('## 2. Live candidates and exact remaining obligations after Phase 2')
    L.append('')
    L.append('| Candidate | Pod | Phase-2 status | Missing obligation |')
    L.append('| :--- | :--- | :--- | :--- |')
    for c in live: L.append(f'| {c["id"]} | {c["pod"]} | {c["status"]} | {c["obligation"]} |')
    L.append('')
    L.append('## 3. Adversarial corrections recorded in Phase 2 (do not propagate false claims)')
    L.append('')
    for c in corrections: L.append(f'- {c}')
    L.append('')
    L.append('## 4. Exact receipts and reproducibility')
    L.append('')
    L.append('- Lead re-ran exact harnesses in Phase-2 scope: `lead/outputs/pod_v_harness_p2.json` ALL_EXACT_SELFTESTS_PASSED; `check_pod_l_constants_p2.json` PASS; `check_msquad47_p2.json` exact L3 refutation reproduced; `weighted_c5_reduction_audit.md/json` carried from Phase 0.')
    L.append('- c7-v-w1: ALL_PHASE2_SELFTESTS_PASSED, EXACT_RATIONAL_KRAWCZYK40_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK (manifest sha256 `952487ea...`); exact Q(y) circulant LP certificates theta(Q_H)=theta^3/7 all 8; alpha=4, omega=8, spectrum, GL(2,7) class; exact rational Fraction interval audit of repaired 40-row Krawczyk margins 2.14694e-6 (F357)/3.36652e-6 (F367); O7 exact certificate; reflexive densities; G_p exact certifier.')
    L.append('- c7-v-w2: 12 audited Pod S candidates; reflexive hom-density identity and refutations, asymmetric-corner/tensor-root refutations, single-corner rigidity, ESH hierarchy, inertia prior art, theta\' type refinement conditional, weighted-C5 obstruction; Pod S final docs audited/compliance.')
    L.append('- c7-v-w3: 9 Pod T candidates; original 36-row Krawczyk invalid audit; repaired 40-row Krawczyk audit VALID F357/F367 only (F567 NO_RANK40); containment dominance retraction; O7/11 coordinate-sealed strata/31 77 escape supports/16 exact points; hard-screen partial persistence caveat.')
    L.append('- c7-v-w4: 28 Pod L/E candidates; Q_H independent construction/GL isomorphism/alpha/theta/bounds; invalid q2_milp/q2_delsarte flagged & retracted; TRMI exact ratios/boundaries/K1 n=2 exact rational replay .092765173; S13 crystal label correction; no complete proof.')
    L.append('- c7-v-w5: 9 Pod A candidates (8 unique after carry merges); G_p baseline/exhaustive matching verification/corrections; exact certifier enclosures; n^p open conjecture; lead reporting bugs; prior-art FTS (Q_H cycle18 prior art); hygiene reporting.')
    L.append('')
    L.append('## 5. Pod root-document completeness at final snapshot')
    L.append('')
    for p in pods:
        L.append(f'- `{p}` root files: ' + ', '.join(f'`{x}`' for x in root_files[p]))
        if missing[p]: L.append(f'  - missing expected: {", ".join(missing[p])}')
    L.append('')
    L.append('## 6. Deliverables')
    L.append('')
    L.append('- `PHASE2_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, `README.md`; six member dirs (`lead`, `c7-v-w1..w5`) with README/submission/scripts/outputs.')
    L.append('')
    (ROOT/'POD_REPORT.md').write_text('\n'.join(L)+'\n')
    print('wrote ROSTER.json POD_REPORT.json POD_REPORT.md')
    print('n',summary.get('n_candidates'),'classes',summary.get('by_verdict_class'))
    print('missing',missing)
if __name__=='__main__': main()
