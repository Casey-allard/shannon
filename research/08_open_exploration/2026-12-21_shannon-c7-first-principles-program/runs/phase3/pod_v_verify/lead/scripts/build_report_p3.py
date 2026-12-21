#!/usr/bin/env python3
import json, datetime, hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]; PHASE3=ROOT.parent; CAMPAIGN=PHASE3.parents[1]
def load(p):
    with open(p) as f: return json.load(f)
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for c in iter(lambda:f.read(1<<20),b''): h.update(c)
    return h.hexdigest()
def main():
    L=load(ROOT/'CLAIM_LEDGER.json'); now=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    roles={'c7-v-w1':'exact Q_H verifier (theta Q(y), alpha Q^2 bounds, 21-set/lift, upper 23, invalid exact24 detection)',
      'c7-v-w2':'independent Pod L phase3 audit (alpha(Q^2) bounds, codes, theta/theta\'/Delsarte, root docs)',
      'c7-v-w3':'independent upper-bound/theta-tightness audit (fibre bound, maximal cliques, ILP upper23, exact theta)',
      'c7-v-w4':'independent code-lift/quotient-reduction/alpha(Q^2) audit and Pod L root review',
      'c7-v-w5':'independent computational/prior-art audit (alpha(Q^2) upper23, 21-set verification, Q_H prior art)'}
    workers={}
    for w,role in roles.items():
        wd=ROOT/w; sub=wd/'submission.json'; n=0
        if sub.exists():
            try:
                d=load(sub)
                for k in ('audited_candidates','candidates','entries','claims'):
                    if isinstance(d.get(k),list): n=len(d[k]); break
            except Exception: pass
        workers[w]={'role':role,'dir':f'runs/phase3/pod_v_verify/{w}','has_README':(wd/'README.md').exists(),
          'has_submission_json':sub.exists(),'has_submission_md':(wd/'submission.md').exists(),
          'has_scripts':(wd/'scripts').is_dir(),'has_outputs':(wd/'outputs').is_dir(),'reported_items':n}
    roster={'pod':'pod_v_verify','phase':'phase3','role':'independent adversarial verification and synthesis',
      'timeline_tree':'tree-6be26c8968d658d3','shared_task':'task-65','tasks':['solve-p3-v'],
      'campaign':'2026-12-21_shannon-c7-first-principles-program','generated_utc':now,'headcount':6,'lead_count':1,
      'names':['c7-pod-v']+list(roles),'direct_children':list(roles),'no_further_spawning':True,'members':workers,
      'lead_dir':'runs/phase3/pod_v_verify/lead','deliverables':['PHASE3_VERIFICATION.md','CLAIM_LEDGER.md','CLAIM_LEDGER.json','ROSTER.json','POD_REPORT.md','POD_REPORT.json'],
      'write_scope':'runs/phase3/pod_v_verify','environment':{'python':'/opt/homebrew/opt/python@3.15/bin/python3 -B -W error','env':'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1','no_git':True,'no_installs':True,'no_pycache':True}}
    (ROOT/'ROSTER.json').write_text(json.dumps(roster,indent=2)+'\n')
    pods=['pod_l_lower','pod_s_spectral','pod_t_tensor','pod_e_entropy','pod_a_algebraic']
    root_files={p:(sorted(f.name for f in (PHASE3/p).iterdir() if f.is_file()) if (PHASE3/p).exists() else []) for p in pods}
    summary=L.get('summary',{})
    report={'campaign':'2026-12-21_shannon-c7-first-principles-program','phase':'phase3','pod':'pod_v_verify',
      'role':'independent adversarial verification and synthesis','timeline_tree':'tree-6be26c8968d658d3','shared_task':'task-65',
      'generated_utc':now,'status':'Phase 3 Q_H audit complete: NO complete proof; alpha(Q_H^2) in {21,22,23} open; theta-tightness open; corridor unchanged',
      'answer_complete_proof_exists':False,
      'certified_corridor':{'lower':'3.2588407547461085 (prior-audited; Lean floor 3.258840066218353)','upper':'vartheta(C7)=3.3176672073940954','unchanged':True},
      'headcount':6,'solution_claims_accepted':0,'ledger_summary':summary,
      'consensus_qh':{'alpha_Q':'4 exact (735 max 4-sets, omega=8)','theta_Q':'theta(C7)^3/7=-35+98y-42y^2=5.216754752740535 exact in Q(y) all 8 Q_H',
        'theta_Q2':'theta(Q)^2=27.214530150240957; theta\'=Delsarte LP=theta; no below-theta screen',
        'alpha_Q2_rigorous_interval':'21 <= alpha(Q_H^2) <= 23 (exact open in {21,22,23}; NOT 27)',
        'lower21':'verified w1 C++ ILS set (origin + 20 allowed indices) [0,1430,99,69,397,811,1102,1807,2073,1040,774,1139,2172,712,1844,1745,1417,1516,2135,476,384], 210 pairs 0 conflicts; lift 1029 words C7^6 zero conflicts rate 3.1773805236628263; Q^3 84-set rate 4.379519; all-n Theta(Q)>=sqrt21=4.582575694956',
        'upper24':'valid Pod L w3 clique-translates fibre bound: max clique8, 49 translates cover each vertex 8 times => 8|S|<=49*4 => |S|<=24.5 => <=24; superseded',
        'upper23':'w5/w1/w2/w3 independent: all 1379 maximal cliques (49 size8 + 1330 size7 via Bron-Kerbosch); row counts m_x=|S_x| in {0..4} integer satisfy sum_{x in C} m_x<=4 for every maximal clique; ILP optimum 23 (LP 24.5; size8-only gives 24; sum>=24 infeasible) => |S|<=23',
        'Gprime':'Q^2[Nbar(0)] 1672 vertices 444588 edges, Stab order72, 45 orbits, omega(G\')=64, fractional clique cover >=26.125, inertia bound557 weak, theta(G\') unknown, alpha(G\') in [20,22]',
        'exact_alpha_open':True,'exact_solvers_incomplete':['w1 full-conflict ILP did_not_complete ~180s','w5 2401-var MILP timeout','w4 BnB timeout best G\'=19','lead structural MILP LP bound24 only MILP unfinished','Delsarte parity M=27 timed out 240s, M=26 feasible necessary only'],
        'theta_tightness':'OPEN; no all-n lower family approaching theta(Q), no multiplicative upper bound below theta(Q)',
        'implication':'ONE-WAY ONLY: Theta(Q)=theta(Q) => Theta(C7)=theta(C7) (Theta(C7)^3>=7Theta(Q)); contrapositive Theta(C7)<theta => Theta(Q)<=Theta(C7)^3/7<theta(Q). Converse NOT proved; earlier iff wording corrected.'},
      'corrections':[
        'Pod L lead exact_alpha_q2_milp claimed exact alpha(Q^2)=24: INVALID/RETRACTED 14:22:47. Model had only 98 row/column fibre clique inequalities over 49 size8 cliques, no 444588 Q^2 conflict-edge constraints; returned 24-set has 76 exact conflicts (e.g. (0,3,1,0) vs (3,0,5,5),(3,5,3,3),(3,6,2,4)); obj23/total24 vs dual -22 inconsistent; only relaxation upper bound 24; no 24-code; do not cite.',
        'Earlier iff/equivalence wording in Pod L PHASE3_RESULTS draft and w3 submission corrected to one-way implication; converse Theta(C7)=theta => Theta(Q)=theta(Q) not proved.',
        'w1 qh_cliques_aut.txt weight slip (49 cliques weight1/8 coverage8, not 1/48); bound unchanged; later corrected.',
        'Lead Delsarte parity M=26 C-vector reported min_fourier -25.83 sign/index verification bug; w2 rebuild true min +0.085805>=0, sum325 => valid necessary condition only; M=27 timed out 240s no infeasibility; do not cite as bound.',
        'Finite alpha(Q^2)<=23/24 does NOT imply any all-n Theta(Q) bound (alpha supermultiplicative not submultiplicative); sqrt23/sqrt24 are NOT valid Theta(Q) upper bounds. w2 phase2 verify_q2_20.json independent_Q2:false variable-shadow bug while witness valid.',
        'Root docs: Pod L PHASE3_RESULTS/BLOCKER/LEDGER/POD_REPORT/ROSTER present; root README absent at w2 snapshot; w1/w5 old bounds historical only (superseded by [21,23]). w3/w4 submission files not present at lead final snapshot though their scripts/outputs and audit messages were received and incorporated.'],
      'pod_root_files':root_files,'worker_summaries':workers,
      'deliverables':{'PHASE3_VERIFICATION.md':sha(ROOT/'PHASE3_VERIFICATION.md') if (ROOT/'PHASE3_VERIFICATION.md').exists() else None,
        'CLAIM_LEDGER.md':sha(ROOT/'CLAIM_LEDGER.md'),'CLAIM_LEDGER.json':sha(ROOT/'CLAIM_LEDGER.json'),'ROSTER.json':sha(ROOT/'ROSTER.json')}}
    (ROOT/'POD_REPORT.json').write_text(json.dumps(report,indent=2)+'\n')
    md=[]; md.append('# POD_REPORT — Pod V: Phase-3 focused Q_H audit and synthesis'); md.append('')
    md.append(f'- Campaign: `2026-12-21_shannon-c7-first-principles-program`; **phase 3**; pod `pod_v_verify`; lead `c7-pod-v`; same 6-member roster; tree-6be26c8968d658d3; **shared task-65**.')
    md.append(f'- Generated (UTC): {now}. Companions: `POD_REPORT.json`, `PHASE3_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`.')
    md.append(''); md.append('## 0. Answer: does any complete proof appear?'); md.append('')
    md.append('**NO.** Pod V independently audited Pod L Phase-3 Q_H claims (plus worker outputs). No complete proof of `Theta(C7)<theta`, `Theta(Q_H)=theta(Q_H)`, or any strict multiplicative upper bound below `theta(Q_H)` exists in the audited material. **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`. '
              f'Phase-3 ledger: **{summary.get("n_candidates")} entries, 0 solution claims**; classes: '+', '.join(f'`{k}`={v}' for k,v in sorted(summary.get('by_verdict_class',{}).items()))+'.')
    md.append(''); md.append('## 1. Q_H consensus after Phase 3'); md.append('')
    c=report['consensus_qh']
    for k in ['alpha_Q','theta_Q','theta_Q2','alpha_Q2_rigorous_interval','lower21','upper24','upper23','Gprime','theta_tightness','implication']:
        md.append(f'- **{k}:** {c[k]}')
    md.append(''); md.append('## 2. Adversarial corrections'); md.append('')
    for x in report['corrections']: md.append(f'- {x}')
    md.append(''); md.append('## 3. Worker deliverables'); md.append('')
    for w,v in workers.items(): md.append(f"- `{w}`: README={v['has_README']}, submission.json={v['has_submission_json']}, submission.md={v['has_submission_md']}, scripts={v['has_scripts']}, outputs={v['has_outputs']}, reported_items={v['reported_items']}")
    md.append(''); md.append('## 4. Pod root files present (Phase 3)'); md.append('')
    for p,f in root_files.items(): md.append(f'- `{p}`: '+', '.join('`'+x+'`' for x in f))
    md.append(''); (ROOT/'POD_REPORT.md').write_text('\n'.join(md)+'\n')
    print('wrote ROSTER.json POD_REPORT.json POD_REPORT.md', summary.get('n_candidates'), summary.get('by_verdict_class'))
if __name__=='__main__': main()
