#!/usr/bin/env python3
"""Phase-13 audit m5 quotient screening from Pod S/L outputs."""
import json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]; S=RUNS/'phase13/pod_s_spectral'
d=json.load(open(S/'w2_m5_theta/outputs/01_theta_m5.json')); target=d['target_theta5_over7']; reps=d['reps']
rows=[]; tight=[]; nont=[]
for k,v in reps.items():
 t=v['theta']['value']; is_t=abs(t-target)<1e-5; rows.append({'rep':list(v['rep']),'degree':v['degree'],'theta':t,'diff_target':t-target,'tight_tol1e-5':is_t,'status':v['theta'].get('status')})
 (tight if is_t else nont).append(list(v['rep']))
orb=json.load(open(S/'lead/outputs/m5_line_orbits.json'))
ils=json.load(open(S/'w3_m5_alpha/outputs/02_ils_m5.json'))
ils_summary={k:{'h':v.get('h'),'degree':v.get('degree'),'alpha_lower':v.get('alpha_lower'),'independent_check':v.get('independent_check')} for k,v in ils.items()}
out={'script':'scripts/audit_m5_phase13.py','phase':13,'m5_lines':{'n_lines':orb['n_lines'],'bad':orb['bad'],'admissible':orb['admissible'],'n_orbits':orb['n_orbits'],'orbit_sizes':[o['size'] for o in orb['orbits']]},'theta_target_C7pow5_over7':target,'theta_rows':rows,'theta_tight_count':len(tight),'theta_tight_reps':tight,'theta_nontight_reps':nont,'theta_note':'theta values are Pod S w2 numeric HiGHS LP optima; not exact certificates; theta-tightness Theta(Q_H)=theta(Q_H) remains OPEN for all theta-tight reps; no proof.','ils_lower_summary':ils_summary,'verdict':'14 B4-orbits m5; 12 theta-tight within ~1e-5 (all HiGHS status Optimal numerically), 2 non-tight (00012 theta36.5173, 00113 theta54.9965). ILS gives only lower bounds (e.g. R00=28,R01=37,...) far below theta ~57; no exact alpha or alpha(Q_H^2)/theta-tightness proof; no corridor movement; alpha(C7^4)=108 never used.'}
(ROOT/'outputs'/'m5_phase13_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
