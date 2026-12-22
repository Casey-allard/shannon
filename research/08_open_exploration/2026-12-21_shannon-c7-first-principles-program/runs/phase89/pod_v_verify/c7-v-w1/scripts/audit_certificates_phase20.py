#!/usr/bin/env python3
"""Phase-20 audit: Bellman potentials, mixture R_full correction, SOS/Handelman certificates."""
import json,math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
mix=json.load(open(ROOT/'outputs/mixture_rfull_audit.json'))
e1=json.load(open(RUNS/'phase20/pod_e_entropy/members/c7-e-w1/outputs/bellman_lp.json'))
e4=json.load(open(RUNS/'phase20/pod_e_entropy/members/c7-e-w4/outputs/bellman_roots.json'))
e2=json.load(open(RUNS/'phase20/pod_e_entropy/members/c7-e-w2/outputs/01_potential_mixture.json'))
s1=json.load(open(RUNS/'phase20/pod_s_spectral/w1_sos_handelman/outputs/02_handelman_status.json'))
w5=json.load(open(RUNS/'phase20/pod_s_spectral/w5_phase20_audit/outputs/verify_phase20_audit.json'))
# own harmonic root formula checks at cH
cH=0.027083737029551063
n6={r['name']:r for r in e1['n6']}
hxh=n6['HxH n6']; mixe=n6['nonproduct mix 0.8HxH+0.2H2xH2']
checks={'H_root_at_cH':math.exp(-(hxh['R_full'])+6*cH),'HxH_root_at_cH':math.exp(-hxh['R_full']+6*cH),'mixture_root_B_at_cH':math.exp(-mix['R_full_correct']+6*cH),'mixture_root_A_at_cH_using_Ew1_Rrep':math.exp(-mixe['R_rep']+6*cH)}
out={'script':'scripts/audit_certificates_phase20.py','phase':20,
 'mixture_Rfull_correction':mix,
 'mixture_current_Ew1':{'EZ':mixe['EZ'],'R_rep':mixe['R_rep'],'C_full':mixe['C_full'],'R_full':mixe['R_full'],'Lambda':mixe['Lambda'],'target':mixe['target'],'leaves':mixe['leaves'],'c_cap_exact':mixe['c_cap_exact'],'root_A_cH':mixe['root_A_cH'],'root_B_cH':mixe['root_B_cH']},
 'own_root_formula_checks_at_cH':checks,
 'bellman_potentials':{
   'theory':'Finite DAG: W_A(pi)=E[remaining C product|pi], W_B(pi)=E[remaining path probability|pi] harmonic; V_rho=W/rho^{remaining} gives T V=rho3 V exactly, terminal1, root=e^{-R+cn}. Root<=1 iff R>=cn. Normalized super-solution terminal>=1/root<=1 equivalent to target; no universal independent-p shortcut.',
   'V1':'False at positive-prob prefixes (p1 family max ratio1.640224); H/HxH saturate at cH; carried.',
   'Ew1_LP_current':'Current bellman_lp.py after lead correction: LP constraints now give min_root=harmonic_root=e^{-R+cn} and root_slack ~0 (p1 .8370125904, p1^2 .7005900764, p2 B .8132252061/A .8192297677, H u1 .9999999999999976, p1^3 .5864027146, p1xp2 B .6806797363/A .6857056300, uniform .1313950268, S62 .8591732202, S65 .8434432368, p* .8633163594). LP root<=1 at cH for all tested points; H/HxH ~1 saturation. Earlier snapshot had reversed constraint sign and spurious min_root0 with negative slack; that artifact was fixed before final; do not cite old zero roots. Current root fields consistent with harmonic formula and no invalid certificate claimed.',
   'Ew4_current':'E w4 bellman_roots.json corrected: min_Rfull_n_known is H n3 u1 R_full .0812512111/c_cap_Rfull .027083737; mixture_search/min_cap best lambda0 HxH .162502423/.02708373717; roots_gt1_cH only HxH 1.0000000178 floating tolerance (H root .9999999999999976 in Ew1); no ccap .01915 in current file. H remains tight at cH .027083737.',
   'Ew2_stale':'E w2 01_potential_mixture.json still shows mix_0.8_H_H2 equal HxH .34556431/.16250242 (wrong; actual mixture C_full .199885639/R_full .403201620 from own audit and corrected Ew1 record) and c_cap_old .0191498317; cap_search best HxH .027083737. This Ew2 file is stale/internally inconsistent; do not cite mix point or old ccap.',
   'Ew1_updated_n6_roots':{'HxH':{'Rfull':hxh['R_full'],'root_A_cH':hxh['root_A_cH'],'root_B_cH':hxh['root_B_cH'],'c_cap_exact':hxh['c_cap_exact']},'mixture':{'Rfull':mixe['R_full'],'root_A_cH':mixe['root_A_cH'],'root_B_cH':mixe['root_B_cH'],'c_cap_exact':mixe['c_cap_exact']}},
   'verdict':'At corrected cH all tested roots <=1 (H/HxH saturate1); mixture root .786<1; no universal strict potential/Vrho found; root<=1 finite-DAG equivalence, no proof across all global minimizers; no counterexample to R_full after correction; c_cap=.01914983 retracted.'},
 'sos_handelman':{
   'w1_handlung':s1,
   'w1_verdict':'NO actual SOS/Handelman certificate and no dual gap produced; symmetry-reduced degree3 Handelman LP has 586 nonnegative orbit variables but equalities not assembled, LP not run; no PSD matrices/objective/gap; numeric Q>=0 sampled only; no proof.',
   'w5_audit':{'pass':w5.get('pass'),'discrepancies':w5.get('discrepancies'),'formula':w5.get('checks',{}).get('normalized_Q_C0star',{}).get('formula')},
   'Q_status':'Q_C0=1-lnC0-C_full/C0-target<=R_full valid; C0*=.40488175 min sampled L +.0022247389 at H; no negative Q at tested C0*; Q at C1 negative at H is 1-C/R1 failure only, not R_full counterexample. No SOS/PSD/Handelman/dual/exact rational certificate; no proof/counterexample.'},
 'verdict':'No complete proof. Mixture R_full corrected .403201620 (per n .067200270 > cH); old .11489899/c_cap.0191498317 invalid and retracted; R_rep mixture .181015 (R_rep .502365) from Ew1 not own-recomputed. Bellman finite-DAG harmonic potential equivalence only; V=1 false at p1 prefixes; current Ew1 LP roots equal harmonic roots and <=1 at cH; no universal potential certificate. No SOS/Handelman certificate produced (w1 not run, w2 not solved); sampled Q positive only. No R_full/R_J/R2 negative counterexample.'}
(ROOT/'outputs'/'certificates_phase20_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print('mix correction',mix['C_full_correct_W2'],mix['R_full_correct'],mix['R_full_per_n']); print('roots own',checks); print('LP raw min',e1['n123'][0]['LP_A']['min_root'],'slack',e1['n123'][0]['LP_A']['root_slack'],'harmonic',e1['n123'][0]['LP_A']['harmonic_root']); print('Handelman',s1['handelman_formulation']['solver_status']); print('w5 pass',w5.get('pass'))
