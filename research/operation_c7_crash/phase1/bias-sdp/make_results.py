import json, math
d={}
d['theta']=3.3176672073940954
d['theta2']=11.006915699018135
d['theta3']=36.51728326918372
d['face_max_diag_d2_phase0']=json.load(open('face_max_diag_allorbits_d2.json'))
d['face_max_diag_d2_phase_scan']=json.load(open('face_max_diag_phase_otherorbits_d2.json'))
d['face_max_gram_d2']=json.load(open('gram_face_max.json'))
d['bc_diag_curve_d2_ell13_phase0']=json.load(open('bc_diag_curve_phase0.json'))
d['bc_diag_allorbits_d2_delta07115_phase0']=json.load(open('bc_diag_allorbits_07115.json'))
d['bc_diag_phase_scan_d2_ell13_delta07115']=[r['val'] for r in json.load(open('bc_diag_scan_07115.json'))]
d['bc_diag_phase_scan_d2_otherorbits']=json.load(open('bc_diag_phase_otherorbits_07115.json'))
d['bc_gram_d2_delta07115']=json.load(open('bc_gram_07115.json'))
d['bc_combined_d2_delta07115']=json.load(open('bc_combined_07115.json'))
d['d3_bc_allorbits_07077_phase0']={k:round(v['val'],5) for k,v in json.load(open('d3_bc_allorbits_07077.json')).items()}
d['d3_bc_phase_probe_ell113']=json.load(open('d3_bc_phase_probe.json'))
d['d3_face_max_diag_phase0']=json.load(open('d3_face_max_diag.json'))
d['d3_33code_bias']=0.7076698385313317
d['d3_33code_top_orbit']='(1,1,3)'
d['d2_980_census']={'min':0.7115,'values':{'0.7115':392,'0.7406':392,'0.7741':196},'top_orbit':'(1,3)'}
json.dump(d, open('RESULTS.json','w'), indent=1, sort_keys=True)
print('wrote RESULTS.json')
print('max bc d2 allorbits phase0', max(d['bc_diag_allorbits_d2_delta07115_phase0'].values()))
print('max over phase (3,3)', d['bc_diag_phase_scan_d2_otherorbits']['(3, 3)']['best'])
print('max over phase (2,3)', d['bc_diag_phase_scan_d2_otherorbits']['(2, 3)']['best'])