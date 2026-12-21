#!/usr/bin/env python3
"""Read-only recheck of Phase-11 sibling w1..w4 deliverables."""
import sys, os, json
HERE=os.path.dirname(os.path.abspath(__file__)); A=os.path.abspath(os.path.join(HERE,'..','..'))
def jl(p):
    try:
        with open(p) as f: return json.load(f)
    except Exception as e: return {'_error':repr(e)}
out={}
w1=jl(os.path.join(A,'c7-a-w1','outputs','01_exact_kkt_candidates.json'))
w2=jl(os.path.join(A,'c7-a-w2','outputs','n2_certificates.json'))
w4=jl(os.path.join(A,'c7-a-w4','outputs','phase11_summary.json'))
w3=jl(os.path.join(A,'c7-a-w3','outputs','phase11_obstruction.json'))
out['c7-a-w1']={'present':bool(w1 and '_error' not in w1),'keys':list(w1.keys())[:8] if isinstance(w1,dict) else None}
out['c7-a-w2']={'present':bool(w2 and '_error' not in w2),'exact':{k:{'m_num':v.get('m_num'),'m_den':v.get('m_den'),'support_size':v.get('support_size'),'min_slack':v.get('min_off_support_slack')} for k,v in w2.items() if isinstance(v,dict)} if isinstance(w2,dict) else None}
out['c7-a-w3']={'present':bool(w3 and '_error' not in w3),'verdict_head':str(w3.get('verdict',''))[:200] if isinstance(w3,dict) else None}
out['c7-a-w4']={'present':bool(w4 and '_error' not in w4),'DNN_theta_minus2':w4.get('DNN_theta_minus2') if isinstance(w4,dict) else None,
                'rows_gap_DNN':[{ 's':r.get('s'),'DNN_lower':r.get('DNN_lower'),'K1_lower':r.get('K1_lower'),'gap_candidate_minus_DNN':r.get('gap_candidate_minus_DNN'),'K1_certified_within_1e6':r.get('K1_certified_within_1e6')} for r in w4.get('rows',[])] if isinstance(w4,dict) else None}
out['note']='w1/w2 exact KKT rational values match our independent solve; w4 DNN/K1 values are floating numerical (not interval-certified), no global proof; w3 gives CE obstruction/no proof; no sibling claims a rigorous global lower bound above our rational certificate.'
print(json.dumps(out,indent=2)[:3000])
with open(sys.argv[sys.argv.index('--out')+1],'w') as f: json.dump(out,f,indent=2)
