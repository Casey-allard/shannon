import json, os
HERE=os.path.dirname(os.path.abspath(__file__)); POD=os.path.abspath(os.path.join(HERE,'..','..','..'))
res={}
for s in ['.56','.58','.6']:
    base=os.path.join(POD,'agents','c7-a-w4','outputs','phase11_summary.json')
    if os.path.exists(base):
        d=json.load(open(base))
        for r in d.get('rows',[]):
            if abs(r['s']-float(s))<1e-9:
                res[s]={'candidate':r['m_candidate'],'DNN_lower':r.get('DNN_lower'),'K1_lower':r.get('K1_lower'),'gap_candidate_minus_K1':r.get('gap_candidate_minus_K1'),'gap_candidate_minus_DNN':r.get('gap_candidate_minus_DNN')}
out={'rows':res,'note':'from w4 phase11_summary (read-only); K1 .60 exact rational, .56/.58 numeric SDP; global optimality open'}
with open(os.path.join(HERE,'..','outputs','phase11_gap_summary.json'),'w') as f: json.dump(out,f,indent=2)
print(json.dumps(out,indent=2))
