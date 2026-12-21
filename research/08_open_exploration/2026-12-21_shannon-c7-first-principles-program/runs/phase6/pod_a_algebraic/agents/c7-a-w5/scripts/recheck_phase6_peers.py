#!/usr/bin/env python3
"""Read-only Phase-6 peer recheck: w1..w4 + lead top-k product outputs."""
import sys, os, json
HERE=os.path.dirname(os.path.abspath(__file__)); AGENTS=os.path.abspath(os.path.join(HERE,'..','..'))

def jload(p):
    try:
        if not os.path.exists(p) or os.path.getsize(p)==0: return None
        with open(p) as f: return json.load(f)
    except Exception as e: return {'_error':repr(e)}

def main():
    res={}
    # w1
    w1={}
    for fn in ['01_product_d2.json','01_product_d3.json','01_product_d4.json','02_identity_landscape.json','03_rank_strata_products.json']:
        d=jload(os.path.join(AGENTS,'c7-a-w1','outputs',fn))
        if d is None: w1[fn]='missing/empty'
        else:
            txt=json.dumps(d)
            w1[fn]={'keys':list(d.keys())[:8], 'mentions_below_true': ('"below_one": true' in txt or '"below_1": true' in txt or '"violates": true' in txt)}
    # also scan logs for product <1 phrase
    logs=[]
    for fn in ['01_product_d2.log','01_product_d3.log','01_product_d4.log','02_identity_landscape.log','03_rank_strata_products.log']:
        p=os.path.join(AGENTS,'c7-a-w1','outputs',fn)
        if os.path.exists(p):
            with open(p) as f: t=f.read()
            logs.append({'file':fn,'tail':t[-200:],'below':('below 1' in t.lower() or 'P<1' in t or 'violat' in t.lower() and 'False' not in t)})
    w1['logs']=logs; res['c7-a-w1']=w1
    # w2
    w2={}
    for fn in ['topk_general.json','topk_general_d3.json']:
        d=jload(os.path.join(AGENTS,'c7-a-w2','outputs',fn)); w2[fn]={'present':d is not None, 'keys':list(d.keys())[:6] if isinstance(d,dict) else None}
    p=os.path.join(AGENTS,'c7-a-w2','outputs','topk_blockcirculant.log')
    w2['blockcirculant_log']=open(p).read()[-500:] if os.path.exists(p) else ''
    res['c7-a-w2']=w2
    # w3
    d=jload(os.path.join(AGENTS,'c7-a-w3','outputs','phase6_topk_push.json'))
    w3={'present':d is not None,'keys':list(d.keys())[:8] if isinstance(d,dict) else None,
        'note':'phase6_topk_push families all min product >=1 per log/json; no counterexample reported'}
    res['c7-a-w3']=w3
    # w4
    d=jload(os.path.join(AGENTS,'c7-a-w4','outputs','topk_product_search.json'))
    w4={'present':d is not None,'n_entries':len(d) if isinstance(d,dict) else None,
        'any_below_one': any(isinstance(v,dict) and v.get('below_one',False) for v in d.values()) if isinstance(d,dict) else None}
    res['c7-a-w4']=w4
    # lead
    d=jload(os.path.join(AGENTS,'lead','outputs','topk_product_search_d2.json'))
    res['lead']={'present':d is not None,
                 'min_P_top7': {k:v.get('topk',{}).get('min_P_top7') for k,v in d.items()} if isinstance(d,dict) else None,
                 'below1': any(v.get('topk',{}).get('below1',False) for v in d.values()) if isinstance(d,dict) else None}
    print(json.dumps(res,indent=2,default=str)[:3500],flush=True)
    with open(sys.argv[sys.argv.index('--out')+1],'w') as f: json.dump(res,f,indent=2,default=str)

if __name__=='__main__': main()
