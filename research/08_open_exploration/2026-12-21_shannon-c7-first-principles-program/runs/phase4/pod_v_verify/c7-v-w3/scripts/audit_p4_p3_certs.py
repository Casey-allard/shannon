#!/usr/bin/env python3
"""Independently verify w3 phase-4 persisted exact D4 certificates for P3 candidates
(coordinate-W and block-ansatz A=B maps) and compare with w2 phase-4 claims."""
import sys,os,json
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
W3=os.path.join(ROOT,'runs','phase4','pod_t_tensor','agents','c7-t-w3')
W2=os.path.join(ROOT,'runs','phase4','pod_t_tensor','agents','c7-t-w2')
P2P3=os.path.join(ROOT,'runs','phase2','pod_t_tensor','agents','c7-t-w4','outputs','escape_search_p3.json')
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import phase1_audit as PA

def build_T(i):
    rec=json.load(open(P2P3))['rank_drop_records'][i]
    T={(v,v,v):F(1) for v in range(7)}
    for t in rec['O']: T[tuple(t)]=F(1)
    return T,rec

def check(T,A,B,C):
    res=PA.check_subrank_cert_Q(T,A,B,C,k=4)
    return res

def main():
    d=json.load(open(os.path.join(W3,'outputs','p4_screen_all.json')))['candidates']
    out={'w3_p4_exact_candidates':{},'w2_counterclaims':{}}
    for name,r in d.items():
        if not r.get('exact_Q_ge_4'): continue
        if not name.startswith('P3rec'): continue
        import re; i=int(re.match(r'P3rec(\d+)',name).group(1)); T,rec=build_T(i)
        recout={'support_size':len(T),'method':r.get('method')}
        if r.get('method')=='coordinate':
            W=r['coord_W'] or r.get('W')
            recout['W']=W
            if W is None:
                recout['bad']='no W recorded'; out['w3_p4_exact_candidates'][name]=recout; continue
            P=[[F(1) if a==W[j] else F(0) for a in range(7)] for j in range(4)]
            res=check(T,P,P,P); recout['exact_D4']=res['ok']
            Wset=set(W); bad=[t for t in T if t in T and len(set(t))>1 and all(x in Wset for x in t)]
            recout['nonzero_offdiag_in_W3']=bad
        elif r.get('method')=='block_ansatz_A_eq_B':
            maps=r.get('maps_rational')
            if maps is None:
                recout['bad']='maps_rational missing'; out['w3_p4_exact_candidates'][name]=recout; continue
            A=[[F(x) for x in row] for row in maps[0]]; B=[[F(x) for x in row] for row in maps[1]]; C=[[F(x) for x in row] for row in maps[2]]
            res=check(T,A,B,C)
            recout['exact_D4']=res['ok']; recout['maps_keys']=list(r.keys())
            recout['A_is_0_1_block_indicator']=all(x in (0,1) for row in A for x in row)
            recout['A_eq_B']=(A==B)
            # A rows should be indicator rows (each row picks a subset); summarize blocks
            recout['A_rows']=[[int(x) for x in row] for row in A]
            recout['C_rows']=[[str(x) for x in row] for row in C]
        else:
            recout['bad']='unknown method'
        out['w3_p4_exact_candidates'][name]=recout
        print(name,recout.get('method'),'exact',recout.get('exact_D4'),'W',recout.get('W'),'AeqB',recout.get('A_eq_B'))
    # w2 check
    w2=json.load(open(os.path.join(W2,'outputs','coord_screen_phase4.json')))
    out['w2_coord_count']=w2['coordinate_certified_count']
    for c in w2['candidates']:
        if c['type']=='P3' and c['index'] in (0,1,2,3,6):
            certs=c.get('coordinate_certificates',[])
            out['w2_coord_self']=out['w2_coord_self'] if 'w2_coord_self' in out else {}
            out['w2_coord_self'][c['index']]=[x['W'] for x in certs]
    out['w2_block_scan_file']=json.load(open(os.path.join(W2,'outputs','block_ansatz_phase4_partial.json')))
    with open(os.path.join(OUT,'audit_p4_p3_certs.json'),'w') as fh: json.dump(out,fh,indent=1,default=str)
    print('WROTE')
if __name__=='__main__': main()
