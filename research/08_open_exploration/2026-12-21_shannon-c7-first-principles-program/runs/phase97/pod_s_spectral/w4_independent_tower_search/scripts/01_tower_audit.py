#!/usr/bin/env python3
"""Phase97/w4: exact Phase96 nested record audit + alternative nested decompositions + multi-column bounds/coverage."""
import json,pathlib,time
ROOT=pathlib.Path(__file__).resolve().parent.parent
P96=ROOT.parents[2]/'phase96/pod_e_entropy';P97=ROOT
OUT=P97/'outputs'/'01_tower_audit.json';t0=time.time()
d=json.loads((P96/'PHASE96_RESULTS.json').read_text());nr=d['new_nested_records']
cur={int(k[1:]):float(v) for k,v in nr.items()};curstr={int(k[1:]):v for k,v in nr.items()}
w1=json.loads((P96/'members/c7-e-w1/outputs/05_nested_closure.json').read_text());cl={r['n']:r for r in w1['closure']};exact=w1.get('exact',{})
q=json.loads((P96/'members/c7-e-w1/outputs/02_nested_coord.json').read_text())['q']
R0={'n21':0.9468978101681191,'n12':0.5590882802896151};Rmin={'n21':0.9463024739082153692898300171208804309262,'n12':0.5555363850341815};delta={a:R0[a]-Rmin[a] for a in R0}
# audit current records against closure and formula using pmax per closure row; find best alternatives from closure rows
rows=[]
for n in sorted(cur):
    c=cur[n];best_c=cl[n]['R_new'];
    alts=[]
    for A,nA in [('n21',21),('n12',12)]:
        nb=n-nA
        if nb in cl:
            st=cl[nb];p=st['pmax'];pred=st['R_new']+R0[A]-delta[A]*p
            alts.append({'A':A,'Blen':nb,'B_R':st['R_new'],'B_pmax':p,'predicted_R':pred,'diff_vs_current':pred-c,'comp':st['comp']})
    # multi-column U ideal lower bound min_Bbest + R_Amin
    bounds=[]
    for A,nA in [('n21',21),('n12',12)]:
        nb=n-nA
        if nb in cl:bounds.append({'A':A,'Blen':nb,'ideal_lower':cl[nb]['R_new']+Rmin[A]})
    rows.append({'n':n,'current_exact':c,'closure_R':best_c,'audit_abs_diff_closure_current':abs(best_c-c),'alternatives':alts,'multi_column_ideal_lower_bounds':bounds,'min_alt_pred':min([a['predicted_R'] for a in alts]) if alts else None,'best_alt_below_current':min([a['predicted_R'] for a in alts])<c-1e-12 if alts else False})
# also check targets 45..72 alternative B' from all closure records including updated nested closure; exact values from closure for reference
out={'phase96_current_records':{str(k):v for k,v in curstr.items()},'coset_params':{'R0':R0,'Rmin':Rmin,'delta':delta,'q_n21_pmax_zero':max(q['n21']['0']),'q_n12_pmax_zero':max(q['n12']['0'])},'audit_rows':rows,'alternative_search':{'completed':'all single-column F2 nested alternatives from closure best states for A in{n21,n12} over closure lengths','new_lower_found':any(r['best_alt_below_current'] for r in rows),'count_targets':len(rows)},'multi_column_context':{'phase96_w1_pairwise_generalU_cases':6,'phase96_w1_pairwise_generalU_improved':0,'note':'Phase96 w1 07_pairwise_generalU tested exact pairwise/general U for n39,n42,n33,n45,n48,n51; all improvements false. Our independent full multi-column U search over large nested B not completed; ideal lower bounds leave small gaps (see rows) so cannot prove no multi-column improvement, but no lower found in tested class.'},'coverage_limit':'Alternative A other atomic factors n3,n6,n9,n15,n18 coset Rphi spectra not computed; swapped-orientation with non-n21/n12 A not evaluated; multi-column U for nested B records not completed.','no_lower_found':not any(r['best_alt_below_current'] for r in rows),'wall':time.time()-t0}
OUT.write_text(json.dumps(out,indent=2)+'\n');print('rows summary:');
for r in rows:print(r['n'],'cur',r['current_exact'],'closurediff',r['audit_abs_diff_closure_current'],'minAlt',r['min_alt_pred'],'below',r['best_alt_below_current'])
print('wrote',OUT,'wall',time.time()-t0)
