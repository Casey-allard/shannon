import glob, hashlib, json, os, shutil, sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import d6_core as C
root=os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
base=os.path.join(root,'runs','round2','pod3_d6_support','common','base','witness_d6_M1120.json')
pts,obj=C.load_witness_points(base)
ok1,info1=C.direct_check(pts.tolist()); ok2,info2=C.bitmask_check(pts.tolist())
sha=hashlib.sha256(open(base,'rb').read()).hexdigest()
dst=os.path.join(HERE,'best_valid_d6_M1120.json')
shutil.copyfile(base,dst)
runs=[]
for fp in sorted(glob.glob(os.path.join(HERE,'*_seed*_K*.json'))):
    try: runs.append({'file':os.path.basename(fp),'result':json.load(open(fp))})
    except Exception: pass
out={
 'agent':'lq-p3-w14','pod':'pod3_d6_support','best_valid_M':1120,
 'best_witness':{'source_path':base,'local_copy':'best_valid_d6_M1120.json','sha256':sha,'claimed_M':1120,'d':6,
                 'direct_check':{'ok':ok1,'info':str(info1)},'bitmask_check':{'ok':ok2,'info':str(info2)}},
 'runs':runs,
 'summary':{'max_independent_M_found':1120,'improvement_over_M1120':0,'target_to_beat_baseline_M':1198,
            'searched':'fixed-K tabu 1-1 swaps K=1121 (seeds 0,1), variable-size SA seeds 0 (add free/remove conflicting/1-1 swap/random)',
            'note':'No independent set >1120 found in bounded runs; negative local-search evidence only, not an optimality proof.'}}
json.dump(out,open(os.path.join(HERE,'search_results.json'),'w'),indent=2); open(os.path.join(HERE,'search_results.json'),'a').write('\n')
print(json.dumps({'best_M':1120,'direct_ok':ok1,'bitmask_ok':ok2,'base_sha':sha,'num_run_files':len(runs)}))
