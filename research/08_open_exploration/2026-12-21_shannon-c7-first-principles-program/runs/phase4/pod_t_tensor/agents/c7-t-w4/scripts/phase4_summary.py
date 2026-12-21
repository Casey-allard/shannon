"""Consolidate Phase-4 w4 numbers and record the rank-count erratum (10+2 vs 12)."""
import sys; sys.dont_write_bytecode=True
import os,json,collections,statistics
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
OUT=os.path.join(HERE,'..','outputs')
P2=os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','outputs')
# reconstruct exact counts from Phase2 raw outputs
p3=json.load(open(os.path.join(P2,'escape_search_p3.json')))
recs=p3['rank_drop_records']
drop=[x for x in recs if min(x['ranks_tuple'])<7]
cnt=collections.Counter(tuple(x['ranks_tuple']) for x in drop)
summary={
 "rank_count_erratum": {
   "text_in_phase2_README_and_PodV": "Phase-2 README line said '12 supports drop ... (type (7,6,7)), 2 support type (7,7,6)' which reads as 12+2=14 or contradicts total12; PodV recorded 10+2 vs 12.",
   "corrected_statement": "Of the 60 P3 maximal random-greedy escape supports (all-ones): exactly 12 supports drop one flattening rank from 7 to 6: 10 supports of type (7,6,7) and 2 supports of type (7,7,6). The remaining 48 are (7,7,7). Four sampled (7,7,7) supports had neither coordinate nor block certificate.",
   "counts_verified_from_phase2_escape_search_p3_json": {str(k):v for k,v in cnt.items()},
   "total_drop": len(drop)
 },
 "hard_screen": {},
 "coord_blocking": {},
}
h=json.load(open(os.path.join(OUT,'hard_screen.json')))
rms=[r['d4_rms'] for r in h['rows']]
summary['hard_screen']={"num_candidates":h['num_candidates'],"num_flagged_gt_1e-11":h['num_flagged'],
 "min_rms":min(rms),"median_rms":statistics.median(rms),"max_rms":max(rms),
 "top5":[{"name":r['name'],"rms":r['d4_rms']} for r in sorted(h['rows'],key=lambda x:-x['d4_rms'])[:5]]}
cb=json.load(open(os.path.join(OUT,'coord_blocking_exact.json')))
for which in ('p3','77'):
    rows=cb[which]['rows']
    nonblock=[x['idx'] for x in rows if not x.get('block_cert_Q_ok')]
    summary['coord_blocking'][which]={"num":len(rows),"rank_hist":cb[which]['rank_hist'],
        "num_block_cert_allones":cb[which]['num_block_cert'],
        "indices_without_block_cert_allones":nonblock,
        "coordinate_blocking_by_construction":True,
        "escape_free_by_construction":True}
# store the special P3 blocking support without block cert
idx=summary['coord_blocking']['p3']['indices_without_block_cert_allones']
if idx:
    i=idx[0]
    d=json.load(open(os.path.join(OUT,'coord_blocking_p3.json')))
    summary['special_hard_candidate']={"name":"coordblock_p3_%d_ones"%i,
       "O":d['supports'][i]['O'],"exact_ranks":cb['p3']['rows'][i]['ranks_tuple'],
       "coordinate_cert":cb['p3']['rows'][i]['coordinate_cert'],
       "block_cert_Q_ok":cb['p3']['rows'][i]['block_cert_Q_ok'],
       "d4_rms_numeric":next(r['d4_rms'] for r in h['rows'] if r['name']=="coordblock_p3_%d_ones"%i)}
with open(os.path.join(OUT,'phase4_summary.json'),'w') as fh: json.dump(summary,fh,indent=1)
print(json.dumps(summary,indent=1)[:3000])
