#!/usr/bin/env python3
"""Standalone receipt checks for the C24A d=700 record and Side A tables."""
import hashlib,json
from pathlib import Path
H=Path(__file__).resolve().parent
base=json.loads((H/'c23_baseline_replay_out.json').read_text()); new=json.loads((H/'c24a_final_replay_out.json').read_text())
candp=H/'bridge_out/joint_physical_c24a_dinic.json'; cand=json.loads(candp.read_text()); summ=json.loads((H/'c24a_summary.json').read_text())
assert base['root']=='3.258840754746108517194270523056'
assert new['root']=='3.258840754748926697751510405924'
assert new['M']==cand['M'] and cand['root']==new['root']
assert new['sidePairs']==262476390 and cand['tested_side_pairs']==262476390
assert hashlib.sha256(candp.read_bytes()).hexdigest()==summ['final_candidate']['packet_sha256']
for label,res in [('base',base),('new',new)]:
    p=int(res['root'].replace('.','')); M=int(res['M']); d=len(res['root'].split('.')[1])
    assert p**700 < M*10**(700*d) < (p+1)**700
assert int(new['M'])>int(base['M'])
# star results present
st=json.loads((H/'star_results.json').read_text()); assert st['star_strategy_lower_bounds']['C7^2']==6 and st['star_strategy_lower_bounds']['C5^2']==3
print('ALL PASS: baseline/new roots + exact 700th-root brackets + candidate hash + star table')
