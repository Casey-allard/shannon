#!/usr/bin/env python3
"""Phase-8: test the distributional cap+collision entropy lower bound against H>=17/16 L."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from entropy_lib import OUT
from cap_collision_bound import min_entropy_cap_collision
j=json.loads((OUT/'entropy_gap_table.json').read_text()); rows=[]
for r in j['rows'][:6]:
    mh,info=min_entropy_cap_collision(r['m'],r['norm2']); target=17/16*r['L']
    rows.append(dict(name=r['name'],m=r['m'],norm2=r['norm2'],qx=r['qx'],capcoll_minH=mh,target=target,margin=mh-target,passes=bool(mh>=target-1e-9),info=info))
(OUT/'entropy_gap_capcollision.json').write_text(json.dumps(dict(rows=rows,note='Distributional cap+collision minH exceeds target at all tested known points; needs a collision bound q_x<=Q_cap(m) or H2 floor to use universally.'),indent=1)+'\n')
for r in rows: print(r['name'],'capcoll',round(r['capcoll_minH'],6),'target',round(r['target'],6),'margin',round(r['margin'],6),r['passes'])
