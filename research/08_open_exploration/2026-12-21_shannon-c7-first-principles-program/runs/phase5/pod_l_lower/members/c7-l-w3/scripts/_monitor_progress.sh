#!/bin/bash
cd "$(dirname "$0")/.."
while true; do
  /opt/homebrew/opt/python@3.15/bin/python3 -B - <<'PY'
import re,json,time
from collections import Counter
log='outputs/enumerate_m22_log.txt'; out='outputs/m22_enumerate_progress.json'
lines=[l for l in open(log) if l.startswith('orbit ')]
recs=[]
for l in lines:
    m=re.search(r'^orbit (\d+) m \[(.*?)\] lift (\w+) nodes (\d+) orbit_size (\d+)',l)
    if not m: continue
    arr=[int(x) for x in m.group(2).split(',')]
    recs.append({'orbit_index':int(m.group(1)),'rows_with_2':arr.count(2),'rows_with_1':arr.count(1),'support':sum(1 for x in arr if x>0),'lift':m.group(3),'nodes':int(m.group(4)),'orbit_size':int(m.group(5))})
d={'num_orbits_seen':len(recs),'records':recs,'any_limit_hit':any(r['nodes']>=200000 for r in recs),'log_time':time.time()}
json.dump(d,open(out,'w'),indent=2)
PY
  if ! pgrep -f "scripts/enumerate_m22.py" >/dev/null; then break; fi
  sleep 20
done
