import json, os, subprocess, sys, time, math
from pathlib import Path
POD=Path('.').resolve(); CAND=POD/'candidates_lead'
env=dict(os.environ); env['CUDA_VISIBLE_DEVICES']=''; env['PYTHONDONTWRITEBYTECODE']='1'
res={}
for cd in sorted(p for p in CAND.iterdir() if p.is_dir()):
    ev=cd/'evaluate.py'
    if not ev.is_file(): continue
    t0=time.monotonic()
    p=subprocess.run([sys.executable,'-B','-W','error',str(ev)],cwd=str(cd),env=env,capture_output=True,text=True,timeout=60)
    dt=time.monotonic()-t0
    rec={'exit':p.returncode,'seconds':round(dt,3),'stderr_tail':p.stderr[-500:]}
    try:
        out=json.loads(p.stdout)
        rec['values']=out.get('values'); rec['metric_name']=out.get('metric_name')
    except Exception as e:
        rec['parse_error']=str(e); rec['stdout_tail']=p.stdout[-300:]
    prev=cd/'output.json'
    if prev.is_file():
        try:
            po=json.loads(prev.read_text())
            rec['matches_output_json']= (out==po)
        except Exception as e:
            rec['prev_parse_error']=str(e)
    res[cd.name]=rec
Path('workers_lead/pod3-lead/lead_recheck.json').write_text(json.dumps(res,indent=2))
for k,v in res.items(): print(k,v.get('exit'),v.get('seconds'),'match',v.get('matches_output_json'),v.get('values'))
