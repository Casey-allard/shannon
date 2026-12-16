
import json, glob
root="/home/callard/.claude/projects/-home-callard-shannon/1e9deaf1-7986-4c2d-a602-b51cfd9ca972/subagents"
keys=["M_tr", "rho1", "rho_1", "m_tr", "bordered_block", "bordered complement", "TNC", "tracial_nc"]
for fn in glob.glob(root+"/*.jsonl"):
    for i,l in enumerate(open(fn)):
        try: d=json.loads(l)
        except: continue
        m=d.get("message",{}); cont=m.get("content")
        if isinstance(cont,list):
            for c in cont:
                if isinstance(c,dict) and c.get("type")=="tool_use":
                    s=json.dumps(c.get("input",{}))
                    if any(k.lower() in s.lower() for k in keys):
                        print(fn.split("/")[-1][:20], i, c.get("name"), len(s), s[:200].replace("\\n"," "))
