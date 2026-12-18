
import json
fn="/home/callard/.claude/projects/-home-callard-shannon/1e9deaf1-7986-4c2d-a602-b51cfd9ca972/subagents/agent-af9705c00189332fc.jsonl"
for i,l in enumerate(open(fn)):
    try: d=json.loads(l)
    except: continue
    m=d.get("message",{}); cont=m.get("content")
    if isinstance(cont,list):
        for c in cont:
            if isinstance(c,dict) and c.get("type")=="tool_use":
                inp=c.get("input",{})
                s=json.dumps(inp)
                if "clarabel" in s.lower() or "cp.Variable" in s or "tracial" in s.lower():
                    print(i, c.get("name"), len(s), s[:300].replace("\\n"," "))
