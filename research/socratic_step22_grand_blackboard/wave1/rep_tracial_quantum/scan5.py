
import json, glob
root="/home/callard/.claude/projects/-home-callard-shannon/1e9deaf1-7986-4c2d-a602-b51cfd9ca972/subagents"
for fn in glob.glob(root+"/*.jsonl"):
    for i,l in enumerate(open(fn)):
        if "10.3014" not in l: continue
        try: d=json.loads(l)
        except: continue
        m=d.get("message",{}); cont=m.get("content")
        if isinstance(cont,list):
            for c in cont:
                if isinstance(c,dict) and c.get("type")=="tool_use":
                    s=json.dumps(c.get("input",{}))
                    if "10.3014" in s and "part_" not in s[:200]:
                        print(fn.split("/")[-1][:22], i, c.get("name"), len(s), s[:200].replace("\\n"," "))
