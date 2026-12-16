
import json
fn="/home/callard/.claude/projects/-home-callard-shannon/2463fec0-ce90-4e94-b9d5-cbf0da916a36/subagents/agent-a1eeba26a649213af.jsonl"
for i,l in enumerate(open(fn)):
    if "Tracial_NC" in l:
        d=json.loads(l)
        print(i, list(d.keys())[:20])
        print(str(d)[:800])
        break
