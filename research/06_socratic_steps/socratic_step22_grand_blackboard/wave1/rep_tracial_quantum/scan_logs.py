
import json, glob, sys
root = "/home/callard/.claude/projects/-home-callard-shannon/2463fec0-ce90-4e94-b9d5-cbf0da916a36/subagents"
for fn in glob.glob(root + "/*.jsonl"):
    n = 0
    for i, l in enumerate(open(fn)):
        if "Tracial_NC" in l: n += 1
    if n:
        print(fn.split("/")[-1], n)
