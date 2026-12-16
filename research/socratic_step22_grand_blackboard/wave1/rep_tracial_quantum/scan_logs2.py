
import json, glob
root = "/home/callard/.claude/projects/-home-callard-shannon"
for fn in glob.glob(root + "/**/*.jsonl", recursive=True) + glob.glob(root + "/*.jsonl"):
    for i, l in enumerate(open(fn, errors="ignore")):
        if "Tracial_NC" not in l: continue
        # print a compressed view: find all occurrences and 120 chars around
        j = l.find("Tracial_NC")
        snip = l[max(0,j-150):j+250].replace("\n", " ")
        print("FILE", fn.split("/")[-1], "LINE", i, "LEN", len(l))
        print("  ", snip[:400])
