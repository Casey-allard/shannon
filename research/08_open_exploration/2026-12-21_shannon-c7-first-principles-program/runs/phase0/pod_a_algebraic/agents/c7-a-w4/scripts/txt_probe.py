#!/usr/bin/env python3
"""Strip HTML from a downloaded paper and print regex contexts."""
import re
import sys

path, pat = sys.argv[1], sys.argv[2]
win = int(sys.argv[3]) if len(sys.argv) > 3 else 400
maxn = int(sys.argv[4]) if len(sys.argv) > 4 else 10
with open(path, encoding="utf-8", errors="ignore") as fh:
    raw = fh.read()
raw = re.sub(r"<[^>]+>", " ", raw)
raw = re.sub(r"&[a-zA-Z]+;|&#[0-9]+;", " ", raw)
raw = re.sub(r"\s+", " ", raw)
for m in list(re.finditer(pat, raw, flags=re.I))[:maxn]:
    a = max(0, m.start() - win // 2)
    b = min(len(raw), m.end() + win // 2)
    print("...", raw[a:b], "...\n")
