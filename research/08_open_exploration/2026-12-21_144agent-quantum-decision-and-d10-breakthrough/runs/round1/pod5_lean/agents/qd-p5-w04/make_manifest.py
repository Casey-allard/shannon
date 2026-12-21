import hashlib, json, re, os
from build_lean import EXPORTS
with open("qd-p5-w04.lean","rb") as f:
    raw=f.read()
sha=hashlib.sha256(raw).hexdigest()
with open("compile.log", encoding="utf-8") as f:
    text=f.read()
ax={}
pat=re.compile(r"^'(?P<name>[^']+)' (?:depends on axioms: \[(?P<body>[^\]]*)\]|does not depend on any axioms)\s*$", re.M)
for m in pat.finditer(text):
    body=m.group("body")
    vals=[] if body is None else sorted(x.strip() for x in body.split(",") if x.strip())
    ax[m.group("name")]=vals
decls=sorted(set(EXPORTS))
missing=[d for d in decls if d not in ax]
assert not missing, missing
manifest={
 "manifest_kind":"lean_module",
 "claim_id":"pod5r1-qd-p5-w04",
 "files":[{"path":"qd-p5-w04.lean","sha256":sha,"declarations":decls}],
 "lean":{"version":"4.32.2","exit_code":0,"log_path":"compile.log","command":["/opt/homebrew/bin/lean","qd-p5-w04.lean"]},
 "axioms":{d:ax[d] for d in decls}
}
with open("lean_manifest.json","w",encoding="utf-8") as f:
    json.dump(manifest,f,indent=2,sort_keys=True); f.write("\n")
print("sha256",sha,"declarations",len(decls))
union=sorted(set(x for v in ax.values() for x in v))
print("axiom union",union)
