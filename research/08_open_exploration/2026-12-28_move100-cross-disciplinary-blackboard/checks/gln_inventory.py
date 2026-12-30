"""Read a pinned, untrusted source tree as Git blobs. No checkout or Lean build."""
from collections import Counter
from hashlib import sha1
import json
from pathlib import Path
import re
import subprocess
import sys

revision = "9924a353b78b2920c20fdf585ae0e302d6206451"
repo = Path(sys.argv[1]).resolve()
if not __debug__:
    raise RuntimeError("enable assertions")
git = ["git", "--no-replace-objects", "-C", str(repo)]
tree = subprocess.check_output(git+["ls-tree", "-rz", revision]).rstrip(b"\0").split(b"\0")
imp = re.compile(r"(?m)^\s*(?:(?:public|meta|private)\s+)*import\s+(?:all\s+)?([^\s]+)")
tokens = re.compile(r"\b(?:sorry|admit|sorryAx|axiom|native_decide|ofReduceBool|ofReduceNat)\b")
imports = {}
flags = Counter()
families = Counter()
total = size = lines = 0
with subprocess.Popen(git+["cat-file", "--batch"], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as p:
    for entry in tree:
        info, path = entry.split(b"\t", 1)
        name = path.decode()
        oid = info.split()[-1]
        p.stdin.write(oid+b"\n")
        p.stdin.flush()
        ident, kind, length = p.stdout.readline().split()
        assert ident == oid and kind == b"blob"
        raw = p.stdout.read(int(length))
        assert p.stdout.read(1) == b"\n"
        assert sha1(b"blob "+length+b"\0"+raw).hexdigest().encode() == oid
        total += len(raw)
        text = raw.decode()
        if name == "comparator.json":
            comparator = json.loads(text)
        if name.endswith(".lean"):
            mod = name[:-5].replace("/", ".")
            assert mod not in imports
            imports[mod] = imp.findall(text)
            flags.update((mod, token) for token in tokens.findall(text))
            if mod != "Challenge":
                families[mod.split(".")[0]] += 1
                size += len(raw)
                lines += len(text.splitlines())
    p.stdin.close()
    assert p.wait() == 0
seen = set()
pending = [comparator["solution_module"]]
while pending:
    mod = pending.pop()
    if mod in seen or mod not in imports:
        continue
    seen.add(mod)
    pending.extend(imports[mod])
assert set(imports)-seen == {comparator["challenge_module"]} == {"Challenge"}
assert flags == {("Challenge", "sorry"): 516}
assert (len(tree), total, len(seen), size, lines) == (129503, 1238088057, 129496, 1235831223, 18164368)
print(len(tree), "verified blobs,", len(seen), "solution modules by textual imports")
print(sorted(families.items()))
print(flags, len(comparator["theorem_names"]), "comparator entries")
