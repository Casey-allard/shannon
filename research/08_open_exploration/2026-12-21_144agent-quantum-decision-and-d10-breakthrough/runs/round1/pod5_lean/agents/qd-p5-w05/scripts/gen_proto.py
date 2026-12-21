"""Generate the depth-3 trie timing prototype for d6 M=1120.

Reads the seed witness, verifies it independently in Python, packs the first
three coordinates into nibble codes for the trie and the last three into
nibble codes for the leaves.  Emits a Lean file with a literal trie and a
kernel checker (no soundness proof yet; timing prototype only).
"""
import json
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "../../../../../.."))
SEED = CAMPAIGN + "/seeds/d6_M1120.json"
OUT = sys.argv[1] if len(sys.argv) > 1 else (
    os.path.join(HERE, "..", "scratch", "proto_trie.lean"))


def enc3(a, b, c):
    return a + 16 * b + 256 * c


with open(SEED) as f:
    data = json.load(f)
pts = [tuple(int(x) for x in p) for p in data["points"]]
assert len(pts) == 1120 and len(set(pts)) == 1120

# independent Python validation (direct cyclic coordinates)
def cyc(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


bad = 0
for i in range(len(pts)):
    xi = pts[i]
    for j in range(i + 1, len(pts)):
        yj = pts[j]
        if all(cyc(xi[k], yj[k]) < 2 for k in range(6)):
            bad += 1
assert bad == 0, bad

# group by (x0,x1,x2) prefix, suffix code = enc3(x3,x4,x5)
leaves = defaultdict(list)
for p in pts:
    leaves[(p[0], p[1], p[2])].append(enc3(p[3], p[4], p[5]))
for k in leaves:
    leaves[k].sort()

# sanity: candidate pairs counted by leaf sizes (same bucket + close bucket pairs)
lines = []
lines.append("import Init")
lines.append("")
lines.append("set_option maxRecDepth 1000000")
lines.append("set_option maxHeartbeats 0")
lines.append("")
lines.append("namespace QDProto")
lines.append("")
lines.append("def okV (v : Nat) : Bool := ((0x1C0 >>> v) &&& 1) == 1")
lines.append("")
lines.append("def close3 (x y : Nat) : Bool :=")
lines.append("  let z := x + (0x777 - y)")
lines.append("  okV (z &&& 15) && okV ((z >>> 4) &&& 15) && okV ((z >>> 8) &&& 15)")
lines.append("")
lines.append("def next7 : Fin 7 → Fin 7 := fun a => match a.val with")
lines.append("  | 0 => 1 | 1 => 2 | 2 => 3 | 3 => 4 | 4 => 5 | 5 => 6 | _ => 0")
lines.append("")
lines.append("def prev7 : Fin 7 → Fin 7 := fun a => match a.val with")
lines.append("  | 0 => 6 | 1 => 0 | 2 => 1 | 3 => 2 | 4 => 3 | 5 => 4 | _ => 5")
lines.append("")
lines.append("def idx7 : List (Fin 7) := [0, 1, 2, 3, 4, 5, 6]")
lines.append("")
lines.append("def sameLeaf : List Nat → Bool")
lines.append("  | [] => true")
lines.append("  | x :: xs => xs.all (fun y => !close3 x y) && sameLeaf xs")
lines.append("")
lines.append("def crossLeaf (xs ys : List Nat) : Bool :=")
lines.append("  xs.all (fun x => ys.all (fun y => !close3 x y))")
lines.append("")
lines.append("def checkSame2 (t : Fin 7 → List Nat) : Bool :=")
lines.append("  idx7.all (fun a => sameLeaf (t a)) &&")
lines.append("  idx7.all (fun a => crossLeaf (t a) (t (next7 a)))")
lines.append("")
lines.append("def checkCross2 (t1 t2 : Fin 7 → List Nat) : Bool :=")
lines.append("  idx7.all (fun a =>")
lines.append("    crossLeaf (t1 a) (t2 a) &&")
lines.append("    crossLeaf (t1 a) (t2 (prev7 a)) &&")
lines.append("    crossLeaf (t1 a) (t2 (next7 a)))")
lines.append("")
lines.append("def checkSame1 (t : Fin 7 → Fin 7 → List Nat) : Bool :=")
lines.append("  idx7.all (fun a => checkSame2 (t a)) &&")
lines.append("  idx7.all (fun a => checkCross2 (t a) (t (next7 a)))")
lines.append("")
lines.append("def checkCross1 (t1 t2 : Fin 7 → Fin 7 → List Nat) : Bool :=")
lines.append("  idx7.all (fun a =>")
lines.append("    checkCross2 (t1 a) (t2 a) &&")
lines.append("    checkCross2 (t1 a) (t2 (prev7 a)) &&")
lines.append("    checkCross2 (t1 a) (t2 (next7 a)))")
lines.append("")

# emit trie as nested matches on a.val,b.val,c.val
lines.append("def trie : Fin 7 → Fin 7 → Fin 7 → List Nat :=")
# produce nested explicit lambda tree
lines.append("  fun a =>")
lines.append("    match a.val with")
for a in range(7):
    lines.append("    | %d =>" % a)
    lines.append("      fun b =>")
    lines.append("        match b.val with")
    for b in range(7):
        # collect c children nonempty
        cs = [(c, leaves[(a, b, c)]) for c in range(7) if leaves.get((a, b, c))]
        lines.append("        | %d =>" % b)
        lines.append("          fun c =>")
        lines.append("            match c.val with")
        if cs:
            for c, lst in cs:
                lines.append("            | %d => [%s]" % (c, ", ".join(str(x) for x in lst)))
            lines.append("            | _ => []")
        else:
            lines.append("            | _ => []")
    lines.append("        | _ => fun _ => []")
lines.append("    | _ => fun _ _ => []")
lines.append("")
lines.append("def checkTrie (t : Fin 7 → Fin 7 → Fin 7 → List Nat) : Bool :=")
lines.append("  idx7.all (fun a => checkSame1 (t a)) &&")
lines.append("  idx7.all (fun a => checkCross1 (t a) (t (next7 a)))")
lines.append("")
lines.append("end QDProto")
lines.append("")
lines.append("theorem proto_check : QDProto.checkTrie QDProto.trie = true := by decide")
lines.append("")

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")

print("wrote", OUT)
print("nonempty leaves", len(leaves), "points", sum(len(v) for v in leaves.values()))
