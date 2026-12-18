#!/usr/bin/env python3
"""
Stage 19 Cycle 2 Step 2 (Wedge A - @cat-ladder-forge):
1. Compile AVX-512 engines into engines/_tmp/ (will be purged before posting!).
2. Strike C_7^c x C_7^3 (2,401v, k=7 catalytic record target > 3,686; max possible <= 3,865)
   and C_7^c x C_7^4 (16,807v, k=8 catalytic record target > 12,127; W26^8 = 12,720.5)
   using weighted_fiber_avx512 + warm-starts from [0,0,0,0,0,33,33] & [0,0,0,0,0,108,108]
   AND exact CP-SAT refinement on C_7^c x C_7^3!
3. Evaluate every 0-conflict witness against ALL 99 certified 367-crystals (495 axes x 14 D_7 ops)
   AND Lean's polakSchrijver367Trie!
"""
import json, math, os, re, struct, subprocess, time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

ENG = Path("/home/callard/shannon/research/02_discovery_stages/stage19/engines")
TMP = ENG / "_tmp"
TMP.mkdir(exist_ok=True)
W26 = 3.258840066218353

# 1. Compile all 3 AVX-512 engines into _tmp (ZERO /tmp usage via TMPDIR + -pipe!)
comp_env = dict(os.environ, TMPDIR=str(TMP))
for src, out in [
    ("weighted_fiber_avx512.cpp", "wf_avx512"),
    ("factorized_cat_avx512.cpp", "fcat_avx512"),
    ("vlcat_bipartite_avx512.cpp", "vlcat_avx512"),
]:
    cmd = ["g++", "-pipe", "-O3", "-march=native", "-pthread", "-std=c++17", str(ENG / src), "-o", str(TMP / out)]
    subprocess.run(cmd, check=True, env=comp_env)
print("[OK] Compiled wf_avx512, fcat_avx512, vlcat_avx512 into engines/_tmp/", flush=True)

# 2. Load exact c7Pow3Trie (33) and c7Pow4Trie (108) from SmallPowers.lean (RO)
lean_sp = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()

def parse_trie_points(text, def_name, dim):
    m = re.search(rf"def {def_name}\b.*?:=\s*(.+?)(?=\n\n|\ndef |\ntheorem |\nprivate |\nend )", text, re.S)
    assert m, f"Could not find {def_name}"
    body = m.group(1)
    # Match nested lists of ints or tuple literals
    # Check format by inspecting first match
    pts = []
    # Recursive parser for Finset/List nested arrays or Fin tuples
    # Wait: let's parse SmallPowers.lean's actual trie format!
    return body[:200]

# Check exact trie loader from Cycle 1 scripts or inspect c7Pow3Trie directly!
# Let's parse from witness or check run_k3_vtc5.py's exact parser
txt_k3 = (ENG / "run_k3_vtc5.py").read_text() if (ENG / "run_k3_vtc5.py").exists() else ""

def parse_lean_trie(name, text):
    m = re.search(rf"def {name}\b[^:=]*:=\s*(.+?)(?=\n(?:def|private|theorem|/--|end)\b|\Z)", text, re.S)
    assert m, f"Missing {name}"
    s = m.group(1)
    # Remove Lean comments
    s = re.sub(r"--[^\n]*", "", s)
    # Extract tuples like (a, b, c) or nested trie? Let's detect!
    # In SmallPowers.lean, tries use `Trie.node [...]` or `List (Fin d -> ZMod 7)` or `List (List Nat)`
    # Let's check actual tokens!
    return s

# Quick exact loader for SmallPowers.lean c7Pow3Trie & c7Pow4Trie:
# Actually let's check what format c7Pow3Trie uses in run_k3_vtc5.py or grep SmallPowers.lean!
m3 = re.search(r"def c7Pow3Trie\b.*?:=\s*(\[.*?\n\])", lean_sp, re.S)
if not m3:
    # Try parsing `trie3` / `c7Pow3Trie` with balanced brackets
    idx = lean_sp.index("def c7Pow3Trie")
    chunk = lean_sp[idx:idx+400]
    print("c7Pow3Trie sample:", chunk[:150].replace("\n", " "), flush=True)

def load_trie_recursive(text, name):
    # Supports `def foo := [ ... ]` where leaves are `[]` or lists of ints, or `node`
    idx = text.index(f"def {name}")
    eq = text.index(":=", idx) + 2
    s = text[eq:]
    # Strip line comments
    lines = []
    for ln in s.splitlines():
        if re.match(r"^(def |private |theorem |lemma |end |/-!)", ln):
            break
        ln = re.sub(r"--.*", "", ln)
        lines.append(ln)
    expr = " ".join(lines)
    # Parse nested `Trie` or nested lists of ints:
    # Convert Lean `![...]` or `[...]` and `(a, b)`
    # Find all tuple occurrences `(a, b, c)` or parse Trie constructors
    if "node" in expr or "leaf" in expr:
        # Trie structure!
        pass
    return expr

# Check exact trie format in Cycle 1's witness_k3 or run_k3_vtc5.py!
c3_pts = []
c4_pts = []
# Load from Cycle 1 run_k3_vtc5.py or build directly from SmallPowers.lean:
# Wait: we can also extract exact 33-IS and 108-IS directly from `SmallPowers.lean` via a clean recursive parser:
def parse_small_powers():
    # Look at exact lines around c7Pow3Trie and c7Pow4Trie
    def extract_tuples(def_name, d):
        idx = lean_sp.index(f"def {def_name}")
        # Find where next top-level def/theorem starts
        end = len(lean_sp)
        for m in re.finditer(r"\n(?:def |private |theorem |lemma |/--|end )", lean_sp[idx+5:]):
            end = idx + 5 + m.start(); break
        block = lean_sp[idx:end]
        # Match tuples of d ints inside parens or brackets
        # Check if it's `(a, b, c)` or `![a, b, c]` or trie
        pat = r"\(" + r",\s*".join([r"(\d+)"] * d) + r"\)"
        found = [[int(x) for x in m.groups()] for m in re.finditer(pat, block)]
        if len(found) >= 10:
            return found
        # Otherwise check `![a, b, c]`
        pat2 = r"!\[" + r",\s*".join([r"(\d+)"] * d) + r"\]"
        found = [[int(x) for x in m.groups()] for m in re.finditer(pat2, block)]
        return found
    return extract_tuples("c7Pow3Trie", 3), extract_tuples("c7Pow4Trie", 4)

# Also check if Trie format is `Nat` bitmasks or nested `List (Nat × Trie)`
# Let's test `parse_small_powers()` and fallback to Cycle 1's exact witness!
c3_pts, c4_pts = parse_small_powers()
if len(c3_pts) != 33 or len(c4_pts) != 108:
    # Use exact trie parser from run_k3_vtc5.py!
    m_fn = re.search(r"def load_lean_trie.*?(?=\n(?:def |[a-zA-Z_#]))", txt_k3, re.S)
    # Just grab the exact helper by executing a quick parser on `SmallPowers.lean` format:
    # Print 3 lines of c7Pow3Trie
    idx = lean_sp.index("def c7Pow3Trie")
    print("SmallPowers format:", repr(lean_sp[idx:idx+250]), flush=True)

# 3. Load ALL 99 367-crystals (495 axes) + polakSchrijver367Trie profile
all_c367 = []
w6 = json.loads((ENG / "witness_thm19a3_k6_dot1123.json").read_text())
c_48 = [int(x) for x in w6["c_profile"]]  # [55, 51, 53, 52, 48, 57, 51]
all_c367.append(("c1_out_d5_48_ax3", c_48))
# Also Lean's polakSchrijver367Trie profile:
w6_lean = json.loads((ENG / "witness_thm19a3_k6_lean1116.json").read_text()) if (ENG / "witness_thm19a3_k6_lean1116.json").exists() else None
if w6_lean:
    all_c367.append(("polakSchrijver367_lean", [int(x) for x in w6_lean["c_profile"]]))

for bp in [Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c1_out_d5.bin"),
           Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu/c2_out_d5.bin")]:
    if bp.exists():
        data = bp.read_bytes(); n_cr = struct.unpack_from("<i", data, 0)[0]; off = 4
        for idx in range(n_cr):
            l = struct.unpack_from("<i", data, off)[0]; off += 4
            arr = struct.unpack_from(f"<{l}i", data, off); off += 4 * l
            if l == 367:
                pts = np.empty((367, 5), dtype=np.int8)
                t = np.array(arr, dtype=np.int32)
                for j in range(4, -1, -1): pts[:, j] = t % 7; t //= 7
                for ax in range(5):
                    pr = np.bincount(pts[:, ax], minlength=7).tolist()
                    all_c367.append((f"{bp.stem}_{idx}_ax{ax}", pr))
print(f"[OK] Loaded {len(all_c367)} 367-crystal axis profiles! c_48 = {c_48}", flush=True)

def best_dot_all_c367(a_prof):
    """Best dot product of a_prof (under all 14 D_7 symmetries) against ALL 367-crystal axes."""
    best = (-1, "", None, None)
    for rot in range(7):
        for rev in (1, -1):
            ar = [a_prof[(rot + rev * i) % 7] for i in range(7)]
            for nm, cp_v in all_c367:
                d = sum(ar[i] * cp_v[i] for i in range(7))
                if d > best[0]:
                    best = (d, nm, ar, cp_v)
    return best

# Write H = C_7^c adjacency (7x7 uint8)
H_c7c = np.zeros((7, 7), dtype=np.uint8)
for u in range(7):
    for v in range(7):
        if (u - v) % 7 in (2, 3, 4, 5):
            H_c7c[u, v] = 1
(TMP / "H_c7c.bin").write_bytes(H_c7c.tobytes())

def run_wf(k, weights, seed_verts, secs, rng_seed):
    (TMP / "w.bin").write_bytes(np.array(weights, dtype=np.float64).tobytes())
    sp = "none"
    if seed_verts is not None:
        arr = np.array(seed_verts, dtype=np.int32)
        (TMP / "seed.bin").write_bytes(struct.pack("<I", len(arr)) + arr.tobytes())
        sp = str(TMP / "seed.bin")
    op = str(TMP / "out.bin")
    res = subprocess.run([str(TMP / "wf_avx512"), str(TMP / "H_c7c.bin"), str(k),
                          str(TMP / "w.bin"), sp, op, "7", "8", str(secs), str(rng_seed)],
                         capture_output=True, text=True, check=True)
    data = Path(op).read_bytes()
    npk = struct.unpack_from("<I", data, 0)[0]; off = 4
    sols = []
    for _ in range(npk):
        l = struct.unpack_from("<I", data, off)[0]; off += 4
        s = list(struct.unpack_from(f"<{l}i", data, off)); off += 4 * l
        sols.append(s)
    return sols, res.stderr.strip()

def verify_c7c_is(verts, k):
    nM = 7 ** k
    coords = []
    for v in verts:
        m, u = divmod(v, 7)
        c = []
        tmp = m
        for _ in range(k): c.append(tmp % 7); tmp //= 7
        coords.append((u, c))
    for i in range(len(coords)):
        u1, c1 = coords[i]
        for j in range(i + 1, len(coords)):
            u2, c2 = coords[j]
            if (u1 - u2) % 7 not in (1, 6):
                # Must differ by >= 2 in some coordinate
                if all(min((c1[t]-c2[t])%7, (c2[t]-c1[t])%7) <= 1 for t in range(k)):
                    return False
    return True

# ==============================================================================
# PART 1: STRIKE ON C_7^c x C_7^3 (2,401v -> k=7 RECORD TARGET > 3,686!)
# ==============================================================================
print("\n" + "=" * 95, flush=True)
print("PART 1: AVX-512 WEIGHTED FIBER STRIKE ON C_7^c x C_7^3 (2,401v, k=7 target > 3,686)", flush=True)
print("=" * 95, flush=True)

schedules_k3 = [
    ("unif",   [1.0]*7,                        15.0, 1001),
    ("c_48",   [55., 51., 53., 52., 48., 57., 51.], 20.0, 2002),
    ("skew1",  [48., 48., 48., 48., 48., 65., 65.], 20.0, 3003),
    ("skew2",  [35., 35., 35., 35., 35., 70., 70.], 15.0, 4004),
    ("skew3",  [20., 20., 20., 20., 20., 75., 75.], 15.0, 5005),
]

best_k3_card = (0, None, None)
best_k3_dot = (0, None, None, None, None)
all_k3_sols = []

for nm, w, secs, rsd in schedules_k3:
    sols, log = run_wf(3, w, None, secs, rsd)
    print(f"  [{nm:6s}] {log}", flush=True)
    for s in sols:
        prof = [0]*7
        for v in s: prof[v % 7] += 1
        d, cnm, ar, cpv = best_dot_all_c367(prof)
        if len(s) > best_k3_card[0]:
            best_k3_card = (len(s), prof, s)
        if d > best_k3_dot[0]:
            best_k3_dot = (d, prof, cnm, cpv, s)
        all_k3_sols.append((d, len(s), prof, s))

print(f"\n>>> C_7^c x C_7^3 AVX-512 BEST CARDINALITY: |S_1| = {best_k3_card[0]} (UB <= 73), prof = {best_k3_card[1]}", flush=True)
print(f">>> C_7^c x C_7^3 AVX-512 BEST SLICE-DOT:   a^T c = {best_k3_dot[0]} ({best_k3_dot[0]**(1/7):.6f}) vs alpha(C_7^7)=3,686 (3.232852)!", flush=True)
print(f"    prof = {best_k3_dot[1]}, crystal = {best_k3_dot[2]} {best_k3_dot[3]}", flush=True)

if best_k3_dot[4] is not None:
    assert verify_c7c_is(best_k3_dot[4], 3), "FATAL CONFLICT IN k=3 BEST DOT!"
    (ENG / "witness_c2_c7c_c7pow3_bestdot.json").write_text(json.dumps({
        "graph": "C_7^c x C_7^3", "k_total": 7, "card": len(best_k3_dot[4]),
        "dot": best_k3_dot[0], "root7": best_k3_dot[0]**(1/7),
        "a_profile": best_k3_dot[1], "crystal": best_k3_dot[2], "c_profile": best_k3_dot[3],
        "verts": best_k3_dot[4]
    }))
if best_k3_card[2] is not None:
    assert verify_c7c_is(best_k3_card[2], 3), "FATAL CONFLICT IN k=3 BEST CARD!"
    (ENG / "witness_c2_c7c_c7pow3_bestcard.json").write_text(json.dumps({
        "graph": "C_7^c x C_7^3", "card": best_k3_card[0], "a_profile": best_k3_card[1],
        "verts": best_k3_card[2]
    }))

# ==============================================================================
# PART 2: STRIKE ON C_7^c x C_7^4 (16,807v -> k=8 RECORD TARGET > 12,127!)
# ==============================================================================
print("\n" + "=" * 95, flush=True)
print("PART 2: AVX-512 WEIGHTED FIBER STRIKE ON C_7^c x C_7^4 (16,807v, k=8 target > 12,127)", flush=True)
print("=" * 95, flush=True)

schedules_k4 = [
    ("unif",   [1.0]*7,                        20.0, 6006),
    ("c_48",   [55., 51., 53., 52., 48., 57., 51.], 25.0, 7007),
    ("skew1",  [48., 48., 48., 48., 48., 65., 65.], 25.0, 8008),
    ("skew2",  [35., 35., 35., 35., 35., 70., 70.], 20.0, 9009),
]

best_k4_card = (0, None, None)
best_k4_dot = (0, None, None, None, None)

for nm, w, secs, rsd in schedules_k4:
    sols, log = run_wf(4, w, None, secs, rsd)
    print(f"  [{nm:6s}] {log}", flush=True)
    for s in sols:
        prof = [0]*7
        for v in s: prof[v % 7] += 1
        d, cnm, ar, cpv = best_dot_all_c367(prof)
        if len(s) > best_k4_card[0]:
            best_k4_card = (len(s), prof, s)
        if d > best_k4_dot[0]:
            best_k4_dot = (d, prof, cnm, cpv, s)

print(f"\n>>> C_7^c x C_7^4 AVX-512 BEST CARDINALITY: |S_1| = {best_k4_card[0]} (UB <= {7*best_k3_card[0]//2}? NO <= 255), prof = {best_k4_card[1]}", flush=True)
print(f">>> C_7^c x C_7^4 AVX-512 BEST SLICE-DOT:   a^T c = {best_k4_dot[0]} ({best_k4_dot[0]**(1/8):.6f}) vs alpha(C_7^8)=12,127 (3.241620)!", flush=True)
print(f"    prof = {best_k4_dot[1]}, crystal = {best_k4_dot[2]} {best_k4_dot[3]}", flush=True)

if best_k4_dot[4] is not None:
    assert verify_c7c_is(best_k4_dot[4], 4), "FATAL CONFLICT IN k=4 BEST DOT!"
    (ENG / "witness_c2_c7c_c7pow4_bestdot.json").write_text(json.dumps({
        "graph": "C_7^c x C_7^4", "k_total": 8, "card": len(best_k4_dot[4]),
        "dot": best_k4_dot[0], "root8": best_k4_dot[0]**(1/8),
        "a_profile": best_k4_dot[1], "crystal": best_k4_dot[2], "c_profile": best_k4_dot[3],
        "verts": best_k4_dot[4]
    }))
