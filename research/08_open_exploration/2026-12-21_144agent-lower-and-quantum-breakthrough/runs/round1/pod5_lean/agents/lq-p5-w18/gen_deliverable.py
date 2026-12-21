#!/opt/homebrew/opt/python@3.15/bin/python3
"""Generate the fallback deliverable `lq-p5-w18.lean`.

This file contains:
  * all canonical Pod5 definitions and the proved-sound Bool checker from
    gen_final.py,
  * the literal list of ALL 367 seed points (`p5SeedD5Full`),
  * an `#eval` receipt on the exact full data,
  * a kernel-certified 100-point subset (`p5SeedD5Sub`) with theorem
    `p5SeedD5_subset_packing`.
"""
import hashlib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
SEED = (HERE / "../../../../../seeds/d5_M367.txt").resolve()
OUT = HERE / "lq-p5-w18.lean"

# Reuse the proved-sound header/definitions from gen_final.py (everything before
# the literal witness data section).
import importlib.util

spec = importlib.util.spec_from_file_location("gen_final", HERE / "gen_final.py")
gen_final = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen_final)

ROWS = gen_final.load_rows()
SUBSET = 100


def point_lines(rows):
    lines = []
    for idx, (a, b, c, d, e) in enumerate(rows):
        prefix = "  [ " if idx == 0 else "  , "
        lines.append(f"{prefix}p5Pt5 {a} {b} {c} {d} {e}")
    lines.append("  ]")
    return "\n".join(lines)


header = gen_final.HEADER.split("/-! ## Literal witness data")[0].rstrip()
assert header.endswith("exact hconf_xs a ha' b hb' hne"), header[-120:]

body = f'''

/-! ## Literal witness data: all 367 rows of `seeds/d5_M367.txt`

Read-only seed sha256:
`d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0`.
-/

def p5SeedD5Full : List (Z7Point 5) :=
{point_lines(ROWS)}

/-- Kernel-certified subset: the first {SUBSET} rows of the seed. -/
def p5SeedD5Sub : List (Z7Point 5) :=
{point_lines(ROWS[:SUBSET])}

/-! ## Evaluation receipts on the exact full 367-point data

`#eval` is NOT a proof; these lines only record the executable checker result
for the full data.  The kernel certificate below is on `p5SeedD5Sub`. -/

#eval p5CheckList p5SeedD5Full
#eval p5SeedD5Full.length
#eval p5CheckList p5SeedD5Sub

/-! ## Kernel-certified subset theorem (100 points, 4,950 pairs) -/

theorem p5SeedD5Sub_check : p5CheckList p5SeedD5Sub = true := by decide

theorem p5SeedD5Sub_length : p5SeedD5Sub.length = {SUBSET} := rfl

theorem p5SeedD5Sub_packing :
    ∃ S : List (Z7Point 5), p5Z7Packing 5 S ∧ S.length = {SUBSET} :=
  ⟨p5SeedD5Sub, p5CheckList_sound p5SeedD5Sub p5SeedD5Sub_check, p5SeedD5Sub_length⟩

end Pod5

#print axioms Pod5.p5Cyc7_symm
#print axioms Pod5.p5Cyc7_self
#print axioms Pod5.p5ConfNat_iff_fin
#print axioms Pod5.p5Z7ConflictB_iff
#print axioms Pod5.p5Z7Conflict_symm
#print axioms Pod5.p5Z7ConflictB_self
#print axioms Pod5.p5CheckList_sound
#print axioms Pod5.p5SeedD5Sub_check
#print axioms Pod5.p5SeedD5Sub_length
#print axioms Pod5.p5SeedD5Sub_packing
'''

text = header.rstrip() + "\n" + body
OUT.write_text(text, encoding="utf-8")
digest = hashlib.sha256(text.encode()).hexdigest()
with open(SEED, "rb") as fh:
    seed_digest = hashlib.sha256(fh.read()).hexdigest()
print(f"wrote {OUT.name}: bytes={len(text.encode())}, sha256={digest}")
print(f"seed sha256={seed_digest}")
