#!/usr/bin/env python3
"""Deterministically generate lq-p5-w13.lean from the TARGETS.md table."""
THRESH = [
    (5, 368), (6, 1198), (7, 3904), (8, 12721), (9, 41455), (10, 135093),
    (11, 440246), (12, 1434689), (13, 4675422), (14, 15236456),
    (15, 49653182), (16, 161811813),
]
B = "32588407547461085"

L = []
A = L.append
A("import Init")
A("")
A("/-!")
A("# p5Threshold — exact integer certified-baseline threshold table (d = 5..16)")
A("")
A("Certified baseline:")
A("    B = 32588407547461085 / 10^16 = 3.2588407547461085.")
A("")
A("For dimension `d`, the minimal integer `M_d` that beats `B` in the")
A("`M_d^(1/d)` lower-bound scale is the least integer `M` with")
A("    M > (32588407547461085 / 10^16)^d,")
A("equivalently the exact integer inequality")
A("    M * 10^(16*d) > 32588407547461085^d.")
A("")
A("Each theorem below is a closed `Nat` inequality checked purely by the Lean")
A("kernel via `decide` (no external oracle).  The two facts per dimension are:")
A("")
A("  lower: (M_d - 1) * 10^(16*d) < Bnum^d   (M_d - 1 does NOT beat the baseline)")
A("  upper: Bnum^d < M_d * 10^(16*d)         (M_d DOES beat the baseline)")
A("")
A("so `M_d - 1 < B^d < M_d`, i.e. `M_d` is exactly the least integer above `B^d`.")
A("")
A("Note on the task message: the displayed inequalities there carried an extra")
A("`^d` on `M_d` (`(M_d - 1)^d * 10^(16d) < Bnum^d` and")
A("`Bnum^d < M_d^d * 10^(16d)`).  Those reduce to `M_d - 1 < B` and `B < M_d`, ")
A("which are not the threshold statement; the first is false for every `d`")
A("(e.g. `d = 5: 367^5 * 10^80 > 32588407547461085^5`).  The true statements")
A("are the un-exponentiated ones above; the mis-typed literal forms are")
A("refuted at the bottom as diagnostics.")
A("-/")
A("")
A("/-- Numerator of the certified baseline `B = 32588407547461085 / 10^16`. -/")
A("def p5BaselineNum : Nat := 32588407547461085")
A("")
A("/-- Denominator of the certified baseline, `10^16`. -/")
A("def p5BaselineDen : Nat := 10000000000000000")
A("")
for d, M in THRESH:
    A("/-- d = %d: %d does not beat the baseline (`%d * 10^%d < B^%d`). -/" % (d, M - 1, M - 1, 16 * d, d))
    A("theorem p5Threshold_d%d_lower :" % d)
    A("    (%d - 1) * 10 ^ (16 * %d) < %s ^ %d := by decide" % (M, d, B, d))
    A("")
    A("/-- d = %d: %d beats the baseline (`B^%d < %d * 10^%d`). -/" % (d, M, d, M, 16 * d))
    A("theorem p5Threshold_d%d_upper :" % d)
    A("    %s ^ %d < %d * 10 ^ (16 * %d) := by decide" % (B, d, M, d))
    A("")
# conjunction statement
A("/-- The full 24-fact threshold table for `d = 5..16` (pairs lower/upper). -/")
A("theorem p5Threshold_table :")
parts = []
for d, M in THRESH:
    parts.append("    ((%d - 1) * 10 ^ (16 * %d) < %s ^ %d)" % (M, d, B, d))
    parts.append("    (%s ^ %d < %d * 10 ^ (16 * %d))" % (B, d, M, d))
for i, p in enumerate(parts):
    if i < len(parts) - 1:
        A(p + " ∧")
    else:
        A(p + " := by")
proof_names = []
for d, M in THRESH:
    proof_names.append("p5Threshold_d%d_lower" % d)
    proof_names.append("p5Threshold_d%d_upper" % d)
# split proof over lines to keep readable
A("  refine ⟨" + ", ".join(proof_names[:6]) + ",")
chunk = 6
for i in range(chunk, len(proof_names), chunk):
    A("          " + ", ".join(proof_names[i:i+chunk]) + ("," if i + chunk < len(proof_names) else "⟩"))
A("")
# d = 4 facts
A("/-- d = 4: 112 does **not** beat the baseline (`112 * 10^64 < B^4`).  The")
A("    literal extra-`^d` form `112^4 * 10^64 < B^4` from the task message is")
A("    false; the true non-improvement statement is un-exponentiated in `112`. -/")
A("theorem p5Threshold_d4_lower :")
A("    (113 - 1) * 10 ^ (16 * 4) < %s ^ 4 := by decide" % B)
A("")
A("/-- d = 4: `113` is the minimal integer that would beat the baseline")
A("    (`B^4 < 113 * 10^64`). -/")
A("theorem p5Threshold_d4_upper :")
A("    %s ^ 4 < 113 * 10 ^ (16 * 4) := by decide" % B)
A("")
A("/-- d = 4: compact restatement that `112` does not beat the baseline. -/")
A("theorem p5Threshold_d4_noImprove :")
A("    112 * 10 ^ 64 < %s ^ 4 := p5Threshold_d4_lower" % B)
A("")
A("/-- d = 4: the current seed `108` also does not beat the baseline. -/")
A("theorem p5Threshold_d4_seed108 :")
A("    108 * 10 ^ 64 < %s ^ 4 := by decide" % B)
A("")
A("/-- d = 4 facts: 112 fails, 113 suffices, the 108 seed fails. -/")
A("theorem p5Threshold_d4_facts :")
A("    (112 * 10 ^ 64 < %s ^ 4) ∧" % B)
A("    (%s ^ 4 < 113 * 10 ^ 64) ∧" % B)
A("    (108 * 10 ^ 64 < %s ^ 4) := by" % B)
A("  exact ⟨p5Threshold_d4_noImprove, p5Threshold_d4_upper, p5Threshold_d4_seed108⟩")
A("")
# diagnostics
A("/-- Diagnostic (erratum): the task message's literal lower inequality with the")
A("    extra `^d` on `M_d` is FALSE at `d = 5`: `367^5 * 10^80 > B^5`. -/")
A("theorem p5Threshold_literal_d5_lower_refuted :")
A("    ¬ ((368 - 1) ^ 5 * 10 ^ (16 * 5) < %s ^ 5) := by decide" % B)
A("")
A("/-- Diagnostic (erratum): the task message's literal d=4 inequality")
A("    `112^4 * 10^64 < B^4` is FALSE. -/")
A("theorem p5Threshold_literal_d4_refuted :")
A("    ¬ (112 ^ 4 * 10 ^ 64 < %s ^ 4) := by decide" % B)
A("")
# print axioms for every exported theorem
A("/-! ## Axiom audit: exact `#print axioms` output for every exported theorem -/")
A("")
exported = []
for d, M in THRESH:
    exported.append("p5Threshold_d%d_lower" % d)
    exported.append("p5Threshold_d%d_upper" % d)
exported.append("p5Threshold_table")
exported += ["p5Threshold_d4_lower", "p5Threshold_d4_upper",
             "p5Threshold_d4_noImprove", "p5Threshold_d4_seed108",
             "p5Threshold_d4_facts",
             "p5Threshold_literal_d5_lower_refuted",
             "p5Threshold_literal_d4_refuted"]
for name in exported:
    A("#print axioms " + name)
A("")
with open("lq-p5-w13.lean", "w") as fh:
    fh.write("\n".join(L) + "\n")
print("wrote lq-p5-w13.lean with", len(exported), "exported theorems")
