#!/usr/bin/env python3
"""Build POD_REPORT.json/md from LEAN_INVENTORY.json, ROSTER.json and verifier results."""
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

POD = Path(__file__).resolve().parent.parent
TREE = "tree-cf3b9aaf4be9b9c1"
TASKS = "lq-pod5"
SHARED_TASK = "task-27"

inv = json.loads((POD / "LEAN_INVENTORY.json").read_text())
roster = json.loads((POD / "ROSTER.json").read_text())
ver = None
vp = POD / "tools" / "verify_final.json"
if vp.exists():
    ver = json.loads(vp.read_text())


def decls_with(inv, substr):
    out = []
    for e in inv["agents"]:
        for d in e.get("declarations", []):
            if substr in d:
                out.append({"agent": e["agent"], "declaration": d,
                            "axioms": e.get("axioms", {}).get(d, [])})
    return out


def has_decl(inv, agent, name):
    for e in inv["agents"]:
        if e["agent"] == agent:
            return name in e.get("declarations", [])
    return False


highlights = {
    "torus_blowup_master": {
        "statement": "For q > 0 and any resolution-q rational torus packing S (integers in [0,7q) representing coordinates u/(2q) on (R/(7/2)Z)^d, pairwise cyclic Linf >= 1), ThetaGe S.length d holds: for every k there is a Z7^(d*k) packing of size S.length^k. Hence Theta(C7) >= M^(1/d).",
        "lead": {"agent": "lq-pod5", "file": "agents/lq-pod5/Pod5Master.lean",
                 "theorem": "Pod5.p5Master_torus_to_thetaGe",
                 "present": has_decl(inv, "lq-pod5", "Pod5.p5Master_torus_to_thetaGe")},
        "independent_w11": {"agent": "lq-p5-w11", "file": "agents/lq-p5-w11/lq-p5-w11.lean",
                            "theorem": "Pod5.p5Master_torus_to_thetaGe",
                            "present": has_decl(inv, "lq-p5-w11", "Pod5.p5Master_torus_to_thetaGe")},
        "independent_w20_raw_list": {"agent": "lq-p5-w20", "file": "agents/lq-p5-w20/lq-p5-w20.lean",
                                      "theorem": "Pod5.p5TorusCertificate_thetaGe",
                                      "present": has_decl(inv, "lq-p5-w20", "Pod5.p5TorusCertificate_thetaGe")},
    },
    "rational_decimal_form": {
        "statement": "a^d <= M*b^d and ThetaGe M d imply ThetaGeRat a b d (a^(d*k) <= b^(d*k) * |S| for all k).",
        "theorems": ["Pod5.p5ThetaGeRat_of_ineq", "Pod5.p5Master_torus_to_thetaGeRat",
                     "Pod5.p5Master_z7_to_thetaGeRat", "Pod5.p5ThetaGeRat_of_bound"],
    },
    "d5_size_368_conditional_bound": {
        "statement": "Any size-368 resolution-q torus packing in dimension 5 certifies Theta(C7) >= 32588407547461085/10^16 = 3.2588407547461085.",
        "lead_theorem": "Pod5.p5TorusD5_368_baseline",
        "lead_side_inequality": "Pod5.p5BaselineD5Ineq",
        "worker_theorems": ["Pod5.p5ThetaGe368_baseline", "Pod5.p5ThetaGe368_implies_baseline",
                            "Pod5.p5D5_368_decimal", "Pod5.p5D5_368_beats_baseline"],
    },
    "floor_transfer": {
        "statement": "Coordinatewise floor division by q maps a resolution-q torus packing injectively to a Z7^d packing of equal size; the per-coordinate lemma: if p5Cyc 7 (u/q) (v/q) < 2 then p5Cyc (7q) u v < 2q.",
        "theorems": ["Pod5.p5FloorLemma", "Pod5.p5TorusPacking_exists_z7_packing",
                     "Pod5.p5FloorPoint_map_packing", "Pod5.p5_floor_conflict_imp",
                     "Pod5.p5FloorLemma_indep", "Pod5.p5FloorLemma_indep'",
                     "Pod5.torus_to_z7_packing"],
    },
    "discrete_product_and_powers": {
        "statement": "Cartesian product of Z7 packings adds dimensions and multiplies sizes; hence one M-point d-dimensional packing gives M^k in dimension d*k.",
        "theorems": ["Pod5.p5Z7Packing_product", "Pod5.p5Z7Packing_pow",
                     "Pod5.p5ThetaGe_of_z7Packing", "Pod5.p5Z7Packing_product",
                     "Pod5.p5Z7Packing_pow"],
    },
    "torus_product_and_embedding": {
        "statement": "Torus packing numbers are supermultiplicative; discrete packings embed into every resolution q; grid refinement preserves packings.",
        "theorems": ["Pod5.p5TorusPacking_product", "Pod5.p5Z7Packing_exists_torus_packing",
                     "Pod5.p5TorusPacking_scale_grid"],
    },
    "exact_rational_checkers": {
        "statement": "Computable Bool checkers for raw Z7 and rational-torus witness rows with kernel-proved soundness (and completeness for Z7 / well-formed torus rows).",
        "theorems": ["Pod5.p5CheckZ7_sound", "Pod5.p5CheckZ7_complete",
                     "Pod5.p5CheckTorus_sound", "Pod5.p5CheckTorus_complete"],
    },
    "kernel_certified_witnesses": {
        "d4_M108": {"agent": "lq-p5-w17", "theorems": ["Pod5.p5D4List_packing_and_length",
                                                       "Pod5.p5SeedD4_packing", "Pod5.p5D4_thetaGe"],
                     "note": "Full 108-point d=4 seed kernel-certified by decide (~59 s); ThetaGe 108 4 is a validation bound (3.2237), not a new record."},
        "small": {"agent": "lq-p5-w16", "theorems": ["Pod5.p5Small_d1_M3", "Pod5.p5Small_d2_M7",
                                                     "Pod5.p5Small_d2_M10", "Pod5.p5Small_d3_M33",
                                                     "Pod5.p5Small_thetaGe_d2_M10"],
                  "note": "d=2 M=10 certifies Theta(C7) >= sqrt(10); d=3 M=33 validation."},
        "seed_decimal_implications": {"agent": "lq-p5-w21",
            "theorems": ["Pod5.p5SeedD4_decimal", "Pod5.p5SeedD5_decimal", "Pod5.p5SeedD6_decimal",
                         "Pod5.p5SeedD7_decimal", "Pod5.p5SeedD8_decimal"]},
    },
    "exact_threshold_arithmetic": {
        "agent": "lq-p5-w13",
        "theorems": ["Pod5.p5Threshold_table"],
        "note": "Kernel decide certificates of (M_d - 1)*10^(16d) < 32588407547461085^d < M_d*10^(16d) for d=5..16 with M_d the TARGETS minimal thresholds. Erratum: the literal displayed assignment form with an extra ^d on M_d was false and is refuted inside the Lean file; the corrected threshold statement is proved.",
    },
}

errata = [
    {"agent": "lq-p5-w13", "issue": "Assignment's displayed threshold inequalities carried an extra ^d on M_d. Correct statement: (M_d-1)*10^(16d) < 32588407547461085^d < M_d*10^(16d). Corrected forms kernel-proved for d=5..16; literal false forms kernel-refuted as p5Threshold_literal_d5_lower_refuted / p5Threshold_literal_d4_refuted."},
    {"agent": "lq-p5-w22", "issue": "Hypothesis-free p5TorusConflict 1 d x y <-> p5PowAdj d x y is false at x=y; proved the correct envelope p5TorusConflict_one_iff_eq_or_powAdj and the distinct-point equivalence with hne : x != y."},
    {"agent": "lq-p5-w05, lq-p5-w06", "issue": "Positivity side conditions hq : 0 < q (resp. hr : 0 < r) are required for the embeddings/scaling because TorusPoint 0 d = Fin d -> Fin 0 is empty for d > 0."},
    {"agent": "lq-p5-w16", "issue": "Kernel decide on 108 points ~59 s; larger seed d=5 M=367 is being assessed row-wise (see blockers if not fully kernel-certified)."},
]

verifier_summary = None
if ver is not None:
    verifier_summary = ver.get("summary")

blockers = []
for e in inv["agents"]:
    for b in e.get("submission_blockers", []) or []:
        blockers.append({"agent": e["agent"], "blocker": b})
    if e.get("errors"):
        blockers.append({"agent": e["agent"], "blocker": "inventory errors: " + "; ".join(e["errors"])})

report = {
    "pod": "pod5_lean",
    "title": "LQ Pod 5 — pure Lean 4.32.2 lower-bound and continuous-torus blow-up formalizer",
    "mission": "Formalize the exact rational continuous-torus (R/(7/2)Z)^d packing -> Theta(C7) >= M^(1/d) blow-up theorem in pure Lean 4.32.2 Init only, so any Pod-2 rational witness yields a Lean-certified lower bound; formalize new discrete record witnesses when available.",
    "timeline": {"tree": TREE, "tasks": TASKS, "shared_task": SHARED_TASK},
    "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "headcount": roster["headcount"],
    "lead": "lq-pod5",
    "workers": roster["workers"],
    "deliverables": {
        "roster": "ROSTER.json",
        "lean_inventory": ["LEAN_INVENTORY.json", "LEAN_INVENTORY.md"],
        "pod_report": ["POD_REPORT.json", "POD_REPORT.md"],
        "lead_agent_dir": "agents/lq-pod5/",
        "worker_agent_dirs": "agents/lq-p5-w01/ ... agents/lq-p5-w23/",
        "per_agent_required_files": ["submission.json", "README.md", "<agent>.lean",
                                     "compile.log", "axioms.log", "lean_manifest.json"],
        "verifier_results": "tools/verify_final.json",
    },
    "summary": {
        "agent_dirs": inv["totals"]["agent_dirs"],
        "complete_agents": inv["totals"]["agents_with_complete_deliverables"],
        "primary_lean_modules": inv["totals"]["primary_lean_modules"],
        "declarations_printed": inv["totals"]["declarations_printed"],
        "axiom_free_declarations": inv["totals"]["axiom_free_declarations"],
        "axiom_union": inv["totals"]["axiom_union"],
        "allowed_axioms": inv["allowed_axioms"],
        "forbidden_static_hits": inv["totals"]["forbidden_static_hits"],
        "shared_verifier_summary": verifier_summary,
        "lean_version": inv["lean_version"],
        "imports": inv["imports"],
    },
    "scientific_results": highlights,
    "errata_and_scope_adjustments": errata,
    "members": [
        {
            "agent": e["agent"],
            "role": e["role"],
            "task": e["task"],
            "status": e.get("status"),
            "claim": e.get("claim"),
            "primary_file": (e["directory"] + "/" + e["primary_file"]) if e.get("primary_file") else None,
            "declarations": e.get("n_declarations", 0),
            "axioms": e.get("axiom_union", []),
            "files": e.get("present_files", []),
            "blockers": e.get("submission_blockers", []),
            "errors": e.get("errors", []),
        }
        for e in inv["agents"]
    ],
    "blocked_items": blockers,
    "round2_plan": [
        "After the Round-1 hard sync, receive verified Pod-1/2/3 witnesses and exact rational torus data.",
        "Discrete record witness: parse explicit Z7 coordinates, run checks/verify_lower_and_quantum.py and the Lean Bool checker (lq-p5-w14 p5CheckZ7_sound / lq-p5-w17 p5Z7PackingCheck_sound), prove the checker evaluates true (kernel decide where feasible; split/structured certificates for large M), instantiate Pod5.p5Master_z7_to_thetaGe / p5Master_z7_to_thetaGeRat (or w11/w20 independent versions).",
        "Continuous rational witness: clear exact Fractions to common even denominator 2q, verify p5TorusPacking (lq-p5-w15 p5CheckTorus_sound; lq-p5-w12 rational bridge), instantiate Pod5.p5Master_torus_to_thetaGeRat with the exact decimal numerator a and denominator b, or p5TorusD5_368_baseline for d=5 size 368.",
        "Record the new lower bound in pure-integer ThetaGe/ThetaGeRat form, compile freshly, #print axioms, and package a lean_module manifest for Pod 6's verifier.",
        "For large witnesses where kernel decide is too slow, split the data into kernel-checked row/block certificates (w18 benchmarks quantify the cost) or formalize algebraic/structured witness families; do not use native_decide (forbidden axiom Lean.ofReduceBool).",
    ],
}

with open(POD / "POD_REPORT.json", "w", encoding="utf-8") as f:
    json.dump(report, f, indent=2)
    f.write("\n")

md = []
md.append("# Pod 5 report — pure Lean 4.32.2 lower-bound and continuous-torus blow-up formalizer")
md.append("")
md.append(f"Timeline `{TREE}` · tasks `{TASKS}` · shared team task `{SHARED_TASK}`")
md.append("")
md.append("## Headcount and deliverables")
md.append("")
md.append(f"- Agents: **{roster['headcount']}** = 1 lead (`lq-pod5`) + 23 workers (`lq-p5-w01` … `lq-p5-w23`).")
md.append(f"- Complete agent deliverables: **{inv['totals']['agents_with_complete_deliverables']}/{inv['totals']['agent_dirs']}**.")
md.append(f"- Primary compiled Lean modules: **{inv['totals']['primary_lean_modules']}** (Lean {inv['lean_version']}, `Init` + `Init.Omega` only).")
md.append(f"- Declarations with `#print axioms`: **{inv['totals']['declarations_printed']}**; axiom union `{inv['totals']['axiom_union']}` ⊂ allowed `{inv['allowed_axioms']}`; forbidden static hits **{inv['totals']['forbidden_static_hits']}**.")
md.append("- Files: `ROSTER.json`, `LEAN_INVENTORY.json`, `LEAN_INVENTORY.md`, `POD_REPORT.json`, `POD_REPORT.md`; one directory per agent with `submission.json`, `README.md`, `<agent>.lean`, `compile.log`, `axioms.log`, `lean_manifest.json`.")
if verifier_summary:
    md.append(f"- Shared verifier (`checks/verify_lower_and_quantum.py`) on all 24 `lean_module` manifests: {json.dumps(verifier_summary)}.")
md.append("")
md.append("## Main scientific result — formalized torus blow-up theorem")
md.append("")
md.append("Lean 4.32.2 (`Init` only, no Mathlib/Std), zero `sorry`, zero declared axioms, zero `native_decide`.")
md.append("")
md.append("A rational point of `(R/(7/2)Z)^d` with common even denominator `2q` is represented")
md.append("by `Fin d → Fin (7*q)` (coordinate `u` means `u/(2q) mod 7/2`). Its cyclic `L∞`")
md.append("distance is `p5Cyc (7*q) u v / (2*q)`. A resolution-`q` torus packing is a `Nodup`")
md.append("list in which every distinct pair has some coordinate with `p5Cyc (7*q) ≥ 2*q`.")
md.append("")
md.append("Pure-integer conclusion vocabulary:")
md.append("")
md.append("```lean")
md.append("def Pod5.ThetaGe (M d : Nat) : Prop :=")
md.append("  ∀ k : Nat, ∃ S : List (Z7Point (d * k)), p5Z7Packing (d * k) S ∧ S.length = M ^ k")
md.append("def Pod5.ThetaGeRat (a b d : Nat) : Prop :=")
md.append("  ∀ k : Nat, ∃ S : List (Z7Point (d * k)),")
md.append("    p5Z7Packing (d * k) S ∧ a ^ (d * k) ≤ b ^ (d * k) * S.length")
md.append("```")
md.append("")
md.append("**Lead master theorem** (`agents/lq-pod5/Pod5Master.lean`):")
md.append("")
md.append("```lean")
md.append("theorem Pod5.p5Master_torus_to_thetaGe {q d : Nat} (hq : 0 < q)")
md.append("    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) :")
md.append("    ThetaGe S.length d")
md.append("")
md.append("theorem Pod5.p5Master_torus_to_thetaGeRat {q a b d : Nat} (hq : 0 < q) (hb : 0 < b)")
md.append("    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S)")
md.append("    (hineq : a ^ d ≤ S.length * b ^ d) : ThetaGeRat a b d")
md.append("```")
md.append("")
md.append("Independent second and third proofs: `lq-p5-w11` proves the same four headline")
md.append("theorems from scratch (`p5Master_torus_to_thetaGe`, `p5Master_z7_to_thetaGe`,")
md.append("`p5Master_torus_to_thetaGeRat`, `p5Master_z7_to_thetaGeRat`); `lq-p5-w20` proves")
md.append("`p5TorusCertificate_thetaGe` directly from raw `List (Fin d → Nat)` numerators.")
md.append("")
md.append("### Proof chain (agent-by-agent)")
md.append("")
md.append("1. `lq-p5-w01` — cyclic distance `p5Cyc n a b = min |a-b| (n-|a-b|)` on `Fin n`; C7 adjacency facts.")
md.append("2. `lq-p5-w02` — torus/discrete packing predicates and base lemmas (`q=1` is C7 conflict).")
md.append("3. `lq-p5-w03` / `lq-p5-w23` — independent proofs of the key floor arithmetic:")
md.append("   `p5Cyc 7 (u/q) (v/q) < 2 → p5Cyc (7q) u v < 2q` (w23 sharpness: `2q-1` attained).")
md.append("4. `lq-p5-w04` — floor map sends torus packing injectively to a Z7 packing of equal size.")
md.append("5. `lq-p5-w05`, `lq-p5-w06` — discrete packings embed at every resolution q and grid refinement preserves packings.")
md.append("6. `lq-p5-w07`, `lq-p5-w08`, `lq-p5-w09` — append/product infrastructure; `Z7` packing product; powers and `ThetaGe`.")
md.append("7. `lq-p5-w10`, `lq-p5-w21` — `ThetaGe`/`ThetaGeRat` calculus and exact decimal certificates for seed records.")
md.append("8. `lq-p5-w11`, `lq-p5-w20` — independent end-to-end master proofs (redundancy of the lead master).")
md.append("9. `lq-p5-w19` — supermultiplicativity at the torus packing level (`p5TorusPacking_product`).")
md.append("10. `lq-p5-w14`, `lq-p5-w15` — kernel-sound Bool checkers for raw Z7 and rational-torus witness rows.")
md.append("11. `lq-p5-w16`, `lq-p5-w17` — kernel-certified explicit packings: d=1 M=3, d=2 M=7/M=10, d=3 M=33; full d=4 M=108 seed with `ThetaGe 108 4`.")
md.append("12. `lq-p5-w13` — exact corrected threshold arithmetic table for d=5..16.")
md.append("13. `lq-p5-w22` — graph-theoretic C7/strong-product adjacency characterization.")
md.append("")
md.append("## How a Pod-2 rational witness becomes a Lean-certified lower bound")
md.append("")
md.append("1. Read the exact `Fraction` witnesses in `runs/round1/pod2_torus_highd/` (after sync). Clear denominators to an even common `D = 2q`; numerators `U_i ∈ [0, 7q)`.")
md.append("2. Prove `p5TorusPacking q d S` for the list `S` (w15's `p5CheckTorus_sound` turns a Bool evaluation into this; w12's `p5EvenRatPacking_iff_torusPacking` bridges the rational formulation; or prove directly).")
md.append("3. Apply `Pod5.p5Master_torus_to_thetaGe` (lead master) or w11/w20 independent version: get `ThetaGe M d`, i.e. `α(C7^⊠(d*k)) ≥ M^k` for all `k`, the pure-integer form of `Θ(C7) ≥ M^(1/d)`.")
md.append("4. For a decimal target `a/b`, apply `Pod5.p5Master_torus_to_thetaGeRat` with the exact inequality `a^d ≤ M·b^d` proved by `decide`. For d=5 and M=368 the ready corollary is `Pod5.p5TorusD5_368_baseline : ThetaGeRat 32588407547461085 (10^16) 5`.")
md.append("5. Package the compiled module + compile log + `#print axioms` log as a `lean_module` manifest (already done for every agent at `agents/<agent>/lean_manifest.json`) and run `checks/verify_lower_and_quantum.py --manifest … --rerun-lean`.")
md.append("")
md.append("## Round-1 certified concrete facts")
md.append("")
md.append("- **Torus blow-up theorem proved** in three independent modules (lead `Pod5Master.lean`, w11, w20).")
md.append("- **d=4 M=108 seed** kernel-certified by `decide` in w17 (~59 s compile), giving `ThetaGe 108 4` (validation bound `108^(1/4) ≈ 3.2237`, not a new record).")
md.append("- **Small witnesses** (w16): d=1 M=3, d=2 M=7, d=2 M=10, d=3 M=33 with `ThetaGe` corollaries (`ThetaGe 10 2` gives `Θ(C7) ≥ √10 > 3.1622`).")
md.append("- **Threshold table** (w13): 24 `decide`-checked exact inequalities for d=5..16 with all 32 theorems axiom-free.")
md.append("- **Decimal seed certificates** (w21): exact floor-1000 lower bounds `A4=3223, A5=3257, A6=3221, A7=3232, A8=3239`, plus `ThetaGe 368 5 → ThetaGeRat 3259 1000 5` and the 16-digit baseline.")
md.append("- **Checkers** (w14, w15): Bool verifiers for raw Z7 and rational-torus witness rows with kernel soundness (and completeness) proofs.")
md.append("")
md.append("## Errata and scope adjustments")
md.append("")
for er in errata:
    md.append(f"- **{er['agent']}** — {er['issue']}")
md.append("")
md.append("## Blockers / open items")
md.append("")
if blockers:
    for b in blockers:
        md.append(f"- `{b['agent']}`: {b['blocker']}")
else:
    md.append("- None.")
md.append("")
md.append("## Round-2 plan")
md.append("")
for i, s in enumerate(report["round2_plan"], 1):
    md.append(f"{i}. {s}")
md.append("")
md.append("## Member table")
md.append("")
md.append("| agent | role | task | status | decls | axioms |")
md.append("|---|---|---|---|---:|---|")
for m in report["members"]:
    md.append(f"| `{m['agent']}` | {m['role']} | {m['task']} | {str(m['status']).replace('|','/')} | {m['declarations']} | {', '.join(m['axioms']) or 'none'} |")
md.append("")
md.append("Per-declaration details, files and sha256 hashes are in `LEAN_INVENTORY.json` / `LEAN_INVENTORY.md`. Independent verifier output is in `tools/verify_final.json`.")
with open(POD / "POD_REPORT.md", "w", encoding="utf-8") as f:
    f.write("\n".join(md) + "\n")

print(json.dumps({"agents": inv["totals"]["agent_dirs"],
                  "complete": inv["totals"]["agents_with_complete_deliverables"],
                  "declarations": inv["totals"]["declarations_printed"],
                  "axiom_union": inv["totals"]["axiom_union"],
                  "blockers": blockers}, indent=2))
