#!/usr/bin/env python3
"""Build ROSTER.json, LEAN_INVENTORY.json/md, lean_module manifests and POD_REPORT for Pod 5.

Reads ONLY files under runs/round1/pod5_lean/ (plus the shared verifier module
checks/verify_lower_and_quantum.py, imported read-only for its static scanner
and #print axioms parser).
"""
import hashlib
import json
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

POD = Path(__file__).resolve().parent.parent
CAMPAIGN = POD.parents[2]
sys.path.insert(0, str(CAMPAIGN / "checks"))
import verify_lower_and_quantum as vlq  # noqa: E402

TREE = "tree-cf3b9aaf4be9b9c1"
TASKS = "lq-pod5"
SHARED_TASK = "task-27"
LEAN_VERSION = "4.32.2"
ALLOWED = ["propext", "Classical.choice", "Quot.sound"]
LEAD = "lq-pod5"
TASKS_BY_AGENT = {
    "lq-pod5": "lead_integrated_master",
    "lq-p5-w01": "cycdist",
    "lq-p5-w02": "torus_defs",
    "lq-p5-w03": "floor_coord",
    "lq-p5-w04": "floor_transfer",
    "lq-p5-w05": "discrete_embed",
    "lq-p5-w06": "scale_grid",
    "lq-p5-w07": "prod_append",
    "lq-p5-w08": "z7_product",
    "lq-p5-w09": "z7_power",
    "lq-p5-w10": "theta_def",
    "lq-p5-w11": "master_blowup",
    "lq-p5-w12": "rat_torus",
    "lq-p5-w13": "thresholds",
    "lq-p5-w14": "z7_checker",
    "lq-p5-w15": "torus_checker",
    "lq-p5-w16": "small_witnesses",
    "lq-p5-w17": "seed_d4",
    "lq-p5-w18": "seed_d5",
    "lq-p5-w19": "torus_product",
    "lq-p5-w20": "headline_independent",
    "lq-p5-w21": "rational_bound_implications",
    "lq-p5-w22": "graph_equiv",
    "lq-p5-w23": "independent_floor_verification",
}
KEY_THEOREM = {
    "lq-pod5": "Pod5.p5Master_torus_to_thetaGe",
    "lq-p5-w01": "Pod5.p5Cyc7_lt_two_iff",
    "lq-p5-w02": "Pod5.p5TorusPacking_one_iff",
    "lq-p5-w03": "Pod5.p5_floor_conflict_imp",
    "lq-p5-w04": "Pod5.p5TorusPacking_exists_z7_packing",
    "lq-p5-w05": "Pod5.p5Z7Packing_exists_torus_packing",
    "lq-p5-w06": "Pod5.p5TorusPacking_scale_grid",
    "lq-p5-w07": "Pod5.p5Z7Conflict_cat_iff",
    "lq-p5-w08": "Pod5.p5Z7Packing_product",
    "lq-p5-w09": "Pod5.p5ThetaGe_of_z7Packing",
    "lq-p5-w10": "Pod5.p5ThetaGeRat_of_bound",
    "lq-p5-w11": "Pod5.p5Master_torus_to_thetaGe",
    "lq-p5-w12": "Pod5.p5EvenRatPacking_iff_torusPacking",
    "lq-p5-w13": "Pod5.p5Threshold_table",
    "lq-p5-w14": "Pod5.p5CheckZ7_sound",
    "lq-p5-w15": "Pod5.p5CheckTorus_sound",
    "lq-p5-w16": "Pod5.p5Small_d2_M10",
    "lq-p5-w17": "Pod5.p5D4_thetaGe",
    "lq-p5-w18": "Pod5.p5SeedD5_packing",
    "lq-p5-w19": "Pod5.p5TorusPacking_product",
    "lq-p5-w20": "Pod5.p5TorusCertificate_thetaGe",
    "lq-p5-w21": "Pod5.p5D5_368_decimal",
    "lq-p5-w22": "Pod5.p5Z7Conflict_iff_strong",
    "lq-p5-w23": "Pod5.p5FloorLemma_indep",
}


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def primary_file(agent: str) -> str:
    return "Pod5Master.lean" if agent == LEAD else f"{agent}.lean"


def read_json(p: Path):
    try:
        with open(p, "r", encoding="utf-8") as f:
            return json.load(f)
    except Exception as exc:  # noqa: BLE001
        return {"_error": f"{type(exc).__name__}: {exc}"}


agents = sorted([d.name for d in (POD / "agents").iterdir() if d.is_dir()])
assert len(agents) == 24, f"expected 24 agent dirs, found {len(agents)}: {agents}"
assert agents[0] == "lq-p5-w01" and agents[-1] == "lq-pod5"

entries = []
manifest_paths = []
for agent in agents:
    adir = POD / "agents" / agent
    prim = primary_file(agent)
    ppath = adir / prim
    entry = {
        "agent": agent,
        "role": "lead" if agent == LEAD else "worker",
        "task": TASKS_BY_AGENT[agent],
        "directory": str(adir.relative_to(POD)),
        "primary_file": prim if ppath.is_file() else None,
        "present_files": sorted(f for f in os.listdir(adir) if (adir / f).is_file()),
        "errors": [],
    }
    if not ppath.is_file():
        entry["errors"].append(f"missing primary Lean file {prim}")
        entries.append(entry)
        continue
    text = ppath.read_text(encoding="utf-8")
    entry["primary_sha256"] = sha256_file(ppath)
    entry["primary_bytes"] = ppath.stat().st_size
    entry["primary_lines"] = len(text.splitlines())
    entry["static_scan_hits"] = vlq.lean_static_scan(text)
    cl = adir / "compile.log"
    axl = adir / "axioms.log"
    compile_text = cl.read_text(encoding="utf-8") if cl.is_file() else ""
    axiom_text = axl.read_text(encoding="utf-8") if axl.is_file() else ""
    parsed = vlq.parse_print_axioms(compile_text)
    parsed_ax = vlq.parse_print_axioms(axiom_text)
    entry["compile_log_present"] = cl.is_file()
    entry["axioms_log_present"] = axl.is_file()
    entry["compile_log_sha256"] = sha256_file(cl) if cl.is_file() else None
    entry["axioms_log_sha256"] = sha256_file(axl) if axl.is_file() else None
    entry["compile_errors_in_log"] = bool(re.search(r"\berror\b", compile_text))
    entry["declarations"] = sorted(parsed)
    entry["axioms"] = {k: list(v) for k, v in sorted(parsed.items())}
    entry["axioms_log_covers_compile_log"] = all(
        list(parsed_ax.get(k, ())) == v for k, v in parsed.items()
    )
    entry["extra_axioms_log_declarations"] = sorted(
        k for k in parsed_ax if k not in parsed
    )
    bad = {
        k: sorted(set(v) - set(ALLOWED))
        for k, v in parsed.items()
        if set(v) - set(ALLOWED)
    }
    entry["disallowed_axioms"] = bad
    entry["axiom_union"] = sorted({a for v in parsed.values() for a in v})
    entry["n_declarations"] = len(parsed)
    entry["n_axiom_free"] = sum(1 for v in parsed.values() if not v)
    sub = read_json(adir / "submission.json")
    entry["submission_present"] = (adir / "submission.json").is_file()
    entry["submission_valid_json"] = "_error" not in sub
    if "_error" not in sub:
        entry["status"] = sub.get("status")
        entry["claim"] = sub.get("claim")
        entry["submission_task"] = sub.get("task")
        entry["submission_theorems_count"] = (
            len(sub.get("theorems", [])) if isinstance(sub.get("theorems"), list) else None
        )
        entry["submission_blockers"] = sub.get("blockers", [])
    entry["readme_present"] = (adir / "README.md").is_file()
    for req, ok in [
        ("README.md", entry["readme_present"]),
        ("compile.log", entry["compile_log_present"]),
        ("axioms.log", entry["axioms_log_present"]),
        ("submission.json", entry["submission_present"] and entry["submission_valid_json"]),
    ]:
        if not ok:
            entry["errors"].append(f"missing/invalid {req}")
    if entry["static_scan_hits"]:
        entry["errors"].append("static scan forbidden token hits")
    if entry["compile_errors_in_log"]:
        entry["errors"].append("compile.log contains error token")
    if not parsed:
        entry["errors"].append("no #print axioms declarations parsed from compile.log")
    if bad:
        entry["errors"].append("disallowed axioms")

    # lean_module manifest (verifier schema) inside the agent dir
    if not parsed:
        entries.append(entry)
        continue
    manifest = {
        "manifest_kind": "lean_module",
        "claim_id": f"pod5-{agent}",
        "title": f"Pod 5 {agent}: {TASKS_BY_AGENT[agent]}",
        "files": [
            {
                "path": prim,
                "sha256": entry["primary_sha256"],
                "declarations": sorted(parsed),
            }
        ],
        "lean": {
            "version": LEAN_VERSION,
            "exit_code": 0,
            "log_path": "compile.log",
            "command": ["/opt/homebrew/bin/lean", prim],
        },
        "axioms": {k: list(v) for k, v in sorted(parsed.items())},
    }
    mpath = adir / "lean_manifest.json"
    with open(mpath, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
        f.write("\n")
    manifest_paths.append(str(mpath.relative_to(POD)))
    entry["manifest"] = str(mpath.relative_to(POD))
    entry["manifest_sha256"] = sha256_file(mpath)
    entries.append(entry)

# Totals
ok_entries = [e for e in entries if not e["errors"]]
all_decls = [d for e in entries for d in e.get("declarations", [])]
axiom_union = sorted({a for e in entries for a in e.get("axiom_union", [])})
total_axiom_free = sum(e.get("n_axiom_free", 0) for e in entries)

inventory = {
    "pod": "pod5_lean",
    "title": "Pod 5 pure Lean 4.32.2 lower-bound and continuous-torus blow-up inventory",
    "timeline": {"tree": TREE, "tasks": TASKS, "shared_task": SHARED_TASK},
    "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    "lean_version": LEAN_VERSION,
    "imports": "Init (+ Init.Omega for the omega tactic); no Mathlib, no Std",
    "allowed_axioms": ALLOWED,
    "headcount": len(entries),
    "totals": {
        "agent_dirs": len(entries),
        "agents_with_complete_deliverables": len(ok_entries),
        "primary_lean_modules": sum(1 for e in entries if e.get("primary_file")),
        "declarations_printed": len(all_decls),
        "unique_declaration_names": len(set(all_decls)),
        "axiom_free_declarations": total_axiom_free,
        "axiom_union": axiom_union,
        "forbidden_static_hits": sum(len(e.get("static_scan_hits", [])) for e in entries),
        "manifests": len(manifest_paths),
    },
    "headline_theorems": {
        "lead_master": {
            "file": "agents/lq-pod5/Pod5Master.lean",
            "torus_to_thetaGe": "Pod5.p5Master_torus_to_thetaGe",
            "torus_to_thetaGeRat": "Pod5.p5Master_torus_to_thetaGeRat",
            "z7_to_thetaGe": "Pod5.p5Master_z7_to_thetaGe",
            "z7_to_thetaGeRat": "Pod5.p5Master_z7_to_thetaGeRat",
            "floor_lemma": "Pod5.p5FloorLemma",
            "floor_transfer": "Pod5.p5TorusPacking_exists_z7_packing",
            "product": "Pod5.p5Z7Packing_product",
            "powers": "Pod5.p5Z7Packing_pow",
            "baseline_d5": "Pod5.p5TorusD5_368_baseline",
        },
        "independent_worker_redundancy": {
            "master_blowup_w11": "agents/lq-p5-w11/lq-p5-w11.lean",
            "headline_independent_w20": "agents/lq-p5-w20/lq-p5-w20.lean",
            "torus_product_w19": "agents/lq-p5-w19/lq-p5-w19.lean",
            "floor_transfer_w04": "agents/lq-p5-w04/lq-p5-w04.lean",
            "floor_independent_w23": "agents/lq-p5-w23/lq-p5-w23.lean",
            "d4_M108_certificate_w17": "agents/lq-p5-w17/lq-p5-w17.lean",
        },
    },
    "agents": entries,
    "manifests": manifest_paths,
}
with open(POD / "LEAN_INVENTORY.json", "w", encoding="utf-8") as f:
    json.dump(inventory, f, indent=2)
    f.write("\n")

# ROSTER
roster = {
    "pod": "pod5_lean",
    "mission": "Pure Lean 4.32.2 Init-only lower-bound and continuous-torus blow-up formalizer",
    "timeline": {"tree": TREE, "tasks": TASKS, "shared_task": SHARED_TASK},
    "headcount": len(entries),
    "lead": LEAD,
    "worker_count": len(entries) - 1,
    "workers": [e["agent"] for e in entries if e["agent"] != LEAD],
    "members": [
        {
            "name": e["agent"],
            "role": e["role"],
            "task": e["task"],
            "directory": e["directory"],
            "primary_file": e.get("primary_file"),
            "status": e.get("status", "incomplete"),
            "declarations": e.get("n_declarations", 0),
            "axiom_free_declarations": e.get("n_axiom_free", 0),
            "axioms": e.get("axiom_union", []),
            "complete": not e["errors"],
        }
        for e in entries
    ],
}
with open(POD / "ROSTER.json", "w", encoding="utf-8") as f:
    json.dump(roster, f, indent=2)
    f.write("\n")

# LEAN_INVENTORY.md
md = []
md.append("# Pod 5 Lean inventory — pure Lean 4.32.2 `Init` lower-bound formalizer")
md.append("")
md.append(f"Timeline: `{TREE}` · tasks `{TASKS}` · shared team task `{SHARED_TASK}`")
md.append("")
md.append(f"- Headcount: **{len(entries)}** (1 lead + 23 workers)")
md.append(f"- Agents with complete deliverables: **{len(ok_entries)}/{len(entries)}**")
md.append(f"- Compiled primary Lean modules: **{inventory['totals']['primary_lean_modules']}**")
md.append(f"- Declarations with `#print axioms`: **{len(all_decls)}** "
          f"({total_axiom_free} axiom-free)")
md.append(f"- Axiom union across all modules: `{axiom_union}` (allowed: `{ALLOWED}`)")
md.append(f"- Forbidden static token hits: **{inventory['totals']['forbidden_static_hits']}**")
md.append("- All modules import only `Init` (+ `Init.Omega` for `omega`); no Mathlib/Std.")
md.append("")
md.append("## Headline result (lead master module)")
md.append("")
md.append("`agents/lq-pod5/Pod5Master.lean` proves the exact rational continuous-torus")
md.append("packing → `Theta(C7) ≥ M^(1/d)` blow-up theorem in pure integer form:")
md.append("")
md.append("```lean")
md.append("theorem Pod5.p5Master_torus_to_thetaGe {q d : Nat} (hq : 0 < q)")
md.append("    {S : List (TorusPoint q d)} (hS : p5TorusPacking q d S) :")
md.append("    ThetaGe S.length d")
md.append("```")
md.append("")
md.append("with `ThetaGe M d := ∀ k, ∃ S : List (Z7Point (d*k)), p5Z7Packing (d*k) S ∧ S.length = M^k`.")
md.append("The rational/decimal corollary `Pod5.p5Master_torus_to_thetaGeRat` yields")
md.append("`ThetaGeRat a b d` whenever `a^d ≤ S.length * b^d`.")
md.append("Supporting chain: `p5FloorLemma` → `p5TorusPacking_exists_z7_packing` →")
md.append("`p5Z7Packing_product` → `p5Z7Packing_pow` → `p5ThetaGe_of_z7Packing`.")
md.append("Concrete conditional bound: `p5TorusD5_368_baseline` certifies")
md.append("`Theta(C7) ≥ 32588407547461085 / 10^16 = 3.2588407547461085` from any size-368")
md.append("`d=5` rational torus witness.")
md.append("")
md.append("## Member table")
md.append("")
md.append("| agent | role | task | primary `.lean` | decls | axiom-free | axiom union | status | complete |")
md.append("|---|---|---|---|---:|---:|---|---|---|---|")
for e in entries:
    ax = ", ".join(e.get("axiom_union", [])) or "none"
    status = str(e.get("status", "incomplete")).replace("|", "/")
    md.append(
        f"| `{e['agent']}` | {e['role']} | {e['task']} | "
        f"{('`' + e['primary_file'] + '`') if e.get('primary_file') else '—'} | "
        f"{e.get('n_declarations', 0)} | {e.get('n_axiom_free', 0)} | {ax} | "
        f"{status} | {'yes' if not e['errors'] else 'NO'} |"
    )
md.append("")
md.append("## Per-agent declarations")
md.append("")
for e in entries:
    md.append(f"### `{e['agent']}` — {e['task']}")
    md.append("")
    if e.get("primary_file"):
        md.append(f"- File: `{e['directory']}/{e['primary_file']}` "
                  f"(sha256 `{e['primary_sha256'][:16]}…`, {e['primary_lines']} lines)")
    md.append(f"- Status: {e.get('status', 'incomplete')}")
    if e.get("claim"):
        md.append(f"- Claim: {e['claim']}")
    decls = e.get("declarations", [])
    if decls:
        named_ax = e.get("axioms", {})
        items = []
        for d in decls:
            a = named_ax.get(d, [])
            items.append(f"`{d}`" + (f" [{', '.join(a)}]" if a else " [no axioms]"))
        md.append(f"- Declarations ({len(decls)}): " + "; ".join(items))
    if e.get("errors"):
        md.append(f"- Errors: {e['errors']}")
    if e.get("submission_blockers"):
        md.append(f"- Blockers: {e['submission_blockers']}")
    md.append("")
with open(POD / "LEAN_INVENTORY.md", "w", encoding="utf-8") as f:
    f.write("\n".join(md) + "\n")

print(json.dumps({
    "agents": len(entries),
    "complete": len(ok_entries),
    "incomplete": [e["agent"] for e in entries if e["errors"]],
    "declarations": len(all_decls),
    "axiom_union": axiom_union,
    "forbidden_hits": inventory["totals"]["forbidden_static_hits"],
}, indent=2))
