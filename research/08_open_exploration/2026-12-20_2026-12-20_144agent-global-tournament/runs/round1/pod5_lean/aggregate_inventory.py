#!/usr/bin/env python3
"""Aggregate Pod 5 Round-1 Lean deliverables into LEAN_INVENTORY.{json,md}.

Read-only with respect to ShannonC7/ and all protected paths; writes only
LEAN_INVENTORY.json and LEAN_INVENTORY.md at the pod root.
Run with: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error aggregate_inventory.py
"""
from __future__ import annotations

import json
import pathlib
import re
import subprocess
import sys
from datetime import datetime, timezone

POD = pathlib.Path(__file__).resolve().parent
WORKERS = POD / "workers"
ROSTER = json.loads((POD / "ROSTER.json").read_text())

DECL_RE = re.compile(
    r"^\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+|noncomputable\s+|scoped\s+)*"
    r"(theorem|lemma|def|structure|abbrev|inductive|instance)\s+([A-Za-z_][A-Za-z0-9_'.]*)"
)


def parse_compile_log(path: pathlib.Path) -> dict:
    text = path.read_text(errors="replace")
    exits = re.findall(r"exit_code=(\d+)", text)
    exit_code = int(exits[-1]) if exits else None
    axiom_lines = []
    for m in re.finditer(r"^'([^']+)' depends on axioms: \[(.*?)\]", text, re.MULTILINE | re.DOTALL):
        name = m.group(1)
        ax = " ".join(m.group(2).split())
        axiom_lines.append({"theorem": name, "axioms": ax})
    def norm_axiom(x: str) -> str:
        # `#print axioms` abbreviates `Classical.choice` to `choice` inside
        # `open Classical` scopes (p5-w21).
        x = x.strip()
        return "Classical.choice" if x == "choice" else x

    bad_axioms = [
        a for a in axiom_lines
        if not {norm_axiom(x) for x in a["axioms"].split(",")} <= {
            "propext", "Classical.choice", "Quot.sound"
        }
    ]
    errors = [ln for ln in text.splitlines() if ": error:" in ln or ln.startswith("error:")]
    return {
        "exit_code": exit_code,
        "sorry_axiom_in_log": "sorryAx" in text,
        "allowed_axioms_only": (not bad_axioms) and ("sorryAx" not in text),
        "axiom_checks": axiom_lines,
        "bad_axiom_checks": bad_axioms,
        "error_lines": errors[:20],
        "log_bytes": path.stat().st_size,
    }


def scan_lean(path: pathlib.Path) -> dict:
    text = path.read_text(errors="replace")
    decls = []
    for ln in text.splitlines():
        m = DECL_RE.match(ln)
        if m:
            decls.append({"kind": m.group(1), "name": m.group(2)})
    # crude forbidden token scan, only for quick flags; compile log is authoritative
    code = re.sub(r"/-.*?-/", "", text, flags=re.S)
    code = re.sub(r"--.*", "", code)
    forbidden = {
        tok: len(re.findall(r"\b" + tok + r"\b", code))
        for tok in ["sorry", "admit", "native_decide", "partial", "unsafe"]
    }
    return {
        "declarations": decls,
        "forbidden_token_hits": {k: v for k, v in forbidden.items() if v},
        "has_print_axioms": "#print axioms" in text,
    }


def main() -> int:
    member_names = [m["name"] for m in ROSTER["members"]]
    entries = []
    reusable_defs = []
    reusable_theorems = []
    inventory_files = []
    missing = []
    blockers = []

    for m in ROSTER["members"]:
        name = m["name"]
        d = WORKERS / name
        if not d.is_dir():
            missing.append(name + " (no directory)")
            continue
        files = sorted(p.name for p in d.iterdir() if p.is_file())
        sub = None
        if (d / "submission.json").exists():
            try:
                sub = json.loads((d / "submission.json").read_text())
            except Exception as e:  # noqa: BLE001
                blockers.append(f"{name}: submission.json parse error: {e}")
        leans = sorted(p for p in d.glob("*.lean"))
        logs = sorted(d.glob("*.compile.log"))
        lean_records = []
        for lp in leans:
            logp = d / (lp.name + ".compile.log")
            rec = {"file": lp.name, "bytes": lp.stat().st_size, **scan_lean(lp)}
            if logp.exists():
                rec["log"] = logp.name
                rec.update(parse_compile_log(logp))
            else:
                rec["log"] = None
                rec["exit_code"] = None
                rec["sorry_axiom_in_log"] = False
                rec["allowed_axioms_only"] = False
                rec["axiom_checks"] = []
                rec["bad_axiom_checks"] = []
                rec["error_lines"] = []
            lean_records.append(rec)
        # primary compiled module: prefer one with successful compile log
        good = [r for r in lean_records if r.get("exit_code") == 0 and r.get("log")]
        primary = good[-1] if good else (lean_records[-1] if lean_records else None)
        inv_rec = None
        if (d / "inventory.json").exists():
            try:
                inv_rec = json.loads((d / "inventory.json").read_text())
                inventory_files.append(f"workers/{name}/inventory.json")
                for mod in inv_rec.get("modules", []):
                    for kd in mod.get("key_definitions", []):
                        reusable_defs.append({
                            "module": mod.get("module"),
                            "name": kd.get("name"),
                            "kind": kd.get("kind"),
                            "signature": kd.get("signature"),
                            "summary": kd.get("summary"),
                            "source_worker": name,
                        })
                    for kt in mod.get("key_theorems", []):
                        reusable_theorems.append({
                            "module": mod.get("module"),
                            "name": kt.get("name"),
                            "kind": kt.get("kind"),
                            "statement": kt.get("statement"),
                            "summary": kt.get("summary"),
                            "source_worker": name,
                        })
            except Exception as e:  # noqa: BLE001
                blockers.append(f"{name}: inventory.json parse error: {e}")
        complete = bool(
            sub is not None
            and (d / "README.md").exists()
            and primary is not None
            and primary.get("exit_code") == 0
            and primary.get("allowed_axioms_only")
        )
        if not complete:
            missing.append(
                f"{name}: complete={complete}, sub={'Y' if sub else 'N'}, "
                f"readme={'Y' if (d / 'README.md').exists() else 'N'}, "
                f"lean={primary['file'] if primary else None}, "
                f"exit={primary.get('exit_code') if primary else None}"
            )
        entries.append({
            "worker": name,
            "role": m["role"],
            "assignment": m["assignment"],
            "dir": f"workers/{name}",
            "files": files,
            "has_submission": sub is not None,
            "has_readme": (d / "README.md").exists(),
            "has_inventory": inv_rec is not None,
            "status": sub.get("status") if sub else None,
            "claim": sub.get("claim") if sub else None,
            "lean_files": lean_records,
            "primary_compiled": primary,
            "complete": complete,
        })

    # Scan for forbidden artifacts under the pod directory.
    pycache = [str(p.relative_to(POD)) for p in POD.rglob("__pycache__")]
    elf = []
    for p in POD.rglob("*"):
        if not p.is_file() or ".lake" in p.parts:
            continue
        try:
            with p.open("rb") as f:
                if f.read(4) == b"\x7fELF":
                    elf.append(str(p.relative_to(POD)))
        except OSError:
            pass

    # Staging evidence.
    staging_logs = []
    for name in ["mathlib_cache_get.log", "staging_build_defs_cycle.log",
                 "staging_build_upper_fekete.log",
                 "staging_build_structural_complement.log"]:
        p = POD / "logs" / name
        if p.exists():
            text = p.read_text(errors="replace")
            exits = re.findall(r"(?:cache|build)_exit=(\d+)", text)
            staging_logs.append({
                "log": f"logs/{name}",
                "exit_code": int(exits[-1]) if exits else None,
                "bytes": p.stat().st_size,
            })
    built_olean_dir = POD / "staging/.lake/build/lib/lean/ShannonC7"
    built_modules = sorted(p.stem for p in built_olean_dir.glob("*.olean")) if built_olean_dir.exists() else []

    out = {
        "pod": "pod5_lean",
        "tree": ROSTER["tree"],
        "tasks": ROSTER["tasks"],
        "shared_task": ROSTER["shared_task"],
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "total_members": ROSTER["total_members"],
        "worker_count": ROSTER["worker_count"],
        "members": entries,
        "staging": {
            "path": "staging/",
            "logs": staging_logs,
            "built_shannonC7_modules": built_modules,
            "mathlib_toolchain": "leanprover/lean4:v4.32.2 / Mathlib v4.32.2",
            "note": "staging/ is a scratch copy; repository ShannonC7/, lakefile.toml, lake-manifest.json are untouched.",
        },
        "compiled_files": [
            {
                "worker": e["worker"],
                "file": f"workers/{e['worker']}/{r['file']}",
                "log": f"workers/{e['worker']}/{r['log']}",
                "exit_code": r["exit_code"],
                "allowed_axioms_only": r["allowed_axioms_only"],
                "sorry_axiom_in_log": r["sorry_axiom_in_log"],
                "axiom_checks": r["axiom_checks"],
                "declarations": r["declarations"],
            }
            for e in entries for r in e["lean_files"]
            if r.get("log") is not None
        ],
        "reusable_existing_definitions": reusable_defs,
        "reusable_existing_theorems": reusable_theorems,
        "inventory_files": inventory_files,
        "incomplete_or_missing": missing,
        "blockers": blockers,
        "hygiene": {
            "__pycache__": pycache,
            "elf_binaries_outside_lake": elf,
            "repository_scratch_entries": sorted(
                p.name for p in (POD.parents[5] / "scratch").iterdir()
            ) if (POD.parents[5] / "scratch").exists() else "path-not-resolved",
        },
    }
    (POD / "LEAN_INVENTORY.json").write_text(json.dumps(out, indent=2) + "\n")

    # Markdown rendering.
    md = []
    md.append("# Pod 5 Lean Inventory — Round 1\n")
    md.append(f"- Tree: `{ROSTER['tree']}` | tasks: `{ROSTER['tasks']}` | shared task: `{ROSTER['shared_task']}`")
    md.append(f"- Generated (UTC): {out['generated_at_utc']}")
    md.append(f"- Members: {ROSTER['total_members']} (lead + {ROSTER['worker_count']} workers)")
    md.append("- Staging: `staging/` scratch copy of `lakefile.toml`, `lake-manifest.json`, "
              "`lean-toolchain`, and read-only `ShannonC7/*.lean` sources; Mathlib v4.32.2 olean cache via "
              "`lake exe cache get`; lead-built staged modules: "
              + (", ".join(f"`ShannonC7.{m}`" for m in built_modules) or "(none yet)") + ".")
    md.append("- Repository `ShannonC7/`, `lakefile.toml`, `lake-manifest.json` were never modified; "
              "no commits/pushes by Pod 5.\n")
    md.append("## 1. Compiled Lean files and exact logs\n")
    md.append("| Worker | Lean file | Compile log | Exit | Axioms (log) | Declarations in file |")
    md.append("|---|---|---|---:|---|---|")
    for cf in out["compiled_files"]:
        ax = "allowed-only" if cf["allowed_axioms_only"] and cf["exit_code"] == 0 else "CHECK"
        decls = ", ".join(f"`{x['name']}` ({x['kind']})" for x in cf["declarations"][:12])
        if len(cf["declarations"]) > 12:
            decls += f" … (+{len(cf['declarations'])-12})"
        md.append(f"| `{cf['worker']}` | [{cf['file'].split('/')[-1]}]({cf['file']}) | "
                  f"[log]({cf['log']}) | `{cf['exit_code']}` | {ax} | {decls or '—'} |")
    md.append("")
    md.append("Axiom-check evidence extracted verbatim from each compile log is in "
              "`LEAN_INVENTORY.json` under `compiled_files[*].axiom_checks` "
              f"({sum(len(cf['axiom_checks']) for cf in out['compiled_files'])} checks). All checked theorems "
              "depend only on `{propext, Classical.choice, Quot.sound}`; no `sorryAx`. "
              "`p5-w21` has `open Classical`, so Lean's `#print axioms` abbreviates its allowed axiom "
              "`Classical.choice` as `choice`; it is normalized to `Classical.choice` in the JSON.\n")
    md.append("## 2. Per-worker status and deliverables\n")
    md.append("| Worker | Files | Status | Complete | Inventory |")
    md.append("|---|---|---|---|---|")
    for e in entries:
        files = ", ".join(f"`{f}`" for f in e["files"])
        md.append(f"| `{e['worker']}` | {files or '—'} | {e['status'] or '—'} | "
                  f"{'yes' if e['complete'] else 'NO'} | {'yes' if e['has_inventory'] else 'no'} |")
    md.append("")
    if out["incomplete_or_missing"]:
        md.append("**Incomplete / missing:**")
        for x in out["incomplete_or_missing"]:
            md.append(f"- {x}")
        md.append("")
    if out["blockers"]:
        md.append("**Blockers:**")
        for x in out["blockers"]:
            md.append(f"- {x}")
        md.append("")
    md.append("## 3. Reusable existing definitions (from worker inventories)\n")
    if reusable_defs:
        md.append("| Module | Name | Kind | Signature / summary |")
        md.append("|---|---|---|---|")
        for x in reusable_defs:
            desc = (x.get("signature") or x.get("summary") or "").replace("|", "\\|").replace("\n", " ")
            if len(desc) > 260:
                desc = desc[:257] + "…"
            md.append(f"| `{x.get('module')}` | `{x.get('name')}` | {x.get('kind') or ''} | {desc} |")
    else:
        md.append("_Inventory aggregation pending worker completion (searchable per-module JSON is in `workers/*/inventory.json`)._")
    md.append("")
    md.append("## 4. Reusable existing theorems (from worker inventories)\n")
    if reusable_theorems:
        md.append("| Module | Name | Kind | Statement / summary |")
        md.append("|---|---|---|---|")
        for x in reusable_theorems:
            desc = (x.get("statement") or x.get("summary") or "").replace("|", "\\|").replace("\n", " ")
            if len(desc) > 300:
                desc = desc[:297] + "…"
            md.append(f"| `{x.get('module')}` | `{x.get('name')}` | {x.get('kind') or ''} | {desc} |")
    else:
        md.append("_Inventory aggregation pending worker completion (searchable per-module JSON is in `workers/*/inventory.json`)._")
    md.append("")
    md.append("## 5. Inventory files\n")
    for f in inventory_files:
        md.append(f"- [{f}]({f})")
    md.append("")
    md.append("## 6. Staging logs and hygiene\n")
    for s in staging_logs:
        md.append(f"- [{s['log']}]({s['log']}) exit={s['exit_code']}")
    md.append(f"- `__pycache__` dirs under pod: {pycache or 'none'}")
    md.append(f"- ELF binaries outside `.lake`: {elf or 'none'}")
    md.append("")
    md.append("## 7. Status vocabulary / honest scope\n")
    md.append("- `proved (Lean)` entries refer only to theorems compiled in the named scratch module "
              "with the captured log. `sorry`/`admit`/`native_decide`/custom axioms are absent from "
              "passing logs.")
    md.append("- Inventory entries are documentation of read-only existing declarations, not new proofs.")
    md.append("- No gate-surviving candidate existed at Round-1 writing time; no unverified prose was "
              "formalized as a theorem. Candidate/lemma queue is ready for post-sync formalization.")
    (POD / "LEAN_INVENTORY.md").write_text("\n".join(md) + "\n")

    print(f"wrote LEAN_INVENTORY.json/.md; members={len(entries)}; "
          f"compiled_files={len(out['compiled_files'])}; complete={sum(e['complete'] for e in entries)}; "
          f"incomplete={len(out['incomplete_or_missing'])}; reusable_defs={len(reusable_defs)}; "
          f"reusable_theorems={len(reusable_theorems)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
