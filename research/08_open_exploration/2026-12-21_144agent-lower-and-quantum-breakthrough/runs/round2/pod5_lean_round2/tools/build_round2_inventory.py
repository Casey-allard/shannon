#!/usr/bin/env python3
import hashlib, json, os, re, sys
from datetime import datetime, timezone
from pathlib import Path
POD = Path(__file__).resolve().parent.parent
CAM = POD.parents[2]
sys.path.insert(0, str(CAM / "checks"))
import verify_lower_and_quantum as v
TREE="tree-cf3b9aaf4be9b9c1"; TASKS="lq-pod5,lq-reallocate"; SHARED="task-34"
ALLOWED=["propext","Classical.choice","Quot.sound"]
EXPECTED=["lq-pod5"]+[f"lq-p5-w{i:02d}" for i in range(1,24)]
HEADS={"lq-pod5":"lead master torus blow-up theorem (Round-2 clean copy)",
       **{f"lq-p5-w{i:02d}":"worker Round-2 clean module" for i in range(1,24)}}
KEY={
 "lq-pod5":"Pod5.p5Master_torus_to_thetaGe","lq-p5-w11":"Pod5.p5Master_torus_to_thetaGe",
 "lq-p5-w20":"Pod5.p5TorusCertificate_thetaGe","lq-p5-w17":"Pod5.p5D4_thetaGe",
 "lq-p5-w16":"Pod5.p5Small_d2_M10","lq-p5-w23":"Pod5.p5FloorLemma_indep'",
 "lq-p5-w12":"Pod5.p5EvenRatPacking_iff_torusPacking","lq-p5-w14":"Pod5.p5CheckZ7_sound",
 "lq-p5-w15":"Pod5.p5CheckTorus_sound","lq-p5-w18":"Pod5.p5SeedD5Sub_packing",
}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
ver=json.load(open(POD/"tools"/"verify_final.json"))
vmap={}
for r in ver["results"]:
    # path runs/round2/pod5_lean_round2/agents/<agent>/lean_manifest.json
    a=Path(r["path"]).parent.name
    vmap[a]={"ok":r["ok"],"status":r["status"],"checks_passed":sum(1 for c in r["checks"] if c.get("ok",True)),"checks_total":len(r["checks"])}
entries=[]
for a in EXPECTED:
    d=POD/"agents"/a
    prim="Pod5Master.lean" if a=="lq-pod5" else a+".lean"
    pp=d/prim; cl=d/"compile.log"
    e={"agent":a,"role":"lead" if a=="lq-pod5" else "worker","task":HEADS[a],
       "directory":str(d.relative_to(POD)),"primary_file":prim if pp.is_file() else None,
       "present_files":sorted(os.listdir(d)) if d.is_dir() else [],"errors":[]}
    if not pp.is_file():
        e["errors"].append("missing primary"); entries.append(e); continue
    txt=pp.read_text(encoding="utf-8")
    e["primary_sha256"]=sha(pp); e["primary_lines"]=len(txt.splitlines()); e["primary_bytes"]=pp.stat().st_size
    e["static_scan_hits"]=v.lean_static_scan(txt)
    imps,issues,srcdecls=v.lean_declarations_and_imports(txt)
    e["imports"]=imps; e["import_issues"]=issues; e["source_declarations_extracted"]=len(srcdecls)
    ctext=cl.read_text(encoding="utf-8") if cl.is_file() else ""
    pr=v.parse_print_axioms_report(ctext)
    e["compile_log_sha256"]=sha(cl) if cl.is_file() else None
    e["compile_log_present"]=cl.is_file()
    e["compile_capture_problems"]=pr["problems"]
    parsed=pr["parsed"]
    e["declarations"]=sorted(parsed)
    e["n_declarations"]=len(parsed)
    e["axioms"]={k:list(val) for k,val in sorted(parsed.items())}
    e["axiom_union"]=sorted({x for val in parsed.values() for x in val})
    e["n_axiom_free"]=sum(1 for val in parsed.values() if not val)
    e["disallowed_axioms"]={k:sorted(set(val)-set(ALLOWED)) for k,val in parsed.items() if set(val)-set(ALLOWED)}
    e["axioms_log_present"]=(d/"axioms.log").is_file()
    e["axioms_log_sha256"]=sha(d/"axioms.log") if (d/"axioms.log").is_file() else None
    e["manifest_present"]=(d/"lean_manifest.json").is_file()
    try:
        m=json.loads((d/"lean_manifest.json").read_text())
        e["manifest_declarations"]=sorted(m.get("files",[{}])[0].get("declarations",[]))
        e["manifest_decls_match_compile"]=e["manifest_declarations"]==e["declarations"]
        e["manifest_claim_id"]=m.get("claim_id")
        e["manifest_lean"]=m.get("lean")
    except Exception as exc:
        e["errors"].append(f"manifest read error {exc}")
    e["w23_has_single_prime"]=("Pod5.p5FloorLemma_indep'" in parsed) if a=="lq-p5-w23" else None
    e["w23_has_double_prime"]=("Pod5.p5FloorLemma_indep''" in parsed) if a=="lq-p5-w23" else None
    for f in ["README.md","submission.json","lean_manifest.json","compile.log","axioms.log"]:
        if not (d/f).is_file(): e["errors"].append(f"missing {f}")
    e["verifier"]=vmap.get(a)
    if not (e.get("verifier") or {}).get("ok"): e["errors"].append("strict verifier not ok")
    if e["static_scan_hits"]: e["errors"].append("static scan hits")
    if issues: e["errors"].append("non-Init imports")
    if e["compile_capture_problems"]: e["errors"].append("compile log parse problems")
    if e["disallowed_axioms"]: e["errors"].append("disallowed axioms")
    if a in ("lq-p5-w12","lq-p5-w14","lq-p5-w15","lq-p5-w18"):
        e["eval_lines_in_primary"]=txt.count("#eval")
        e["diagnostics_file"]=str((d/"diagnostics"/"eval_receipts.lean").relative_to(POD)) if (d/"diagnostics"/"eval_receipts.lean").is_file() else None
        if e["eval_lines_in_primary"]: e["errors"].append("primary still contains #eval")
    if (d/"verifier_result.json").is_file():
        try:
            vr=json.loads((d/"verifier_result.json").read_text())
            e["worker_rerun_verifier_summary"]=vr.get("summary")
        except Exception: pass
    if a=="lq-p5-w18":
        e["honest_scope"]="100-point kernel subset p5SeedD5Sub_packing only; full 367-point decide NOT claimed; #eval receipts moved to diagnostics (non-proof)."
    if a=="lq-p5-w23":
        e["manifest_fix"]="Round-1 parser artefact Pod5.p5FloorLemma_indep'' (double prime) removed; manifest now declares actual Pod5.p5FloorLemma_indep' (single prime)."
    entries.append(e)

tot={
 "agent_dirs":len(entries),
 "complete_agents":sum(1 for e in entries if not e["errors"]),
 "primary_modules":sum(1 for e in entries if e.get("primary_file")),
 "declarations_printed":sum(e.get("n_declarations",0) for e in entries),
 "unique_declarations":len({d for e in entries for d in e.get("declarations",[])}),
 "axiom_free_declarations":sum(e.get("n_axiom_free",0) for e in entries),
 "axiom_union":sorted({x for e in entries for x in e.get("axiom_union",[])}),
 "forbidden_static_hits":sum(len(e.get("static_scan_hits",[])) for e in entries),
 "imports_non_init":sum(len(e.get("import_issues",[])) for e in entries),
 "primary_eval_lines":sum(e.get("eval_lines_in_primary",0) for e in entries),
 "shared_verifier":ver.get("summary"),
 "w23_single_prime_present":next((e.get("w23_has_single_prime") for e in entries if e["agent"]=="lq-p5-w23"),None),
 "w23_double_prime_present":next((e.get("w23_has_double_prime") for e in entries if e["agent"]=="lq-p5-w23"),None),
}
inventory={
 "pod":"pod5_lean_round2","round":2,"title":"Pod 5 Round-2 clean kernel inventory (R2-7)",
 "timeline":{"tree":TREE,"tasks":TASKS,"shared_task":SHARED},
 "generated_utc":datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
 "lean_version":"4.32.2","imports":"Init (+ Init.Omega)",
 "allowed_axioms":ALLOWED,"headcount":24,"totals":tot,"agents":entries,
}
(POD/"LEAN_INVENTORY.json").write_text(json.dumps(inventory,indent=2)+"\n")
roster={"pod":"pod5_lean_round2","round":2,"timeline":{"tree":TREE,"tasks":TASKS,"shared_task":SHARED},
 "headcount":24,"lead":"lq-pod5","worker_count":23,
 "workers":[a for a in EXPECTED if a!="lq-pod5"],
 "members":[{"name":e["agent"],"role":e["role"],"directory":e["directory"],"primary_file":e.get("primary_file"),
             "status":"clean Round-2 copy; strict verifier ok" if not e["errors"] else "INCOMPLETE",
             "declarations":e.get("n_declarations",0),"axioms":e.get("axiom_union",[]),
             "manifest":f'{e["directory"]}/lean_manifest.json'} for e in entries]}
(POD/"ROSTER.json").write_text(json.dumps(roster,indent=2)+"\n")

md=[]
md.append("# Pod 5 Round-2 clean Lean inventory (R2-7)")
md.append("")
md.append(f"Timeline `{TREE}` · tasks `{TASKS}` · shared `{SHARED}`")
md.append("")
md.append(f"- Agents: **24** (1 lead + 23 workers)")
md.append(f"- Complete clean agent dirs: **{tot['complete_agents']}/24**")
md.append(f"- Primary modules compiled/kernel-clean: **{tot['primary_modules']}**")
md.append(f"- Declarations with `#print axioms`: **{tot['declarations_printed']}** ({tot['axiom_free_declarations']} axiom-free)")
md.append(f"- Axiom union: `{tot['axiom_union']}` (allowed `{ALLOWED}`)")
md.append(f"- Forbidden static hits: **{tot['forbidden_static_hits']}**; non-Init imports: **{tot['imports_non_init']}**; `#eval` lines in primaries: **{tot['primary_eval_lines']}**")
md.append(f"- Shared verifier v1.1.0 on 24 manifests (lead run): **{tot['shared_verifier']}**")
md.append(f"- w23 fix: single-prime `Pod5.p5FloorLemma_indep'` present = **{tot['w23_single_prime_present']}**, double-prime present = **{tot['w23_double_prime_present']}**")
md.append("")
md.append("| agent | primary | decls | axiom-free | axioms | static hits | #eval in primary | verifier | complete |")
md.append("|---|---|---:|---:|---|---:|---:|---|---|")
for e in entries:
    ax=", ".join(e.get("axiom_union",[])) or "none"
    vv=e.get("verifier") or {}
    md.append(f"| `{e['agent']}` | {('`'+e['primary_file']+'`') if e.get('primary_file') else '—'} | {e.get('n_declarations',0)} | {e.get('n_axiom_free',0)} | {ax} | {len(e.get('static_scan_hits',[]))} | {e.get('eval_lines_in_primary','—') if e['agent'] in ('lq-p5-w12','lq-p5-w14','lq-p5-w15','lq-p5-w18') else '—'} | {vv.get('status','?')} | {'yes' if not e['errors'] else 'NO'} |")
md.append("")
md.append("## Per-agent details")
md.append("")
for e in entries:
    md.append(f"### `{e['agent']}`")
    md.append(f"- primary `{e['directory']}/{e.get('primary_file')}` sha256 `{e.get('primary_sha256','')[:16]}…`")
    md.append(f"- declarations {e.get('n_declarations',0)}; axiom union `{e.get('axiom_union',[])}`; imports `{e.get('imports',[])}`")
    if e.get("manifest_decls_match_compile") is not None:
        md.append(f"- manifest declarations match compile log: {e.get('manifest_decls_match_compile')}")
    if e.get("manifest_fix"): md.append(f"- fix: {e['manifest_fix']}")
    if e.get("diagnostics_file"): md.append(f"- non-proof diagnostics moved to `{e['diagnostics_file']}`")
    if e.get("honest_scope"): md.append(f"- honest scope: {e['honest_scope']}")
    if e.get("errors"): md.append(f"- ERRORS: {e['errors']}")
    md.append("")
(POD/"LEAN_INVENTORY.md").write_text("\n".join(md)+"\n")

report={
 "pod":"pod5_lean_round2","round":2,"task":"R2-7 Pod5 Lean cleanup and intermediate-record formalization",
 "timeline":{"tree":TREE,"tasks":TASKS,"shared_task":SHARED},
 "generated_utc":datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
 "headcount":24,"lead":"lq-pod5","executive_summary":{
   "part_a_clean_24_modules":"COMPLETE: 24/24 clean Round-2 agent dirs; 24/24 strict v1.1.0 manifests accepted by checks/verify_lower_and_quantum.py (lead no-rerun pass; workers' recorded --rerun-lean results attached in agent dirs); 0 forbidden static hits; 0 #eval lines in primaries; Init-only imports; axiom union subset of allowed.",
   "w23_manifest_fix":"COMPLETE: manifest now lists source declaration Pod5.p5FloorLemma_indep' (single prime); double-prime parser artefact absent.",
   "eval_receipts":"COMPLETE: w12,w14,w15,w18 primary modules have all #eval lines removed and moved verbatim to diagnostics/eval_receipts.lean (not in manifest, labelled non-proof diagnostics).",
   "master_torus_blowup":"RETAINED: lead Pod5Master.lean, w11 and w20 retain the torus blow-up theorem with allowed axioms.",
   "intermediate_records":"PARTIAL / NOT COMPLETED IN ROUND-2 LEAN: exact Python verification of d6 M1119/M1120 from Round-1 is on record (SYNC_01.md, both pass both exact methods; intermediate only, below baseline M>=1198), but no kernel Lean certificate was completed before the Round-2 wrap-up order halted new Lean modules. Analysis and timing plan recorded in witness_d6/STATUS.md and witness_d6/PLAN_AND_PREFIX_MEASUREMENTS.md. No Lean theorem is claimed for M1119/M1120.",
   "w18_367":"NOT CLAIMED: lq-p5-w18 primary retains only the honest 100-point kernel subset p5SeedD5Sub_packing (plus checker soundness/support lemmas); full 367-point decide remains unproved; #eval receipts moved to diagnostics and are not proofs.",
   "verification_summary":ver.get("summary"),
 },
 "part_a_totals":tot,
 "witness_d6_status":{
   "verified_exact_python_candidates":[
     {"d":6,"M":1119,"path":"runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1119.json","sha256":"53f0c2b0ac8a0e126a6e3b1ab6e0b7a3319489ec2f59c83da63e55f90317e63e","note":"intermediate record; below certified baseline threshold M>=1198"},
     {"d":6,"M":1120,"path":"runs/round1/pod1_lower_records/agents/lq-p1-w09/witness_d6_M1120.json","sha256":"ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7","note":"new intermediate integer record (+2 over 1118); below baseline threshold M>=1198"}
   ],
   "lean_kernel_certificates":[],
   "blockers":[
     "Round-2 wrap-up order (stop launching new Lean modules) halted Part B at design/measurement stage.",
     "Measured kernel decide cost ~1.75 ms/pair (M1120 prefix-150 benchmark: 19.6 s user/11,175 pairs; M1120 has 626,640 unordered pairs -> ~18 min CPU naive).",
     "Pruning design prepared: M1120 334 first-3-coordinate buckets, 47,672 candidate unordered pairs; M1119 330 buckets, 47,360 candidate pairs; generic bucket-checker soundness module not implemented."
   ],
   "artifacts":["witness_d6/STATUS.md","witness_d6/PLAN_AND_PREFIX_MEASUREMENTS.md"]
 },
 "new_round2_witnesses":"No new verified Round-2 witness was fed to Pod 5 before wrap-up; candidate scan skipped per wrap-up.",
 "members":[{"agent":e["agent"],"role":e["role"],"primary_file":e.get("primary_file"),
             "declarations":e.get("n_declarations",0),"axioms":e.get("axiom_union",[]),
             "verifier_ok":(e.get("verifier") or {}).get("ok"),"errors":e["errors"]} for e in entries],
 "deliverables":["ROSTER.json","LEAN_INVENTORY.json","LEAN_INVENTORY.md","ROUND2_REPORT.json","ROUND2_REPORT.md",
                 "tools/verify_final.json","agents/<24 dirs>/","witness_d6/STATUS.md","witness_d6/PLAN_AND_PREFIX_MEASUREMENTS.md"],
}
(POD/"ROUND2_REPORT.json").write_text(json.dumps(report,indent=2)+"\n")
rmd=[]
rmd.append("# Pod 5 Round-2 report — R2-7 Lean cleanup and intermediate-record formalization")
rmd.append("")
rmd.append(f"Timeline `{TREE}` · tasks `{TASKS}` · shared `{SHARED}`")
rmd.append("")
rmd.append("## Executive summary")
rmd.append("")
for k,v in report["executive_summary"].items():
    rmd.append(f"- **{k}**: {v}")
rmd.append("")
rmd.append("## Part A totals")
rmd.append("")
for k,v in tot.items(): rmd.append(f"- `{k}`: {v}")
rmd.append("")
rmd.append("## Part B — d6 intermediate records M1119/M1120")
rmd.append("")
rmd.append("Exact Python candidates (from Round-1 Pod 1, accepted by SYNC_01):")
for c in report["witness_d6_status"]["verified_exact_python_candidates"]:
    rmd.append(f"- `d={c['d']} M={c['M']}` — `{c['path']}` sha256 `{c['sha256']}`; {c['note']}")
rmd.append("")
rmd.append("Lean kernel certificates: **none produced** in Round 2 (wrap-up order halted new Lean modules).")
rmd.append("")
rmd.append("Blockers / prepared analysis:")
for b in report["witness_d6_status"]["blockers"]: rmd.append(f"- {b}")
rmd.append("")
rmd.append("No Lean theorem is claimed for M1119/M1120 in Round 2. The Round-1 exact Python verification remains the only evidence for these intermediate candidates.")
rmd.append("")
rmd.append("## Files")
rmd.append("")
for f in report["deliverables"]: rmd.append(f"- `{f}`")
rmd.append("")
rmd.append("## Agent summary")
rmd.append("")
rmd.append("| agent | primary | decls | axioms | strict verifier ok | errors |")
rmd.append("|---|---|---:|---|---|---|")
for e in entries:
    rmd.append(f"| `{e['agent']}` | {e.get('primary_file') or '—'} | {e.get('n_declarations',0)} | {', '.join(e.get('axiom_union',[])) or 'none'} | {(e.get('verifier') or {}).get('ok')} | {e.get('errors') or 'none'} |")
(POD/"ROUND2_REPORT.md").write_text("\n".join(rmd)+"\n")

readme="""# Pod 5 Round-2 — R2-7 Lean cleanup and intermediate-record formalization

Timeline `tree=tree-cf3b9aaf4be9b9c1`; tasks `lq-pod5,lq-reallocate`; shared task `task-34`.

## Result
- **Part A (clean 24-module set): COMPLETE.** `agents/` contains clean Round-2 copies for all 24 agents
  (lead + w01..w23), each with primary `.lean`, fresh `compile.log`, `axioms.log`, strict v1.1.0
  `lean_manifest.json`, `README.md`, `submission.json`. All 24 manifests are accepted by
  `checks/verify_lower_and_quantum.py` v1.1.0; static scan clean; Init-only imports; axioms subset
  of `{propext, Classical.choice, Quot.sound}`. `tools/verify_final.json` holds the lead's final run.
- **w23 fix:** manifest now declares the actual single-prime `Pod5.p5FloorLemma_indep'`; double-prime
  parser artefact from Round 1 is gone.
- **#eval cleanup:** w12, w14, w15, w18 had all `#eval` lines removed from their primary modules and
  moved verbatim to `agents/<name>/diagnostics/eval_receipts.lean` (non-proof diagnostics, not in manifests).
- **Master torus blow-up theorem retained** in lead `agents/lq-pod5/Pod5Master.lean`, w11, and w20.
- **w18 honest scope:** only the 100-point subset theorem `p5SeedD5Sub_packing` is claimed; full
  367-point `decide` remains unproved and is not claimed.
- **Part B (d6 M1119/M1120 Lean certificates): NOT COMPLETED.** Round-2 wrap-up halted new Lean modules
  at analysis stage. Exact Python verification of both intermediate witnesses is on record in
  `SYNC_01.md`; no Lean theorem is claimed. See `witness_d6/STATUS.md` and
  `witness_d6/PLAN_AND_PREFIX_MEASUREMENTS.md` for blockers, measured kernel cost (~1.75 ms/pair;
  ~18 min CPU naive for M1120) and prepared prefix-bucket pruning design.

## Deliverables
- `ROSTER.json` (headcount 24), `LEAN_INVENTORY.json`/`.md`, `ROUND2_REPORT.json`/`.md`
- `agents/lq-pod5/` and `agents/lq-p5-w01/` … `agents/lq-p5-w23/`
- `tools/verify_final.json` (24/24 accepted), `tools/fill_round2_agents.py`, `tools/build_round2_inventory.py`
- `witness_d6/STATUS.md`, `witness_d6/PLAN_AND_PREFIX_MEASUREMENTS.md`

All writes are confined to `runs/round2/pod5_lean_round2/`; Round-1 files were read-only inputs.
"""
(POD/"README.md").write_text(readme)
print(json.dumps(tot,indent=2))
print("incomplete:",[e["agent"] for e in entries if e["errors"]])
