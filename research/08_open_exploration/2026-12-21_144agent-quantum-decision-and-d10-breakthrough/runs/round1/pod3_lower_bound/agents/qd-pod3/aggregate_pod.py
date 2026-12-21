#!/usr/bin/env python3
"""Aggregate Pod 3 (lower-bound) artifacts into ROSTER.json, POD_REPORT.json, POD_REPORT.md.

Scans runs/round1/pod3_lower_bound/agents/*/ and reads each member's submission.json
(if present), counts artifacts, and catalogues every discrete_z7 witness found.
All baseline comparisons are exact integers.
"""
import json, os, re, hashlib, time

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
POD = CAMP + "/runs/round1/pod3_lower_bound"
AG = POD + "/agents"
B = 32588407547461085
D10 = 10**16
THRESH = {7: 3904, 8: 12721, 9: 41455, 10: 135093, 11: 440246, 12: 1434689}

WORKERS = [
 ("qd-p3-w01", "d10", "Gao-stitching forensics: exact re-verification of seed 134705, block decomposition, first-layer coset/fiber map, cavity analysis"),
 ("qd-p3-w02", "d10", "Multi-layer / generalized Gao blow-up constructions; recovered canonical PS d5 gadget (367,8,367,322,26,19) and materialized canonical-PS Gao d10 M=134753 (equal to prior BPZ record)"),
 ("qd-p3-w03", "d10", "Non-binary (ternary/quaternary) outer codes over Z7^5 coset partitions; independent materialization of d10 M=134753"),
 ("qd-p3-w04", "d10", "Reed-Solomon / algebraic outer codes over Z7^5 coset partitions and Delsarte LP bounds (theta(C7)^5 = 401.94)"),
 ("qd-p3-w05", "d10", "Targeted cavity-MILP and exact k-swaps along the Gao stitching interface; exact blocker census"),
 ("qd-p3-w06", "d10", "Fiber/slice-decomposed exact optimization and per-coset refill analysis"),
 ("qd-p3-w07", "d10", "Outer-layer support MIS/MILP and symmetry scan for d10"),
 ("qd-p3-w08", "d10", "Delsarte/Hoffman/LP upper bounds and Gao two-layer profile ceilings at d10"),
 ("qd-p3-w09", "d10", "Alternative d5 gadget orientations/translations/auxiliary sets X for the Gao binary product"),
 ("qd-p3-w10", "d10", "Twisted/skew outer-layer variants and non-product gluings of d5 packings in Z7^10"),
 ("qd-p3-w11", "d10", "Fast exact checker, randomized swap/ILS cavity search and independent verification of sibling witnesses"),
 ("qd-p3-w12", "nonK5", "d=8 twisted-phase k0!=0 global belief/warning propagation decimation; exact 2^d-clique constraint correction"),
 ("qd-p3-w13", "nonK5", "d=9 twisted-phase k0!=0 BP decimation and quotient/spectral constructions"),
 ("qd-p3-w14", "nonK5", "d=7 non-K5 twisted-phase k0!=0 BP/Warning Propagation decimation and twisted d4/d3 gluing"),
 ("qd-p3-w15", "nonK5", "d=11 lifted products from d4 M108 / d3 M33 / d5 M367 and heterogeneous Gao gluing (d5 x d6)"),
 ("qd-p3-w16", "nonK5", "d=12 lifted products and twisted multi-block gluing; exact small-d M(d) table (d2=10)"),
 ("qd-p3-w17", "nonK5", "d=7/d=8 piecewise-lattice domain-wall stitching and cyclic lift graphs"),
 ("qd-p3-w18", "nonK5", "d=11 twisted-phase k0!=0 global BP decimation"),
 ("qd-p3-w19", "nonK5", "d=7 asymmetric d4 M108 x d3 M33 Gao gadgets and twisted heterogeneous products"),
 ("qd-p3-w20", "nonK5", "d=9 domain-wall stitching and d4/d5 lift engineering (clique/slab MIS)"),
 ("qd-p3-w21", "nonK5", "d=11/d=12 multi-domain Gibbs/exact-repair local search from product/Gao lifts"),
 ("qd-p3-w22", "nonK5", "d=8/d=9 twisted lifted products from d4 M108 and d8 seed; d=2 exact MIS"),
 ("qd-p3-w23", "nonK5", "Part-B exact verification ledger, small-d exact catalog and pure-product catalog"),
]

def sha256(path):
    h = hashlib.sha256()
    try:
        with open(path, 'rb') as f:
            for chunk in iter(lambda: f.read(1 << 20), b''):
                h.update(chunk)
        return h.hexdigest()
    except Exception:
        return None

def fast_fields(path):
    """Read d and claimed_M from a discrete_z7 witness without full parse when huge."""
    try:
        sz = os.path.getsize(path)
    except OSError:
        return None
    if sz > 60 * 1024 * 1024:
        return None
    try:
        with open(path, 'r') as f:
            head = f.read(500)
            if 'discrete_z7' not in head:
                return None
            rest = f.read()
        doc = json.loads(head + rest)
    except Exception:
        return None
    if not isinstance(doc, dict) or doc.get('kind') != 'discrete_z7':
        return None
    pts = doc.get('points')
    M = doc.get('claimed_M')
    if not isinstance(M, int) or not isinstance(pts, list):
        return None
    d = doc.get('d')
    if not isinstance(d, int):
        return None
    return {"d": d, "M": M, "len_points": len(pts), "witness_id": doc.get('witness_id')}

def beats(M, d):
    # exact: M > B^d  <=>  M*10^(16d) > B^d
    if d <= 0 or d > 40:
        return None
    try:
        return bool(M * (D10 ** d) > B ** d)
    except Exception:
        return None

def main():
    t0 = time.time()
    members = []
    witnesses = []
    # lead + workers
    all_dirs = [("qd-pod3", "d10", "Lead seat (d10 12/12): whole-coset structure/refill analysis of seed 134705 and PS d10 M=134753; discovered invalid provisional extension (retracted); aggregation/ROSTER/POD_REPORT")]
    all_dirs += [(n, s, t) for n, s, t in WORKERS]
    for name, seat, task in all_dirs:
        dpath = os.path.join(AG, name)
        rel = os.path.relpath(dpath, POD)
        files = []
        if os.path.isdir(dpath):
            for root, dirs, fnames in os.walk(dpath):
                dirs[:] = [x for x in dirs if x != '__pycache__']
                for fn in fnames:
                    if fn.endswith('.pyc'):
                        continue
                    files.append(os.path.join(root, fn))
        scripts = sorted(os.path.relpath(p, dpath) for p in files if p.endswith('.py'))
        outputs = sorted(os.path.relpath(p, dpath) for p in files
                         if p.endswith(('.json', '.txt', '.log', '.out', '.npy', '.npz', '.stdout', '.stderr')))
        sub = None
        subpath = os.path.join(dpath, 'submission.json')
        if os.path.isfile(subpath):
            try:
                with open(subpath) as f:
                    sub = json.load(f)
            except Exception as e:
                sub = {"_parse_error": str(e)}
        readme = os.path.join(dpath, 'README.md')
        # collect witnesses inside this member dir
        wlist = []
        for p in files:
            if not p.endswith('.json'):
                continue
            base = os.path.basename(p)
            low = p.lower()
            if ('REJECTED' in base or base.startswith('verify') or 'verifier' in base
                    or 'invalid' in low or 'rejected' in low or 'quarantin' in low
                    or 'bug_mask' in low or '_rejected' in low):
                continue
            sz = os.path.getsize(p)
            if sz < 300:
                continue
            # quick header filter
            try:
                with open(p, 'r') as f:
                    head = f.read(600)
            except Exception:
                continue
            if 'discrete_z7' not in head:
                continue
            ff = fast_fields(p)
            if not ff:
                continue
            d, M = ff['d'], ff['M']
            rec = {"agent": name, "path": os.path.relpath(p, POD), "abs_path": p,
                   "d": d, "M": M, "len_points": ff['len_points'],
                   "beats_baseline": beats(M, d), "sha256": sha256(p),
                   "witness_id": ff.get('witness_id')}
            if d in THRESH:
                rec["threshold_M_min"] = THRESH[d]
            wlist.append(rec)
            witnesses.append(rec)
        # dedupe by sha
        seen = set(); wuniq = []
        for r in wlist:
            if r['sha256'] in seen:
                continue
            seen.add(r['sha256']); wuniq.append(r)
        wuniq.sort(key=lambda r: (-r['d'], -r['M']))
        members.append({
            "agent": name, "seat": seat, "dir": rel, "role": "lead" if name == 'qd-pod3' else "worker",
            "assigned_task": task,
            "files_count": len(files), "has_readme": os.path.isfile(readme),
            "has_submission": sub is not None,
            "scripts_count": len(scripts), "scripts_sample": scripts[:30],
            "outputs_count": len(outputs),
            "witnesses_count": len(wuniq),
            "best_witness": wuniq[0] if wuniq else None,
            "submission_status": (sub or {}).get('status') if isinstance(sub, dict) else None,
            "submission_summary": (sub or {}).get('summary') if isinstance(sub, dict) else None,
            "witnesses": wuniq[:20],
        })
    # best per dimension
    best_by_d = {}
    for r in witnesses:
        if r['len_points'] != r['M']:
            continue
        d = r['d']; M = r['M']
        if d not in best_by_d or M > best_by_d[d]['M']:
            best_by_d[d] = r
    best_overall = sorted(best_by_d.values(), key=lambda r: (-r['d'], -r['M']))
    baseline_beating = [r for r in witnesses if r.get('beats_baseline') is True and r['len_points'] == r['M']]
    missing_sub = [m['agent'] for m in members if not m['has_submission']]
    missing_readme = [m['agent'] for m in members if not m['has_readme']]
    roster = {
        "pod": "pod3_lower_bound",
        "pod_name": "Pod 3 — world-record lower-bound push: d=10 and non-K5 high-d",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "tree": "tree-a7e8c2de89848c9d",
        "tasks": "qd-pod3",
        "shared_task": "task-37",
        "base_commit": "a5a45703",
        "headcount": 24,
        "lead": {"name": "qd-pod3", "role": "lead (owns ROSTER.json, POD_REPORT.md/json, aggregation, exact checks)", "dir": "agents/qd-pod3", "seat": "d10"},
        "workers": [{"name": n, "dir": f"agents/{n}", "seat": s, "task": t} for n, s, t in WORKERS],
        "seats": {"d10": ["qd-pod3"] + [f"qd-p3-w{i:02d}" for i in range(1, 12)],
                  "nonK5": [f"qd-p3-w{i:02d}" for i in range(12, 24)]},
    }
    with open(POD + "/ROSTER.json", "w") as f:
        json.dump(roster, f, indent=1)
    report = {
        "pod": "pod3_lower_bound", "tree": "tree-a7e8c2de89848c9d", "tasks": "qd-pod3",
        "shared_task": "task-37", "headcount": 24, "roster_path": POD + "/ROSTER.json",
        "baseline": {"B": "3.2588407547461085", "exact_rule": "M*10^(16d) > 32588407547461085^d",
                     "thresholds": {str(d): t for d, t in THRESH.items()}},
        "generated_at_unix": int(time.time()),
        "summary": {
            "members_total": len(members),
            "members_with_submission": sum(1 for m in members if m['has_submission']),
            "members_with_readme": sum(1 for m in members if m['has_readme']),
            "missing_submission": missing_sub,
            "missing_readme": missing_readme,
            "total_files": sum(m['files_count'] for m in members),
            "witnesses_total": len(witnesses),
            "witnesses_unique_by_sha": len(set(r['sha256'] for r in witnesses)),
            "baseline_beating_witnesses": len(baseline_beating),
            "best_by_dimension": best_overall,
        },
        "members": members,
        "witnesses": sorted(witnesses, key=lambda r: (r['d'], -r['M']))[:400],
        "baseline_beating": baseline_beating,
    }
    with open(POD + "/POD_REPORT.json", "w") as f:
        json.dump(report, f, indent=1)
    # markdown
    L = []
    L.append("# Pod 3 Round-1 report — world-record lower-bound push: d=10 and non-K5 high-d")
    L.append("")
    L.append("- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`")
    L.append("- **Timeline:** tree `tree-a7e8c2de89848c9d`; tasks `qd-pod3`; shared task `task-37`")
    L.append("- **Pod:** `pod3_lower_bound` (`runs/round1/pod3_lower_bound/`)")
    L.append("- **Headcount:** **24** = 1 lead (`qd-pod3`) + 23 direct workers (`qd-p3-w01..w23`), exactly as in `ROSTER.json`; no further agents spawned.")
    L.append("- **Seats:** d=10 (12) = lead `qd-pod3` + `qd-p3-w01..w11`; non-K5 high-d (12) = `qd-p3-w12..w23` (d7,d8,d9,d11,d12).")
    L.append("- **Baseline:** `B = 3.2588407547461085`; `M` in `Z7^d` beats `B` iff `M*10^(16d) > 32588407547461085^d` (exact integers).")
    L.append("- **True thresholds:** d7=3904, d8=12721, d9=41455, d10=135093, d11=440246, d12=1434689. (d8 12566 and d9 40948 are intermediate milestones only, below baseline.)")
    L.append("- **Machine-readable:** `ROSTER.json`, `POD_REPORT.json`; per-member artifacts in `agents/<name>/`.")
    L.append("")
    L.append("## Executive summary")
    L.append("")
    L.append(f"- Member artifacts at aggregation time: **{sum(1 for m in members if m['has_submission'])}/24 submission.json**, **{sum(1 for m in members if m['has_readme'])}/24 README.md**; {sum(m['files_count'] for m in members)} files; {len(witnesses)} discrete_z7 witness JSONs catalogued.")
    L.append(f"- **Baseline-beating witnesses in Pod 3: {len(baseline_beating)}.** No witness in this pod exceeds the certified lower bound; the certified corridor is unchanged.")
    L.append("- **Best d=10 materialized witnesses:** `M=134705` (seed, Gao binary product 367^2+16, sha256 c44357cc...) and **`M=134753`** (canonical Polak-Schrijver t=8 gadget Gao product 367^2+8^2; recovered independently by w02 and w03). **M=134753 is a recovery/equal of the prior campaign's BPZ d10 record, not a new world record.** Threshold for a baseline beat at d10 is 135093 (340 short).")
    L.append("- Both d10 best witnesses are **maximal** under single-point addition (0 addable points among all 7^10 cells; exact bitset over 16807 first-layer cosets x 16807 second-layer cells).")
    L.append("- Best verified d=7..12 witnesses are pure products / heterogeneous Gao lifts, all far below baseline thresholds (see best-per-dimension table). Non-K5 twisted-phase BP/domain-wall/Gibbs searches found no candidate beating the seeds or baseline.")
    L.append("")
    L.append("### Retracted provisional claim (negative evidence)")
    L.append("")
    L.append("- During recovery a provisional d10 witness `M=135002` was announced to workers. It was **invalid** and is quarantined in `agents/qd-pod3/rejected_artifacts/` (with pinned verifier rejection report: conflict pair [44744,134938]); root cause: a 2-D mask typo `forbidden[W-1] &= mask_last` indexing row 262 instead of the last bit-word column. Corrected computation gives 0 addable points for the 134753 witness. No M>134753 witness is claimed.")
    L.append("")
    L.append("## Best materialized witnesses by dimension")
    L.append("")
    L.append("| d | M | root | threshold | beats baseline | witness | agent |")
    L.append("|---:|---:|---|---:|:---:|---|---|")
    for r in best_overall:
        d = r['d']; M = r['M']
        try:
            root = f"{M ** (1.0 / d):.10f}"
        except Exception:
            root = "n/a"
        L.append(f"| {d} | {M} | {root} | {THRESH.get(d, '')} | {r['beats_baseline']} | `{os.path.basename(r['path'])}` | {r['agent']} |")
    L.append("")
    L.append("## Member status")
    L.append("")
    L.append("| agent | seat | files | README | submission | status | witnesses |")
    L.append("|---|---|---:|:---:|:---:|---|---:|")
    for m in members:
        L.append(f"| {m['agent']} | {m['seat']} | {m['files_count']} | {'yes' if m['has_readme'] else 'no'} | {'yes' if m['has_submission'] else 'no'} | {m['submission_status']} | {m['witnesses_count']} |")
    L.append("")
    L.append("## Key mathematical findings")
    L.append("")
    L.append("- **d10 seed structure (lead, w01, w05, w06, w07, w11):** M=134705 uses 738 first-layer cosets with fibre-size histogram {363:363, 4:367, 9:4, 358:4}; exact blocker census over all 7^10 cells shows 0 single-point addable cells; exhaustive exact k=2 swaps (151,919 blocker pairs) gain in {-1,0} and k=3 swaps (1,030,460 triples) gain in {-2,-1,0}: zero positive-gain swaps; all 371 small-coset refills (allowed <=13) have exact alpha equal to old fibre size; w06 further proves exact alpha=363 for the 336 large masks of size 15867 and the 27 masks of size 15401 (subset sandwich); only the 4 size-358 cosets with allowed 14566 remain open (358<=alpha<=392).")
    L.append("- **d10 canonical-PS recovery (w02, w03):** the canonical Polak-Schrijver 367-code has 8 private pairs (profile (367,8,367,322,26,19)); the Gao binary product is 134753 = 367^2+8^2 (root 3.2580207372932457, 340 short of 135093), maximal (0 addable). Both recovered independently; w03 gives exact length-2 non-binary outer-code ceilings over the public 7-symbol alphabet (q<=5 -> pure product 134689; q=6,7 -> 134753).")
    L.append("- **d10 Gao profile ceiling (w08):** for a=s=367 the binary Gao product is 367^2 + t1*t2, so a baseline beat needs t1*t2 >= 404 (e.g. t>=21 symmetric); with t<=20 max is 135089 < 135093. w09: exhaustive seed gadgets (1322 orientations x 16807 translates) best 134705; canonical PS 32 valid orientations; alternate prior d5 code gives verified d10 M=134714. Non-binary/profile arithmetic gives no lower ceiling (conditional alpha5<=367 ceiling 168178; alpha5<=401 ceiling 200801); missing object: d5 367-code with >=21 compatible private pairs.")
    L.append("- **d10 spectral/LP bounds (w04, w08):** theta(C7)^5 = 401.9426585... (integer ceiling alpha(C7^5)<=401); theta(C7)^10 = 161557.9007229...; Delsarte LP over 286 orbit types reproduces theta^10 = 161557.90072288...; exact Hoffman d10 floor 59,585,908; clique-coclique 275,854. Coset-partitioned blowups of period 7^k for k>=6 excluded arithmetically (no multiple of 7^k in [135093,161557]).")
    L.append("- **d10 twist/fibre/outer-code/MILP searches (w03,w04,w06,w07,w10,w11):** no construction exceeding 134753; w07 exact block-uniform DP (440 options) and all 738 radius-1 local MILPs prove optimum exactly 134705 for the seed support; w10 exact twist classification (only global translations / isometries preserve); w11 sparse drop-and-refill ILS best remains 134705. Unrestricted global MILP / giant cavity component remain unsolved (no global alpha(C7^10) claim).")
    L.append("- **Exact small-d values (w16, w22, w23):** M(1)=3, M(2)=10 (exact via HiGHS MILP + exhaustive DP), M(3)=33 (reference witness verified; exact optimum not proved: 33<=alpha<=36), M(4)=108, M(5)=367, M(6)=1120, M(7)=3686, M(8)=12143, M(9)>=39652 (w20 heterogeneous Gao d4xd5; +16 over prior 39636), M(10)<=134753, M(11)>=411232 (w15 heterogeneous d5xd6 Gao; pure product best 411040), M(12)>=1352762 (product 367 x 3686; threshold 1434689).")
    L.append("- **Non-K5 high-d twisted searches (w12..w23):** twisted-phase k0!=0 BP/WP decimation breaks k0=0 translation lock-in from iteration 0 (messages non-uniform, tilts give disjoint sets) but produces smaller codes than the structured seeds (w12 d8 best new 11553 < 12143; w13 d9 best own 31213 < 39652; w14 d7 best new 3566/3674 < 3686; w18 d11 BP returns optimum 411040 of c=1 shell). Exact constraint correction: the clique constraints are at-most-one in every 2^d box (3^d boxes are not cliques). Domain-wall/cyclic-layer stitching (w17: d8 M8631, d7 M3686), d4/d3 lifts (w19: d7 M3566; w22: d8 M11668, d9 M39644 both pinned verified), d9 slab/clique bounds (w20) and w21 Gibbs/exact repair did not reach baseline thresholds.")
    L.append("- **d11/d12 Gao upper bounds (w15,w16):** d11 splits 3+8 <=408183, 4+7 <=405630, 5+6 <=412678 (<440246); d12 binary Gao max <=1,367,882 (<1,434,689). All below baseline thresholds. w23 independent ledger: 332 JSON scanned, 64 discrete_z7 candidate files, 43 unique point sets, 0 baseline-beating; retracted w03 M=135002/135036 flagged invalid with explicit conflict pairs.")
    L.append("")
    L.append("## Honest blockers / limitations")
    L.append("")
    L.append("- No d10 construction reached the 340-point gap from 134753 to 135093; the two best codes are maximal and rigid under exact k<=2 (and k=3 on the seed) swaps and all single-coset refills except 4 open size-358 allowed sets.")
    L.append("- Large-coset refill alpha: w06 proves exact alpha=363 for 363 of the 367 large masks; only 4 size-358 cosets (allowed 14566) remain open with 358<=alpha<=392. Unrestricted global per-coset MILP and the giant c<=2 cavity component (158,690 candidates) are unsolved, so global alpha(C7^10) is NOT claimed.")
    L.append("- Non-K5 d7..d12 searches did not beat baseline thresholds; best new results are heterogeneous Gao/product witnesses: d9 39652 (w20, +16), d11 411232 (w15, +192), d12 1352762 (w21; verified by w16/w23 exact checkers and pinned for factors). w15 d11 M=411232 and w21 d12 pinned-verifier runs were still pending at wrap-up (structural exact checks / independent exact box-sum checks passed; recorded honestly as pending).")
    L.append("- d11 best 411232 and d12 best 1352762 are far below thresholds 440246 and 1434689 (deficits 29,014 and 81,927).")
    L.append("- Provisional M=135002 (lead) and M=135002/135036 (w03) were invalid mask-bug artifacts; both rejected/quarantined; w03 corrected to 0 addable. No valid witness above M=134753 exists in Pod 3.")
    L.append("")
    with open(POD + "/POD_REPORT.md", "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote ROSTER.json, POD_REPORT.json, POD_REPORT.md in", round(time.time() - t0, 1), "s")
    print("members", len(members), "sub", report['summary']['members_with_submission'],
          "readme", report['summary']['members_with_readme'], "witnesses", len(witnesses),
          "baseline_beating", len(baseline_beating))
    print("best_by_dim:", [(r['d'], r['M'], r['agent']) for r in best_overall])
    print("missing_sub:", missing_sub)
    print("missing_readme:", missing_readme)

if __name__ == '__main__':
    main()
