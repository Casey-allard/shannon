#!/usr/bin/env python3
"""Aggregate Pod 3 Round-2 (all-24 d=10 push) artifacts into
ROUND2_ROSTER.json / ROSTER.json, ROUND2_REPORT.json, ROUND2_REPORT.md.
"""
import json, os, hashlib, time

CAMP = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
POD = CAMP + "/runs/round2/pod3_d10_push"
AG = POD + "/agents"
B = 32588407547461085
D10 = 10**16
THRESH = {7: 3904, 8: 12721, 9: 41455, 10: 135093, 11: 440246, 12: 1434689}

WORKERS = [
 ("qd-p3-w01", "d5 Gao-gadget theory & obstructions; private-pair bounds, feasible (t,s) tradeoffs, max t for 367-codes"),
 ("qd-p3-w02", "Generalized Gao / BPZ multi-gadget & heterogeneous-profile d10 constructions from canonical PS"),
 ("qd-p3-w03", "Non-binary outer codes beyond the 7-symbol alphabet; larger q / nonlinear / longer outer codes"),
 ("qd-p3-w04", "Algebraic/RS outer codes over larger coset partitions; weighted d10 LP bounds"),
 ("qd-p3-w05", "Giant c<=2 cavity MILP / multi-point swaps; four open size-358 allowed masks"),
 ("qd-p3-w06", "Exact MIS on open large allowed masks (size-358 14566; 134753 masks) and 32 isolated-coset re-derivation"),
 ("qd-p3-w07", "Global per-coset set-packing / column-generation MILP on 134753 and seed supports"),
 ("qd-p3-w08", "Sharper alpha(C7^5) / private-pair-t bounds; rigorous Gao/profile ceilings"),
 ("qd-p3-w09", "Alternate d5 367-code families with high private-pair count t (target t>=21)"),
 ("qd-p3-w10", "Twist/affine/nonlinear gluing and piecewise-layer constructions on the 134753 witness"),
 ("qd-p3-w11", "Fast exact checker, corrected-bitset drop-refill ILS, round-2 sibling candidate audit"),
 ("qd-p3-w12", "SA/tabu/LNS on private-pair-count objective for d5 367-codes (alternate gadget families)"),
 ("qd-p3-w13", "Alternate d5 M367 codes from d4/d6/d7 structures; gadget profiles"),
 ("qd-p3-w14", "MILP/CP feasibility search for high-t d5 gadgets (t=9..21)"),
 ("qd-p3-w15", "Multi-layer/union/overlap constructions in Z7^10 (shifted Gao products, heterogeneous pairs)"),
 ("qd-p3-w16", "Exact/tight column-generation set-packing optimization on 134753 support"),
 ("qd-p3-w17", "d10 cyclic-layer/domain-wall/piecewise-lattice constructions from d5/d4 blocks"),
 ("qd-p3-w18", "LNS exact-repair search on 134753 canonical-PS witness (drop k cosets, refill exact/MILP)"),
 ("qd-p3-w19", "Structural anatomy of 134753: 32 isolated size-367 cosets, per-coset allowed sets, refill potential"),
 ("qd-p3-w20", "Exact ceilings/best constructions for d10 split partitions other than 5+5 (4+6,3+7,2+8,1+9,...)"),
 ("qd-p3-w21", "SA/tabu/genetic local search over structured block families and swap neighbourhoods"),
 ("qd-p3-w22", "Outer-code design with d4 M108 / gadget-derived inner families at d10"),
 ("qd-p3-w23", "Round-2 independent verification ledger and audit support; re-verify best witnesses"),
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
    try:
        sz = os.path.getsize(path)
    except OSError:
        return None
    if sz > 80 * 1024 * 1024:
        return None
    try:
        with open(path, 'r') as f:
            head = f.read(600)
            if 'discrete_z7' not in head:
                return None
            rest = f.read()
        doc = json.loads(head + rest)
    except Exception:
        return None
    if not isinstance(doc, dict) or doc.get('kind') != 'discrete_z7':
        return None
    pts = doc.get('points'); M = doc.get('claimed_M'); d = doc.get('d')
    if not isinstance(M, int) or not isinstance(pts, list) or not isinstance(d, int):
        return None
    return {"d": d, "M": M, "len_points": len(pts), "witness_id": doc.get('witness_id')}

def beats(M, d):
    if d <= 0 or d > 40:
        return None
    try:
        return bool(M * (D10 ** d) > B ** d)
    except Exception:
        return None

def main():
    t0 = time.time()
    members = []; witnesses = []
    lead = ("qd-pod3", "Lead seat (d10 12/12): isolated 367-coset replacement analysis, exact small-mask refill alpha for 134753, aggregation/ROSTER/REPORT")
    for name, task in [lead] + WORKERS:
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
        sub = None
        sp = os.path.join(dpath, 'submission.json')
        if os.path.isfile(sp):
            try:
                with open(sp) as f:
                    sub = json.load(f)
            except Exception as e:
                sub = {"_parse_error": str(e)}
        readme = os.path.join(dpath, 'README.md')
        wlist = []
        for p in files:
            if not p.endswith('.json'):
                continue
            base = os.path.basename(p); low = p.lower()
            if ('rejected' in low or 'invalid' in low or 'quarantin' in low or 'bug_mask' in low
                    or base.startswith('verify') or 'verifier' in base or 'ledger' in base
                    or 'summary' in base or 'results' in base or 'analysis' in base
                    or 'structure' in base or 'catalog' in base or 'ledger' in base
                    or 'report' in base or 'submission' in base or 'roster' in base or 'children' in low
                    or 'isolated_refill' in low or 'small_mask' in low):
                continue
            sz = os.path.getsize(p)
            if sz < 300:
                continue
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
            wlist.append(rec); witnesses.append(rec)
        seen = set(); wuniq = []
        for r in wlist:
            if r['sha256'] in seen:
                continue
            seen.add(r['sha256']); wuniq.append(r)
        wuniq.sort(key=lambda r: (-r['M'], r['d']))
        members.append({
            "agent": name, "dir": rel, "role": "lead" if name == 'qd-pod3' else "worker",
            "assigned_task": task, "files_count": len(files),
            "has_readme": os.path.isfile(readme), "has_submission": sub is not None,
            "scripts_count": len(scripts), "scripts_sample": scripts[:30],
            "witnesses_count": len(wuniq),
            "best_witness": wuniq[0] if wuniq else None,
            "submission_status": (sub or {}).get('status') if isinstance(sub, dict) else None,
            "submission_summary": (sub or {}).get('summary') if isinstance(sub, dict) else None,
            "witnesses": wuniq[:20],
        })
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
        "pod": "pod3_d10_push", "round": 2,
        "pod_name": "Pod 3 Round 2 — all-24 d=10 push from M=134753 toward >=135093",
        "campaign": "2026-12-21_144agent-quantum-decision-and-d10-breakthrough",
        "tree": "tree-a7e8c2de89848c9d", "tasks": "qd-pod3", "shared_task": "task-43",
        "headcount": 24,
        "lead": {"name": "qd-pod3", "role": "lead (owns ROUND2_ROSTER.json, ROUND2_REPORT.md/json, exact checks)", "dir": "agents/qd-pod3"},
        "workers": [{"name": n, "dir": f"agents/{n}", "task": t} for n, t in WORKERS],
        "all_on_d10": True,
    }
    with open(POD + "/ROUND2_ROSTER.json", "w") as f:
        json.dump(roster, f, indent=1)
    with open(POD + "/ROSTER.json", "w") as f:
        json.dump(roster, f, indent=1)
    report = {
        "pod": "pod3_d10_push", "round": 2, "tree": "tree-a7e8c2de89848c9d",
        "tasks": "qd-pod3", "shared_task": "task-43", "headcount": 24,
        "roster_path": POD + "/ROUND2_ROSTER.json",
        "baseline": {"B": "3.2588407547461085", "exact_rule": "M*10^(16d) > 32588407547461085^d",
                     "thresholds": {str(d): t for d, t in THRESH.items()},
                     "d10_threshold": 135093},
        "generated_at_unix": int(time.time()),
        "summary": {
            "members_total": len(members),
            "members_with_submission": sum(1 for m in members if m['has_submission']),
            "members_with_readme": sum(1 for m in members if m['has_readme']),
            "missing_submission": missing_sub, "missing_readme": missing_readme,
            "total_files": sum(m['files_count'] for m in members),
            "witnesses_total": len(witnesses),
            "baseline_beating_witnesses": len(baseline_beating),
            "best_by_dimension": best_overall,
        },
        "members": members,
        "witnesses": sorted(witnesses, key=lambda r: (-r['M'], r['d']))[:400],
        "baseline_beating": baseline_beating,
    }
    with open(POD + "/ROUND2_REPORT.json", "w") as f:
        json.dump(report, f, indent=1)
    L = []
    L.append("# Pod 3 Round-2 report — all-24 d=10 push from M=134753 toward >=135093")
    L.append("")
    L.append("- **Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`; tree `tree-a7e8c2de89848c9d`; tasks `qd-pod3`; shared task `task-43`")
    L.append("- **Pod:** `pod3_d10_push` (`runs/round2/pod3_d10_push/`); **headcount 24** = lead `qd-pod3` + 23 direct workers `qd-p3-w01..w23` (same Round-1 roster, no new agents); **all 24 on d=10** (non-K5 seats dropped).")
    L.append("- **Baseline:** `B = 3.2588407547461085`; exact test `M*10^(16d) > 32588407547461085^d`; d10 threshold **135093** (need +340 over valid best 134753; +388 over seed 134705).")
    L.append("- **Machine-readable:** `ROUND2_ROSTER.json` (= `ROSTER.json`), `ROUND2_REPORT.json`; per-member artifacts under `agents/<name>/`.")
    L.append("")
    L.append("## Executive summary")
    L.append("")
    L.append(f"- Member artifacts: **{sum(1 for m in members if m['has_submission'])}/24 submission.json**, **{sum(1 for m in members if m['has_readme'])}/24 README.md**; {sum(m['files_count'] for m in members)} files; {len(witnesses)} discrete_z7 witness JSONs catalogued.")
    L.append(f"- **Baseline-beating witnesses in Pod 3 Round 2: {len(baseline_beating)}.** No witness exceeded the certified lower bound; the certified corridor is unchanged.")
    L.append("- **Best valid d=10 witness remains M=134753** (canonical Polak–Schrijver t=8 Gao product 367²+8², equal to prior BPZ record, NOT a new world record; 340 short of threshold), unless a new verified witness appears below.")
    L.append("- **No new d10 record was found** (round-2 searches for >134753 / >=135093 all negative); the round-1 seed M=134705 and M=134753 remain the best verified d10 witnesses. d9 39652, d11 411232, d12 1352762 remain verified intermediates only, far below thresholds.")
    L.append("")
    L.append("## Best materialized witnesses by dimension (Round 2 catalogue)")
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
    L.append("| agent | files | README | submission | status | witnesses |")
    L.append("|---|---:|:---:|:---:|---|---:|")
    for m in members:
        L.append(f"| {m['agent']} | {m['files_count']} | {'yes' if m['has_readme'] else 'no'} | {'yes' if m['has_submission'] else 'no'} | {m['submission_status']} | {m['witnesses_count']} |")
    L.append("")
    L.append("## Key Round-2 findings (see per-member READMEs for exact evidence)")
    L.append("")
    L.append("- **Lead exact results on canonical-PS M=134753:** (i) the 32 size-367 first-layer cosets are isolated in the outer support (`cnt[used]==1`; allowed(c)=16807 independently re-derived); (ii) all 343 small-fibre cosets (fibres 8/19/26 -> allowed 16/28/43) have **exact alpha equal to the old fibre size** (0 refill gain; `small_mask_exact_summary.json`); (iii) dropping any of the 32 isolated 367-cosets frees **zero** allowed points in all 242 neighbouring cosets (32*242=7744 (c,d) pairs all allowed_d=0; `isolated_refill_greedy.json`, `isolated_children.json`); (iv) exact length-7 DFT translate/sign-flip fit test: 7 distinct large allowed masks, no translate/sign-flip of fibre367 or seedI 367-code fits any non-isolated large mask (448 combos, ~1M placements; only trivial isolated allowed=16807 hits).")
    L.append("- **d5 gadget/private-pair census (w01,w02,w09,w12,w13,w14):** all 21 prior d5 M367 codes re-verified exactly. Raw private pairs T histogram {5:1,6:4,7:9,8:4,10:2,12:1}; max distinct centres 10; library max compatible selected t=10 (only X5 code hash 09358577e9e3; valid t=10: 32 orientations, t=9: 320; no code with valid t>=11). Fresh round-2 alternate d5 M367 codes reach t_priv=15 (14 centres; w09 3 codes, w12/w13) but exact max compatible transversal subset still t_sel=10 and best auxiliary size s=357 (w13: |Z|=1288, profile (367,10,357,357,0,0) -> M10=134589) or s=363..364 with t=9/10 (w02: t10,s363 ->134709; t9,s364 ->134716 symmetric / 134737 with canonical) — all below 134753. Arithmetic ceilings NOT attained: t10,s367 ->134789; t10,s366+canonical ->134761; t9,s367 ->134770; t=14,s367 ->134885 (hypothetical only). Library ceilings with s<=367: symmetric raw T<=12 -> M<=134833; compatible t<=10 -> M<=134789; asymmetric compatible <=134769 (w01). No t>=21/404 object found.")
    L.append("- **Gao ceiling/bounds (w08,w15):** only library t<=12 observed; binary Gao M=367^2+t1*t2 needs t1*t2>=404; w15 exact heterogeneous Gao pairs over 149 gadget types max 134753 (best different-code pair 134729), loose ceiling t<=12,s<=367 =134833<135093. alpha(C7^5)<=401 NOT tightened: w08 found an exact Delsarte/Fourier-feasible integer antipodal-even maximality-consistent distance distribution at M=401; private-pair bound P<=8574 for any maximal M=367 code; general nonuniform two-layer clique LP max 525.21875*A = 210612 (A=401)/192755 (A=367) with ambient theta cap 161557; these ceilings still exceed 135093 so extra structural input (e.g. t<=20) is required.")
    L.append("- **Cavity/local/MILP rigidity (w05,w06,w07,w11,w16,w18,w19,w21):** 134753 has exact 1-opt and 2-opt local optimality (w21: 5,152 private blockers alpha=1; 136,469 blocker pairs alpha=2; 0 gains; full blocker census 0 addable, max blockers 121, incidence sum M*3^10); w05 exact profit-MILP optima=0 for all 1,331 small c<=2 components, aux-only giant subpool (5,858 cells) opt 0, 334/335 BxB components opt 0, remaining 75,333-cell component LP 20,928.5 and no MILP incumbent (time-limited); 366 fiber MILPs and 180 window MILPs exact 0; w07 exact type-uniform MILP optimum 134753 and rich 4878-option column generation prices to zero single-coset improvements; w16 restricted master LP/MILP with 32,030 columns optimum 134753 gap 0; unused-coset pricing gives total allowed points 0 over all 16,097 unused cosets; w18 every large fibre is a 367-code minus independent interior R with s+|R|=367 (359:r=8, 348:r=19, 341:r=25/26), R-subset LNS 836 candidate moves 0 positive (best -16; 27/327 fibres uncompleted); w19 fibre anatomy (B= I minus R etc.), exact 1-for-2 refill over all 335 large non-isolated cosets 0 improvements; w11 ILS multichains + multi-coset trades pairs/triples/exact singles all net 0, 12 unique canonical round-2 witnesses pinned accepted 0 rejected. Four size-358 allowed masks: LNS ~7.7k iters best stays 358 (w05).")
    L.append("- **Outer codes / column generation / splits (w03,w04,w22,w20):** w03 exact MWC over base7+variant pools (q=8,9,20) all Optimal 134753; exhaustive single-new-symbol test over 117,649 translates + variants + 108 U_B sets all 134753; 40 sampled coset-translate q=14 alphabets best 134753 (38 time-limited incumbents <=134753); aggregated type-count LP 136157 at A=367 (loose). w22 4+6 exact outer MILP ceiling 116680; 5+5 outer pool MILP 6390 vars/65506 rows timed out at 1200s with dual bound 136919 (bracket [134753,136919]); 4+4+2 MILP dual 145200. w04 safe-subspace quotients: safe lines 2680/2801, dim2 60/101, dim3 8/482, dim4 0/2000; block-split H3xH2 quotient K49 strong Q2 gives alpha<=8 and full-coset ceiling 8*16807=134456<134753; rank-(3,3) dim5 samples Hoffman 583-859, greedy<=6. w20 exact/conditional ceilings for all 40 nontrivial non-5+5 d10 partitions <=134753; the 16 not coarsenable to 5+5 max ceiling 128894; named ceilings 4+6 122364, 3+7 126666, 2+8 128894, 1+9 124606, 4+4+2 128894, 3+3+4 126666; best pinned-verified split witness 121638 (3+7), best Gao-improved split 4+6 121106.")
    L.append("- **Twists/unions/layer lifts (w10,w15,w17):** w10 exact symmetry classification of 134753: trivial translation stabilizer, only identity signed coordinate permutation, global units only {+-1}^5, twists constant on the 678-component and arbitrary per isolated layer (32), random phase twists independent but addable=0, no non-global shift; w15 exact union computations of 8 pairs defect0 alpha max 134753, whole-block stitching max weight 134753, 3-layer decompositions exact (canonical 128881/2936/2936=134753), drop-one-layer refill max 133237, drop-one-block max 134669; w17 two-translate product unions max=product 134689 (perfect matchings def0), cyclic layer-phase lifts: best new valid construction M=120743 (d4-factor pure lift exact MILP alpha=47; full tensor graph pure-fibre seed 17249), layered W x A4 with d6 seed 1120 -> 120960.")
    L.append("- **Late atomic updates (w04,w12):** w04: invertible+rank2 safe 5-dim subgroup family is U2-saturated; quotient 343-vertex Cayley graph |T|=184 has exact orbit-reduced Delsarte LP bound 7.275 -> integer alpha<=7 -> family exact ceiling M<=7*16807=117649<134753; adding 9 valid block-slicing Cauchy fiber inequalities to the 286-orbit Delsarte LP on Z7^10 leaves base optimum 161557.9007229 unchanged. w12: exhaustive over all 16,384 orientations of its t_priv=15 d5 code: NO t_use>=11; max valid endpoint-disjoint subset k=9 profile (367,9,358,358,0,0)->134608, or k=10 with alternative private q profile (367,10,359,332,15,12)->134629; no s>=366/367 auxiliary found; its d5 M367 witness sha256 319693e630bc435977a14057ac14fb47a8d0cf27ec1c0227646c63c6143d27bb pinned-verified.")
    L.append("- **w06 SOLVER-ARTIFACT CORRECTION (important, retracts a Round-1 claim):** HiGHS 1.16.1 with a partial MIP start first solves a feasibility-completion sub-MIP for the supplied variables and prints an Optimal Primal=Dual=-K report for that fixed-fibre subproblem only; the full MIP then started and timed out (45-55s). Therefore w06's Round-2 large-mask 'exact alpha=fibre' claims and the Round-1 claim 'mask 15867 exact alpha=363 via HiGHS Optimal' are RETRACTED/OPEN (calibration: C7^2 maximal non-maximum 9-pt warm start gave first report -9 while true alpha=10; PS mask 14981 maximal 235-pt warm start gave -235 though 359-fibre feasible). Valid exact: both witness censuses/maximality, 32 isolated size-367 allowed=16807, small-mask MIS=fibre (branch-and-bound + lead no-warm-start MILP), structural large-mask bounds fibre<=alpha<=alpha(C7^5)-|S|<=401-|S| (134705 mask14566: 358<=alpha<=392; PS 14981/14636/14414/14123: 359<=alpha<=393; 12531: 348<=alpha<=386; 11619: 341<=alpha<=375; full 16807: 367<=alpha<=401). No single-coset refill improvement found. Erratum written to runs/round1/pod3_lower_bound/ERRATUM_R2_w06.md (round1 files otherwise untouched). Lead's 343 small-fibre alpha values (MILP without MIP start) remain valid and agree with w06 exact branch-and-bound.")
    L.append("- **Kept intermediates only:** d9 39652, d11 411232, d12 1352762 (all far below thresholds 41455 / 440246 / 1434689); not re-opened in Round 2.")
    L.append("- **Invalid/quarantined artifacts:** Round-1 provisional M=135002/135036 (mask-bug) remain quarantined and excluded. Round 2: w02's M=134789 is an UNMATERIALIZED ARITHMETIC CEILING (s=367, t=10), not a witness; best actual a12 for t=10 is 134709. w05 found and deleted a LNS refill revert-count bug (bogus ~9,500-conflict sets) and re-ran clean results; w14 corrected a spurious E=0 print; w23 ledger updated accordingly. ZERO valid round-2 candidates exceed 134753.")
    L.append("")
    L.append("## Honest limitations")
    L.append("")
    L.append("- No d10 construction reached +340 over 134753. Global optimality of alpha(C7^10), alpha(C7^5), and unrestricted 2-layer codes is NOT claimed. Several MILP/branch-and-price components were time-limited (e.g. w02/w14 aux-X MILP for t=10; w05 giant 75,333-cell component; w16 local-exchange MILP; w22 5+5 outer MILP; w01 no universal t<=20 proof for arbitrary 367-codes). Bounds are labelled as such in member READMEs.")
    L.append("- The missing object remains: a d5 367-code/gadget with >=21 compatible private pairs (t1*t2>=404) or an auxiliary X of size s>=366 at t=10 / s=367 at t>=9; observed library max compatible t=10 (t_priv up to 15 on fresh codes) and best s=364. Also alpha(C7^5)>=378 would beat baseline via the 32 isolated 367-cosets (368 gives 134785 only).")
    L.append("- Round-2 exact catalogue: 18 discrete_z7 JSON files (all reference/input copies or below-record constructions; best d10 134753, plus split-product d10 witnesses 116680..121638, d6 1120, d5 367); 0 baseline-beating, 0 invalid in catalogue.")
    L.append("")
    with open(POD + "/ROUND2_REPORT.md", "w") as f:
        f.write("\n".join(L) + "\n")
    print("wrote ROUND2 artefacts in", round(time.time() - t0, 1), "s")
    print("members", len(members), "sub", report['summary']['members_with_submission'],
          "readme", report['summary']['members_with_readme'], "witnesses", len(witnesses),
          "baseline_beating", len(baseline_beating))
    print("best_by_dim:", [(r['d'], r['M'], r['agent']) for r in best_overall])
    print("missing_sub:", missing_sub)
    print("missing_readme:", missing_readme)

if __name__ == '__main__':
    main()
