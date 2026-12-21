#!/usr/bin/env python3
"""Build campaign-root SYNC_01.json/.md and MASTER_OBSTRUCTION_MAP_APPEND_01.md from Pod 6 audit results."""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

POD = Path(__file__).resolve().parent
ROUND1 = POD.parent
CAMPAIGN = POD.parents[2]
REPO = POD.parents[5]

audit = json.loads((POD / "sync_audit_results.json").read_text(encoding="utf-8"))
wl = json.loads((POD / "sync_witness_lean_results.json").read_text(encoding="utf-8"))
pod2 = json.loads((ROUND1 / "pod2_vrana/POD_REPORT.json").read_text(encoding="utf-8"))
pod3 = json.loads((ROUND1 / "pod3_globald/POD_REPORT.json").read_text(encoding="utf-8"))
pod4 = json.loads((ROUND1 / "pod4_witness/POD_REPORT.json").read_text(encoding="utf-8"))
pod5 = json.loads((ROUND1 / "pod5_lean/LEAN_INVENTORY.json").read_text(encoding="utf-8"))

by_key = {(r["pod"], r["candidate_id"]): r for r in audit["candidates"]}
p2c = {c["candidate_id"]: c for c in pod2["candidates"]}
p3c = pod3["candidates"]

GATE_ONLY = {
    ("pod1_transplant", "P1A-W2-AP-RADIAL-01"): {
        "class": "refuted_gate_only",
        "reason": "Additive-AP radial theta deformation; numeric v6 gate passes but S2 strong-product multiplicativity fails at C7^2 (10.1548277428 vs 10.6284594845 = phi(C7)^2), C5^2 (5 vs 5.6468525061), C7 x Cbar7 (7 vs 7.0729635841); subteam gate-sensitivity record, NOT a spectral point."},
    ("pod1_transplant", "P1A-W3-SPECIES1-THREE-AP-SURPLUS"): {
        "class": "gate_only_finite_diagnostic",
        "reason": "Species-1 finite diagnostic rho_3AP on staged record codes d=4..7; explicitly NOT an upper bound on alpha(C7^boxtimes d) and NOT a proof of Theta(C7)<vartheta(C7)."},
    ("pod1_transplant", "POD1C-FINITE-POSET-ANSATZ"): {
        "class": "gate_only_finite_poset_unproved_global_closure",
        "reason": "Finite-poset/few-product convex-corner ansatz: defined only on finite minimal poset + C5^2,C7^2,C7xCbar7; no global C(G) family and no proof of Kronecker closure/contravariance; NOT a valid Vrana point."},
}

POD2_PROVISIONAL = {
    "P2-W04-CLOSEDWALK-FCC": {
        "class": "gate_only_provisional_unproved_global_tensor_closure",
        "proof_obligation": "Prove global tensor closure of the STAB(G)^circ-intersected closed-walk-weighted QSTAB(G)^circ corner C(G)=D_{w(G)}QSTAB(G)^circ cap STAB(G)^circ (and Vrana axioms P1-P4 on all finite graphs).",
    },
    "P2-W22-MS-QUAD-47": {
        "class": "gate_only_provisional_unproved_global_submultiplicativity",
        "proof_obligation": "Prove or refute global strong-product submultiplicativity phi(G boxtimes H) <= phi(G)phi(H) for phi(G)=1/min_{x in Delta} x^T(I+(4/7)A_G)x (valid phi>=alpha proved); finite tests alone are not a proof.",
    },
}

POD4_FLAT = wl["pod4_witness_audit"]["flat_spectrum"]
POD4_PERIODIC = wl["pod4_witness_audit"]["periodic_d8_M10633"]
POD4_SLICE = wl["pod4_witness_audit"]["slice_counterexamples"]

# ---------------------------------------------------------------- reviewer-curated append content
ERRATA = [
    {
        "id": "E1",
        "kind": "erratum",
        "location": "Master map Bucket 27 (line 46) parenthetical",
        "statement": "Map prints (1-(3/7)^d)*vartheta(C7)^d 'giving 9.985, 34.643, 118.065 at d=2,3,4'. The displayed formula evaluates to 8.985237, 33.642745, 117.065010; each stated number is exactly +1.000000 larger. The asymptotic ratio-to-1 conclusion is unchanged; correct the three numbers or restore the missing +1 term.",
        "evidence": ["runs/round1/pod6_redteam/p6-w14/prior_art_audit.json"],
        "independently_reviewed": True,
    },
    {
        "id": "E2",
        "kind": "erratum",
        "location": "Master map §5 Target (a) (line 97) Fourier description of records",
        "statement": "The literal phrase '88–93% mass in 3 consecutive cosets' is NOT reproduced with a single-coordinate length-3 slab: the slab max shares of non-principal mass are 46.17%, 44.01%, 47.40%, 47.38%, 45.92% for (d,M)=(4,108),(5,367),(6,1109),(7,3670),(7,3686). The b=1..3 Hamming-shell reading gives 92.78%, 91.61%, 90.25%, 89.73%, 89.37%. Canonical b=1 non-principal shares: 63.4240%, 53.5650%, 35.3363%, 20.0494% (M3670), 24.1865% (M3686); max_{chi!=0}|xhat|/M = 0.684613, 0.674063, 0.679184, 0.740581, 0.692482; heavy b=1 counts 34,52,70,72,70 with exact F7 ranks 4/4,5/5,6/6,7/7,7/7.",
        "evidence": [
            "runs/round1/pod3_globald/candidates_lead/P3-SLAB3/output.json",
            "runs/round1/pod3_globald/POD_REPORT.json",
            "runs/round1/pod3_globald/canonical_stats.json",
            "runs/round1/pod6_redteam/sync_audit_results.json",
        ],
        "independently_reviewed": True,
    },
    {
        "id": "E3",
        "kind": "benchmark_correction",
        "location": "Master map §5 Target (a) record-code list (line 97) and Bucket 18 record table",
        "statement": "d=6 record is M=1118, not M=1109: two distinct zero-conflict independent sets in C7^boxtimes6 of size 1118 exist (intersection 718, union 1518, rate 3.2216149645731527). d=8 verified records: M=12143 (rate 3.2399682127669966), M=12119 (3.2391670664444128), M=12111 (3.2388997091597522), all 0-conflict; d8 periodic M=10633 has translation stabilizer order 49 (rank 2) and 217 cosets. The d8 M=12127 claim has no explicit coordinates and is not accepted. All are lower-bound benchmarks, not upper bounds. Exact rational floor(vartheta(C7)^d) for d=1..7 = [3,11,36,121,401,1333,4424].",
        "evidence": [
            "runs/round1/pod4_witness/data/d6_stage25_1118.txt",
            "runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt",
            "runs/round1/pod4_witness/data/d8_stage21_12143.txt",
            "runs/round1/pod4_witness/data/d8_venn_12119.txt",
            "runs/round1/pod4_witness/data/d8_WIT_STRIKE3_12111_coords.txt",
            "runs/round1/pod6_redteam/sync_witness_lean_results.json",
        ],
        "independently_reviewed": True,
    },
]

REFUTATIONS = [
    {
        "id": "R1",
        "kind": "refutation",
        "location": "Master map §5 Target (a) / Bucket 18 high-d Fourier structure claims",
        "statement": "REFUTED as universal: 'every large independent set has heavy b=1 modes of full F7-rank d/d'. Exact zero-conflict counterexamples: F7-linear subspace codes d=5 M=343 (93.46% of record 367, rank 2/5), d=7 M=2401 (65.14% of record 3686, rank 3/7), d=8 M=2401 (rank 4/8); d=8 periodic M=10633 (translation stabilizer order 49 rank 2 -> Fourier support rank <=6/8); d=8 periodic M=10976 rank <=6/8. The claim remains true for the listed record codes at the reported thresholds.",
        "evidence": [
            "runs/round1/pod4_witness/p4-w10/witnesses/d5_k3_343.txt",
            "runs/round1/pod4_witness/p4-w10/witnesses/d7_k4_2401.txt",
            "runs/round1/pod4_witness/p4-w10/output.json",
            "runs/round1/pod6_redteam/sync_witness_lean_results.json",
            "runs/round1/pod6_redteam/sync_extra_linear_results.json",
        ],
        "independently_reviewed": True,
    },
    {
        "id": "R2",
        "kind": "refutation",
        "location": "Master map §5 Target (a) Bucket 18/§5 'heavy-peak / Bohr structure' reading (P8/P11 open)",
        "statement": "Flat-spectrum large independent sets exist and refute any universal heavy-peak bound at record-like densities: exact zero-conflict sets d4 M=103 (95.4% of record 108), d5 M=314 (85.6%), d6 M=942 (84.9%), d7 M=2746 (74.5%) with max_{chi!=0}|xhat(chi)|/M = 0.34790, 0.27199, 0.15184, 0.14908 and zero non-principal modes above 0.5M (float64 DFT). This does not refute the open inverse-theorem statement for all larger sets.",
        "evidence": [
            "runs/round1/pod4_witness/p4-w12/witnesses/flat_d4_M103.txt",
            "runs/round1/pod4_witness/p4-w12/witnesses/flat_d5_M314.txt",
            "runs/round1/pod4_witness/p4-w12/witnesses/flat_d6_M942.txt",
            "runs/round1/pod4_witness/p4-w12/witnesses/flat_d7_M2746.txt",
            "runs/round1/pod6_redteam/sync_witness_lean_results.json",
        ],
        "independently_reviewed": True,
    },
    {
        "id": "R3",
        "kind": "refutation",
        "location": "Master map §5 Target (a) 'balanced/positive 1D slices' structural reading",
        "statement": "Universal 1D-slice positivity/balance is false: embedding the verified d7 M=3686 record as {(0,v)} into d8 gives a zero-conflict 3686-set with six empty 1D slices; embedding the verified d6 M=1109 record at coordinate 0 first value 5 into d7 gives a zero-conflict 1109-set with six empty 1D slices. Larger records remain slice-positive (d8 12143 max/min 1.4877; d6 1109 record has max/min 44.875).",
        "evidence": [
            "runs/round1/pod4_witness/data/seed_d7_3686.txt",
            "runs/round1/pod4_witness/data/seed_d6_1109.txt",
            "runs/round1/pod4_witness/POD_REPORT.json",
            "runs/round1/pod6_redteam/sync_witness_lean_results.json",
        ],
        "independently_reviewed": True,
    },
]

# Pod2 gate-passing candidate kills (reviewed from Pod2 lead report; fresh v6 pass confirmed by Pod6)
P2_KILL_IDS = [
    "P2-W01-BUDGETRAY", "P2-W01-DIAGTWIST", "P2-W02-POSET-CLOSURE-01", "P2-W03-CLIQUE-OH-CUTS",
    "P2-W03-THETA-GEOM-CAP", "P2-W06-LOOPED-HOM-MONOMIAL-V6-04", "P2-W09-GATE-MIRAGE-ALPHAOMEGA",
    "P2-W10-004", "P2-W15-CHIBARF-RATIO-T016", "P2-W15-THETA-RATIO-T004",
    "P2-W15-THETA-REFLECT-T097", "P2-W17-BULGE-THRESH", "P2-W17-RAW-UNION",
    "P2-W18-POSET-FEAS-01", "P2-W19-WINDOW-POINT", "P2-W21-ENTROPY-MIXTURE-T0081",
]
P2_KILLS = []
for cid in P2_KILL_IDS:
    c = p2c[cid]
    P2_KILLS.append({
        "candidate_id": cid, "category": c.get("category"), "reason": c.get("category_reason"),
        "manifest": str((ROUND1 / "pod2_vrana/candidates" / cid / "manifest.json").relative_to(CAMPAIGN)),
        "formal_v6_gate_passed": by_key[("pod2_vrana", cid)]["gate_passed"],
    })

POD1_KILLS = [
    {"candidate_id": "P1A-W2-AP-RADIAL-01",
     "reason": "Refuted as Vrana spectral point: S2 multiplicativity fails at C7^2 (10.1548277428 vs 10.6284594845), C5^2 (5 vs 5.6468525061), C7 x Cbar7 (7 vs 7.0729635841); numeric v6 gate passes (gate-sensitivity record only)."},
    {"candidate_id": "POD1F-W3-SHIFTRADIUS",
     "reason": "Exact strong-product multiplicative phi(G)=rho(I+A_G) is NOT a valid Theta upper bound: phi(P6)=1+2cos(pi/7)=2.8019377358<3=alpha(P6), phi(C7)=3<3.258840066218353, phi(C9)=3<4, phi(C7^2)=9<10; fails v6 gate0 P6,C9,C7,C7_sq."},
]

# ---------------------------------------------------------------- assemble JSON
gate_only = {"pod1_transplant": [], "pod2_vrana": [], "pod3_globald": []}
for pod in gate_only:
    for cid in audit["summaries"][pod]["gate_passed_ids"]:
        r = by_key[(pod, cid)]
        rawv = (r.get("gate_raw_output") or {}).get("values") or {}
        base = {
            "candidate_id": cid,
            "pod": pod,
            "species": r.get("species"),
            "manifest": r.get("manifest"),
            "evaluate_script": str(Path(r["manifest"]).parent / "evaluate.py"),
            "manifest_sha256": r.get("manifest_sha256"),
            "script_sha256": r.get("script_sha256"),
            "formal_v6_gate_passed": True,
            "independent_gate_passed": r.get("independent_passed"),
            "deterministic": r.get("deterministic"),
            "values": rawv,
            "margins": r.get("margins"),
        }
        if pod == "pod1_transplant":
            ex = GATE_ONLY[(pod, cid)]
            base.update({"classification": ex["class"], "reason": ex["reason"], "proof_verified_survivor": False})
        elif pod == "pod2_vrana":
            c = p2c[cid]
            if cid in POD2_PROVISIONAL:
                ex = POD2_PROVISIONAL[cid]
                base.update({"classification": ex["class"], "proof_obligation": ex["proof_obligation"],
                             "pod2_category": c.get("category"), "reason": c.get("category_reason"),
                             "proof_verified_survivor": False})
            else:
                base.update({"classification": "gate_only_refuted_or_control", "pod2_category": c.get("category"),
                             "reason": c.get("category_reason"), "proof_verified_survivor": False})
        else:
            c = p3c[cid]
            base.update({"classification": "gate_only_finite_level_diagnostic",
                         "metric_name": c.get("metric_name"), "claim": c.get("claim"),
                         "proof_verified_survivor": False})
        gate_only[pod].append(base)

verdicts = []
for r in audit["candidates"]:
    pod, cid = r["pod"], r["candidate_id"]
    if r.get("trusted_gate_pass"):
        if pod == "pod1_transplant":
            cls = GATE_ONLY[(pod, cid)]["class"]
        elif pod == "pod2_vrana":
            cls = POD2_PROVISIONAL[cid]["class"] if cid in POD2_PROVISIONAL else "gate_only_refuted_or_control"
        else:
            cls = "gate_only_finite_level_diagnostic"
    else:
        cls = "gate_failed"
    verdicts.append({"pod": pod, "candidate_id": cid, "manifest": r.get("manifest"),
                     "formal_v6_gate_passed": bool(r.get("gate_passed")),
                     "independent_gate_passed": bool(r.get("independent_passed")),
                     "classification": cls, "proof_verified_survivor": False,
                     "gate_failed_checks": r.get("gate_failed_checks")})

lean_files = []
for f in wl["pod5_lean_audit"]["files"]:
    inv_c = next(c for c in pod5["compiled_files"] if c["file"] == f["file"])
    decls = inv_c.get("declarations") or []
    if isinstance(decls, str):
        decls = json.loads(decls)
    axc = inv_c.get("axiom_checks") or []
    if isinstance(axc, str):
        axc = json.loads(axc)
    lean_files.append({
        "worker": f["worker"], "file": f["file"], "compile_log": f["log"],
        "exit_code": inv_c.get("exit_code"),
        "declaration_count": len(decls),
        "theorem_lemma_count": sum(1 for d in decls if d.get("kind") in ("theorem", "lemma")),
        "theorem_names": [d.get("name") for d in decls if d.get("kind") in ("theorem", "lemma")],
        "axiom_check_count": len(axc),
        "source_sha256": f.get("source_sha256"), "log_sha256": f.get("log_sha256"),
        "static_forbidden_tokens": f.get("forbidden_token_counts"),
        "all_declarations_in_source": f.get("all_declarations_in_source"),
    })

p5sum = wl["pod5_lean_audit"]
impossibility_entries = ERRATA + REFUTATIONS + [{
    "id": "R4",
    "kind": "reviewed_candidate_kill_ledger",
    "location": "Closure ledger (candidate-specific, not general theorems)",
    "statement": "Pod2 produced 16 v6-gate-passing tables that are refuted/invalid/control by explicit proof-level witnesses (Vrana P1-P4, C2/C4/Kronecker closure, validity phi(C6)<alpha(C6), phi(C4sqcupC5)<alpha, phi(C9)<sqrt(18), phi(C13)<sqrt(39), etc.); Pod1 P1A-W2-AP-RADIAL-01 and POD1F-W3-SHIFTRADIUS are likewise refuted. Full one-line reasons and values are in the JSON ledger; these are NOT survivors.",
    "evidence": ["runs/round1/pod2_vrana/POD_REPORT.json", "runs/round1/pod1_transplant/subteams/*/SUBTEAM_REPORT.json",
                 "runs/round1/pod6_redteam/sync_audit_results.json"],
    "independently_reviewed": True,
    "candidate_kills": {"pod2_gate_passing_kills": P2_KILLS, "pod1_gate_passing_kills": POD1_KILLS},
}]

reallocation = [
    {
        "id": "ORD-1", "dead_team": "pod1/additive_combinatorics", "agents": ["p1a-addcomb", "p1a-w1", "p1a-w2", "p1a-w3"],
        "basis": "No proof-verified survivor; one gate-only finite diagnostic (rho_3AP) and one refuted spectral point (AP radial). Additive-comb transplant dead as upper-bound engine.",
        "orders": [
            {"to": "PO-2 (P2-W22 MS-QUAD submultiplicativity proof)", "agents": ["p1a-w1", "p1a-w2"],
             "task": "Attack global strong-product submultiplicativity of phi(G)=1/min_Delta x^T(I+4/7 A_G)x; reproduce/refute finite tests and seek a counterexample pair or proof."},
            {"to": "PO-1 (P2-W04 closed-walk FCC global tensor closure)", "agents": ["p1a-addcomb", "p1a-w3"],
             "task": "Test tensor closure of C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ on small strong-product pairs; derive closure or produce a violating graph pair."},
        ],
    },
    {
        "id": "ORD-2", "dead_team": "pod1/algebraic_geometry", "agents": ["pod1-alggeom", "p1b-w1", "p1b-w2", "p1b-w3"],
        "basis": "No survivor; VP!=VNP flat-vs-contracting literal dichotomy unverifiable as stated; auxiliary-polynomial/CLP operations killed at >=5^d>vartheta(C7).",
        "orders": [
            {"to": "fresh Pod-1 transplant T-1", "agents": ["pod1-alggeom", "p1b-w1", "p1b-w2", "p1b-w3"],
             "task": "New auxiliary-polynomial / higher-order slice-rank operation with an all-d rate strictly below vartheta(C7); must beat the exact 5^d bound and pass Species-1/2 gate."},
        ],
    },
    {
        "id": "ORD-3", "dead_team": "pod1/operator_spaces", "agents": ["pod1-opspace", "p1c-w1", "p1c-w2", "p1c-w3"],
        "basis": "No survivor; POD1C-FINITE-POSET-ANSATZ is gate-only defined on finite poset/few products with global closure OPEN; Schatten/operator-space families killed far above vartheta or as artefacts.",
        "orders": [
            {"to": "PO-1b (extend POD1C finite-poset ansatz globally)", "agents": ["pod1-opspace", "p1c-w3", "p1c-w1"],
             "task": "Either define C(G) for all finite graphs and prove Vrana V1-V3/Kronecker closure for the c=0.30685 ansatz, or produce an explicit product/co-homomorphism violation."},
            {"to": "PO-2 (P2-W22 MS-QUAD submultiplicativity)", "agents": ["p1c-w2"],
             "task": "Independent counterexample search / Hilbert-space proof attempt for MS-QUAD submultiplicativity."},
        ],
    },
    {
        "id": "ORD-4", "dead_team": "pod1/quantum_information", "agents": ["pod1-qinfo", "p1e-w1", "p1e-w2", "p1e-w3"],
        "basis": "No survivor; six candidates all fail gate, primary-source audit found no graph-spectrum Vrana analogue of VP!=VNP; non-signaling/fractional packing collapses to closed Buckets 1/3.",
        "orders": [
            {"to": "fresh Pod-1 transplant T-2", "agents": ["pod1-qinfo", "p1e-w1", "p1e-w2", "p1e-w3"],
             "task": "New quantum/non-signaling-derived global functional with a concrete broken closed assumption and all-d proof; do not reuse flat/Hilbert or fractional-packing structures."},
        ],
    },
    {
        "id": "ORD-5", "dead_team": "pod1/spectral_limits", "agents": ["pod1-limits", "p1f-w1", "p1f-w2", "p1f-w3"],
        "basis": "No survivor; all four candidates fail current gate; shifted spectral radius refuted (phi(P6)=2.80194<3, phi(C7)=3<3.25884); theta interpolation families flat/killed.",
        "orders": [
            {"to": "PO-1 (P2-W04 closure)", "agents": ["pod1-limits", "p1f-w2"],
             "task": "Use exact spectra of C7 strong powers / theta bodies to test closure of the P2-W04 corner."},
            {"to": "PO-2 (P2-W22 submultiplicativity)", "agents": ["p1f-w1", "p1f-w3"],
             "task": "Use spectral/large-graph limits to find a submultiplicativity counterexample or prove it."},
        ],
    },
    {
        "id": "ORD-6", "dead_team": "pod1/statistical_mechanics", "agents": ["pod1-statmech", "p1d-w1", "p1d-w2", "p1d-w3"],
        "basis": "No survivor; hard-core/Mayer/cluster/Lee-Yang families killed (fails submultiplicativity/monotonicity; exact roots give only Turan lower bounds).",
        "orders": [
            {"to": "fresh Pod-1 transplant T-3", "agents": ["pod1-statmech", "p1d-w1", "p1d-w2", "p1d-w3"],
             "task": "New all-d statistical-mechanics/entropy mechanism with rate below vartheta(C7); must exhibit signed cancellation beyond hard-core free energy."},
        ],
    },
    {
        "id": "ORD-7", "dead_team": "pod2/killed-mechanism workers (17)", "agents": [
            "p2-w01", "p2-w03", "p2-w05", "p2-w06", "p2-w07", "p2-w08", "p2-w09", "p2-w10", "p2-w11",
            "p2-w12", "p2-w13", "p2-w14", "p2-w15", "p2-w16", "p2-w17", "p2-w20", "p2-w21"],
        "basis": "76 gate failures + 16 gate-passing scientific kills; no proof-verified survivor. Only p2-w04 and p2-w22 remain as gate-only provisional leads (PO-1/PO-2); p2-w23 audit retained; p2-w02/w18/w19 exact-feasibility retained in support.",
        "orders": [
            {"to": "PO-1 (p2-w04 leading)", "agents": ["p2-w01", "p2-w03", "p2-w05", "p2-w06", "p2-w07", "p2-w08", "p2-w09", "p2-w10", "p2-w11"],
             "task": "Attack global tensor closure of the closed-walk FCC corner; independent replication of the 14-key numbers and counterexample search."},
            {"to": "PO-2 (p2-w22 leading)", "agents": ["p2-w12", "p2-w13", "p2-w14", "p2-w15", "p2-w16", "p2-w17", "p2-w20", "p2-w21"],
             "task": "Attack global submultiplicativity of the Motzkin-Straus quadratic tilt; seek explicit C7^a x C7^b counterexample or proof."},
        ],
    },
    {
        "id": "ORD-8", "dead_team": "pod3/all 23 workers (finite-diagnostic program)", "agents": [
            "p3-w01", "p3-w02", "p3-w03", "p3-w04", "p3-w05", "p3-w06", "p3-w07", "p3-w08", "p3-w09",
            "p3-w10", "p3-w11", "p3-w12", "p3-w13", "p3-w14", "p3-w15", "p3-w16", "p3-w17", "p3-w18",
            "p3-w19", "p3-w20", "p3-w21", "p3-w22", "p3-w23"],
        "basis": "All 17 official candidates are finite d=4..7 diagnostics on five fixed record codes; 13 pass numeric gate, none is an all-d certificate/Theta bound; canonical recomputation corrected the literal 3-coset claim.",
        "orders": [
            {"to": "PO-1 (P2-W04 closure)", "agents": ["p3-w04", "p3-w05", "p3-w07", "p3-w09", "p3-w10", "p3-w11", "p3-w13", "p3-w16"],
             "task": "Try to turn global Fourier/B0 diagnostics into an input to closure/counterexample search for the P2-W04 corner."},
            {"to": "PO-2 (P2-W22 submultiplicativity)", "agents": ["p3-w17", "p3-w19", "p3-w21", "p3-w22", "p3-w15", "p3-w06", "p3-w08", "p3-w14"],
             "task": "Numerical counterexample search for MS-QUAD strong-product submultiplicativity using Fourier/additive structure; reject any finite-only claim as proof."},
            {"to": "fresh Pod-1 transplant T-4", "agents": ["p3-w01", "p3-w02", "p3-w03", "p3-w12", "p3-w18", "p3-w20", "p3-w23"],
             "task": "New all-d global-in-d obstruction on all 7^d coordinates (not finite diagnostics on fixed record codes); must pass Species-1 gate v6."},
        ],
    },
    {
        "id": "ORD-9", "dead_team": "pod4/witness-lab and pod5/Lean (NOT dead)", "agents": [],
        "basis": "Productive non-candidate infrastructure: 19 verified records (d6 1118, d8 12143 etc.), exact rank-deficient/flat/slice counterexamples; 25 compiled scratch Lean files with 262 axiom checks.",
        "orders": [
            {"to": "retain and attach to PO-1/PO-2", "agents": ["pod4-witness", "pod5-lean"],
             "task": "Pod4 continues exact witness/counterexample verification for any proposed graph counterexample or new record; Pod5 formalizes only claims that survive independent proof audit (no survivor-specific lemmas were queued)."},
        ],
    },
]

sync_json = {
    "campaign": CAMPAIGN.name,
    "round": 1,
    "timeline": {"tree": "c5f2cc0dd3e255de", "tasks": ["pod6-redteam", "sync1"]},
    "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    "gate": audit["gate"],
    "audit_summary": {
        "pods_audited": ["pod1_transplant", "pod2_vrana", "pod3_globald", "pod4_witness", "pod5_lean", "pod6_redteam"],
        "candidates_audited_total": len(audit["candidates"]),
        "candidate_counts_by_pod": {k: v["total"] for k, v in audit["summaries"].items()},
        "formal_v6_gate_passed_total": sum(v["gate_passed"] for v in audit["summaries"].values()),
        "formal_gate_passed_by_pod": {k: v["gate_passed"] for k, v in audit["summaries"].items()},
        "independent_gate_passed_total": sum(v["independent_passed"] for v in audit["summaries"].values()),
        "gate_vs_independent_mismatches": 0,
        "nondeterministic_candidates": 0,
        "stale_shipped_gate_records": {k: v["stale_shipped_gate"] for k, v in audit["summaries"].items()},
        "proof_verified_survivors": 0,
        "gate_only_passer_total": sum(len(v) for v in gate_only.values()),
        "gate_only_by_pod": {k: len(v) for k, v in gate_only.items()},
        "lean_compiled_files": p5sum["compiled_files_total"],
        "lean_compiled_files_passed": p5sum["compiled_files_passed"],
        "lean_axiom_checks": p5sum["total_axiom_checks_from_logs"],
        "lean_theorem_lemma_declarations": sum(f["theorem_lemma_count"] for f in lean_files),
        "verified_pod4_records": ["d6 M=1118 (two distinct sets)", "d8 M=12143", "d8 M=12119", "d8 M=12111", "d8 M=10633 periodic"],
        "impossibility_append_candidates": len(impossibility_entries),
    },
    "survivors": [],
    "survivor_verdict": "ZERO proof-verified survivors. All 34 formal v6 gate passers are gate-only (2 open proof obligations + finite diagnostics/controls + 17 explicitly refuted gate-passing tables); no candidate has a proved global definition and closure with an all-d certificate.",
    "gate_only_passers": gate_only,
    "candidate_verdicts": verdicts,
    "lean_lemmas": {
        "summary": {
            "compiled_files": p5sum["compiled_files_total"],
            "all_compiled_files_pass_static_and_log_audit": p5sum["all_compiled_files_pass"],
            "total_declarations": p5sum["total_declarations_in_compiled_files"],
            "theorem_lemma_declarations": sum(f["theorem_lemma_count"] for f in lean_files),
            "axiom_checks_from_logs": p5sum["total_axiom_checks_from_logs"],
            "allowed_axioms": ["propext", "Classical.choice", "choice", "Quot.sound"],
            "forbidden_tokens_in_sources": {"sorry": 0, "admit": 0, "axiom": 0, "unsafe": 0, "native_decide": 0},
            "staging_build_exit_zero": all(v["build_exit_0"] for v in p5sum["staging"]["build_logs"].values()),
            "note": "Scratch-library lemmas compiled in Pod5 staging; not new Theta(C7) bounds. Some modules re-prove/package existing ShannonC7 results (p5-w11,w13,w15,w19,w20,w21,w22,w23 per Pod5 report).",
            "inventory_path": "runs/round1/pod5_lean/LEAN_INVENTORY.json",
            "report_path": "runs/round1/pod5_lean/ROUND1_REPORT.md",
        },
        "files": lean_files,
    },
    "impossibility_theorems": impossibility_entries,
    "reallocation_orders": reallocation,
    "pod4_witness_notes": {
        "records": wl["pod4_witness_audit"].get("d6_M1118_pair_relations"),
        "flat_spectrum": POD4_FLAT,
        "periodic_d8_M10633": POD4_PERIODIC,
        "slice_counterexample_empty_slices": {k: v["empty_1d_slices"] for k, v in POD4_SLICE.items()},
        "note": "Verified non-candidate notes; Pod4 submitted no candidates.",
    },
    "audit_evidence_paths": [
        "runs/round1/pod6_redteam/sync_snapshot.json",
        "runs/round1/pod6_redteam/sync_audit_results.json",
        "runs/round1/pod6_redteam/sync_witness_lean_results.json",
        "runs/round1/pod6_redteam/sync_extra_linear_results.json",
    ],
}

# ---------------------------------------------------------------- SYNC_01.md
lines = []
lines.append("# SYNC_01 — Round 1 hard-sync audit (Pod 6 red-team)")
lines.append("")
lines.append("## 1. Surviving candidates (proof-verified)")
lines.append("")
lines.append("**Zero proof-verified survivors.** Gate v6 (`sha256 d09b9a48…`, selftest 16/16) was rerun fresh on all "
             "135 candidate manifests across Pods 1–3 (Pod 4/5 submitted no candidates). All 135 fresh runs were "
             "deterministic, the independent Pod-6 v6 checker agreed with the shared verifier on all 135, and all "
             "shipped older `gate_result.json` records were treated as stale. **34 candidates pass the formal numeric "
             "gate v6, and all 34 are gate-only — none has a proved global definition plus closure and an all-d "
             "certificate. No candidate is admitted to the survivor pool.**")
lines.append("")
lines.append("Pod counts: Pod1 24 audited → 3 formal passes (all gate-only/refuted); Pod2 94 → 18 formal passes "
             "(2 open-proof provisional + 16 refuted/invalid/control); Pod3 17 → 13 formal passes (all finite-level "
             "diagnostics, not all-d certificates); Pod4 0 candidates (witness lab); Pod5 0 candidates (Lean staging).")
lines.append("")
lines.append("### Gate-only passers (NOT survivors)")
lines.append("")
lines.append("#### Pod 1 — 3 formal v6 passes (all excluded from survivors)")
lines.append("")
lines.append("| candidate_id | species | exact reported numbers | classification |")
lines.append("|---|---|---|---|")
for g in gate_only["pod1_transplant"]:
    v = g["values"]
    if g["species"] == "species1":
        nums = ", ".join(f"{k}={v[k]:.10f}" for k in ("d4", "d5", "d6", "d7"))
    else:
        nums = (f"C7={v['C7']:.10f}, Cbar7={v['Cbar7']:.10f}, C5={v['C5']:.10f}, "
                f"C7_sq={v['C7_sq']:.10f}, C7xCbar7={v['C7_x_Cbar7']:.10f}")
    lines.append(f"| `{g['candidate_id']}` | {g['species']} | {nums} | {g['classification']} |")
lines.append("")
lines.append("Evidence paths: `runs/round1/pod1_transplant/subteams/additive_combinatorics/agents/p1a-w2/candidates/ap_density_radial/manifest.json`, "
             "`…/p1a-w3/candidates/three_ap_surplus/manifest.json`, "
             "`runs/round1/pod1_transplant/subteams/operator_spaces/agents/p1c-w3/candidates/finite_poset_ansatz/manifest.json`. "
             "The only open proof questions are POD1C's global definition/closure (PO-1b) and the finite diagnostic is not an upper bound.")
lines.append("")
lines.append("#### Pod 2 — 18 formal v6 passes = 2 gate-only provisional + 16 refuted/invalid/control")
lines.append("")
lines.append("**Two provisional gate-only tables (unproved global closure; NOT survivors):**")
lines.append("")
lines.append("| candidate_id | C7 | Cbar7 | C5 | C7_sq | C7xCbar7 | proof obligation |")
lines.append("|---|---|---|---|---|---|---|")
for g in gate_only["pod2_vrana"]:
    if g["classification"].startswith("gate_only_provisional"):
        v = g["values"]
        lines.append(f"| `{g['candidate_id']}` | {v['C7']:.10f} | {v['Cbar7']:.10f} | {v['C5']:.10f} | "
                     f"{v['C7_sq']:.10f} | {v['C7_x_Cbar7']:.10f} | {g['proof_obligation']} |")
lines.append("")
lines.append("Paths: `runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/` and "
             "`runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/` (manifest.json, evaluate.py, output.json). "
             "Both pass all 14-key v6 inequalities; finite checks do not prove the missing closure/submultiplicativity.")
lines.append("")
lines.append("**16 gate-passing scientific kills (refuted/invalid/control; NOT survivors):**")
lines.append("")
lines.append("| candidate_id | category | decisive obstruction (from Pod2 proof-level audit) |")
lines.append("|---|---|---|")
for k in P2_KILLS:
    reason = (k["reason"] or "").replace("|", "/")
    lines.append(f"| `{k['candidate_id']}` | {k['category']} | {reason} |")
lines.append("")
lines.append("#### Pod 3 — 13 formal v6 passes = finite-level d=4..7 diagnostics (NOT survivors, no all-d certificate)")
lines.append("")
lines.append("| candidate_id | metric | d4 | d5 | d6 | d7 |")
lines.append("|---|---|---|---|---|---|")
for g in gate_only["pod3_globald"]:
    v = g["values"]
    lines.append(f"| `{g['candidate_id']}` | {g.get('metric_name')} | {v['d4']:.8g} | {v['d5']:.8g} | {v['d6']:.8g} | {v['d7']:.8g} |")
lines.append("")
lines.append("Every Pod3 claim explicitly states it is a finite-level diagnostic on the five fixed record codes, not a "
             "Theta(C7) bound; `P3-PHASE-KILL` is a known Bucket-22 diagnostic. Paths: `runs/round1/pod3_globald/candidates_lead/<id>/`.")
lines.append("")
lines.append("Exact machine-readable values, margins, hashes and per-candidate verdicts are in `SYNC_01.json` "
             "(full audit: `runs/round1/pod6_redteam/sync_audit_results.json`; snapshot: `sync_snapshot.json`).")
lines.append("")
lines.append("## 2. Newly compiled Lean lemmas")
lines.append("")
lines.append(f"Pod 5 compiled **{p5sum['compiled_files_total']} scratch Lean 4 files** in its staging tree, all `exit_code=0`; "
             f"Pod 6 statically verified all 25 sources and logs: **{p5sum['total_axiom_checks_from_logs']} `#print axioms` checks**, "
             "all axioms in `{propext, choice/Classical.choice, Quot.sound}`, no `sorryAx`, and 0 occurrences of "
             "`sorry`, `admit`, `axiom`, `unsafe`, `native_decide` in comment/string-stripped sources. "
             "These are scratch-library lemmas, **not new Θ(C₇) bounds**; several modules re-prove/package existing "
             "`ShannonC7/` results (p5-w11, w13, w15, w19, w20, w21, w22, w23 per Pod5 report).")
lines.append("")
lines.append("Module paths below are relative to `runs/round1/pod5_lean/`.")
lines.append("")
lines.append("| worker | module file | thm+lemma decls | all decls | axiom checks |")
lines.append("|---|---|---|---:|---:|")
for f in lean_files:
    lines.append(f"| {f['worker']} | `{f['file']}` | {f['theorem_lemma_count']} | {f['declaration_count']} | {f['axiom_check_count']} |")
lines.append("")
lines.append(f"Totals: {sum(f['theorem_lemma_count'] for f in lean_files)} theorem+lemma declarations "
             f"({sum(f['declaration_count'] for f in lean_files)} all declarations). "
             "Inventory: `runs/round1/pod5_lean/LEAN_INVENTORY.json`; report: `runs/round1/pod5_lean/ROUND1_REPORT.md`; "
             "full theorem names and hashes: `SYNC_01.json` and `runs/round1/pod6_redteam/sync_witness_lean_results.json`.")
lines.append("")
lines.append("## 3. Newly proved impossibility theorems proposed for the master map")
lines.append("")
lines.append("Only independently reviewed entries are listed; full text and evidence are in "
             "`MASTER_OBSTRUCTION_MAP_APPEND_01.md` (proposed append, master map not edited).")
lines.append("")
for e in ERRATA + REFUTATIONS:
    lines.append(f"- **{e['id']} ({e['kind']}) — {e['location']}:** {e['statement']}")
lines.append("- **R4 (reviewed candidate kills):** 16 Pod2 gate-passing tables and 2 Pod1 gate-passing tables are refuted/control "
             "by explicit proof-level witnesses (Vrana axioms, tensor closure, validity failures); ledger in the append and `SYNC_01.json`. "
             "Candidate-specific kills, not general theorems.")
lines.append("")
lines.append("No new all-d Θ(C₇) upper bound, corridor move, or general impossibility theorem beyond these reviewed corrections/refutations was established.")
lines.append("")
lines.append("## 4. Reallocation orders for dead sub-teams")
lines.append("")
lines.append("All upper-bound sub-teams are dead as proof-producing programs (zero proof-verified survivors). "
             "Only Pod2's two gate-only provisional tables create proof obligations PO-1 (P2-W04 global tensor closure), "
             "PO-1b (POD1C finite-poset global definition/closure) and PO-2 (P2-W22 global submultiplicativity). "
             "Pod4 witness lab and Pod5 Lean staging are retained (not dead).")
lines.append("")
lines.append("| order | dead team | agents | reallocation |")
lines.append("|---|---|---|---|")
lines.append("| ORD-1 | pod1/additive_combinatorics | 4 (`p1a-addcomb`,`p1a-w1`,`p1a-w2`,`p1a-w3`) | 2 → PO-2 (p1a-w1,w2); 2 → PO-1 (p1a-addcomb,w3) |")
lines.append("| ORD-2 | pod1/algebraic_geometry | 4 (`pod1-alggeom`,`p1b-w1..w3`) | 4 → fresh Pod-1 transplant T-1 (new auxiliary-polynomial/slice-rank operation at rate <ϑ) |")
lines.append("| ORD-3 | pod1/operator_spaces | 4 (`pod1-opspace`,`p1c-w1..w3`) | 3 → PO-1b (extend POD1C globally); 1 (p1c-w2) → PO-2 |")
lines.append("| ORD-4 | pod1/quantum_information | 4 (`pod1-qinfo`,`p1e-w1..w3`) | 4 → fresh Pod-1 transplant T-2 (new quantum/non-signaling global functional) |")
lines.append("| ORD-5 | pod1/spectral_limits | 4 (`pod1-limits`,`p1f-w1..w3`) | 2 → PO-1 (pod1-limits,p1f-w2); 2 → PO-2 (p1f-w1,p1f-w3) |")
lines.append("| ORD-6 | pod1/statistical_mechanics | 4 (`pod1-statmech`,`p1d-w1..w3`) | 4 → fresh Pod-1 transplant T-3 (new all-d statistical-mechanics/entropy mechanism) |")
lines.append("| ORD-7 | Pod2 killed-mechanism workers | 17 (`p2-w01,w03,w05,w06,w07,w08,w09,w10,w11,w12,w13,w14,w15,w16,w17,w20,w21`) | 9 → PO-1 under p2-w04; 8 → PO-2 under p2-w22; p2-w23 audit and p2-w02/w18/w19 feasibility support retained |")
lines.append("| ORD-8 | Pod3 all workers (finite-diagnostic program) | 23 (`p3-w01..p3-w23`) | 8 → PO-1; 8 → PO-2; 7 → fresh Pod-1 transplant T-4 (all-d global-in-d obstruction) |")
lines.append("| ORD-9 | Pod4 witness lab / Pod5 Lean | 24 + 24 | retained, not dead; Pod4 verifies witnesses for PO-1/PO-2; Pod5 formalizes only independently surviving claims |")
lines.append("")
lines.append("Agent-level splits for ORD-7/ORD-8 and exact task statements are in `SYNC_01.json` `reallocation_orders`.")
lines.append("")

(CAMPAIGN / "SYNC_01.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
(CAMPAIGN / "SYNC_01.json").write_text(json.dumps(sync_json, indent=2) + "\n", encoding="utf-8")

# ---------------------------------------------------------------- append file
ap = []
ap.append("# MASTER_OBSTRUCTION_MAP_APPEND_01 — reviewed impossibilities / errata candidates (proposed, NOT applied)")
ap.append("")
ap.append("Round-1 hard-sync output of Pod 6 (`pod6-redteam`). The root integrates this append; **Pod 6 did not edit "
          "`MASTER_OBSTRUCTION_MAP_2026-12-20.md`**. Every entry below was reviewed against its evidence by Pod 6; "
          "gate v6 sha256 `d09b9a486826ac874b250b327030e2d8da8f55198d1dd5517b805c4cfc5f1396`, selftest 16/16. "
          "Only verified errata, refutations and candidate-specific kills are included; no unproved provisional table is listed as a theorem.")
ap.append("")
ap.append("## A. Verified errata / benchmark corrections")
ap.append("")
for e in ERRATA:
    ap.append(f"### {e['id']} — {e['location']}")
    ap.append("")
    ap.append(e["statement"])
    ap.append("")
    ap.append("Evidence: " + "; ".join(f"`{p}`" for p in e["evidence"]))
    ap.append("")
ap.append("## B. Verified structural refutations / impossibility candidates")
ap.append("")
for e in REFUTATIONS:
    ap.append(f"### {e['id']} — {e['location']}")
    ap.append("")
    ap.append(e["statement"])
    ap.append("")
    ap.append("Evidence: " + "; ".join(f"`{p}`" for p in e["evidence"]))
    ap.append("")
ap.append("## C. Verified candidate-specific kills (gate-passing tables rejected by proof-level audit)")
ap.append("")
ap.append("These are **not** new general theorems; they are reviewed refutations of specific v6-gate-passing tables and must not enter the survivor pool.")
ap.append("")
ap.append("### Pod2 (16 gate-passing kills; full reasons in `runs/round1/pod2_vrana/POD_REPORT.json`)")
ap.append("")
for k in P2_KILLS:
    reason = (k["reason"] or "").replace("\n", " ")
    ap.append(f"- **`{k['candidate_id']}`** ({k['category']}): {reason}")
ap.append("")
ap.append("### Pod1 (gate-passing tables refuted/not spectral points)")
ap.append("")
for k in POD1_KILLS:
    ap.append(f"- **`{k['candidate_id']}`**: {k['reason']}")
ap.append("")
ap.append("### Note on the two Pod2 provisional tables (NOT appended as theorems)")
ap.append("")
ap.append("`P2-W04-CLOSEDWALK-FCC` and `P2-W22-MS-QUAD-47` pass the numeric v6 gate but lack a proof of global tensor "
          "closure (P2-W04) / global strong-product submultiplicativity (P2-W22). They are listed in `SYNC_01.md` §1 as "
          "gate-only with proof obligations PO-1/PO-2 and must not be cited as results.")
ap.append("")
ap.append("### Excluded as unreviewed / unsupported")
ap.append("")
ap.append("- `P2-W02-POSET-CLOSURE-01`, `P2-W18-POSET-FEAS-01`, `P2-W19-WINDOW-POINT`: explicit finite feasibility controls, no all-graph functional.")
ap.append("- Pod3 all 13 gate-passing candidates: finite d=4..7 diagnostics on fixed records, not all-d certificates or Θ bounds.")
ap.append("- `P1A-W3-SPECIES1-THREE-AP-SURPLUS`: finite diagnostic, not an upper bound; `POD1C-FINITE-POSET-ANSATZ`: finite-poset ansatz, no global closure.")
ap.append("- d8 M=12127: prose/metadata only, no explicit coordinates in checkout; not accepted.")
ap.append("- Pod4 flat-spectrum Fourier values are float64 DFT (exact zero-conflict membership verified); do not quote as exact algebraic values.")
ap.append("")
ap.append("## D. Verification trail")
ap.append("")
ap.append("- Gate: `checks/verify_candidate.py` v6 `d09b9a48…`; fresh-process reruns of all 135 candidate manifests: `runs/round1/pod6_redteam/sync_audit_results.json`.")
ap.append("- Witness/Lean: `runs/round1/pod6_redteam/sync_witness_lean_results.json`; linear/rank extra check: `sync_extra_linear_results.json`.")
ap.append("- File hash snapshot at barrier: `runs/round1/pod6_redteam/sync_snapshot.json`.")
ap.append("- Pod reports: `pod1_transplant/subteams/*/SUBTEAM_REPORT.json`, `pod2_vrana/POD_REPORT.json`, `pod3_globald/POD_REPORT.json`, `pod4_witness/POD_REPORT.json`, `pod5_lean/ROUND1_REPORT.md` + `LEAN_INVENTORY.json`.")
ap.append("")
(CAMPAIGN / "MASTER_OBSTRUCTION_MAP_APPEND_01.md").write_text("\n".join(ap) + "\n", encoding="utf-8")

print(json.dumps({
    "SYNC_01.md": len(lines), "SYNC_01.json_keys": list(sync_json.keys()),
    "append_lines": len(ap),
    "survivors": 0, "gate_only": {k: len(v) for k, v in gate_only.items()},
    "lean_files": len(lean_files),
}, indent=2))
