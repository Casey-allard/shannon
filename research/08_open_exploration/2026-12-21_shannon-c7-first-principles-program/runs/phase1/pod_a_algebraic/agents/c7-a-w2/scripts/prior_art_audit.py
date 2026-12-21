#!/usr/bin/env python3
"""Prior-art audit for the PSD box-secant / Theta_box closure.

Collects exact file/line quotes (read-only) from Stage 18, Stage 27, and the Phase-0 Pod A
reports, so that the Phase-1 claims can be labeled prior-art vs genuinely new.
"""
import json
import os
import re
import sys


def repo_root():
    p = os.path.dirname(os.path.abspath(__file__))
    while p != os.path.dirname(p):
        if os.path.isdir(os.path.join(p, "research", "05_exact_theta_stages")):
            return p
        p = os.path.dirname(p)
    raise RuntimeError("repo root not found")


FILES = {
    "stage27_spectrum": (
        "research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round1_proposals/spectrum_proposals.md",
        [r"mathrm\{Box\}", r"Theorem 3\.1", r"Theorem 3\.2", r"circulant", r"rank_\+",
         r"Sub-Lemma 3\.2", r"Haemers", r"Continuous-Torus", r"D_7 \\times D_7", r"break.*B1",
         r"rank\s*`?24", r"14", r"rank-10|rank `10|rank 10"],
    ),
    "stage27_blueprint": (
        "research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/GRAND_THEORY_BLUEPRINT.md",
        [r"\*\*B1\*\*", r"\*\*B12\*\*", r"Phi_\{\\mathrm\{Box\}\}|\\Phi_\{\\mathrm\{Box\}\}"],
    ),
    "stage27_round2_audit": (
        "research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round2_adversarial_repair/ROUND2_FORMAL_VERIFICATION_NOTES.md",
        [r"Thm 3\.1", r"Thm 3\.2", r"circulant", r"rank.*14", r"24", r"rank-14", r"x_2\^?\{?\\mathrm\{circ\}\}?"],
    ),
    "stage27_repair_spectrum": (
        "research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round2_adversarial_repair/REPAIR_SPECTRUM.md",
        [r"circulant", r"H_7", r"14", r"72", r"24", r"rank"],
    ),
    "stage27_program1q": (
        "research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round3_blueprint/PROGRAM1Q_TRACIAL_AND_PROGRAM3_TENT_HOLEVO.md",
        [r"Gate 4A", r"Gate 4B", r"rank\s*`?41", r"\*\*36\*\*", r"d_svc|d_\{\\mathrm\{svc\}\}", r"Sub-Lemma 3\.2"],
    ),
    "stage27_dichotomy": (
        "research/05_exact_theta_stages/stage27_exact_theta_c7_seminar/round3_blueprint/EXACT_SOLUTION_DICHOTOMY_AND_FALSIFIABILITY.md",
        [r"\*\*D7\*\*", r"Phi_\{\\mathrm\{Box\}\}|\\Phi_\{\\mathrm\{Box\}\}", r"rank", r"36"],
    ),
    "stage18_dossier": (
        "research/02_discovery_stages/stage18/STAGE18_DOSSIER.md",
        [r"49 . 10|49\\times 10|49 × 10", r"Phi_\{\\mathrm\{Box\}\}|\\Phi_\{\\mathrm\{Box\}\}",
         r"Open Question 2", r"Theorem 3B\.1|Thm 3B\.1", r"Theorems 4B\.1|Thm 4B\.1", r"Block-Simplex",
         r"d_\{\\mathrm\{svc\}\}|d_\{svc\}|d_svc", r"rank-41|rank `41|rank 41"],
    ),
    "stage18_geometry_r4b": (
        "research/02_discovery_stages/stage18/round4/geometry_r4b.md",
        [r"minimum circulant rank", r"72", r"124", r"Block-Simplex", r"G4B\.1", r"V_\{?41\}?",
         r"41", r"36", r"circulant", r"d_\{\\mathrm\{svc\}\}|d_\{svc\}", r"quadratic|14\^2|14 \* 2"],
    ),
    "stage18_geometry_r3": (
        "research/02_discovery_stages/stage18/round3/geometry_r3.md",
        [r"d_\{\\mathrm\{svc\}\}|d_\{svc\}", r"witness_svc_c7_2_r10", r"11 <", r"canonical", r"rank"],
    ),
    "phase0_pod_a_report": (
        "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_a_algebraic/POD_REPORT.md",
        [r"box-secant", r"Theta_box|Theta_\{?box\}?|\\Theta_\{\\mathrm\{Box\}\}", r"Delsarte", r"r_\+", r"Missing lemma"],
    ),
    "phase0_pod_a_lead_readme": (
        "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_a_algebraic/agents/lead/README.md",
        [r"asymptotic closure", r"Theta_box|Theta_\{?box\}|\\Theta_\{?\\mathrm\{Box\}\}?", r"r_\+", r"submultiplicativity"],
    ),
    "phase0_synthesis": (
        "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/PHASE0_SYNTHESIS.md",
        [r"PSD box", r"Theta_box|\\Theta_\{\\mathrm\{Box\}\}", r"closure", r"power law", r"r_\+"],
    ),
}


def main():
    root = repo_root()
    out = {"repo_root": root, "files": {}}
    for key, (rel, patterns) in FILES.items():
        path = os.path.join(root, rel)
        rec = {"path": rel, "exists": os.path.exists(path), "matches": []}
        if rec["exists"]:
            with open(path, "r", errors="replace") as f:
                lines = f.read().splitlines()
            regs = [re.compile(p) for p in patterns]
            for i, line in enumerate(lines, 1):
                if any(r.search(line) for r in regs):
                    txt = line.strip()
                    if len(txt) > 400:
                        txt = txt[:400] + " ..."
                    rec["matches"].append({"line": i, "text": txt})
        out["files"][key] = rec
        print(f"{key}: {len(rec['matches'])} matches in {rel}", file=sys.stderr)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
