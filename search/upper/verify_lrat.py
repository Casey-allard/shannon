#!/usr/bin/env python3
"""Standalone zero-dependency ASCII LRAT RUP proof checker."""

import hashlib
import json
import os
import sys
import time


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_cnf(cnf_path: str):
    num_vars = None
    num_clauses = None
    clauses = {}
    cid = 0
    cur = []

    with open(cnf_path, "r", encoding="utf-8") as f:
        for line_no, raw in enumerate(f, 1):
            line = raw.strip()
            if not line or line.startswith("c"):
                continue
            if line.startswith("p "):
                parts = line.split()
                if len(parts) != 4 or parts[1] != "cnf":
                    raise ValueError(f"{cnf_path}:{line_no}: malformed p header: {line}")
                num_vars = int(parts[2])
                num_clauses = int(parts[3])
                continue
            if num_vars is None:
                raise ValueError(f"{cnf_path}:{line_no}: clause before p header")
            for tok in line.split():
                lit = int(tok)
                if lit == 0:
                    cid += 1
                    clauses[cid] = tuple(cur)
                    cur = []
                else:
                    if abs(lit) > num_vars:
                        raise ValueError(f"{cnf_path}:{line_no}: literal {lit} > num_vars {num_vars}")
                    cur.append(lit)

    if cur:
        raise ValueError(f"{cnf_path}: unterminated trailing clause")
    if cid != num_clauses:
        raise ValueError(f"{cnf_path}: expected {num_clauses} clauses, parsed {cid}")
    return num_vars, num_clauses, clauses


def verify_lrat(cnf_path: str, lrat_path: str) -> dict:
    t0 = time.monotonic()
    num_vars, num_clauses, clauses = parse_cnf(cnf_path)

    # assign[v] in {0: unassigned, 1: true, -1: false}, indexed by var 1..num_vars
    assign = [0] * (num_vars + 1)

    add_steps = 0
    del_steps = 0
    deleted_clauses = 0
    total_hints = 0
    max_active = len(clauses)
    derived_empty = False
    empty_cid = None
    last_cid = num_clauses

    with open(lrat_path, "r", encoding="utf-8") as f:
        for line_no, raw in enumerate(f, 1):
            line = raw.strip()
            if not line or line.startswith("c"):
                continue
            toks = line.split()
            if len(toks) < 3:
                raise ValueError(f"{lrat_path}:{line_no}: malformed line: {line}")
            cid = int(toks[0])

            if toks[1] == "d":
                del_steps += 1
                if toks[-1] != "0":
                    raise ValueError(f"{lrat_path}:{line_no}: deletion missing trailing 0")
                for tok in toks[2:-1]:
                    did = int(tok)
                    if did not in clauses:
                        raise ValueError(f"{lrat_path}:{line_no}: delete missing clause id {did}")
                    del clauses[did]
                    deleted_clauses += 1
                continue

            add_steps += 1
            if cid <= last_cid or cid in clauses:
                raise ValueError(f"{lrat_path}:{line_no}: non-monotonic or duplicate cid {cid}")
            last_cid = cid

            try:
                z1 = toks.index("0", 1)
            except ValueError:
                raise ValueError(f"{lrat_path}:{line_no}: missing first 0 terminator")
            if toks[-1] != "0":
                raise ValueError(f"{lrat_path}:{line_no}: missing second 0 terminator")

            lits = [int(x) for x in toks[1:z1]]
            hints = [int(x) for x in toks[z1 + 1 : -1]]
            total_hints += len(hints)

            # Check literals range
            for lit in lits:
                if lit == 0 or abs(lit) > num_vars:
                    raise ValueError(f"{lrat_path}:{line_no}: out-of-range lit {lit}")

            # Assume negation of every literal in the learned clause
            touched = []
            tautology = False
            for lit in lits:
                v = abs(lit)
                val = -1 if lit > 0 else 1  # falsify lit
                prev = assign[v]
                if prev == -val:
                    tautology = True
                    break
                if prev == 0:
                    assign[v] = val
                    touched.append(v)

            if not tautology:
                conflict = False
                for idx, hid in enumerate(hints):
                    if hid <= 0:
                        raise ValueError(f"{lrat_path}:{line_no}: non-RUP RAT hint {hid} not supported")
                    hcl = clauses.get(hid)
                    if hcl is None:
                        raise ValueError(f"{lrat_path}:{line_no}: hint clause {hid} not active")
                    if conflict:
                        raise ValueError(f"{lrat_path}:{line_no}: extra hint {hid} after conflict")

                    unassigned_lit = 0
                    satisfied = False
                    for lit in hcl:
                        v = abs(lit)
                        av = assign[v]
                        if av == 0:
                            if unassigned_lit == 0:
                                unassigned_lit = lit
                            elif unassigned_lit != lit:
                                raise ValueError(
                                    f"{lrat_path}:{line_no}: hint {hid} not unit (>=2 unassigned lits)"
                                )
                        else:
                            if (lit > 0 and av == 1) or (lit < 0 and av == -1):
                                satisfied = True
                                break

                    if satisfied:
                        raise ValueError(f"{lrat_path}:{line_no}: hint {hid} already satisfied")
                    if unassigned_lit == 0:
                        conflict = True
                    else:
                        v = abs(unassigned_lit)
                        assign[v] = 1 if unassigned_lit > 0 else -1
                        touched.append(v)

                if not conflict:
                    raise ValueError(f"{lrat_path}:{line_no}: cid {cid} did not reach conflict")

            # Reset trail
            for v in touched:
                assign[v] = 0

            clauses[cid] = tuple(lits)
            if len(clauses) > max_active:
                max_active = len(clauses)
            if len(lits) == 0:
                derived_empty = True
                empty_cid = cid
                break

    if not derived_empty:
        raise ValueError(f"{lrat_path}: proof ended without deriving empty clause 0")

    elapsed = time.monotonic() - t0
    return {
        "cnf_path": cnf_path,
        "cnf_sha256": sha256_file(cnf_path),
        "lrat_path": lrat_path,
        "lrat_sha256": sha256_file(lrat_path),
        "lrat_bytes": os.path.getsize(lrat_path),
        "num_vars": num_vars,
        "num_cnf_clauses": num_clauses,
        "add_steps": add_steps,
        "del_steps": del_steps,
        "deleted_clauses": deleted_clauses,
        "total_hints": total_hints,
        "max_active_clauses": max_active,
        "empty_clause_cid": empty_cid,
        "verified": True,
        "verifier_elapsed_sec": round(elapsed, 4),
    }


def main():
    if len(sys.argv) >= 3 and (len(sys.argv) - 1) % 2 == 0:
        pairs = [(sys.argv[i], sys.argv[i + 1]) for i in range(1, len(sys.argv), 2)]
        results = [verify_lrat(c, l) for c, l in pairs]
        print(json.dumps(results, indent=2))
        return

    bundle = "/mnt/nvme2tb/shannon_external/c7_proof_bundle/c7_proof_bundle/certificates"
    drat_dir = "/mnt/nvme2tb/shannon_m6_scratch/drat"
    cases = [
        {
            "name": "k2_universal_r11",
            "scope": "universal_all_fields",
            "certified_bound": "minrk_F(C7^2) >= 12",
            "cnf": f"{bundle}/cnf_k2_universal_r11.cnf",
            "drat": f"{drat_dir}/k2_universal_r11.drat",
            "lrat": f"{drat_dir}/k2_universal_r11.lrat",
            "cadical_drat": {"exit_code": 20, "wall_sec": 0.01, "max_rss_kb": 6800},
            "cadical_lrat": {"exit_code": 20, "wall_sec": 0.00, "max_rss_kb": 6744},
        },
        {
            "name": "k3_f2_r35",
            "scope": "F2_specific_r35_d2",
            "certified_bound": "minrk_{F_2}(C7^3) >= 36 (NOT >= 37)",
            "cnf": f"{bundle}/cnf_k3_f2_r35.cnf",
            "drat": f"{drat_dir}/k3_f2_r35.drat",
            "lrat": f"{drat_dir}/k3_f2_r35.lrat",
            "cadical_drat": {"exit_code": 20, "wall_sec": 2.04, "max_rss_kb": 164744},
            "cadical_lrat": {"exit_code": 20, "wall_sec": 1.64, "max_rss_kb": 164560},
        },
    ]

    summary = {"cadical_version": "2.1.3", "cases": []}
    for case in cases:
        res = verify_lrat(case["cnf"], case["lrat"])
        res["name"] = case["name"]
        res["scope"] = case["scope"]
        res["certified_bound"] = case["certified_bound"]
        res["drat_path"] = case["drat"]
        res["drat_bytes"] = os.path.getsize(case["drat"])
        res["drat_sha256"] = sha256_file(case["drat"])
        res["cadical_drat"] = case["cadical_drat"]
        res["cadical_lrat"] = case["cadical_lrat"]
        summary["cases"].append(res)
        print(
            f"[PASS] {case['name']}: {res['add_steps']} LRAT additions, "
            f"{res['del_steps']} deletions, empty clause cid={res['empty_clause_cid']} "
            f"in {res['verifier_elapsed_sec']}s"
        )

    out_path = f"{drat_dir}/drat_audit_summary.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
