#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
qd-p4-w18 Round 2 provenance / hash / hygiene auditor.

Scans:
  * runs/round2/pod1_quantum_upper_vq/            (Pod 1 round-2 V_Q artifacts)
  * runs/round2/pod4_vq_certification/            (our Pod 4 round-2 outputs)
  * any *VQ_MODEL_INTERFACE* file under campaign root
  * protected paths (stat inventory only; never written)

Modes (automatic):
  * first run: records baseline snapshot under outputs/snapshot_baseline.json
  * later runs: compares current hashes/stats against the previous snapshot
    (outputs/snapshot_prev.json) and reports added / removed / content-modified /
    metadata-only-mutated files; a new snapshot is saved each run.
  * --no-advance : compare only, do not overwrite snapshot_prev.json

Stdlib only. Run pinned:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error provenance_audit.py
"""
import argparse
import datetime
import hashlib
import json
import os
import re
import stat
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]          # .../2026-12-21_144agent-quantum-decision-and-d10-breakthrough
WORKSPACE = HERE.parents[7]          # .../shannon
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)

SCOPES = {
    "pod1_round2_vq": CAMPAIGN / "runs/round2/pod1_quantum_upper_vq",
    "pod4_round2": CAMPAIGN / "runs/round2/pod4_vq_certification",
}
PROTECTED = [
    "ShannonC7",
    "papers",
    "RESULTS.md",
    "research/02_discovery_stages",
    "research/05_exact_theta_stages",
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough",
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament",
]
# relative to CAMPAIGN (shared infrastructure that should not be mutated by round 2)
CAMPAIGN_PROTECTED = [
    "checks",
    "seeds",
    "templates",
    "COMMON_BRIEF.md",
    "PRIOR_STATE.md",
    "TARGETS.md",
    "CERTIFICATE_FORMAT.md",
]

HEX64 = re.compile(r"\b[0-9a-fA-F]{64}\b")
PATHLIKE = re.compile(r"[A-Za-z0-9_.\-/]+\.(?:json|py|md|txt|npz|npy|csv|log|sha256|lean|tex)")
BIN_MAGICS = [b"\x7fELF", b"\xcf\xfa\xed\xfe", b"\xfe\xed\xfa\xcf",
              b"\xca\xfe\xba\xbe", b"\xbe\xba\xfe\xca", b"MZ"]


def now_iso():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(p, bufsize=1 << 20):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while True:
            b = f.read(bufsize)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def scan_files(root, skip_own=True):
    """Return dict relpath -> record for all regular files under root."""
    out = {}
    if not root.exists():
        return out
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames.sort()
        for fn in sorted(filenames):
            p = Path(dirpath) / fn
            try:
                st = p.lstat()
            except FileNotFoundError:
                continue
            rel = str(p.relative_to(CAMPAIGN))
            try:
                if skip_own and (HERE == p or HERE in p.parents):
                    continue
            except Exception:
                pass
            if stat.S_ISLNK(st.st_mode):
                out[rel] = {"size": st.st_size, "mtime_ns": st.st_mtime_ns,
                            "mode": oct(st.st_mode & 0o777), "symlink": True,
                            "sha256": None}
                continue
            try:
                digest = sha256_file(p)
            except Exception as e:  # noqa
                digest = None
                rec_err = str(e)
            else:
                rec_err = None
            rec = {"size": st.st_size, "mtime_ns": st.st_mtime_ns,
                   "mode": oct(st.st_mode & 0o777), "sha256": digest}
            if rec_err:
                rec["hash_error"] = rec_err
            out[rel] = rec
    return out


def scan_protected():
    """Stat-only inventory of protected paths (no hashing of huge trees)."""
    out = {}
    for rel in PROTECTED:
        base = WORKSPACE / rel
        if not base.exists():
            out[rel] = {"exists": False}
            continue
        if base.is_file():
            st = base.lstat()
            out[rel] = {"kind": "file", "size": st.st_size, "mtime_ns": st.st_mtime_ns,
                        "sha256": sha256_file(base)}
            continue
        n = 0
        newest = 0
        total = 0
        for dirpath, dirnames, filenames in os.walk(base):
            for fn in filenames:
                p = Path(dirpath) / fn
                try:
                    st = p.lstat()
                except FileNotFoundError:
                    continue
                if stat.S_ISREG(st.st_mode):
                    n += 1
                    total += st.st_size
                    if st.st_mtime_ns > newest:
                        newest = st.st_mtime_ns
        out[rel] = {"kind": "tree", "files": n, "bytes": total, "newest_mtime_ns": newest}
    for rel in CAMPAIGN_PROTECTED:
        base = CAMPAIGN / rel
        if not base.exists():
            out["campaign/" + rel] = {"exists": False}
            continue
        if base.is_file():
            st = base.lstat()
            out["campaign/" + rel] = {"kind": "file", "size": st.st_size,
                                      "mtime_ns": st.st_mtime_ns, "sha256": sha256_file(base)}
            continue
        n = 0
        newest = 0
        total = 0
        for dirpath, dirnames, filenames in os.walk(base):
            for fn in filenames:
                p = Path(dirpath) / fn
                try:
                    st = p.lstat()
                except FileNotFoundError:
                    continue
                if stat.S_ISREG(st.st_mode):
                    n += 1
                    total += st.st_size
                    if st.st_mtime_ns > newest:
                        newest = st.st_mtime_ns
        out["campaign/" + rel] = {"kind": "tree", "files": n, "bytes": total,
                                  "newest_mtime_ns": newest}
    return out


def find_interface_files():
    res = []
    for dirpath, dirnames, filenames in os.walk(CAMPAIGN):
        dirnames[:] = [d for d in dirnames if d not in (".git",)]
        for fn in filenames:
            if "VQ_MODEL_INTERFACE" in fn.upper() or "VQ_INTERFACE" in fn.upper():
                res.append(str((Path(dirpath) / fn).relative_to(CAMPAIGN)))
    return sorted(res)


def parse_interface(rel):
    """Extract (path, hash) cross-reference pairs from an interface markdown/json file."""
    p = CAMPAIGN / rel
    text = p.read_text(errors="replace")
    findings = []
    lines = text.splitlines()
    for i, line in enumerate(lines, 1):
        for m in HEX64.finditer(line):
            h = m.group(0).lower()
            # path candidates on this line, else previous 2 lines
            ctx = line
            cands = PATHLIKE.findall(ctx)
            if not cands and i >= 2:
                cands = PATHLIKE.findall(lines[i - 2])
            if not cands and i >= 3:
                cands = PATHLIKE.findall(lines[i - 3])
            # try to resolve each candidate relative to campaign root / interface dir
            matched = None
            bases = (CAMPAIGN, CAMPAIGN / Path(rel).parent, WORKSPACE,
                     CAMPAIGN / Path(rel).parent / "model",
                     CAMPAIGN / "runs/round2/pod1_quantum_upper_vq",
                     CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model")
            for c in reversed(cands):
                c2 = c.lstrip("./")
                for base in bases:
                    q = base / c2
                    if q.exists() and q.is_file():
                        if sha256_file(q) == h:
                            matched = str(q.relative_to(CAMPAIGN)) if str(q).startswith(str(CAMPAIGN)) else str(q)
                            break
                if not matched and "/" not in c2:
                    # search by basename within the interface's own pod scope
                    scope_root = CAMPAIGN / "runs/round2"
                    for q in scope_root.rglob(c2):
                        if q.is_file() and sha256_file(q) == h:
                            matched = str(q.relative_to(CAMPAIGN))
                            break
                if matched:
                    break
            findings.append({"line": i, "sha256": h, "context": line.strip()[:300],
                             "path_candidate": cands[-1] if cands else None,
                             "resolved_existing_match": matched})
    return findings


def hygiene_scan():
    """Find pycache/pyc/binaries across round2 + my dir, and executable-bit files."""
    hits = {"pycache_dirs": [], "pyc_files": [], "binary_files": [],
            "executable_files": [], "other_junk": []}
    scan_roots = [CAMPAIGN / "runs/round2"]
    for root in scan_roots:
        if not root.exists():
            continue
        for dirpath, dirnames, filenames in os.walk(root):
            for d in list(dirnames):
                if d == "__pycache__":
                    hits["pycache_dirs"].append(str((Path(dirpath) / d).relative_to(CAMPAIGN)))
            for fn in filenames:
                p = Path(dirpath) / fn
                rel = str(p.relative_to(CAMPAIGN))
                if fn.endswith((".pyc", ".pyo")):
                    hits["pyc_files"].append(rel)
                if fn in (".DS_Store", "Thumbs.db"):
                    hits["other_junk"].append(rel)
                try:
                    st = p.lstat()
                except FileNotFoundError:
                    continue
                if not stat.S_ISREG(st.st_mode):
                    continue
                if st.st_mode & 0o111:
                    hits["executable_files"].append(rel)
                try:
                    with open(p, "rb") as f:
                        head = f.read(4)
                except Exception:
                    continue
                if any(head.startswith(m) for m in BIN_MAGICS):
                    hits["binary_files"].append(rel)
    return hits


def diff_snapshots(prev, cur):
    added = sorted(set(cur) - set(prev))
    removed = sorted(set(prev) - set(cur))
    modified = []
    meta_only = []
    for k in sorted(set(prev) & set(cur)):
        a, b = prev[k], cur[k]
        if a.get("sha256") != b.get("sha256"):
            modified.append({"path": k, "sha256_before": a.get("sha256"),
                             "sha256_after": b.get("sha256"),
                             "size_before": a.get("size"), "size_after": b.get("size"),
                             "mtime_before": a.get("mtime_ns"), "mtime_after": b.get("mtime_ns")})
        elif a.get("mtime_ns") != b.get("mtime_ns") or a.get("size") != b.get("size") or a.get("mode") != b.get("mode"):
            meta_only.append({"path": k, "mtime_before": a.get("mtime_ns"),
                              "mtime_after": b.get("mtime_ns"),
                              "mode_before": a.get("mode"), "mode_after": b.get("mode")})
    return {"added": added, "removed": removed,
            "content_modified": modified, "metadata_only_modified": meta_only}


def diff_protected(prev, cur):
    changes = {}
    for k in sorted(set(prev) | set(cur)):
        a, b = prev.get(k), cur.get(k)
        if a == b:
            continue
        changes[k] = {"before": a, "after": b}
    return changes



def verify_declared_manifests():
    """Verify Pod1 VQ_MODEL_SHA256.json (and any similar manifest) against actual files."""
    results = {}
    candidates = [
        CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model/VQ_MODEL_SHA256.json",
    ]
    for mp in candidates:
        if not mp.exists():
            continue
        rel = str(mp.relative_to(CAMPAIGN))
        try:
            data = json.loads(mp.read_text())
        except Exception as e:
            results[rel] = {"error": str(e)}
            continue
        files = data.get("files", {})
        entries = {}
        base = mp.parent
        for fn, decl in files.items():
            q = base / fn
            if not q.exists():
                # try to locate by basename under pod1 round2
                cand = list((CAMPAIGN / "runs/round2/pod1_quantum_upper_vq").rglob(fn))
                q = cand[0] if cand else q
            if not q.exists():
                entries[fn] = {"exists": False, "declared_sha256": decl.get("sha256") if isinstance(decl, dict) else decl,
                               "match": False}
                continue
            actual_sha = sha256_file(q)
            actual_bytes = q.stat().st_size
            dsha = decl.get("sha256") if isinstance(decl, dict) else None
            dbytes = decl.get("bytes") if isinstance(decl, dict) else None
            entries[fn] = {
                "exists": True,
                "path": str(q.relative_to(CAMPAIGN)) if str(q).startswith(str(CAMPAIGN)) else str(q),
                "declared_sha256": dsha,
                "actual_sha256": actual_sha,
                "declared_bytes": dbytes,
                "actual_bytes": actual_bytes,
                "sha256_match": (dsha == actual_sha),
                "bytes_match": (dbytes == actual_bytes) if dbytes is not None else None,
            }
        results[rel] = {
            "manifest_sha256": sha256_file(mp),
            "n_entries": len(entries),
            "all_exist": all(v.get("exists") for v in entries.values()),
            "all_sha256_match": all(v.get("sha256_match") for v in entries.values()),
            "all_bytes_match": all(v.get("bytes_match") is not False for v in entries.values()),
            "mismatches": {k: v for k, v in entries.items() if not v.get("sha256_match") or v.get("bytes_match") is False or not v.get("exists")},
            "entries": entries,
        }
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-advance", action="store_true")
    ap.add_argument("--label", default="")
    args = ap.parse_args()

    t0 = time.time()
    baseline_path = OUT / "snapshot_baseline.json"
    prev_path = OUT / "snapshot_prev.json"

    scopes = {}
    all_files = {}
    for name, root in SCOPES.items():
        rec = scan_files(root)
        scopes[name] = {"root": str(root.relative_to(CAMPAIGN)), "exists": root.exists(),
                        "n_files": len(rec),
                        "total_bytes": sum(v.get("size", 0) for v in rec.values()),
                        "files": rec}
        all_files.update(rec)

    interfaces = find_interface_files()
    interface_findings = {}
    for rel in interfaces:
        interface_findings[rel] = {
            "sha256": sha256_file(CAMPAIGN / rel),
            "size": (CAMPAIGN / rel).stat().st_size,
            "hex64_references": parse_interface(rel),
        }

    prot = scan_protected()
    hyg = hygiene_scan()

    # self hash and my files
    my_files = scan_files(HERE, skip_own=False)

    snapshot = {
        "generated_utc": now_iso(),
        "label": args.label,
        "campaign": str(CAMPAIGN),
        "scopes": scopes,
        "my_dir_files": my_files,
        "interface_files": interfaces,
        "protected_stat_inventory": prot,
    }

    # load previous snapshot if any
    prev = None
    if prev_path.exists():
        try:
            prev = json.loads(prev_path.read_text())
        except Exception:
            prev = None
    mutation = {"baseline_available": prev is not None}
    if prev is not None:
        prev_files = {}
        for sc in prev.get("scopes", {}).values():
            prev_files.update(sc.get("files", {}))
        mutation["file_diff_vs_previous_snapshot"] = diff_snapshots(prev_files, all_files)
        mutation["protected_diff_vs_previous_snapshot"] = diff_protected(
            prev.get("protected_stat_inventory", {}), prot)
    # per-scope diffs vs previous snapshot
    if prev is not None:
        psd = {}
        for scname in SCOPES:
            pf = prev.get("scopes", {}).get(scname, {}).get("files", {})
            cf = scopes[scname]["files"]
            psd[scname] = diff_snapshots(pf, cf)
        mutation["scope_diff_vs_previous_snapshot"] = psd
    if baseline_path.exists():
        base = json.loads(baseline_path.read_text())
        bsd = {}
        for scname in SCOPES:
            bf = base.get("scopes", {}).get(scname, {}).get("files", {})
            cf = scopes[scname]["files"]
            bsd[scname] = diff_snapshots(bf, cf)
        mutation["scope_diff_vs_baseline"] = bsd
        base_files = {}
        for sc in base.get("scopes", {}).values():
            base_files.update(sc.get("files", {}))
        mutation["file_diff_vs_baseline"] = diff_snapshots(base_files, all_files)
        mutation["protected_diff_vs_baseline"] = diff_protected(
            base.get("protected_stat_inventory", {}), prot)
        mutation["baseline_generated_utc"] = base.get("generated_utc")
    else:
        mutation["baseline_created_now"] = True

    # declared-hash manifests inside the scanned scopes (self-declared sha256 files / json keys)
    manifest_verification = verify_declared_manifests()
    declared = []
    for rel, rec in all_files.items():
        if not rec.get("sha256"):
            continue
        low = rel.lower()
        if any(t in low for t in ("sha256", "hash", "manifest")):
            p = CAMPAIGN / rel
            try:
                txt = p.read_text(errors="replace")
            except Exception:
                continue
            for m in HEX64.finditer(txt):
                declared.append({"manifest": rel, "sha256": m.group(0).lower()})
                break  # record presence only, full checks via interface parser

    report = {
        "agent": "qd-p4-w18",
        "task": "Round-2 provenance / hash / hygiene audit of Pod 1 round-2 V_Q artifacts and Pod 4 round-2 outputs",
        "generated_utc": now_iso(),
        "campaign_root": str(CAMPAIGN),
        "scopes": {k: {"root": v["root"], "exists": v["exists"], "n_files": v["n_files"],
                       "total_bytes": v["total_bytes"]} for k, v in scopes.items()},
        "scope_file_inventory_sha256": all_files,
        "my_dir_file_inventory": my_files,
        "interface_files": interface_findings,
        "mutation_check": mutation,
        "hygiene": hyg,
        "protected_stat_inventory": prot,
        "declared_hash_manifests_found": declared,
        "declared_manifests_verification": manifest_verification,
        "limits": [
            "Protected-path check is a stat (size/mtime/bytes/newest mtime) inventory, not a full content hash of multi-GB trees.",
            "Round-2 artifacts are produced concurrently; added files between snapshots are expected until the round closes; content modifications of previously recorded files are flagged.",
            "Interface hash cross-reference is only available if a VQ_MODEL_INTERFACE file exists at scan time.",
        ],
        "post_audit_addenda": [
            {
                "received_from": "qd-pod4",
                "received_local": "2026-12-21 ~11:20",
                "finding": "Critical sign error in published VQ rows 19496:33048 (+R instead of -R); hashes authentic but mathematical export invalid until Pod1 fixes and re-hashes.",
                "impact_on_this_audit": "Provenance/hash/hygiene PASS remains true for audited bytes; no mathematical validity certified."
            }
        ],
        "runtime_sec": round(time.time() - t0, 2),
    }

    with open(OUT / "PROVENANCE_AUDIT.json", "w") as fh:
        json.dump(report, fh, indent=2, sort_keys=True)

    # human-readable markdown
    md = []
    md.append("# PROVENANCE_AUDIT — qd-p4-w18 (Round 2)\n")
    md.append("- Generated (UTC): `%s`" % report["generated_utc"])
    md.append("- Campaign root: `%s`" % CAMPAIGN)
    md.append("- Auditor: `qd-p4-w18` (write scope: this agent dir only)\n")
    md.append("## 1. Inventory summary\n")
    md.append("| Scope | Root | Exists | Files | Bytes |")
    md.append("|---|---|---:|---:|---:|")
    for k, v in scopes.items():
        md.append("| %s | `%s` | %s | %d | %d |" % (k, v["root"], v["exists"], v["n_files"], v["total_bytes"]))
    md.append("")
    md.append("### Pod 1 round-2 V_Q artifact sha256 inventory\n")
    p1 = scopes["pod1_round2_vq"]["files"]
    if not p1:
        md.append("_No files present at scan time (empty directory)._")
    else:
        md.append("| Path | Size | SHA256 |")
        md.append("|---|---:|---|")
        for k in sorted(p1):
            md.append("| `%s` | %d | `%s` |" % (k, p1[k].get("size", 0), p1[k].get("sha256")))
    md.append("")
    md.append("### Pod 4 round-2 output inventory (all agents)\n")
    p4 = scopes["pod4_round2"]["files"]
    if not p4:
        md.append("_No files present at scan time._")
    else:
        md.append("| Path | Size | SHA256 |")
        md.append("|---|---:|---|")
        for k in sorted(p4):
            md.append("| `%s` | %d | `%s` |" % (k, p4[k].get("size", 0), p4[k].get("sha256")))
    md.append("")
    md.append("## 2. Interface files and hash cross-reference\n")
    if not interface_findings:
        md.append("_No `VQ_MODEL_INTERFACE` file found under campaign root at scan time._")
    else:
        for rel, info in interface_findings.items():
            md.append("### `%s`\n" % rel)
            md.append("- size: %d; sha256: `%s`" % (info["size"], info["sha256"]))
            refs = info["hex64_references"]
            md.append("- hex64 references: %d" % len(refs))
            if refs:
                md.append("\n| line | sha256 | path candidate | resolved existing match |")
                md.append("|---:|---|---|---|")
                for r in refs:
                    md.append("| %d | `%s` | `%s` | `%s` |" % (
                        r["line"], r["sha256"], r["path_candidate"], r["resolved_existing_match"]))
            md.append("")
    md.append("## 2b. Declared SHA256 manifest verification\n")
    if not manifest_verification:
        md.append("_No Pod1 VQ_MODEL_SHA256.json found at scan time._")
    else:
        for mrel, m in manifest_verification.items():
            if "error" in m:
                md.append("- `%s`: error %s" % (mrel, m["error"]))
                continue
            md.append("- `%s` sha256 `%s`: %d entries; all_exist=%s all_sha256_match=%s all_bytes_match=%s; mismatches=%d" % (
                mrel, m["manifest_sha256"], m["n_entries"], m["all_exist"], m["all_sha256_match"],
                m["all_bytes_match"], len(m["mismatches"])))
            for k, v in m["entries"].items():
                md.append("  - `%s`: sha256_match=%s bytes_match=%s exists=%s" % (
                    k, v.get("sha256_match"), v.get("bytes_match"), v.get("exists")))
    md.append("")
    md.append("## 3. Mutation check\n")
    if not mutation.get("baseline_available"):
        md.append("- No previous snapshot existed; baseline created now.")
    else:
        for key in ("file_diff_vs_previous_snapshot", "file_diff_vs_baseline"):
            d = mutation.get(key)
            if not d:
                continue
            md.append("- **%s**: added=%d removed=%d content_modified=%d metadata_only=%d"
                      % (key, len(d["added"]), len(d["removed"]),
                         len(d["content_modified"]), len(d["metadata_only_modified"])))
            for x in d["added"][:30]:
                md.append("  - added: `%s`" % x)
            for x in d["removed"][:30]:
                md.append("  - removed: `%s`" % x)
            for x in d["content_modified"][:30]:
                md.append("  - CONTENT MODIFIED: `%s` %s -> %s" % (x["path"], x["sha256_before"], x["sha256_after"]))
        for key in ("scope_diff_vs_previous_snapshot", "scope_diff_vs_baseline"):
            dsc = mutation.get(key)
            if dsc:
                for scname, d in dsc.items():
                    md.append("  - scope `%s` (%s): added=%d removed=%d content_modified=%d metadata_only=%d" % (
                        scname, key, len(d["added"]), len(d["removed"]),
                        len(d["content_modified"]), len(d["metadata_only_modified"])))
        for key in ("protected_diff_vs_previous_snapshot", "protected_diff_vs_baseline"):
            d = mutation.get(key)
            if d:
                md.append("- **%s**: %d changed protected entries" % (key, len(d)))
                for k, v in list(d.items())[:30]:
                    md.append("  - `%s`: %s -> %s" % (k, v["before"], v["after"]))
                if not d:
                    md.append("  - no protected-path stat change detected")
            elif key in mutation:
                md.append("- **%s**: none" % key)
    md.append("")
    md.append("## 4. Hygiene scan (all of `runs/round2`)\n")
    md.append("- `__pycache__` dirs: %d %s" % (len(hyg["pycache_dirs"]), hyg["pycache_dirs"][:10]))
    md.append("- `.pyc/.pyo` files: %d %s" % (len(hyg["pyc_files"]), hyg["pyc_files"][:10]))
    md.append("- binary (ELF/Mach-O/PE magic) files: %d %s" % (len(hyg["binary_files"]), hyg["binary_files"][:10]))
    md.append("- executable-bit files: %d %s" % (len(hyg["executable_files"]), hyg["executable_files"][:10]))
    md.append("- junk files: %d %s" % (len(hyg["other_junk"]), hyg["other_junk"][:10]))
    md.append("")
    md.append("## 5. Protected-path stat inventory\n")
    md.append("| Path | Kind | Files | Bytes | Newest mtime_ns | SHA256 |")
    md.append("|---|---|---:|---:|---:|---|")
    for k in sorted(prot):
        v = prot[k]
        if v.get("exists") is False:
            md.append("| `%s` | missing | | | | |" % k)
        elif v.get("kind") == "file":
            md.append("| `%s` | file | 1 | %d | %d | `%s` |" % (k, v.get("size", 0), v.get("mtime_ns", 0), v.get("sha256", "")))
        else:
            md.append("| `%s` | tree | %d | %d | %d | |" % (k, v.get("files", 0), v.get("bytes", 0), v.get("newest_mtime_ns", 0)))
    md.append("")
    md.append("## 5b. Post-audit addenda\n")
    md.append("- Received from qd-pod4 (2026-12-21 ~11:20): critical sign error in published VQ rows 19496:33048 (+R instead of -R); files/hashes authentic, mathematical export invalid until Pod1 fixes and re-hashes. Provenance/hygiene PASS remains true for audited bytes; no mathematical validity certified.")
    md.append("")
    md.append("## 6. Limitations\n")
    for l in report["limits"]:
        md.append("- " + l)
    (OUT / "PROVENANCE_AUDIT.md").write_text("\n".join(md) + "\n")

    # advance snapshots
    if not baseline_path.exists():
        baseline_path.write_text(json.dumps(snapshot, indent=2, sort_keys=True))
    if not args.no_advance:
        prev_path.write_text(json.dumps(snapshot, indent=2, sort_keys=True))

    # console summary
    print("scopes:", {k: (v["n_files"], v["total_bytes"]) for k, v in scopes.items()})
    print("interface files:", interfaces)
    print("mutation:", {k: (v if not isinstance(v, dict) else {kk: (len(vv) if isinstance(vv, list) else vv) for kk, vv in v.items()}) for k, v in mutation.items() if k in ("baseline_available", "baseline_created_now")})
    if mutation.get("file_diff_vs_previous_snapshot"):
        d = mutation["file_diff_vs_previous_snapshot"]
        print("diff vs prev: added", len(d["added"]), "removed", len(d["removed"]),
              "modified", len(d["content_modified"]), "meta", len(d["metadata_only_modified"]))
    print("hygiene:", {k: len(v) for k, v in hyg.items()})
    print("wrote", OUT / "PROVENANCE_AUDIT.json", "and .md")


if __name__ == "__main__":
    main()
