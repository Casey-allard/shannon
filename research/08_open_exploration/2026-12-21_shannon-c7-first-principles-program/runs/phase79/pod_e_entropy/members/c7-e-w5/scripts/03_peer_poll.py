#!/usr/bin/env python3
"""Phase 79 p79-w5 brief peer poll: w1/w2/w3 and pod-e root outputs.

Read-only scan of runs/phase79/pod_e_entropy/members/c7-e-w{1,2,3} and
members/c7-pod-e.  Summarises JSON files (R_phi-ish scalar values, keys,
top-level schema) and text logs (lines mentioning the target products or
expected values).  Writes outputs/ptc_phase79_peer_poll_<HHMMSS>.json.
"""
from __future__ import annotations

import hashlib
import json
import re
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
POD = MEMBER.parent.parent  # .../members/c7-e-w5 -> members -> pod_e_entropy
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
TARGETS = {
    "c7-e-w1": POD / "members" / "c7-e-w1",
    "c7-e-w2": POD / "members" / "c7-e-w2",
    "c7-e-w3": POD / "members" / "c7-e-w3",
    "c7-pod-e": POD / "members" / "c7-pod-e",
    "pod_e_root": POD,
}
RPHI_RE = re.compile(r"r[_ -]?phi|rphi", re.I)
NUM_RE = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")
TARGET_STR = ["n27", "n33", "n36", "n39", "n42", "n24",
              "1.243745", "1.505986", "1.634382", "1.767046", "1.893795",
              "D7721", "D23163", "84931", "1181313", "4346923", "15974749", "59613841"]
MAX_JSON = 8_000_000


def walk_files(root: Path):
    out = []
    if not root.exists():
        return out
    for p in sorted(root.rglob("*")):
        if p.is_file():
            rel = str(p.relative_to(POD))
            # skip own member
            if "members/c7-e-w5/" in "/" + rel:
                continue
            out.append(p)
    return out


def scan_json(d, path, hits, keys_out, depth=0):
    if depth > 12:
        return
    if isinstance(d, dict):
        for k, v in d.items():
            kl = str(k)
            if RPHI_RE.search(kl) and isinstance(v, (int, float)):
                hits.append({"path": path + "." + kl, "value": v})
            elif RPHI_RE.search(kl) and isinstance(v, str):
                hits.append({"path": path + "." + kl, "value": v[:100]})
            scan_json(v, path + "." + kl, hits, keys_out, depth + 1)
    elif isinstance(d, list):
        if len(d) <= 200:
            for i, v in enumerate(d):
                scan_json(v, path + f"[{i}]", hits, keys_out, depth + 1)
    elif isinstance(d, (int, float)):
        keys_out.append((path, d))


def main():
    stamp = time.strftime("%H%M%S")
    report = {
        "auditor": "c7-pod-e/p79-w5",
        "phase": 79,
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "pod": str(POD),
        "targets": {},
    }
    for tname, root in TARGETS.items():
        files = walk_files(root)
        rec = {"root": str(root), "exists": root.exists(), "n_files": len(files),
               "files": [], "json_summaries": [], "text_mentions": [],
               "deliverables_present": {}}
        if len(files) > 400:
            files = files[:400]
        for p in files:
            rel = str(p.relative_to(POD))
            st = p.stat()
            sha = hashlib.sha256(p.read_bytes()).hexdigest()[:16] if st.st_size < 50_000_000 else None
            rec["files"].append({"path": rel, "size": st.st_size,
                                 "mtime": time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(st.st_mtime)),
                                 "sha256_16": sha})
        # JSON summaries
        for p in files:
            if p.suffix.lower() != ".json" or p.stat().st_size > MAX_JSON:
                continue
            try:
                d = json.loads(p.read_text())
            except Exception as e:
                rec["json_summaries"].append({"path": str(p.relative_to(POD)), "parse_error": str(e)[:120]})
                continue
            hits, nums = [], []
            scan_json(d, "", hits, nums)
            # filter to scalar Rphi-like hits, cap
            rphi_vals = []
            for h in hits:
                v = h["value"]
                if isinstance(v, (int, float)):
                    rphi_vals.append(float(v))
                else:
                    try:
                        rphi_vals.append(float(v))
                    except Exception:
                        pass
            rec["json_summaries"].append({
                "path": str(p.relative_to(POD)),
                "size": p.stat().st_size,
                "top_keys": (list(d.keys())[:30] if isinstance(d, dict) else f"list[{len(d)}]"),
                "n_rphi_hits": len(hits),
                "rphi_hits_sample": hits[:8],
                "rphi_min": (min(rphi_vals) if rphi_vals else None),
                "rphi_max": (max(rphi_vals) if rphi_vals else None),
                "text_contains_targets": {t: (t in p.read_text(errors="ignore")) for t in ["n27", "n33", "n36", "n39", "n42"]},
            })
        # text mentions
        for p in files:
            if p.suffix.lower() not in (".log", ".md", ".txt", ".json"):
                continue
            if p.stat().st_size > 5_000_000:
                continue
            try:
                txt = p.read_text(errors="ignore")
            except Exception:
                continue
            lines = [ln.strip()[:400] for ln in txt.splitlines()
                     if any(t in ln for t in TARGET_STR)]
            if lines:
                rec["text_mentions"].append({"path": str(p.relative_to(POD)),
                                            "n_matching_lines": len(lines),
                                            "lines_sample": lines[:6]})
        for fn in ["README.md", "submission.json"]:
            rec["deliverables_present"][fn] = (root / fn).exists()
            rec["deliverables_present"]["scripts/" + fn] = (root / "scripts" / fn).exists() if False else None
        report["targets"][tname] = rec

    outp = OUT / f"ptc_phase79_peer_poll_{stamp}.json"
    outp.write_text(json.dumps(report, indent=1))
    print("wrote", outp)
    for tname, rec in report["targets"].items():
        print(f"\n== {tname}: exists={rec['exists']} files={rec['n_files']} deliverables={rec['deliverables_present']}")
        for f in rec["files"][:25]:
            print("   file", f["path"], f["size"], f["mtime"])
        for js in rec["json_summaries"]:
            print("   json", js["path"], "rphi_hits", js.get("n_rphi_hits"),
                  "min", js.get("rphi_min"), "max", js.get("rphi_max"),
                  "targets", js.get("text_contains_targets"))
        for tm in rec["text_mentions"][:8]:
            print("   mention", tm["path"], tm["n_matching_lines"], tm["lines_sample"][:2])


if __name__ == "__main__":
    main()
