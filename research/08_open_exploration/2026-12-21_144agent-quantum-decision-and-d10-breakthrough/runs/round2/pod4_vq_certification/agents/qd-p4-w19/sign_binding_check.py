#!/usr/bin/env python3
"""sign_binding_check.py (qd-p4-w19) -- handoff guard for the corrected-sign V_Q
model.  The published Round-2 Pod1 V_Q export enforced K_V <= 0 (wrong sign on
PSD rows 19496..33048: +R instead of -R).  Any rational_farkas manifest used for
a V_Q exclusion certificate must be bound to the CORRECTED-SIGN exact rational
system.

Checks (all fail-closed):
  1. manifest is a rational_farkas manifest and has a system (inline or path ref);
     compute its canonical system_sha256 and raw file sha256 (if referenced) and
     check they match reconstruction/system.
  2. manifest target or source metadata carries sign_binding.required_for_any_certificate
     mentioning corrected sign / -R / negated VQ rows (or --allow-missing-banner
     only for non-certificate dry runs).
  3. with --corrected-system FILE: reconstruction.system_sha256 equals canonical
     sha256 of that corrected exact rational system.
  4. --forbidden-system-hash H (repeatable): manifest system hash must not be in
     the forbidden list; if a --published-model-hash FILE is given, its hashes are
     also forbidden.
  5. if the manifest certificate kind is feasibility_primal or infeasibility_farkas
     with claim_type exclusion_certificate/feasibility_certificate, requires the
     banner + corrected-system hash match (unless --allow-unbound explicitly).
"""
from __future__ import annotations
import argparse, hashlib, json, os, sys
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from build_rational_manifest import loads_strict, canonical_sha256, sha256_bytes, system_hashes, identity_map  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--corrected-system", default=None)
    ap.add_argument("--forbidden-system-hash", action="append", default=[])
    ap.add_argument("--published-model-hash", default=None, help="JSON mapping name->sha (e.g. VQ_MODEL_SHA256.json or a hand-built forbidden list)")
    ap.add_argument("--allow-missing-banner", action="store_true")
    ap.add_argument("--allow-unbound", action="store_true")
    args = ap.parse_args(argv)
    mp = Path(args.manifest)
    raw = mp.read_bytes()
    obj = loads_strict(raw)
    checks = []

    def add(name, ok, detail=""):
        checks.append({"name": name, "ok": bool(ok), "detail": detail})

    add("manifest_kind", obj.get("manifest_kind") == "rational_farkas", str(obj.get("manifest_kind")))
    sys_sec = obj.get("system")
    system = None
    raw_sha = None
    if isinstance(sys_sec, dict) and "path" in sys_sec:
        sp = Path(sys_sec["path"])
        if not sp.is_absolute():
            sp = mp.parent / sp
        if sp.is_file():
            raw_sha = sha256_bytes(sp.read_bytes())
            add("system.ref_raw_sha256", raw_sha == sys_sec.get("sha256"),
                f"declared {sys_sec.get('sha256')} actual {raw_sha}")
            try:
                system = loads_strict(sp.read_bytes())
            except Exception as e:
                add("system.ref_parse", False, str(e))
        else:
            add("system.ref_exists", False, str(sp))
    elif isinstance(sys_sec, dict):
        system = sys_sec
    else:
        add("system.present", False, "no system section")
    if system is not None:
        try:
            hs = system_hashes(system)
            rec = obj.get("reconstruction") or {}
            add("reconstruction.system_sha256", rec.get("system_sha256") == hs["system_sha256"],
                f"declared {rec.get('system_sha256')} actual {hs['system_sha256']}")
            add("reconstruction.blocks_sha256", rec.get("blocks_sha256") == hs["blocks_sha256"], "")
            add("reconstruction.equations_sha256", rec.get("equations_sha256") == hs["equations_sha256"], "")
            sys_hash = hs["system_sha256"]
            # forbidden hashes
            forbidden = set(args.forbidden_system_hash)
            if args.published_model_hash:
                pm = loads_strict(Path(args.published_model_hash).read_bytes())
                def collect(o):
                    if isinstance(o, dict):
                        for k, v in o.items():
                            if isinstance(v, str) and len(v) == 64 and all(c in "0123456789abcdef" for c in v):
                                forbidden.add(v)
                            else:
                                collect(v)
                    elif isinstance(o, list):
                        for v in o: collect(v)
                collect(pm)
            add("system.not_forbidden_published_sign_hash", sys_hash not in forbidden and raw_sha not in forbidden,
                f"system_sha={sys_hash} raw_sha={raw_sha} forbidden_n={len(forbidden)}")
            if args.corrected_system:
                cs = loads_strict(Path(args.corrected_system).read_bytes())
                ch = system_hashes(cs)["system_sha256"]
                add("system.matches_corrected_sign_exact_system", sys_hash == ch,
                    f"manifest {sys_hash} corrected {ch}")
            else:
                add("system.corrected_system_not_checkable", args.allow_unbound,
                    "no --corrected-system supplied")
        except Exception as e:
            add("system.hash", False, f"{type(e).__name__}: {e}")
            sys_hash = None
    # banner check
    banner_parts = []
    for key in ("target", "source"):
        sec = obj.get(key)
        if isinstance(sec, dict):
            sb = sec.get("sign_binding")
            if isinstance(sb, dict):
                banner_parts.append(json.dumps(sb))
    banner = " ".join(banner_parts)
    needed = ["corrected", "-R", "negat"]
    has_banner = bool(banner) and all(t in banner.lower() for t in ["correct", "negat"]) and ("-r" in banner.lower() or "negat" in banner.lower())
    add("metadata.sign_binding_banner", has_banner or args.allow_missing_banner,
        "corrected-sign warning present in target/source metadata" if has_banner else "MISSING corrected-sign banner in manifest target/source")
    cert = obj.get("certificate") or {}
    claim = obj.get("claim_type")
    is_certificate = claim in ("exclusion_certificate", "feasibility_certificate")
    if is_certificate:
        if args.allow_missing_banner and args.allow_unbound:
            bound_ok = True
        else:
            bound_ok = has_banner and args.corrected_system is not None
        add("certificate.bound_to_corrected_sign", bound_ok,
            "certificate requires correct sign banner + --corrected-system match (or explicit --allow-missing-banner --allow-unbound override)")
    ok = all(c["ok"] for c in checks)
    rep = {"tool": "sign_binding_check.py", "ok": ok, "manifest": str(mp),
           "manifest_sha256": sha256_bytes(raw), "checks": checks,
           "failed_checks": [c["name"] for c in checks if not c["ok"]]}
    print(json.dumps(rep, indent=1, sort_keys=True))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
