#!/usr/bin/env python3
"""build_rational_manifest.py (qd-p4-w19) -- ready-to-use builder for
checks/verify_rational_farkas.py v1.0.1 `rational_farkas` manifests.

It accepts an exact rational system in the verifier's system format and a
rational certificate (Farkas dual y / reduced y+map, or feasibility primal
blocks), computes the three canonical hashes (and raw-file sha256 when the
system is referenced externally), writes a conforming manifest, and can run
the pinned verifier on it.

Modes
-----
  --mode farkas   certificate.kind = infeasibility_farkas
  --mode primal   certificate.kind = feasibility_primal

Farkas certificate sources (exactly one; default = zero ray for templates):
  --y-full Y.json            full y vector (L rationals); identity reconstruction
  --reduced-y R.json --map M.json   y_full = map @ reduced_y (L x R map)

Primal certificate sources:
  --blocks BLOCKS.json       {block_name: dense matrix OR {"sparse": [[i,j,rat],...]}}
  --zero-primal              all blocks zero, free_values zero (only valid if rhs==0)
  --free-values FV.json      optional list (length = #free variables); default []

System section:
  inline system object (default) OR --reference-system (writes the system next to
  the manifest, manifest.system = {"path": basename, "sha256": raw-file-sha256}).
  NOTE: the verifier's reconstruction.* hashes are canonical-JSON hashes of the
  system object; a referenced file's sha256 is the hash of its raw bytes. They
  are different things.  This builder computes both exactly.

Run (pinned): CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_rational_manifest.py ...
"""
from __future__ import annotations
import argparse, hashlib, json, os, re, subprocess, sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

HERE = Path(__file__).resolve().parent
DEFAULT_VERIFIER = HERE.parents[4] / "checks" / "verify_rational_farkas.py"
RAT_RE = re.compile(r"^[+-]?[0-9]+(?:/[0-9]+)?$")


class InputError(ValueError):
    pass


def _reject_dup(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise InputError(f"duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _reject_const(tok):
    raise InputError(f"non-finite JSON constant not allowed: {tok!r}")


def loads_strict(raw: bytes):
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise InputError(f"invalid UTF-8: {exc}") from exc
    try:
        return json.loads(text, object_pairs_hook=_reject_dup, parse_constant=_reject_const)
    except InputError:
        raise
    except Exception as exc:
        raise InputError(f"invalid JSON: {type(exc).__name__}: {exc}") from exc


def load_json(path: Path):
    raw = Path(path).read_bytes()
    return loads_strict(raw), raw


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False)


def canonical_sha256(obj) -> str:
    return sha256_bytes(canonical_json(obj).encode("utf-8"))


def parse_rational(value, where="rational") -> Fraction:
    if type(value) is int:
        return Fraction(value, 1)
    if type(value) is str:
        if not RAT_RE.fullmatch(value):
            raise InputError(f"{where}: invalid rational string {value!r}")
        if "/" in value:
            a, b = value.split("/", 1)
            den = int(b)
            if den <= 0:
                raise InputError(f"{where}: denominator must be positive: {value!r}")
            return Fraction(int(a), den)
        return Fraction(int(value), 1)
    raise InputError(f"{where}: expected JSON int or rational string, got {type(value).__name__}")


def rat_str(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def parse_vector(value, where, length=None):
    if not isinstance(value, list):
        raise InputError(f"{where}: expected list")
    if length is not None and len(value) != length:
        raise InputError(f"{where}: expected length {length}, got {len(value)}")
    return [parse_rational(x, f"{where}[{i}]") for i, x in enumerate(value)]


def system_hashes(system: dict) -> dict:
    if not isinstance(system, dict) or "rhs" not in system or "psd_blocks" not in system:
        raise InputError("system must be an object with rhs and psd_blocks")
    return {
        "system_sha256": canonical_sha256(system),
        "blocks_sha256": canonical_sha256(system["psd_blocks"]),
        "equations_sha256": canonical_sha256({"rhs": system["rhs"],
                                              "free_variables": system.get("free_variables")}),
    }


def validate_system_basic(system: dict):
    """Light structural validation mirroring the verifier's parse_system."""
    if not isinstance(system, dict):
        raise InputError("system: expected object")
    for key in ("psd_blocks", "rhs", "free_variables"):
        if key not in system:
            raise InputError(f"system: missing required key {key!r}")
    if not isinstance(system["rhs"], list) or not system["rhs"]:
        raise InputError("system.rhs: non-empty list required")
    L = len(system["rhs"])
    for i, x in enumerate(system["rhs"]):
        parse_rational(x, f"system.rhs[{i}]")
    blocks = system["psd_blocks"]
    if not isinstance(blocks, list) or not blocks:
        raise InputError("system.psd_blocks: non-empty list required")
    names = set()
    for bi, b in enumerate(blocks):
        if not isinstance(b, dict):
            raise InputError(f"system.psd_blocks[{bi}]: expected object")
        name = b.get("name")
        if not isinstance(name, str) or not name or name in names:
            raise InputError(f"system.psd_blocks[{bi}]: unique non-empty name required")
        names.add(name)
        n = b.get("size")
        if type(n) is not int or n < 1:
            raise InputError(f"system.psd_blocks[{bi}].size: positive integer required")
        cc = b.get("constraint_coeffs")
        if not isinstance(cc, list) or len(cc) != L:
            raise InputError(f"system.psd_blocks[{bi}].constraint_coeffs: list of length {L} required")
    fvs = system["free_variables"]
    if not isinstance(fvs, list):
        raise InputError("system.free_variables: list required")
    fnames = set()
    for i, fv in enumerate(fvs):
        if not isinstance(fv, dict):
            raise InputError(f"system.free_variables[{i}]: expected object")
        nm = fv.get("name")
        if not isinstance(nm, str) or not nm or nm in fnames:
            raise InputError(f"system.free_variables[{i}]: unique non-empty name required")
        fnames.add(nm)
        cc = fv.get("coeffs")
        if not isinstance(cc, list) or len(cc) != L:
            raise InputError(f"system.free_variables[{i}].coeffs: list of length {L} required")


def identity_map(L: int):
    return [["1" if i == j else "0" for j in range(L)] for i in range(L)]


def mat_vec_mul_rat(mat, vec, where="map@vect"):
    if not isinstance(mat, list):
        raise InputError(f"{where}: map must be a list of rows")
    R = len(vec)
    out = []
    for i, row in enumerate(mat):
        if not isinstance(row, list) or len(row) != R:
            raise InputError(f"{where}: row {i} must have length {R}")
        acc = Fraction(0)
        for j, x in enumerate(row):
            acc += parse_rational(x, f"{where}[{i}][{j}]") * vec[j]
        out.append(acc)
    return out


def build_manifest(system, mode, claim_id, claim_type=None, y_full=None,
                   reduced_y=None, map_rows=None, psd_factors=None,
                   blocks=None, free_values=None, zero_primal=False,
                   reference_system=False, out_dir=None, system_name="system.json",
                   claimed_objective=True, include_full_y=False,
                   reduced_system=None, target=None, source=None):
    validate_system_basic(system)
    L = len(system["rhs"])
    rhs = parse_vector(system["rhs"], "system.rhs", length=L)
    hs = system_hashes(system)
    manifest = {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id,
    }
    cert = {}
    if mode == "farkas":
        if claim_type is None:
            claim_type = "exclusion_certificate"
        if y_full is not None and (reduced_y is not None or map_rows is not None):
            raise InputError("give either --y-full or --reduced-y/--map, not both")
        if y_full is not None:
            y = parse_vector(y_full, "y_full")
            if len(y) != L:
                raise InputError(f"y_full length {len(y)} != number of equations {L}")
            rec_map = identity_map(L)
            red_y = y
        elif reduced_y is not None or map_rows is not None:
            if reduced_y is None or map_rows is None:
                raise InputError("--reduced-y and --map must be given together")
            red_y = parse_vector(reduced_y, "reduced_y")
            y = mat_vec_mul_rat(map_rows, red_y, "reconstruction.map")
            if len(y) != L:
                raise InputError(f"map has {len(y)} rows but system has {L} equations")
            # validate map entries are rationals for hashing/manifest fidelity
            for i, row in enumerate(map_rows):
                if not isinstance(row, list) or len(row) != len(red_y):
                    raise InputError(f"map row {i} must have length {len(red_y)}")
                for j, x in enumerate(row):
                    parse_rational(x, f"map[{i}][{j}]")
            rec_map = map_rows
        else:
            y = [Fraction(0)] * L
            rec_map = identity_map(L)
            red_y = y
        obj = Fraction(0)
        for k in range(L):
            obj += y[k] * rhs[k]
        cert = {"kind": "infeasibility_farkas"}
        if claimed_objective:
            cert["claimed_dual_objective"] = rat_str(obj)
            if -obj > 0:
                cert["claimed_margin"] = rat_str(-obj)
        if include_full_y:
            cert["y"] = [rat_str(v) for v in y]
        if psd_factors is not None:
            cert["psd_factors"] = psd_factors
        cert["_computed_y_full"] = [rat_str(v) for v in y]  # removed before writing
    elif mode == "primal":
        if claim_type is None:
            claim_type = "feasibility_certificate"
        if blocks is None:
            if not zero_primal:
                raise InputError("primal mode requires --blocks or --zero-primal")
            blocks = {}
            for b in system["psd_blocks"]:
                n = b["size"]
                blocks[b["name"]] = {"sparse": []}
        if not isinstance(blocks, dict):
            raise InputError("blocks must be an object mapping block name -> matrix")
        names = {b["name"] for b in system["psd_blocks"]}
        if set(blocks) != names:
            raise InputError(f"blocks keys must exactly match system blocks {sorted(names)}, got {sorted(blocks)}")
        nfv = len(system["free_variables"])
        if free_values is None:
            free_values = []
        fv = parse_vector(free_values, "free_values")
        if len(fv) != nfv:
            raise InputError(f"free_values length {len(fv)} != number of free variables {nfv}")
        cert = {"kind": "feasibility_primal",
                "blocks": blocks,
                "free_values": [rat_str(x) for x in fv]}
        y = None
    else:
        raise InputError("mode must be farkas or primal")

    reconstruction = {
        "map": rec_map if mode == "farkas" else identity_map(L),
        "reduced_y": [rat_str(v) for v in (red_y if mode == "farkas" else [Fraction(0)] * L)],
        **hs,
    }
    if mode != "farkas":
        # For primal certificates reconstruction is still required by the verifier;
        # an arbitrary valid (map, reduced_y) pair is accepted (it only feeds y_full).
        pass
    manifest["claim_type"] = claim_type
    manifest["certificate"] = {k: v for k, v in cert.items() if not k.startswith("_")}
    manifest["reconstruction"] = reconstruction
    if target is not None:
        manifest["target"] = target
    if source is not None:
        manifest["source"] = source

    if reduced_system is not None:
        validate_system_basic(reduced_system)
        rh = system_hashes(reduced_system)
        manifest["reduced_system"] = reduced_system if not reference_system else None
        reconstruction["reduced_system_sha256"] = rh["system_sha256"]
        if manifest.get("reduced_system") is None:
            del manifest["reduced_system"]
    return manifest, (y if mode == "farkas" else None), obj if mode == "farkas" else None


def write_manifest_files(manifest, system, out_path: Path, reference_system: bool,
                         system_name: str = "system.json", compact: bool = True):
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if reference_system:
        sys_path = out_path.parent / system_name
        sys_path.write_text(canonical_json(system) + "\n", encoding="utf-8")
        raw_sha = sha256_bytes(sys_path.read_bytes())
        manifest["system"] = {"path": system_name, "sha256": raw_sha}
    else:
        manifest["system"] = system
    text = json.dumps(manifest, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                      allow_nan=False) + "\n" if compact else json.dumps(manifest, indent=1, sort_keys=True,
                                                                          ensure_ascii=True, allow_nan=False) + "\n"
    out_path.write_text(text, encoding="utf-8")
    return out_path


def run_verifier(manifest_path: Path, verifier_path: Path, json_out: Path | None = None):
    cmd = [sys.executable, "-B", "-W", "error", str(verifier_path), "--manifest", str(manifest_path)]
    if json_out is not None:
        cmd += ["--json-out", str(json_out)]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    try:
        report = json.loads(p.stdout)
    except Exception:
        report = {"parse_error": True, "stdout": p.stdout[-2000:], "stderr": p.stderr[-2000:],
                  "returncode": p.returncode}
    return p.returncode, report, p.stderr


def load_json_arg(path_or_None):
    if path_or_None is None:
        return None
    obj, _ = load_json(Path(path_or_None))
    return obj


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--system", default=None, help="exact rational system JSON in verifier format")
    ap.add_argument("--out", default=None, help="output manifest path")
    ap.add_argument("--mode", choices=["farkas", "primal"], default=None)
    ap.add_argument("--claim-id", default=None)
    ap.add_argument("--claim-type", choices=["exclusion_certificate", "feasibility_certificate", "diagnostic"], default=None)
    ap.add_argument("--y-full", default=None)
    ap.add_argument("--reduced-y", default=None)
    ap.add_argument("--map", dest="map_path", default=None)
    ap.add_argument("--psd-factors", default=None)
    ap.add_argument("--blocks", default=None)
    ap.add_argument("--free-values", default=None)
    ap.add_argument("--zero-primal", action="store_true")
    ap.add_argument("--reference-system", action="store_true")
    ap.add_argument("--system-name", default=None)
    ap.add_argument("--include-full-y", action="store_true")
    ap.add_argument("--reduced-system", default=None)
    ap.add_argument("--target", default=None, help="JSON file -> manifest target metadata (optional, not validated)")
    ap.add_argument("--source", default=None, help="JSON file -> manifest source metadata (optional, not validated)")
    ap.add_argument("--no-claimed", action="store_true", help="omit claimed_dual_objective/margin")
    ap.add_argument("--verify", action="store_true", help="run pinned verifier on the produced manifest")
    ap.add_argument("--require-accepted", action="store_true", help="exit 3 unless verifier accepted")
    ap.add_argument("--verifier", default=str(DEFAULT_VERIFIER))
    ap.add_argument("--json-out", default=None)
    ap.add_argument("--indent", action="store_true", help="indent manifest (default compact canonical-ready)")
    ap.add_argument("--hash-system", default=None, help="print canonical hashes for SYSTEM json and exit")
    args = ap.parse_args(argv)

    if args.hash_system:
        raw = Path(args.hash_system).read_bytes()
        system = loads_strict(raw)
        hs = system_hashes(system)
        validate_system_basic(system)
        out = {"ok": True, "path": args.hash_system, "raw_file_sha256": sha256_bytes(raw), "hashes": hs}
        print(json.dumps(out, sort_keys=True, indent=2))
        return 0

    if not args.system or not args.out or not args.mode or not args.claim_id:
        ap.error("--system, --out, --mode and --claim-id are required unless --hash-system is used")
    system, raw_system = load_json(Path(args.system))
    y_full = load_json_arg(args.y_full)
    reduced_y = load_json_arg(args.reduced_y)
    map_rows = load_json_arg(args.map_path)
    psd_factors = load_json_arg(args.psd_factors)
    blocks = load_json_arg(args.blocks)
    free_values = load_json_arg(args.free_values)
    reduced_system = load_json_arg(args.reduced_system)
    target = load_json_arg(args.target)
    source = load_json_arg(args.source)
    if source is None:
        source = {"builder": "build_rational_manifest.py", "agent": "qd-p4-w19",
                  "verifier": "checks/verify_rational_farkas.py v1.0.1"}
    out_path = Path(args.out)
    sys_name = args.system_name or (out_path.stem + ".system.json")

    manifest, y, obj = build_manifest(
        system, args.mode, args.claim_id, claim_type=args.claim_type,
        y_full=y_full, reduced_y=reduced_y, map_rows=map_rows,
        psd_factors=psd_factors, blocks=blocks, free_values=free_values,
        zero_primal=args.zero_primal, reference_system=args.reference_system,
        out_dir=out_path.parent, system_name=sys_name,
        claimed_objective=not args.no_claimed, include_full_y=args.include_full_y,
        reduced_system=reduced_system, target=target, source=source,
    )
    write_manifest_files(manifest, system, out_path, args.reference_system,
                         system_name=sys_name, compact=not args.indent)
    report = {"ok": True, "manifest": str(out_path),
              "system_hashes": system_hashes(system),
              "claim_type": manifest["claim_type"], "certificate_kind": manifest["certificate"]["kind"],
              "computed_objective": (rat_str(obj) if obj is not None else None),
              "computed_margin": (rat_str(-obj) if obj is not None else None)}
    rc = 0
    if args.verify:
        jout = Path(args.json_out) if args.json_out else out_path.with_suffix(out_path.suffix + ".verify.json")
        vrc, vrep, verr = run_verifier(out_path, Path(args.verifier), jout)
        report["verifier_returncode"] = vrc
        report["verifier_ok"] = bool(vrep.get("ok"))
        results = vrep.get("results") or []
        if results:
            report["accepted"] = bool(results[0].get("accepted"))
            report["failed_checks"] = results[0].get("failed_checks", [])
            report["verifier_summary"] = results[0].get("summary", {})
        report["verifier_stderr_tail"] = verr[-500:] if verr else ""
        if args.require_accepted and not report.get("accepted"):
            rc = 3
    print(json.dumps(report, sort_keys=True, indent=2))
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
