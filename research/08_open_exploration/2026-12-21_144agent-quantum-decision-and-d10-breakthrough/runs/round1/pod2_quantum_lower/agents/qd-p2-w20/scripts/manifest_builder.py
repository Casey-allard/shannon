#!/usr/bin/env python3
"""Reusable builder/validator for shared-verifier `povm_code` manifests (v1.1.0).

Import these helpers from your own script, or copy this file next to your
certificate builder. The verifier is in checks/verify_lower_and_quantum.py of
the campaign root; it is the authority. This helper only packages arrays and
metadata so the manifest cannot fail for avoidable schema/hash reasons.

Example
-------
    from manifest_builder import (
        canonical_sites, save_povm_arrays, build_povm_manifest,
        write_manifest, validate_manifest_basics,
    )
    sites = canonical_sites()
    arrays_path = "outputs/arrays/my_code.npz"
    save_povm_arrays(arrays_path, rho, effects=effects, vectors=vectors)
    man = build_povm_manifest(
        claim_id="unique-claim-id",
        claim_type="povm_control",          # or "povm_m11_code"
        m=10, rank=1, local_dimension=1,
        sites=sites, data_path=arrays_path,
        manifest_dir="outputs/manifests",
        claim="human-readable statement",
    )
    write_manifest(man, "outputs/manifests/my_manifest.json")
    problems = validate_manifest_basics(man)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import tempfile
from pathlib import Path

ALLOWED_CLAIM_TYPES = ("povm_m11_code", "povm_control")
GRAPH_C7_SQUARE = "C7⊠²"
ALLOWED_GRAPH_TOKENS = (
    "c7⊠c7", "c7⊠²", "c7⊠2", "c7^2", "c7×c7", "c7xc7",
    "c7strongc7", "c7strongsquare",
)
DEFAULT_KEYS = {"rho_key": "rho", "effects_key": "effects", "vectors_key": "vectors"}


def canonical_sites() -> list:
    """Canonical 49-vertex order matching c7sq.py VERT and effect axis u=x*7+y."""
    return [[x, y] for x in range(7) for y in range(7)]


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def array_receipt(arr) -> dict:
    import numpy as np
    a = np.asarray(arr)
    c = np.ascontiguousarray(a)
    return {
        "shape": list(c.shape),
        "dtype": str(c.dtype),
        "sha256": hashlib.sha256(c.tobytes()).hexdigest(),
    }


def validate_sites(sites) -> None:
    if not isinstance(sites, list) or len(sites) != 49:
        raise ValueError("sites must be a list of all 49 vertices")
    seen = set()
    for item in sites:
        if not isinstance(item, list) or len(item) != 2:
            raise ValueError("each site must be a 2-list [x,y]")
        x, y = item
        if type(x) is not int or type(y) is not int or not (0 <= x <= 6 and 0 <= y <= 6):
            raise ValueError("site coordinates must be JSON ints in 0..6")
        seen.add((x, y))
    if len(seen) != 49:
        raise ValueError("sites must be a permutation of all 49 vertices (duplicates found)")


def save_povm_arrays(path, rho, effects=None, vectors=None, *,
                     rho_key: str = "rho", effects_key: str = "effects",
                     vectors_key: str = "vectors") -> dict:
    """Save arrays for a povm_code manifest and return receipts.

    Converts all arrays to complex128. Only includes vectors if given (rank-one
    rank-one-per-site constructions only; omit for higher-rank effects).
    """
    import numpy as np
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    rho_c = np.asarray(rho, dtype=np.complex128)
    payload = {rho_key: rho_c}
    receipts = {"rho": array_receipt(rho_c)}
    if effects is not None:
        eff_c = np.asarray(effects, dtype=np.complex128)
        payload[effects_key] = eff_c
        receipts["effects"] = array_receipt(eff_c)
    if vectors is not None:
        vec_c = np.asarray(vectors, dtype=np.complex128)
        payload[vectors_key] = vec_c
        receipts["vectors"] = array_receipt(vec_c)
    np.savez(target, **payload)
    receipts["npz_sha256"] = sha256_file(target)
    receipts["npz_path"] = str(target)
    return receipts


def build_povm_manifest(
    *, claim_id: str, claim_type: str, m: int, rank: int, local_dimension: int,
    sites, data_path, manifest_dir=None, graph: str = GRAPH_C7_SQUARE,
    rho_key: str = "rho", effects_key: str = "effects",
    vectors_key: str = "vectors", claim: str | None = None,
    extra: dict | None = None,
) -> dict:
    """Build a schema-complete povm_code manifest with correct relative path & sha256."""
    if claim_type not in ALLOWED_CLAIM_TYPES:
        raise ValueError(f"claim_type must be one of {ALLOWED_CLAIM_TYPES}")
    validate_sites(sites)
    if type(m) is not int or m < 1:
        raise ValueError("m must be an integer >= 1")
    if type(rank) is not int or rank < 1:
        raise ValueError("rank must be an integer >= 1")
    if type(local_dimension) is not int or local_dimension < rank:
        raise ValueError("local_dimension must be an integer >= rank")
    if claim_type == "povm_m11_code" and m != 11:
        raise ValueError("povm_m11_code requires m == 11")
    data_target = Path(data_path).resolve()
    if not data_target.is_file():
        raise FileNotFoundError(str(data_target))
    if manifest_dir is not None:
        rel = os.path.relpath(str(data_target), str(Path(manifest_dir).resolve()))
    else:
        rel = str(data_target)
    data = {
        "path": rel,
        "sha256": sha256_file(data_target),
        "rho_key": rho_key,
        "effects_key": effects_key,
    }
    if vectors_key:
        data["vectors_key"] = vectors_key
    man = {
        "manifest_kind": "povm_code",
        "claim_id": claim_id,
        "claim_type": claim_type,
        "graph": graph,
        "m": int(m),
        "rank": int(rank),
        "local_dimension": int(local_dimension),
        "sites": [list(p) for p in sites],
        "data": data,
    }
    if claim is not None:
        man["claim"] = str(claim)
    if extra:
        for k, v in extra.items():
            if k in man:
                raise ValueError(f"extra key collides with manifest field: {k}")
            man[k] = v
    return man


def write_manifest(manifest: dict, path) -> Path:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with open(target, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, ensure_ascii=False)
        fh.write("\n")
    return target


def validate_manifest_basics(manifest: dict, base_dir=None) -> list:
    """Non-authoritative local checks mirroring the schema and data sha256.

    Returns a list of problem strings (empty means structurally plausible).
    The shared verifier remains the authority for numerical acceptance.
    """
    import numpy as np
    problems = []
    if not isinstance(manifest, dict):
        return ["manifest is not a JSON object"]
    if manifest.get("manifest_kind") != "povm_code":
        problems.append("manifest_kind must be 'povm_code'")
    for key in ("claim_id", "claim_type", "graph", "m", "rank",
                "local_dimension", "sites", "data"):
        if key not in manifest:
            problems.append(f"missing required field {key}")
    cid = manifest.get("claim_id")
    if not isinstance(cid, str) or not cid.strip():
        problems.append("claim_id must be a non-empty string")
    ct = manifest.get("claim_type")
    if ct not in ALLOWED_CLAIM_TYPES:
        problems.append(f"claim_type must be in {ALLOWED_CLAIM_TYPES}")
    graph_norm = (str(manifest.get("graph", "")).replace(" ", "")
                  .replace("\\boxtimes", "⊠").lower())
    if graph_norm not in ALLOWED_GRAPH_TOKENS:
        problems.append("graph is not an accepted C7 strong-square token")
    m = manifest.get("m")
    if type(m) is not int or m < 1:
        problems.append("m must be a JSON int >= 1")
    if ct == "povm_m11_code" and m != 11:
        problems.append("povm_m11_code requires m == 11")
    try:
        validate_sites(manifest.get("sites"))
    except Exception as exc:
        problems.append(f"sites: {exc}")
    rank = manifest.get("rank")
    ld = manifest.get("local_dimension")
    if type(rank) is not int or rank < 1:
        problems.append("rank must be a JSON int >= 1")
    if type(ld) is not int or ld < 1:
        problems.append("local_dimension must be a JSON int >= 1")
    if type(rank) is int and type(ld) is int and ld < rank:
        problems.append("local_dimension must be >= rank")
    data = manifest.get("data")
    if not isinstance(data, dict):
        problems.append("data must be an object")
        return problems
    dp = data.get("path")
    if not isinstance(dp, str) or not dp.strip():
        problems.append("data.path missing")
        return problems
    target = Path(dp)
    if not target.is_absolute():
        target = Path(base_dir if base_dir is not None else Path.cwd()) / target
    if not target.is_file():
        problems.append(f"data.path does not exist from cwd: {dp}")
        return problems
    actual = sha256_file(target)
    if data.get("sha256") != actual:
        problems.append(f"data.sha256 mismatch: declared={data.get('sha256')} actual={actual}")
    try:
        with np.load(target, allow_pickle=False) as z:
            keys = set(z.files)
            rk = data.get("rho_key", "rho")
            ek = data.get("effects_key", "effects")
            vk = data.get("vectors_key", "vectors")
            if rk not in keys:
                problems.append(f"rho key {rk!r} missing")
                return problems
            rho = np.asarray(z[rk])
            if rho.ndim != 2 or rho.shape[0] != rho.shape[1]:
                problems.append("rho must be square 2-D")
                return problems
            r = rho.shape[0]
            if r != rank:
                problems.append(f"rho dimension {r} != declared rank {rank}")
            if ek in keys:
                effects = np.asarray(z[ek])
                if effects.shape != (m, 49, r, r):
                    problems.append(f"effects shape {effects.shape} != {(m, 49, r, r)}")
            elif vk in keys:
                vec = np.asarray(z[vk])
                if vec.shape != (m, 49, r):
                    problems.append(f"vectors shape {vec.shape} != {(m, 49, r)}")
            else:
                problems.append("neither effects nor vectors key present")
    except Exception as exc:
        problems.append(f"npz load error: {type(exc).__name__}: {exc}")
    return problems


def _selftest() -> int:
    import numpy as np
    with tempfile.TemporaryDirectory(prefix="qd_p2_w20_manifest_builder_") as td:
        root = Path(td)
        sites = canonical_sites()
        indep = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3),
                 (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
        rho = np.array([[1.0 + 0j]], dtype=np.complex128)
        effects = np.zeros((10, 49, 1, 1), dtype=np.complex128)
        vectors = np.zeros((10, 49, 1), dtype=np.complex128)
        for i, (x, y) in enumerate(indep):
            u = x * 7 + y
            effects[i, u, 0, 0] = 1.0
            vectors[i, u, 0] = 1.0
        arrays_path = root / "arrays" / "demo.npz"
        receipts = save_povm_arrays(arrays_path, rho, effects=effects, vectors=vectors)
        man = build_povm_manifest(
            claim_id="manifest-builder-selftest", claim_type="povm_control",
            m=10, rank=1, local_dimension=1, sites=sites,
            data_path=arrays_path, manifest_dir=root / "manifests")
        man_path = write_manifest(man, root / "manifests" / "demo.json")
        problems = validate_manifest_basics(man, base_dir=man_path.parent)
        assert not problems, problems
        assert receipts["npz_sha256"] == man["data"]["sha256"]
        print(json.dumps({
            "selftest": "ok",
            "manifest_path": str(man_path),
            "data_relative_path": man["data"]["path"],
            "data_sha256": man["data"]["sha256"],
            "problems": problems,
        }, indent=2))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        return _selftest()
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
