#!/usr/bin/env python3
"""povm_code manifest generator matching checks/verify_lower_and_quantum.py --schema.

Given an .npz holding rho (r,r) and effects/betas (m,49,r,r) -- and optionally
vectors (m,49,r) -- emit a `povm_code` manifest JSON with:
  * explicit site list in effect-axis order (default canonical C7^2 order
    [[0,0],[0,1],...,[6,6]]; --site-order yx swaps coordinate interpretation
    to site index u <-> [u % 7, u // 7]),
  * sha256 of the raw .npz bytes,
  * rank / local_dimension / m metadata,
  * optional --write-npz normalisation to canonical keys rho / effects / vectors.

Safety: the default claim_type is `povm_control`.  Only an explicit
`--claim-type povm_m11_code` (or `--require-survivor --claim-type povm_m11_code`)
claims a code; with --require-survivor the independent residual checker must
pass (< 1e-12) first.  Even then a float witness is NOT an exact certificate:
the exact algebraic/cyclotomic lift remains required.

Examples:
  python povm_manifest.py --npz arr.npz --out m.json --claim-id id --claim-type povm_control
  python povm_manifest.py --npz survivor.npz --write-npz canon.npz --out m.json \
      --claim-id survivor --claim-type povm_m11_code --require-survivor
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import independent_residual as indep  # noqa: E402  (same-agent standalone checker)


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sites_for_order(order: str):
    verts = [(x, y) for x in range(7) for y in range(7)]
    if order == "xy":
        return [[x, y] for (x, y) in verts]
    if order == "yx":
        # axis index u = 7*y + x  <->  site [x,y] = [u % 7, u // 7]
        return [[u % 7, u // 7] for u in range(49)]
    raise ValueError(f"unknown site order {order!r}")


def validate_manifest_data(manifest: dict, base_dir: str) -> dict:
    """Defence-in-depth against the v1.1.0 schema bug where a povm_code
    manifest with absent/null data can still be reported accepted=true.

    A manifest is only evidentially usable if `data` is a dict with a
    non-empty path, a matching sha256, an existing readable .npz, and the
    declared rho/effects(/vectors) arrays with consistent shapes.
    """
    errors = []
    warnings = []
    out = {"data_present_and_valid": False, "errors": errors, "warnings": warnings}
    data = manifest.get("data") if isinstance(manifest, dict) else None
    if not isinstance(data, dict):
        errors.append("data_missing_or_not_dict")
        return out
    path_field = data.get("path")
    sha_decl = data.get("sha256")
    if not isinstance(path_field, str) or not path_field.strip():
        errors.append("data.path_missing")
    if not isinstance(sha_decl, str) or len(sha_decl) != 64:
        errors.append("data.sha256_missing_or_bad")
    if errors:
        return out
    target = path_field if os.path.isabs(path_field) else os.path.join(base_dir, path_field)
    if not os.path.isfile(target):
        errors.append("data.file_missing")
        return out
    raw_sha = sha256_file(target)
    out["sha256_actual"] = raw_sha
    if raw_sha != sha_decl:
        errors.append("data.sha256_mismatch")
    rho_key = data.get("rho_key", "rho")
    eff_key = data.get("effects_key", "effects")
    vec_key = data.get("vectors_key")
    try:
        with np.load(target, allow_pickle=False) as z:
            keys = list(z.files)
            out["npz_keys"] = keys
            if rho_key not in keys:
                errors.append(f"missing_rho_key:{rho_key}")
            if eff_key not in keys:
                errors.append(f"missing_effects_key:{eff_key}")
            if vec_key and vec_key not in keys:
                # vectors are optional; the copied verifier also treats an
                # absent vectors key as None and skips the Gram check.
                warnings.append(f"declared_vectors_key_absent:{vec_key}")
            if errors:
                return out
            rho = np.array(z[rho_key]); effects = np.array(z[eff_key])
            vectors = np.array(z[vec_key]) if (vec_key and vec_key in keys) else None
    except Exception as exc:  # noqa: BLE001
        errors.append(f"npz_load_error:{type(exc).__name__}")
        return out
    out["rho_shape"] = list(rho.shape); out["effects_shape"] = list(effects.shape)
    out["rho_dtype"] = str(rho.dtype); out["effects_dtype"] = str(effects.dtype)
    if rho.ndim != 2 or rho.shape[0] != rho.shape[1] or rho.shape[0] < 1:
        errors.append("rho_not_square")
        return out
    r = rho.shape[0]
    m = manifest.get("m")
    if effects.ndim != 4 or effects.shape[1:] != (49, r, r):
        errors.append(f"effects_bad_shape:{effects.shape}")
    if isinstance(m, int) and effects.shape[0] != m:
        errors.append(f"effects_m_mismatch:{effects.shape[0]}!={m}")
    if manifest.get("rank") != r:
        errors.append(f"rank_mismatch:{manifest.get('rank')}!={r}")
    if not np.isfinite(rho).all() or not np.isfinite(effects).all():
        errors.append("non_finite_arrays")
    if vectors is not None:
        out["vectors_shape"] = list(vectors.shape)
        if vectors.shape != (effects.shape[0], 49, r):
            errors.append(f"vectors_bad_shape:{vectors.shape}")
        else:
            outer = vectors[..., :, None] * vectors[..., None, :].conj()
            gram = float(np.max(np.abs(effects.astype(np.complex128) - outer)))
            out["gram_residual_max_abs"] = gram
    out["independently_recomputed_residuals_present"] = False
    out["note"] = ("data present and structurally valid; residual acceptance must come from "
                   "independent recomputation, not only the verifier's accepted flag")
    if not errors:
        out["data_present_and_valid"] = True
    return out


def load_arrays(npz_path: str, rho_key: str, effects_key: str, vectors_key):
    with np.load(npz_path, allow_pickle=False) as z:
        keys = list(z.files)
        if rho_key not in keys:
            raise KeyError(f"{npz_path}: missing rho key {rho_key!r}; keys={keys}")
        if effects_key not in keys:
            raise KeyError(f"{npz_path}: missing effects key {effects_key!r}; keys={keys}")
        rho = np.array(z[rho_key])
        effects = np.array(z[effects_key])
        vectors = np.array(z[vectors_key]) if (vectors_key and vectors_key in keys) else None
        if vectors_key and vectors is None:
            raise KeyError(f"{npz_path}: missing vectors key {vectors_key!r}; keys={keys}")
    return rho, effects, vectors


def generate_manifest(
    *,
    npz_path: str,
    out_path: str | None,
    claim_id: str,
    claim_type: str,
    claim: str | None = None,
    rho_key: str = "rho",
    effects_key: str = "betas",
    vectors_key: str | None = None,
    site_order: str = "xy",
    rank: int | None = None,
    local_dimension: int | None = None,
    data_path: str | None = None,
    write_npz: str | None = None,
    require_survivor: bool = False,
    graph: str = "C7⊠²",
) -> dict:
    rho, effects, vectors = load_arrays(npz_path, rho_key, effects_key, vectors_key)
    if rho.ndim != 2 or rho.shape[0] != rho.shape[1]:
        raise ValueError(f"rho must be square 2-D; got {rho.shape}")
    r = int(rho.shape[0])
    if effects.ndim != 4 or effects.shape[1:] != (49, r, r):
        raise ValueError(f"effects must be (m,49,r,r) with r={r}; got {effects.shape}")
    m = int(effects.shape[0])
    if vectors is not None and (vectors.ndim != 3 or vectors.shape != (m, 49, r)):
        raise ValueError(f"vectors must be (m,49,r)={(m,49,r)}; got {vectors.shape}")

    rank_use = int(rank) if rank is not None else r
    local_dim_use = int(local_dimension) if local_dimension is not None else int(rank_use)
    if local_dim_use < r:
        raise ValueError(f"local_dimension {local_dim_use} must be >= rho dimension {r}")
    # numeric rank as the schema verifier counts it (eigenvalue > 1e-9)
    rho_c = rho.astype(np.complex128)
    eig = np.linalg.eigvalsh(0.5 * (rho_c + rho_c.conj().T))
    numeric_rank = int(np.sum(eig > 1e-9))

    if claim_type == "povm_m11_code":
        if m != 11:
            raise SystemExit(f"REFUSING povm_m11_code manifest: m={m} != 11")
        if numeric_rank != rank_use:
            raise SystemExit(
                f"REFUSING povm_m11_code manifest: numeric rank {numeric_rank} != declared rank {rank_use}"
            )

    # --- optional survivor guard (numerical only; exact lift still separate) --
    guard = None
    if require_survivor:
        rep = indep.verify_ensemble(rho, effects)
        guard = {
            "checked": True,
            "residual_metric": rep.get("residual_metric"),
            "feasible_numeric_1e-12": rep.get("feasible_numeric_1e-12", False),
            "min_eig_rho": rep.get("min_eig_rho"),
            "min_eig_beta": rep.get("min_eig_beta"),
            "sum_residual": rep.get("sum_residual"),
            "cross_product_fro_max": rep.get("cross_product_fro_max"),
            "note": "numeric residual guard only; exact algebraic lift still required",
        }
        if claim_type == "povm_m11_code" and not rep.get("feasible_numeric_1e-12", False):
            raise SystemExit(
                "REFUSING povm_m11_code manifest: independent residual check failed "
                f"(residual_metric={rep.get('residual_metric')!r}, "
                f"feasible_numeric_1e-12=False)"
            )

    target_npz = npz_path
    if write_npz:
        target_npz = os.path.abspath(write_npz)
        os.makedirs(os.path.dirname(target_npz), exist_ok=True)
        payload = {"rho": np.asarray(rho, dtype=np.complex128),
                   "effects": np.asarray(effects, dtype=np.complex128)}
        if vectors is not None:
            payload["vectors"] = np.asarray(vectors, dtype=np.complex128)
        np.savez(target_npz, **payload)

    sha = sha256_file(target_npz)
    if data_path is not None:
        rel = data_path
    elif out_path:
        rel = os.path.relpath(os.path.abspath(target_npz), os.path.dirname(os.path.abspath(out_path)))
    else:
        rel = target_npz

    data = {
        "path": rel,
        "sha256": sha,
        "rho_key": "rho",
        "effects_key": "effects" if write_npz else effects_key,
    }
    if vectors is not None:
        data["vectors_key"] = "vectors" if write_npz else vectors_key

    manifest = {
        "manifest_kind": "povm_code",
        "claim_id": claim_id,
        "claim": claim or (
            "povm_code control manifest (NOT asserted to be a code)"
            if claim_type == "povm_control" else
            "numerical m=11 povm_code candidate; exact algebraic lift pending"
        ),
        "claim_type": claim_type,
        "graph": graph,
        "m": m,
        "rank": rank_use,
        "local_dimension": local_dim_use,
        "sites": sites_for_order(site_order),
        "data": data,
        "provenance": {
            "generator": "qd-p2-w21/scripts/povm_manifest.py",
            "source_npz": os.path.abspath(npz_path),
            "source_npz_sha256": sha256_file(npz_path),
            "site_order": site_order,
            "rho_shape": list(np.asarray(rho).shape),
            "rho_dtype": str(np.asarray(rho).dtype),
            "effects_shape": list(np.asarray(effects).shape),
            "effects_dtype": str(np.asarray(effects).dtype),
            "numeric_rank_rho_gt_1e-9": numeric_rank,
            "numeric_rank_equals_declared_rank": bool(numeric_rank == rank_use),
            "npz_sha256": sha,
            "note": "float arrays; exact lift to Q(zeta7)/algebraic required before any m=11 claim",
        },
    }
    if guard is not None:
        manifest["survivor_guard"] = guard
    if out_path:
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        with open(out_path, "w") as fh:
            json.dump(manifest, fh, indent=2)
            fh.write("\n")
        # defence-in-depth: never leave a generated manifest whose data block
        # does not resolve to real, hash-matching arrays.
        base = os.path.dirname(os.path.abspath(out_path))
        val = validate_manifest_data(manifest, base)
        if not val["data_present_and_valid"]:
            raise SystemExit("GENERATED MANIFEST FAILED LOCAL DATA GUARD: "
                             + json.dumps(val.get("errors")))
    return manifest


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="povm_code manifest generator")
    ap.add_argument("--npz", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--claim-id", default=None)
    ap.add_argument("--claim", default=None)
    ap.add_argument("--claim-type", choices=["povm_control", "povm_m11_code"], default="povm_control")
    ap.add_argument("--rho-key", default="rho")
    ap.add_argument("--effects-key", default="betas")
    ap.add_argument("--vectors-key", default=None)
    ap.add_argument("--site-order", choices=["xy", "yx"], default="xy")
    ap.add_argument("--rank", type=int, default=None)
    ap.add_argument("--local-dim", type=int, default=None)
    ap.add_argument("--data-path", default=None)
    ap.add_argument("--write-npz", default=None)
    ap.add_argument("--require-survivor", action="store_true")
    ap.add_argument("--validate-manifest", default=None,
                    help="validate an existing manifest's data block and exit (0 valid / 1 invalid)")
    args = ap.parse_args(argv)
    if args.validate_manifest:
        with open(args.validate_manifest) as fh:
            obj = json.load(fh)
        res = validate_manifest_data(obj, os.path.dirname(os.path.abspath(args.validate_manifest)))
        print(json.dumps(res, indent=2))
        return 0 if res["data_present_and_valid"] else 1
    if not args.npz or not args.claim_id:
        ap.error("--npz and --claim-id are required unless --validate-manifest is used")
    man = generate_manifest(
        npz_path=args.npz, out_path=args.out, claim_id=args.claim_id,
        claim_type=args.claim_type, claim=args.claim, rho_key=args.rho_key,
        effects_key=args.effects_key, vectors_key=args.vectors_key,
        site_order=args.site_order, rank=args.rank, local_dimension=args.local_dim,
        data_path=args.data_path, write_npz=args.write_npz,
        require_survivor=args.require_survivor,
    )
    if not args.out:
        print(json.dumps(man, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
