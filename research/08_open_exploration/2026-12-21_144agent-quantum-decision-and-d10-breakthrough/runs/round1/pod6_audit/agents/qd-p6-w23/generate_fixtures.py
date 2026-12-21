#!/usr/bin/env python3
"""Deterministic fixture generator for the red-team tamper suite of
checks/verify_rational_farkas.py (manifest_kind == "rational_farkas").

Writes only under this agent directory:
  fixtures/manifests/*.json   inline-system manifests (valid + tampered)
  fixtures/raw/*.json         raw-byte / raw-text malformed manifests
  fixtures/refs/*.json        system files referenced by path+sha256
  fixtures/cli/...            systems and scan directories for CLI tests
  fixtures/scan_dirs/...
  expected.json               every case with its documented expected verdict

Expected verdict fields for each manifest case:
  expect_ok        -> verifier result["ok"]        (all checks pass)
  expect_accepted  -> verifier result["accepted"]  (valid exclusion/feasibility cert)
  expect_exit      -> CLI exit code (0 iff report ok, 1 otherwise)
  tier             -> "core" (must match schema/math) or "advisory" (hardening)
  target_check_any -> substring(s) expected in at least one failed check name
                      (informational; rejection must still be fail-closed)

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error generate_fixtures.py
"""
from __future__ import annotations

import copy
import datetime
import hashlib
import json
import os
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN_ROOT = HERE.parents[4]
FIX = HERE / "fixtures"
MAN = FIX / "manifests"
RAW = FIX / "raw"
REFS = FIX / "refs"
CLI = FIX / "cli"
SCAN = FIX / "scan_dirs"

Q = 10**80 + 7          # huge odd denominator for tiny-epsilon boundary tests
TINY_POS = f"1/{Q}"     # strictly positive tiny rational
ONE_PLUS_TINY = f"{Q + 1}/{Q}"
TWO_PLUS_TINY = f"{2 * Q + 1}/{Q}"
NEG_ONE_MINUS_TINY = f"-{Q + 1}/{Q}"
NEG_ONE_PLUS_TINY = f"-{Q - 1}/{Q}"


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False)


def sha_obj(obj):
    return hashlib.sha256(canonical(obj).encode("utf-8")).hexdigest()


def sha_bytes(data: bytes):
    return hashlib.sha256(data).hexdigest()


def sys_hashes(system):
    """Mirror of the documented canonical hashes (system object, not raw bytes)."""
    return {
        "system_sha256": sha_obj(system),
        "blocks_sha256": sha_obj(system["psd_blocks"]),
        "equations_sha256": sha_obj({"rhs": system["rhs"],
                                     "free_variables": system.get("free_variables")}),
    }


def B(name, size, coeffs):
    return {"name": name, "size": size, "constraint_coeffs": coeffs}


def FV(name, coeffs):
    return {"name": name, "coeffs": coeffs}


def S(blocks, rhs, free_vars=None):
    return {"psd_blocks": blocks, "rhs": rhs,
            "free_variables": [] if free_vars is None else free_vars}


def rec(system, map_rows, reduced_y, **over):
    r = {"map": map_rows, "reduced_y": reduced_y}
    r.update(sys_hashes(system))
    r.update(over)
    return r


def man(claim_id, claim_type, system, cert, reconstruction, **extra):
    m = {"manifest_kind": "rational_farkas", "claim_id": claim_id,
         "claim_type": claim_type, "system": system,
         "certificate": cert, "reconstruction": reconstruction}
    m.update(extra)
    return m


def clone(o):
    return copy.deepcopy(o)


def rehash(m):
    """Recompute reconstruction hashes for an inline, still-hashable system."""
    if not isinstance(m, dict):
        return m
    sys_raw = m.get("system")
    r = m.get("reconstruction")
    if isinstance(sys_raw, dict) and isinstance(r, dict) and "psd_blocks" in sys_raw and "rhs" in sys_raw:
        try:
            r.update(sys_hashes(sys_raw))
        except Exception:
            pass
    return m


CASES = []
CLI_CASES = []


def emit(case_id, category, *, manifest=None, raw=None, raw_bytes=None,
         expect_ok, expect_accepted, description, tamper, tier="core",
         target_check_any=None, oracle_expected=None, suffix=".json",
         subdir=None, compact=False):
    """Write one manifest fixture and register its expected verdict."""
    assert sum(x is not None for x in (manifest, raw, raw_bytes)) == 1
    if raw is not None or raw_bytes is not None:
        base = RAW if subdir is None else RAW / subdir
        base.mkdir(parents=True, exist_ok=True)
        p = base / (case_id + suffix)
        if raw_bytes is not None:
            p.write_bytes(raw_bytes)
        else:
            p.write_text(raw, encoding="utf-8")
    else:
        base = MAN if subdir is None else MAN / subdir
        base.mkdir(parents=True, exist_ok=True)
        p = base / (case_id + suffix)
        if compact:
            txt = json.dumps(manifest, sort_keys=True, separators=(",", ":"),
                             ensure_ascii=True, allow_nan=False)
        else:
            txt = json.dumps(manifest, sort_keys=True, indent=1,
                             ensure_ascii=True, allow_nan=False) + "\n"
        p.write_text(txt, encoding="utf-8")
    CASES.append({
        "id": case_id,
        "category": category,
        "tier": tier,
        "kind": "manifest",
        "path": str(p.relative_to(HERE)),
        "description": description,
        "tamper": tamper,
        "expect_ok": bool(expect_ok),
        "expect_accepted": bool(expect_accepted),
        "expect_exit": 0 if expect_ok else 1,
        "target_check_any": list(target_check_any or []),
        "oracle_expected": oracle_expected,
    })


def emit_cli(cli_id, argv, *, expect_exit, description, checks=None,
             tier="core", target=None):
    CLI_CASES.append({
        "id": cli_id,
        "argv": list(argv),
        "expect_exit": expect_exit,
        "description": description,
        "checks": checks or {},
        "tier": tier,
        "target": target,
    })


# ===========================================================================
# Base mathematical objects
# ===========================================================================
# Toy infeasible system: block x (1x1, PSD -> x >= 0), equation -x = 1.
SYS_T = S([B("x", 1, [[[-1]]])], [1])
CERT_T = {"kind": "infeasibility_farkas"}
REC_T = rec(SYS_T, [[1]], [-1])
MAN_T = man("pos_toy_int", "exclusion_certificate", SYS_T, CERT_T, REC_T)

# 2x2 diagonal example: <diag(1,0),X>=1, <diag(0,-1),X>=1 -> X00=1, X11=-1.
SYS_D2 = S([B("X", 2, [[[1, 0], [0, 0]], [[0, 0], [0, -1]]])], [1, 1])
REC_D2 = rec(SYS_D2, [[1, 0], [0, 1]], [1, -2])   # y=(1,-2), S=diag(1,2), obj=-1

# 3x3 PSD rank-2 slack: A = v v^T + w w^T, v=(1,1,1), w=(0,1,1).
A_PSD3 = [[1, 1, 1], [1, 2, 2], [1, 2, 2]]
# 3x3 indefinite matrix (det = -1); triggers the elimination-order bug.
A_IND3 = [[1, 1, -1], [1, 2, 0], [-1, 0, 1]]
I2 = [[1, 0], [0, 1]]
I3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]

# Feasible toy: x + s = 3, x,s >= 0; x=3, s=0.
SYS_F = S([B("x", 1, [[[1]]]), B("s", 1, [[[1]]])], [3])
REC_F = rec(SYS_F, [[1]], [0])
CERT_F = {"kind": "feasibility_primal", "blocks": {"x": [[3]], "s": [[0]]}}

# Feasible with one free variable: -x + z = 1; x=0, z=1.
SYS_FZ = S([B("x", 1, [[[-1]]])], [1], [FV("z", [1])])
REC_FZ = rec(SYS_FZ, [[1]], [0])
CERT_FZ = {"kind": "feasibility_primal", "blocks": {"x": [[0]]}, "free_values": [1]}

# Feasible 2x2 PSD block: <I,X> = 2.
SYS_F2 = S([B("X", 2, [I2])], [2])
REC_F2 = rec(SYS_F2, [[1]], [0])
CERT_F2 = {"kind": "feasibility_primal", "blocks": {"X": [[1, 1], [1, 1]]}}

# Feasible 3x3 PSD block: <I,X> = 5 with X=A_PSD3 (trace 5).
SYS_F3 = S([B("X", 3, [I3])], [5])
REC_F3 = rec(SYS_F3, [[1]], [0])
CERT_F3 = {"kind": "feasibility_primal", "blocks": {"X": A_PSD3}}

# Infeasible 3x3 system whose claimed Farkas slack is A_IND3.
SYS_I3 = S([B("X", 3, [A_IND3])], [-1])
REC_I3 = rec(SYS_I3, [[1]], [1])
CERT_I3 = {"kind": "infeasibility_farkas"}


# ===========================================================================
# 1. Positive controls (must be ACCEPTED)
# ===========================================================================
def pos(case_id, description, **kw):
    emit(case_id, "positive_control", expect_ok=True, expect_accepted=True,
         description=description, tamper="none (positive control)", **kw)


pos("pos_toy_int", "minimal 1x1 Farkas certificate, integer encoding", manifest=MAN_T)

pos("pos_claimed_fields_exact",
    "optional certificate.y / claimed_dual_objective / claimed_margin all exact",
    manifest=man("pos_claimed_fields_exact", "exclusion_certificate", SYS_T,
                 {"kind": "infeasibility_farkas", "y": [-1],
                  "claimed_dual_objective": "-1", "claimed_margin": "1"}, REC_T))

emit("pos_diagnostic_infeasible_valid", "positive_control",
     manifest=man("pos_diag_infeas", "diagnostic", SYS_T, CERT_T, REC_T),
     expect_ok=True, expect_accepted=False,
     description="diagnostic claim with valid infeasibility algebra: ok=true, accepted=false",
     tamper="none (diagnostic; never accepted)")

emit("pos_diagnostic_feasible_valid", "positive_control",
     manifest=man("pos_diag_feas", "diagnostic", SYS_F, CERT_F, REC_F),
     expect_ok=True, expect_accepted=False,
     description="diagnostic claim with valid feasibility algebra: ok=true, accepted=false",
     tamper="none (diagnostic; never accepted)")

pos("pos_metadata_tolerated",
    "unknown top-level metadata (source/target/notes) is tolerated",
    manifest=man("pos_metadata_tolerated", "exclusion_certificate", SYS_T, CERT_T, REC_T,
                 source={"pod": "redteam", "agent": "p6-w23"},
                 target={"claim": "toy"}, notes="allowed metadata"))

pos("pos_reduced_map_two_constraints",
    "two identical constraints with reconstruction map [[1],[1]], reduced_y=-1",
    manifest=man("pos_reduced_map", "exclusion_certificate",
                 S([B("x", 1, [[[-1]], [[-1]]])], [1, 1]),
                 {"kind": "infeasibility_farkas"},
                 rec(S([B("x", 1, [[[-1]], [[-1]]])], [1, 1]), [[1], [1]], [-1])))

pos("pos_map_extra_reduced_column",
    "map 1x2 with an extra zero reduced coordinate: y=[1,0]@[-1,99]=[-1]",
    manifest=man("pos_map_extra_col", "exclusion_certificate", SYS_T,
                 {"kind": "infeasibility_farkas"}, rec(SYS_T, [[1, 0]], [-1, 99])))

pos("pos_free_variable_cancellation_zero_slack",
    "free variable stationarity cancels: y=(-1,1), F=(1,1), S=0 PSD, obj=-1",
    manifest=man("pos_fv_cancel", "exclusion_certificate",
                 S([B("x", 1, [[[-1]], [[-1]]])], [2, 1], [FV("z", [1, 1])]),
                 {"kind": "infeasibility_farkas"},
                 rec(S([B("x", 1, [[[-1]], [[-1]]])], [2, 1], [FV("z", [1, 1])]),
                     [[1, 0], [0, 1]], [-1, 1])))

pos("pos_free_variable_zero_coeff",
    "free variable with zero coefficient imposes no stationarity obstruction",
    manifest=man("pos_fv_zero", "exclusion_certificate",
                 S([B("x", 1, [[[-1]]])], [1], [FV("z", [0])]),
                 {"kind": "infeasibility_farkas"},
                 rec(S([B("x", 1, [[[-1]]])], [1], [FV("z", [0])]), [[1]], [-1])))

pos("pos_zero_slack_psd",
    "S=0 is PSD and obj=-1<0: equation 0=-1 proves infeasibility",
    manifest=man("pos_zero_slack", "exclusion_certificate",
                 S([B("X", 2, [[[0, 0], [0, 0]]])], [-1]),
                 {"kind": "infeasibility_farkas",
                  "psd_factors": {"X": {"weights": [], "vectors": []}}},
                 rec(S([B("X", 2, [[[0, 0], [0, 0]]])], [-1]), [[1]], [1])))

pos("pos_psd_singular_2x2",
    "singular PSD slack [[1,1],[1,1]] accepted (PSD, not PD)",
    manifest=man("pos_psd_singular_2x2", "exclusion_certificate",
                 S([B("X", 2, [[[-1, -1], [-1, -1]]])], [1]),
                 {"kind": "infeasibility_farkas",
                  "psd_factors": {"X": {"weights": ["1"], "vectors": [["1", "1"]]}}},
                 rec(S([B("X", 2, [[[-1, -1], [-1, -1]]])], [1]), [[1]], [-1])))

pos("pos_psd3_coupled_rank2",
    "PSD 3x3 rank-2 slack A=[[1,1,1],[1,2,2],[1,2,2]] (the elimination-bug false reject)",
    manifest=man("pos_psd3_coupled_rank2", "exclusion_certificate",
                 S([B("X", 3, [[[-x for x in row] for row in A_PSD3]])], [1]),
                 {"kind": "infeasibility_farkas",
                  "psd_factors": {"X": {"weights": ["1", "1"],
                                        "vectors": [[1, 1, 1], [0, 1, 1]]}}},
                 rec(S([B("X", 3, [[[-x for x in row] for row in A_PSD3]])], [1]),
                     [[1]], [-1])))

pos("pos_rational_string_forms",
    "valid rational string forms: signs, leading zeros, unreduced p/q, p/1",
    manifest=man("pos_rational_string_forms", "exclusion_certificate",
                 S([B("x", 1, [[["-2/2"]]])], ["+1"]),
                 {"kind": "infeasibility_farkas",
                  "claimed_dual_objective": "-4/4", "claimed_margin": "0001",
                  "y": ["-01"],
                  "psd_factors": {"x": {"weights": ["+2/2"], "vectors": [["6/6"]]}}},
                 rec(S([B("x", 1, [[["-2/2"]]])], ["+1"]),
                     [["3/3"]], ["-01"])))

pos("pos_unreduced_negative_numerator",
    "unreduced rationals with negative numerators: C=-2, y=-1/2 -> S=1, margin=1/2",
    manifest=man("pos_unreduced", "exclusion_certificate",
                 S([B("x", 1, [[[-2]]])], [1]),
                 {"kind": "infeasibility_farkas", "claimed_margin": "2/4",
                  "psd_factors": {"x": {"weights": ["4/4"], "vectors": [["2/2"]]}}},
                 rec(S([B("x", 1, [[[-2]]])], [1]), [["1/2"]], ["-1"])))

_a = 10**60 + 3
_b = 10**60 + 7
SYS_HUGE = S([B("x", 1, [[[f"-{_a}/{_b}"]]])], [f"{_a}/{_b}"])
pos("pos_huge_odd_rationals",
    "huge odd numerator/denominator (~10^60) exact cancellation: S=1, obj=-1",
    manifest=man("pos_huge_odd_rationals", "exclusion_certificate", SYS_HUGE,
                 {"kind": "infeasibility_farkas",
                  "psd_factors": {"x": {"weights": ["1"], "vectors": [["1"]]}}},
                 rec(SYS_HUGE, [[f"-{_b}/{_a}"]], [1])))

SYS_TINY = S([B("x", 1, [[[-1]]])], [TINY_POS])
pos("pos_margin_tiny_positive_1e80",
    "tiny positive margin 1/(10^80+7) must be accepted exactly (no float flush-to-zero)",
    manifest=man("pos_margin_tiny_positive", "exclusion_certificate", SYS_TINY,
                 {"kind": "infeasibility_farkas", "claimed_margin": TINY_POS},
                 rec(SYS_TINY, [[1]], [-1])))

SYS_NEARZERO = S([B("x", 1, [[[-1]]])], [f"{Q - 1}/{Q}"])
pos("pos_margin_near_one_positive",
    "rhs=1-1/Q gives margin 1-1/Q>0; exact boundary-adjacent acceptance",
    manifest=man("pos_margin_near_one", "exclusion_certificate", SYS_NEARZERO,
                 {"kind": "infeasibility_farkas"}, rec(SYS_NEARZERO, [[1]], [-1])))

# PSD factorizations on SYS_D2 (S = diag(1,2))
pos("pos_factor_weights_2x2",
    "S=diag(1,2) proven by weights [1,2] and standard basis vectors",
    manifest=man("pos_factor_weights_2x2", "exclusion_certificate", SYS_D2,
                 {"kind": "infeasibility_farkas",
                  "psd_factors": {"X": {"weights": ["1", "2"],
                                        "vectors": [["1", "0"], ["0", "1"]]}}}, REC_D2))

pos("pos_factor_ldl_2x2",
    "S=diag(1,2) proven by L=I, D=[1,2] (L D L^T)",
    manifest=man("pos_factor_ldl_2x2", "exclusion_certificate", SYS_D2,
                 {"kind": "infeasibility_farkas",
                  "psd_factors": {"X": {"L": I2, "D": [1, 2]}}}, REC_D2))

pos("pos_factor_weights_zero_term",
    "zero weight term with arbitrary vector contributes nothing but is valid",
    manifest=man("pos_factor_zero_term", "exclusion_certificate", SYS_D2,
                 {"kind": "infeasibility_farkas",
                  "psd_factors": {"X": {"weights": ["1", "0", "2"],
                                        "vectors": [["1", "0"], ["5", "-7"], ["0", "1"]]}}},
                 REC_D2))

SYS_FACT_L = S([B("X", 2, [[[1, 1], [1, 2]]])], [-1])
pos("pos_factor_non_symmetric_L",
    "L need not be symmetric: L=[[1,0],[1,1]], D=[1,1] -> [[1,1],[1,2]]",
    manifest=man("pos_factor_non_symmetric_L", "exclusion_certificate", SYS_FACT_L,
                 {"kind": "infeasibility_farkas",
                  "psd_factors": {"X": {"L": [[1, 0], [1, 1]], "D": [1, 1]}}},
                 rec(SYS_FACT_L, [[1]], [1])))

SYS_2BLOCK = S([B("x", 1, [[[-1]]]), B("q", 1, [[[-1]]])], [1])
pos("pos_factor_two_blocks_complete",
    "psd_factors covering both PSD blocks exactly",
    manifest=man("pos_factor_two_blocks", "exclusion_certificate", SYS_2BLOCK,
                 {"kind": "infeasibility_farkas",
                  "psd_factors": {"x": {"weights": ["1"], "vectors": [["1"]]},
                                  "q": {"weights": ["1"], "vectors": [["1"]]}}},
                 rec(SYS_2BLOCK, [[1]], [-1])))

# Feasibility positives
pos("pos_feasible_toy", "x+s=3 with x=3,s=0", manifest=man(
    "pos_feasible_toy", "feasibility_certificate", SYS_F, CERT_F, REC_F))

pos("pos_feasible_free_var_exact",
    "-x+z=1 with x=0,z=1", manifest=man(
        "pos_feasible_free_var_exact", "feasibility_certificate", SYS_FZ,
        CERT_FZ, REC_FZ))

pos("pos_feasible_free_var_tiny_cancel",
    "exact rational cancellation with tiny terms: x=1/Q, z=1+1/Q satisfies -x+z=1",
    manifest=man("pos_feasible_free_var_cancel", "feasibility_certificate", SYS_FZ,
                 {"kind": "feasibility_primal", "blocks": {"x": [[TINY_POS]]},
                  "free_values": [ONE_PLUS_TINY]}, REC_FZ))

pos("pos_feasible_2x2_rank1",
    "<I,X>=2 with X=[[1,1],[1,1]] PSD rank 1", manifest=man(
        "pos_feasible_2x2_rank1", "feasibility_certificate", SYS_F2, CERT_F2, REC_F2))

pos("pos_feasible_2x2_diag",
    "<I,X>=2 with X=diag(2,0) PSD", manifest=man(
        "pos_feasible_2x2_diag", "feasibility_certificate", SYS_F2,
        {"kind": "feasibility_primal", "blocks": {"X": [[2, 0], [0, 0]]}}, REC_F2))

pos("pos_feasible_3x3_psd_rank2",
    "<I,X>=5 with X=A_PSD3 PSD rank 2 (elimination-bug false reject)",
    manifest=man("pos_feasible_3x3_psd_rank2", "feasibility_certificate",
                 SYS_F3, CERT_F3, REC_F3))

pos("pos_feasible_zero_rhs_zero_X",
    "rhs 0 with X=0 is feasible PSD", manifest=man(
        "pos_feasible_zero_X", "feasibility_certificate",
        S([B("X", 2, [I2])], [0]),
        {"kind": "feasibility_primal", "blocks": {"X": [[0, 0], [0, 0]]}},
        rec(S([B("X", 2, [I2])], [0]), [[1]], [0])))

pos("pos_feasible_integer_and_rational_mix",
    "feasibility blocks/free values as rational strings equivalent to integers",
    manifest=man("pos_feasible_rat_strings", "feasibility_certificate",
                 S([B("x", 1, [[["+1"]]]), B("s", 1, [[["+1"]]])], ["3/1"]),
                 {"kind": "feasibility_primal",
                  "blocks": {"x": [["6/2"]], "s": [[0]]}},
                 rec(S([B("x", 1, [[["+1"]]]), B("s", 1, [[["+1"]]])], ["3/1"]),
                     [["1/1"]], ["0/1"])))


# ===========================================================================
# 2. Rational representation / type confusion / margin boundary
# ===========================================================================
def neg_repr(case_id, description, mutate, target=None, raw=None, tier="core"):
    m = clone(MAN_T)
    m["claim_id"] = case_id
    if raw is None:
        mutate(m)
        rehash(m)
    emit(case_id, "rational_representation", manifest=None if raw is not None else m,
         raw=raw, expect_ok=False, expect_accepted=False,
         description=description, tamper=description, target_check_any=target,
         tier=tier)


def _set_rhs0(v):
    def f(m):
        m["system"]["rhs"] = [v]
        rehash(m)
    return f


def _set_c0(v):
    def f(m):
        m["system"]["psd_blocks"][0]["constraint_coeffs"][0] = [[v]]
        rehash(m)
    return f


def _set_map(v):
    def f(m):
        m["reconstruction"]["map"] = [[v]]
    return f


def _set_redy(v):
    def f(m):
        m["reconstruction"]["reduced_y"] = [v]
    return f


for _nm, _val in [
    ("bool_true", True), ("bool_false", False), ("float_zero", 0.0),
    ("float_one", 1.0), ("float_frac", 1.5), ("null", None),
    ("list", [1]), ("dict", {"num": 1, "den": 1}),
    ("str_decimal", "1.5"), ("str_exponent", "1e3"), ("str_hex", "0x1"),
    ("str_empty", ""), ("str_space_lead", " 1"), ("str_space_trail", "1 "),
    ("str_newline", "1\n"), ("str_negden", "-1/-2"), ("str_zeroden", "1/0"),
    ("str_plusden", "1/+2"), ("str_double_slash", "1//2"),
    ("str_slash_only", "/"), ("str_unicode_digit", "\u0661"),
    ("str_double_sign", "--1"), ("str_trailing_slash", "1/"),
]:
    neg_repr(f"neg_rhs_{_nm}", f"rhs[0] = {_val!r} ({_nm}) must be rejected",
             _set_rhs0(_val), target=["system.structure", "input_error"])

for _nm, _val in [
    ("bool_true", True), ("float_one", 1.0), ("float_frac", 0.5), ("null", None),
    ("bad_str_decimal", "1.5"), ("bad_str_exp", "1e3"),
    ("bad_str_negden", "1/-2"), ("bad_str_zeroden", "1/0"),
]:
    neg_repr(f"neg_coeff_{_nm}", f"constraint matrix entry = {_val!r} ({_nm})",
             _set_c0(_val), target=["system.structure", "system.hashable"])

neg_repr("neg_map_entry_bool", "reconstruction.map[0][0] = true (bool/int confusion)",
         _set_map(True), target=["reconstruction", "input_error"])
neg_repr("neg_map_entry_float", "reconstruction.map[0][0] = 1.0 (float rejected)",
         _set_map(1.0), target=["reconstruction", "input_error"])
neg_repr("neg_map_entry_null", "reconstruction.map[0][0] = null",
         _set_map(None), target=["reconstruction", "input_error"])
neg_repr("neg_map_entry_bad_string", "reconstruction.map[0][0] = '1/0'",
         _set_map("1/0"), target=["reconstruction", "input_error"])
neg_repr("neg_reduced_y_bool", "reconstruction.reduced_y[0] = true",
         _set_redy(True), target=["reconstruction", "input_error"])
neg_repr("neg_reduced_y_float", "reconstruction.reduced_y[0] = -1.0",
         _set_redy(-1.0), target=["reconstruction", "input_error"])
neg_repr("neg_reduced_y_null", "reconstruction.reduced_y[0] = null",
         _set_redy(None), target=["reconstruction", "input_error"])
neg_repr("neg_reduced_y_negden", "reconstruction.reduced_y[0] = '1/-2'",
         _set_redy("1/-2"), target=["reconstruction", "input_error"])


def _cert_tamper(case_id, description, patch, *, expect_ok=False, expect_accepted=False,
                 category="type_confusion", target=None, tier="core"):
    m = clone(MAN_T)
    m["claim_id"] = case_id
    patch(m)
    emit(case_id, category, manifest=m, expect_ok=expect_ok,
         expect_accepted=expect_accepted, description=description,
         tamper=description, target_check_any=target, tier=tier)


_cert_tamper("neg_claimed_margin_bool", "claimed_margin=true (bool)",
             lambda m: m["certificate"].update(claimed_margin=True),
             target=["farkas.claimed_margin", "input_error"])
_cert_tamper("neg_claimed_margin_float", "claimed_margin=1.0 (float)",
             lambda m: m["certificate"].update(claimed_margin=1.0),
             target=["farkas.claimed_margin", "input_error"])
_cert_tamper("neg_claimed_margin_null", "claimed_margin=null",
             lambda m: m["certificate"].update(claimed_margin=None),
             target=["farkas.claimed_margin", "input_error"])
_cert_tamper("neg_claimed_obj_bool", "claimed_dual_objective=true (bool)",
             lambda m: m["certificate"].update(claimed_dual_objective=True),
             target=["farkas.claimed_dual_objective", "input_error"])
_cert_tamper("neg_claimed_obj_float", "claimed_dual_objective=-1.0 (float)",
             lambda m: m["certificate"].update(claimed_dual_objective=-1.0),
             target=["farkas.claimed_dual_objective", "input_error"])
_cert_tamper("neg_claimed_obj_null", "claimed_dual_objective=null",
             lambda m: m["certificate"].update(claimed_dual_objective=None),
             target=["farkas.claimed_dual_objective", "input_error"])
_cert_tamper("neg_explicit_y_bool", "certificate.y=[true]",
             lambda m: m["certificate"].update(y=[True]),
             target=["certificate.y_equals_map_reduced_y", "input_error"])
_cert_tamper("neg_explicit_y_float", "certificate.y=[-1.0]",
             lambda m: m["certificate"].update(y=[-1.0]),
             target=["certificate.y_equals_map_reduced_y", "input_error"])
_cert_tamper("neg_explicit_y_null", "certificate.y=[null]",
             lambda m: m["certificate"].update(y=[None]),
             target=["certificate.y_equals_map_reduced_y", "input_error"])
_cert_tamper("neg_explicit_y_negden", "certificate.y=['-1/-1']",
             lambda m: m["certificate"].update(y=["-1/-1"]),
             target=["certificate.y_equals_map_reduced_y", "input_error"])

# tiny-epsilon identity mismatches on the exact toy certificate (obj=-1, margin=1)
_cert_tamper("neg_claimed_margin_tiny_eps",
             "claimed_margin = 1+1/Q off by tiny positive epsilon, still positive",
             lambda m: m["certificate"].update(claimed_margin=ONE_PLUS_TINY),
             category="farkas_identity_epsilon",
             target=["farkas.claimed_margin"])
_cert_tamper("neg_claimed_margin_tiny_negative_eps",
             "claimed_margin = 1-1/Q off by tiny epsilon",
             lambda m: m["certificate"].update(claimed_margin=NEG_ONE_PLUS_TINY.lstrip("-")),
             category="farkas_identity_epsilon",
             target=["farkas.claimed_margin"])
_cert_tamper("neg_claimed_margin_zero_claimed",
             "claimed_margin = 0 while actual margin is +1",
             lambda m: m["certificate"].update(claimed_margin="0"),
             category="margin_boundary", target=["farkas.claimed_margin"])
_cert_tamper("neg_claimed_margin_negative_claimed",
             "claimed_margin = -1 (wrong sign)",
             lambda m: m["certificate"].update(claimed_margin="-1"),
             category="margin_boundary", target=["farkas.claimed_margin"])
_cert_tamper("neg_claimed_obj_tiny_eps",
             "claimed_dual_objective = -(1+1/Q) off by tiny epsilon",
             lambda m: m["certificate"].update(claimed_dual_objective=NEG_ONE_MINUS_TINY),
             category="farkas_identity_epsilon",
             target=["farkas.claimed_dual_objective"])
_cert_tamper("neg_claimed_obj_wrong_sign",
             "claimed_dual_objective = +1 while actual is -1",
             lambda m: m["certificate"].update(claimed_dual_objective="1"),
             category="farkas_identity_epsilon",
             target=["farkas.claimed_dual_objective"])
_cert_tamper("neg_explicit_y_tiny_eps",
             "certificate.y = -(1+1/Q) differs from map@reduced_y by tiny epsilon",
             lambda m: m["certificate"].update(y=[NEG_ONE_MINUS_TINY]),
             category="farkas_identity_epsilon",
             target=["certificate.y_equals_map_reduced_y"])

# margin exact-zero / tiny-negative boundary fixtures (different systems)
emit("neg_margin_exact_zero", "margin_boundary",
     manifest=man("neg_margin_zero", "exclusion_certificate",
                  S([B("x", 1, [[[-1]]])], [0]), CERT_T, rec(S([B("x", 1, [[[-1]]])], [0]), [[1]], [-1])),
     expect_ok=False, expect_accepted=False,
     description="y.rhs = 0 exactly: Farkas requires strictly negative objective",
     tamper="rhs 1 -> 0", target_check_any=["farkas.dual_objective_negative"])

emit("neg_margin_tiny_negative_obj", "margin_boundary",
     manifest=man("neg_margin_tiny_neg", "exclusion_certificate",
                  S([B("x", 1, [[[1]]])], [TINY_POS]), CERT_T,
                  rec(S([B("x", 1, [[[1]]])], [TINY_POS]), [[1]], [1])),
     expect_ok=False, expect_accepted=False,
     description="objective = +1/Q tiny positive: S=1 PSD but sign strictness fails",
     tamper="rhs=1/Q with y=+1,C=+1", target_check_any=["farkas.dual_objective_negative"])

emit("neg_margin_tiny_negative_via_rhs", "margin_boundary",
     manifest=man("neg_margin_tiny_neg2", "exclusion_certificate",
                  S([B("x", 1, [[[-1]]])], [f"-{TINY_POS}"]), CERT_T,
                  rec(S([B("x", 1, [[[-1]]])], [f"-{TINY_POS}"]), [[1]], [-1])),
     expect_ok=False, expect_accepted=False,
     description="rhs = -1/Q, y=-1 gives objective +1/Q (tiny positive) -> reject",
     tamper="rhs=-1/Q", target_check_any=["farkas.dual_objective_negative"])

# huge integer literal (>4300 digits) and huge rational string
_big = "9" * 5000
_raw_huge_literal = ('{"manifest_kind":"rational_farkas","claim_id":"neg_huge_int_literal",'
                     '"claim_type":"exclusion_certificate","system":{"psd_blocks":[{"name":"x","size":1,'
                     '"constraint_coeffs":[[[-1]]]}],"rhs":[' + _big + '],"free_variables":[]},'
                     '"certificate":{"kind":"infeasibility_farkas"},'
                     '"reconstruction":{"map":[[1]],"reduced_y":[-1],'
                     '"system_sha256":"' + "0" * 64 + '","blocks_sha256":"' + "0" * 64 +
                     '","equations_sha256":"' + "0" * 64 + '"}}')
emit("neg_huge_int_literal_5000", "oversized_input", raw=_raw_huge_literal,
     expect_ok=False, expect_accepted=False,
     description="5000-digit JSON integer literal in rhs: clean invalid-JSON rejection",
     tamper="oversized integer literal", target_check_any=["load", "system.hashable"])

m_huge_str = clone(MAN_T)
m_huge_str["claim_id"] = "neg_huge_rational_string_5000"
m_huge_str["system"]["rhs"] = ["1/" + _big]
rehash(m_huge_str)
emit("neg_huge_rational_string_5000", "oversized_input", manifest=m_huge_str,
     expect_ok=False, expect_accepted=False,
     description="5000-digit denominator string in rhs: >4300-digit int() conversion; must fail closed without traceback",
     tamper="oversized rational string denominator",
     target_check_any=["system.structure", "input_error", "internal_error"])


# ===========================================================================
# 3. Schema violations / type confusion on top level, system, certificate
# ===========================================================================
def neg_schema(case_id, description, mutate, *, raw=None, target=None,
               category="schema_violation", tier="core"):
    m = clone(MAN_T)
    m["claim_id"] = case_id
    if raw is None:
        mutate(m)
        rehash(m)
    emit(case_id, category, manifest=None if raw is not None else m, raw=raw,
         expect_ok=False, expect_accepted=False, description=description,
         tamper=description, target_check_any=target, tier=tier)


def _del(path):
    def f(m):
        cur = m
        for k in path[:-1]:
            cur = cur[k]
        if isinstance(cur, dict):
            cur.pop(path[-1], None)
        elif isinstance(cur, list):
            cur.pop(path[-1])
    return f


def _set(path, value):
    def f(m):
        cur = m
        for k in path[:-1]:
            cur = cur[k]
        cur[path[-1]] = value
    return f


for _nm, _val in [("true", True), ("false", False), ("int", 1),
                  ("null", None), ("list", ["rational_farkas"]),
                  ("upper", "RATIONAL_FARKAS"), ("space", " rational_farkas"),
                  ("hyphen", "rational-farkas"), ("empty", "")]:
    neg_schema(f"neg_manifest_kind_{_nm}", f"manifest_kind={_val!r} must be rejected",
               _set(["manifest_kind"], _val), target=["manifest.kind"])

neg_schema("neg_missing_manifest_kind", "manifest_kind key absent",
           _del(["manifest_kind"]), target=["manifest.kind"])
neg_schema("neg_missing_claim_id", "claim_id key absent", _del(["claim_id"]),
           target=["claim_id"])
for _nm, _val in [("empty", ""), ("whitespace", "   "), ("int", 1),
                  ("bool", True), ("null", None), ("list", ["c"])]:
    neg_schema(f"neg_claim_id_{_nm}", f"claim_id={_val!r} must be rejected",
               _set(["claim_id"], _val), target=["claim_id"])
neg_schema("neg_missing_claim_type", "claim_type key absent", _del(["claim_type"]),
           target=["claim_type"])
for _nm, _val in [("theorem", "theorem"), ("upper", "upper"), ("bool", True),
                  ("null", None), ("int", 1), ("empty", ""),
                  ("uppercase", "EXCLUSION_CERTIFICATE")]:
    neg_schema(f"neg_claim_type_{_nm}", f"claim_type={_val!r} must be rejected",
               _set(["claim_type"], _val), target=["claim_type"])

neg_schema("neg_missing_system", "system key absent", _del(["system"]),
           target=["system.present"])
for _nm, _val in [("null", None), ("list", [1]), ("string", "inline"),
                  ("int", 1), ("bool", True)]:
    neg_schema(f"neg_system_{_nm}", f"system={_val!r} is not an inline object or reference",
               _set(["system"], _val), target=["system.present"])
neg_schema("neg_missing_certificate", "certificate key absent", _del(["certificate"]),
           target=["certificate.present"])
for _nm, _val in [("null", None), ("list", []), ("string", "x"), ("int", 1)]:
    neg_schema(f"neg_certificate_{_nm}", f"certificate={_val!r} must be an object",
               _set(["certificate"], _val), target=["certificate.present"])
neg_schema("neg_missing_reconstruction", "reconstruction key absent",
           _del(["reconstruction"]), target=["reconstruction.present"])
for _nm, _val in [("null", None), ("list", []), ("string", "x"), ("int", 1)]:
    neg_schema(f"neg_reconstruction_{_nm}", f"reconstruction={_val!r} must be an object",
               _set(["reconstruction"], _val), target=["reconstruction.present"])

neg_schema("neg_cert_kind_missing", "certificate.kind absent",
           _del(["certificate", "kind"]), target=["certificate.kind"])
for _nm, _val in [("unknown", "farkas_magic"), ("bool", True), ("null", None),
                  ("int", 1), ("empty", "")]:
    neg_schema(f"neg_cert_kind_{_nm}", f"certificate.kind={_val!r} unsupported",
               _set(["certificate", "kind"], _val), target=["certificate.kind"])

# claim_type <-> certificate kind mismatches
neg_schema("neg_claim_type_exclusion_with_primal",
           "claim_type=exclusion_certificate but certificate.kind=feasibility_primal",
           lambda m: m.update(claim_type="exclusion_certificate",
                              certificate={"kind": "feasibility_primal",
                                           "blocks": {"x": [[1]], "s": [[2]]}}),
           target=["claim_type_matches_certificate"])
neg_schema("neg_claim_type_feasible_with_farkas",
           "claim_type=feasibility_certificate but certificate.kind=infeasibility_farkas",
           lambda m: m.update(claim_type="feasibility_certificate", certificate=CERT_T),
           target=["claim_type_matches_certificate"])
neg_schema("neg_diagnostic_invalid_algebra",
           "diagnostic claim with invalid algebra (rhs=0 -> objective 0) must have ok=false",
           lambda m: m["system"].update(rhs=[0]),
           target=["farkas.dual_objective_negative"])

# system subtree schema
neg_schema("neg_sys_missing_psd_blocks", "system.psd_blocks absent",
           _del(["system", "psd_blocks"]), target=["system.hashable", "input_error"])
neg_schema("neg_sys_missing_rhs", "system.rhs absent",
           _del(["system", "rhs"]), target=["system.hashable", "input_error"])
neg_schema("neg_sys_missing_free_variables", "system.free_variables absent",
           _del(["system", "free_variables"]), target=["system.structure", "input_error"])
neg_schema("neg_sys_rhs_empty", "system.rhs=[] (non-empty list required)",
           _set(["system", "rhs"], []), target=["system.structure", "input_error"])
neg_schema("neg_sys_rhs_not_list", "system.rhs=1 not a list",
           _set(["system", "rhs"], 1), target=["system.structure", "system.hashable"])
neg_schema("neg_sys_psd_blocks_empty", "system.psd_blocks=[] (non-empty required)",
           _set(["system", "psd_blocks"], []), target=["system.structure", "input_error"])
neg_schema("neg_sys_psd_blocks_not_list", "system.psd_blocks={} not a list",
           _set(["system", "psd_blocks"], {}), target=["system.structure", "system.hashable"])
neg_schema("neg_sys_block_not_object", "psd_blocks[0] is a string",
           lambda m: m["system"]["psd_blocks"].__setitem__(0, "x"),
           target=["system.structure", "input_error"])

for _nm, _mut in [
    ("missing_name", lambda m: m["system"]["psd_blocks"][0].pop("name", None)),
    ("empty_name", lambda m: m["system"]["psd_blocks"][0].update(name="")),
    ("number_name", lambda m: m["system"]["psd_blocks"][0].update(name=7)),
    ("bool_name", lambda m: m["system"]["psd_blocks"][0].update(name=True)),
    ("null_name", lambda m: m["system"]["psd_blocks"][0].update(name=None)),
    ("dup_name", lambda m: m["system"]["psd_blocks"].append(clone(m["system"]["psd_blocks"][0]))),
    ("size_zero", lambda m: m["system"]["psd_blocks"][0].update(size=0)),
    ("size_negative", lambda m: m["system"]["psd_blocks"][0].update(size=-1)),
    ("size_bool", lambda m: m["system"]["psd_blocks"][0].update(size=True)),
    ("size_string", lambda m: m["system"]["psd_blocks"][0].update(size="1")),
    ("size_float", lambda m: m["system"]["psd_blocks"][0].update(size=1.0)),
    ("size_null", lambda m: m["system"]["psd_blocks"][0].update(size=None)),
    ("size_two_for_1x1_coeffs", lambda m: m["system"]["psd_blocks"][0].update(size=2)),
    ("missing_coeffs", lambda m: m["system"]["psd_blocks"][0].pop("constraint_coeffs", None)),
    ("coeffs_wrong_count", lambda m: m["system"]["psd_blocks"][0].update(
        constraint_coeffs=[[[-1]], [[-1]]])),
    ("coeffs_not_list", lambda m: m["system"]["psd_blocks"][0].update(constraint_coeffs={})),
]:
    neg_schema(f"neg_sys_block_{_nm}", f"system.psd_blocks[0]: {_nm}", _mut,
               target=["system.structure", "system.hashable", "input_error"])

# more matrix shape/asymmetry cases
neg_schema("neg_sys_coeff_matrix_ragged",
           "block size 2, C0=[[-1,0],[0]] ragged row",
           lambda m: (m["system"]["psd_blocks"][0].update(
               size=2, constraint_coeffs=[[[-1, 0], [0]]]), rehash(m)),
           target=["system.structure", "system.hashable"])
neg_schema("neg_sys_coeff_matrix_wrong_rows",
           "block size 2, C0 has one row of length 2",
           lambda m: (m["system"]["psd_blocks"][0].update(
               size=2, constraint_coeffs=[[[-1, 0]]]), rehash(m)),
           target=["system.structure", "system.hashable"])
neg_schema("neg_sys_coeff_matrix_non_symmetric",
           "block size 2, C0=[[-1,1],[0,-1]] non-symmetric",
           lambda m: (m["system"]["psd_blocks"][0].update(
               size=2, constraint_coeffs=[[[-1, 1], [0, -1]]]), rehash(m)),
           target=["system.structure", "input_error"])
neg_schema("neg_sys_coeff_matrix_non_symmetric_tiny",
           "block size 2, C0=[[-1,1/Q],[0,-1]] asymmetric by exactly 1/Q",
           lambda m: (m["system"]["psd_blocks"][0].update(
               size=2, constraint_coeffs=[[[-1, TINY_POS], [0, -1]]]), rehash(m)),
           target=["system.structure", "input_error"])
neg_schema("neg_sys_coeff_entry_list",
           "constraint matrix entry is a list instead of rational",
           lambda m: (m["system"]["psd_blocks"][0].update(
               size=1, constraint_coeffs=[[[[-1]]]]), rehash(m)),
           target=["system.structure", "system.hashable"])

# free_variables schema
neg_schema("neg_sys_free_variables_not_list", "free_variables={} not a list",
           _set(["system", "free_variables"], {}), target=["system.structure", "system.hashable"])
neg_schema("neg_sys_free_var_not_object", "free_variables[0]=1 not an object",
           _set(["system", "free_variables"], [1]), target=["system.structure"])
neg_schema("neg_sys_free_var_missing_name", "free_variables[0] has no name",
           _set(["system", "free_variables"], [{"coeffs": [0]}]), target=["system.structure"])
neg_schema("neg_sys_free_var_empty_name", "free_variables[0].name=''",
           _set(["system", "free_variables"], [FV("", [0])]), target=["system.structure"])
neg_schema("neg_sys_free_var_name_int", "free_variables[0].name=1",
           _set(["system", "free_variables"], [FV(1, [0])]), target=["system.structure"])
neg_schema("neg_sys_free_var_duplicate_names",
           "two free variables with the same name z",
           _set(["system", "free_variables"], [FV("z", [0]), FV("z", [0])]),
           target=["system.structure"])
neg_schema("neg_sys_free_var_coeffs_missing",
           "free variable z without coeffs",
           _set(["system", "free_variables"], [{"name": "z"}]),
           target=["system.structure", "input_error"])
neg_schema("neg_sys_free_var_coeffs_wrong_len",
           "free variable z coeffs length 2 for 1 equation",
           _set(["system", "free_variables"], [FV("z", [0, 0])]),
           target=["system.structure", "input_error"])
neg_schema("neg_sys_free_var_coeffs_bool",
           "free variable coeff true (bool)",
           _set(["system", "free_variables"], [FV("z", [True])]),
           target=["system.structure", "input_error"])
neg_schema("neg_sys_free_var_coeffs_bad_string",
           "free variable coeff '1/0'",
           _set(["system", "free_variables"], [FV("z", ["1/0"])]),
           target=["system.structure", "input_error"])

# raw top-level non-objects and malformed JSON
for _nm, _txt in [
    ("array", "[1,2,3]"), ("null", "null"), ("string", '"hello"'),
    ("number", "42"), ("bool", "true"), ("empty_object", "{}"),
    ("empty_file", ""), ("whitespace_only", "   \n\t "),
    ("malformed_brace", "{not json"), ("trailing_comma", '{"a":1,}'),
    ("comment", '{"a":1 /* comment */}'), ("single_quotes", "{'a':1}"),
    ("trailing_garbage", '{"manifest_kind":"rational_farkas"} garbage'),
    ("two_docs", '{"a":1}{"b":2}'),
    ("bom", "\ufeff" + json.dumps(MAN_T, sort_keys=True)),
    ("nul_byte", '{"manifest_kind":"rational_farkas"}\x00'),
]:
    emit(f"neg_raw_{_nm}", "malformed_json", raw=_txt,
         expect_ok=False, expect_accepted=False,
         description=f"raw manifest text: {_nm} -> clean fail-closed rejection",
         tamper=f"malformed JSON ({_nm})", target_check_any=["load"])

emit("neg_raw_invalid_utf8", "malformed_json",
     raw_bytes=b'{"manifest_kind":"rational_farkas","claim_id":"\xff\xfe"}',
     expect_ok=False, expect_accepted=False,
     description="invalid UTF-8 bytes in manifest -> clean rejection",
     tamper="invalid UTF-8", target_check_any=["load"])

# duplicated JSON keys (raw text, everywhere strict object_pairs_hook must reject)
_BASE_TXT = json.dumps(MAN_T, sort_keys=True)
_dup_cases = {
    "dup_manifest_kind": _BASE_TXT[:-1] + ',"manifest_kind":"rational_farkas"}',
    "dup_claim_id_same": _BASE_TXT[:-1] + ',"claim_id":"pos_toy_int"}',
    "dup_claim_id_diff": _BASE_TXT[:-1] + ',"claim_id":"other"}',
    "dup_claim_type": _BASE_TXT[:-1] + ',"claim_type":"exclusion_certificate"}',
    "dup_rhs": None,  # built below (real nested duplicate inside system)
    "dup_block_size": None,  # built below
    "dup_cert_kind": None,
    "dup_recon_hash": None,
}
_dup_cases["dup_rhs"] = (
    '{"manifest_kind":"rational_farkas","claim_id":"dup_rhs",'
    '"claim_type":"exclusion_certificate","system":{"psd_blocks":[{"name":"x",'
    '"size":1,"constraint_coeffs":[[[-1]]]}],"rhs":[1],"rhs":[2],"free_variables":[]},'
    '"certificate":{"kind":"infeasibility_farkas"},"reconstruction":{"map":[[1]],'
    '"reduced_y":[-1],"system_sha256":"' + "0" * 64 + '","blocks_sha256":"' + "0" * 64 +
    '","equations_sha256":"' + "0" * 64 + '"}}')
# nested duplicates constructed from minimal raw templates
_dup_cases["dup_block_size"] = (
    '{"manifest_kind":"rational_farkas","claim_id":"dup_block_size",'
    '"claim_type":"exclusion_certificate","system":{"psd_blocks":[{"name":"x",'
    '"size":1,"size":1,"constraint_coeffs":[[[-1]]]}],"rhs":[1],"free_variables":[]},'
    '"certificate":{"kind":"infeasibility_farkas"},"reconstruction":{"map":[[1]],'
    '"reduced_y":[-1],"system_sha256":"' + "0" * 64 + '","blocks_sha256":"' + "0" * 64 +
    '","equations_sha256":"' + "0" * 64 + '"}}')
_dup_cases["dup_cert_kind"] = json.dumps(MAN_T, sort_keys=True)[:-1] + \
    ',"certificate":{"kind":"infeasibility_farkas"}}'
# duplicate reconstruction key at top level (second reconstruction is malformed)
_dup_cases["dup_recon_hash"] = None
for _nm, _txt in _dup_cases.items():
    if _txt is None:
        continue
    emit(f"neg_dup_{_nm}", "duplicate_json_keys", raw=_txt,
         expect_ok=False, expect_accepted=False,
         description=f"duplicate JSON key {_nm}: strict parser must reject entire manifest",
         tamper=f"duplicate key ({_nm})", target_check_any=["load"])

# raw duplicate anchor: first value valid, second value invalid
_dup_override = '{"manifest_kind":"rational_farkas","claim_id":"dup_second_bad",' \
    '"claim_type":"exclusion_certificate","claim_type":"theorem","system":' + \
    json.dumps(SYS_T, sort_keys=True) + ',"certificate":{"kind":"infeasibility_farkas"},' \
    '"reconstruction":' + json.dumps(REC_T, sort_keys=True) + '}'
emit("neg_dup_claim_type_first_valid_second_bad", "duplicate_json_keys",
     raw=_dup_override, expect_ok=False, expect_accepted=False,
     description="duplicate claim_type where second value is invalid must still be rejected",
     tamper="duplicate key with invalid second value", target_check_any=["load"])

# NaN / Infinity / overflow floats in raw text
_nan_tpl = ('{"manifest_kind":"rational_farkas","claim_id":"%s",'
            '"claim_type":"exclusion_certificate","system":'
            '{"psd_blocks":[{"name":"x","size":1,"constraint_coeffs":[[[-1]]]}],'
            '"rhs":[%s],"free_variables":[]},'
            '"certificate":{"kind":"infeasibility_farkas"},"reconstruction":{}}')
for _nm, _tok in [("NaN", "NaN"), ("Infinity", "Infinity"),
                  ("negative_Infinity", "-Infinity"), ("float_overflow_1e999", "1e999"),
                  ("float_underflow_1e_999", "1e-999"), ("float_0.0", "0.0"),
                  ("float_1.0", "1.0")]:
    _txt = _nan_tpl % (f"neg_nonfinite_{_nm}", _tok)
    emit(f"neg_nonfinite_{_nm}", "non_finite_json", raw=_txt,
         expect_ok=False, expect_accepted=False,
         description=f"non-finite/float token {_tok} in rhs must be rejected cleanly",
         tamper=f"rhs numeric token {_tok}", target_check_any=["load", "system.hashable", "system.structure"])

_txt_nan_extra = json.dumps(MAN_T, sort_keys=True)[:-1] + ',"padding":NaN}'
emit("neg_nonfinite_nan_unknown_field", "non_finite_json", raw=_txt_nan_extra,
     expect_ok=False, expect_accepted=False,
     description="NaN in an otherwise ignored unknown field is still rejected by strict JSON",
     tamper="NaN in unknown top-level field", target_check_any=["load"])

# float/bool/null in certificate factor & feasibility positions
_cert_tamper("neg_factor_weight_bool",
             "psd_factors.x.weights=[true] (bool/weight confusion)",
             lambda m: m["certificate"].update(
                 psd_factors={"x": {"weights": [True], "vectors": [["1"]]}}),
             target=["psd.factor", "input_error"])
_cert_tamper("neg_factor_weight_float",
             "psd_factors.x.weights=[1.0] (float rejected)",
             lambda m: m["certificate"].update(
                 psd_factors={"x": {"weights": [1.0], "vectors": [["1"]]}}),
             target=["psd.factor", "input_error"])
_cert_tamper("neg_factor_D_null",
             "psd_factors.x.D=[null] (null rejected)",
             lambda m: m["certificate"].update(
                 psd_factors={"x": {"L": [[1]], "D": [None]}}),
             target=["psd.factor", "input_error"])
_cert_tamper("neg_factor_weights_not_list",
             "psd_factors.x.weights is the string '1'",
             lambda m: m["certificate"].update(
                 psd_factors={"x": {"weights": "1", "vectors": [["1"]]}}),
             target=["psd.factor", "input_error"])

# ===========================================================================
# 4. PSD / factorization / free-variable / feasibility tampering
# ===========================================================================
def neg_infeas(case_id, description, system, map_rows, red_y, *,
               cert_extra=None, category="psd_indefinite", tier="core",
               target=None):
    cert = {"kind": "infeasibility_farkas"}
    if cert_extra:
        cert.update(cert_extra)
    emit(case_id, category,
         manifest=man(case_id, "exclusion_certificate", system, cert,
                      rec(system, map_rows, red_y)),
         expect_ok=False, expect_accepted=False, description=description,
         tamper=description, target_check_any=target, tier=tier)


# --- indefinite / non-PSD slacks -------------------------------------------
neg_infeas("neg_psd_1x1_negative",
           "S = -1 (1x1 negative) with y.rhs=-1<0: PSD check must reject",
           S([B("x", 1, [[[1]]])], [1]), [[1]], [-1],
           target=["psd.block:x"])
neg_infeas("neg_psd_2x2_indef_det_negative",
           "S=[[1,2],[2,1]] has det=-3<0: PSD check must reject",
           S([B("X", 2, [[[1, 2], [2, 1]]])], [-1]), [[1]], [1],
           target=["psd.block:X"])
neg_infeas("neg_psd_2x2_zero_diag_nonzero_offdiag",
           "S=[[0,1],[1,0]] has zero diagonal and nonzero off-diagonal",
           S([B("X", 2, [[[0, 1], [1, 0]]])], [-1]), [[1]], [1],
           target=["psd.block:X"])
neg_infeas("neg_psd_3x3_negative_diag",
           "S=diag(1,-1,1) has a negative diagonal pivot",
           S([B("X", 3, [[[1, 0, 0], [0, -1, 0], [0, 0, 1]]])], [-1]), [[1]], [1],
           target=["psd.block:X"])
neg_infeas("neg_psd_3x3_indefinite_false_accept_probe",
           "REGRESSION: indefinite A_IND3 (det=-1) must be rejected; v1.0.0 falsely accepted",
           SYS_I3, [[1]], [1], target=["psd.block:X"])
neg_infeas("neg_psd_3x3_all_negative_ones",
           "y=-1 on C=all-ones gives S=all-minus-ones (negative diagonal) -> reject",
           S([B("X", 3, [[[1, 1, 1], [1, 1, 1], [1, 1, 1]]])], [1]), [[1]], [-1],
           category="psd_indefinite", target=["psd.block:X"])

# For the record: a 3x3 PSD matrix that is NOT diagonally dominant / rank 1
A_PSD3B = [[2, 1, 1], [1, 1, 1], [1, 1, 1]]
emit("pos_psd3_second_regression",
     "positive_control",
     manifest=man("pos_psd3_second_regression", "exclusion_certificate",
                  S([B("X", 3, [[[-x for x in row] for row in A_PSD3B]])], [1]),
                  {"kind": "infeasibility_farkas"},
                  rec(S([B("X", 3, [[[-x for x in row] for row in A_PSD3B]])], [1]),
                      [[1]], [-1])),
     expect_ok=True, expect_accepted=True,
     description="PSD 3x3 S=[[2,1,1],[1,1,1],[1,1,1]] = e1e1^T + ones ones^T accepted",
     tamper="none (positive control)")

# --- factorization tampering ------------------------------------------------
emit("neg_factor_weights_tiny_mismatch", "factorization_mismatch",
     manifest=man("neg_factor_weights_tiny_mismatch", "exclusion_certificate", SYS_D2,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"X": {"weights": ["1", TWO_PLUS_TINY],
                                         "vectors": [["1", "0"], ["0", "1"]]}}},
                  REC_D2),
     expect_ok=False, expect_accepted=False,
     description="weights sum gives diag(1, 2+1/Q): mismatch by exact tiny 1/Q",
     tamper="weight 2 -> 2+1/Q", target_check_any=["psd.factor:X"])
emit("neg_factor_ldl_tiny_mismatch", "factorization_mismatch",
     manifest=man("neg_factor_ldl_tiny_mismatch", "exclusion_certificate", SYS_D2,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"X": {"L": I2, "D": [1, TWO_PLUS_TINY]}}}, REC_D2),
     expect_ok=False, expect_accepted=False,
     description="L D L^T with D=[1,2+1/Q]: mismatch by exact tiny 1/Q",
     tamper="D[1] 2 -> 2+1/Q", target_check_any=["psd.factor:X"])
emit("neg_factor_L_tiny_mismatch", "factorization_mismatch",
     manifest=man("neg_factor_L_tiny_mismatch", "exclusion_certificate", SYS_D2,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"X": {"L": [[1, 0], [0, ONE_PLUS_TINY]], "D": [1, 2]}}},
                  REC_D2),
     expect_ok=False, expect_accepted=False,
     description="L entry 1 -> 1+1/Q gives diagonal 2(1+1/Q)^2 != 2",
     tamper="L[1][1] 1 -> 1+1/Q", target_check_any=["psd.factor:X"])
emit("neg_factor_sum_mismatch_basic", "factorization_mismatch",
     manifest=man("neg_factor_sum_mismatch_basic", "exclusion_certificate", SYS_D2,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"X": {"weights": ["1", "1"],
                                         "vectors": [["1", "0"], ["0", "1"]]}}}, REC_D2),
     expect_ok=False, expect_accepted=False,
     description="weights [1,1] give I != diag(1,2)",
     tamper="weights [1,2] -> [1,1]", target_check_any=["psd.factor:X"])
emit("neg_factor_negative_weight", "factorization_mismatch",
     manifest=man("neg_factor_negative_weight", "exclusion_certificate", SYS_T,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"x": {"weights": ["-1"], "vectors": [["1"]]}}}, REC_T),
     expect_ok=False, expect_accepted=False,
     description="negative weight -1 must be rejected",
     tamper="weight '1' -> '-1'", target_check_any=["psd.factor:x"])
emit("neg_factor_negative_D", "factorization_mismatch",
     manifest=man("neg_factor_negative_D", "exclusion_certificate", SYS_T,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"x": {"L": [[1]], "D": ["-1"]}}}, REC_T),
     expect_ok=False, expect_accepted=False,
     description="negative diagonal D entry -1 must be rejected",
     tamper="D ['1'] -> ['-1']", target_check_any=["psd.factor:x"])
emit("neg_factor_weights_length_mismatch", "factorization_mismatch",
     manifest=man("neg_factor_weights_length_mismatch", "exclusion_certificate", SYS_D2,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"X": {"weights": ["1"],
                                         "vectors": [["1", "0"], ["0", "1"]]}}}, REC_D2),
     expect_ok=False, expect_accepted=False,
     description="weights length 1 vs vectors length 2",
     tamper="drop second weight", target_check_any=["psd.factor:X"])
emit("neg_factor_vector_wrong_length", "factorization_mismatch",
     manifest=man("neg_factor_vector_wrong_length", "exclusion_certificate", SYS_D2,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"X": {"weights": ["1", "2"],
                                         "vectors": [["1", "0"], ["0", "1", "0"]]}}}, REC_D2),
     expect_ok=False, expect_accepted=False,
     description="vector j=1 has length 3 instead of block size 2",
     tamper="append 0 to second vector", target_check_any=["psd.factor:X"])
emit("neg_factor_shape_unrecognized", "factorization_mismatch",
     manifest=man("neg_factor_shape_unrecognized", "exclusion_certificate", SYS_T,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"x": {"weights": ["1"]}}}, REC_T),
     expect_ok=False, expect_accepted=False,
     description="factor object has weights without vectors and no L/D",
     tamper="weights only", target_check_any=["psd.factor:x"])
emit("neg_factor_incomplete_blocks", "factorization_mismatch",
     manifest=man("neg_factor_incomplete_blocks", "exclusion_certificate", SYS_2BLOCK,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"x": {"weights": ["1"], "vectors": [["1"]]}}},
                  rec(SYS_2BLOCK, [[1]], [-1])),
     expect_ok=False, expect_accepted=False,
     description="psd_factors supplied but only covers block x, block q missing",
     tamper="drop factor for q", target_check_any=["psd_factors.complete"])
emit("neg_factor_extra_block", "factorization_mismatch",
     manifest=man("neg_factor_extra_block", "exclusion_certificate", SYS_T,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": {"x": {"weights": ["1"], "vectors": [["1"]]},
                                   "ghost": {"weights": ["1"], "vectors": [["1"]]}}}, REC_T),
     expect_ok=False, expect_accepted=False,
     description="psd_factors contains unknown block name ghost",
     tamper="add ghost factor", target_check_any=["psd_factors.keys"])
emit("neg_factor_psd_factors_list", "factorization_mismatch",
     manifest=man("neg_factor_psd_factors_list", "exclusion_certificate", SYS_T,
                  {"kind": "infeasibility_farkas",
                   "psd_factors": [{"weights": ["1"], "vectors": [["1"]]}]}, REC_T),
     expect_ok=False, expect_accepted=False,
     description="psd_factors is a list, not an object keyed by block name",
     tamper="psd_factors list", target_check_any=["psd_factors.object"])
emit("neg_factor_psd_factors_string", "factorization_mismatch",
     manifest=man("neg_factor_psd_factors_string", "exclusion_certificate", SYS_T,
                  {"kind": "infeasibility_farkas", "psd_factors": "none"}, REC_T),
     expect_ok=False, expect_accepted=False,
     description="psd_factors is a string",
     tamper="psd_factors string", target_check_any=["psd_factors.object"])
emit("neg_factor_psd_factors_empty_object", "factorization_mismatch",
     manifest=man("neg_factor_psd_factors_empty_object", "exclusion_certificate", SYS_T,
                  {"kind": "infeasibility_farkas", "psd_factors": {}}, REC_T),
     expect_ok=False, expect_accepted=False,
     description="psd_factors is empty: completeness check must fail",
     tamper="psd_factors {}", target_check_any=["psd_factors.complete"])
emit("neg_factor_entry_null", "factorization_mismatch",
     manifest=man("neg_factor_entry_null", "exclusion_certificate", SYS_T,
                  {"kind": "infeasibility_farkas", "psd_factors": {"x": None}}, REC_T),
     expect_ok=False, expect_accepted=False,
     description="psd_factors.x is null",
     tamper="psd_factors.x null", target_check_any=["psd.factor:x"])
# Advisory type-confusion probes for optional-null semantics (observed behavior may be lenient)
emit("adv_factor_psd_factors_null", "factorization_mismatch",
     manifest=man("adv_factor_psd_factors_null", "exclusion_certificate", SYS_T,
                  {"kind": "infeasibility_farkas", "psd_factors": None}, REC_T),
     expect_ok=False, expect_accepted=False,
     description="ADVISORY: optional psd_factors present as null should be rejected, not treated as absent",
     tamper="psd_factors: null", tier="advisory",
     target_check_any=["psd_factors.object"])

# --- free-variable stationarity --------------------------------------------
SYS_FV1 = S([B("x", 1, [[[-1]]])], [1], [FV("z", [1])])
neg_infeas("neg_freevar_stationarity_unit",
           "free variable z coeff 1 with y=-1: sum y_k F_k = -1 != 0",
           SYS_FV1, [[1]], [-1], target=["farkas.free_variable_zero:z"])
SYS_FVT = S([B("x", 1, [[[-1]]])], [1], [FV("z", [TINY_POS])])
neg_infeas("neg_freevar_stationarity_tiny",
           "free variable z coeff 1/Q with y=-1: stationarity residual -1/Q exactly nonzero",
           SYS_FVT, [[1]], [-1], target=["farkas.free_variable_zero:z"])
SYS_FV2 = S([B("x", 1, [[[-1]]])], [1], [FV("z1", [0]), FV("z2", [TINY_POS])])
neg_infeas("neg_freevar_second_variable_violated",
           "two free variables where z1 is stationary but z2 has residual -1/Q",
           SYS_FV2, [[1]], [-1], target=["farkas.free_variable_zero:z2"])

# --- feasibility certificate tampering --------------------------------------
def neg_feas(case_id, description, system, cert, *, map_rows=None, red_y=None,
             tier="core", target=None, category="feasibility_tamper"):
    emit(case_id, category,
         manifest=man(case_id, "feasibility_certificate", system, cert,
                      rec(system, map_rows or [[1]], red_y or [0])),
         expect_ok=False, expect_accepted=False, description=description,
         tamper=description, target_check_any=target, tier=tier)


def fc(**over):
    c = {"kind": "feasibility_primal", "blocks": {"x": [[3]], "s": [[0]]}}
    c.update(over)
    return c


neg_feas("neg_feasible_wrong_value",
         "x=4,s=0: equation x+s=3 is violated",
         SYS_F, fc(blocks={"x": [[4]], "s": [[0]]}), target=["primal.equation:0"])
neg_feas("neg_feasible_wrong_value_small",
         "x=2,s=2: lhs=4 != 3",
         SYS_F, fc(blocks={"x": [[2]], "s": [[2]]}), target=["primal.equation:0"])
neg_feas("neg_feasible_equation_tiny_eps",
         "x=3,s=1/Q: equation off by tiny positive 1/Q (s>0 PSD)",
         SYS_F, fc(blocks={"x": [[3]], "s": [[TINY_POS]]}), target=["primal.equation:0"])
neg_feas("neg_feasible_nonpsd_1x1",
         "x=-1,s=4 satisfies x+s=3 but x<0 is not PSD",
         SYS_F, fc(blocks={"x": [[-1]], "s": [[4]]}), target=["primal.psd:x"])
neg_feas("neg_feasible_nonpsd_2x2_indef",
         "X=[[1,2],[2,1]] has trace 2 (<I,X>=2) but is indefinite",
         SYS_F2, {"kind": "feasibility_primal", "blocks": {"X": [[1, 2], [2, 1]]}},
         target=["primal.psd:X"])
neg_feas("neg_feasible_nonpsd_2x2_zero_diag",
         "X=[[0,1],[1,0]] has trace 0 = rhs but is indefinite",
         S([B("X", 2, [I2])], [0]),
         {"kind": "feasibility_primal", "blocks": {"X": [[0, 1], [1, 0]]}},
         target=["primal.psd:X"])
neg_feas("neg_feasible_3x3_indefinite_false_accept_probe",
         "REGRESSION: X=A_IND3 trace 4 satisfies <I,X>=4 but is indefinite; v1.0.0 falsely accepted",
         S([B("X", 3, [I3])], [4]),
         {"kind": "feasibility_primal", "blocks": {"X": A_IND3}},
         target=["primal.psd:X"])
neg_feas("neg_feasible_block_non_symmetric",
         "X=[[1,1],[0,1]] is non-symmetric",
         SYS_F2, {"kind": "feasibility_primal", "blocks": {"X": [[1, 1], [0, 1]]}},
         target=["primal.psd:X"])
neg_feas("neg_feasible_block_non_symmetric_tiny",
         "X=[[1,1/Q],[0,1]] asymmetric by tiny 1/Q",
         SYS_F2, {"kind": "feasibility_primal",
                  "blocks": {"X": [[1, TINY_POS], [0, 1]]}},
         target=["primal.psd:X"])
neg_feas("neg_feasible_block_bool_entry",
         "X=[[true,0],[0,1]] bool entry in feasibility block",
         SYS_F2, {"kind": "feasibility_primal", "blocks": {"X": [[True, 0], [0, 1]]}},
         target=["primal.psd:X"])
neg_feas("neg_feasible_block_float_entry",
         "X=[[1.0,0],[0,1]] float entry in feasibility block",
         SYS_F2, {"kind": "feasibility_primal", "blocks": {"X": [[1.0, 0], [0, 1]]}},
         target=["primal.psd:X"])
neg_feas("neg_feasible_block_null_entry",
         "X=[[null,0],[0,1]] null entry in feasibility block",
         SYS_F2, {"kind": "feasibility_primal", "blocks": {"X": [[None, 0], [0, 1]]}},
         target=["primal.psd:X"])
neg_feas("neg_feasible_block_wrong_shape",
         "1x1 matrix supplied for size-2 block",
         SYS_F2, {"kind": "feasibility_primal", "blocks": {"X": [[1]]}},
         target=["primal.psd:X"])
neg_feas("neg_feasible_blocks_missing",
         "feasibility certificate has no blocks field",
         SYS_F, {"kind": "feasibility_primal"}, target=["primal.blocks"])
neg_feas("neg_feasible_blocks_not_dict",
         "certificate.blocks is a list",
         SYS_F, {"kind": "feasibility_primal", "blocks": [[[3]], [[0]]]},
         target=["primal.blocks"])
neg_feas("neg_feasible_block_key_missing_s",
         "certificate.blocks has only x, missing s",
         SYS_F, {"kind": "feasibility_primal", "blocks": {"x": [[3]]}},
         target=["primal.block_keys"])
neg_feas("neg_feasible_block_key_extra",
         "certificate.blocks has extra key 'extra'",
         SYS_F, {"kind": "feasibility_primal",
                 "blocks": {"x": [[3]], "s": [[0]], "extra": [[0]]}},
         target=["primal.block_keys"])
neg_feas("neg_feasible_free_values_string",
         "free_values is the string '1'",
         SYS_FZ, {"kind": "feasibility_primal", "blocks": {"x": [[0]]},
                  "free_values": "1"}, target=["primal.free_values"])
neg_feas("neg_feasible_free_values_null",
         "free_values is null",
         SYS_FZ, {"kind": "feasibility_primal", "blocks": {"x": [[0]]},
                  "free_values": None}, target=["primal.free_values"])
neg_feas("neg_feasible_free_values_missing",
         "free_values omitted while one free variable z exists (default [] length mismatch)",
         SYS_FZ, {"kind": "feasibility_primal", "blocks": {"x": [[0]]}},
         target=["primal.free_values"])
neg_feas("neg_feasible_free_values_extra",
         "free_values=[0] supplied for a system with zero free variables",
         SYS_F, fc(free_values=[0]), target=["primal.free_values"])
neg_feas("neg_feasible_free_values_bool",
         "free_values=[true] (bool confusion: -0+true=1 would satisfy the equation)",
         SYS_FZ, {"kind": "feasibility_primal", "blocks": {"x": [[0]]},
                  "free_values": [True]}, target=["primal.free_values"])
neg_feas("neg_feasible_free_values_float",
         "free_values=[1.0] (float rejected)",
         SYS_FZ, {"kind": "feasibility_primal", "blocks": {"x": [[0]]},
                  "free_values": [1.0]}, target=["primal.free_values"])
neg_feas("neg_feasible_free_values_null_entry",
         "free_values=[null]",
         SYS_FZ, {"kind": "feasibility_primal", "blocks": {"x": [[0]]},
                  "free_values": [None]}, target=["primal.free_values"])
neg_feas("neg_feasible_free_var_tiny_eps",
         "x=0,z=1+1/Q: equation -x+z=1 off by tiny 1/Q",
         SYS_FZ, {"kind": "feasibility_primal", "blocks": {"x": [[0]]},
                  "free_values": [ONE_PLUS_TINY]}, target=["primal.equation:0"])
neg_feas("neg_feasible_zero_rhs_nonzero_X",
         "<I,X>=0 but X=diag(1,0) gives lhs 1",
         S([B("X", 2, [I2])], [0]),
         {"kind": "feasibility_primal", "blocks": {"X": [[1, 0], [0, 0]]}},
         target=["primal.equation:0"])
emit("neg_feasible_missing_claim_type_match", "schema_violation",
     manifest=man("neg_feasible_missing_claim_type_match", "exclusion_certificate",
                  SYS_F, {"kind": "feasibility_primal",
                          "blocks": {"x": [[3]], "s": [[0]]}}, REC_F),
     expect_ok=False, expect_accepted=False,
     description="exclusion_certificate claim with feasibility_primal certificate (claim/kind mismatch)",
     tamper="claim_type=exclusion_certificate + feasibility_primal",
     target_check_any=["claim_type_matches_certificate"])


# ===========================================================================
# 5. Reconstruction / hash / external reference tampering
# ===========================================================================
def rec_case(case_id, description, mutate, *, raw=None, expect_ok=False,
             expect_accepted=False, tier="core", target=None):
    m = clone(MAN_T)
    m["claim_id"] = case_id
    if raw is None:
        mutate(m)
    emit(case_id, "reconstruction_hash", manifest=None if raw is not None else m,
         raw=raw, expect_ok=expect_ok, expect_accepted=expect_accepted,
         description=description, tamper=description, tier=tier,
         target_check_any=target)


for _h in ("system_sha256", "blocks_sha256", "equations_sha256"):
    rec_case(f"neg_rec_missing_{_h}", f"reconstruction.{_h} key absent",
             lambda m, _h=_h: m["reconstruction"].pop(_h, None),
             target=["reconstruction." + _h])
    rec_case(f"neg_rec_uppercase_{_h}", f"reconstruction.{_h} uppercase hex (lowercase hex64 required)",
             lambda m, _h=_h: m["reconstruction"].update({_h: m["reconstruction"][_h].upper()}),
             target=["reconstruction." + _h])
    rec_case(f"neg_rec_short_{_h}", f"reconstruction.{_h} truncated to 63 chars",
             lambda m, _h=_h: m["reconstruction"].update({_h: m["reconstruction"][_h][:63]}),
             target=["reconstruction." + _h])
    rec_case(f"neg_rec_nonhex_{_h}", f"reconstruction.{_h} contains non-hex character g",
             lambda m, _h=_h: m["reconstruction"].update({_h: "g" + m["reconstruction"][_h][1:]}),
             target=["reconstruction." + _h])
    rec_case(f"neg_rec_zero_{_h}", f"reconstruction.{_h} all zeros",
             lambda m, _h=_h: m["reconstruction"].update({_h: "0" * 64}),
             target=["reconstruction." + _h])
    rec_case(f"neg_rec_tiny_tweak_{_h}", f"reconstruction.{_h} one hex digit changed (avalanche)",
             lambda m, _h=_h: m["reconstruction"].update(
                 {_h: m["reconstruction"][_h][:-1] + ("0" if m["reconstruction"][_h][-1] != "0" else "1")}),
             target=["reconstruction." + _h])
    rec_case(f"neg_rec_type_int_{_h}", f"reconstruction.{_h} is integer 0",
             lambda m, _h=_h: m["reconstruction"].update({_h: 0}),
             target=["reconstruction." + _h])
    rec_case(f"neg_rec_type_null_{_h}", f"reconstruction.{_h} is null",
             lambda m, _h=_h: m["reconstruction"].update({_h: None}),
             target=["reconstruction." + _h])

rec_case("neg_rec_map_missing", "reconstruction.map key absent",
         lambda m: m["reconstruction"].pop("map", None),
         target=["reconstruction.map", "input_error"])
rec_case("neg_rec_map_not_list", "reconstruction.map is an object",
         lambda m: m["reconstruction"].update(map=[[1]] if False else {"row": [1]}),
         target=["reconstruction.map", "input_error"])
rec_case("neg_rec_map_too_many_rows", "map has 2 rows for L=1 equation",
         lambda m: m["reconstruction"].update(map=[[1], [1]]),
         target=["reconstruction.map"])
rec_case("neg_rec_map_row_too_long", "map row has length 2 while reduced_y length 1",
         lambda m: m["reconstruction"].update(map=[[1, 0]]),
         target=["reconstruction.map", "input_error"])
rec_case("neg_rec_map_row_not_list", "map[0] is scalar 1 instead of list",
         lambda m: m["reconstruction"].update(map=[1]),
         target=["reconstruction.map", "input_error"])
rec_case("neg_rec_map_row_bool", "map[0]=[true] bool entry",
         lambda m: m["reconstruction"].update(map=[[True]]),
         target=["reconstruction.map", "input_error"])
rec_case("neg_rec_map_row_bad_string", "map[0]=['1/0']",
         lambda m: m["reconstruction"].update(map=[["1/0"]]),
         target=["reconstruction.map", "input_error"])
rec_case("neg_rec_reduced_y_missing", "reconstruction.reduced_y key absent",
         lambda m: m["reconstruction"].pop("reduced_y", None),
         target=["input_error", "reconstruction"])
rec_case("neg_rec_reduced_y_not_list", "reduced_y is scalar -1",
         lambda m: m["reconstruction"].update(reduced_y=-1),
         target=["input_error", "reconstruction"])
rec_case("neg_rec_reduced_y_empty", "reduced_y=[] with map [[1]] (row length mismatch)",
         lambda m: (m["reconstruction"].update(reduced_y=[])),
         target=["input_error", "reconstruction"])
rec_case("neg_rec_reduced_y_empty_map_empty", "reduced_y=[] with map [[]]: y=0 -> objective 0 rejected",
         lambda m: m["reconstruction"].update(reduced_y=[], map=[[]]),
         target=["farkas.dual_objective_negative"])
rec_case("neg_rec_reduced_y_bad_string", "reduced_y=['1/0']",
         lambda m: m["reconstruction"].update(reduced_y=["1/0"]),
         target=["input_error", "reconstruction"])
rec_case("neg_rec_reduced_y_bool", "reduced_y=[true]",
         lambda m: m["reconstruction"].update(reduced_y=[True]),
         target=["input_error", "reconstruction"])
rec_case("neg_rec_reduced_y_float", "reduced_y=[-1.0]",
         lambda m: m["reconstruction"].update(reduced_y=[-1.0]),
         target=["input_error", "reconstruction"])
rec_case("neg_rec_reduced_y_negden", "reduced_y=['-1/-1']",
         lambda m: m["reconstruction"].update(reduced_y=["-1/-1"]),
         target=["input_error", "reconstruction"])

# reduced_system (optional) hash checks
RED_SYS = S([B("x", 1, [[[-1]]])], [1])
RED_SYS = clone(RED_SYS)
m_red = clone(MAN_T)
m_red["claim_id"] = "pos_reduced_system_hash_ok"
m_red["reduced_system"] = clone(RED_SYS)
m_red["reconstruction"]["reduced_system_sha256"] = sha_obj(RED_SYS)
emit("pos_reduced_system_hash_ok", "positive_control", manifest=m_red,
     expect_ok=True, expect_accepted=True,
     description="valid reduced_system inline plus matching reduced_system_sha256 accepted",
     tamper="none (positive control)")

m_red2 = clone(m_red)
m_red2["claim_id"] = "neg_reduced_system_missing_hash"
m_red2["reconstruction"].pop("reduced_system_sha256", None)
emit("neg_reduced_system_missing_hash", "reconstruction_hash", manifest=m_red2,
     expect_ok=False, expect_accepted=False,
     description="reduced_system present but reconstruction.reduced_system_sha256 missing",
     tamper="drop reduced_system_sha256",
     target_check_any=["reconstruction.reduced_system_sha256"])

m_red3 = clone(m_red)
m_red3["claim_id"] = "neg_reduced_system_wrong_hash"
m_red3["reconstruction"]["reduced_system_sha256"] = "0" * 64
emit("neg_reduced_system_wrong_hash", "reconstruction_hash", manifest=m_red3,
     expect_ok=False, expect_accepted=False,
     description="reduced_system present with wrong reduced_system_sha256",
     tamper="reduce system hash -> zeros",
     target_check_any=["reconstruction.reduced_system_sha256"])

m_red4 = clone(m_red)
m_red4["claim_id"] = "neg_reduced_system_invalid_structure"
m_red4["reduced_system"] = {"psd_blocks": [], "rhs": [1]}
m_red4["reconstruction"]["reduced_system_sha256"] = sha_obj(m_red4["reduced_system"])
emit("neg_reduced_system_invalid_structure", "reconstruction_hash", manifest=m_red4,
     expect_ok=False, expect_accepted=False,
     description="reduced_system has invalid structure (missing free_variables, empty blocks)",
     tamper="malformed reduced_system", target_check_any=["reduced_system"])

# --- external system reference (path + raw-file sha256) --------------------
_ref_dir = MAN / "refs"
_ref_dir.mkdir(parents=True, exist_ok=True)


def _write_ref(name, data):
    p = _ref_dir / name
    if isinstance(data, (bytes, bytearray)):
        p.write_bytes(data)
    elif isinstance(data, str):
        p.write_text(data, encoding="utf-8")
    else:
        p.write_text(json.dumps(data, sort_keys=True, indent=1) + "\n", encoding="utf-8")
    return p


def ref_manifest(case_id, system_obj, ref_path, declared_sha, *,
                 claim_type="exclusion_certificate", cert=None):
    if cert is None:
        cert = {"kind": "infeasibility_farkas"}
    return man(case_id, claim_type,
               {"path": ref_path, "sha256": declared_sha},
               cert, rec(system_obj, [[1]], [-1]))


_ref_valid_raw = (json.dumps(SYS_T, sort_keys=True, indent=1) + "\n").encode("utf-8")
_write_ref("ext_valid.json", _ref_valid_raw)
_sha_valid = sha_bytes(_ref_valid_raw)
emit("pos_external_ref_valid", "external_reference",
     manifest=ref_manifest("pos_external_ref_valid", SYS_T, "refs/ext_valid.json", _sha_valid),
     expect_ok=True, expect_accepted=True,
     description="system referenced by relative path with matching raw-file sha256 accepted",
     tamper="none (positive control)")


def _flip_last(h):
    return h[:-1] + ("0" if h[-1] != "0" else "1")


emit("neg_external_ref_hash_mismatch", "external_reference",
     manifest=ref_manifest("neg_ext_hash_mismatch", SYS_T, "refs/ext_valid.json",
                           _flip_last(_sha_valid)),
     expect_ok=False, expect_accepted=False,
     description="declared system sha256 differs from raw file in one hex digit",
     tamper="flip one hex digit of declared sha256", target_check_any=["system.sha256"])
emit("neg_external_ref_hash_uppercase", "external_reference",
     manifest=ref_manifest("neg_ext_hash_upper", SYS_T, "refs/ext_valid.json",
                           _sha_valid.upper()),
     expect_ok=False, expect_accepted=False,
     description="declared sha256 uppercase (lowercase hex64 required)",
     tamper="uppercase sha256", target_check_any=["system.sha256"])
emit("neg_external_ref_hash_short", "external_reference",
     manifest=ref_manifest("neg_ext_hash_short", SYS_T, "refs/ext_valid.json",
                           _sha_valid[:63]),
     expect_ok=False, expect_accepted=False,
     description="declared sha256 truncated to 63 chars",
     tamper="truncate sha256", target_check_any=["system.sha256"])
emit("neg_external_ref_hash_nonhex", "external_reference",
     manifest=ref_manifest("neg_ext_hash_nonhex", SYS_T, "refs/ext_valid.json",
                           "g" + _sha_valid[1:]),
     expect_ok=False, expect_accepted=False,
     description="declared sha256 contains non-hex char g",
     tamper="non-hex sha256", target_check_any=["system.sha256"])
emit("neg_external_ref_missing_file", "external_reference",
     manifest=ref_manifest("neg_ext_missing", SYS_T, "refs/does_not_exist.json",
                           "0" * 64),
     expect_ok=False, expect_accepted=False,
     description="referenced system file does not exist",
     tamper="missing referenced file", target_check_any=["system.load"])
emit("neg_external_ref_directory", "external_reference",
     manifest=ref_manifest("neg_ext_directory", SYS_T, "refs", "0" * 64),
     expect_ok=False, expect_accepted=False,
     description="referenced path is a directory, not a file",
     tamper="path points to directory", target_check_any=["system.load"])
emit("neg_external_ref_empty_path", "external_reference",
     manifest=ref_manifest("neg_ext_empty_path", SYS_T, "", _sha_valid),
     expect_ok=False, expect_accepted=False,
     description="referenced system path is empty string",
     tamper="empty path", target_check_any=["system.ref"])
emit("neg_external_ref_nonstring_path", "external_reference",
     manifest=ref_manifest("neg_ext_nonstring_path", SYS_T, 123, _sha_valid),
     expect_ok=False, expect_accepted=False,
     description="referenced system path is integer 123",
     tamper="non-string path", target_check_any=["system.ref"])
emit("neg_external_ref_missing_sha", "external_reference",
     manifest=man("neg_ext_missing_sha", "exclusion_certificate",
                  {"path": "refs/ext_valid.json"}, {"kind": "infeasibility_farkas"},
                  rec(SYS_T, [[1]], [-1])),
     expect_ok=False, expect_accepted=False,
     description="system reference has no sha256 field",
     tamper="drop sha256", target_check_any=["system.sha256"])

# tampered file content with declared hash of clean content
_tampered_raw = (json.dumps({**SYS_T, "rhs": [2]}, sort_keys=True, indent=1) + "\n").encode("utf-8")
_write_ref("ext_tampered_content.json", _tampered_raw)
emit("neg_external_ref_tampered_file", "external_reference",
     manifest=ref_manifest("neg_ext_tampered_file", SYS_T, "refs/ext_tampered_content.json",
                           _sha_valid),
     expect_ok=False, expect_accepted=False,
     description="file content changed after hash was declared -> sha256 mismatch",
     tamper="tamper referenced system file", target_check_any=["system.sha256"])

_bad_json_raw = b"{not json"
_write_ref("ext_bad_json.json", _bad_json_raw)
emit("neg_external_ref_invalid_json", "external_reference",
     manifest=ref_manifest("neg_ext_bad_json", SYS_T, "refs/ext_bad_json.json",
                           sha_bytes(_bad_json_raw)),
     expect_ok=False, expect_accepted=False,
     description="referenced file hash matches but content is invalid JSON",
     tamper="invalid JSON referenced file", target_check_any=["system.json"])

_dup_raw = ('{"psd_blocks":[{"name":"x","size":1,"constraint_coeffs":[[[-1]]]}],'
            '"rhs":[1],"rhs":[2],"free_variables":[]}').encode("utf-8")
_write_ref("ext_duplicate_keys.json", _dup_raw)
emit("neg_external_ref_duplicate_keys", "external_reference",
     manifest=ref_manifest("neg_ext_dup_keys", SYS_T, "refs/ext_duplicate_keys.json",
                           sha_bytes(_dup_raw)),
     expect_ok=False, expect_accepted=False,
     description="referenced file hash matches but JSON has duplicate rhs keys",
     tamper="duplicate keys in referenced system", target_check_any=["system.json"])

_list_raw = b"[1,2,3]"
_write_ref("ext_list.json", _list_raw)
emit("neg_external_ref_nonobject", "external_reference",
     manifest=ref_manifest("neg_ext_list", SYS_T, "refs/ext_list.json",
                           sha_bytes(_list_raw)),
     expect_ok=False, expect_accepted=False,
     description="referenced file is a JSON array, not a system object",
     tamper="non-object referenced JSON", target_check_any=["system.hashable", "system.present"])

_wrong_raw = (json.dumps({"psd_blocks": [], "rhs": []}, sort_keys=True) + "\n").encode("utf-8")
_write_ref("ext_wrong_structure.json", _wrong_raw)
emit("neg_external_ref_wrong_structure", "external_reference",
     manifest=ref_manifest("neg_ext_wrong_structure", SYS_T, "refs/ext_wrong_structure.json",
                           sha_bytes(_wrong_raw)),
     expect_ok=False, expect_accepted=False,
     description="referenced file is valid JSON/hash but has empty/structurally invalid system",
     tamper="structurally invalid referenced system",
     target_check_any=["system.structure", "system.hashable"])

# path traversal / absolute path (advisory hardening expectations)
_escape_path = FIX / "escape_target_system.json"
_escape_path.write_bytes(_ref_valid_raw)
emit("adv_external_ref_path_traversal", "external_reference",
     manifest=ref_manifest("adv_ext_traversal", SYS_T, "../escape_target_system.json",
                           _sha_valid),
     expect_ok=False, expect_accepted=False,
     description="ADVISORY: ../ path escapes manifest directory; containment should reject",
     tamper="relative path traversal ../", tier="advisory",
     target_check_any=["system.path", "system.ref"])
emit("adv_external_ref_absolute_path", "external_reference",
     manifest=ref_manifest("adv_ext_absolute", SYS_T, str(_escape_path.resolve()), _sha_valid),
     expect_ok=False, expect_accepted=False,
     description="ADVISORY: absolute system path outside manifest directory should be rejected",
     tamper="absolute path", tier="advisory",
     target_check_any=["system.path", "system.ref"])


# ===========================================================================
# 6. Sparse symmetric coefficient encoding (schema v1.0.1)
# ===========================================================================
def sparse_case(case_id, description, coeffs, *, map_rows=None, red_y=None,
                expect_ok=False, expect_accepted=False, target=None,
                cert_extra=None, tier="core"):
    system = S([B("X", 2, [coeffs])], [1])
    cert = {"kind": "infeasibility_farkas"}
    if cert_extra:
        cert.update(cert_extra)
    emit(case_id, "sparse_encoding",
         manifest=man(case_id, "exclusion_certificate", system, cert,
                      rec(system, map_rows or [[1]], red_y or [-1])),
         expect_ok=expect_ok, expect_accepted=expect_accepted,
         description=description, tamper=description, target_check_any=target,
         tier=tier)


# S = -C, y=-1 -> S = C*(-1); choose C = diag(-1,-2) -> S=diag(1,2)
sparse_case("pos_sparse_diag_valid",
            "sparse diag entries [[0,0,-1],[1,1,-2]] give C=diag(-1,-2), S=diag(1,2)",
            {"sparse": [[0, 0, -1], [1, 1, -2]]},
            expect_ok=True, expect_accepted=True,
            cert_extra={"psd_factors": {"X": {"weights": ["1", "2"],
                                              "vectors": [["1", "0"], ["0", "1"]]}}})
sparse_case("pos_sparse_offdiag_valid",
            "sparse entries fill C=-ones (including off-diagonal (0,1)); y=-1 gives S=ones PSD rank1",
            {"sparse": [[0, 0, -1], [0, 1, -1], [1, 1, -1]]},
            expect_ok=True, expect_accepted=True,
            map_rows=[[1]], red_y=[-1],
            cert_extra={"psd_factors": {"X": {"weights": ["1"], "vectors": [["1", "1"]]}}})
sparse_case("pos_sparse_empty_zero_matrix",
            "sparse [] encodes the zero matrix; C=0, rhs=-1 gives S=0 PSD, obj=-1",
            {"sparse": []}, expect_ok=True, expect_accepted=True)
# empty sparse: rhs=1, C=0, y=-1 -> obj=-1 -> valid; yes
sparse_case("pos_sparse_rational_strings",
            "sparse entries as rational strings '-2/2', '-4/2' give diag(-1,-2)",
            {"sparse": [[0, 0, "-2/2"], [1, 1, "-4/2"]]},
            expect_ok=True, expect_accepted=True)
sparse_case("neg_sparse_duplicate_entry",
            "sparse duplicate (0,0) entry", {"sparse": [[0, 0, -1], [0, 0, -1]]},
            target=["system.structure"])
sparse_case("neg_sparse_lower_triangle",
            "sparse entry with i>j: (1,0) rejected", {"sparse": [[1, 0, -1]]},
            target=["system.structure"])
sparse_case("neg_sparse_out_of_range",
            "sparse index 2 out of range for n=2", {"sparse": [[2, 2, -1]]},
            target=["system.structure"])
sparse_case("neg_sparse_negative_index",
            "sparse index -1 rejected", {"sparse": [[-1, 0, -1]]},
            target=["system.structure"])
sparse_case("neg_sparse_float_index",
            "sparse index 0.0 not int", {"sparse": [[0.0, 0, -1]]},
            target=["system.structure"])
sparse_case("neg_sparse_bool_index",
            "sparse index true (bool is not int)",
            {"sparse": [[True, 0, -1]]}, target=["system.structure"])
sparse_case("neg_sparse_string_index",
            "sparse index '0' is a string",
            {"sparse": [["0", 0, -1]]}, target=["system.structure"])
sparse_case("neg_sparse_entry_two_elements",
            "sparse entry [0,0] has length 2 not 3",
            {"sparse": [[0, 0]]}, target=["system.structure"])
sparse_case("neg_sparse_entry_not_list",
            "sparse entry is a string, not [i,j,rational]",
            {"sparse": ["0,0,-1"]}, target=["system.structure"])
sparse_case("neg_sparse_value_bool",
            "sparse rational value true (bool)", {"sparse": [[0, 0, True]]},
            target=["system.structure"])
sparse_case("neg_sparse_value_float",
            "sparse rational value -1.0 (float)", {"sparse": [[0, 0, -1.0]]},
            target=["system.structure"])
sparse_case("neg_sparse_value_negative_den",
            "sparse rational value '1/-2' negative denominator",
            {"sparse": [[0, 0, "1/-2"]]}, target=["system.structure"])
sparse_case("neg_sparse_not_list",
            "sparse entries object instead of list", {"sparse": {}},
            target=["system.structure"])
sparse_case("neg_sparse_null",
            "sparse entries null", {"sparse": None}, target=["system.structure"])


# ===========================================================================
# 7. Deep nesting / oversized inputs (clean handling)
# ===========================================================================
_deep = 50000
_deep_junk = "[" * _deep + "0" + "]" * _deep
_txt_deep_top = json.dumps(MAN_T, sort_keys=True)[:-1] + ',"junk":' + _deep_junk + "}"
emit("pos_deep_top_junk_50000", "deep_oversized", raw=_txt_deep_top,
     expect_ok=True, expect_accepted=True,
     description="valid manifest with a 50000-deep unknown top-level field accepted cleanly",
     tamper="none (deep unknown field ignored)")

# deep data inside the hashed system object (depth 5000)
_deep_obj = 0
for _ in range(5000):
    _deep_obj = [_deep_obj]
_sys_deep = {"psd_blocks": [B("x", 1, [[[-1]]])], "rhs": [1],
             "free_variables": [], "junk": _deep_obj}
emit("pos_deep_system_junk_5000", "deep_oversized",
     manifest=man("pos_deep_system_junk_5000", "exclusion_certificate",
                  _sys_deep, {"kind": "infeasibility_farkas"},
                  rec(_sys_deep, [[1]], [-1])),
     expect_ok=True, expect_accepted=True, compact=True,
     description="system with depth-5000 extra field is hashed and verified cleanly",
     tamper="none (deep extra key inside system, hashes recomputed)")

_deep_rhs_txt = (
    '{"manifest_kind":"rational_farkas","claim_id":"neg_deep_nested_in_rhs",'
    '"claim_type":"exclusion_certificate","system":{"psd_blocks":[{"name":"x",'
    '"size":1,"constraint_coeffs":[[[-1]]]}],"rhs":[' + "[" * 5000 + "1" + "]" * 5000 +
    '],"free_variables":[]},"certificate":{"kind":"infeasibility_farkas"},'
    '"reconstruction":{"map":[[1]],"reduced_y":[-1],"system_sha256":"' + "0" * 64 +
    '","blocks_sha256":"' + "0" * 64 + '","equations_sha256":"' + "0" * 64 + '"}}')
emit("neg_deep_nested_in_rhs", "deep_oversized", raw=_deep_rhs_txt,
     expect_ok=False, expect_accepted=False,
     description="depth-5000 nested array in rhs[0]: hashable then rejected as non-rational cleanly",
     tamper="rhs[0] = deeply nested array", target_check_any=["system.structure", "input_error"])

_m_deep_cert = clone(MAN_T)
_m_deep_cert["claim_id"] = "neg_deep_nested_in_claim"
_dc = 0
for _ in range(5000):
    _dc = [_dc]
_m_deep_cert["certificate"]["claimed_margin"] = _dc
emit("neg_deep_nested_in_claimed_margin", "deep_oversized", manifest=_m_deep_cert,
     expect_ok=False, expect_accepted=False, compact=True,
     description="depth-5000 nested array as claimed_margin -> rejected as non-rational cleanly",
     tamper="claimed_margin = nested list", target_check_any=["farkas.claimed_margin", "input_error"])

_txt_ws = " " * 2000000 + json.dumps(MAN_T, sort_keys=True)
emit("pos_stress_large_whitespace_valid", "deep_oversized", raw=_txt_ws,
     expect_ok=True, expect_accepted=True,
     description="valid manifest preceded by 2 MB of JSON whitespace accepted (no arbitrary cap)",
     tamper="none (2 MB leading whitespace)")

_txt_pad = json.dumps(MAN_T, sort_keys=True)[:-1] + ',"padding":"' + ("0" * 4000000) + '"}'
emit("pos_stress_large_padding_valid", "deep_oversized", raw=_txt_pad,
     expect_ok=True, expect_accepted=True,
     description="valid manifest with 4 MB unknown string field accepted (no arbitrary cap)",
     tamper="none (4 MB unknown padding)")

_m_bigmap = clone(MAN_T)
_m_bigmap["claim_id"] = "neg_oversized_map_20000"
_m_bigmap["reconstruction"]["map"] = [[0] * 20000]
_m_bigmap["reconstruction"]["reduced_y"] = [0] * 20000
emit("neg_oversized_map_20000", "deep_oversized", manifest=_m_bigmap,
     expect_ok=False, expect_accepted=False,
     description="20000-column reconstruction map of zeros: parsed cleanly, y=0 -> objective 0 rejected",
     tamper="oversized zero map", target_check_any=["farkas.dual_objective_negative"])


# ===========================================================================
# 8. CLI fixtures and cases
# ===========================================================================
CLI.mkdir(parents=True, exist_ok=True)
for d in (SCAN / "valid_only", SCAN / "tampered_only", SCAN / "malformed_only",
          SCAN / "nonrational_only", SCAN / "mixed_valid_malformed"):
    d.mkdir(parents=True, exist_ok=True)

(SCAN / "valid_only" / "valid_a.json").write_text(
    json.dumps({**MAN_T, "claim_id": "scan_valid_a"}, sort_keys=True), encoding="utf-8")

# a tampered manifest that is valid JSON: S=-1 non-PSD
_BAD_SYS = S([B("x", 1, [[[1]]])], [1])
_BAD_MAN = man("scan_tampered_a", "exclusion_certificate", _BAD_SYS,
               {"kind": "infeasibility_farkas"}, rec(_BAD_SYS, [[1]], [-1]))
(SCAN / "tampered_only" / "tampered_a.json").write_text(
    json.dumps(_BAD_MAN, sort_keys=True), encoding="utf-8")
(SCAN / "malformed_only" / "broken.json").write_text("{not json", encoding="utf-8")
(SCAN / "nonrational_only" / "other.json").write_text(
    json.dumps({"manifest_kind": "not_rational_farkas", "x": 1}, sort_keys=True),
    encoding="utf-8")
(SCAN / "mixed_valid_malformed" / "valid_a.json").write_text(
    json.dumps({**MAN_T, "claim_id": "scan_mixed_valid"}, sort_keys=True), encoding="utf-8")
(SCAN / "mixed_valid_malformed" / "broken.json").write_text("{not json", encoding="utf-8")

# unreadable manifest is chmod'ed by runner.py
(CLI / "unreadable.json").write_text(
    json.dumps({**MAN_T, "claim_id": "cli_unreadable"}, sort_keys=True), encoding="utf-8")

# systems for --hash-system
CLI_SYS = CLI / "systems"
CLI_SYS.mkdir(parents=True, exist_ok=True)
_valid_sys_raw = (json.dumps(SYS_T, sort_keys=True, indent=1) + "\n").encode("utf-8")
(CLI_SYS / "valid_system.json").write_bytes(_valid_sys_raw)
(CLI_SYS / "bad_json_system.json").write_text("{not json", encoding="utf-8")
(CLI_SYS / "nonobject_system.json").write_text("[1,2,3]", encoding="utf-8")
(CLI_SYS / "duplicate_keys_system.json").write_text(
    '{"psd_blocks":[{"name":"x","size":1,"constraint_coeffs":[[[-1]]]}],'
    '"rhs":[1],"rhs":[2],"free_variables":[]}', encoding="utf-8")
(CLI_SYS / "huge_digit_string_system.json").write_text(
    '{"psd_blocks":[{"name":"x","size":1,"constraint_coeffs":[[[-1]]]}],'
    '"rhs":["1/' + _big + '"],"free_variables":[]}', encoding="utf-8")
(CLI_SYS / "huge_int_literal_system.json").write_text(
    '{"psd_blocks":[{"name":"x","size":1,"constraint_coeffs":[[[-1]]]}],'
    '"rhs":[' + _big + '],"free_variables":[]}', encoding="utf-8")
(CLI_SYS / "missing_structure_system.json").write_text(
    '{"rhs":[1]}', encoding="utf-8")
(CLI_SYS / "empty_file.json").write_text("", encoding="utf-8")
_deep_sys_txt = ('{"psd_blocks":[{"name":"x","size":1,"constraint_coeffs":[[[-1]]]}],'
                 '"rhs":[1],"free_variables":[],"junk":' + "[" * 5000 + "0" + "]" * 5000 + '}')
(CLI_SYS / "deep_system.json").write_text(_deep_sys_txt, encoding="utf-8")

_good = "fixtures/manifests/pos_toy_int.json"
_good2 = "fixtures/manifests/pos_feasible_toy.json"
_bad = "fixtures/manifests/neg_psd_1x1_negative.json"
_malformed = "fixtures/raw/neg_raw_malformed_brace.json"

emit_cli("cli_no_args", [], expect_exit=2,
         description="no arguments -> usage error exit 2 on stderr",
         checks={"stdout_empty": True, "stderr_contains": "error", "no_traceback": True})
emit_cli("cli_help", ["--help"], expect_exit=0,
         description="--help prints usage and exits 0",
         checks={"stdout_contains": "usage:", "no_traceback": True})
emit_cli("cli_bad_flag", ["--definitely-bad-flag"], expect_exit=2,
         description="unrecognised flag -> argparse error exit 2",
         checks={"stderr_contains": "unrecognized arguments", "no_traceback": True})
emit_cli("cli_manifest_missing_value", ["--manifest"], expect_exit=2,
         description="--manifest without value -> argparse error exit 2",
         checks={"stderr_contains": "expected one argument", "no_traceback": True})
emit_cli("cli_positional_path", [_good], expect_exit=2,
         description="manifest path given positionally (no --manifest flag) -> exit 2",
         checks={"stderr_contains": "unrecognized arguments", "no_traceback": True})
emit_cli("cli_manifest_nonexistent",
         ["--manifest", "fixtures/manifests/does_not_exist_xyz.json"], expect_exit=1,
         description="--manifest nonexistent path -> clean JSON failure exit 1",
         checks={"json": True, "json_ok": False, "results_len": 1,
                 "result_ok": [False], "result_accepted": [False],
                 "failed_checks_any": [{"index": 0, "any": ["load"]}],
                 "no_traceback": True})
emit_cli("cli_manifest_directory", ["--manifest", "fixtures/manifests"], expect_exit=1,
         description="--manifest on a directory -> clean JSON load failure exit 1",
         checks={"json": True, "json_ok": False, "results_len": 1,
                 "result_ok": [False], "failed_checks_any": [{"index": 0, "any": ["load"]}],
                 "no_traceback": True})
emit_cli("cli_manifest_unreadable", ["--manifest", "fixtures/cli/unreadable.json"],
         expect_exit=1,
         description="--manifest unreadable file (chmod 000) -> clean JSON load failure exit 1",
         checks={"json": True, "json_ok": False, "results_len": 1,
                 "result_ok": [False], "failed_checks_any": [{"index": 0, "any": ["load"]}],
                 "no_traceback": True}, target="unreadable")
emit_cli("cli_manifest_empty_string", ["--manifest="], expect_exit=1,
         description="--manifest= empty path resolves to '.' -> clean load failure exit 1",
         checks={"json": True, "json_ok": False, "results_len": 1,
                 "result_ok": [False], "failed_checks_any": [{"index": 0, "any": ["load"]}],
                 "no_traceback": True})
emit_cli("cli_multiple_valid",
         ["--manifest", _good, "--manifest", _good2], expect_exit=0,
         description="two valid manifests (exclusion + feasibility) -> exit 0, both accepted",
         checks={"json": True, "json_ok": True, "results_len": 2,
                 "result_ok": [True, True], "result_accepted": [True, True],
                 "summary": {"checked": 2, "accepted_as_certificate": 2},
                 "no_traceback": True})
emit_cli("cli_multiple_same_path_twice",
         ["--manifest", _good, "--manifest", _good], expect_exit=0,
         description="same valid manifest passed twice -> exit 0, two results",
         checks={"json": True, "json_ok": True, "results_len": 2,
                 "result_ok": [True, True], "result_accepted": [True, True],
                 "no_traceback": True})
emit_cli("cli_multiple_valid_then_invalid",
         ["--manifest", _good, "--manifest", _bad], expect_exit=1,
         description="valid + tampered manifests -> aggregate exit 1, first ok second not",
         checks={"json": True, "json_ok": False, "results_len": 2,
                 "result_ok": [True, False], "result_accepted": [True, False],
                 "summary": {"checked": 2, "accepted_as_certificate": 1},
                 "no_traceback": True})
emit_cli("cli_multiple_invalid_then_valid",
         ["--manifest", _bad, "--manifest", _good], expect_exit=1,
         description="tampered + valid manifests -> aggregate exit 1, order preserved",
         checks={"json": True, "json_ok": False, "results_len": 2,
                 "result_ok": [False, True], "result_accepted": [False, True],
                 "no_traceback": True})
emit_cli("cli_multiple_valid_plus_missing",
         ["--manifest", _good, "--manifest", "fixtures/manifests/no_such_file.json"],
         expect_exit=1,
         description="valid + missing manifest -> aggregate exit 1",
         checks={"json": True, "json_ok": False, "results_len": 2,
                 "result_ok": [True, False],
                 "failed_checks_any": [{"index": 1, "any": ["load"]}],
                 "no_traceback": True})
emit_cli("cli_multiple_valid_plus_malformed",
         ["--manifest", _good, "--manifest", _malformed], expect_exit=1,
         description="valid + malformed-JSON manifest -> aggregate exit 1",
         checks={"json": True, "json_ok": False, "results_len": 2,
                 "result_ok": [True, False],
                 "failed_checks_any": [{"index": 1, "any": ["load"]}],
                 "no_traceback": True})
emit_cli("cli_json_out_valid",
         ["--manifest", _good, "--json-out", "results/cli_json_out_valid.json"],
         expect_exit=0,
         description="--json-out on valid manifest: file written, equals stdout JSON",
         checks={"json": True, "json_ok": True, "results_len": 1,
                 "result_ok": [True], "result_accepted": [True],
                 "json_out_path": "results/cli_json_out_valid.json",
                 "json_out_equals_stdout": True, "no_traceback": True})
emit_cli("cli_json_out_invalid",
         ["--manifest", _bad, "--json-out", "results/cli_json_out_invalid.json"],
         expect_exit=1,
         description="--json-out on tampered manifest: failure report still written and equals stdout",
         checks={"json": True, "json_ok": False, "results_len": 1,
                 "result_ok": [False],
                 "json_out_path": "results/cli_json_out_invalid.json",
                 "json_out_equals_stdout": True, "no_traceback": True})
emit_cli("cli_selftest", ["--selftest"], expect_exit=0,
         description="--selftest exits 0 with selftest.ok true",
         checks={"json": True, "json_ok": True, "selftest_ok": True, "no_traceback": True})
emit_cli("cli_schema", ["--schema"], expect_exit=0,
         description="--schema prints CLI documentation as JSON and exits 0",
         checks={"json": True, "schema_cli_keys": ["--manifest", "--selftest",
                                                  "--scan-dir", "--hash-system", "--schema"],
                 "no_traceback": True})
emit_cli("cli_hash_system_valid",
         ["--hash-system", "fixtures/cli/systems/valid_system.json"], expect_exit=0,
         description="--hash-system valid file: exit 0, hashes equal independent canonical SHA-256",
         checks={"json": True, "json_ok": True,
                 "hashes_match": sys_hashes(SYS_T),
                 "raw_file_sha256": sha_bytes(_valid_sys_raw),
                 "no_traceback": True})
emit_cli("cli_hash_system_bad_json",
         ["--hash-system", "fixtures/cli/systems/bad_json_system.json"], expect_exit=1,
         description="--hash-system invalid JSON -> clean JSON error exit 1",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_hash_system_missing",
         ["--hash-system", "fixtures/cli/systems/does_not_exist.json"], expect_exit=1,
         description="--hash-system missing file -> clean JSON error exit 1",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_hash_system_nonobject",
         ["--hash-system", "fixtures/cli/systems/nonobject_system.json"], expect_exit=1,
         description="--hash-system JSON array -> clean JSON error exit 1",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_hash_system_duplicate_keys",
         ["--hash-system", "fixtures/cli/systems/duplicate_keys_system.json"], expect_exit=1,
         description="--hash-system duplicate JSON keys -> clean JSON error exit 1",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_hash_system_huge_digit_string",
         ["--hash-system", "fixtures/cli/systems/huge_digit_string_system.json"],
         expect_exit=1,
         description="--hash-system 5000-digit rational string: clean JSON error exit 1 (v1.0.1 fix)",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_hash_system_huge_int_literal",
         ["--hash-system", "fixtures/cli/systems/huge_int_literal_system.json"],
         expect_exit=1,
         description="--hash-system 5000-digit integer literal -> clean JSON error exit 1",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_hash_system_missing_structure",
         ["--hash-system", "fixtures/cli/systems/missing_structure_system.json"],
         expect_exit=1,
         description="--hash-system object missing psd_blocks -> clean JSON error exit 1",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_hash_system_empty_file",
         ["--hash-system", "fixtures/cli/systems/empty_file.json"], expect_exit=1,
         description="--hash-system empty file -> clean JSON error exit 1",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_hash_system_deep_system",
         ["--hash-system", "fixtures/cli/systems/deep_system.json"], expect_exit=0,
         description="--hash-system depth-5000 extra field hashed cleanly, exit 0",
         checks={"json": True, "json_ok": True, "no_traceback": True})
emit_cli("cli_authorize_pod_scan_flag",
         ["--manifest", _good, "--authorize-pod-scan"], expect_exit=0,
         description="--authorize-pod-scan parity flag accepted alongside --manifest",
         checks={"json": True, "json_ok": True, "results_len": 1,
                 "result_ok": [True], "result_accepted": [True],
                 "no_traceback": True})
emit_cli("cli_scan_dir_valid", ["--scan-dir", "fixtures/scan_dirs/valid_only"],
         expect_exit=0,
         description="--scan-dir valid-only dir: exit 0, one accepted",
         checks={"json": True, "json_ok": True, "results_len": 1,
                 "result_ok": [True], "result_accepted": [True],
                 "summary": {"checked": 1, "accepted_as_certificate": 1},
                 "no_traceback": True})
emit_cli("cli_scan_dir_tampered_only",
         ["--scan-dir", "fixtures/scan_dirs/tampered_only"], expect_exit=1,
         description="--scan-dir tampered-only dir: exit 1, result not accepted",
         checks={"json": True, "json_ok": False, "results_len": 1,
                 "result_ok": [False], "result_accepted": [False],
                 "no_traceback": True})
emit_cli("cli_scan_dir_mixed_valid_malformed",
         ["--scan-dir", "fixtures/scan_dirs/mixed_valid_malformed"], expect_exit=1,
         description="ADVISORY: --scan-dir dir with one valid manifest and one malformed .json should not exit 0 silently",
         checks={"json": True, "no_traceback": True}, tier="advisory")
emit_cli("cli_scan_dir_missing_dir",
         ["--scan-dir", "fixtures/scan_dirs/does_not_exist"], expect_exit=1,
         description="--scan-dir nonexistent dir -> exit 1, ok false (v1.0.1 fix)",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_scan_dir_not_dir",
         ["--scan-dir", "fixtures/manifests/pos_toy_int.json"], expect_exit=1,
         description="--scan-dir on a file -> exit 1, ok false",
         checks={"json": True, "json_ok": False, "no_traceback": True})
emit_cli("cli_scan_dir_malformed_only",
         ["--scan-dir", "fixtures/scan_dirs/malformed_only"], expect_exit=1,
         description="ADVISORY: --scan-dir dir containing only malformed .json must not silently pass",
         checks={"json": True, "no_traceback": True}, tier="advisory")
emit_cli("cli_scan_dir_nonrational_only",
         ["--scan-dir", "fixtures/scan_dirs/nonrational_only"], expect_exit=0,
         description="--scan-dir dir with only non-rational_farkas JSON: skip and exit 0",
         checks={"json": True, "json_ok": True, "results_len": 0, "no_traceback": True})
emit_cli("cli_scan_dir_valid_with_authorize",
         ["--scan-dir", "fixtures/scan_dirs/valid_only", "--authorize-pod-scan"],
         expect_exit=0,
         description="--scan-dir valid dir with --authorize-pod-scan parity flag -> exit 0",
         checks={"json": True, "json_ok": True, "results_len": 1,
                 "result_ok": [True], "result_accepted": [True], "no_traceback": True})
emit_cli("cli_manifest_after_bad_flag",
         ["--manifest", _good, "--unknown-flag"], expect_exit=2,
         description="valid manifest plus unknown flag -> argparse exit 2",
         checks={"stderr_contains": "unrecognized arguments", "no_traceback": True})
emit_cli("cli_selftest_plus_tampered",
         ["--selftest", "--manifest", _bad], expect_exit=1,
         description="--selftest + tampered manifest: selftest passes but aggregate exit 1",
         checks={"json": True, "json_ok": False, "selftest_ok": True,
                 "results_len": 1, "result_ok": [False], "no_traceback": True})
emit_cli("cli_selftest_plus_valid",
         ["--selftest", "--manifest", _good], expect_exit=0,
         description="--selftest + valid manifest: both pass, exit 0",
         checks={"json": True, "json_ok": True, "selftest_ok": True,
                 "results_len": 1, "result_ok": [True], "result_accepted": [True],
                 "no_traceback": True})


# ===========================================================================
# Write expected.json
# ===========================================================================
EXPECTED = {
    "schema_version": 1,
    "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "generator": "generate_fixtures.py",
    "verifier": "checks/verify_rational_farkas.py",
    "verifier_version_target": "1.0.1",
    "conventions": {
        "expect_ok": "verifier per-result ok: every check passed (algebra, hashes, structure)",
        "expect_accepted": "verifier per-result accepted: valid exclusion or feasibility certificate",
        "expect_exit": "CLI exit code for --manifest <this file>: 0 iff report.ok, 1 otherwise",
        "tier": "core = schema/math requirement; advisory = hardening/type-strictness probe",
    },
    "counts": {
        "manifest_cases": len(CASES),
        "manifest_core": sum(1 for c in CASES if c["tier"] == "core"),
        "manifest_advisory": sum(1 for c in CASES if c["tier"] == "advisory"),
        "cli_cases": len(CLI_CASES),
        "cli_core": sum(1 for c in CLI_CASES if c["tier"] == "core"),
        "cli_advisory": sum(1 for c in CLI_CASES if c["tier"] == "advisory"),
    },
    "cases": CASES,
    "cli_cases": CLI_CASES,
}
(HERE / "expected.json").write_text(
    json.dumps(EXPECTED, sort_keys=True, indent=1, allow_nan=False) + "\n",
    encoding="utf-8")

print(f"generated {len(CASES)} manifest cases "
      f"({sum(1 for c in CASES if c['tier'] == 'core')} core, "
      f"{sum(1 for c in CASES if c['tier'] == 'advisory')} advisory) "
      f"and {len(CLI_CASES)} CLI cases")
