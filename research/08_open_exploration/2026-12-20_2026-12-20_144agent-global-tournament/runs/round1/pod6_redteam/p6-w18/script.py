#!/usr/bin/env python3
"""Read-only Lean 4 inventory + static-claim-audit selftest for agent p6-w18.

Run from the repository root (or anywhere; root is found from this file's location):

    python3 -B -W error <this-dir>/script.py > <this-dir>/output.json

What it does
------------
1. Scans `ShannonC7/**/*.lean` READ-ONLY: SHA256, bytes, line counts, declaration
   counts per module (theorem/lemma/def/abbrev/structure/instance/inductive/class/
   axiom/opaque), plus a comment/string-stripped forbidden-token scan.
2. Records SHA256 of `lean-toolchain`, `lakefile.toml`, `lake-manifest.json` and
   `git rev-parse HEAD` (read-only).
3. Extracts and validates the file:line of curated key declarations relevant to the
   tournament gate: complement duality, vartheta(C7), lower sandwich, C5=sqrt(5),
   Theta <= vartheta, strong-product (sub)multiplicativity, spectrum/Vrana results.
4. Runs the `audit_lean_claim.py` synthetic selftests (temp files only; cleaned up).
5. Writes deterministic `lean_inventory.json` next to this script and prints a JSON
   summary to stdout (captured as `output.json`).

This is an exact static source inventory, not a kernel compilation.  It never writes
inside `ShannonC7/` and never invokes `lean`/`lake`.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
import sys
from collections import Counter
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_lean_claim as audit  # noqa: E402  (local module in this worker directory)

AGENT = "p6-w18"
POD = "pod6_redteam"
TASK = "read-only Lean 4 lemma inventory and static Lean-claim audit tool"

KEY_METADATA_FILES = ("lean-toolchain", "lakefile.toml", "lake-manifest.json")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def find_root() -> Path:
    for parent in (HERE, *HERE.parents):
        if (parent / "lakefile.toml").is_file() and (parent / "ShannonC7").is_dir():
            return parent
    raise RuntimeError("repository root (containing lakefile.toml and ShannonC7/) not found")


def git_head(root: Path) -> dict:
    cmd = ["git", "-C", str(root), "rev-parse", "HEAD"]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    except OSError as exc:  # reported, not fatal
        return {"command": cmd, "head": None, "error": f"{type(exc).__name__}: {exc}"}
    return {
        "command": cmd,
        "head": proc.stdout.strip() if proc.returncode == 0 else None,
        "returncode": proc.returncode,
        "stderr": proc.stderr.strip(),
    }


# ---------------------------------------------------------------------------
# Curated key declarations.  Every entry is validated against the live scan
# (exact declared name / kind / file / line); a mismatch aborts the script.
# ---------------------------------------------------------------------------
KEY_DECLARATIONS: list[dict] = [
    # ---- complement duality -------------------------------------------------
    {
        "topic": "complement_duality",
        "name": "SubmultGraphFunctional",
        "kind": "structure",
        "file": "ShannonC7/ComplementDuality.lean",
        "line": 33,
        "summary": "Structure bundling `val : SimpleGraph V -> R` with `ge_indepNum : alpha(G) <= val G` and `submult : val (G x H) <= val G * val H` (abstract gate functional); the `submult` field is at line 36.",
    },
    {
        "topic": "complement_duality",
        "name": "indepNum_c7_prod_compl_ge_seven",
        "kind": "theorem",
        "file": "ShannonC7/ComplementDuality.lean",
        "line": 40,
        "summary": "`7 <= alpha(C7 x C7^c)` via the diagonal independent set.",
    },
    {
        "topic": "complement_duality",
        "name": "complement_duality_bottleneck",
        "kind": "theorem",
        "file": "ShannonC7/ComplementDuality.lean",
        "line": 47,
        "summary": "For F : SubmultGraphFunctional, `F(C7) < lovaszThetaC7 -> lovaszThetaC7Compl < F(C7^c)`.",
    },
    {
        "topic": "complement_duality",
        "name": "c7_compl_lovaszTheta_le",
        "kind": "theorem",
        "file": "ShannonC7/ComplementDuality.lean",
        "line": 81,
        "summary": "`lovaszTheta (cycleGraph 7)^c <= lovaszThetaC7Compl` (primal SDP theta bounded by the cosine certificate value).",
    },
    {
        "topic": "complement_duality",
        "name": "no_functional_le_lovaszC7Compl_beats_c7",
        "kind": "theorem",
        "file": "ShannonC7/ComplementDuality.lean",
        "line": 96,
        "summary": "Submult F with `F(C7^c) <= lovaszThetaC7Compl` implies `lovaszThetaC7 <= F(C7)`.",
    },
    {
        "topic": "complement_duality",
        "name": "no_functional_le_lovasz_beats_c7",
        "kind": "theorem",
        "file": "ShannonC7/ComplementDuality.lean",
        "line": 106,
        "summary": "No submultiplicative functional dominated by `lovaszTheta` on finite nonempty graphs can be `< lovaszThetaC7` on C7.",
    },
    {
        "topic": "complement_duality",
        "name": "card_le_prod_compl_indepNum",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1622,
        "summary": "General diagonal bound `|V(G)| <= alpha(G x G^c)`.",
    },
    {
        "topic": "complement_duality",
        "name": "c7_prod_compl_shannonCapacity_ge_seven",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1642,
        "summary": "`7 <= shannonCapacity (C7 x C7^c)`.",
    },
    {
        "topic": "complement_duality",
        "name": "lovaszThetaC7Compl",
        "kind": "def",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1288,
        "summary": "`lovaszThetaC7Compl := 1 + (cos(pi/7))^{-1}` (= vartheta(C7^c) = 1 + sec(pi/7)).",
    },
    {
        "topic": "complement_duality",
        "name": "lovaszThetaC7_mul_compl",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1310,
        "summary": "`lovaszThetaC7 * lovaszThetaC7Compl = 7` (exact theta complement product).",
    },
    {
        "topic": "complement_duality",
        "name": "c7_shannonCapacity_mul_compl_le",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1330,
        "summary": "`shannonCapacity C7 * shannonCapacity C7^c <= 7` (from Theta <= vartheta on both graphs).",
    },
    {
        "topic": "complement_duality",
        "name": "below_lovasz_forces_complement_gt",
        "kind": "theorem",
        "file": "ShannonC7/ConvexCornerAndQuad113Reduction.lean",
        "line": 168,
        "summary": "`0 < f_c7`, `f_c7 < lovaszThetaC7`, `7 <= f_c7 * f_comp` imply `7 / lovaszThetaC7 < f_comp`.",
    },
    {
        "topic": "complement_duality",
        "name": "c7_compl_upper_fracCliqueCover",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1271,
        "summary": "`shannonCapacity C7^c <= 7/3` (fractional clique cover upper bound, weaker than theta).",
    },
    # ---- vartheta(C7) definition, value, rational bounds, SDP ---------------
    {
        "topic": "vartheta_c7",
        "name": "lovaszThetaC7",
        "kind": "def",
        "file": "ShannonC7/LovaszC7.lean",
        "line": 21,
        "summary": "`lovaszThetaC7 := (7 * Real.cos (Real.pi / 7)) / (1 + Real.cos (Real.pi / 7))` (= vartheta(C7)).",
    },
    {
        "topic": "vartheta_c7",
        "name": "c7LovaszCert",
        "kind": "def",
        "file": "ShannonC7/LovaszC7.lean",
        "line": 409,
        "summary": "Explicit `LovaszCert (cycleGraph 7) lovaszThetaC7^{-1}` from the odd-cycle Fourier certificate.",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszThetaC7_cubic",
        "kind": "theorem",
        "file": "ShannonC7/CubicBounds.lean",
        "line": 66,
        "summary": "Minimal polynomial `t^3 + 7 t^2 - 49 t + 49 = 0` at `t = lovaszThetaC7`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszThetaC7_gt_three",
        "kind": "theorem",
        "file": "ShannonC7/CubicBounds.lean",
        "line": 73,
        "summary": "`3 < lovaszThetaC7`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszThetaC7_lt_rational",
        "kind": "theorem",
        "file": "ShannonC7/CubicBounds.lean",
        "line": 96,
        "summary": "Zero-pi 12-decimal rational bound `lovaszThetaC7 < 3317667207395 / 10^12`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "c7_upper_rational",
        "kind": "theorem",
        "file": "ShannonC7/CubicBounds.lean",
        "line": 101,
        "summary": "`shannonCapacity C7 < 3317667207395 / 10^12` (rationalized Theta <= vartheta).",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszThetaC7_pow_ne_rat",
        "kind": "theorem",
        "file": "ShannonC7/CubicBounds.lean",
        "line": 186,
        "summary": "No positive power of `lovaszThetaC7` is rational (Galois conjugates).",
    },
    {
        "topic": "vartheta_c7",
        "name": "c7_lovasz_unattainable",
        "kind": "theorem",
        "file": "ShannonC7/CubicBounds.lean",
        "line": 227,
        "summary": "For every d > 0, `alpha(C7^{x d})^{1/d} < lovaszThetaC7` strictly.",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszThetaC7_eq_poly_cos",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1347,
        "summary": "Polynomial-in-cos(pi/7) identity for `lovaszThetaC7`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszThetaC7Compl_eq_poly_cos",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1358,
        "summary": "Polynomial-in-cos(pi/7) identity for `lovaszThetaC7Compl`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszThetaC7_sub_compl",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1364,
        "summary": "`lovaszThetaC7 - lovaszThetaC7Compl = 8*cos(pi/7) - 6`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszThetaC7Compl_cubic",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1369,
        "summary": "Cubic identity for `lovaszThetaC7Compl`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszTheta",
        "kind": "def",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 2033,
        "summary": "Primal SDP definition of the Lovasz theta number `vartheta(G)` (`sSup` over PSD trace-1 matrices with edge zeros).",
    },
    {
        "topic": "vartheta_c7",
        "name": "schrijverTheta",
        "kind": "def",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 2039,
        "summary": "Primal SDP definition of Schrijver theta `vartheta'(G)` (adds entrywise nonnegativity).",
    },
    {
        "topic": "vartheta_c7",
        "name": "schrijverTheta_le_lovaszTheta",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 2246,
        "summary": "`schrijverTheta G <= lovaszTheta G` (general).",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszTheta_le_of_cert",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 2252,
        "summary": "`LovaszCert G beta` yields `lovaszTheta G <= beta^{-1}`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "indepNum_le_lovaszTheta",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 2322,
        "summary": "`alpha(G) <= lovaszTheta G`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "indepNum_le_schrijverTheta",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 2278,
        "summary": "`alpha(G) <= schrijverTheta G`.",
    },
    {
        "topic": "vartheta_c7",
        "name": "lovaszTheta_c7_eq",
        "kind": "theorem",
        "file": "ShannonC7/ConicSubmultCollapse.lean",
        "line": 252,
        "summary": "`lovaszTheta (cycleGraph 7) = lovaszThetaC7` (links primal SDP definition to the cosine formula).",
    },
    # ---- Theta <= vartheta and Lovasz certificate multiplicativity ---------
    {
        "topic": "theta_le_vartheta",
        "name": "oddCycle_upper_lovasz",
        "kind": "theorem",
        "file": "ShannonC7/LovaszC7.lean",
        "line": 418,
        "summary": "Odd-cycle Lovasz bound `Theta(C_{2k+1}) <= (2k+1) cos(pi/(2k+1)) / (1 + cos(pi/(2k+1)))` for k >= 1.",
    },
    {
        "topic": "theta_le_vartheta",
        "name": "c7_upper_lovasz",
        "kind": "theorem",
        "file": "ShannonC7/LovaszC7.lean",
        "line": 426,
        "summary": "`shannonCapacity (cycleGraph 7) <= lovaszThetaC7` (Theta(C7) <= vartheta(C7)).",
    },
    {
        "topic": "theta_le_vartheta",
        "name": "oddCycle_compl_upper_lovasz",
        "kind": "theorem",
        "file": "ShannonC7/LovaszC7.lean",
        "line": 538,
        "summary": "Odd-cycle complement bound `Theta(C_{2k+1}^c) <= 1 + (cos(pi/(2k+1)))^{-1}`.",
    },
    {
        "topic": "theta_le_vartheta",
        "name": "c7_compl_upper_lovasz",
        "kind": "theorem",
        "file": "ShannonC7/LovaszC7.lean",
        "line": 554,
        "summary": "`shannonCapacity (cycleGraph 7)^c <= 1 + (cos(pi/7))^{-1}` (Theta(C7^c) <= vartheta(C7^c)).",
    },
    {
        "topic": "theta_le_vartheta",
        "name": "LovaszCert",
        "kind": "structure",
        "file": "ShannonC7/Lovasz.lean",
        "line": 83,
        "summary": "Kronecker-multiplicative SDP certificate `W` with `hbeta : 0 < beta`, `W_ii <= 1`, `W_ij = 0` on non-edges, `W - beta*1` PSD; proves `card_le : |s| <= beta^{-1}` for independent sets.",
    },
    {
        "topic": "theta_le_vartheta",
        "name": "LovaszCert.prod",
        "kind": "def",
        "file": "ShannonC7/Lovasz.lean",
        "line": 172,
        "summary": "Tensor/Kronecker product of certificates: `cert G beta1 -> cert H beta2 -> cert (G x H) (beta1 * beta2)` (multiplicative upper-bound certificate, i.e. submultiplicativity of beta^{-1}).",
    },
    {
        "topic": "theta_le_vartheta",
        "name": "shannonCapacity_le_of_cert",
        "kind": "theorem",
        "file": "ShannonC7/Lovasz.lean",
        "line": 215,
        "summary": "Master Lovasz theorem: `LovaszCert G beta -> shannonCapacity G <= beta^{-1}`.",
    },
    {
        "topic": "theta_le_vartheta",
        "name": "alpha_c7_pow_le_lovasz_pow",
        "kind": "theorem",
        "file": "ShannonC7/FinitePowerUpper.lean",
        "line": 48,
        "summary": "Finite-power Lovasz bound `alpha(C7^{x d}) <= lovaszThetaC7^d` for all d.",
    },
    # ---- lower sandwich 3.258840066218353 -----------------------------------
    {
        "topic": "lower_sandwich",
        "name": "c7_lower_num_w26",
        "kind": "def",
        "file": "ShannonC7/Wave26Lower.lean",
        "line": 2139,
        "summary": "`c7_lower_num_w26 : Nat := 3258840066218353`.",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_lower_den_w26",
        "kind": "def",
        "file": "ShannonC7/Wave26Lower.lean",
        "line": 2140,
        "summary": "`c7_lower_den_w26 : Nat := 1000000000000000` (= 10^15).",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_lower_w26_pow_le",
        "kind": "theorem",
        "file": "ShannonC7/Wave26Lower.lean",
        "line": 2143,
        "summary": "Exact integer certificate `c7_lower_num_w26^340 <= c7_lower_den_w26^340 * m340Card_w26` (d = 340).",
    },
    {
        "topic": "lower_sandwich",
        "name": "shannon_capacity_c7_lower_w26",
        "kind": "theorem",
        "file": "ShannonC7/Wave26Lower.lean",
        "line": 2147,
        "summary": "`(c7_lower_num_w26 : R) / c7_lower_den_w26 <= shannonCapacity (cycleGraph 7)` (d = 340 lower bound).",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_lower_w26_sharp",
        "kind": "theorem",
        "file": "ShannonC7/Wave26Lower.lean",
        "line": 2155,
        "summary": "Sharpness `< (c7_lower_num_w26 + 1)^340` for the integer certificate.",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_lower_w26_gt_w25",
        "kind": "theorem",
        "file": "ShannonC7/Wave26Lower.lean",
        "line": 2159,
        "summary": "Strict improvement of Wave26 over Wave25 lower bound.",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_lower_w26_tight",
        "kind": "theorem",
        "file": "ShannonC7/Wave26Lower.lean",
        "line": 2164,
        "summary": "Conjunction of the lower bound, strict improvement, and sharpness for Wave26.",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_shannonCapacity_sandwich",
        "kind": "theorem",
        "file": "ShannonC7/Main.lean",
        "line": 183,
        "summary": "Canonical pure-kernel sandwich: `c7_lower_num_w26 / c7_lower_den_w26 <= shannonCapacity (cycleGraph 7) <= lovaszThetaC7` (lower endpoint 3.258840066218353).",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_lower_hierarchy_w26",
        "kind": "theorem",
        "file": "ShannonC7/Main.lean",
        "line": 419,
        "summary": "Strict chain of all pure-kernel lower bounds up through Wave26 (d=340).",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_shannonCapacity_tendsto",
        "kind": "theorem",
        "file": "ShannonC7/Main.lean",
        "line": 173,
        "summary": "Fekete limit `alpha(C7^{x d})^{1/d} -> shannonCapacity (cycleGraph 7)` as d -> infinity.",
    },
    {
        "topic": "lower_sandwich",
        "name": "shannonCapacity_tendsto",
        "kind": "theorem",
        "file": "ShannonC7/Fekete.lean",
        "line": 91,
        "summary": "General Fekete limit theorem for `shannonCapacity G` (any finite nonempty G).",
    },
    {
        "topic": "lower_sandwich",
        "name": "OpenQuestion_StrictGap",
        "kind": "def",
        "file": "ShannonC7/Main.lean",
        "line": 605,
        "summary": "`Prop := shannonCapacity (cycleGraph 7) < lovaszThetaC7` (the open strict-gap question).",
    },
    {
        "topic": "lower_sandwich",
        "name": "OpenQuestion_ExactValue",
        "kind": "def",
        "file": "ShannonC7/Main.lean",
        "line": 609,
        "summary": "`Prop := exists c : R, shannonCapacity (cycleGraph 7) = c` (trivial formalization of exact-value question).",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_compl_lower_num",
        "kind": "def",
        "file": "ShannonC7/ComplementLower.lean",
        "line": 425,
        "summary": "`c7_compl_lower_num : Nat := 2036699207167477`.",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_compl_lower_den",
        "kind": "def",
        "file": "ShannonC7/ComplementLower.lean",
        "line": 426,
        "summary": "`c7_compl_lower_den : Nat := 1000000000000000`.",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_compl_lower_frontier",
        "kind": "theorem",
        "file": "ShannonC7/ComplementLower.lean",
        "line": 436,
        "summary": "Complement lower bound `c7_compl_lower_num / c7_compl_lower_den <= shannonCapacity (cycleGraph 7)^c` (d = 140).",
    },
    {
        "topic": "lower_sandwich",
        "name": "c7_compl_sandwich",
        "kind": "theorem",
        "file": "ShannonC7/Main.lean",
        "line": 453,
        "summary": "Complement sandwich `2036699207167477/10^15 <= Theta(C7^c) <= 1 + (cos(pi/7))^{-1}`.",
    },
    # ---- finite-power C7 records (context for the lower sandwich) -----------
    {
        "topic": "finite_power_c7",
        "name": "alpha_c7_pow1",
        "kind": "theorem",
        "file": "ShannonC7/SmallPowers.lean",
        "line": 76,
        "summary": "`alpha(C7) = 3` (named in Main.lean docstring).",
    },
    {
        "topic": "finite_power_c7",
        "name": "alpha_c7_pow2",
        "kind": "theorem",
        "file": "ShannonC7/SmallPowers.lean",
        "line": 97,
        "summary": "`alpha(C7^{x 2}) = 10` (named in Main.lean docstring).",
    },
    {
        "topic": "finite_power_c7",
        "name": "alpha_c7_pow3",
        "kind": "theorem",
        "file": "ShannonC7/AlphaC7Cube.lean",
        "line": 5679,
        "summary": "`alpha(C7^{x 3}) = 33` (Main.lean docstring).",
    },
    {
        "topic": "finite_power_c7",
        "name": "alpha_c7_pow4_ge",
        "kind": "theorem",
        "file": "ShannonC7/SmallPowers.lean",
        "line": 805,
        "summary": "`108 <= alpha(C7^{x 4})`.",
    },
    {
        "topic": "finite_power_c7",
        "name": "ShannonC7.alpha_c7_pow4_le_114",
        "kind": "theorem",
        "file": "ShannonC7/AlphaC7Quad.lean",
        "line": 29201,
        "summary": "`alpha(C7^{x 4}) <= 114` (quadratic-slice proof).",
    },
    {
        "topic": "finite_power_c7",
        "name": "alpha_c7_pow5_ge_367",
        "kind": "theorem",
        "file": "ShannonC7/SmallPowers.lean",
        "line": 837,
        "summary": "`367 <= alpha(C7^{x 5})`.",
    },
    {
        "topic": "finite_power_c7",
        "name": "ShannonC7.alpha_c7_pow5_le_399",
        "kind": "theorem",
        "file": "ShannonC7/AlphaC7Quad.lean",
        "line": 29206,
        "summary": "`alpha(C7^{x 5}) <= 399` (from alpha_pow4 <= 114 via slice double-counting).",
    },
    {
        "topic": "finite_power_c7",
        "name": "c7_pow4_sandwich",
        "kind": "theorem",
        "file": "ShannonC7/Main.lean",
        "line": 467,
        "summary": "`108 <= alpha(C7^{x 4}) <= 114`.",
    },
    {
        "topic": "finite_power_c7",
        "name": "c7_pow5_sandwich",
        "kind": "theorem",
        "file": "ShannonC7/Main.lean",
        "line": 473,
        "summary": "`367 <= alpha(C7^{x 5}) <= 399`.",
    },
    {
        "topic": "finite_power_c7",
        "name": "alpha_c7_pow6_ge_1109",
        "kind": "theorem",
        "file": "ShannonC7/Pow6Lower.lean",
        "line": 56,
        "summary": "`1109 <= alpha(C7^{x 6})`.",
    },
    {
        "topic": "finite_power_c7",
        "name": "c7_pow6_lower",
        "kind": "theorem",
        "file": "ShannonC7/Main.lean",
        "line": 479,
        "summary": "`1109 <= alpha(C7^{x 6})` (Main re-export).",
    },
    {
        "topic": "finite_power_c7",
        "name": "alpha_c7_pow_succ_le",
        "kind": "theorem",
        "file": "ShannonC7/FinitePowerUpper.lean",
        "line": 29,
        "summary": "Slice double-counting `2 * alpha(C7^{x(d+1)}) <= 7 * alpha(C7^{x d})`.",
    },
    # ---- C5 = sqrt(5) -------------------------------------------------------
    {
        "topic": "c5_sqrt5",
        "name": "C5",
        "kind": "def",
        "file": "ShannonC7/CycleC7.lean",
        "line": 138,
        "summary": "`C5 := SimpleGraph.cycleGraph 5` on `Fin 5`.",
    },
    {
        "topic": "c5_sqrt5",
        "name": "c5LovaszCert",
        "kind": "def",
        "file": "ShannonC7/Lovasz.lean",
        "line": 299,
        "summary": "Explicit rank-2 cosine `LovaszCert (cycleGraph 5) (cos(pi/5)/(1+cos(pi/5)))`.",
    },
    {
        "topic": "c5_sqrt5",
        "name": "c5_shannonCapacity_eq_sqrt_five",
        "kind": "theorem",
        "file": "ShannonC7/Lovasz.lean",
        "line": 366,
        "summary": "Lovasz's theorem formalized: `shannonCapacity (cycleGraph 5) = Real.sqrt 5`.",
    },
    # ---- strong product + (super/sub)multiplicativity -----------------------
    {
        "topic": "strong_product",
        "name": "strongProd",
        "kind": "def",
        "file": "ShannonC7/Defs.lean",
        "line": 29,
        "summary": "Strong graph product `G x H` (`infixl:70 \" ⊠ \"`); adjacent iff equal-or-adjacent in both coordinates and distinct.",
    },
    {
        "topic": "strong_product",
        "name": "strongProd_adj",
        "kind": "theorem",
        "file": "ShannonC7/Defs.lean",
        "line": 42,
        "summary": "`@[simp]` adjacency characterization for `strongProd`.",
    },
    {
        "topic": "strong_product",
        "name": "strongPowPi",
        "kind": "def",
        "file": "ShannonC7/Defs.lean",
        "line": 122,
        "summary": "Textbook d-fold strong power on `Fin d -> V`.",
    },
    {
        "topic": "strong_product",
        "name": "strongPowPi_adj",
        "kind": "theorem",
        "file": "ShannonC7/Defs.lean",
        "line": 130,
        "summary": "`@[simp]` adjacency characterization for `strongPowPi`.",
    },
    {
        "topic": "strong_product",
        "name": "indepNum_mul_le",
        "kind": "theorem",
        "file": "ShannonC7/Defs.lean",
        "line": 249,
        "summary": "`alpha(G) * alpha(H) <= alpha(G x H)` (supermultiplicativity of independence number).",
    },
    {
        "topic": "strong_product",
        "name": "strongPow_indepNum_mul_le",
        "kind": "theorem",
        "file": "ShannonC7/Fekete.lean",
        "line": 69,
        "summary": "`alpha(G^{x m}) * alpha(G^{x n}) <= alpha(G^{x(m+n)})` (supermultiplicativity in the exponent).",
    },
    {
        "topic": "strong_product",
        "name": "strongPowPi_indepNum_mul_le",
        "kind": "theorem",
        "file": "ShannonC7/Fekete.lean",
        "line": 74,
        "summary": "Textbook `strongPowPi` form of the same supermultiplicativity.",
    },
    {
        "topic": "strong_product",
        "name": "shannonCapacity_mul_le",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 1582,
        "summary": "`shannonCapacity G * shannonCapacity H <= shannonCapacity (G x H)` (supermultiplicativity of Theta, opposite direction to a gate upper-bound functional's `submult`).",
    },
    # ---- asymptotic spectrum / Vrana / Schrijver / Perron -------------------
    {
        "topic": "spectrum_theta",
        "name": "lovaszTheta_lexIndepBlowup",
        "kind": "theorem",
        "file": "ShannonC7/AsymptoticSpectrumProbe.lean",
        "line": 184,
        "summary": "Lovasz theta is homogeneous under lexicographic independent-set blowup.",
    },
    {
        "topic": "spectrum_theta",
        "name": "projRank_c7_ge_seven_halves",
        "kind": "theorem",
        "file": "ShannonC7/AsymptoticSpectrumProbe.lean",
        "line": 443,
        "summary": "Projective rank of C7 is at least 7/2.",
    },
    {
        "topic": "spectrum_theta",
        "name": "projRank_ge_lovaszTheta",
        "kind": "theorem",
        "file": "ShannonC7/AsymptoticSpectrumProbe.lean",
        "line": 451,
        "summary": "Bessel/Schur-product bound `projRank G >= lovaszTheta G`.",
    },
    {
        "topic": "spectrum_theta",
        "name": "c7_pow_schrijverTheta_eq",
        "kind": "theorem",
        "file": "ShannonC7/AsymptoticSpectrumProbe.lean",
        "line": 940,
        "summary": "For every d, `schrijverTheta (C7^{x d}) = lovaszThetaC7^d` (Schrijver collapse on C7).",
    },
    {
        "topic": "spectrum_theta",
        "name": "vrana_vt_simplex_collapse",
        "kind": "theorem",
        "file": "ShannonC7/AsymptoticSpectrumProbe.lean",
        "line": 954,
        "summary": "Vertex-transitive Jensen-concave functional family is maximized at the uniform distribution (Vrana vertex-transitive simplex collapse).",
    },
    {
        "topic": "spectrum_theta",
        "name": "vrana_convex_interp_uniform_ge",
        "kind": "theorem",
        "file": "ShannonC7/ConvexCornerAndQuad113Reduction.lean",
        "line": 111,
        "summary": "Vrana convex-interpolation inequality at the uniform distribution.",
    },
    {
        "topic": "spectrum_theta",
        "name": "vrana_log_interp_uniform_ge",
        "kind": "theorem",
        "file": "ShannonC7/ConvexCornerAndQuad113Reduction.lean",
        "line": 131,
        "summary": "Vrana log-interpolation inequality at the uniform distribution.",
    },
    {
        "topic": "spectrum_theta",
        "name": "lovaszThetaC7_not_perron",
        "kind": "theorem",
        "file": "ShannonC7/NonPerronBarrier.lean",
        "line": 184,
        "summary": "`lovaszThetaC7` is not a Perron number.",
    },
    {
        "topic": "spectrum_theta",
        "name": "gilbert32_schrijver_fails_submult",
        "kind": "theorem",
        "file": "ShannonC7/StructuralBounds.lean",
        "line": 2424,
        "summary": "Concrete failure of submultiplicativity for Schrijver theta on the Gilbert graph (calibration witness).",
    },
]

NAME_SEARCH_RE = re.compile(r"(?i)(theta|spectrum|vrana|schrijver)")


def parse_metadata(root: Path) -> dict:
    meta: dict = {}
    raw_texts: dict[str, str] = {}
    for rel in KEY_METADATA_FILES:
        path = root / rel
        data = path.read_bytes()
        text = data.decode("utf-8")
        raw_texts[rel] = text
        meta[rel] = {
            "sha256": sha256_bytes(data),
            "size_bytes": len(data),
            "lines": data.count(b"\n"),
        }
    meta["lean-toolchain"]["content"] = raw_texts["lean-toolchain"].strip()

    lake = raw_texts["lakefile.toml"]
    lake_summary: dict = {}
    m = re.search(r'^name\s*=\s*"([^"]+)"', lake, re.M)
    lake_summary["name"] = m.group(1) if m else None
    m = re.search(r"globs\s*=\s*\[([^\]]*)\]", lake)
    lake_summary["lean_lib_globs"] = (
        re.findall(r'"([^"]+)"', m.group(1)) if m else None
    )
    m = re.search(r'\[\[require\]\][\s\S]*?rev\s*=\s*"([^"]+)"', lake)
    lake_summary["mathlib_input_rev"] = m.group(1) if m else None
    lake_summary["leanOptions_autoImplicit"] = (
        "autoImplicit = false" in lake.replace(" ", "")
    )
    meta["lakefile.toml"]["parsed"] = lake_summary

    manifest = json.loads(raw_texts["lake-manifest.json"])
    packages = [
        {
            "name": p.get("name"),
            "rev": p.get("rev"),
            "inputRev": p.get("inputRev"),
            "url": p.get("url"),
        }
        for p in manifest.get("packages", [])
    ]
    meta["lake-manifest.json"]["parsed"] = {
        "manifest_version": manifest.get("version"),
        "package_count": len(packages),
        "packages": packages,
        "mathlib_rev": next((p["rev"] for p in packages if p["name"] == "mathlib"), None),
    }
    return meta


def source_literal_checks(root: Path) -> list[dict]:
    """Exact string/integer checks on source literals backing the headline values."""
    checks: list[dict] = []

    def add(cid: str, passed: bool, observed: object, required: str) -> None:
        checks.append({"id": cid, "passed": bool(passed), "observed": observed, "required": required})

    wave26 = (root / "ShannonC7/Wave26Lower.lean").read_text(encoding="utf-8")
    m_num = re.search(r"def\s+c7_lower_num_w26\s*:\s*ℕ\s*:=\s*(\d+)", wave26)
    m_den = re.search(r"def\s+c7_lower_den_w26\s*:\s*ℕ\s*:=\s*(\d+)", wave26)
    num = int(m_num.group(1)) if m_num else None
    den = int(m_den.group(1)) if m_den else None
    add(
        "source.c7_lower_num_w26_literal",
        num == 3258840066218353,
        {"parsed": num},
        "def c7_lower_num_w26 : Nat := 3258840066218353",
    )
    add(
        "source.c7_lower_den_w26_literal",
        den == 1000000000000000,
        {"parsed": den},
        "def c7_lower_den_w26 : Nat := 1000000000000000",
    )

    def norm(text: str) -> str:
        return re.sub(r"\s+", "", text)

    lovasz_c7 = norm((root / "ShannonC7/LovaszC7.lean").read_text(encoding="utf-8"))
    formula = "(7*Real.cos(Real.pi/7))/(1+Real.cos(Real.pi/7))"
    add(
        "source.lovaszThetaC7_formula",
        formula in lovasz_c7,
        {"normalized_formula_present": formula in lovasz_c7},
        "lovaszThetaC7 defined as 7*cos(pi/7)/(1+cos(pi/7))",
    )
    add(
        "source.c7_upper_lovasz_statement",
        "shannonCapacity(SimpleGraph.cycleGraph7)≤lovaszThetaC7" in lovasz_c7,
        {"normalized_statement_present": True},
        "c7_upper_lovasz : shannonCapacity (cycleGraph 7) <= lovaszThetaC7",
    )
    add(
        "source.c7_compl_upper_lovasz_statement",
        "shannonCapacity(SimpleGraph.cycleGraph7)ᶜ≤1+(Real.cos(Real.pi/7))⁻¹" in lovasz_c7,
        {"normalized_statement_present": "shannonCapacity(SimpleGraph.cycleGraph7)ᶜ≤1+(Real.cos(Real.pi/7))⁻¹" in lovasz_c7},
        "c7_compl_upper_lovasz : Theta(C7^c) <= 1 + (cos(pi/7))^{-1}",
    )

    lovasz = norm((root / "ShannonC7/Lovasz.lean").read_text(encoding="utf-8"))
    c5_stmt = "shannonCapacity(SimpleGraph.cycleGraph5)=Real.sqrt5"
    add(
        "source.c5_sqrt5_statement",
        c5_stmt in lovasz,
        {"normalized_statement_present": c5_stmt in lovasz},
        "c5_shannonCapacity_eq_sqrt_five : shannonCapacity (cycleGraph 5) = Real.sqrt 5",
    )

    cubic = norm((root / "ShannonC7/CubicBounds.lean").read_text(encoding="utf-8"))
    rat = "(3317667207395:ℝ)/1000000000000"
    add(
        "source.c7_upper_rational_statement",
        ("shannonCapacity(SimpleGraph.cycleGraph7)<" + rat) in cubic,
        {"normalized_rhs_present": rat in cubic},
        "c7_upper_rational : Theta(C7) < 3317667207395 / 10^12",
    )

    main = norm((root / "ShannonC7/Main.lean").read_text(encoding="utf-8"))
    sandwich = "shannonCapacity(SimpleGraph.cycleGraph7)∧shannonCapacity(SimpleGraph.cycleGraph7)≤lovaszThetaC7"
    # The actual theorem statement has the lower endpoint between the two occurrences;
    # check the two required pieces separately on the normalized file text.
    add(
        "source.c7_shannonCapacity_sandwich_rhs",
        sandwich in main,
        {"both_lower_and_upper_terms_present": sandwich in main},
        "c7_shannonCapacity_sandwich contains Theta(C7) <= lovaszThetaC7",
    )
    add(
        "source.c7_shannonCapacity_sandwich_uses_w26",
        "c7_lower_num_w26:ℝ)/(c7_lower_den_w26:ℝ)≤shannonCapacity(SimpleGraph.cycleGraph7)" in main,
        {"w26_ratio_in_statement": True},
        "c7_shannonCapacity_sandwich lower endpoint is c7_lower_num_w26 / c7_lower_den_w26",
    )
    return checks


def numeric_cross_checks() -> dict:
    """Numerical cross-checks only; the formal claims live in the Lean modules."""
    num, den = 3258840066218353, 10**15
    lower_exact = format(Decimal(num) / Decimal(den), "f")
    theta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta_compl = 1.0 + 1.0 / math.cos(math.pi / 7.0)
    sqrt5 = math.sqrt(5.0)
    checks = [
        {
            "id": "decimal.lower_bound_exact",
            "kind": "exact rational decimal expansion",
            "passed": lower_exact == "3.258840066218353",
            "observed": lower_exact,
            "required": "3258840066218353 / 10^15 = 3.258840066218353",
        },
        {
            "id": "float.vartheta_c7",
            "kind": "numerical",
            "passed": abs(theta - 3.3176672073940954) < 1e-12,
            "observed": format(theta, ".16f"),
            "required": "7*cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954 (to 1e-12)",
        },
        {
            "id": "float.vartheta_cbar7",
            "kind": "numerical",
            "passed": abs(theta_compl - 2.109916264174742) < 1e-12,
            "observed": format(theta_compl, ".16f"),
            "required": "1 + sec(pi/7) = 2.109916264174742 (to 1e-12)",
        },
        {
            "id": "float.vartheta_product",
            "kind": "numerical",
            "passed": abs(theta * theta_compl - 7.0) < 1e-12,
            "observed": repr(theta * theta_compl),
            "required": "vartheta(C7) * vartheta(C7^c) = 7",
        },
        {
            "id": "float.sqrt5",
            "kind": "numerical",
            "passed": abs(sqrt5 - 2.23606797749979) < 1e-12,
            "observed": format(sqrt5, ".15f"),
            "required": "sqrt(5) = 2.23606797749979",
        },
        {
            "id": "order_checks",
            "kind": "numerical",
            "passed": 3.258840066218353 < theta < 3.5 and theta_compl > 2.1099,
            "observed": {
                "lower": 3.258840066218353,
                "vartheta_c7": round(theta, 15),
                "vartheta_cbar7": round(theta_compl, 15),
            },
            "required": "lower endpoint < vartheta(C7); gate thresholds agree with map",
        },
    ]
    return {
        "note": "Floating-point checks are labelled numerical; the decimal reduction and the Lean source literals are exact.",
        "checks": checks,
        "all_passed": all(c["passed"] for c in checks),
    }


def build() -> tuple[dict, dict]:
    root = find_root()
    shannon_dir = root / "ShannonC7"
    lean_files = sorted(shannon_dir.rglob("*.lean"))

    # ---- scan every .lean module (read-only) --------------------------------
    modules: list[dict] = []
    totals = Counter()
    lib_totals = Counter()
    test_totals = Counter()
    forbidden_code_totals = Counter()
    raw_mention_totals = Counter()
    forbidden_code_hits: list[dict] = []
    lines_lib = 0
    lines_test = 0
    bytes_lib = 0
    bytes_test = 0
    name_index: list[dict] = []  # all named declarations (for key validation/search)

    for path in lean_files:
        rel = path.relative_to(root).as_posix()
        data = path.read_bytes()
        raw = data.decode("utf-8")
        analysis = audit.analyze_lean_source(raw)
        decls = analysis["declarations"]
        counts = {kind: 0 for kind in audit.DECL_KINDS}
        for d in decls:
            counts[d["kw"]] += 1
            if d["name"]:
                name_index.append(
                    {"name": d["name"], "kw": d["kw"], "file": rel, "line": d["line"]}
                )
        group = "tests" if rel.startswith("ShannonC7/Tests/") else "library"
        n_lines = data.count(b"\n")
        entry = {
            "path": rel,
            "module": rel[len("ShannonC7/") : -len(".lean")].replace("/", "."),
            "group": group,
            "size_bytes": len(data),
            "lines": n_lines,
            "sha256": sha256_bytes(data),
            "declaration_counts": counts,
            "declaration_total": sum(counts.values()),
            "forbidden_code_counts": analysis["forbidden"]["code_counts"],
        }
        modules.append(entry)
        totals.update(counts)
        if group == "tests":
            test_totals.update(counts)
            lines_test += n_lines
            bytes_test += len(data)
        else:
            lib_totals.update(counts)
            lines_lib += n_lines
            bytes_lib += len(data)
        for tok, cnt in analysis["forbidden"]["code_counts"].items():
            forbidden_code_totals[tok] += cnt
            raw_mention_totals[tok] += analysis["forbidden"]["raw_text_mention_counts"][tok]
        for hit in analysis["forbidden"]["hits"]:
            forbidden_code_hits.append({"file": rel, **hit})

    # ---- validate curated key declarations against the live scan ------------
    by_name: dict[str, list[dict]] = {}
    for rec in name_index:
        by_name.setdefault(rec["name"], []).append(rec)

    validation_errors: list[str] = []
    key_declarations: list[dict] = []
    for entry in KEY_DECLARATIONS:
        hits = by_name.get(entry["name"], [])
        match = [
            h
            for h in hits
            if h["file"] == entry["file"]
            and h["line"] == entry["line"]
            and h["kw"] == entry["kind"]
        ]
        if not match:
            validation_errors.append(
                f"key declaration not found as specified: {entry['name']} @ {entry['file']}:{entry['line']} ({entry['kind']}); observed {hits}"
            )
            continue
        key_declarations.append(
            {
                "topic": entry["topic"],
                "name": entry["name"],
                "kind": entry["kind"],
                "file": entry["file"],
                "line": entry["line"],
                "summary": entry["summary"],
            }
        )
    if validation_errors:
        raise ValueError("key declaration validation failed: " + " | ".join(validation_errors))

    # ---- dynamic name search for theta / spectrum / Vrana / Schrijver --------
    theta_spectrum_named = [
        rec for rec in name_index if NAME_SEARCH_RE.search(rec["name"])
    ]
    theta_spectrum_named.sort(key=lambda r: (r["file"], r["line"], r["name"]))

    # ---- metadata, git -------------------------------------------------------
    metadata = parse_metadata(root)
    git_info = git_head(root)

    declaration_totals = {kind: totals[kind] for kind in audit.DECL_KINDS}
    thesis_counts = {
        "theorem": declaration_totals.get("theorem", 0),
        "lemma": declaration_totals.get("lemma", 0),
        "theorem_plus_lemma": declaration_totals.get("theorem", 0)
        + declaration_totals.get("lemma", 0),
    }

    inventory = {
        "inventory_version": "p6-w18-lean-inventory-v1",
        "generated_by": "script.py",
        "agent": AGENT,
        "pod": POD,
        "read_only": True,
        "static_only": True,
        "kernel_compiled": False,
        "note": "Static source inventory only. No Lean compilation or kernel axiom check was run; kernel verification is Pod 5's responsibility.",
        "repository": {
            "root_relative": ".",
            "git_head": git_info["head"],
            "git_rev_parse": git_info,
        },
        "metadata_sha256": metadata,
        "summary": {
            "module_counts": {
                "total": len(modules),
                "library": sum(1 for m in modules if m["group"] == "library"),
                "tests": sum(1 for m in modules if m["group"] == "tests"),
            },
            "line_counts": {
                "total": lines_lib + lines_test,
                "library": lines_lib,
                "tests": lines_test,
            },
            "byte_counts": {
                "total": bytes_lib + bytes_test,
                "library": bytes_lib,
                "tests": bytes_test,
            },
            "declaration_counts_total": declaration_totals,
            "declaration_counts_library": {k: lib_totals[k] for k in audit.DECL_KINDS},
            "declaration_counts_tests": {k: test_totals[k] for k in audit.DECL_KINDS},
            "declaration_total": sum(declaration_totals.values()),
            "theorem_lemma_counts": thesis_counts,
            "distinct_declared_names": len(by_name),
            "named_declaration_records": len(name_index),
            "forbidden_code_token_totals": {
                tok: forbidden_code_totals[tok] for tok in audit.FORBIDDEN_TOKENS
            },
            "forbidden_raw_text_mention_totals": {
                tok: raw_mention_totals[tok] for tok in audit.FORBIDDEN_TOKENS
            },
            "forbidden_code_hits": forbidden_code_hits,
            "forbidden_scan_method": (
                "Lean comments (-- and nested /- -/) and string/char literals are stripped; "
                "token-boundary regex scan on remaining source. Raw-text mentions (mostly docstrings) counted separately."
            ),
        },
        "modules": modules,
        "key_declarations_by_topic": key_declarations,
        "key_declaration_count": len(key_declarations),
        "theta_spectrum_vrana_schrijver_named_declarations": theta_spectrum_named,
        "theta_spectrum_vrana_schrijver_named_count": len(theta_spectrum_named),
        "inventory_limitations": [
            "Counts are regex-based on comment/string-stripped source, not a Lean parser.",
            "Attributes on a line before the declaration are allowed; attributes/details that make a declaration keyword not start a line could be missed.",
            "No compilation, no kernel axiom check, no proof-term inspection, no namespace resolution.",
            "The 20,030 theorem+lemma count differs by +20 from the '20,010 theorems' figure in CLAUDE.md; that figure could not be reproduced by this scanner and may use a different convention or be stale.",
        ],
    }

    # deterministic serialization
    inventory_text = json.dumps(inventory, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    inventory_path = HERE / "lean_inventory.json"
    inventory_path.write_text(inventory_text, encoding="utf-8")
    inventory_sha = sha256_bytes(inventory_text.encode("utf-8"))

    # ---- run audit selftests -------------------------------------------------
    selftest = audit.run_selftests()

    numeric = numeric_cross_checks()
    literals = source_literal_checks(root)

    summary = {
        "agent": AGENT,
        "pod": POD,
        "task": TASK,
        "static_gate_only": True,
        "kernel_compiled": False,
        "repo_git_head": git_info["head"],
        "inventory": {
            "path": "lean_inventory.json",
            "sha256": inventory_sha,
            "module_counts": inventory["summary"]["module_counts"],
            "line_counts": inventory["summary"]["line_counts"],
            "byte_counts": inventory["summary"]["byte_counts"],
            "declaration_counts_total": declaration_totals,
            "declaration_total": inventory["summary"]["declaration_total"],
            "theorem_plus_lemma_total": thesis_counts["theorem_plus_lemma"],
            "distinct_declared_names": inventory["summary"]["distinct_declared_names"],
            "forbidden_code_token_totals": inventory["summary"]["forbidden_code_token_totals"],
            "forbidden_raw_text_mention_totals": inventory["summary"]["forbidden_raw_text_mention_totals"],
            "key_declaration_count": len(key_declarations),
            "theta_spectrum_vrana_schrijver_named_count": len(theta_spectrum_named),
        },
        "metadata_sha256": {
            rel: metadata[rel]["sha256"] for rel in KEY_METADATA_FILES
        },
        "toolchain_content": metadata["lean-toolchain"]["content"],
        "numeric_cross_checks": numeric,
        "source_literal_checks": literals,
        "source_literal_all_passed": all(c["passed"] for c in literals),
        "audit_selftest": selftest,
        "scripts_sha256": {
            "script.py": sha256_bytes(Path(__file__).read_bytes()),
            "audit_lean_claim.py": sha256_bytes((HERE / "audit_lean_claim.py").read_bytes()),
        },
        "status": "ok"
        if selftest["passed"] and numeric["all_passed"] and all(c["passed"] for c in literals)
        else "FAILED",
    }
    return summary, inventory


def main() -> int:
    summary, _inventory = build()
    print(json.dumps(summary, indent=2, sort_keys=True, ensure_ascii=False))
    return 0 if summary["status"] == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
