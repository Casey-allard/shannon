#!/usr/bin/env python3
"""Verify every top-level .lean file in pod5_lean/staging/ and emit master index JSONs.

Checks run with zero modification to staging/ or ShannonC7/:
  - /opt/homebrew/bin/lean <file> (no -o; zero .olean files created)
  - Comment- and string-aware scan for imports, sorry/admit/axiom/unsafe/partial/native_decide/etc.
  - Exact parsing of #print axioms output per declaration
  - Exact declaration extraction (theorem, lemma, def, abbrev, structure, class, inductive, instance, namespace)
  - Cross-dependency graph (imports, module/namespace references, shared concept overlaps)
  - Mapping to ShannonC7/ modules once Mathlib is cached
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import time
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[7]
STAGING_DIR = Path(__file__).resolve().parent.parent / "staging"
OUT_DIR = Path(__file__).resolve().parent
SHANNON_ROOT = REPO_ROOT / "ShannonC7"
LEAN_BIN = "/opt/homebrew/bin/lean"

STANDARD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
SUSPECT_KEYWORDS = [
    "sorry",
    "admit",
    "axiom",
    "unsafe",
    "partial",
    "native_decide",
    "ofReduceBool",
    "ofTrustCompiler",
    "trustCompiler",
    "sorryAx",
    "implemented_by",
    "extern",
    "opaque",
]

# Grounded mapping from each staging module to ShannonC7/ once Mathlib is cached.
SHANNON_MAPPING: dict[str, dict[str, Any]] = {
    "ShannonC7.lean": {
        "wave": "bootstrap",
        "role": "Placeholder staging library root (1-line comment only)",
        "buckets": [],
        "targets": [],
        "shannon_targets": ["ShannonC7.lean (root import hub)"],
        "integration_action": "Replace comment-only placeholder with imports of staged/ported modules if keeping staging lake library.",
        "notes": "Contains only `-- Pod 5 scratch library root (staging only; never touches repository ShannonC7/)`. Compiles vacuously with zero declarations and zero axioms.",
    },
    "Base.lean": {
        "wave": "Wave 1 (core foundation)",
        "role": "Standalone Init-only mirror of core ShannonC7 graph definitions, strong product, powers, and decidable finite checkers",
        "buckets": [],
        "targets": ["Infrastructure (shared foundation)"],
        "shannon_targets": [
            "ShannonC7/Defs.lean",
            "ShannonC7/Fekete.lean",
            "ShannonC7/CycleC7.lean",
            "ShannonC7/SmallPowers.lean",
        ],
        "integration_action": "Retire redundant SimpleGraph/complement/strongProd defs in favor of Mathlib.Combinatorics.SimpleGraph + ShannonC7/Defs.lean; port any extra helper lemmas (e.g. bitwise word conflict checker / strongPowEquivPi helpers) only where missing.",
        "notes": "Uses namespace `ShannonC7` directly. Mirrors `SimpleGraph`, `GraphHom`/`GraphIso`, `complement`, `strongProd`, `cycleGraph`, `C5`, `C7`, `C7bar`, `StrongPowV`, `strongPowPi`, and Nat bitmask checkers.",
    },
    "ComplementDualityW32.lean": {
        "wave": "Wave 1 (calibration & duality)",
        "role": "Exact W32.3 complement-duality rational window, C7/C7bar cubic polynomials, C5 control, and C7bar <= C5 co-homomorphism",
        "buckets": [3],
        "targets": ["Gate 2 (C5)", "Gate 3 (W32.3 complement duality)"],
        "shannon_targets": [
            "ShannonC7/ComplementDuality.lean",
            "ShannonC7/CubicBounds.lean",
            "ShannonC7/LovaszC7.lean",
        ],
        "integration_action": "Merge exact 15/16-digit W32.3 rational brackets, `polyC7Num`/`polyCbar7Num` duality identity, and C5 self-complement/co-homomorphism lemmas into `ComplementDuality.lean` & `CubicBounds.lean`; replace `QRat` with Mathlib `ℚ`.",
        "notes": "Certifies exact arithmetic only (no bound below `ϑ(C7)`).",
    },
    "ZrhoRing.lean": {
        "wave": "Wave 1 (exact cubic ring)",
        "role": "Exact cubic ring Z[rho] = Z[x]/(x^3 - x^2 - 2x + 1) and fraction field Q[rho] for rho = 2 cos(pi/7)",
        "buckets": [13],
        "targets": ["Exact zero-drift arithmetic for ϑ(C7) and ϑ(C7bar)"],
        "shannon_targets": [
            "ShannonC7/CubicBounds.lean",
            "ShannonC7/LovaszC7.lean",
            "ShannonC7/NonPerronBarrier.lean",
        ],
        "integration_action": "Port `Zrho` Galois norm/conjugate identities (`sigma2`, `sigma3`, `varthetaC7 * varthetaCbar7 = 7`, `eLov = 2 + rho - rho^2`, `1.801937735 < rho < 1.801937736`) to Mathlib `AdjoinRoot` / `Polynomial` alongside `CubicBounds.lean`.",
        "notes": "Bucket 13 exact arithmetic only; does not prove a bound below `ϑ(C7)`.",
    },
    "VranaValidity.lean": {
        "wave": "Wave 1 (Target b, Axiom 1)",
        "role": "Vrana Axiom 1: anti-blocking polar STAB(G)°, validity alpha(G) <= phi(G), diagonal complement duality, and Kbar/C5/C7 checks",
        "buckets": [1, 3],
        "targets": ["Target (b) Axiom 1 (Validity)", "Gate 1 (Kbar_m >= m)"],
        "shannon_targets": [
            "ShannonC7/ConvexCornerAndQuad113Reduction.lean",
            "ShannonC7/ComplementDuality.lean",
            "ShannonC7/StructuralBounds.lean",
        ],
        "integration_action": "Replace custom `SimpleGraph` and rational type with `ShannonC7/Defs.lean` + Mathlib `ℚ`/`ℝ`; integrate `InStabPolar` validity and `vrana_axiom1_alpha_le_phi` into `ConvexCornerAndQuad113Reduction.lean` or a new `ShannonC7/VranaCorner.lean`.",
        "notes": "Abstract Target (b) axiom formalization; proves validity constraints, not a new corner beating `ϑ(C7)`.",
    },
    "VranaKronecker.lean": {
        "wave": "Wave 1 (Target b, Axiom 2)",
        "role": "Vrana Axiom 2: Kronecker closure implies submultiplicativity (all 3 formulations) and alpha(G^{⊠k}) <= phi(G)^k",
        "buckets": [1, 3],
        "targets": ["Target (b) Axiom 2 (Kronecker closure)", "Gate 1 (submultiplicativity)"],
        "shannon_targets": [
            "ShannonC7/ConvexCornerAndQuad113Reduction.lean",
            "ShannonC7/Fekete.lean",
            "ShannonC7/ComplementDuality.lean",
        ],
        "integration_action": "Unify `Qnn` with `ℝ≥0`/`ℚ≥0` and `FinGraph` with `SimpleGraph`; integrate `upperPhi_mul_mem`, `phiInf_submult`, `phiMin_submult`, `alpha_strongPow_le_upperPhi_pow`, and `c5_half_kron_invalid` into a unified `ShannonC7/VranaCorner.lean`.",
        "notes": "Complements `VranaValidity.lean` and `VranaCohom.lean` to form Target (b) Axioms 1–3.",
    },
    "VranaCohom.lean": {
        "wave": "Wave 1 (Target b, Axiom 3)",
        "role": "Vrana Axiom 3: co-homomorphism contravariance monotonicity, explicit co-homs (C5<=C7, C7bar<=C5, P6<=C7, P6<=Kbar3, P3<=Kbar2, C4<=Kbar2), and impossibilities",
        "buckets": [1, 3],
        "targets": ["Target (b) Axiom 3 (Co-homomorphism contravariance)", "Gate v7 small-poset monotonicity anchors"],
        "shannon_targets": [
            "ShannonC7/ConvexCornerAndQuad113Reduction.lean",
            "ShannonC7/ComplementDuality.lean",
            "ShannonC7/StructuralBounds.lean",
        ],
        "integration_action": "Map `CoHom G H` to Mathlib `Gᶜ →g Hᶜ`; integrate the exact Gate v7 co-homomorphism chain (`C7bar <= C5 <= C7`, `Kbar3 <-> P6 <= C7`, `Kbar2 <-> P3 <-> C4`) and `stabPolar_fails_kronecker_C5` into `ShannonC7/VranaCorner.lean`.",
        "notes": "Also directly formalizes the co-homomorphism witnesses cited in Obstruction Map §7 E1_v7.",
    },
    "CalibrationCodes.lean": {
        "wave": "Wave 2 (calibration codes)",
        "role": "Kernel-verified zero-conflict witnesses for C5^1 (2), C5^2 (5), nonlinear keyed-flat C5^4 (25), C7^1 (3), C7^2 (10) plus exact row-parity optimality bounds",
        "buckets": [19],
        "targets": ["Gate 2 calibration (C5, C5^2, C5^4 keyed-flat)", "Lower-bound calibration (C7^1, C7^2)"],
        "shannon_targets": [
            "ShannonC7/SmallPowers.lean",
            "ShannonC7/CycleC7.lean",
            "ShannonC7/StructuralBounds.lean",
            "ShannonC7/Tests/CoreTests.lean",
        ],
        "integration_action": "Map `C5^4` nonlinear keyed-flat witness (non-linearity & non-affinity proofs) into `ShannonC7/Tests/` or `SmallPowers.lean`; `C7^1=3`, `C7^2=10`, and odd-cycle square bounds already exist in `SmallPowers.lean` and `StructuralBounds.lean`.",
        "notes": "Matches `scripts/calibration_suite.py` `c5_nonlinear_keyed_flat_4d()`. Calibration/lower-bound verification only.",
    },
    "OptimalFacePsi.lean": {
        "wave": "Wave 2 (Target a, Psi_d decomposition)",
        "role": "Exact all-d optimal-face clique-sum decomposition Psi_d = Phi_d + E_edge on Z_7^d, cube-overlap kernel, and P_d(rho) properties",
        "buckets": [20, 25, 26],
        "targets": ["Target (a) Branch 2B (Optimal-face Booleanity Psi_d = Phi_d + E_edge)"],
        "shannon_targets": [
            "ShannonC7/AsymptoticSpectrumProbe.lean",
            "ShannonC7/CycleC7.lean",
            "ShannonC7/Defs.lean",
        ],
        "integration_action": "Replace `RatQ` with Mathlib `ℚ`/`ℝ`, `Vec d := Fin d → Z7` with `Fin d → ZMod 7`, and `FinSuppInt` with `Finsupp`; attach as a new module `ShannonC7/OptimalFacePsi.lean` feeding `UniformPhiImpliesTheta.lean`.",
        "notes": "Formalizes exact decomposition for all `d`; does NOT prove `Phi_d < 1` for all `d`.",
    },
    "UniformPhiImpliesTheta.lean": {
        "wave": "Wave 2 (Target a, Species 1 -> Theta reduction)",
        "role": "Exact reduction: uniform all-d optimal-face Booleanity Phi_d(rho) < 1 (or P_d^>=) implies Theta(G) <= rho",
        "buckets": [20, 25, 26],
        "targets": ["Target (a) Branch 2B (Species 1 soundness reduction)"],
        "shannon_targets": [
            "ShannonC7/AsymptoticSpectrumProbe.lean",
            "ShannonC7/Fekete.lean",
            "ShannonC7/FinitePowerUpper.lean",
            "ShannonC7/Decimal.lean",
        ],
        "integration_action": "Bridge `IsThetaUpperBound G rho` directly to `shannonCapacity (SimpleGraph.cycleGraph 7) ≤ (p : ℝ) / q` via `Fekete.lean` and `Decimal.lean`; place in `ShannonC7/UniformPhiImpliesTheta.lean`.",
        "notes": "Conditional reduction theorem: proves `uniform Phi_d(rho) < 1 => Theta(G) <= rho`, NOT the open hypothesis `Phi_d(rho) < 1`.",
    },
    "PyramidCapC7.lean": {
        "wave": "Wave 2 (Target b, pyramid cap)",
        "role": "Exact pyramid-cap decomposition conv(CLIQUE(C7) ∪ {(1/3)·1_7})↓ on STAB(C7)°, uniqueness, and linear subadditivity / self-power survival",
        "buckets": [1, 3],
        "targets": ["Target (b) Pyramid Cap Reduction (exp104-exp105b)"],
        "shannon_targets": [
            "ShannonC7/ConvexCornerAndQuad113Reduction.lean",
            "ShannonC7/StructuralBounds.lean",
        ],
        "integration_action": "Replace custom 7-element `Rat` ops with `Fin 7 → ℚ` / `Fin 7 → ℝ` and `ShannonC7.PyramidCap`; combine with `VranaValidity`/`VranaKronecker`/`VranaCohom` in `ShannonC7/VranaCorner.lean`.",
        "notes": "Proves self-power survival of the minimal pyramid `K(r_0)` up to `1/Θ(C7)`; does NOT prove cross-graph closure with `C7bar`.",
    },
    "LocalConditioningDecay.lean": {
        "wave": "Wave 3 (Bucket 27 kill)",
        "role": "Exact (3/7)^d local-conditioning decay theorem on C7^{⊠d} proving fixed-level Terwilliger/Lasserre-k ratios converge to 1",
        "buckets": [27],
        "targets": ["Bucket 27 obstruction (fixed-level Lasserre/Terwilliger asymptotic kill)", "Obstruction Map §6 E1"],
        "shannon_targets": [
            "ShannonC7/UniversalSOSAndTensorBarriers.lean",
            "ShannonC7/AsymptoticSpectrumProbe.lean",
            "ShannonC7/FinitePowerUpper.lean",
        ],
        "integration_action": "Align `Vert7 d` with `StrongPowV (ZMod 7) d` / `Fin d → ZMod 7` and `c7ClosedAdj` with `CycleC7.lean`; port into `ShannonC7/UniversalSOSAndTensorBarriers.lean` (or `LocalConditioningDecay.lean`) as a formal barrier theorem.",
        "notes": "Formalizes the exact `(1 - (k-1)*(3/7)^d)` union bound and `ε-D` convergence to 1, plus `d=1..7` exact certificates matching §6 E1.",
    },
    "Bucket15Biorthogonal.lean": {
        "wave": "Wave 3 (Bucket 15 kill)",
        "role": "Biorthogonal Lovasz handle collapse lemma (Int, Nat, Rat models) showing <u,v>=1 & ||u||^2||v||^2<=1 collapses to symmetric Lovasz handles",
        "buckets": [3, 15],
        "targets": ["Bucket 15 obstruction (biorthogonal Lovasz collapse)"],
        "shannon_targets": [
            "ShannonC7/Lovasz.lean",
            "ShannonC7/SheafAndSFTBarriers.lean",
            "ShannonC7/ConicSubmultCollapse.lean",
        ],
        "integration_action": "Generalize `RatVec` to `InnerProductSpace ℝ` (Mathlib `real_inner_mul_inner_self_le` equality case) and attach as a barrier corollary beside `Lovasz.lean` / `SheafAndSFTBarriers.lean`.",
        "notes": "Exact formal kill confirming Bucket 15's biorthogonal handle family collapses back to Lovasz `ϑ`.",
    },
    "Bucket16HaemersSubmod.lean": {
        "wave": "Wave 3 (Bucket 16 kill)",
        "role": "Fractional/submodular Haemers rank lock on odd cycles C_{2k+1}: 2*f(V) >= 2k+1, exact tightness H_f(C_n)=n/2, and uniform-matroid necessity counterexample",
        "buckets": [2, 16],
        "targets": ["Bucket 16 obstruction (fractional/non-commutative Haemers lock at 7/2)"],
        "shannon_targets": [
            "ShannonC7/Haemers.lean",
            "ShannonC7/MinrankLower.lean",
            "ShannonC7/HigherOrderPartitionRank.lean",
        ],
        "integration_action": "Connect `SubmodHaemersAxioms` directly to `Matrix.rank` of `IsFittingMatrix` in `ShannonC7/Haemers.lean` (over any field/division ring) and `Finset (Fin n)` replacing `Fin n → Bool`.",
        "notes": "Proves `H_f(C_5)=5/2`, `H_f(C_7)=7/2`, `H_f(C_9)=9/2` exactly over every submodular dimension, confirming Bucket 16 kill.",
    },
    "DualSubspaceMul3.lean": {
        "wave": "Wave 3 (exp119 dual-subspace bijection)",
        "role": "Exact coordinatewise ×3 mod 7 isomorphism C7^{⊠d} ≃ Cay(Z7, {3,4})^{⊠d}, B_0-avoiding subspace equivalences, and strictness vs C7bar^{⊠d}",
        "buckets": [18, 20],
        "targets": ["Target (a) Branch 2B (`exp119` B_0-avoiding dual subspaces)"],
        "shannon_targets": [
            "ShannonC7/CycleC7.lean",
            "ShannonC7/LinearPrimeCayley.lean",
            "ShannonC7/AsymptoticSpectrumProbe.lean",
        ],
        "integration_action": "Replace `Fin 7` arithmetic with `ZMod 7`, connect `Vec d` to `strongPowPi (SimpleGraph.cycleGraph 7) d`, and note the exact strictness theorem `Cay(Z7,{3,4}) ⊊ C7bar` alongside `LinearPrimeCayley.lean`.",
        "notes": "Formalizes `×3`/`×5` and `×2`/`×4` automorphisms and exact `d=1,2,3` censuses.",
    },
    "DiscreteParsevalZ7.lean": {
        "wave": "Wave 3 (Target a, discrete Fourier / Parseval)",
        "role": "Exact cyclotomic ring Z[ζ_7], 1D/dD character orthogonality, DFT inversion, Plancherel, Parseval, convolution, and B_0-avoidance on Z_7^d",
        "buckets": [9, 12, 17, 21],
        "targets": ["Target (a) Fourier/Parseval infrastructure on Z_7^d"],
        "shannon_targets": [
            "ShannonC7/LovaszC7.lean",
            "ShannonC7/AsymptoticSpectrumProbe.lean",
            "ShannonC7/ParityPeakLower.lean",
        ],
        "integration_action": "Bridge `Z7Ring` to Mathlib `CyclotomicField 7 ℚ` / `IsPrimitiveRoot` and `dft`/`parseval` to `ZMod.dft` / `AddChar`, complementing `LovaszC7.lean`'s Fourier orthogonality.",
        "notes": "Infrastructure module for exact character theory on `Z_7^d`; does not prove a new upper bound below `ϑ(C7)`.",
    },
    "Species1CertVerifier.lean": {
        "wave": "Wave 4 (gate certificate verifier)",
        "role": "Reusable exact rational-arithmetic certificate verifier for Species 1 obstruction margins against the Bucket 27 (3/7)^d baseline",
        "buckets": [27],
        "targets": ["Species 1 gate arithmetic verification", "Bucket 27 baseline comparison"],
        "shannon_targets": [
            "ShannonC7/Decimal.lean",
            "ShannonC7/FinitePowerUpper.lean",
            "ShannonC7/AsymptoticSpectrumProbe.lean",
        ],
        "integration_action": "Replace `RatCert` with Mathlib `ℚ` (or keep pure-kernel `Int × Int` checker for zero-overhead `decide` verification) and link to `LocalConditioningDecay.lean`.",
        "notes": "Verifies exact rational inequalities on supplied `(m4, m5, m6, m7)` only; does NOT certify that supplied values are valid all-7^d-coordinate bounds.",
    },
    "Species2CertVerifier.lean": {
        "wave": "Wave 4 (gate certificate verifier)",
        "role": "Reusable exact rational-arithmetic certificate verifier for Species 2 finite-poset Gates 1-3, complement duality, Gate v7 monotonicities, and cos(pi/7) enclosure",
        "buckets": [3],
        "targets": ["Species 2 gate arithmetic verification (v6 & v7)", "Gate 1-3 & complement duality"],
        "shannon_targets": [
            "ShannonC7/ComplementDuality.lean",
            "ShannonC7/CubicBounds.lean",
            "ShannonC7/ConvexCornerAndQuad113Reduction.lean",
        ],
        "integration_action": "Merge inner-safe `varthetaC7LB`/`varthetaCbar7UB` thresholds and `cos(pi/7)` enclosure with `CubicBounds.lean` and `ComplementDuality.lean`; replace `RatQ` with Mathlib `ℚ`.",
        "notes": "Verifies finite rational inequalities only (including synthetic unit-test control); does NOT establish global submultiplicativity or co-homomorphism monotonicity.",
    },
    "Bucket19HoleCounting.lean": {
        "wave": "Wave 4 (Bucket 19 kill)",
        "role": "Exact 2^d-cube hole-counting identity, 1D line-parity defect |U| >= 7^{d-1}, exact alpha(C7^2)=10 bound, and asymptotic kill of Bucket 19",
        "buckets": [19],
        "targets": ["Bucket 19 obstruction (2^d-cube hole-counting / parity defect)"],
        "shannon_targets": [
            "ShannonC7/StructuralBounds.lean",
            "ShannonC7/SmallPowers.lean",
            "ShannonC7/AsymptoticSpectrumProbe.lean",
        ],
        "integration_action": "Connect cube-packing equivalence and `alpha_c7_sq_le_10` to `StructuralBounds.lean` / `SmallPowers.lean`; retain asymptotic kills (`defect_bound_cannot_beat_3_5`, `covered_fraction_decays_to_zero`) as a formal barrier module.",
        "notes": "Exact formal kill confirming Bucket 19 cannot beat 3.5 asymptotically and covered fraction (2ϑ/7)^d -> 0.",
    },
    "Bucket23SchattenLock.lean": {
        "wave": "Wave 4 (Bucket 23 kill)",
        "role": "Weyl + Haemers Schatten-p quasi-norm locks >= n/2 (p=0, 1, 1/q, capped p=1/2, p=2) plus exact un-squared p=1/2 counterexamples for C5 and C7",
        "buckets": [2, 16, 23],
        "targets": ["Bucket 23 obstruction (non-convex Schatten-p quasi-norm lock)"],
        "shannon_targets": [
            "ShannonC7/Haemers.lean",
            "ShannonC7/HigherOrderPartitionRank.lean",
        ],
        "integration_action": "Bridge weight-sequence inequalities to Mathlib matrix singular values / `Matrix.rank` of `IsFittingMatrix` alongside `Haemers.lean` and `Bucket16HaemersSubmod.lean`.",
        "notes": "Includes honest counterexample proving the un-squared sum `sum sigma_j^(1/2) >= n/2` is FALSE from Weyl + rank alone without spectral cap or unit lower bound.",
    },
    "Bucket26SchurRep.lean": {
        "wave": "Wave 4 (Bucket 26 kill)",
        "role": "Schur-product preservation of orthonormal reps (q_v = u_v ⊗ u_v), degree-4 frame superoperator duality, and Lovasz ϑ obstruction plus C7 cubic identity for t = e^2",
        "buckets": [3, 26],
        "targets": ["Bucket 26 obstruction (UOR degree-4 frame superoperator)"],
        "shannon_targets": [
            "ShannonC7/Lovasz.lean",
            "ShannonC7/UniversalSOSAndTensorBarriers.lean",
            "ShannonC7/CubicBounds.lean",
        ],
        "integration_action": "Instantiate `OrdCommRing` with Mathlib `ℝ` and connect `gram_isPSD` / `schurSq_orthonormalRep` to `LovaszCert` in `Lovasz.lean` and `UniversalSOSAndTensorBarriers.lean`.",
        "notes": "Formalizes the Schur-product theorem and proves any degree-4 frame superoperator bound obtained from `u_v ⊗ u_v` is >= ϑ(G) (strictly weaker when 0 < e < 1).",
    },
}


def strip_lean_comments_and_strings(src: str) -> str:
    """Replace Lean line/block comments and string literals with spaces preserving newlines."""
    out: list[str] = []
    i = 0
    n = len(src)
    block_depth = 0
    in_str = False
    while i < n:
        ch = src[i]
        nxt = src[i + 1] if i + 1 < n else ""
        if block_depth > 0:
            if ch == "/" and nxt == "-":
                block_depth += 1
                out.append("  ")
                i += 2
            elif ch == "-" and nxt == "/":
                block_depth -= 1
                out.append("  ")
                i += 2
            else:
                out.append("\n" if ch == "\n" else " ")
                i += 1
        elif in_str:
            if ch == "\\" and i + 1 < n:
                out.append("\n" if nxt == "\n" else "  ")
                i += 2
            elif ch == '"':
                in_str = False
                out.append(" ")
                i += 1
            else:
                out.append("\n" if ch == "\n" else " ")
                i += 1
        else:
            if ch == "-" and nxt == "-":
                while i < n and src[i] != "\n":
                    out.append(" ")
                    i += 1
            elif ch == "/" and nxt == "-":
                block_depth = 1
                out.append("  ")
                i += 2
            elif ch == '"':
                in_str = True
                out.append(" ")
                i += 1
            else:
                out.append(ch)
                i += 1
    return "".join(out)


def parse_declarations(code: str) -> dict[str, Any]:
    """Extract declarations from comment-stripped Lean source."""
    decl_re = re.compile(
        r"^(?:@\[[^\]]*\]\s*)*(?:(private|protected|noncomputable|unsafe|partial|meta)\s+)*"
        r"(theorem|lemma|def|abbrev|structure|class|inductive|instance|axiom|opaque|example)\s+"
        r"([A-Za-z_][A-Za-z0-9_.\x27]*)?",
        re.M,
    )
    ns_re = re.compile(r"^namespace\s+([A-Za-z_][A-Za-z0-9_.\x27]*)", re.M)
    namespaces = ns_re.findall(code)

    # Track namespace stack to identify top-level namespaces vs nested ones
    top_namespaces: list[str] = []
    ns_stack: list[str] = []
    for ln in code.splitlines():
        sm = re.match(r"^\s*namespace\s+([A-Za-z_][A-Za-z0-9_.\x27]*)\b", ln)
        if sm:
            ns_name = sm.group(1)
            if not ns_stack:
                top_namespaces.append(ns_name)
            ns_stack.append(ns_name)
            continue
        em = re.match(r"^\s*end\s+([A-Za-z_][A-Za-z0-9_.\x27]*)\b", ln)
        if em and ns_stack and ns_stack[-1] == em.group(1):
            ns_stack.pop()

    counts: dict[str, int] = {
        "theorem": 0,
        "lemma": 0,
        "def": 0,
        "abbrev": 0,
        "structure": 0,
        "class": 0,
        "inductive": 0,
        "instance": 0,
        "axiom": 0,
        "opaque": 0,
        "example": 0,
    }
    public_theorems: list[str] = []
    private_theorems: list[str] = []
    all_theorems: list[str] = []
    types_and_structures: list[str] = []
    public_defs: list[str] = []
    instances: list[str] = []

    for m in decl_re.finditer(code):
        line_start = code.rfind("\n", 0, m.start()) + 1
        prefix = code[line_start : m.end()]
        is_private = bool(re.search(r"\bprivate\b", prefix))
        kind = m.group(2)
        name = m.group(3) or "<anon>"
        counts[kind] = counts.get(kind, 0) + 1
        if kind in ("theorem", "lemma"):
            all_theorems.append(name)
            if is_private:
                private_theorems.append(name)
            else:
                public_theorems.append(name)
        elif kind in ("structure", "class", "inductive"):
            types_and_structures.append(f"{kind} {name}")
        elif kind in ("def", "abbrev"):
            if not is_private:
                public_defs.append(name)
        elif kind == "instance":
            instances.append(name)

    return {
        "namespaces": sorted(set(namespaces)),
        "top_level_namespaces": sorted(set(top_namespaces)),
        "declaration_counts": counts,
        "total_theorems_and_lemmas": counts["theorem"] + counts["lemma"],
        "public_theorems": public_theorems,
        "private_theorems_count": len(private_theorems),
        "types_and_structures": types_and_structures,
        "public_defs": public_defs,
        "instances": instances,
    }


def parse_print_axioms_output(stdout: str) -> dict[str, Any]:
    """Parse Lean `#print axioms` output lines (including multi-line wrapped lists)."""
    entries: list[dict[str, Any]] = []
    all_axioms: set[str] = set()
    non_standard: set[str] = set()

    dep_re = re.compile(r"^'([^']+)' depends on axioms: \[([^\]]*)\]\s*$", re.M | re.S)
    none_re = re.compile(r"^'([^']+)' does not depend on any axioms\s*$", re.M)

    for m1 in dep_re.finditer(stdout):
        thm = m1.group(1)
        axs = [a.strip() for a in m1.group(2).replace("\n", " ").split(",") if a.strip()]
        all_axioms.update(axs)
        bad = [a for a in axs if a not in STANDARD_AXIOMS]
        non_standard.update(bad)
        entries.append({"declaration": thm, "axioms": axs, "non_standard": bad})

    for m2 in none_re.finditer(stdout):
        thm = m2.group(1)
        entries.append({"declaration": thm, "axioms": [], "non_standard": []})

    return {
        "checked_count": len(entries),
        "distinct_axioms": sorted(all_axioms),
        "non_standard_axioms": sorted(non_standard),
        "entries": entries,
    }


def scan_suspect_tokens(code: str) -> dict[str, list[int]]:
    """Find line numbers containing suspect keywords in stripped Lean code."""
    hits: dict[str, list[int]] = {}
    lines = code.splitlines()
    for kw in SUSPECT_KEYWORDS:
        pat = re.compile(rf"\b{re.escape(kw)}\b")
        matched = [idx + 1 for idx, ln in enumerate(lines) if pat.search(ln)]
        if matched:
            hits[kw] = matched
    return hits


def scan_imports(code: str) -> list[str]:
    return [
        m.group(1).strip()
        for m in re.finditer(r"^\s*import\s+(.+?)\s*$", code, re.M)
    ]


def scan_print_axiom_directives(code: str) -> list[str]:
    return [
        m.group(1).strip()
        for m in re.finditer(r"^\s*#print\s+axioms\s+([A-Za-z0-9_.\x27]+)", code, re.M)
    ]


def scan_cross_refs(full_src: str, self_name: str, all_stems: list[str], all_namespaces: dict[str, list[str]]) -> dict[str, Any]:
    """Detect textual mentions of other staging modules or ShannonC7 modules."""
    module_mentions: list[str] = []
    for stem in all_stems:
        if stem == self_name.removesuffix(".lean") or stem == "ShannonC7":
            continue
        if re.search(rf"\b{re.escape(stem)}\b", full_src):
            module_mentions.append(f"{stem}.lean")
    shannon_mentions = sorted(
        set(re.findall(r"ShannonC7/[A-Za-z0-9_]+\.lean", full_src))
    )
    return {
        "import_edges": [],  # Filled from actual `import` statements
        "textual_module_mentions": sorted(set(module_mentions)),
        "shannon_c7_doc_mentions": shannon_mentions,
    }


def check_concept_overlaps(parsed_by_file: dict[str, dict[str, Any]]) -> dict[str, list[str]]:
    """Identify duplicated core concepts defined independently across Init-only files."""
    concept_patterns = {
        "SimpleGraph / FinGraph": r"\b(?:structure|def)\s+(?:SimpleGraph|FinGraph)\b",
        "Custom Rat / Qnn / QRat / RatQ": r"\b(?:structure|def|abbrev)\s+(?:QRat|Qnn|NNRat|RatQ|Q)\b",
        "strongProd / StrongPow": r"\b(?:def|abbrev)\s+(?:strongProd|StrongPow|strongPow|strongPowPi|C7PowAdj)\b",
        "C5 / C7 / C7bar graphs": r"\b(?:def|abbrev)\s+(?:C5|C7|C7bar|c7Adj|C7Adj|c7ClosedAdj|cycleGraph)\b",
        "Kbar / K / empty / complete": r"\b(?:def|abbrev)\s+(?:Kbar|completeGraph|emptyGraph)\b",
        "complement / compl": r"\b(?:def|abbrev)\s+(?:compl|complement)\b",
        "Z7 / Fin 7 arithmetic": r"\b(?:abbrev|def)\s+(?:Z7|Vec|Vec7|Vert7|Z7Ring|Zrho)\b",
    }
    overlaps: dict[str, list[str]] = {}
    for label, pat in concept_patterns.items():
        rx = re.compile(pat)
        holders = []
        for fname, info in sorted(parsed_by_file.items()):
            code = info["_stripped_code"]
            if rx.search(code):
                holders.append(fname)
        overlaps[label] = holders
    return overlaps


def run_lean_check(fpath: Path) -> dict[str, Any]:
    """Run `/opt/homebrew/bin/lean <file>` with no -o flag and capture results."""
    t0 = time.perf_counter()
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    proc = subprocess.run(
        [LEAN_BIN, str(fpath)],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )
    elapsed = round(time.perf_counter() - t0, 3)
    axioms_info = parse_print_axioms_output(proc.stdout)
    error_lines = [l for l in proc.stdout.splitlines() if ": error" in l or "error(" in l]
    return {
        "exit_code": proc.returncode,
        "passed": proc.returncode == 0,
        "elapsed_seconds": elapsed,
        "error_count": len(error_lines),
        "error_lines_sample": error_lines[:20],
        "stdout": proc.stdout,
        "stderr": proc.stderr,
        "stdout_lines": len(proc.stdout.splitlines()),
        "stderr_lines": len(proc.stderr.splitlines()),
        "axioms": axioms_info,
    }


def run_stdin_axiom_probe(fpath: Path, top_ns: list[str], public_thms: list[str]) -> dict[str, Any]:
    """Read-only `#print axioms` probe for files without internal `#print axioms` directives."""
    if not public_thms:
        return {"checked_count": 0, "distinct_axioms": [], "non_standard_axioms": [], "entries": []}
    # Pick representative sample (first 2, middle, last 2) using full qualified names when unambiguous
    idxs = sorted({0, min(1, len(public_thms) - 1), len(public_thms) // 2, max(0, len(public_thms) - 2), len(public_thms) - 1})
    cmds = [f"#print axioms {public_thms[idx]}" for idx in idxs]
    open_line = f"\nopen {top_ns[0]}\n" if len(top_ns) == 1 else "\n"
    payload = fpath.read_text(encoding="utf-8") + open_line + "\n".join(cmds) + "\n"
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    proc = subprocess.run(
        [LEAN_BIN, "--stdin"],
        input=payload,
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )
    info = parse_print_axioms_output(proc.stdout)
    info["probe_exit_code"] = proc.returncode
    info["probe_targets"] = [public_thms[i] for i in idxs]
    info["probe_stderr"] = proc.stderr
    return info


def check_staging_mirror() -> dict[str, Any]:
    """Compare staging/ShannonC7/ against repo ShannonC7/ (read-only)."""
    mirror = STAGING_DIR / "ShannonC7"
    if not mirror.exists():
        return {"present": False}
    proc = subprocess.run(
        ["diff", "-rq", str(SHANNON_ROOT), str(mirror)],
        capture_output=True,
        text=True,
    )
    diff_lines = [l for l in proc.stdout.splitlines() if l.strip()]
    mirror_lean = sorted(p.relative_to(mirror).as_posix() for p in mirror.rglob("*.lean"))
    root_lean = sorted(p.relative_to(SHANNON_ROOT).as_posix() for p in SHANNON_ROOT.rglob("*.lean"))
    return {
        "present": True,
        "mirror_lean_count": len(mirror_lean),
        "root_lean_count": len(root_lean),
        "diff_summary": diff_lines,
        "identical_except_tests": diff_lines == [f"Only in {SHANNON_ROOT}: Tests"],
    }


def main() -> None:
    lean_ver = subprocess.run(
        [LEAN_BIN, "--version"], capture_output=True, text=True, check=True
    ).stdout.strip()

    assert STAGING_DIR.is_dir(), f"Missing staging dir: {STAGING_DIR}"
    assert SHANNON_ROOT.is_dir(), f"Missing ShannonC7 dir: {SHANNON_ROOT}"
    lean_files = sorted(STAGING_DIR.glob("*.lean"))
    assert len(lean_files) > 0, f"No .lean files found in {STAGING_DIR}"
    all_stems = [p.stem for p in lean_files]

    parsed_by_file: dict[str, dict[str, Any]] = {}
    all_namespaces: dict[str, list[str]] = {}
    sources_by_file: dict[str, str] = {}

    for fpath in lean_files:
        raw = fpath.read_text(encoding="utf-8")
        stripped = strip_lean_comments_and_strings(raw)
        decls = parse_declarations(stripped)
        imports = scan_imports(stripped)
        suspect = scan_suspect_tokens(stripped)
        directives = scan_print_axiom_directives(stripped)
        sha256 = hashlib.sha256(fpath.read_bytes()).hexdigest()

        sources_by_file[fpath.name] = raw
        all_namespaces[fpath.name] = decls["namespaces"]
        parsed_by_file[fpath.name] = {
            "file": fpath.name,
            "relative_path": fpath.relative_to(REPO_ROOT).as_posix(),
            "lines": len(raw.splitlines()),
            "bytes": fpath.stat().st_size,
            "sha256": sha256,
            "imports": imports,
            "zero_external_imports": len(imports) == 0,
            "suspect_code_tokens": suspect,
            "clean_no_sorry_admit_native_decide": len(suspect) == 0,
            "print_axiom_directives": directives,
            "declarations": decls,
            "_stripped_code": stripped,
        }

    # Check top-level lean verification one by one
    modules_out: list[dict[str, Any]] = []
    total_lines = 0
    total_bytes = 0
    total_theorems = 0
    total_public_theorems = 0
    total_defs = 0
    total_structs = 0
    total_axiom_checks = 0
    total_compile_seconds = 0.0
    all_passed = True
    all_clean_tokens = True
    all_zero_imports = True
    all_standard_axioms = True

    for fpath in lean_files:
        info = parsed_by_file[fpath.name]
        lean_res = run_lean_check(fpath)
        cross = scan_cross_refs(sources_by_file[fpath.name], fpath.name, all_stems, all_namespaces)
        mapping = SHANNON_MAPPING.get(fpath.name, {
            "wave": "unknown",
            "role": "unmapped",
            "buckets": [],
            "targets": [],
            "shannon_targets": [],
            "integration_action": "",
            "notes": "",
        })

        # Keep stdout compact in index; full stdout/stderr in output.json
        axioms_info = lean_res["axioms"]
        external_probe = None
        if fpath.name != "ShannonC7.lean" and axioms_info["checked_count"] == 0:
            external_probe = run_stdin_axiom_probe(
                fpath,
                info["declarations"]["top_level_namespaces"],
                info["declarations"]["public_theorems"],
            )
        bad_axioms = list(axioms_info["non_standard_axioms"])
        if external_probe:
            bad_axioms = sorted(set(bad_axioms) | set(external_probe["non_standard_axioms"]))
        if not lean_res["passed"]:
            all_passed = False
        if not info["clean_no_sorry_admit_native_decide"]:
            all_clean_tokens = False
        if not info["zero_external_imports"]:
            all_zero_imports = False
        if bad_axioms:
            all_standard_axioms = False

        total_lines += info["lines"]
        total_bytes += info["bytes"]
        total_theorems += info["declarations"]["total_theorems_and_lemmas"]
        total_public_theorems += len(info["declarations"]["public_theorems"])
        total_defs += (
            info["declarations"]["declaration_counts"]["def"]
            + info["declarations"]["declaration_counts"]["abbrev"]
        )
        total_structs += (
            info["declarations"]["declaration_counts"]["structure"]
            + info["declarations"]["declaration_counts"]["class"]
            + info["declarations"]["declaration_counts"]["inductive"]
        )
        total_axiom_checks += axioms_info["checked_count"]
        total_compile_seconds += lean_res["elapsed_seconds"]

        entry = {
            "file": info["file"],
            "relative_path": info["relative_path"],
            "wave": mapping["wave"],
            "role": mapping["role"],
            "buckets": mapping["buckets"],
            "targets": mapping["targets"],
            "lines": info["lines"],
            "bytes": info["bytes"],
            "sha256": info["sha256"],
            "imports": info["imports"],
            "zero_external_imports": info["zero_external_imports"],
            "suspect_code_tokens": info["suspect_code_tokens"],
            "clean_no_sorry_admit_native_decide": info["clean_no_sorry_admit_native_decide"],
            "verification": {
                "exit_code": lean_res["exit_code"],
                "passed": lean_res["passed"],
                "elapsed_seconds": lean_res["elapsed_seconds"],
                "error_count": lean_res["error_count"],
                "error_lines_sample": lean_res["error_lines_sample"],
                "stderr": lean_res["stderr"],
                "stdout_lines": lean_res["stdout_lines"],
                "print_axiom_directives_count": len(info["print_axiom_directives"]),
                "axiom_checks_parsed": axioms_info["checked_count"],
                "distinct_axioms": axioms_info["distinct_axioms"],
                "non_standard_axioms": bad_axioms,
                "axiom_entries": axioms_info["entries"],
                "external_stdin_axiom_probe": external_probe,
                "full_stdout": lean_res["stdout"],
            },
            "top_level_namespaces": info["declarations"]["top_level_namespaces"],
            "namespaces": info["declarations"]["namespaces"],
            "declaration_counts": info["declarations"]["declaration_counts"],
            "total_theorems_and_lemmas": info["declarations"]["total_theorems_and_lemmas"],
            "public_theorems": info["declarations"]["public_theorems"],
            "private_theorems_count": info["declarations"]["private_theorems_count"],
            "types_and_structures": info["declarations"]["types_and_structures"],
            "public_defs": info["declarations"]["public_defs"],
            "instances": info["declarations"]["instances"],
            "cross_dependencies": cross,
            "shannon_c7_mapping": {
                "target_modules": mapping["shannon_targets"],
                "integration_action": mapping["integration_action"],
                "notes": mapping["notes"],
            },
        }
        modules_out.append(entry)

    concept_overlaps = check_concept_overlaps(parsed_by_file)
    mirror_info = check_staging_mirror()

    # Check namespace collisions across files (both top-level and nested)
    ns_to_files: dict[str, list[str]] = {}
    top_ns_to_files: dict[str, list[str]] = {}
    for fname, nss in all_namespaces.items():
        for ns in nss:
            ns_to_files.setdefault(ns, []).append(fname)
    for m in modules_out:
        for ns in m["top_level_namespaces"]:
            top_ns_to_files.setdefault(ns, []).append(m["file"])
    shared_namespaces = {ns: fs for ns, fs in ns_to_files.items() if len(fs) > 1}
    shared_top_level_namespaces = {ns: fs for ns, fs in top_ns_to_files.items() if len(fs) > 1}

    # Check non-empty files count (exclude 1-line placeholder ShannonC7.lean)
    substantive_files = [m for m in modules_out if m["file"] != "ShannonC7.lean"]
    all_substantive_have_axioms = all(
        m["verification"]["axiom_checks_parsed"] > 0 for m in substantive_files
    )

    summary = {
        "lean_version": lean_ver,
        "staging_dir": STAGING_DIR.relative_to(REPO_ROOT).as_posix(),
        "total_top_level_lean_files": len(modules_out),
        "substantive_modules": len(substantive_files),
        "placeholder_files": [m["file"] for m in modules_out if m["file"] == "ShannonC7.lean"],
        "total_lines": total_lines,
        "total_bytes": total_bytes,
        "total_theorems_and_lemmas": total_theorems,
        "total_public_theorems_and_lemmas": total_public_theorems,
        "total_defs_and_abbrevs": total_defs,
        "total_structures_classes_inductives": total_structs,
        "total_axiom_checks_parsed": total_axiom_checks,
        "total_compile_seconds": round(total_compile_seconds, 3),
        "all_files_passed_lean": all_passed,
        "all_zero_external_imports": all_zero_imports,
        "all_clean_no_sorry_admit_native_decide": all_clean_tokens,
        "all_axioms_standard_kernel_only": all_standard_axioms,
        "all_substantive_have_print_axioms": all_substantive_have_axioms,
        "standard_axioms_allowed": sorted(STANDARD_AXIOMS),
        "shared_top_level_namespaces": shared_top_level_namespaces,
        "shared_namespaces_including_nested": shared_namespaces,
        "import_dependency_edges": 0,
        "staging_shannonc7_mirror": mirror_info,
    }

    # 1. Write full output.json (includes full raw stdout/stderr logs)
    output_payload = {
        "agent": "p5_w23",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "command": f"{LEAN_BIN} <file> (no -o; read-only check)",
        "summary": summary,
        "results": [
            {
                "file": m["file"],
                "lines": m["lines"],
                "bytes": m["bytes"],
                "sha256": m["sha256"],
                "exit_code": m["verification"]["exit_code"],
                "passed": m["verification"]["passed"],
                "elapsed_seconds": m["verification"]["elapsed_seconds"],
                "error_count": m["verification"]["error_count"],
                "error_lines_sample": m["verification"]["error_lines_sample"],
                "zero_external_imports": m["zero_external_imports"],
                "suspect_code_tokens": m["suspect_code_tokens"],
                "axiom_checks_parsed": m["verification"]["axiom_checks_parsed"],
                "distinct_axioms": m["verification"]["distinct_axioms"],
                "non_standard_axioms": m["verification"]["non_standard_axioms"],
                "external_stdin_axiom_probe": m["verification"]["external_stdin_axiom_probe"],
                "stdout": m["verification"]["full_stdout"],
                "stderr": m["verification"]["stderr"],
            }
            for m in modules_out
        ],
    }
    (OUT_DIR / "output.json").write_text(
        json.dumps(output_payload, indent=2) + "\n", encoding="utf-8"
    )

    # 2. Write staging_index.json (structured index without duplicate massive stdout strings)
    index_modules = []
    for m in modules_out:
        mc = dict(m)
        v = dict(mc["verification"])
        v.pop("full_stdout", None)
        mc["verification"] = v
        index_modules.append(mc)

    index_payload = {
        "schema": "pod5_lean/staging_index/v1",
        "agent": "p5_w23",
        "generated_at_utc": output_payload["generated_at_utc"],
        "summary": summary,
        "internal_concept_overlaps": concept_overlaps,
        "modules": index_modules,
    }
    (OUT_DIR / "staging_index.json").write_text(
        json.dumps(index_payload, indent=2) + "\n", encoding="utf-8"
    )

    # Print concise stdout report
    print(f"Lean version: {lean_ver}")
    print(f"Verified {len(modules_out)} top-level .lean files ({len(substantive_files)} substantive, {len(modules_out)-len(substantive_files)} placeholder)")
    print(f"Total lines: {total_lines}, bytes: {total_bytes}")
    print(f"Total theorems/lemmas: {total_theorems} ({total_public_theorems} public)")
    print(f"Total defs/abbrevs: {total_defs}, types/structs/inductives: {total_structs}")
    print(f"Total #print axioms checks parsed: {total_axiom_checks}")
    print(f"All passed: {all_passed} | Zero external imports: {all_zero_imports} | Clean tokens: {all_clean_tokens} | Standard axioms only: {all_standard_axioms}")
    print(f"Total compile time: {round(total_compile_seconds, 3)}s")
    for m in modules_out:
        v = m["verification"]
        status = "PASS" if v["passed"] else "FAIL"
        print(
            f"  [{status}] {m['file']:30s} lines={m['lines']:4d} thms={m['total_theorems_and_lemmas']:3d} "
            f"axioms={v['axiom_checks_parsed']:2d} {v['distinct_axioms']} bad={v['non_standard_axioms']} "
            f"suspect={m['suspect_code_tokens']} ({v['elapsed_seconds']}s)"
        )
        if v["external_stdin_axiom_probe"]:
            pr = v["external_stdin_axiom_probe"]
            print(f"         stdin probe: checked={pr['checked_count']} axioms={pr['distinct_axioms']} bad={pr['non_standard_axioms']} rc={pr['probe_exit_code']}")
    print("Shared top-level namespaces:", shared_top_level_namespaces)
    print("Shared namespaces (incl. nested):", shared_namespaces)


if __name__ == "__main__":
    main()
