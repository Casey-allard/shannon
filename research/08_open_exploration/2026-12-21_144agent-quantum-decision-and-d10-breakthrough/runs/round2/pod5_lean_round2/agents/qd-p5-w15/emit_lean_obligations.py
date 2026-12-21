#!/usr/bin/env python3
"""Emit self-contained Lean obligations from a rational_farkas psd_factors manifest.

Usage: python3 -B emit_lean_obligations.py MANIFEST.json [--out OUT.lean]
Reads the manifest's system blocks and certificate.psd_factors, emits concrete
Fin-indexed rational definitions for each factor and Prop obligations:
  * weights/vectors: (∀ k, 0 ≤ W k) ∧ IsPSD (weightedRankOneSum W V)
  * L/D:             (∀ k, 0 ≤ D k) ∧ IsPSD (ldlMatrix L D)
The emitted file is standalone: it copies the kernel-checked qd-p5-w15 library
(up to the axiom-export marker) and appends the concrete obligations.
"""
import argparse, json
from fractions import Fraction
from pathlib import Path

def rat(v):
    f = v if isinstance(v, Fraction) else Fraction(str(v))
    if f.denominator == 1:
        return str(f.numerator) if f.numerator >= 0 else f"mkRat ({f.numerator}) 1"
    return f"mkRat ({f.numerator}) {f.denominator}"

def fin_fun(vals, dom="i"):
    n = len(vals)
    if n == 0:
        return "(fun _ : Fin 0 => (0 : Rat))"
    parts = []
    for i, v in enumerate(vals):
        c = f"{dom}.val = {i}"
        parts.append((c, rat(v)))
    body = parts[-1][1]
    for c, r in reversed(parts[:-1]):
        body = f"if {c} then {r} else {body}"
    return f"(fun {dom} : Fin {len(vals)} => {body})"

def mat_fun(rows):
    r = len(rows); n = len(rows[0]) if r else 0
    if r == 0:
        return "(fun _ : Fin 0 => fun _ : Fin 0 => (0 : Rat))"
    parts = []
    for i, row in enumerate(rows):
        parts.append((f"i.val = {i}", fin_fun(row, "j")))
    body = parts[-1][1]
    for c, val in reversed(parts[:-1]):
        body = f"if {c} then {val} else {body}"
    return f"(fun i : Fin {r} => {body})"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("manifest")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    mp = Path(args.manifest)
    obj = json.loads(mp.read_text())
    cert = obj["certificate"]
    factors = cert.get("psd_factors") or {}
    blocks = obj["system"]["psd_blocks"]
    here = Path(__file__).resolve().parent
    lib = (here / "qd-p5-w15.lean").read_text()
    cut = lib.find("/-! ## 14. Axiom export -/")
    if cut != -1:
        lib = lib[:cut].rstrip()
    lines = ["-- Auto-emitted rational_farkas psd_factors obligations.",
             f"-- source manifest: {mp.name} ; claim_id: {obj.get('claim_id')}",
             lib, "", "namespace EmittedObligations", "open Pod5W15", ""]
    for blk in blocks:
        name = blk["name"]; n = blk["size"]
        safe = "".join(ch if (ch.isalnum() or ch == "_") else "_" for ch in name)
        fac = factors.get(name)
        if fac is None:
            lines.append(f"-- block {name}: NO psd_factors entry (obligation unresolved by factor)")
            continue
        if "weights" in fac and "vectors" in fac:
            ws = [Fraction(str(x)) for x in fac["weights"]]
            vs = [[Fraction(str(x)) for x in row] for row in fac["vectors"]]
            lines += [
              f"-- block {name}: weights/vectors form, {len(ws)} rank-one terms",
              f"def {safe}_W : Fin {len(ws)} → Rat := {fin_fun(ws)}",
              f"def {safe}_V : Fin {len(ws)} → Fin {n} → Rat := {mat_fun(vs)}",
              f"def {safe}_psd_obligation : Prop :=",
              f"  (∀ k : Fin {len(ws)}, 0 ≤ {safe}_W k) ∧ IsPSD (weightedRankOneSum {safe}_W {safe}_V)",
              ""]
        elif "L" in fac and "D" in fac:
            L = [[Fraction(str(x)) for x in row] for row in fac["L"]]
            D = [Fraction(str(x)) for x in fac["D"]]
            lines += [
              f"-- block {name}: L diag(D) L^T form, size {n}",
              f"def {safe}_L : Fin {n} → Fin {n} → Rat := {mat_fun(L)}",
              f"def {safe}_D : Fin {n} → Rat := {fin_fun(D)}",
              f"def {safe}_psd_obligation : Prop :=",
              f"  (∀ k : Fin {n}, 0 ≤ {safe}_D k) ∧ IsPSD (ldlMatrix {safe}_L {safe}_D)",
              ""]
        else:
            lines.append(f"-- block {name}: unrecognised factor shape")
    lines += ["end EmittedObligations", ""]
    out = args.out or str(mp.with_suffix(".obligations.lean"))
    Path(out).write_text("\n".join(lines))
    print(out)

if __name__ == "__main__":
    main()
