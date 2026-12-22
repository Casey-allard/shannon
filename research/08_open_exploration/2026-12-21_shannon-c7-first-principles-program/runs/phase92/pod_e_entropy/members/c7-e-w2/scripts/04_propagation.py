#!/usr/bin/env python3
"""Propagation check from the n21 D7721 R_phi order optimum.

Since the exact DP finds no order strictly below the Phase77 baseline, the
improvement Delta = baseline - optimum is exactly 0, so every propagated
family value is unchanged.  This script records the arithmetic explicitly.
"""
import json, os
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
getcontext().prec = 80

BASELINE = Decimal("0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336")
NEW = BASELINE  # exact tie proved in 02_tight_highprec.py (all 165 canonical paths)
DELTA = BASELINE - NEW

# (name, formula, k = multiplicity of n21, old value)
PROP = [
    ("n24_independent", "independent", 0, None),
    ("n30", "n21 xor n9", 1, Decimal("1.3658630973848301868890538556431993969503")),
    ("n33", "n21 xor n12", 1, Decimal("1.505986090457734414")),
    ("n36", "n21 xor n15", 1, Decimal("1.6343827662191055")),
    ("n39", "n21 xor n18", 1, Decimal("1.76704651382814737")),
    ("n42", "n21^2", 2, Decimal("1.893795620336238416968159807713")),
    ("n48", "n21 xor n27", 1, Decimal("2.1860118010448583527468217452165802750968")),
    ("n51", "n21^2 xor n9", 2, Decimal("2.312760907552949395373133759499846783842755")),
    ("n57", "n21^2 xor n15", 2, Decimal("2.581280576387224736359533788862168234480593")),
    ("n60", "n21^2 xor n18", 2, Decimal("2.713944323996266582825927697286675651931207")),
    ("periodic_families", "n21^k xor base (k>=1)", None, "all unchanged"),
]


def main():
    rows = []
    for name, formula, k, old in PROP:
        if old is None:
            rows.append({"name": name, "formula": formula, "k": k, "old": None,
                         "new": None, "note": "unaffected/independent"})
            continue
        if name == "periodic_families":
            rows.append({"name": name, "formula": formula, "k": k, "old": str(old),
                         "new": str(old), "delta": str(DELTA)})
            continue
        new = old - Decimal(k) * DELTA
        rows.append({"name": name, "formula": formula, "k": k, "old": str(old),
                     "new": str(new), "delta": str(Decimal(k) * DELTA)})
        assert new == old
    out = {
        "baseline_Rphi": str(BASELINE),
        "optimal_Rphi": str(NEW),
        "Delta": str(DELTA),
        "searched_range": "all 21! coordinate orders (exact closure-lattice DP; full 2^21 Boolean-lattice DP cross-check; 165 canonical tied orders; 311,351,040 optimal permutations)",
        "lower_found": False,
        "records": rows,
        "conclusion": "Delta = 0: no n21 order lowers R_phi below the Phase77 baseline. No n30/n48/n51/n57/n60/n42/n39/n36/n33/periodic family record changes.",
    }
    with open(os.path.join(OUT, "04_propagation.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
