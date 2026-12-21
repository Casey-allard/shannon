#!/usr/bin/env python3
"""s01: exact re-verification of the two available d=5 Gao gadgets and the
exact profile arithmetic of their binary / heterogeneous products at d=10."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G

OUT = G.ROOT / "out"
OUT.mkdir(exist_ok=True)


def main():
    rep = {}
    gadgets = {}
    for key, loader in (("canonical_PS", G.load_canonical_gadget), ("w07_seed", G.load_w07_gadget)):
        g = loader()
        print("=== verify", key, "===")
        prof, chec = G.verify_gadget(g)
        print("profile:", prof)
        gadgets[key] = g
        rep[key] = {"profile": list(prof), "checks": chec}

    P = {k: tuple(v["profile"]) for k, v in rep.items()}
    can, w07 = P["canonical_PS"], P["w07_seed"]

    # exact Gao binary products at d=10 for every ordered pair
    pairs = [("canonical_PS", "canonical_PS"), ("canonical_PS", "w07_seed"),
             ("w07_seed", "canonical_PS"), ("w07_seed", "w07_seed")]
    prod = {}
    for a, b in pairs:
        pr = G.gao_profile(P[a], P[b])
        prod[f"{a}+{b}"] = list(pr)
        print(f"gao({a},{b}) -> {pr}  M={pr[0]}")
    # exact reversed orientation (swap h,v of left) gives same a,t; record it
    revprod = {}
    for a, b in pairs:
        pr = G.gao_profile(G.rev(P[a]), P[b])
        revprod[f"rev({a})+{b}"] = list(pr)
    rep["binary_gao_products"] = prod
    rep["binary_gao_products_rev_left"] = revprod

    # concrete exact block certificate for canonical+canonical
    blocks, pairstats, blocksum = G.gao_block_certificate(gadgets["canonical_PS"], gadgets["canonical_PS"])
    print("canonical+canonical block certificate: blocksum =", blocksum,
          "blocks =", [(n, len(A), len(C), len(A) * len(C)) for n, A, C in blocks])
    assert blocksum == prod["canonical_PS+canonical_PS"][0]
    rep["canonical_canonical_block_sizes"] = [
        {"name": n, "first": len(A), "second": len(C), "size": len(A) * len(C)} for n, A, C in blocks
    ]
    rep["canonical_canonical_all_pair_separations_ok"] = True

    # exact baseline comparisons for the d=10 values
    BNUM = 32588407547461085
    def rel(M, D=10):
        lhs = M * 10 ** (16 * D)
        rhs = BNUM ** D
        return {"M": M, "d": D, "beats_baseline": bool(lhs > rhs),
                "shortfall(M_needed - M)": None}
    vals = {"Gaow07 = 134705": 134705, "Gao canonical = 134753": 134753,
            "pure 367^2 = 134689": 134689, "d10 threshold": 135093}
    rep["baseline"] = {k: rel(v) for k, v in vals.items()}
    # exact minimal M
    thr = BNUM ** 10 // (10 ** 160) + 1
    rep["minimal_M_d10"] = thr
    print("minimal M at d=10:", thr)

    (OUT / "s01_gadgets.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("wrote", OUT / "s01_gadgets.json")


if __name__ == "__main__":
    main()
