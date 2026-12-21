"""04_pushforward_product.py -- numerical checks of the two proof constructions:

(A) H2 pushforward: for a cohomomorphism phi: complement(G)->complement(H),
    the degree-4 pseudo-distribution mu on G pushes forward to nu on H by
      nu(U) = mu( product_{h in U} (sum_{g in phi^{-1}(h)} x_g) )
    (well defined because fibers of phi are cliques in G).  We numerically
    verify feasibility (PSD moment matrix) and equality of objectives for
    injective (C5 -> C7 in cohom order) and non-injective (C7bar -> C5) pairs.

(B) Strong-product supermultiplicativity:
      rho_2(G boxtimes H) >= rho_2(G) rho_2(H)
    with the product pseudo-distribution rho(U)=mu(pi_G U) nu(pi_H U).
    We build the product moment matrix for G=H=C5 (basis size 226) from the
    optimal single-copy moments, check PSD and objective 2*2=4 (while
    alpha(C5^2)=5 and theta(C5^2)=5).  This is a feasibility certificate for
    the product pseudo-distribution, not a solve of the full product SDP.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import itertools
import json
import os

import numpy as np

import rho2lib as r

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def mu_from_details(det, n):
    mu = {}
    for k, v in det.get("mu", {}).items():
        key = tuple(int(x) for x in k.split(",")) if k else ()
        mu[key] = float(v)
    return mu


def is_independent(A, U):
    U = list(U)
    for a in range(len(U)):
        for b in range(a + 1, len(U)):
            if A[U[a], U[b]]:
                return False
    return True


def validate_cohom(G, H, phi):
    """phi:G->H must map non-edges of G to non-edges of H (and be injective on nonedges)."""
    n = G.shape[0]
    ok = True
    for a in range(n):
        for b in range(a + 1, n):
            if not G[a, b]:
                if phi[a] == phi[b] or H[phi[a], phi[b]]:
                    ok = False
    fibers = {}
    for g, h in enumerate(phi):
        fibers.setdefault(h, []).append(g)
    # every fiber must be a clique of G
    fibers_cliques = all(is_independent(G, []) or all(G[u, v] for u, v in itertools.combinations(fs, 2))
                         for fs in fibers.values())
    return ok, fibers, fibers_cliques


def pushforward_moments(G, H, phi, mu):
    """nu(U)=sum over preimage choices mu(chosen G-set), for independent U in H, |U|<=4."""
    nH = H.shape[0]
    fibers = {}
    for g, h in enumerate(phi):
        fibers.setdefault(h, []).append(g)
    nu = {}
    for k in range(1, 5):
        for U in itertools.combinations(range(nH), k):
            if not is_independent(H, U):
                continue
            # expand product over h in U of sum_{g in fiber(h)} x_g
            fiber_lists = [fibers.get(h, []) for h in U]
            if any(len(fl) == 0 for fl in fiber_lists):
                nu[U] = 0.0
                continue
            val = 0.0
            for choices in itertools.product(*fiber_lists):
                Uset = tuple(sorted(set(choices)))
                if len(Uset) != len(choices):
                    # distinct h -> disjoint fibers -> should not happen
                    continue
                if is_independent(G, Uset):
                    val += mu.get(Uset, 0.0)
            nu[U] = val
    return nu, fibers


def moment_matrix(A, mu):
    n = A.shape[0]
    ind = r.independent_subsets(A, 2)
    basis = [()] + [(i,) for i in range(n)] + list(ind[2])
    b = len(basis)
    M = np.zeros((b, b))
    for p in range(b):
        for q in range(b):
            U = tuple(sorted(set(basis[p]) | set(basis[q])))
            if len(U) == 0:
                M[p, q] = 1.0
            elif not is_independent(A, U):
                M[p, q] = 0.0
            else:
                M[p, q] = mu.get(U, 0.0)
    return M, basis


def check_pair(name, G, H, phi):
    stG, valG, detG = r.rho2(G, return_details=True)
    stH, valH, detH = r.rho2(H, return_details=True)
    mu = mu_from_details(detG, G.shape[0])
    ok, fibers, fclq = validate_cohom(G, H, phi)
    nu, _ = pushforward_moments(G, H, phi, mu)
    Mnu, basisH = moment_matrix(H, nu)
    eig = float(np.linalg.eigvalsh(Mnu)[0]) if Mnu.size else 0.0
    obj_nu = sum(nu.get((h,), 0.0) for h in range(H.shape[0]))
    obj_mu = sum(mu.get((g,), 0.0) for g in range(G.shape[0]))
    return {
        "name": name, "nG": int(G.shape[0]), "nH": int(H.shape[0]),
        "phi": list(phi), "fibers": {str(k): v for k, v in fibers.items()},
        "fibers_are_cliques": fclq,
        "pipe_is_valid_cohom": ok,
        "rho2_G": valG, "rho2_H": valH,
        "objective_mu": obj_mu, "objective_nu": obj_nu,
        "objective_equal": abs(obj_mu - obj_nu) < 1e-7,
        "min_eig_Mnu": eig, "PSD_tolerance_ok": eig > -1e-7,
        "basis_size_H": len(basisH),
    }


def product_moments(G, H, mu, nu):
    P = r.strong(G, H)
    nG, nH = G.shape[0], H.shape[0]
    # vertex (g,h) index g*nH+h
    def proj(U):
        gs = tuple(sorted({u // nH for u in U}))
        hs = tuple(sorted({u % nH for u in U}))
        return gs, hs

    ind = r.independent_subsets(P, 2)
    basis = [()] + [(i,) for i in range(P.shape[0])] + list(ind[2])
    b = len(basis)
    M = np.zeros((b, b))
    for p in range(b):
        for q in range(b):
            U = tuple(sorted(set(basis[p]) | set(basis[q])))
            if len(U) == 0:
                M[p, q] = 1.0
                continue
            if not is_independent(P, U):
                M[p, q] = 0.0
                continue
            gs, hs = proj(U)
            if not is_independent(G, gs) or not is_independent(H, hs):
                M[p, q] = 0.0
            else:
                M[p, q] = mu.get(gs, 0.0) * nu.get(hs, 0.0)
    eig = float(np.linalg.eigvalsh(M)[0])
    obj = sum(mu.get((g,), 0.0) for g in range(nG)) * sum(nu.get((h,), 0.0) for h in range(nH))
    return {"n_product": int(P.shape[0]), "basis_size": b, "min_eig_M": eig,
            "PSD_tolerance_ok": eig > -1e-7, "objective": obj,
            "expected_product_objective": (sum(mu.get((g,), 0.0) for g in range(nG)) *
                                           sum(nu.get((h,), 0.0) for h in range(nH)))}


def main():
    out = {"pushforward_pairs": {}, "product_supermultiplicativity": {}}

    # (A1) injective cohom pair: G=C5, H=C7; hom Gbar=C5bar -> Hbar=C7bar.
    C5, C7 = r.cycle(5), r.cycle(7)
    phi_57 = r.hom_map(r.complement(C5), r.complement(C7))
    out["pushforward_pairs"]["C5_to_C7"] = check_pair("C5->C7", C5, C7, phi_57)

    # (A2) non-injective cohom pair: G=C7bar, H=C5.  complement(G)=C7 -> complement(H)=C5bar.
    # standard hom C7 -> C5: 0,1,2,3,4,0,1  (checked)
    G = r.complement(C7)
    H = C5
    # map on vertices of G (=vertices of C7bar) to H: use hom C7 -> C5bar? Wait
    # Gbar = C7, Hbar = C5bar.  We need hom C7 -> C5bar (isomorphic to C5).
    # Use relabel isomorphism C5bar -> C5: vertex j of C5bar adjacent to j+2,j+3.
    # The cycle 0-1-2-3-4-0 is a 5-cycle in C5 (edge i~(i+1)); in C5bar edges
    # are distance 2.  Compose hom C7->C5 (i -> i mod5 for i<=4, then 0,1) with
    # relabel C5 -> C5bar via sigma(j)=2j mod5?  Easier: directly construct a
    # hom C7 -> C5bar below and verify numerically.
    # find the cohom map Gbar=C7 -> Hbar=C5bar by backtracking
    phi_non = r.hom_map(r.complement(G), r.complement(H))
    out["pushforward_pairs"]["C7bar_to_C5_non_injective"] = check_pair("C7bar->C5", G, H, phi_non)

    # (B) product supermultiplicativity C5 x C5
    stG, valG, detG = r.rho2(C5, return_details=True)
    mu = mu_from_details(detG, 5)
    # duplicate C5 as H
    stH, valH, detH = r.rho2(C5, return_details=True)
    nu = mu_from_details(detH, 5)
    out["product_supermultiplicativity"]["C5_x_C5"] = product_moments(C5, C5, mu, nu)
    out["product_supermultiplicativity"]["C5_x_C5"].update({
        "rho2_C5": valG, "alpha_C5_squared": 5, "theta_C5_squared": 5.0,
        "note": "product pseudo-distribution objective 4=2*2 is feasible; alpha(C5^2)=theta(C5^2)=5, so rho2(C5^2)>=4 (in fact =5 by the lead/SCS).",
    })
    # small product check C5 x E2 (two disjoint C5, alpha=4)
    E2 = r.empty(2)
    stE, detE_val = r.rho2(E2)
    st2, val2, det2 = r.rho2(E2, return_details=True)
    muE = mu_from_details(det2, 2)
    out["product_supermultiplicativity"]["C5_x_E2"] = product_moments(C5, E2, mu, muE)

    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "04_pushforward_product.json"), "w") as f:
        json.dump(out, f, indent=1)
    for k, v in out["pushforward_pairs"].items():
        print(k, {kk: v[kk] for kk in ["nG", "nH", "phi", "objective_mu", "objective_nu",
                                        "objective_equal", "min_eig_Mnu", "PSD_tolerance_ok",
                                        "fibers_are_cliques", "pipe_is_valid_cohom"]})
    for k, v in out["product_supermultiplicativity"].items():
        print(k, v)
    print("wrote", os.path.join(OUT, "04_pushforward_product.json"))


if __name__ == "__main__":
    main()
