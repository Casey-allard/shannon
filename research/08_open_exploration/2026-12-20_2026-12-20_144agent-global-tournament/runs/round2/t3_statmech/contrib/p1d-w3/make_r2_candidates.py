#!/usr/bin/env python3
"""Generate the nine Round-2 T-3 signed-cancellation candidate directories."""
from __future__ import annotations

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAND = HERE / "candidates"
CAND.mkdir(exist_ok=True)

HEAD = '''#!/usr/bin/env python3
"""{doc}"""
from __future__ import annotations

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
import r2common as C

'''

MD_IMPORT = '''
import monomer_dimer as MD
'''

TAIL = '''

def main():
    values = compute()
    out = {
        "species": "species2",
        "candidate_id": CID,
        "values": values,
        "diagnostics": {"params": PARAMS, "definition": DEFINITION},
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

SPECS = []


def add(dirname, cid, doc, body, params, definition, claim, defs, buckets, why, queries, needs_md=False, extra_import=""):
    eval_src = HEAD.format(doc=doc)
    if needs_md:
        eval_src += MD_IMPORT
    if extra_import:
        eval_src += extra_import
    eval_src += f'\nCID = "{cid}"\nPARAMS = {params!r}\nDEFINITION = {definition!r}\n\n' + body + TAIL
    d = CAND / dirname
    d.mkdir(parents=True, exist_ok=True)
    (d / "evaluate.py").write_text(eval_src, encoding="utf-8")
    manifest = {
        "candidate_id": cid,
        "species": "species2",
        "claim": claim,
        "definitions": defs,
        "script": "evaluate.py",
        "source": {"pod": "pod1_transplant", "agent": "p1d-w3"},
        "novelty": {
            "closest_buckets": buckets,
            "why_not_any_closed_bucket": why,
            "prior_art_queries": queries,
        },
    }
    (d / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("wrote candidate", dirname, cid)


POLY_NOTE = ("Exact independence polynomials (low-to-high): Kbar_2 [1,2,1], Kbar_3 [1,3,3,1], Kbar_4 [1,4,6,4,1], "
             "P3 [1,3,1], C4 [1,4,2], P6 [1,6,10,4], C9 [1,9,27,30,9], Pet [1,10,30,30,5], C5 [1,5,5], C7 [1,7,14,7], "
             "Cbar7 [1,7,7], C5^2 [1,25,200,600,575,10], C7^2 [1,49,980,10388,63553,229908,486668,576856,346381,81095,980], "
             "C7 x Cbar7 [1,49,833,6027,19257,25823,11515,14].")

add(
    "signed_hc_negfugacity", "R2-P1D-W3-SIGNED-HC-NEG-T01086",
    "Negative-fugacity (signed) hard-core free energy phi(G)=ln|I_G(-t)|/ln|1-t| at t=0.1086.",
    'def compute():\n    t = 0.1086\n    return {k: C.hardcore_complex(k, complex(-t, 0.0)) for k in C.KEYS}\n',
    {"t": 0.1086},
    "phi_t(G)=ln|I_G(-t)|/ln|1-t|, z=-t negative fugacity in the exact independence polynomial; phi(Kbar_m)=m",
    "Negative-fugacity signed hard-core free energy phi(G)=ln|I_G(-t)|/ln|1-t| at t=0.1086 is finite on all 14 v7 graphs but fails the v7 gate: C7=8.0589 is far above theta(C7), Cbar7=9.8475 exceeds C5 (monotonicity), and P3,C4,P6 exceed their Kbar anchors; the signed-fugacity family is killed.",
    "For t in (0,1) let I_G(z)=sum_k i_k z^k be the independence polynomial at fugacity z. Define phi_t(G)=ln|I_G(-t)|/ln|1-t| (negative real fugacity, alternating signs). Since I_{Kbar_m}(z)=(1+z)^m one has phi_t(Kbar_m)=m exactly. " + POLY_NOTE,
    [28, 7, 1],
    "Signed/negative-fugacity independence-polynomial functional (alternating signs cancel the positive hard-core free energy); not a fixed-level Lasserre/Terwilliger SDP, not l2/Hilbert/PSD, not field/submodular Haemers rank, not degree-2 RLT/Shor LP, and not a scalar 3-tensor functor. It breaks the positivity of the hard-core pressure by evaluating at negative fugacity. Killed on the v7 gate: Gate-3 C7 above theta, Cbar7>C5 monotonicity, and P3/C4/P6 above their Kbar anchors.",
    ["negative fugacity independence polynomial capacity", "signed hard-core free energy alternating signs", "Lee-Yang zeros independence polynomial C7", "Vrana affine cone signature W32.3"],
)

add(
    "signed_hc_complex", "R2-P1D-W3-SIGNED-HC-COMPLEX",
    "Complex-fugacity (signed) hard-core free energy phi(G)=ln|I_G(r e^{i theta})|/ln|1+r e^{i theta}| at r=3, theta=0.3.",
    'def compute():\n    r, theta = 3.0, 0.3\n    z = r * complex(math.cos(theta), math.sin(theta))\n    return {k: C.hardcore_complex(k, z) for k in C.KEYS}\n',
    {"r": 3.0, "theta": 0.3},
    "phi_z(G)=ln|I_G(z)|/ln|1+z|, complex fugacity z=r e^{i theta}; phi(Kbar_m)=m",
    "Complex-fugacity signed hard-core free energy phi(G)=ln|I_G(3 e^{0.3 i})|/ln|1+3 e^{0.3 i}| is finite on all 14 v7 graphs but fails the v7 gate: C7=4.2112 above theta, Cbar7=3.2171>C5, and P3,C4,P6 above their Kbar anchors; the complex-fugacity family is killed.",
    "For complex z with |1+z| != 1 define phi_z(G)=ln|I_G(z)|/ln|1+z|, where I_G is the independence polynomial at complex fugacity z. On Kbar_m, I=(1+z)^m so phi_z(Kbar_m)=m exactly. Chosen point z=3 e^{0.3 i}. " + POLY_NOTE,
    [28, 7, 1],
    "Complex-fugacity independence-polynomial functional with signed/cancelling oscillatory terms; not a fixed-level SDP, Hilbert/PSD norm, Haemers rank, RLT/Shor LP or scalar 3-tensor functor. Breaks the positive-pressure assumption by analytic continuation to complex fugacity. Killed on the v7 gate: C7 above theta, Cbar7>C5, and P3/C4/P6 above their Kbar anchors.",
    ["complex fugacity independence polynomial capacity", "signed cluster expansion complex activity", "Lee-Yang zeros independence polynomial", "Vrana W32.3 window"],
)

add(
    "det_mass_signed", "R2-P1D-W3-FERMION-DET-MASS",
    "Fermionic Gaussian determinant functional phi(G)=ln|det(xI-sA_G)|/ln x at s=-2, x=1.4572.",
    'def compute():\n    s, x = -2.0, 1.4572\n    return {k: C.det_mass(k, s, x) for k in C.KEYS}\n',
    {"s": -2.0, "x": 1.4572},
    "phi(G)=ln|det(xI-sA_G)|/ln x = sum_i ln|x-s lambda_i|/ln x; Kbar_m -> m",
    "Fermionic Gaussian / characteristic-determinant functional phi(G)=ln|det(xI-s A_G)|/ln x at s=-2, x=1.4572 is finite on all 14 v7 graphs and passes the alpha/Theta anchors, C5 and Cbar7/C5 monotonicity, but fails v7 on P3,C4,P6<=Kbar anchors and C7=12.8505>>theta; the fermionic-determinant family is killed.",
    "For s real and x>1 define phi(G)=ln|det(xI - s A_G)|/ln x = (1/ln x) sum_i ln|x - s lambda_i(A_G)|, where lambda_i are adjacency eigenvalues (spectrally computed on all 14 gate graphs). On the empty graph Kbar_m, A=0 so det(xI)=x^m and phi(Kbar_m)=m exactly. At s=-2 the determinant expands over signed cycle covers (fermionic Gaussian).",
    [28, 3, 10],
    "Signed fermionic-Gaussian log-determinant functional of the adjacency spectrum (cycle-cover signs cancel); not a fixed-level Lasserre/Terwilliger SDP, not an l2/Hilbert/PSD relaxation, not a field/submodular Haemers rank, not degree-2 RLT/Shor, not a scalar 3-tensor functor. Breaks positivity by signed determinant expansion. Killed on the v7 gate: P3,C4,P6 exceed their Kbar anchors and C7 is far above theta.",
    ["fermionic Gaussian determinant graph functional", "characteristic polynomial graph capacity", "signed cycle cover determinant matching", "Vrana W32.3 window"],
)

add(
    "ihara_zeta_loop", "R2-P1D-W3-IHARA-ZETA-LOOP",
    "Generalized Ihara graph-zeta / loop-series determinant functional phi=ln|det(I-uA+u^2(D-tI))|/ln|1-u^2 t| at t=3,u=0.11351.",
    'def compute():\n    t, u = 3.0, 0.11351\n    return {k: C.ihara_det(k, t, u) for k in C.KEYS}\n',
    {"t": 3.0, "u": 0.11351},
    "phi(G)=ln|det(I-uA_G+u^2(D_G-tI))|/ln|1-u^2 t|; Kbar_m -> m",
    "Generalized Ihara graph-zeta determinant functional phi(G)=ln|det(I-uA+u^2(D-tI))|/ln|1-u^2 t| at t=3, u=0.11351 is finite on all 14 v7 graphs and passes the alpha/Theta anchors, C5 and Cbar7<=C5, but fails v7 on P3,C4,P6<=Kbar anchors and C7=4.6989>theta; the Ihara/loop-series family is killed.",
    "For u>0, t>0 with u^2 t != 1 define phi(G)=ln|det(I - u A_G + u^2(D_G - t I))|/ln|1-u^2 t|, a generalized Ihara/Bartholdi zeta determinant (sum over non-backtracking closed walks with signed loop series). On the empty graph Kbar_m, A=0 and D=0, so det=(1-u^2 t)^m and phi(Kbar_m)=m exactly. Evaluated from adjacency spectrum for regular graphs and by 3x3/6x6 determinants for P3/P6.",
    [28, 14, 1],
    "Signed non-backtracking loop-series / generalized Ihara zeta determinant; Cycle-30 sealed the raw Mahler-measure normalization M^(1/N)=d-1, whereas this is the Kbar-anchored normalized log-det family tested on the 14-key v7 gate. Not a fixed-level SDP, Hilbert/PSD norm, Haemers rank, RLT/Shor or scalar 3-tensor functor. Killed on the v7 gate: P3,C4,P6 above Kbar anchors and C7=4.699>theta.",
    ["Ihara zeta graph capacity determinant Mahler measure", "Chertkov Chernyak loop series signed corrections", "Bartholdi zeta graph functional", "Vrana W32.3"],
)

add(
    "vertex_det_correction", "R2-P1D-W3-VERTEX-DET",
    "Vertex-count plus fermionic determinant correction phi(G)=|V| + alpha ln|det(I+sA_G)| at s=0.65, alpha=-0.5.",
    'def compute():\n    s, alpha = 0.65, -0.5\n    return {k: C.vertex_det(k, s, alpha) for k in C.KEYS}\n',
    {"s": 0.65, "alpha": -0.5},
    "phi(G)=|V(G)| + alpha ln|det(I+s A_G)|; Kbar_m -> m",
    "Vertex-count plus signed fermionic determinant correction phi(G)=|V|+alpha ln|det(I+sA_G)| at s=0.65, alpha=-0.5 is finite on all 14 v7 graphs and passes the alpha/Theta anchors, C5 and Cbar7<=C5, but fails v7 on P3,C4,P6<=Kbar anchors and C7=8.0960>theta; killed.",
    "Define phi(G)=|V(G)| + alpha ln|det(I + s A_G)| = n + alpha sum_i ln|1 + s lambda_i|, a signed fermionic-det correction to the trivial vertex-count functional. On Kbar_m, det(I)=1 so phi(Kbar_m)=m exactly for every (s,alpha).",
    [28, 3, 1],
    "Signed spectral determinant correction to the multiplicity/vertex-count point; not a fixed-level SDP, Hilbert/PSD norm, Haemers rank, RLT/Shor LP or scalar 3-tensor functor. Breaks positivity by the signed determinant; killed on the v7 gate: P3,C4,P6 exceed their anchors and C7 is far above theta.",
    ["fermionic determinant extensive graph functional", "characteristic polynomial graph capacity", "signed determinant correction Shannon capacity", "Vrana W32.3"],
)

add(
    "quadratic_spectral_det", "R2-P1D-W3-QUAD-SPECTRAL-DET",
    "Quadratic spectral determinant functional phi(G)=sum_i ln|a+b lambda_i+c lambda_i^2|/ln a at a=0.5,b=0.6,c=0.2.",
    'def compute():\n    a, b, c = 0.5, 0.6, 0.2\n    return {k: C.quadratic_det(k, a, b, c) for k in C.KEYS}\n',
    {"a": 0.5, "b": 0.6, "c": 0.2},
    "phi(G)=sum_i ln(a + b lambda_i + c lambda_i^2)/ln a with a>0,a!=1; Kbar_m -> m",
    "Quadratic spectral determinant functional phi=sum_i ln|0.5+0.6 lambda_i+0.2 lambda_i^2|/ln 0.5 is finite positive on all 14 v7 graphs and passes the alpha/Theta anchors, C5 and Cbar7<=C5, but fails v7 on P3,C4,P6<=Kbar anchors and C7=8.8937>theta; killed.",
    "For a>0, a!=1 and real b,c define phi(G)=sum_i ln|a + b lambda_i + c lambda_i^2| / ln|a| over adjacency eigenvalues. For Kbar_m all lambda_i=0, so phi= m ln a/ln a = m exactly. At a=0.5,b=0.6,c=0.2 the quadratic is positive definite (discriminant -0.04<0) on the real line.",
    [28, 3, 10],
    "Signed/quadratic spectral determinant (fermionic Gaussian with self-interaction); not a fixed-level SDP, Hilbert/PSD norm, Haemers rank, RLT/Shor LP or scalar 3-tensor functor. Breaks positivity of the hard-core pressure with signed determinant weights; killed on the v7 gate: P3,C4,P6 exceed their Kbar anchors and C7 is far above theta.",
    ["fermionic Gaussian determinant quadratic spectrum graph", "characteristic polynomial spectral graph capacity", "signed spectral determinant functional", "Vrana W32.3"],
)

add(
    "matching_polynomial", "R2-P1D-W3-MATCHING-POLY",
    "Matching-polynomial signed functional phi(G)=ln|mu_G(x)|/ln x at x=2.96074 (mu_G(x)=x^n M_G(-1/x^2)).",
    'def compute():\n    x = 2.96074\n    return {k: C.matching_poly_log(k, x, MD) for k in C.KEYS}\n',
    {"x": 2.96074},
    "phi(G)=ln|mu_G(x)|/ln x = |V| + ln|M_G(-1/x^2)|/ln x, mu_G matching polynomial; Kbar_m -> m",
    "Matching-polynomial signed functional phi(G)=ln|mu_G(2.96074)|/ln 2.96074 is finite on all 14 v7 graphs but fails the v7 gate: C7=6.0921 above theta, P3,C4,P6 above their Kbar anchors (e.g. P3=2.7614), and C7 x Cbar7 violates submultiplicativity; the matching-polynomial family is killed.",
    "Let mu_G(x)=sum_k (-1)^k m_k x^{n-2k} be the matching polynomial (m_k = number of k-matchings), equivalently mu_G(x)=x^n M_G(-1/x^2) with M_G(z)=sum_k m_k z^k the monomer-dimer partition function. Define phi_x(G)=ln|mu_G(x)|/ln x for x>1; on Kbar_m, mu=x^m so phi=m exactly. Matching polynomials of the three strong products are computed by an exact strong-product transfer matrix over blocked-vertex subsets; small graphs by exact vertex recursion.",
    [28, 1, 2],
    "Signed matching-polynomial / monomer-dimer functional with alternating (-1)^k coefficients; not a fixed-level SDP, Hilbert/PSD norm, Haemers/submodular rank, RLT/Shor LP or scalar 3-tensor functor. Breaks positivity of the hard-core pressure by using the matching polynomial (fermionic dimer signs). Killed on the v7 gate: P3,C4,P6 above Kbar anchors, C7 above theta, C7 x Cbar7 submultiplicativity fails.",
    ["matching polynomial Shannon capacity monomer dimer", "monomer-dimer partition function graph capacity", "Heilmann Lieb matching polynomial zeros", "Vrana W32.3"],
    needs_md=True,
)

add(
    "signed_monomer_dimer", "R2-P1D-W3-SIGNED-MONOMER-DIMER",
    "Signed monomer-dimer functional phi(G)=|V|+beta ln|M_G(z)| at z=-0.8665, beta=-1.05.",
    'def compute():\n    z, beta = -0.8665, -1.05\n    return {k: C.signed_monomer_dimer(k, z, beta, MD) for k in C.KEYS}\n',
    {"z": -0.8665, "beta": -1.05},
    "phi(G)=|V(G)| + beta ln|M_G(z)|, M_G(z)=sum_k m_k z^k monomer-dimer partition function; Kbar_m -> m",
    "Signed monomer-dimer functional phi(G)=|V|+beta ln|M_G(-0.8665)| with beta=-1.05 is finite on all 14 v7 graphs and passes the alpha/Theta anchors, C5 and Cbar7<=C5, but fails v7 on P3,C4,P6<=Kbar anchors and C7=7.1201>theta; killed.",
    "Let M_G(z)=sum_{matchings} z^{|M|}=sum_k m_k z^k be the monomer-dimer partition function at signed activity z<0. Define phi(G)=|V(G)| + beta ln|M_G(z)| with beta=-1.05, z=-0.8665; on Kbar_m, M=1 so phi(Kbar_m)=m exactly. M_G computed by exact vertex recursion on small graphs and the exact strong-product transfer matrix on C5^2, C7^2, C7 x Cbar7.",
    [28, 1, 2],
    "Signed monomer-dimer free energy (negative activity z; cancellation between matchings of different sizes); not a fixed-level SDP, Hilbert/PSD norm, Haemers rank, RLT/Shor or scalar 3-tensor functor. Breaks positivity of the hard-core free energy by signed dimer activity. Killed on the v7 gate: P3,C4,P6 above their Kbar anchors and C7=7.120>theta.",
    ["monomer-dimer partition function negative activity graph capacity", "matching polynomial matching activity signed", "dimer model graph functional Shannon", "Vrana W32.3"],
    needs_md=True,
)

add(
    "pfaffian_monomer_dimer", "R2-P1D-W3-PFAFFIAN-MONOMER-DIMER",
    "Pfaffian duplicated-gadget monomer-dimer functional phi(G)=|V|+beta ln|Pf(S_G(s))| at s=-0.2462, beta=2.",
    'def compute():\n    s, beta = -0.2462, 2.0\n    return {k: C.NV[k] + beta * C.pfaffian_logabs(k, s) for k in C.KEYS}\n',
    {"s": -0.2462, "beta": 2.0},
    "phi(G)=|V|+beta ln|Pf(S_G(s))|, S_G(s) duplicated 2n x 2n skew gadget: dimer pairs weight 1, edges (u0,v0),(u1,v1) weight s; Kbar_m -> m",
    "Pfaffian duplicated-gadget monomer-dimer functional phi(G)=|V|+beta ln|Pf(S_G(s))| at s=-0.2462, beta=2.0 is finite on all 14 v7 graphs and passes the alpha/Theta anchors, C5 and Cbar7<=C5, but fails v7 on P3,C4,P6<=Kbar anchors and C7=6.0618>theta; killed.",
    "Construct the 2n x 2n skew-symmetric matrix S_G(s) with entries S[(v,0),(v,1)]=1 for every vertex (dimer/monomer pair) and, for every edge u<v of G, S[(u,0),(v,0)]=s and S[(u,1),(v,1)]=s. Its Pfaffian is a signed sum over monomer-dimer configurations, computed by log|Pf|=0.5 log|det S| (slogdet). On Kbar_m only the dimer pairs remain, Pf=1, so phi(Kbar_m)=m exactly with phi(G)=|V|+beta ln|Pf(S_G(s))|.",
    [28, 2, 3],
    "Signed Pfaffian / fermionic monomer-dimer gadget (Pfaffian orientation signs on a duplicated graph, not a positive matching count); not a fixed-level SDP, Hilbert/PSD norm, field/submodular Haemers rank, RLT/Shor LP or scalar 3-tensor functor. Breaks positivity via fermionic cancellation. Killed on the v7 gate: P3,C4,P6 above their Kbar anchors and C7=6.062>theta.",
    ["Pfaffian orientation graph capacity matching", "monomer-dimer Pfaffian fermionic Gaussian", "Kasteleyn Pfaffian Shannon capacity", "Vrana W32.3"],
)
