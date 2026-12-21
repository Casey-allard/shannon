#!/usr/bin/env python3
"""Create candidate directories (manifests + self-contained evaluators)."""
import json, textwrap
from pathlib import Path

BASE = Path(__file__).resolve().parent / "candidates"
BASE.mkdir(parents=True, exist_ok=True)

COMMON = '''#!/usr/bin/env python3
"""{doc}

Self-contained deterministic Species-2 evaluator.  Prints one JSON object with
the nine gate-graph values {cid}.
"""
from __future__ import annotations
import json
import math
import numpy as np

TOL = 1e-7

def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A

def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C

def empty_graph(m):
    return np.zeros((m, m), dtype=bool)

def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A

def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A

def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M

def gate_graphs():
    C5 = cycle(5); C7 = cycle(7); C7b = complement(C7)
    return {{
        "Kbar_2": empty_graph(2), "Kbar_3": empty_graph(3), "Kbar_4": empty_graph(4),
        "P3": path(3), "C4": cycle(4), "P6": path(6),
        "C9": cycle(9), "Pet": petersen(),
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }}

def spectrum(A):
    return np.linalg.eigvalsh(np.asarray(A, dtype=float))

def counts(e):
    npos = int(np.sum(e > TOL)); nneg = int(np.sum(e < -TOL)); n0 = len(e) - npos - nneg
    return npos, nneg, n0

def inertia(e):
    npos, nneg, n0 = counts(e)
    return float(n0 + min(npos, nneg))

def hoffman(e, n):
    d = float(e[-1]); lmin = float(e[0])
    if abs(d - lmin) < 1e-12:
        return float(n)  # edgeless convention alpha = n
    return n * (-lmin) / (d - lmin)

def phi(A, e, ec, n):
    return {body}

def main():
    vals = {{}}
    for key, A in gate_graphs().items():
        e = spectrum(A); ec = spectrum(complement(A))
        vals[key] = float(phi(A, e, ec, A.shape[0]))
    print(json.dumps({{"species": "species2", "candidate_id": "{cid}", "values": vals}}))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
'''

CANDIDATES = {
    "P2-W07-DEGPLUS1-NULLITY": {
        "doc": "phi(G)=max(deg(G)+1, nullity(A(G))) on regular graphs.",
        "body": "max(float(e[-1]) + 1.0, float(counts(e)[2]))",
        "claim": "Near-miss phi(G)=max(lambda_max(G)+1, nullity(A(G))): passes Gate 2 (C5=3>=sqrt5), Gate 3 (C7=3<vartheta, Cbar7=5>vartheta(Cbar7) with safe margins), complement duality, all three strong-product submultiplicativity equalities and phi(Kbar_m)=m, but fails gate0 bounds C7>=3.258840066218353, C7^2>=10 (phi=9), P6>=3 (phi=2.801938), and is refuted by alpha(K2+2K1)=3 > phi=2 on n=4.",
        "definitions": "For a regular graph G, phi(G) = max(deg(G)+1, n0(A(G))), where deg(G) is the common degree and n0 is the adjacency nullity. On edgeless graphs deg=0 and n0=m so phi(Kbar_m)=m. On all nine gate graphs this is computed from the exact adjacency spectrum.",
        "closest": [2, 3, 20],
        "why": "Pure adjacency-spectrum functional: combines the Perron/spectral-radius degree term deg+1 with eigenvalue multiplicity (nullity); it uses no PSD/SDP/LP relaxation, no rank-based Haemers/fractional rank, no entropy, and no tensor functor. The closed inference it breaks is the assumption that the formal nine-value gate implies validity: the functional passes the formal gate but violates alpha(C7^2)=10 (and alpha(K2+2K1)=3), so it is recorded as a killed gate-only artifact.",
        "queries": ["Hoffman ratio bound complement independence number", "Cvetkovic inertia bound strong product submultiplicativity", "spectral radius n - rho independence number regular graph", "graph energy Estrada index independence number upper bound", "eigenvalue multiplicity rank bound independence number"],
    },
    "P2-W07-INERTIA": {
        "doc": "Cvetkovic inertia bound phi(G)=n0+min(n+,n-) of A(G).",
        "body": "inertia(e)",
        "claim": "Cvetkovic inertia bound phi(G)=n0+min(n+,n-) on the nine gate graphs: phi(C7)=3 < vartheta(C7) but below the certified Theta(C7) lower bound 3.258840066218353 and below sqrt(10); phi(C5)=2 < sqrt(5); strong-product submultiplicativity fails at C5^2 (9 > 4), C7^2 (21 > 9), C7 x Cbar7 (25 > 9).",
        "definitions": "For any graph G with adjacency spectrum having n+ positive, n- negative and n0 zero eigenvalues (tolerance 1e-7), phi(G)=n0+min(n+,n-). This is the Cvetkovic inertia upper bound on alpha(G); normalized so phi(G)>=alpha(G) with equality on C5 and C7.",
        "closest": [2, 3],
        "why": "Uses only the adjacency eigenvalue sign counts (inertia), not PSD projections/SDP (Bucket 3), not rank or Haemers rank (Bucket 2), not entropy or tensor functors. It is a classical valid alpha-bound that breaks submultiplicativity because positive and negative eigenspaces mix under the strong-product eigenvalue rule (1+lambda)(1+mu)-1.",
        "queries": ["Cvetkovic inertia bound independence number", "inertia bound strong product submultiplicativity", "Hoffman ratio bound C7 strong powers"],
    },
    "P2-W07-MAX-HOFFMANC-INERTIA": {
        "doc": "Asymmetric spectral modification phi(G)=max(Hoffman(Gbar), inertia(A(G))).",
        "body": "max(hoffman(ec, n), inertia(e))",
        "claim": "Asymmetric spectral modification phi(G)=max(H(Gbar), I(G)): valid on all nine known alpha values and passes Gate 2 (phi(C5)=sqrt(5)), Gate 3 (phi(C7)=3 < vartheta(C7), phi(Cbar7)=vartheta(C7) > vartheta(Cbar7), both with safe margins) and complement duality; fails gate0 certified C7 lower bound (3 < 3.258840066218353) and strong-product submultiplicativity on C5^2 (9 > 5), C7^2 (21 > 9), C7 x Cbar7 (25 > 9.953).",
        "definitions": "phi(G) = max(H(Gbar), I(G)) where I(G)=n0+min(n+,n-) is the Cvetkovic inertia bound of A(G), and H(Gbar)=n(-lmin(Gbar))/(lmax(Gbar)-lmin(Gbar)) is the Hoffman ratio bound of the complement graph (edgeless convention n). Validity is inherited from I(G); Hoffman on the complement lifts the C5 value to sqrt(5).",
        "closest": [2, 3],
        "why": "Asymmetric spectral hybrid using adjacency eigenvalues of G and its complement; no SDP/PSD theta body (Bucket 3), no rank/Haemers (Bucket 2), no entropy/functor. It breaks the closed-bucket assumption that valid spectral bounds are symmetric under complement; however its inertia component is not submultiplicative under strong products.",
        "queries": ["Hoffman ratio bound complement graph", "Cvetkovic inertia bound independence number", "asymmetric spectral bound C7 complement submultiplicativity"],
    },
    "P2-W07-HOFFMAN": {
        "doc": "Classical Hoffman ratio bound phi(G)=n(-lmin)/(lmax-lmin).",
        "body": "hoffman(e, n)",
        "claim": "Hoffman ratio bound on A(G): phi(C5)=sqrt(5), phi(C7)=vartheta(C7) exactly, phi(Cbar7)=2.517834, phi(P3)=1.5<2; fails gate0 P3>=2, Gate 3 strict margin on C7 (vartheta-phi is 0, below required 1e-9) and strong-product submultiplicativity at C5^2 (6.5738 > 5), C7^2 (14.6316 > 9), C7 x Cbar7 (12.9131 > 7.4596).",
        "definitions": "For a regular graph G on n vertices with adjacency eigenvalues lmax>=...>=lmin, phi(G)=n(-lmin)/(lmax-lmin); for edgeless G set phi(G)=n=alpha(G). This is the Hoffman ratio bound.",
        "closest": [3],
        "why": "Classical Hoffman ratio bound (the Delsarte/Lovasz theta value on edge-transitive cycles); it is not a PSD/SDP relaxation beyond the standard theta value and not a rank or entropy functional. It breaks the assumption that the sharp theta-bound value on C7 can be submultiplicative under strong products: the strong-product spectrum mixes lmax of one factor with lmin of the other.",
        "queries": ["Hoffman ratio bound independence number", "Hoffman bound C7 strong product submultiplicativity", "Lovasz theta Hoffman bound vertex-transitive"],
    },
    "P2-W07-DEGREE-PLUS-ONE": {
        "doc": "Spectral-radius/complement-radius candidate phi(G)=deg(G)+1=n-rho(Gbar).",
        "body": "float(e[-1]) + 1.0",
        "claim": "Candidate phi(G)=lambda_max(G)+1 (=deg+1=n-rho(Gbar) on regular graphs): gives phi(C5)=3, phi(C7)=3, phi(Cbar7)=5 and passes all submultiplicativity equalities on C5^2, C7^2, C7 x Cbar7, but fails phi(Kbar_m)>=m (1<m), gate0 C7>=3.258840066218353, C7^2>=10, P6>=3 (2.801938), and validity alpha(C7^2)=10 > phi=9.",
        "definitions": "For a d-regular graph G on n vertices, phi(G)=d+1=n-rho(Gbar), where rho(Gbar) is the spectral radius of the complement. On Kbar_m (d=0) this gives 1, violating phi(Kbar_m)>=m; on all other gate graphs it equals alpha-upper-bound candidates only accidentally.",
        "closest": [2, 3],
        "why": "Uses only the Perron/spectral-radius degree d of G and complement spectral radius; no PSD/SDP/theta body, no rank or entropy. It breaks the assumption that the spectral-radius certificate n-rho(Gbar) is a valid independence-number upper bound: it already fails phi(Kbar_m)>=m for edgeless graphs and alpha(C7^2)=10.",
        "queries": ["spectral radius upper bound independence number regular graph", "Hoffman ratio bound complement", "C7 squared independence number 10"],
    },
}

for cid, cfg in CANDIDATES.items():
    d = BASE / cid
    d.mkdir(parents=True, exist_ok=True)
    evalsrc = COMMON.format(doc=cfg["doc"], body=cfg["body"], cid=cid)
    (d / "evaluate.py").write_text(evalsrc)
    manifest = {
        "candidate_id": cid,
        "species": "species2",
        "claim": cfg["claim"],
        "definitions": cfg["definitions"],
        "script": "evaluate.py",
        "source": {"pod": "pod2_vrana", "agent": "p2-w07"},
        "novelty": {
            "closest_buckets": cfg["closest"],
            "why_not_any_closed_bucket": cfg["why"],
            "prior_art_queries": cfg["queries"],
        },
    }
    (d / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("created", d)
