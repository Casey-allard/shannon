import json, os, textwrap
from pathlib import Path
root=Path('candidates')

BASE = '''#!/usr/bin/env python3
"""Self-contained Species-2 evaluator for {cid}.

The nine gate graphs are all vertex-transitive.  Exact base invariants used below:
  * theta(Kbar_m)=m, theta(K_m)=1;
  * theta(C_n)=n*cos(pi/n)/(1+cos(pi/n))  (Lovasz, odd cycle);
  * theta(Cbar7)=7/theta(C7) (vertex-transitive complement duality theta(G)theta(bar G)=n);
  * theta is multiplicative under strong products: theta(G boxtimes H)=theta(G)theta(H);
  * alpha(C5)=2, alpha(C7)=3, alpha(Cbar7)=2,
    alpha(C5^2)=5, alpha(C7^2)=10, alpha(C7 x Cbar7)=7 (exact MILP values);
  * chi_bar_f(G)=|V(G)|/omega(G) for vertex-transitive G, omega(C5^2)=4,
    omega(C7^2)=4, omega(C7 x Cbar7)=6; chi_bar_f(C7)=7/2, chi_bar_f(Cbar7)=7/3.
All arithmetic is double precision and deterministic.
"""
from __future__ import annotations
import json
import math


def base_table():
    sq5 = math.sqrt(5.0)
    t = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    tb = 7.0 / t
    t9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    return {{
        "Kbar_2": dict(n=2, theta=2.0, theta_bar=1.0, alpha=2.0, alpha_bar=1.0, chibarf=2.0, chibarf_bar=1.0),
        "Kbar_3": dict(n=3, theta=3.0, theta_bar=1.0, alpha=3.0, alpha_bar=1.0, chibarf=3.0, chibarf_bar=1.0),
        "Kbar_4": dict(n=4, theta=4.0, theta_bar=1.0, alpha=4.0, alpha_bar=1.0, chibarf=4.0, chibarf_bar=1.0),
        "P3": dict(n=3, theta=2.0, theta_bar=2.0, alpha=2.0, alpha_bar=2.0, chibarf=2.0, chibarf_bar=2.0),
        "C4": dict(n=4, theta=2.0, theta_bar=2.0, alpha=2.0, alpha_bar=2.0, chibarf=2.0, chibarf_bar=2.0),
        "P6": dict(n=6, theta=3.0, theta_bar=2.0, alpha=3.0, alpha_bar=2.0, chibarf=3.0, chibarf_bar=2.0),
        "C9": dict(n=9, theta=t9, theta_bar=9.0 / t9, alpha=4.0, alpha_bar=2.0, chibarf=4.5, chibarf_bar=2.25),
        "Pet": dict(n=10, theta=4.0, theta_bar=2.5, alpha=4.0, alpha_bar=2.0, chibarf=5.0, chibarf_bar=2.5),
        "C5": dict(n=5, theta=sq5, theta_bar=sq5, alpha=2.0, alpha_bar=2.0, chibarf=2.5, chibarf_bar=2.5),
        "C7": dict(n=7, theta=t, theta_bar=tb, alpha=3.0, alpha_bar=2.0, chibarf=3.5, chibarf_bar=7.0 / 3.0),
        "Cbar7": dict(n=7, theta=tb, theta_bar=t, alpha=2.0, alpha_bar=3.0, chibarf=7.0 / 3.0, chibarf_bar=3.5),
        "C5_sq": dict(n=25, theta=5.0, theta_bar=5.0, alpha=5.0, alpha_bar=4.0, chibarf=6.25, chibarf_bar=5.0),
        "C7_sq": dict(n=49, theta=t * t, theta_bar=49.0 / (t * t), alpha=10.0, alpha_bar=4.0, chibarf=12.25, chibarf_bar=4.9),
        "C7_x_Cbar7": dict(n=49, theta=7.0, theta_bar=7.0, alpha=7.0, alpha_bar=6.0, chibarf=49.0 / 6.0, chibarf_bar=7.0),
    }}


def compute_values():
    table = base_table()
    vals = {{}}
    for key, d in table.items():
{body}
    return vals


def main() -> int:
    print(json.dumps({{"species": "species2", "candidate_id": "{cid}", "values": compute_values()}}, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''

CANDIDATES = [
    dict(
        cid="P2-W05-COMP-THETA",
        body='        vals[key] = float(d["theta_bar"])',
        claim="Complement-gadget Lovasz theta phi(G)=theta(bar G) is exactly multiplicative on the three strong-product gate pairs (phi(C5^2)=5=phi(C5)^2, phi(C7^2)=(7-theta(C7))^2, phi(C7 x Cbar7)=7=phi(C7)phi(Cbar7)), passes C5 and both C7/Cbar7 strict targets, but fails Gate 1 normalization on every edgeless graph: phi(Kbar_m)=1<m, smallest witness Kbar_2 with phi=1<2.",
        definitions="For every graph G let bar G be its complement (the fixed-gadget complement composition). Define phi(G)=theta(bar G), the Lovasz theta of the complement graph, computed exactly on the nine gate graphs from the closed forms in the evaluator header. No free parameters.",
        novelty=dict(closest_buckets=[3,10], why_not_any_closed_bucket="It is the known Lovasz theta point applied to the complement gadget (no new relaxation or cone): it is killed by the required normalization phi(bar K_m)>=m, so it is a kill record for the complement-composition repair attempt, not a new engine outside Buckets 1-28.", prior_art_queries=["Vrana affine cone complement duality theta(C7) theta(Cbar7)=7", "Lovasz theta disjoint union join lexicographic product composition identities", "complement graph gadget normalized spectral point C7"]),
    ),
    dict(
        cid="P2-W05-JOIN-COMP-THETA",
        body='        vals[key] = float(max(d["theta"], d["theta_bar"]))',
        claim="The join-with-complement gadget phi(G)=theta(G join bar G) equals max(theta(G),theta(bar G)) by the exact join identity, passes Kbar_m=m, C5=sqrt5, Cbar7=3.317667>2.109916, all three product inequalities and complement duality, but fails the strict C7 gate with value exactly theta(C7)=vartheta(C7) and margin 0: it cannot beat Lovasz theta. It also violates co-homomorphism monotonicity on Cbar7<=P6.",
        definitions="For every graph G define phi(G)=theta(G join bar G), where join adds every edge between the two vertex copies. By the SDP block-diagonal proof theta(G join H)=max(theta(G),theta(H)), so phi(G)=max(theta(G),theta(bar G)); on the nine gate graphs this is evaluated from exact closed-form theta values.",
        novelty=dict(closest_buckets=[3,10], why_not_any_closed_bucket="Uses only the standard Lovasz SDP and the exact join identity, with no new cone. It reaches the boundary theta(C7) but not strictly below it; recorded as a kill for join-based asymmetry.", prior_art_queries=["Lovasz theta join graph formula max", "theta(G join H)=max(theta(G),theta(H)) proof", "Vrana curvature asymmetry complement theta join"]),
    ),
    dict(
        cid="P2-W05-CONE-THETA",
        body='        vals[key] = float(d["theta"])',
        claim="Cone (K1-join) composition phi(G)=theta(G join K1) equals theta(G) exactly (join identity), so it reproduces the Lovasz boundary point: phi(C7)=vartheta(C7) with margin 0, phi(Cbar7)=2.109916264174742 with margin 0, and it is not a strict survivor; all Kbar_m=m, C5=sqrt5 and product inequalities hold with equality.",
        definitions="For every graph G define phi(G)=theta(G join K1), the theta of the cone over G (adding one universal vertex). Since theta(G join H)=max(theta(G),theta(H)) and theta(K1)=1<=theta(G), phi(G)=theta(G); the nine gate values are computed from exact closed-form theta expressions.",
        novelty=dict(closest_buckets=[3], why_not_any_closed_bucket="This is the known Lovasz theta point with a cone gadget; the join identity shows the gadget does nothing. It is killed by strict boundary equalities at C7 and Cbar7, so it is a duplicate/negative kill record only.", prior_art_queries=["theta cone over graph universal vertex Lovasz", "Lovasz theta join formula max", "fixed gadget cone spectral point C7"]),
    ),
    dict(
        cid="P2-W05-ALPHA",
        body='        vals[key] = float(d["alpha"])',
        claim="The independence-number functional phi(G)=alpha(G) has Kbar_m=m, C7=3<vartheta(C7), Cbar7=2<2.109916, but fails Gate 2 at C5 (2<sqrt5), Gate 3 at Cbar7 and Gate 1 submultiplicativity at all three products: alpha(C5^2)=5>2^2=4, alpha(C7^2)=10>3^2=9, alpha(C7 x Cbar7)=7>3*2=6.",
        definitions="For every graph G let phi(G)=alpha(G), the maximum size of an independent set, evaluated exactly on the nine gate graphs (values 2,3,4 for Kbar_2,3,4; 2,3,2 for C5,C7,Cbar7; 5,10,7 for C5^2, C7^2, C7 x Cbar7). It is the classical Shannon-capacity lower-bound functional, not a spectral upper bound.",
        novelty=dict(closest_buckets=[1,7], why_not_any_closed_bucket="alpha(G) is the standard independence number (the Shannon capacity lower bound), not a new upper-bound engine. It is retained as the canonical Gate-1 submultiplicativity and Gate-2 kill record.", prior_art_queries=["independence number supermultiplicative strong product C5^2", "Shannon capacity alpha submultiplicativity fails C7", "Lovasz theta sandwich independence number"]),
    ),
    dict(
        cid="P2-W05-CHIBARF",
        body='        vals[key] = float(d["chibarf"])',
        claim="The fractional clique cover chi_bar_f gives Kbar_m=m, C5=2.5>=sqrt5, Cbar7=7/3>2.109916, exact multiplicativity on the three products (C5^2=6.25=2.5^2, C7^2=12.25=3.5^2, C7 x Cbar7=49/6=(7/2)(7/3)) and complement product 49/6>7, but fails Gate 3 at C7 because phi(C7)=7/2=3.5 > vartheta(C7)=3.3176672073940954 (excess 0.1823327926059046).",
        definitions="For every graph G define phi(G)=chi_bar_f(G), the fractional clique cover number (minimum total clique weight covering every vertex). On the nine vertex-transitive gate graphs chi_bar_f(G)=|V(G)|/omega(G); values are 2,3,4; 5/2,7/2,7/3; 25/4,49/4,49/6.",
        novelty=dict(closest_buckets=[1,16], why_not_any_closed_bucket="Known fractional clique cover/ fractional Haemers-scale bound (nonnegative clique packing, Buckets 1 and 16), not a new engine. It is a baseline kill: C7=7/2 exceeds vartheta(C7) by 0.1823.", prior_art_queries=["fractional clique cover C7 value 7/2", "fractional Haemers bound chi_bar_f vertex-transitive", "Vrana affine cone known non-theta points"]),
    ),
    dict(
        cid="P2-W05-MONO-COMP-ARTIFACT",
        body='        vals[key] = float(d["n"] * (d["theta_bar"] ** (2.0 / 3.0)) / (d["alpha_bar"] ** (9.0 / 5.0)))',
        claim="The normalized complement-gadget monomial phi(G)=|V(G)|*theta(bar G)^(2/3)/alpha(bar G)^(9/5) passes the old nine-key v3 gate (C7=3.306898469046, margin 0.010768738348; Cbar7=2.155269889597; C5=2.455308196290; Kbar_m=m; equalities on all three products; product 7.127258698288) but fails the v5 validity checks on P3, C4 and P6: phi(P3)=3*2^(-17/15)=1.367583732837<2, phi(C4)=4*2^(-17/15)=1.823444977116<2, phi(P6)=6*2^(-17/15)=2.735167465675<3; it also fails validity at K2: phi(K2)=2^(-2/15)=0.911722488558<1=alpha(K2).",
        definitions="For every graph G define phi(G)=|V(G)| * theta(bar G)^(2/3) / alpha(bar G)^(9/5), a power-law normalization of the Lovasz theta and independence number of the complement gadget. On the nine gate graphs all base quantities are exact closed forms (vertex-transitive identities theta(G)theta(bar G)=|V(G)|, alpha(bar C7)=3, etc.). The exponents (2/3, 9/5) were found by a log-linear LP feasibility search over base invariants with the minimal-poset uniform monotonicity constraints.",
        novelty=dict(closest_buckets=[1,3,16], why_not_any_closed_bucket="This is not a proposed spectral engine and not a replay of a closed PSD/rank/entropy bucket: it is an LP-fitted gate-feasibility artifact built from theta and alpha of the complement gadget. It is explicitly killed by the independent validity check alpha(K2)<=phi(K2) (0.9117<1), so it must not be counted as a spectral point.", prior_art_queries=["Lovasz theta power law normalized independence number complement gadget", "monomial strong-product submultiplicative graph invariant", "Vrana affine cone validity alpha(K2)"]),
    ),
]

for c in CANDIDATES:
    cid=c['cid']; d=root/cid; d.mkdir(parents=True, exist_ok=True)
    ev=BASE.format(cid=cid, body=c['body'])
    (d/'evaluate.py').write_text(ev)
    manifest=dict(
        candidate_id=cid, species="species2", claim=c['claim'], definitions=c['definitions'],
        script="evaluate.py", source=dict(pod="pod2_vrana", agent="p2-w05"), novelty=c['novelty'])
    (d/'manifest.json').write_text(json.dumps(manifest, indent=2)+"\n")
print("wrote", len(CANDIDATES), "candidates")
