#!/usr/bin/env python3
"""Pod-2 duplicate auditor / kill-ledger generator (agent p2-w23, subteam audit_kill_ledger).

Produces one deterministic JSON object on stdout:
  * duplicate audit of the 22 worker mechanisms w01-w22 in ROSTER.md against
    the Master Obstruction Map Buckets 1-28 (closed/duplicate vs legitimate
    new twist vs unclear), with bucket-by-bucket reasons and counts;
  * a rescan of <pod_root>/agents/*/candidates/* and <pod_root>/candidates/*
    through the independent Species-2 verifier `audit_gate.py`;
  * a kill ledger: prior killed mechanisms with exact smallest falsifying
    witnesses (exact rational arithmetic where possible) plus every failing
    runtime candidate with its failed check ids and numeric excess/deficit.

Run from the pod root or from this directory:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    python3 -B -W error agents/p2-w23/script.py > output.json
No timestamp or wall-clock runtime is emitted, so repeated runs on the same
candidate tree are byte-identical.
"""
from __future__ import annotations

import json
import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit_gate  # noqa: E402  (our own independent verifier, same directory)

SQRT5 = audit_gate.SQRT5
VARTHETA_C7 = audit_gate.VARTHETA_C7
VARTHETA_C7_COMP = audit_gate.VARTHETA_C7_COMP
THETA_LOWER = 3.258840066218353
THETA_D0 = 3.2588407547461085


def dec(fr: Fraction, prec: int = 24) -> str:
    return audit_gate._dec(fr, prec)


def rec(fr: Fraction) -> dict:
    return {
        "exact_rational": f"{fr.numerator}/{fr.denominator}",
        "exact_decimal": dec(fr),
        "float": float(fr),
    }


def fl(x: float, digits: int = 16) -> float:
    return float(f"{x:.{digits}g}")


# ---------------------------------------------------------------------------
# 1. Roster-mechanism duplicate audit (w01-w22)
# ---------------------------------------------------------------------------
VERDICT_CLOSED = "closed_duplicate"
VERDICT_NEW = "legitimate_new_twist"
VERDICT_UNCLEAR = "unclear"

ASSIGNMENTS = [
    {
        "worker": "p2-w01",
        "subteam": "twisted_tensor",
        "mechanism": "Twisted / graded non-Kronecker tensor composition laws on anti-blocking cones",
        "verdict": VERDICT_NEW,
        "closest_buckets": [6, 14, 24],
        "reason": (
            "A graded/non-Kronecker composition C(G) tensor_tau C(H) subset C(G boxtimes H) is not one of the "
            "classified scalar strong-product 3-tensor functors of Bucket 24 (which forces the only nontrivial scalar "
            "functors to be 0-1 valued: Clique3 F=7.000, P3 F=6.349 on C7) nor Bucket 14's D7-symmetric clique "
            "functor T_G^(3)(c) (F_(1/3)=7.000000). It explicitly breaks the Kronecker-closure assumption. Duplicate "
            "risk becomes total if the object is a scalar 3-tensor functor (Buckets 14/24 auto-rejected) or if the "
            "twist is a gauge coboundary. Must be non-scalar, anti-blocking-valid and satisfy C(G) tensor_tau C(H) "
            "subset C(G boxtimes H) on C5_sq, C7_sq and C7_x_Cbar7."
        ),
    },
    {
        "worker": "p2-w02",
        "subteam": "poset_closure",
        "mechanism": "Minimal-poset {K2,P6,C5,C7,Cbar7,C9,Pet} P1-P4 linear/SDP closure",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [3, 27],
        "reason": (
            "Duplicate of the exact Vrana affine-cone computation in map section 4 / section 5 Target (b) (exp90): "
            "the finite scalar P1-P4 cone on {C5,C7,Cbar7,C9,Cbar9,C11,Cbar11,Pet,Petbar} is already characterized "
            "(complement squeeze 7/phi(C7) <= phi(Cbar7) <= phi(C5) <= 2.5; the curvature campaign rechecked the "
            "(C7,Cbar7,P6,C5) scalar cone and found it admits an explicit beating tuple, so the linear closure cannot "
            "certify a contradiction). Any SDP lift over convex corners is a Hilbert-space PSD relaxation (Bucket 3, "
            "auto-rejected l2/Hilbert family) or a fixed-level Lasserre/Terwilliger SDP (Bucket 27, auto-rejected)."
        ),
    },
    {
        "worker": "p2-w03",
        "subteam": "antiblocking_cuts",
        "mechanism": "STAB(G)^degree base cone + orbit-asymmetric multiplicative cuts (pyramid-cap variants)",
        "verdict": VERDICT_UNCLEAR,
        "closest_buckets": [1, 14],
        "reason": (
            "The STAB(C7)^degree pyramid-cap reduction is already in map section 5 Target (b) (exp104-exp105b): "
            "outside sum w_i>2, CLIQUE(C7)=TH(Cbar7)=C(C7)=STAB(C7)^degree identically (zero width on 8/11 "
            "non-uniform rays); inside the cap the minimal pyramid K(r0) survives all self-powers up to r0=1/Theta(C7) "
            "(sum 2.148003 vs TH(Cbar7)=2.109916) and cross-graph pinches leave the bulge unobstructed (only the "
            "diagonal Delta of C7 boxtimes Cbar7 pins 3.317667 if C(Cbar7)=TH(C7)). Re-parameterized pyramid-cap "
            "variants are duplicates of Bucket 1. What remains is exactly the map's missing lemma (a genuinely new "
            "diagonal-cancelling orbit-asymmetric multiplicative cut). Unclear because the roster does not distinguish "
            "a new cut from a cap variant."
        ),
    },
    {
        "worker": "p2-w04",
        "subteam": "vertex_weighted",
        "mechanism": "Orbit/vertex-weighted theta with local homomorphism-count weights",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [3, 17, 21],
        "reason": (
            "Vertex-weighted theta is a PSD/Hilbert-space SDP: Bucket 3 auto-rejects l2/Hilbert PSD families, every "
            "contractive l2 projection is Hermitian and symmetrizes to theta, and C7 is vertex-transitive so the "
            "uniform optimum gives vartheta(C7). Orbit weights collapse to uniform; homomorphism-count weights are "
            "multiplicative under disjoint union but not under the strong product, so they fail Gate 1 unless turned "
            "into a polynomial cone. Weighted Fourier variants are closed by Bucket 17 (single-kernel L^{2q} Holder "
            "and codim-1 Bohr bias: ratio 1.000000 at d=1,2,3 for gamma=0.68, codim-1 loses at most constant 1/7) and "
            "Bucket 21 (weighted g-Parseval water-filling: Phi_2<=1.5225>1, d->infinity rate 6.2526 vs 2.1099)."
        ),
    },
    {
        "worker": "p2-w05",
        "subteam": "gadget_composition",
        "mechanism": "Fixed-gadget graph compositions (join, disjoint union, lexicographic, Mycielski)",
        "verdict": VERDICT_NEW,
        "closest_buckets": [4, 7, 28],
        "reason": (
            "Fixed non-product gadgets are not one of the 28 listed closed engines and not a scalar 3-tensor functor "
            "or Haemers rank. But disjoint-union additivity is Bucket 7's entropic/cover regime, catalytic products "
            "are killed by Bucket 28 (Bukh-Cox multiplicativity of H_f^F: catalytic Haemers >=3.5), and generic "
            "join/lexicographic/Mycielski composition is not strong-product compatible because C(G boxtimes H)=C(G) "
            "tensor C(H) is not the gadget product. Legitimate only with a concrete gadget-valued composition that "
            "proves submultiplicativity and passes all three gates on the nine graphs; otherwise it is a known bound "
            "in disguise."
        ),
    },
    {
        "worker": "p2-w06",
        "subteam": "hom_invariants",
        "mechanism": "Homomorphism-count / flag-density multiplicative invariants",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [6, 19, 22],
        "reason": (
            "Hom(G,H) is multiplicative under the categorical/direct product, not the strong product boxtimes; raw "
            "hom-count or flag-density invariants therefore generally fail Gate 1 (C5_sq, C7_sq, C7_x_Cbar7). Turning "
            "flag densities into an upper-bound engine gives a degree-3/4 polynomial/SOS cone: Bucket 6, already "
            "closed by the diagonal-positivity vs slot-misalignment dichotomy and by weak-clique/tensor closures. "
            "Prior MS-W1-6 (P4-H2.v1) retired signed finite Hom^circle polynomials and Hashimoto/p-Motzkin-Straus "
            "(fail W32/G1/G2). Lower-order additive-energy/flag variance routes are Buckets 12 and 19; 3-point "
            "S3/phase efficiency is Bucket 22 (eff=0.289 at d=3, S3_abs has 10x surplus on real d=7 code)."
        ),
    },
    {
        "worker": "p2-w07",
        "subteam": "spectral_radius",
        "mechanism": "Spectral/inertia asymmetric bounds (Hoffman, Cvetkovic, energy)",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [3, 9, 13, 23],
        "reason": (
            "For C7 the Hoffman ratio bound equals the Lovasz theta value 7*cos(pi/7)/(1+cos(pi/7))="
            "3.3176672073940954 exactly (Bucket 3 adjacency-eigenratio/Hilbert theta; Bucket 9 Fourier/eigenvalue "
            "closures). Cvetkovic inertia/energy variants contain no signed-cancellation mechanism beyond the same "
            "spectrum; prior SEMINAR2 #114 showed inertia blows up to 3^d/2,5^d/2 and fixed-k wedges collapse. "
            "Non-Hermitian/skew spectral radius fails Gate 1 (cycle8 Thm B8.2: C5<=2, C5_sq>=5). Schatten-p pinching "
            "is Bucket 13 (collapses inside TH(Gbar)), and Bucket 23's quasi-norm is locked >=3.5>theta."
        ),
    },
    {
        "worker": "p2-w08",
        "subteam": "renyi_entropy",
        "mechanism": "Renyi-order-q / entropy-regularized fractional-cover functionals",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [3, 7, 24],
        "reason": (
            "Entropy-regularized fractional covers are the classical channel/chain-rule regime of Bucket 7: Jensen "
            "gives capacity >= log chibar_f; Shannon, Zhang-Yeung (all 24 perms) and Ingleton LPs on C7^2 give "
            "<=10.5 -> rate 3.5; the fractional-edge-cover polymatroid achieving chibar_f^{d-1}*alpha is itself "
            "Ingleton-valid. Renyi-order-q theta_alpha is Bucket 3's Mghirbi-Douglas continuum in the "
            "entanglement-assisted spectrum with theta_alpha>=theta; prior cycle23 Thm B23.2 proved Vrana "
            "E_alpha^QR(G)>=theta(G) on C7, C7_sq and Haemers27 with vertex-transitive corner collapse. No classical "
            "point below theta arises from Renyi regularization."
        ),
    },
    {
        "worker": "p2-w09",
        "subteam": "coboundary_twist",
        "mechanism": "Asymmetric skew-splitting / coboundary perturbations of theta on the Vrana axioms",
        "verdict": VERDICT_NEW,
        "closest_buckets": [3, 10, 24],
        "reason": (
            "A gauge-inequivalent coboundary/skew perturbation of theta that preserves P1-P4 and changes values is "
            "not literally one of the listed closures: Bucket 3 closes Hermitian PSD contractive projections, Bucket "
            "10 closes non-self-dual matrix cones whose duals fail tensor closure, Bucket 24 closes cone-Bessel / "
            "Peirce-order / scalar 3-tensor constructions. However prior Cycle 9/11 blocked one-sided convex-corner "
            "deformations at finite products by complement-duality locks (theory_audit.md section 0.6), and any "
            "coboundary (gauge-equivalent to theta) is a duplicate of Bucket 3. Must exhibit a non-coboundary twist "
            "satisfying C(G) tensor C(H) subset C(G boxtimes H) on all three Gate-1 products."
        ),
    },
    {
        "worker": "p2-w10",
        "subteam": "weighted_clique_cover",
        "mechanism": "Weighted fractional clique covers + odd-hole/clique LP closures",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [1, 8],
        "reason": (
            "Weighted fractional clique cover is chibar_f, which Bucket 1 pins at n/2=3.5 on C7 (nonnegative weights "
            "cannot give signed cancellation), and the Delsarte/Cohn-Elkies LP equals theta'=theta because the "
            "optimal X_th is entrywise nonnegative (Bucket 10). The exact odd-hole+clique LP phi_OH was already "
            "killed in the curvature campaign: phi_OH(C5)=2<sqrt5 (Gate 2 deficit 0.2360679775), "
            "phi_OH(C5^2)=25/4>4 (excess 2.25), and the all-n collapse theorem gives phi_OH(C7^n)=(7/2)^n for n>=2. "
            "Char-p/slice-rank repairs are Bucket 8 (flattening rank >=minrk_F(C7)=4; circulant (6,6,7) on C7)."
        ),
    },
    {
        "worker": "p2-w11",
        "subteam": "magnetic_fourier",
        "mechanism": "Complex / magnetic-phase Fourier PSD cone symbols on circulant graphs",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [3, 5, 9, 22],
        "reason": (
            "A Hermitian PSD cone symbol on a circulant is still a Hilbert-space PSD relaxation (Bucket 3, "
            "auto-rejected l2/PSD family); theta's optimal primal zeros on C7 are modes {1,2,5,6} and its dual is "
            "entrywise nonnegative, so complex phase multiples do not lower theta. Non-Hermitian magnetic symbols "
            "lose PSD and enter the Krein-space regime of Bucket 5 (packing violated at signature (3,1): 1.038992>1). "
            "Phase-coherence/3-point phase functionals are Bucket 22 (S3_abs has 10x surplus on the real d=7 code), "
            "and Fourier/eigenvalue hypercontractivity is Bucket 9 (at e=1 Lambda_neg=+0.6726, 1.9594^d headroom "
            "vs tight C5 +0.6318)."
        ),
    },
    {
        "worker": "p2-w12",
        "subteam": "asymmetric_norms",
        "mechanism": "Non-self-dual operator/Banach tensor-norm dual families on fitting matrices",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [2, 4, 13, 15, 23, 24],
        "reason": (
            "Union of already-sealed norm families: Bucket 4 (Ando: contractive lp projections for p!=2 are disjoint "
            "blocks -> chibar_f, ||A||_{p->q}->1 for p<=q, and p>q breaks boxtimes via ||H2||_{inf->1}=2 vs "
            "||H2^{tensor 2}||_{inf->1}=8>4), Bucket 15 (asymmetric lp->lq p>q minimizes at A=I_n -> trivial C5=5, "
            "C7=7; biorthogonal handles <u_i,v_i>=1 force u_i=v_i), Bucket 13 (Schatten-p pinching p>=1), Bucket 23 "
            "(Schatten-p quasi-norm 0<p<1 locked >=3.5 by Weyl sum sigma_j>=7k plus rk>=3.5k), Bucket 24 "
            "(cone-Bessel ratio 50.25>>1; Peirce/Koecher-Vinberg -> theta), and Bucket 2 (Haemers/CVZ rank)."
        ),
    },
    {
        "worker": "p2-w13",
        "subteam": "tropical",
        "mechanism": "Tropical / max-plus spectral and clique-cover functionals",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [1, 10, 28],
        "reason": (
            "Signed tropical hyperfield rank is explicitly closed by Bucket 28: rk_TS(I4)<=3 (explicit verified "
            "rank-3 factorization), so it fails Gate 1 already at Kbar_4 (validity Kbar_4>=4 deficit >=1). "
            "Tropical/max-plus spectral radii and clique covers are nonnegative/idempotent-semiring constructions "
            "without signed cancellation and collapse to chibar_f=3.5 (Bucket 1; prior sem4_spec: purely nonnegative "
            "/ tropical / Boolean relaxations cannot distinguish C7 from a half-shifted 3.5-cycle), or to the "
            "3-tensor projective-norm regime of Bucket 10 (||T||_pi >= n = 7)."
        ),
    },
    {
        "worker": "p2-w14",
        "subteam": "polynomial_cones",
        "mechanism": "Asymmetric slot-weighted degree-3/4 polynomial cones (non-SOS)",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [6, 24, 27],
        "reason": (
            "Bucket 6 is exactly the closure of higher-degree polynomial/tensor cones: raw cubic Garding=COP3 gives "
            "psi3(C5)=2.001, psi3(C7)=3.018, C5^2 ratio 0.6412 (Gate-1 failure); degree-3 SOS K_{3,SOS} has "
            "min_simplex=-725,220 on C5^2; degree-4 pure SOS K_{4,SOS} has min(Z>=0)=-0.0053 and min(real)=-7.65e7 "
            "on C5^2. The diagonal-positivity vs slot-misalignment dichotomy covers slot-weighted variants: "
            "unsymmetrized slot triples force positive non-edge diagonals (T_kii>=c, T_ijij>=c) while S_d "
            "symmetrization blows up negatively on misaligned slot pairings in T tensor T. Bucket 24 forces scalar "
            "3-tensor functors to 0-1 values; Bucket 27 closes fixed-level Lasserre lifts."
        ),
    },
    {
        "worker": "p2-w15",
        "subteam": "hybrid_envelope",
        "mechanism": "Obstruction table for known bounds + min/max/geometric hybrid constructions",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [1, 3, 7],
        "reason": (
            "The obstruction table is the master map itself (Buckets 1-28). Hybrids of known bounds cannot enter the "
            "target window: if f,g are spectral points, the log-convex combination F_t=(1-t)F_f+tF_g is again one "
            "with f_t(C7)>=min(f(C7),g(C7))>=theta(C7) (curvature README section 2.3); the complement-reflection "
            "mixture F_t passes the C7/Cbar7 scalar window but fails normalization on Kbar_2 (2^{1-t}<2) and "
            "validity on P6 (3^{1-t}2^t<3<alpha(P6)). Pointwise min of submultiplicative bounds is not "
            "submultiplicative; pointwise max is submultiplicative but stays >=theta. Prior cycle23 Thm B23.2 closed "
            "Vrana corner interpolations and cycle8 Thm B8.1 closed TH-VP radial/geometric/gap interpolations."
        ),
    },
    {
        "worker": "p2-w16",
        "subteam": "graph_limits",
        "mechanism": "Fraction-graph / circulant limit perturbation of theta and its dual corner",
        "verdict": VERDICT_UNCLEAR,
        "closest_buckets": [3, 9, 18, 27],
        "reason": (
            "A graphon/fraction-graph theta is still a Hilbert-space PSD relaxation (Bucket 3); circulant/Fourier "
            "limit perturbations fall under Bucket 9's Fourier spectral closure or Bucket 18's multi-mode Bohr-set "
            "dichotomy (blocked without an inverse theorem ruling out flat-spectrum independent sets: d=4, M=95 at "
            "3.122/dim has max|xhat|=0.2987, L4=0.6389, b=1 mass drops 63.4%->24.2%). The asymptotic fixed-level "
            "kill (Bucket 27: ratio -> 1 - O(k(3/7)^d)) removes finite-dimensional perturbations. Legitimate only if "
            "the limit object is non-Hilbert and not a known above-theta functional; as stated it is unclear that any "
            "limit value below theta can satisfy C(G boxtimes H)<=C(G)C(H)."
        ),
    },
    {
        "worker": "p2-w17",
        "subteam": "nonconvex_union",
        "mechanism": "Unions/intersections of anti-blocking cones and non-convex tensor closure",
        "verdict": VERDICT_UNCLEAR,
        "closest_buckets": [1, 5, 10, 24],
        "reason": (
            "Vrana's exact correspondence (map section 5 Target (b)) identifies spectral points with convex "
            "anti-blocking body families/entropies; a non-convex union does not itself give a concave F (P1), and "
            "its upper convex envelope is a convex corner already governed by Bucket 1 (STAB^degree), Bucket 24 "
            "(Cone-Bessel / Peirce-order; Koecher-Vinberg symmetry -> theta) or Bucket 10 (non-self-dual matrix cones "
            "whose duals fail tensor closure). Intersections of tensor-closed anti-blocking cones remain inside the "
            "same convex-corner framework. Unclear because the roster specifies no non-convex closure surviving "
            "P1/P2; convexification returns to closed ground."
        ),
    },
    {
        "worker": "p2-w18",
        "subteam": "poset_stress",
        "mechanism": "C9/Pet/P6 co-homomorphism stress tests and P3/P4 violations of crossed values",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [3, 14, 27],
        "reason": (
            "Verification/stress-test task, not an upper-bound mechanism. Map section 4 (exp90) already gives the "
            "exact Vrana affine-cone signature on {C5,C7,Cbar7,C9,Cbar9,C11,Cbar11,Pet,Petbar} with all "
            "co-homomorphisms (Cbar7<=C5<=C7, etc.) and strong-product bounds, plus universal P6 values "
            "F(C7,P6)=log2 3 and F(Cbar7,P6)=log2 2 (with the balanced-code/strong-splitting proof in the curvature "
            "campaign). Prior cycle23 Thm B23.2 / cycle11 Thm B11.1 closed 2-copy Vrana convex corners and Vrana "
            "E_alpha corners. Useful only as a falsifier harness (P3 on Kbar_2/Kbar_3, P4 co-homomorphism "
            "monotonicity, e.g. phi_rect fails P4 on P4<=Kbar_2: 3>2)."
        ),
    },
    {
        "worker": "p2-w19",
        "subteam": "orbit_sdp",
        "mechanism": "Strong-product orbit-level SDP/LP feasibility of an asymmetric value point",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [3, 20, 25, 26, 27],
        "reason": (
            "Finite orbit-reduced SDP/LP feasibility is exactly the auto-rejected fixed-level/finite-dimensional SDP "
            "family: Bucket 3 (PSD/Hilbert); Buckets 20/25 (degree-2 Shor/RLT-2 + edge-zero: LP max x0 climbs "
            "0.6039->0.7888->1.0000, exact Q(s) RLT-2 gives Phi_2<=0.7677, +CxC tightens, +edge=0 infeasible at "
            "d=1,2,3, but all variants saturate at 1.000000 for d>=4 so feasibility at any rho<theta fails already at "
            "d=4); Bucket 26 (UOR degree-4 frame superoperator 7/lambda_max(G^{circ 2})=4.3318 plus all 2-point "
            "triangle/subcube-alpha/fiber x clique cuts still leaves Phi_4=Phi_5=Phi_6=1.000000); Bucket 27 "
            "(orbit-reduced Terwilliger theta_3: C5=2, C5^2=5, C7=3, C7^2=10.259283, C7^3=35.127881, ratio "
            "0.9043->0.9321->0.9620->1.0000)."
        ),
    },
    {
        "worker": "p2-w20",
        "subteam": "rank_asymmetry",
        "mechanism": "Asymmetric field-weighted / multiset-rank Haemers variants + duplicate audit",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [2, 8, 16, 23, 28],
        "reason": (
            "Haemers rank is closed across all fields: Buckets 2/16 give H_f^F(C5)=5/2, H_f^F(C7)=7/2, "
            "H_f^F(C9)=9/2, H_f^F(Cbar7)>=7/3 over every field, skew field/division ring and II1 von Neumann factor "
            "(submodular dimension), locked at 3.5>theta. Bucket 28: Bukh-Cox multiplicativity of H_f^F forces "
            "minrk_F(C7^2)>=12.25 -> >=13 and kills catalytic Haemers (>=3.5); signed tropical rank fails Gate 1. "
            "Bucket 8 char-p P3 slice rank: circulant min flattening rank (4,4,5) on C5, (6,6,7) on C7 over F2,F3; "
            "general flattening rank >=minrk_F(C7)=4; Sawin-Tao values 3.4530 / 3.4382 / 3.3594 / 3.0567. Bucket 23 "
            "Schatten-p quasi-norm locked >=3.5. Field weighting cannot lower 7/2."
        ),
    },
    {
        "worker": "p2-w21",
        "subteam": "entropic_channel",
        "mechanism": "Channel/entropy optimization with graph-dependent cost tilts",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [3, 7, 17],
        "reason": (
            "Classical channel/entropy optimization is Bucket 7: capacity >= log chibar_f (Jensen), and the "
            "multi-letter Shannon + Zhang-Yeung (all 24 perms) + Ingleton LP on C7^2 gives <=10.5 -> rate 3.5; "
            "proper induced subgraphs of C7 are forests (Theta(H)>=|V(H)|/2) and the fractional-edge-cover "
            "polymatroid achieving chibar_f^{d-1}*alpha is Ingleton-valid. Graph-dependent cost tilts remain a "
            "classical channel/chain-rule functional; nonclassical Renyi theta_alpha and Vrana E_alpha^QR are "
            "Bucket 3/23 (theta_alpha>=theta, E_alpha^QR>=theta); single-mode Bohr/codim-1 bias is Bucket 17 (loses "
            "at most constant 1/7, ratio -> 1.000000)."
        ),
    },
    {
        "worker": "p2-w22",
        "subteam": "lagrangian",
        "mechanism": "Fractional Motzkin-Straus / Lagrangian and complement-Lagrangian functionals",
        "verdict": VERDICT_CLOSED,
        "closest_buckets": [1, 9],
        "reason": (
            "Motzkin-Straus/Lagrangian upper bounds on C7 are Bucket 9: N(e)=I+eA_{C7} spectra and the exact "
            "type-class saddle (exp94-exp98) leave Lambda_neg=+0.6726 (1.9594^d headroom) vs tight C5 +0.6318; at "
            "e=1 Motzkin-Straus is tautological with alpha (1/alpha = min x^T(I+A)x) and first-order "
            "E_1>=d/cos(pi/7) is O(d) against 2.11^d bulk modes. Prior cycle24 Thm B24.1 retired all non-PSD "
            "Motzkin-Straus homotopies, K^(0)/K^(1), Horn cones and P1 tensor N; P4-H2.v1 retired p-Motzkin-Straus "
            "(W32/G1/G2 fail). Fractional clique-cover/Lagrangian relaxations are Bucket 1 (chibar_f=3.5)."
        ),
    },
]
# fix the worker id integer-vs-string consistency: all are 'p2-wNN' already.
for _a in ASSIGNMENTS:
    _a["worker_id"] = _a["worker"]


# ---------------------------------------------------------------------------
# 2. Bucket-by-bucket audit (28 entries from the Master Obstruction Map)
# ---------------------------------------------------------------------------
BUCKETS = [
    {
        "bucket": 1,
        "name": "Volume / Nonnegative Packing",
        "map_closure": (
            "Nonnegative weights cannot produce signed cancellation; integrates to chibar_f(G)=n/2. "
            "chibar_f(C7)=3.5. Delsarte/Cohn-Elkies LP equals theta'=theta because optimal X_th is entrywise "
            "nonnegative (Bucket 10)."
        ),
        "numeric_kill_witness": "chibar_f(C7)=3.5 vs vartheta(C7)=3.3176672073940954: excess 0.1823327926059046",
    },
    {
        "bucket": 2,
        "name": "GL-Invariant / Rank / Haemers / CVZ",
        "map_closure": (
            "Fractional Haemers H_f^F(C7)=3.5 in all characteristics; P3 product T_ijk=M_ij M_jk gives "
            "F_(1/3)=5.5934; exact rank-(4,4,4) P3-tensors exist (tail=1.49e-11) but generic F_theta=4; nullcone "
            "error floors 0.5/1.0 (C5) and 1.0/2.0 (C7). Clique-fitting rank/slice/partition/CVZ rates collapse "
            "to n/2=3.5; 2026 Renyi/O_p continuum is entanglement-assisted."
        ),
        "numeric_kill_witness": "H_f^F(C7)=3.5; excess over vartheta 0.1823327926059046",
    },
    {
        "bucket": 3,
        "name": "Hilbert-Space / PSD / Orthogonal Rep",
        "map_closure": (
            "Every vartheta_alpha>=vartheta (Mghirbi-Douglas continuum, entanglement-assisted); 3-tensor projective "
            "umbrella Phi_3(G)>=n/lambda_max(M)>=vartheta(G); vartheta_RT,p valid but d/dp log vartheta_RT,p at "
            "p=2+ is 0.000000 on C5 (R^6) and C7 (R^10). All contractive l2 projections are Hermitian (->vartheta); "
            "non-symmetric ||M||_2 and numerical radius w(M) symmetrize via (M+M^dagger)/2 back to vartheta."
        ),
        "numeric_kill_witness": "vartheta(C7)=3.3176672073940954; no l2/PSD point below it",
    },
    {
        "bucket": 4,
        "name": "Banach-Space / Operator-Norm Extensions",
        "map_closure": (
            "Ando forces contractive lp (p!=2) projections to disjoint blocks (chibar_f; lp -> 3.5); oblique "
            "idempotents -> >=3.5; ||A||_{p->q} p<=q -> 1. For p>q multiplicativity fails on Hadamard matrices: "
            "||H2||_{inf->1}=2 vs ||H2^{tensor 2}||_{inf->1}=8>4."
        ),
        "numeric_kill_witness": "||H2^{tensor 2}||_{inf->1}=8 > 4 = 2^2: excess 4",
    },
    {
        "bucket": 5,
        "name": "Krein-Space alpha = 0 Relaxation",
        "map_closure": (
            "Theta_Krein with |v^dagger J v|^gamma damping (exp82-exp83) passes (1,1),(2,1),(2,2) at gamma=1; "
            "violates packing at (3,1), (3,3), (4,2); indefinite null-cone blow-up destroys submultiplicative "
            "packing above signature (2,2)."
        ),
        "numeric_kill_witness": "packing at (3,1)=1.038992>1 excess 0.038992; (3,3)=1.045595; (4,2)=1.096490",
    },
    {
        "bucket": 6,
        "name": "Higher-Degree Polynomial & Tensor Cones",
        "map_closure": (
            "Raw cubic Garding G_3=COP_3: psi3(C5)=2.001, psi3(C7)=3.018, C5^2 ratio 0.6412. K_{3,SOS}: "
            "min_simplex=-725,220 on C5^2. K_{4,SOS}: psi4(C5)=2.000, psi4(C7)=3.000, C5^2 min(Z>=0)=-0.0053, "
            "min(real)=-7.65e7. Diagonal-positivity vs slot-misalignment dichotomy; symmetrized SOS blows up on "
            "misaligned slot pairings in T tensor T; Lorentzian/Garding hyperbolic cubics have wrong Hessian "
            "signature (1,n-1)."
        ),
        "numeric_kill_witness": "raw cubic psi3(C7)=3.018 > vartheta(C7) by 0.299667; C5^2 ratio 0.6412",
    },
    {
        "bucket": 7,
        "name": "Entropic / Chain-Rule / Non-Shannon",
        "map_closure": (
            "Classical channel capacity >= log chibar_f (Jensen); proper induced subgraphs of C7 are forests; "
            "multi-letter induced-subgraph covers (n/k)vartheta(H)>=vartheta(G). Shannon, Zhang-Yeung (all 24 "
            "perms) and Ingleton LP on (X1,X2,E1,E2) give C5^2<=5.000, C7^2<=10.500 under all -> rate 3.5; the "
            "fractional-edge-cover polymatroid achieving chibar_f^{d-1}*alpha is Ingleton-valid."
        ),
        "numeric_kill_witness": "C7^2 <= 10.500 -> rate 3.5; excess over vartheta(C7) 0.1823327926",
    },
    {
        "bucket": 8,
        "name": "Characteristic-p P3 Slice Rank",
        "map_closure": (
            "Exhaustive F2 (256) and F3 (6,561) circulant P3-fitting 3-tensors: min flattening rank (4,4,5) on C5, "
            "(6,6,7) on C7 over both fields; general flattening rank >=minrk_F(C7)=4. Sawin-Tao: a+b+c<=3 gives "
            "3.4530, minus (1,1,1) 3.4382, W4+(0,1,1)+(0,1,2) 3.3594, W4+(0,1,1) 3.0567<3.25884 (impossible on C7). "
            "Diagonal columns (j,j) of T_(1) form a Haemers matrix."
        ),
        "numeric_kill_witness": "W4+(0,1,1) support functional 3.0567 < certified lower 3.25884: deficit 0.20214",
    },
    {
        "bucket": 9,
        "name": "Fourier Hypercontractivity & Motzkin-Straus N(e)^{tensor d} Saddle",
        "map_closure": (
            "T_rho on Z7^d and N(e)=I+eA_{C7} spectra on d=1,2,3; analytic d->infinity type-class saddle. At e=1: "
            "C7 at vartheta has Lambda_neg=+0.6726 (1.9594^d headroom), strictly larger than tight C5 (+0.6318, "
            "1.8810^d); b=1 carries 98.8% of neg at d=3 but scales O(d) vs 2.11^d Parseval mass; first-order "
            "E_1>=d/cos(pi/7) is O(d). Pure Parseval+volume+eigenvalue bounds have exponential spare headroom."
        ),
        "numeric_kill_witness": "Lambda_neg=+0.6726>0 (1.9594^d spare headroom) at e=1",
    },
    {
        "bucket": 10,
        "name": "Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm",
        "map_closure": (
            "vartheta'=vartheta=theta^+ identically on C5, C7, Cbar7, C7^2; optimal X_th is entrywise nonnegative. "
            "Duals of DNN, PPT, CP fail tensor closure. Clifford Cl_{p,q} embeds in matrix algebras (->vartheta or "
            "H_f^F). ||T||_pi>=n=7 because <T,I_n>=n and ||I_n||_inj=1."
        ),
        "numeric_kill_witness": "||T||_pi >= n = 7; excess over vartheta 3.6823327926",
    },
    {
        "bucket": 11,
        "name": "Croot-Lev-Pach / Tao Polynomial Slice-Rank on F7^d",
        "map_closure": (
            "Minimum total degree D of g(x,y,z) (3-var) and D2 of f(x,y) (2-var) fitting C7 over F7 and R. "
            "3-var over F7 infeasible for D<=9, first feasible D=10 -> Gamma_7(10/3)=7.000000. 2-var D2=4 -> "
            "Gamma_7(2)=6.156205. Avoiding the 4 non-edge differences {2,3,4,5} in F7 costs degree 4 per pair, "
            "pushing 3-var degree past the trivial threshold D=9."
        ),
        "numeric_kill_witness": "Gamma_7(10/3)=7.000000 > vartheta(C7); Gamma_7(2)=6.156205 > vartheta(C7)",
    },
    {
        "bucket": 12,
        "name": "Low-Order (U^2) Cauchy-Schwarz Additive Energy",
        "map_closure": (
            "Exact additive energy E_add/|I|^3 and Gowers U^3 ratio: C5^2 both 1.000; C7^{boxtimes d} E_add ratio "
            "0.704->0.494->0.246, U^3 0.407->0.161->0.0273; sum|xhat|^4 stalls (2.42->2.56) while sum|xhat|^2 doubles "
            "(4.90->10.39). Sharpest L4 CS lower bound from I-I cap B=empty is (3/7)^d<1 (vacuous). Random set of "
            "size vartheta^d has E[E_{0,non-DC}]=1.0000 and 4.717^d expected edges."
        ),
        "numeric_kill_witness": "L4 CS lower bound (3/7)^d < 1 is vacuous for every d>=1",
    },
    {
        "bucket": 13,
        "name": "Schatten-p Pinching & lp-Bessel (p < 2)",
        "map_closure": (
            "Schatten-p pinching p>=1 collapses inside TH(Gbar) via operator Jensen. lp-Bessel p<2 fails Gates 1 "
            "and 2 on C5^2 and C7^2: C5 b1=2.160 (b1^2=4.665<5); C7 b1=3.036 (b1^2=9.217<10); op1^2=1.325<1.403=op2. "
            "Z[rho] cubic ring gives exact zero-drift arithmetic, not a new bound."
        ),
        "numeric_kill_witness": "C5 b1^2=4.665<5 deficit 0.335; C7 b1^2=9.217<10 deficit 0.783",
    },
    {
        "bucket": 14,
        "name": "Clique 3-Tensor Functor T_G^(3)(c)",
        "map_closure": (
            "Strong-product functor T_{G boxtimes H}^{(3)}=T_G^{(3)} tensor T_H^{(3)} with T_iii=1, T_{i,i,i+-1}=c, "
            "0 off-clique (exp106). For all c in R: 7x49 flattening rank =7 (min_sv/max_sv>=0.134); D7-symmetric "
            "quantum functional LB F_(1/3,1/3,1/3)=7.000000 (C5: 5.000000). Breaks C7/Cbar7 symmetry, but "
            "off-diagonal edge entries cannot cancel the (i,i,i) diagonal."
        ),
        "numeric_kill_witness": "F_(1/3)=7.000000 on C7; excess over vartheta 3.6823327926",
    },
    {
        "bucket": 15,
        "name": "Asymmetric lp -> lq (p > q) & Biorthogonal Lovasz",
        "map_closure": (
            "Zero-on-non-edges A_ii=1, non-symmetric A_ij on edges under ||A||_{p->q} ((2,1),(3,1.5),(4,2),(2,1.5),"
            "(inf,2)); every tested (p,q) minimizes at A=I_n (c=[0,0]) -> trivial C5=5.0, C7=7.0. Biorthogonal "
            "handles <u_i,v_i>=1 with ||u_i||||v_i||<=1 force u_i=v_i; Cauchy-Schwarz equality locks to theta."
        ),
        "numeric_kill_witness": "trivial value C7=7.0; excess over vartheta 3.6823327926",
    },
    {
        "bucket": 16,
        "name": "Fractional / Non-Commutative Haemers H_f^F",
        "map_closure": (
            "k-block Haemers fits (k>=1) + exact 256-var submodular polymatroid LP over all 2^7 subsets (exp107); "
            "exact 6-line submodularity proof + k=2 realization: H_f(C5)=5/2, H_f(C7)=7/2, H_f(C9)=9/2, "
            "H_f(Cbar7)>=7/3; holds over every field, skew field/division ring and II1 von Neumann factor; locked "
            "at 7/2=3.5>vartheta(C7)."
        ),
        "numeric_kill_witness": "H_f(C7)=3.5; excess over vartheta 0.1823327926059046",
    },
    {
        "bucket": 17,
        "name": "Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias",
        "map_closure": (
            "K(e)=(I+eA_{C7})^{tensor d} L^{2q} Holder (q in [1,infinity]) (exp109); single-hyperplane "
            "vartheta_bias(C7^{boxtimes d};chi,gamma) & induced H(chi,S) (exp110). L^{2q} Holder LB <= "
            "flat-random baseline for all q (q=infinity: 0.999992x). Single-mode vartheta_bias at gamma=0.68: "
            "ratio 1.000000 for d=1,2,3; gamma=1.00 climbs 0.492->0.692->0.863->1.000. Codim-1 restriction loses at "
            "most a constant factor >=1/7."
        ),
        "numeric_kill_witness": "q=infinity ratio 0.999992x baseline; gamma=0.68 ratio 1.000000",
    },
    {
        "bucket": 18,
        "name": "Multi-Mode Bohr-Set Dichotomy",
        "map_closure": (
            "Full-rank r=d heavy-mode analysis on d=4..7 record codes (exp111), r=2 Bohr-bias SDP on C7^2 (exp112), "
            "Fourier-flattening 1-swap SA (exp113). r=2 bias drops vartheta (3.244/dim at gamma=0.50, 3.181/dim at "
            "gamma=0.65) and record codes have rank d/d; d=4 M=95 (3.122/dim) flattens to max|xhat|=0.2987 "
            "(L4=0.6389); record b=1 mass drops 63.4%->24.2% (d=4..7). Blocked without an Inverse Theorem ruling "
            "out flat-spectrum independent sets at (vartheta-epsilon)^d."
        ),
        "numeric_kill_witness": "d=4 M=95 flat max|xhat|=0.2987, L4=0.6389; b=1 mass 63.4%->24.2%",
    },
    {
        "bucket": 19,
        "name": "2^d-Cube Hole-Counting / Parity Defect",
        "map_closure": (
            "Disjoint 2^d-cube packing I+{0,1}^d with hole set U=Z7^d\\(I+{0,1}^d), |U|=7^d-2^d|I| (exp116). 1-D "
            "line parity gives |U|>=7^{d-1} (proving alpha(C7^2)=10 via |U|>=9). At vartheta^d covered fraction "
            "(2*vartheta/7)^d=(0.947905)^d -> 0 and |U|/7^d -> 1; any Omega(7^{d-1}) defect bound cannot beat 3.5."
        ),
        "numeric_kill_witness": "(2*vartheta/7)^d=(0.947905)^d -> 0: covered fraction vanishes",
    },
    {
        "bucket": 20,
        "name": "l_infinity & Degree-2 / Shor Optimal-Face Booleanity",
        "map_closure": (
            "Exact LP (B0=0 + 2^d-cliques) max x_0 for d=1,2,3 (exp117) and CLARABEL SDP on TH(C7^2): LP max x0 "
            "climbs 0.6039->0.7888->1.0000; exact SDP on C7^2 gives 0.5932 at vartheta but hits 1.0000 at rho=3.26. "
            "Degree-2 Shor lifts sum x_v^2 -> Tr(Y)=sum x_v (ratio 1.000). No degree-2/Shor SDP or diag cap E PSD "
            "kernel can certify Phi_d<1; certifying requires degree-4 (Lasserre-2) or non-SDP."
        ),
        "numeric_kill_witness": "max x0 = 1.000000 at d=3 (and at rho=3.26 on d=2): zero strict margin",
    },
    {
        "bucket": 21,
        "name": "Pure g-Parseval Water-Filling",
        "map_closure": (
            "Weighted Parseval sum_{B>=1} w(chi)|xhat(chi)|^2 <= B_d=7^d/vartheta^{2d} Var(g) plus |xhat|^2<=1 "
            "with w(chi)=prod 4 cos^2(pi chi_j/7) (exp120). Certifies C7^1: Phi_1<=0.506041 (C5^1: 0.527864), then "
            "blows up for all d>=2: Phi_2<=1.5225, Phi_3<=8.3857, d->infinity rate 6.2526 vs 2.1099 (2.96x). "
            "Var(g)~4.22^d; dropping x>=0 lets water-filling saturate high-b modes where w(chi)->0.198^d."
        ),
        "numeric_kill_witness": "Phi_2<=1.5225>1 excess 0.5225; asymptotic rate 6.2526 vs 2.1099 (2.96x)",
    },
    {
        "bucket": 22,
        "name": "Naive 3-Point S3-Efficiency & Macroscopic B0-Leakage",
        "map_closure": (
            "Cubic Booleanity Phi_d^(3), phase coherence S3/S3_abs, (h_{B>=1}*h_{B>=1}) B0-leakage on P_d(vartheta) "
            "(d=1..3) and record codes (d=4..7) (exp122-exp123). On P_d(vartheta), Phi_d^(3) shrinks "
            "0.250->0.202->0.169 (eff=0.289 at d=3); real d=7 (3686) code hits 100% of S3 with eff=0.1003 "
            "(S3_abs has 10x surplus); zero-phase B0-leakage decays (5/7)^d -> 0 (8.8% at d=7); actual d=4..7 codes "
            "use 1.75-2.05% B0 mass (3.0-4.9x phase suppression below (5/7)^d)."
        ),
        "numeric_kill_witness": "S3_abs 10x surplus on d=7 code; B0-leakage (5/7)^d -> 0",
    },
    {
        "bucket": 23,
        "name": "Non-Convex Schatten-p Quasi-Norm (0 < p < 1) on Fitting Matrices",
        "map_closure": (
            "Valid tensor-multiplicative ||A||_{S_p}^p/k on symmetric, non-symmetric, k=2 block fitting matrices "
            "(exp124): C5 min 3.348 (p=0.20); C7 k=1 min 5.166 (p=0.35); C7 k=2 min 5.006 (p=0.50, 7 sv approx "
            "2.00). Weyl sum sigma_j>=7k + rk>=3.5k locks ||A||_{S_p}^p/k >= 3.5 > vartheta(C7) for all p>0."
        ),
        "numeric_kill_witness": "theorem lower bound 3.5 on C7; excess over vartheta 0.1823327926059046",
    },
    {
        "bucket": 24,
        "name": "Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors",
        "map_closure": (
            "Biorthogonal cone-Bessel on L_{3,p} x L_{3,q} (p!=2): ratio=50.25>>1 (p=1.5..4). Complete "
            "classification of M={=,~,/} 3-tensor functors under Strassen F_(1/3,1/3,1/3): only two non-trivial "
            "scalar functors exist: Clique3 (h2,h2,h2) gives F=7.000 (C7,Cbar7); P3 (h2,h2,h3) gives F=6.349 (C7), "
            "6.366 (Cbar7). Conic Bessel needs split faces (->chibar_f), Peirce-order needs symmetric self-dual "
            "cones (Koecher-Vinberg ->vartheta); idempotence forces 0-1 scalar functors."
        ),
        "numeric_kill_witness": "cone-Bessel ratio 50.25>>1; scalar functors F=7.000 and 6.349 > vartheta",
    },
    {
        "bucket": 25,
        "name": "Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero",
        "map_closure": (
            "Exact D14^d rtimes S_d-averaged LP with box, vertex x clique, clique x clique RLT, Shor/PSD, exact "
            "edge=0 (X_uv=0) for d=1..7 (exp126-exp127, commit 380d7f28). Base RLT-2: Phi1<=0.6039, Phi2<=0.7677 "
            "(exact Q(s) dual 157-38s-70s^2), Phi3<=0.9782; +C x C: 0.5060, 0.6711, 0.9394; +edge=0 INFEASIBLE "
            "d=1,2,3. All three saturate at 1.000000 for d>=4 (and d>=3 at rho=3.30)."
        ),
        "numeric_kill_witness": "Phi_d=1.000000 for d>=4: zero strict gap below 1",
    },
    {
        "bucket": 26,
        "name": "UOR Degree-4 Frame Superoperator & 2-Point Triangle/Subcube-alpha Cuts",
        "map_closure": (
            "F_S=sum_{v in S} q_v q_v^T on Sym^2(R^{5^d}) (q_v=svec(u_v u_v^T)); Padberg triangles (12,650 at "
            "d=4), 1D/2D/3D subcube-alpha cuts (3,10,33), fiber x 2^d-clique RLT (exp128). F_all gives "
            "7/lambda_max(G^{circ 2})=4.3318 (C5: 2.8346), uniform lambda_max(F_x)=0.7659^d->0. At d=4 pseudo-moment "
            "max 1D/2D/3D fiber sums (1.513,4.472,17.307)c below (3,10,33)c; adding all triangle/subcube-alpha/"
            "fiber x clique cuts leaves Phi4=Phi5=Phi6=1.000000. Schur product G^{circ 2} is an orthonormal rep so "
            "F_I<=I can never beat vartheta^d; true 3-point PSD moments M^(0)_vw needed."
        ),
        "numeric_kill_witness": "7/lambda_max(G^{circ 2})=4.3318 > vartheta; Phi_4=Phi_5=Phi_6=1.000000",
    },
    {
        "bucket": 27,
        "name": "Fixed-Level Terwilliger / Lasserre-k Hierarchy",
        "map_closure": (
            "Exact full H0-reduced 3-point Terwilliger SDP vartheta_3(C_n^{boxtimes d}) (423 triple vars, 10 "
            "Schur-Weyl blocks max 30x30 at d=3, CLARABEL gap=5.1e-9) + (E^d)-only block comparison (exp129-exp130). "
            "vartheta_3(C5^1)=2.000, C5^2=5.000, C7^1=3.000000, C7^2=10.259283, C7^3=35.127881 (kills rho=3.30 at "
            "d=3); ratio vartheta_3/vartheta^d climbs 0.9043->0.9321->0.9620->1.0000. Fixed-level kill: by vertex "
            "transitivity vartheta(Nbar(0)) >= (1-(3/7)^d)vartheta(C7)^d, so every fixed level k satisfies "
            "vartheta_k(C7^d)/vartheta(C7)^d >= 1-O(k(3/7)^d) -> 1."
        ),
        "numeric_kill_witness": "ratio 0.9043->0.9321->0.9620->1.0000; fixed-level limit gap -> 0",
    },
    {
        "bucket": 28,
        "name": "C7^2 Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield, & Lee-Yang Zeros",
        "map_closure": (
            "Direct C7^2 minrk + catalytic H(C7 boxtimes H)/Theta(H); product-state separability of P_I, I-P_I in "
            "(C^5)^{tensor 2}; signed tropical hyperfield rank rk_TS on I4; exact independence polynomial "
            "Z_{C7^2}(x) roots (exp131-exp133). Circulant minrk: 9 (C5^2), 25 (C7^2). Bukh-Cox multiplicativity of "
            "H_f^F forces minrk_F(C7^2)>=12.25 -> >=13 over every field. rk_TS(I4)<=3 (verified rank-3 "
            "factorization). Z(C7^2;x) degree 10, i_10=980, 100% real-rooted, min|r|=0.07315. Multiplicativity kills "
            "rank-11 and catalytic Haemers (>=3.5); P_x trivially separable, I-P_I bound-entangled on C5^2 "
            "(Pentagon UPB); rk_TS fails Gate 1; real-rootedness gives only Turan lower bounds on alpha."
        ),
        "numeric_kill_witness": "minrk_F(C7^2)>=12.25 -> integer >=13; rk_TS(I4)<=3<4 deficit >=1",
    },
]

# bucket -> roster workers derived from each assignment's closest_buckets
_bucket_workers: dict[int, list[str]] = {b["bucket"]: [] for b in BUCKETS}
_bucket_names = {b["bucket"]: b["name"] for b in BUCKETS}
for _a in ASSIGNMENTS:
    for _b in _a["closest_buckets"]:
        _bucket_workers[_b].append(_a["worker"])
for _b in BUCKETS:
    _b["roster_mechanisms"] = sorted(_bucket_workers[_b["bucket"]])
    _b["roster_count"] = len(_b["roster_mechanisms"])

_verdict_counts = Counter(a["verdict"] for a in ASSIGNMENTS)
_buckets_with_roster = [b["bucket"] for b in BUCKETS if b["roster_count"] > 0]
_buckets_without_roster = [b["bucket"] for b in BUCKETS if b["roster_count"] == 0]


# ---------------------------------------------------------------------------
# 3. Static kill ledger (prior mechanisms with exact/rounded witnesses)
# ---------------------------------------------------------------------------
def _static_kills() -> list[dict]:
    kills: list[dict] = []

    # (1) rank-inequality convex-corner homotopy f_a, a=2/5
    a = Fraction(2, 5)
    c5 = Fraction(10) / (4 + a)
    c5_sq = Fraction(25) / (4 + a)
    c7 = Fraction(21) / (6 + a)
    cbar7 = Fraction(14) / (6 + a)
    c7_sq = Fraction(490) / (40 + 9 * a)
    cross = Fraction(49) / (6 + a)
    ex_c5sq = c5_sq - c5 * c5
    ex_c7sq = c7_sq - c7 * c7
    ex_cross = cross - c7 * cbar7
    kills.append(
        {
            "id": "curvature.rank_homotopy_fa",
            "source": "2026-12-20_curvature-asymmetry section 3.1; map Bucket 6/24-adjacent; commit 9805c248",
            "mechanism": "Rank-inequality convex-corner homotopy C_a(H)={x>=0: sum_S x <= alpha_H(S)+a(tau_f(H[S])-alpha_H(S))}, f_a(G)=2^{max H_{C_a(Gbar)}}",
            "status": "killed",
            "failed_check_id": "gate1.submultiplicative.C5_sq",
            "smallest_falsifying_witness": "C5 boxtimes C5 at a=2/5 (also C7_sq and C7_x_Cbar7 for every a>0)",
            "exact_witness": {
                "a": "2/5",
                "C5": rec(c5),
                "C5_sq": rec(c5_sq),
                "C5_times_C5": rec(c5 * c5),
                "C5_sq_excess": rec(ex_c5sq),
                "C7": rec(c7),
                "Cbar7": rec(cbar7),
                "C7_sq": rec(c7_sq),
                "C7_times_C7": rec(c7 * c7),
                "C7_sq_excess": rec(ex_c7sq),
                "C7_x_Cbar7": rec(cross),
                "C7_times_Cbar7": rec(c7 * cbar7),
                "C7_x_Cbar7_excess": rec(ex_cross),
                "gate2_C5_margin_float": fl(float(c5) - SQRT5),
                "gate3_C7_margin_float": fl(VARTHETA_C7 - float(c7)),
                "gate3_Cbar7_margin_float": fl(float(cbar7) - VARTHETA_C7_COMP),
            },
            "theorem_or_reason": (
                "For 0<a<=1: f_a(C5^2)=25/(4+a) > 100/(4+a)^2=f_a(C5)^2 iff a>0; C7^2 excess numerator "
                "1911a+490a^2>0; cross excess 49a>0. For a>=1, C_a=QSTAB and f_a=alpha on vertex-transitive "
                "graphs, giving 5>4, 10>9, 7>6. At a=0 the functional is the known multiplicative chibar_f point."
            ),
        }
    )

    # (2) theta-controlled repair sample (lambda,mu)=(0.18,0.01)
    kills.append(
        {
            "id": "curvature.theta_controlled_repair",
            "source": "2026-12-20_curvature-asymmetry section 3.1 (graph-dependent repair); commit 9805c248",
            "mechanism": "f_a with a(G)=lambda*log2 vartheta(G)+mu*(log2 vartheta(G))^2, sample (lambda,mu)=(0.18,0.01)",
            "status": "killed",
            "failed_check_id": "gate1.submultiplicative.C7_cube_sq",
            "smallest_falsifying_witness": "C7^3 boxtimes C7^3 = C7^6 (sample parameters)",
            "exact_witness": {
                "f(C7^3)": 33,
                "f(C7^6)_lower": 1109,
                "rhs_f(C7^3)^2": 1089,
                "excess": 20,
                "a(C7^3)": 1.2037,
                "a(C7^6)": 2.946,
            },
            "theorem_or_reason": (
                "a(C7^3)=1.2037>1 and a(C7^6)=2.946>1, so C_a=QSTAB and f=alpha. alpha(C7^3)=33 (certified) and "
                "alpha(C7^6)>=1109 (certified record code M=1109). Submultiplicativity fails: 1109 > 33^2=1089. "
                "With mu=0 the C5^2 obstruction already applies. Floating-point thresholds, large margin 20."
            ),
        }
    )

    # (3) odd-hole + clique LP phi_OH
    kills.append(
        {
            "id": "curvature.odd_hole_clique_LP_phi_OH",
            "source": "2026-12-20_curvature-asymmetry section 3.2; map Bucket 1",
            "mechanism": "phi_OH(G)=max{sum_v x_v: x>=0, clique sums <=1, induced odd-hole sums <=(|C|-1)/2}",
            "status": "killed",
            "failed_check_id": "gate2.C5",
            "smallest_falsifying_witness": "C5 single copy (also C5^2 submultiplicativity)",
            "exact_witness": {
                "C5": 2,
                "sqrt5_minus_C5_deficit": rec(Fraction(SQRT5) - 2),
                "C5_sq": rec(Fraction(25, 4)),
                "C5_times_C5": rec(Fraction(4)),
                "C5_sq_excess": rec(Fraction(9, 4)),
                "C7_sq": rec(Fraction(49, 4)),
                "C7_sq_excess": rec(Fraction(13, 4)),
                "C7_x_Cbar7": rec(Fraction(49, 6)),
                "C7_x_Cbar7_excess": rec(Fraction(7, 6)),
                "all_n_collapse": "phi_OH(C7^n)=(7/2)^n, phi_OH(C5^n)=(5/2)^n, phi_OH(Cbar7^n)=(7/3)^n for n>=2",
            },
            "theorem_or_reason": (
                "C5 calibration fails: 2<sqrt5. Gate 1 fails on all three products: 25/4>4, 49/4>9, 49/6>7. "
                "Co-homomorphism monotonicity fails (Cbar7<=C5 but 7/3>2). All-n collapse to the symmetric "
                "fractional-clique-cover point (7/2)^n for n>=2."
            ),
        }
    )

    # (4) fractional biclique cover phi_rect
    ex_rect = 7.0 - VARTHETA_C7
    kills.append(
        {
            "id": "curvature.fractional_biclique_cover_phi_rect",
            "source": "2026-12-20_curvature-asymmetry section 3.3; map Bucket 1/7-adjacent",
            "mechanism": "phi_rect(G)=fractional biclique/rectangle cover of supp(I+A_G)",
            "status": "killed",
            "failed_check_id": "gate3.C7_below_vartheta",
            "smallest_falsifying_witness": "C7: phi_rect(C7)=7 fails phi(C7)<vartheta(C7); not a spectral point",
            "exact_witness": {
                "C5": 5,
                "C7": 7,
                "Cbar7": "14/3",
                "C7_minus_vartheta_excess_float": fl(ex_rect),
                "cohomomorphism_P4": 3,
                "cohomomorphism_Kbar2": 2,
                "cohomomorphism_excess": 1,
            },
            "theorem_or_reason": (
                "Valid submultiplicative upper bound (alpha<=phi_rect; M_{G boxtimes H}=M_G tensor M_H), passes "
                "C5=(5) and product gates, but C7=7 is 3.6823327926 above vartheta(C7), so it cannot enter the "
                "target. It is not a Vrana spectral point: P4<=Kbar_2 in co-homomorphism order while "
                "phi_rect(P4)=3>2=phi_rect(Kbar_2)."
            ),
        }
    )

    # (5) complement-reflection mixture F_t at t=0.01
    t = 0.01
    k2 = 2.0 ** (1.0 - t)
    p6 = (3.0 ** (1.0 - t)) * (2.0 ** t)
    tmax = (math.log2(VARTHETA_C7) - math.log2(THETA_D0)) / (
        math.log2(VARTHETA_C7) - math.log2(VARTHETA_C7_COMP)
    )
    ft_c7 = VARTHETA_C7 ** (1.0 - t) * VARTHETA_C7_COMP ** t
    kills.append(
        {
            "id": "curvature.complement_reflection_mixture_Ft",
            "source": "2026-12-20_curvature-asymmetry section 3.4; map Bucket 3/24-adjacent",
            "mechanism": "F_t(G,P)=(1-t)F_vartheta(G,P)+t F_vartheta(Gbar,P), 0<t<=tmax",
            "status": "killed",
            "failed_check_id": "gate1.validity.Kbar_2",
            "smallest_falsifying_witness": "Kbar_2=K1 disjoint_union K1 at t=0.01: f_t(Kbar_2)=2^{1-t}<2; also P6 validity 3^{1-t}2^t<3",
            "exact_witness": {
                "t_sample": t,
                "t_max_float": fl(tmax),
                "f_t_Kbar2_float": fl(k2),
                "Kbar2_deficit_float": fl(2.0 - k2),
                "f_t_P6_float": fl(p6),
                "P6_deficit_float": fl(3.0 - p6),
                "f_t_C7_float": fl(ft_c7),
                "f_t_Cbar7_float": fl(VARTHETA_C7_COMP ** (1.0 - t) * VARTHETA_C7 ** t),
                "symbolic": "f_t(Kbar_m)=2^{(m-1)(1-t)}<m for m>=2, every t>0",
            },
            "theorem_or_reason": (
                "Passes Gate 2 (f_t(C5)=sqrt5) and Gate 3 (f_t(C7)<vartheta, f_t(Cbar7)=7/f_t(C7)>vartheta(Cbar7)) "
                "for 0<t<=tmax=0.0395267644, but fails P3/normalization on Kbar_2 (2^{1-t}<2) and alpha-validity "
                "on P6 (3^{1-t}2^t<3); hence not a spectral point for any t>0."
            ),
        }
    )

    # (6) local perfect-subgraph saturation corner C_loc
    kills.append(
        {
            "id": "curvature.local_perfect_saturation_Cloc",
            "source": "2026-12-20_curvature-asymmetry section 3.5; map Bucket 1/24-adjacent",
            "mechanism": "C_loc(G)=intersection over nonempty perfect induced subsets S of {x>=0: x|_S in VP(G[S]bar)}",
            "status": "killed",
            "failed_check_id": "gate2.C5",
            "smallest_falsifying_witness": "C5: c_loc(C5)=1/2 -> f_loc(C5)=2<sqrt5; C2 also fails on C5^2 (mass 5/4>1)",
            "exact_witness": {
                "c_loc_C5": "1/2",
                "c_loc_C7": "1/3",
                "c_loc_Cbar7": "1/2",
                "f_loc_C5": 2,
                "sqrt5_minus_f_C5_deficit": rec(Fraction(SQRT5) - 2),
                "f_loc_C7": 3,
                "Theta_lower_minus_3_float": fl(THETA_LOWER - 3.0),
                "C5_sq_tensor_mass": "1/4 on each of 25 vertices -> 5/4 on an independent 5-set",
                "C2_excess_over_1": "1/4",
            },
            "theorem_or_reason": (
                "Exact rational LP radii c_loc(C5)=1/2, c_loc(C7)=1/3, c_loc(Cbar7)=1/2 give f_loc(C5)=2<sqrt5 "
                "(Gate 2 fail), f_loc(C7)=3<3.2588400662<=Theta(C7) (invalid as upper bound). Also fails lower "
                "tensor inclusion C2 on C5^2: mass 5*(1/4)=5/4>1 on an independent 5-set."
            ),
        }
    )

    # lead-flagged rounding false positive (w12 candidate)
    kills.append(
        {
            "id": "lead_flagged.p2_w12_nonhermitian_hyperbolic_pencil",
            "source": "Pod 2 lead reminder relayed from root (2026-12-20)",
            "mechanism": "w12 candidate p2_w12_nonhermitian_hyperbolic_pencil",
            "status": "killed",
            "failed_check_id": "lead.flag.rounding_false_positive",
            "smallest_falsifying_witness": (
                "C7 value within 1e-6 of vartheta(C7): strict target margin is numerical rounding, not a "
                "spectral gap; root flagged it as a rounding false positive. Exact margin is recorded from the "
                "runtime candidate when its manifest/evaluator is present (see dynamic kills)."
            ),
            "exact_witness": {
                "vartheta_C7": VARTHETA_C7,
                "safe_margin_threshold": audit_gate.SAFE_MARGIN,
                "rule": "vartheta(C7) - C7 > 1e-6 required for a provisional survivor",
            },
            "theorem_or_reason": (
                "Lead policy: any candidate whose C7 is within ~1e-6 of vartheta(C7) is a rounding false "
                "positive and MUST be treated as a kill; only strict inequalities with safe margins count as "
                "provisional survivors. The independent verifier enforces this as check "
                "`safe_margin.C7_strict` and flags candidate id `p2_w12_nonhermitian_hyperbolic_pencil` as "
                "`lead.flag.rounding_false_positive`."
            ),
        }
    )

    # (7) map-derived compact kills (Buckets 5, 13, 14, 23, 28, 21, 25, 27)
    kills.extend(
        [
            {
                "id": "map.bucket05_krein_alpha0",
                "source": "MASTER_OBSTRUCTION_MAP Bucket 5 (exp82-exp83)",
                "mechanism": "Krein-space alpha=0 relaxation Theta_Krein with |v^dagger J v|^gamma damping",
                "status": "killed",
                "failed_check_id": "gate1.packing_generalized.(3,3)",
                "smallest_falsifying_witness": "signature (3,1) packing factor 1.038992>1 (and (3,3) 1.045595, (4,2) 1.096490)",
                "exact_witness": {
                    "packing_3_1": 1.038992,
                    "excess_3_1": 0.038992,
                    "packing_3_3": 1.045595,
                    "packing_4_2": 1.096490,
                },
                "theorem_or_reason": "Indefinite null-cone blow-up destroys submultiplicative packing above signature (2,2).",
            },
            {
                "id": "map.bucket13_lp_bessel_p_lt_2",
                "source": "MASTER_OBSTRUCTION_MAP Bucket 13 (exp102-exp103)",
                "mechanism": "Schatten-p pinching (p>=1) and lp-Bessel (p<2) corners",
                "status": "killed",
                "failed_check_id": "gate2.C5",
                "smallest_falsifying_witness": "C5: b1=2.160, b1^2=4.665<5; C7: b1=3.036, b1^2=9.217<10; op1^2=1.325<1.403=op2",
                "exact_witness": {
                    "C5_b1_sq": 4.665,
                    "C5_deficit_below_5": 0.335,
                    "C7_b1_sq": 9.217,
                    "C7_deficit_below_10": 0.783,
                    "op1_sq": 1.325,
                    "op2": 1.403,
                },
                "theorem_or_reason": "lp-Bessel p<2 fails Gates 1 and 2 on C5^2 and C7^2; Schatten-p pinching p>=1 collapses inside TH(Gbar) via operator Jensen.",
            },
            {
                "id": "map.bucket14_clique3_tensor_functor",
                "source": "MASTER_OBSTRUCTION_MAP Bucket 14 / Bucket 24 (exp106, exp125)",
                "mechanism": "Clique 3-tensor functor T_G^(3)(c), strong-product tensor functor",
                "status": "killed",
                "failed_check_id": "gate3.C7_below_vartheta",
                "smallest_falsifying_witness": "F_(1/3,1/3,1/3)=7.000000 on C7 for every c (C5: 5.000000)",
                "exact_witness": {"F_C7": 7.0, "vartheta_C7": VARTHETA_C7, "excess": fl(7.0 - VARTHETA_C7)},
                "theorem_or_reason": "Off-diagonal edge entries cannot cancel the (i,i,i) diagonal across 3-tensor flattenings; all scalar strong-product 3-tensor functors are 0-1 valued (Bucket 24).",
            },
            {
                "id": "map.bucket23_schatten_quasi_norm",
                "source": "MASTER_OBSTRUCTION_MAP Bucket 23 (exp124)",
                "mechanism": "Non-convex Schatten-p quasi-norm ||A||_{S_p}^p/k (0<p<1) on fitting matrices",
                "status": "killed",
                "failed_check_id": "gate3.C7_below_vartheta",
                "smallest_falsifying_witness": "C7: theta lock >=3.5>vartheta; numeric minima C7 k=1 5.166 (p=0.35), k=2 5.006 (p=0.50); C5 min 3.348",
                "exact_witness": {
                    "theorem_C7_lower": 3.5,
                    "excess_over_vartheta": fl(3.5 - VARTHETA_C7),
                    "numeric_C7_k1_min": 5.166,
                    "numeric_C7_k2_min": 5.006,
                    "numeric_C5_min": 3.348,
                },
                "theorem_or_reason": "Weyl sigma_j>=7k + rk>=3.5k forces ||A||_{S_p}^p/k>=3.5>vartheta(C7) for all p>0.",
            },
            {
                "id": "map.bucket28_signed_tropical_rank",
                "source": "MASTER_OBSTRUCTION_MAP Bucket 28 (exp131-exp133)",
                "mechanism": "Signed tropical hyperfield rank rk_TS on fitting matrices",
                "status": "killed",
                "failed_check_id": "gate1.validity.Kbar_4",
                "smallest_falsifying_witness": "I4: rk_TS(I4)<=3 < 4=alpha(Kbar_4)",
                "exact_witness": {"rk_TS_I4": "<=3", "required_Kbar4": 4, "deficit_at_least": 1},
                "theorem_or_reason": "Explicit verified rank-3 factorization gives rk_TS(I4)<=3, failing Gate 1 already on Kbar_4.",
            },
            {
                "id": "map.bucket21_g_parseval_waterfill",
                "source": "MASTER_OBSTRUCTION_MAP Bucket 21 (exp120)",
                "mechanism": "Pure g-Parseval water-filling with w(chi)=prod 4 cos^2(pi chi_j/7)",
                "status": "killed",
                "failed_check_id": "optimal_face.Phi_d_lt_1.d2",
                "smallest_falsifying_witness": "d=2: Phi_2<=1.5225>1 (d=3: 8.3857; asymptotic rate 6.2526 vs 2.1099)",
                "exact_witness": {
                    "Phi1_C7": 0.506041,
                    "Phi1_C5": 0.527864,
                    "Phi2": 1.5225,
                    "Phi3": 8.3857,
                    "excess_Phi2": 0.5225,
                    "asymptotic_rate": 6.2526,
                    "theta_comp_rate": VARTHETA_C7_COMP,
                    "rate_ratio": fl(6.2526 / VARTHETA_C7_COMP),
                },
                "theorem_or_reason": "Var(g)~4.22^d; dropping x>=0 lets water-filling saturate high-b modes with w(chi)->0.198^d, so the bound blows up for all d>=2.",
            },
            {
                "id": "map.bucket25_rlt2_shor_edgezero",
                "source": "MASTER_OBSTRUCTION_MAP Bucket 25 (exp126-exp127, commit 380d7f28)",
                "mechanism": "Complete degree-2 RLT-2 + Shor/PSD + edge=0 moment LP",
                "status": "killed",
                "failed_check_id": "optimal_face.Phi_d_lt_1.d4",
                "smallest_falsifying_witness": "d=4: base RLT-2, +C x C, and +edge=0 all give Phi_4=1.000000 (also d>=4 at rho; d>=3 at rho=3.30)",
                "exact_witness": {
                    "Phi1_base": 0.6039,
                    "Phi2_base": 0.7677,
                    "Phi3_base": 0.9782,
                    "Phi1_plus_CxC": 0.5060,
                    "Phi2_plus_CxC": 0.6711,
                    "Phi3_plus_CxC": 0.9394,
                    "Phi4_Phi5_Phi6": 1.0,
                    "strict_gap_below_1": 0.0,
                },
                "theorem_or_reason": "All degree-2 variants saturate at 1.000000 for d>=4; certifying Phi_d<1 provably requires degree>=3/4 moments.",
            },
            {
                "id": "map.bucket27_fixed_level_terwilliger",
                "source": "MASTER_OBSTRUCTION_MAP Bucket 27 (exp129-exp130)",
                "mechanism": "Fixed-level Terwilliger / Lasserre-k SDP vartheta_k(C7^{boxtimes d})",
                "status": "killed",
                "failed_check_id": "optimal_face.Phi_d_lt_1.asymptotic",
                "smallest_falsifying_witness": "ratio vartheta_3(C7^d)/vartheta(C7)^d = 0.9043, 0.9321, 0.9620, 1.0000 for d=1..4; limit 1",
                "exact_witness": {
                    "theta3_C7": 3.0,
                    "theta3_C7_sq": 10.259283,
                    "theta3_C7_cube": 35.127881,
                    "ratios_d1_d4": [0.9043, 0.9321, 0.9620, 1.0],
                    "asymptotic_gap": 0.0,
                },
                "theorem_or_reason": "Vertex-transitivity gives vartheta_k(C7^d)/vartheta(C7)^d >= 1-O(k(3/7)^d) ->1 for every fixed level k.",
            },
        ]
    )
    return kills


# Gate-passing candidate ids whose own manifests/source declarations refute them
# as spectral points (observed in the w01 candidate batch at 2026-12-20 18:29).
# They pass the nine scalar gate checks but are KILLED as mechanisms/spectral
# candidates; the auditor keeps them out of the provisional survivor list.
KNOWN_GATE_PASSING_REFUTED = {
    "P2-W01-BUDGETRAY": {
        "closest_buckets": [1, 3],
        "reason": (
            "Self-declared gate-feasibility control only (standard Kronecker product on uniform-ray corners "
            "with radii (25/56, 10/33, 100/213)). It passes all nine shared-gate checks but the uniform-ray "
            "corner assignment is refuted as a spectral point: it cannot satisfy disjoint-union additivity "
            "C3/P3; explicit P3 mismatch of 0.456106 bits on C5 sqcup K1. KILLED as a spectral candidate."
        ),
        "smallest_falsifying_witness": "P3/disjoint-union mismatch 0.456106 bits on C5 sqcup K1",
    },
    "P2-W01-DIAGTWIST": {
        "closest_buckets": [1, 6, 24],
        "reason": (
            "Self-declared gate-passing provisional/kill record: positive clique-weighted diagonal twist "
            "(rho=1.015, 1.8, 1.028). It passes all nine shared-gate checks but is NOT a spectral point: the "
            "rule is not associative (exact factor-rho witness on C7^3) and its generated corner on C7^2 is "
            "not Aut(C7^2)-invariant. KILLED as a spectral candidate."
        ),
        "smallest_falsifying_witness": (
            "non-associativity exact factor-rho witness on C7^3; non-Aut(C7^2)-invariance of generated corner"
        ),
    },
    "P2-W08-RENYI-DUAL-Q132": {
        "closest_buckets": [3, 7, 24],
        "reason": (
            "Renyi-order-q dual over clique-mass distributions at q=66/5 passes the nine-graph gate but is "
            "NOT a valid upper bound: phi_q(C4)=1.889537023384 < 2=alpha(C4). KILLED by validity failure."
        ),
        "smallest_falsifying_witness": "C4: phi_q(C4)=1.889537023384 < 2=alpha(C4), deficit 0.110462976616",
    },
    "P2-W08-TSALLIS-PCC-108": {
        "closest_buckets": [1, 7],
        "reason": (
            "Tsallis p-power fractional clique cover phi_p with p=27/25 passes the nine-graph gate but is NOT "
            "a valid upper bound: phi_p(C4)=1.892115293451 < 2=alpha(C4). KILLED by validity failure."
        ),
        "smallest_falsifying_witness": "C4: phi_p(C4)=1.892115293451 < 2=alpha(C4), deficit 0.107884706549",
    },
    "P2-W13-MAXPLUS-DEGC": {
        "closest_buckets": [1, 3],
        "reason": (
            "Power-normalized max-plus spectral functional phi(G)=max((Delta(G)+1)^c, c(G)^c), c=log_9 10, "
            "passes the nine-graph gate but is NOT valid: phi(P3 disjoint_union 2K1)=3.162278 < 4=alpha and "
            "phi(C7^3)=31.622777 < 33=alpha(C7^3). KILLED by validity failures."
        ),
        "smallest_falsifying_witness": (
            "P3 disjoint_union 2K1: 3.162278 < 4, deficit 0.837722; C7^3: 31.622777 < 33, deficit 1.377223"
        ),
    },
    "P2-W13-TROP-CCPOWER": {
        "closest_buckets": [1, 10],
        "reason": (
            "Power-valuation tilt phi_a(G)=max(1, min sum_C w_C |C|^{-a}), a=0.082, passes the nine-graph gate "
            "but fails validity on the 3-vertex path P3: phi=1.889494 < 2=alpha(P3). KILLED."
        ),
        "smallest_falsifying_witness": "P3: phi=1.889494 < 2=alpha(P3), deficit 0.110506",
    },
    "P2-W15-CHIBARF-RATIO-T016": {
        "closest_buckets": [1, 3],
        "reason": (
            "Hybrid envelope phi(G)=max(alpha(G), chibar_f(G)*(omega(G)/alpha(G))^0.16) passes the nine-graph "
            "gate but is not a globally valid Theta upper bound: phi(C9)=4.027613 < sqrt(alpha(C9^2))="
            "sqrt(18)=4.242641."
        ),
        "smallest_falsifying_witness": "C9: phi=4.027613 < sqrt(18)=4.242641, deficit 0.215028 (squared 1.7783)",
    },
    "P2-W15-CHIF-CHIBARF-GEO-T025": {
        "closest_buckets": [1, 3],
        "reason": (
            "Fractional-coloring/clique-cover geometric envelope phi(G)=max(alpha(G), chi_f(G)^0.25*"
            "chibar_f(G)^0.75) passes the nine-graph gate but is not a globally valid Theta upper bound: "
            "phi(C9)=4 < sqrt(alpha(C9^2))=4.242641."
        ),
        "smallest_falsifying_witness": "C9: phi=4 < sqrt(18)=4.242641, deficit 0.242641 (squared 2)",
    },
    "P2-W15-THETA-RATIO-T004": {
        "closest_buckets": [3, 9],
        "reason": (
            "Hybrid envelope phi(G)=max(alpha(G), theta(G)*(omega(G)/alpha(G))^0.04) passes the nine-graph "
            "gate but is not a globally valid Theta upper bound: phi(C9)=4.240863 < sqrt(alpha(C9^2))="
            "4.242641."
        ),
        "smallest_falsifying_witness": "C9: phi=4.240863 < sqrt(18)=4.242641, deficit 0.001778 (squared 0.01508)",
    },
    "P2-W15-THETA-REFLECT-T090": {
        "closest_buckets": [3],
        "reason": (
            "Complement-reflected envelope phi(G)=max(alpha(G), theta(G)^0.9*theta(Gbar)^0.1) passes the "
            "nine-graph gate but is not a globally valid Theta upper bound: phi(C9)=4.046... < "
            "sqrt(alpha(C9^2))=4.242641."
        ),
        "smallest_falsifying_witness": "C9: phi(C9)=4.046... < sqrt(18)=4.242641, deficit approx 0.1966",
    },
    "P2-W03-CLIQUE-OH-CUTS": {
        "closest_buckets": [1, 10],
        "reason": (
            "Clique+odd-hole orbit-invariant linear cuts at lambda=0.02 pass the 14-key v5 gate with "
            "phi(C7)=3.287770301321, phi(Cbar7)=2.129102509743 and are tensor-closed on the exact C5^2 "
            "vertex test, but are killed by co-homomorphism contravariance at K2 <= Cbar7 (manifest claim). "
            "KILLED as a spectral candidate."
        ),
        "smallest_falsifying_witness": "co-homomorphism contravariance violation at K2 <= Cbar7",
    },
    "P2-W03-THETA-GEOM-CAP": {
        "closest_buckets": [1, 3],
        "reason": (
            "Theta-geometric uniform cut at lambda=0.0395267644 passes the 14-key v5 gate with "
            "phi(C7)=3.258840754685, phi(Cbar7)=2.148003086661, but is killed by global tensor closure at "
            "C5 x C5 and by co-homomorphism contravariance at K2 <= Cbar7. C7 also sits at the d=700 audited "
            "lower checkpoint (only 6.88e-7 above the certified Lean lower bound). KILLED."
        ),
        "smallest_falsifying_witness": (
            "C5 x C5 global tensor closure fails; co-hom contravariance violation at K2 <= Cbar7; "
            "C7=3.2588407547 equals d=700 audited checkpoint (6.88e-7 above certified Lean lower)"
        ),
    },
    "P2-W05-MONO-COMP-ARTIFACT": {
        "closest_buckets": [4, 28],
        "reason": (
            "Normalized complement-gadget monomial phi(G)=|V(G)|*theta(Gbar)^(2/3)/alpha(Gbar)^(9/5) "
            "passes the 9-graph gate but is refuted as a spectral point by validity on K2: "
            "phi(K2)=2^(-2/15)=0.911722489 < 1=alpha(K2); also phi(P6)=2.735167<3=alpha(P6). KILLED."
        ),
        "smallest_falsifying_witness": "K2: 2^(-2/15)=0.911722489 < 1, deficit 0.088277511",
    },
    "P2-W10-003": {
        "closest_buckets": [1, 8],
        "reason": (
            "Power-weighted fractional clique-cover + odd-hole LP with c_k=k^s (s=-2/25) passes the "
            "9-graph gate with product equalities but is killed by validity at K2: phi(K2)=2^(-2/25)="
            "0.94596 < 1=alpha(K2)."
        ),
        "smallest_falsifying_witness": "K2: phi(K2)=2^(-2/25)=0.94596 < 1, deficit 0.05404",
    },
    "P2-W10-004": {
        "closest_buckets": [1],
        "reason": (
            "Graph-dependent omega-power odd-hole multiplier LP passes the 9-graph gate and dominates alpha "
            "on the gate graphs, but is killed by validity at K4 disjoint_union C5: phi=2.8551 < 3=alpha."
        ),
        "smallest_falsifying_witness": "K4 disjoint_union C5: phi=2.8551 < 3, deficit 0.1449",
    },
    "P2-W15-THETA-REFLECT-T097": {
        "closest_buckets": [3],
        "reason": (
            "Complement-reflected envelope phi(G)=max(alpha(G), theta(G)^0.97*theta(Gbar)^0.03) passes the "
            "nine-graph gate (C7=3.27292) but is not a globally valid Theta upper bound: phi(C13)=6.18719 < "
            "sqrt(alpha(C13^2))=sqrt(39)=6.244998."
        ),
        "smallest_falsifying_witness": "C13: phi(C13)=6.18719 < sqrt(39)=6.244998, deficit 0.057808",
    },
    "P2-W21-CLIQUESIZE-TILT-S0081": {
        "closest_buckets": [1, 7],
        "reason": (
            "Clique-size Gibbs-tilted anti-blocking corner C_s(G)=down conv{|K|^s 1_K} at s=0.081 passes the "
            "nine-graph gate with C7=3.309 but is NOT a spectral point: fails validity/P4 at the smallest "
            "witness K1 -> K2 because C_s(K2) contains (2^s,2^s)=(1.0579,1.0579) with coordinates >1."
        ),
        "smallest_falsifying_witness": "K2: coordinate 2^0.081=1.0579 > 1, excess 0.0579",
    },
    "P2-W21-ENTROPY-MIXTURE-T0081": {
        "closest_buckets": [3, 7],
        "reason": (
            "Entropy mixture F_t=(1+t)F_chi - tH at t=0.081 passes the nine-graph gate with the same "
            "uniform values as the clique-size tilt but fails Vrana P1 concavity and P4 at K2 and fails "
            "positivity at K2; gate false positive killed with exact mini-witness."
        ),
        "smallest_falsifying_witness": "K2: P1 concavity/P4/positivity failure (exact mini-witness)",
    },
    "P2-W06-LOOPED-HOM-MONOMIAL-V5-02": {
        "closest_buckets": [6, 7],
        "reason": (
            "Exactly strong-product-multiplicative looped-hom monomial phi(G)=n*prod_T q_T(G)^{b_T} "
            "(30 connected T on 2..5 vertices) passes the full 14-key v5 gate (C7=3.316594<vartheta, "
            "margin 0.00107318), but is NOT a valid upper bound: phi(C6)=2.8427948765 < 3=alpha(C6). "
            "KILLED by minimal validity witness C6."
        ),
        "smallest_falsifying_witness": "C6: phi(C6)=2.8427948765 < 3=alpha(C6), deficit 0.1572051235",
    },
    "P2-W09-GATE-MIRAGE-ALPHAOMEGA": {
        "closest_buckets": [3, 10],
        "reason": (
            "Graph-only log-coboundary F(G,P)=F_theta(G,P)+0.02*log2(omega(G)/alpha(G))*1_{theta(G)>alpha(G)} "
            "passes all 14 v5 gate inequalities (C7=3.290872), but is NOT a Vrana spectral point: P2 fails on "
            "C7 x C7 with product distribution (residual +0.00304006 bits), P3 fails on C7 disjoint_union K1 at "
            "p=1/2 (residual -0.01415037 bits), and P4 fails at C5<=C7 with a point mass (residual +0.01169925 "
            "bits). KILLED as a gate-passing scalar mirage."
        ),
        "smallest_falsifying_witness": (
            "P2 residual +0.00304006 bits on C7 x C7; P3 residual -0.01415037 bits on C7 sqcup K1; "
            "P4 residual +0.01169925 bits at C5<=C7 point mass"
        ),
    },
    "P2-W17-BULGE-THRESH": {
        "closest_buckets": [1, 24],
        "reason": (
            "Mixed convex-corner family with r=38/125 gives phi(C7)=125/38<vartheta(C7), phi(Cbar7)=266/125>"
            "vartheta(Cbar7), phi(C7^2)=(125/38)^2 and phi(C7 x Cbar7)=7, passing the Species-2 v5 gate "
            "numerically, but Kronecker closure C2 fails on explicit fiber witnesses. KILLED."
        ),
        "smallest_falsifying_witness": "Kronecker closure C2 fails on explicit fiber witnesses",
    },
    "P2-W17-RAW-UNION": {
        "closest_buckets": [1, 24],
        "reason": (
            "Raw non-convex union TH(bar G) union R_r has the same gate values as P2-W17-BULGE-THRESH "
            "(C7=125/38) and passes the v5 gate numerically, but the raw union is not a convex-corner entropy "
            "(strict convexification gap 0.0021603 nats) and H-F_union is non-concave. KILLED."
        ),
        "smallest_falsifying_witness": (
            "raw union non-convex: strict convexification gap 0.0021603 nats; H-F_union non-concave"
        ),
    },
    "P2-W06-LOOPED-HOM-MONOMIAL-V6-03": {
        "closest_buckets": [6, 7],
        "reason": (
            "Exactly strong-product-multiplicative looped-hom monomial passes the 14-key v6/v5 gate "
            "(C7=3.2830176966, margin 0.0346495), but is NOT a valid independence upper bound: "
            "phi(C6)=2.8140151686 < 3=alpha(C6). KILLED by minimal validity witness C6."
        ),
        "smallest_falsifying_witness": "C6: phi(C6)=2.8140151685 < 3=alpha(C6), deficit 0.1859848314",
    },
    "P2-W18-POSET-FEAS-01": {
        "closest_buckets": [3, 27],
        "reason": (
            "Exact 11-graph co-homomorphism poset value table (C7=3.29, Cbar7=2.15, C5=2.30, C9=4.35, "
            "Pet=4.30) passes the 14-key v5 gate, but the candidate itself states it is a finite "
            "poset-consistency feasibility witness, not a construction of a Vrana spectral point or cone "
            "family. Not a survivor; matches ROSTER w18 closed_duplicate (map section 4 finite poset cone)."
        ),
        "smallest_falsifying_witness": (
            "finite value-system feasibility witness only; no cone family / no global P1-P4 tensor closure"
        ),
    },
    "P2-W19-WINDOW-POINT": {
        "closest_buckets": [3, 20, 25, 27],
        "reason": (
            "14-value multiplicative gate system admits window point phi(C7)=3.30, phi(Cbar7)=7/3.30="
            "2.121212, phi(C7^2)=3.30^2, phi(C7 x Cbar7)=7 with safe strict margins, but the candidate "
            "states it is a finite value-system feasibility witness, not a constructed cone family or "
            "spectral point. Matches ROSTER w19 closed_duplicate (orbit SDP / finite-level feasibility)."
        ),
        "smallest_falsifying_witness": (
            "finite value-system feasibility witness only; no constructed cone family/spectral point"
        ),
    },
}


def _gate_passing_refuted(gate_audit: dict) -> list[dict]:
    out: list[dict] = []
    seen: set[str] = set()
    for cand in gate_audit["candidates"]:
        cid = cand["candidate_id"]
        if cid not in KNOWN_GATE_PASSING_REFUTED or cid in seen:
            continue
        seen.add(cid)
        info = KNOWN_GATE_PASSING_REFUTED[cid]
        m = cand["margins"]
        out.append(
            {
                "candidate_id": cid,
                "candidate_dir": cand["candidate_dir"],
                "gate_equivalent_passed": cand["gate_equivalent_passed"],
                "audit_passed": cand["audit_passed"],
                "closest_buckets": info["closest_buckets"],
                "reason": info["reason"],
                "smallest_falsifying_witness": info["smallest_falsifying_witness"],
                "safe_margins": {
                    "C7_below_vartheta_float_margin": m.get("safe_margin.C7_strict", {}).get(
                        "float_margin_vartheta_minus_C7"
                    ),
                    "Cbar7_above_vartheta_float_margin": m.get("safe_margin.Cbar7_strict", {}).get(
                        "float_margin_Cbar7_minus_threshold"
                    ),
                    "C7_rounding_false_positive": m.get("safe_margin.C7_strict", {}).get(
                        "is_rounding_false_positive"
                    ),
                    "Cbar7_rounding_false_positive": m.get("safe_margin.Cbar7_strict", {}).get(
                        "is_rounding_false_positive"
                    ),
                },
            }
        )
    return out


PROVISIONAL_SURVIVOR_NOTES = {
    "P2-W02-POSET-CLOSURE-01": {
        "mechanism": "finitely-presented partial Vrana-type functional on the strong-product/disjoint-union closure (order <= 13) of the minimal poset {K2,P6,C5,C7,Cbar7,C9,Pet}",
        "verdict": "provisional gate passer only; finite partial functional, NOT a proved global spectral point",
        "duplicate_risk": (
            "Matches ROSTER w02 (verdict closed_duplicate): the finite scalar P1-P4 cone on the minimal poset is "
            "already characterized in map section 4 / Target (b); a finite partial functional on order <=13 is not "
            "evidence of a global Vrana spectral point. No global tensor-closure/P1-P4 proof is supplied."
        ),
    },
    "P2-W04-CLOSEDWALK-FCC": {
        "mechanism": "closed-walk weighted fractional-clique-cover corner with w_v=c4(v)^3*c5(v)^(-2.23)",
        "verdict": "provisional gate passer only; finite-gate; global tensor closure/submultiplicativity not proved",
        "duplicate_risk": (
            "Matches ROSTER w04 (vertex_weighted, closed_duplicate): weighted fractional clique cover is a "
            "nonnegative packing / chi_bar_f-type LP (Bucket 1) with vertex weights from closed-walk counts "
            "(Bucket 3/17 risk); finite-gate product equality on vertex-transitive products is by construction. "
            "No global strong-product submultiplicativity proof is supplied (candidate: finite-gate provisional "
            "survivor only)."
        ),
    },
    "P2-W22-MS-QUAD-47": {
        "mechanism": "asymmetric quadratic Motzkin-Straus tilt phi(G)=1/min_{x in Delta} x^T(I+(4/7)A_G)x",
        "verdict": "provisional gate passer only; NOT a proved spectral point",
        "duplicate_risk": (
            "Bucket 9 (Motzkin-Straus/Lagrangian saddle); prior cycle24 Thm B24.1 retired non-PSD Motzkin-Straus "
            "homotopies / K^(0)/K^(1) / Horn cones, and P4-H2.v1 retired p-Motzkin-Straus. Global strong-product "
            "submultiplicativity for all graphs is NOT proved (candidate's own manifest)."
        ),
    },
}


def _snapshot_transition(own_dir: Path, gate_audit: dict) -> dict | None:
    """Compare the current v5 scan with the saved pre-v5 (v3) audit snapshot."""
    path = own_dir / "output_v3_snapshot.json"
    if not path.is_file():
        return None
    try:
        with path.open(encoding="utf-8") as fh:
            prev = json.load(fh)
    except Exception as exc:  # noqa: BLE001
        return {"error": f"cannot read previous snapshot: {type(exc).__name__}: {exc}"}
    pscan = prev.get("candidate_scan", {}).get("scan", {})
    prev_audit_pass = set(pscan.get("unique_audit_passed_ids", []))
    prev_formal_pass = {
        c["candidate_id"]
        for c in prev.get("candidate_scan", {}).get("candidates", [])
        if c.get("gate_equivalent_passed") and c.get("candidate_id")
    }
    now_audit_pass = set(gate_audit["scan"]["unique_audit_passed_ids"])
    now_formal_pass = {
        c["candidate_id"]
        for c in gate_audit["candidates"]
        if c.get("gate_equivalent_passed") and c.get("candidate_id")
    }
    return {
        "previous_snapshot": "output_v3_snapshot.json",
        "previous_reference_gate_version": prev.get("candidate_scan", {}).get("reference_gate_version"),
        "current_reference_gate_version": gate_audit["reference_gate_version"],
        "previous_unique_candidate_count": pscan.get("unique_candidate_id_count"),
        "previous_audit_passed_ids": sorted(prev_audit_pass),
        "current_audit_passed_ids": sorted(now_audit_pass),
        "previous_audit_passers_now_failing": sorted(prev_audit_pass - now_audit_pass),
        "new_audit_passers_since_snapshot": sorted(now_audit_pass - prev_audit_pass),
        "previous_formal_gate_passed_ids": sorted(prev_formal_pass),
        "current_formal_gate_passed_ids": sorted(now_formal_pass),
        "previous_formal_gate_passers_now_failing": sorted(prev_formal_pass - now_formal_pass),
        "note": (
            "The previous snapshot was the pre-v5 audit run (schema v3, 9 keys + extra alpha/theta-lower "
            "checks). Candidates that fail v5 now include missing P3/C4/P6/C9/Pet keys, gate0 lower-bound "
            "violations, or the v5 strict margin <1e-9."
        ),
    }


def _dynamic_kills(gate_audit: dict) -> list[dict]:
    out: list[dict] = []
    seen_ids: set[str] = set()
    agent_scope_ids = {
        c["candidate_id"] for c in gate_audit["candidates"] if c["scope"] == "agent" and c["candidate_id"]
    }
    # Prefer agent-scope primary records over pod-level lead mirrors.  A pod
    # mirror with no agent-scope counterpart is still audited; a stale pod
    # mirror of an existing agent-scope candidate is reported via
    # scan.scope_mismatches instead of duplicating the candidate.
    ordered = sorted(
        gate_audit["candidates"], key=lambda c: (0 if c["scope"] == "agent" else 1, c["candidate_dir"])
    )
    for cand in ordered:
        if cand["audit_passed"] or not cand["manifest_present"]:
            continue
        if cand["scope"] == "pod" and cand["candidate_id"] in agent_scope_ids:
            continue
        dedupe_key = cand["candidate_id"] or cand["candidate_dir"]
        if dedupe_key in seen_ids:
            continue
        seen_ids.add(dedupe_key)
        observed_by_id = {c["id"]: c["observed"] for c in cand["checks"]}
        witness_margins: dict = {}
        for cid in cand["failed_checks"]:
            short = cid
            if cid in cand["margins"]:
                witness_margins[cid] = cand["margins"][cid]
            elif cid == "gate2.C5" and "gate2.C5" in cand["margins"]:
                witness_margins[cid] = cand["margins"][cid]
            else:
                witness_margins[cid] = observed_by_id.get(cid)
        out.append(
            {
                "id": f"dynamic.{cand['candidate_dir']}",
                "source": "runtime candidate scan",
                "candidate_dir": cand["candidate_dir"],
                "candidate_id": cand["candidate_id"],
                "status": "killed",
                "failed_check_ids": cand["failed_checks"],
                "failed_check_id": cand["failed_checks"][0] if cand["failed_checks"] else None,
                "smallest_falsifying_witness": (
                    f"candidate {cand['candidate_id'] or cand['candidate_dir']} failed "
                    f"{len(cand['failed_checks'])} audit check(s)"
                ),
                "exact_witness": witness_margins,
                "theorem_or_reason": "; ".join(
                    f"{c['id']}: observed={c['observed']!r} required={c['required']}"
                    for c in cand["checks"]
                    if not c["passed"]
                ),
            }
        )
    return out


def main(argv: list[str] | None = None) -> int:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pod-root", default=None, help="Pod 2 root; default is derived from this script's location")
    parser.add_argument("--timeout", type=float, default=60.0, help="per-evaluator timeout seconds")
    parser.add_argument("--json-out", default=None, help="optional output path (also printed to stdout)")
    args = parser.parse_args(argv)

    own_dir = Path(__file__).resolve().parent
    pod_root = Path(args.pod_root).resolve() if args.pod_root else own_dir.parent.parent
    gate_audit = audit_gate.run_audit(pod_root, timeout=args.timeout)
    static = _static_kills()
    dynamic = _dynamic_kills(gate_audit)
    gate_passing_refuted = _gate_passing_refuted(gate_audit)
    refuted_ids = {x["candidate_id"] for x in gate_passing_refuted}
    provisional_survivors = [
        cid
        for cid in gate_audit["scan"]["unique_audit_passed_ids"]
        if cid not in refuted_ids and cid not in audit_gate.LEAD_FLAGGED_ROUNDING_KILLS
    ]

    assignment_out = []
    for a in ASSIGNMENTS:
        assignment_out.append(
            {
                "worker": a["worker"],
                "subteam": a["subteam"],
                "mechanism": a["mechanism"],
                "verdict": a["verdict"],
                "closest_buckets": a["closest_buckets"],
                "closest_bucket_names": {str(b): _bucket_names[b] for b in a["closest_buckets"]},
                "reason": a["reason"],
            }
        )

    result = {
        "agent": "p2-w23",
        "pod": "pod2_vrana",
        "subteam": "audit_kill_ledger",
        "schema_version": "p2-w23-audit-output-v1",
        "status": "audit_complete",
        "deliverable_scope": {
            "bucket_audit": "MASTER_OBSTRUCTION_MAP_2026-12-20.md Buckets 1-28 vs ROSTER.md w01-w22",
            "gate_verifier": (
                "audit_gate.py (clean-room Species-2 re-implementation of gate v5 2026-12-20-v5: 14 finite "
                "keys, gate0 known lower bounds, strict margin 1e-9; no candidate imports)"
            ),
            "kill_ledger": "prior mechanisms with exact witnesses + all runtime failing candidates",
            "rounding_policy": (
                "Gate v5 strict margin is 1e-9; lead further requires safe margin > 1e-6. C7 within 1e-6 of "
                "vartheta(C7) is a rounding false positive KILL with exact margin recorded; "
                "p2_w12_nonhermitian_hyperbolic_pencil is lead-flagged KILLED."
            ),
        },
        "duplicate_audit": {
            "counts": {
                "roster_assignments": len(ASSIGNMENTS),
                "closed_duplicate": _verdict_counts.get(VERDICT_CLOSED, 0),
                "legitimate_new_twist": _verdict_counts.get(VERDICT_NEW, 0),
                "unclear": _verdict_counts.get(VERDICT_UNCLEAR, 0),
                "buckets_total": len(BUCKETS),
                "buckets_with_at_least_one_roster_mechanism": len(_buckets_with_roster),
                "buckets_without_direct_roster_mechanism": len(_buckets_without_roster),
                "buckets_without_direct_roster_list": _buckets_without_roster,
                "roster_bucket_links": sum(len(a["closest_buckets"]) for a in ASSIGNMENTS),
            },
            "assignments": assignment_out,
            "buckets": BUCKETS,
        },
        "candidate_scan": gate_audit,
        "version_transition_vs_v3_snapshot": _snapshot_transition(own_dir, gate_audit),
        "kill_ledger": {
            "static_kill_count": len(static),
            "dynamic_kill_count": len(dynamic),
            "dynamic_kill_count_note": "deduplicated by candidate_id, preferring agent-scope over pod mirror",
            "total_kill_count": len(static) + len(dynamic),
            "static": static,
            "dynamic": dynamic,
            "gate_passing_but_refuted_controls": gate_passing_refuted,
            "passing_runtime_candidates": gate_audit["passed_candidate_ids"],
            "unique_gate_passing_candidate_ids": gate_audit["scan"]["unique_audit_passed_ids"],
            "provisional_survivor_ids_after_rounding_and_refutation": provisional_survivors,
            "provisional_survivor_notes": {
                cid: PROVISIONAL_SURVIVOR_NOTES.get(cid, "no auditor note") for cid in provisional_survivors
            },
            "scope_mismatches_note": (
                "agent-scope candidate directories are primary; pod-level candidates/* are lead mirrors. "
                "See candidate_scan.scan.scope_mismatches for stale mirrors."
            ),
            "failing_runtime_candidates": gate_audit["failed_candidate_ids"],
        },
        "falsifier": (
            "Rerun `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error agents/p2-w23/script.py` "
            "from runs/round1/pod2_vrana after any new candidate directory appears: audit_gate rescans "
            "agents/*/candidates/* and candidates/*, and any candidate failing a Species-2 gate inequality, "
            "alpha-validity, or exact-margin consistency is reported with its failed check id and exact numeric "
            "excess/deficit. Duplicate verdicts are falsified by a concrete new object passing Gate 1-3 whose "
            "mechanism is not an instance of the cited closed bucket."
        ),
    }
    text = json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False)
    if args.json_out:
        out_path = Path(args.json_out)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
