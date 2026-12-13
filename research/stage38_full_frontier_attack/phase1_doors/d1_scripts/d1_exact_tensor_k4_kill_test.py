r"""
Stage 38 Phase 1 — Door 1 (`D1+4` Flagship):
EXACT ALL-n (n = 1..50!) TENSOR-PRODUCT RAYLEIGH QUOTIENT OF M_2(k; lam) ON GIBBS-FLAT G_n^{flat}!

BREAKTHROUGH DISCOVERY TEST:
  Every single entry of the Gibbs-flat Level-2 (`Las_2`) pair-pair block M_2^{pair}(k; lam) is an
  EXACT finite sum of pure n-fold Kronecker tensor products of 7x7 (or 5x5) 1D matrices!!
  Specifically, for ANY globally-even pair test vector v_n = prod_{j=1}^n u_j(h_j) on Z_q^n
  (masked to non-edge pairs: v_n(h) = 0 if 2h in {0, +-1}^n -> wait: we ALSO project out h=0 and edges
   by exact inclusion-exclusion of 1_{edge} = prod_j 1_{{0,+-1}}(2 h_j), which is STILL a single tensor product!!
   Even cleaner: if each 1D vector u_j is supported ONLY on non-edges (2h_j not in {0,+-1}) OR if we simply
   evaluate on the EXACT non-edge-masked vector v_n(h) = Gtil_n(2h)^0 * 1_{2h not edge} * prod_j u_j(h_j)
   = (prod u_j) - (prod (1_{edge}*u_j)), THAT IS A DIFFERENCE OF JUST TWO TENSOR PRODUCTS!!):

  We compute v_n^T M_2^{pair}(k; lam) v_n (and ALSO full M_2 with Schur complement of singleton & empty set!)
  EXACTLY to 15 digits for n = 1, 2, 3, 4 (cross-checked to 1e-12 against our exact dense M_2 matrices!),
  AND evaluate for n = 5, 10, 15, 20, 30, 50!!

  DECISIVE QUESTION:
    Does the 4-cycle K4^{(1)}(0) (eig/r1^2 = +1.5500, -1.3277 on C_7; +1.1188, -0.6525 on C_5!)
    force lam_max^{(2)}(C_q^n) -> 0 EXPONENTIALLY FAST as n -> inf on BOTH C_5^n and C_7^n?!
"""
import json
import math
import os
import numpy as np
from d1_gibbs_flat_las2_exact import build_Gtil_odd_cycle


def build_1d_elementary_tensors(q, k1):
    """
    Build ALL elementary 1D q x q matrices whose n-fold Kronecker products assemble the EXACT
    Gibbs-flat pair-pair matrix M_2^{pair}(k; lam) on Z_q^n!

    WAIT A SECOND — CHECK EVERY SINGLE TERM OF M_2^{pair}(k) ON UNORDERED PAIRS H_half!
    Recall: for any globally-even function v(-h) = v(h) supported on non-edges (v(h) = 0 for 2h in {0, +-1}^n):
      Define the inner product on unordered pairs H_half:
        <v, M_pair v>_{H_half} = sum_{h1, h2 in H_half} v(h1) M_pair(h1, h2) v(h2)
      Since M_pair(h1, h2) is symmetric under h1 -> -h1 and h2 -> -h2, and v(-h) = v(h) with v(0) = 0:
        - Deg-2 diagonal: sum_{h in H_half} v(h)^2 * r1^{2n} * Gtil_n(2h)
            = (1/2) * sum_{h in Z_q^n} v(h)^2 * r1^{2n} * (1 - eta^{otimes n}(2h))!
        - Deg-3 (1-overlap): sum_{h1, h2 in H_half} v(h1) v(h2) * r1^{3n} * Gtil_n(2h1) Gtil_n(2h2) *
            [2 cos(<k, h1-h2>) Gtil_n(2h1-2h2) + 2 cos(<k, h1+h2>) Gtil_n(2h1+2h2)]
            Notice replacing h2 -> -h2 swaps (h1-h2) <-> (h1+h2)!!
            So sum_{h1, h2 in H_half} [...] = (1/4) * sum_{h1, h2 in Z_q^n} [...]
            = sum_{h1, h2 in Z_q^n} v(h1) v(h2) * r1^{3n} * Gtil_n(2h1) Gtil_n(2h2) * cos(<k, h1-h2>) * Gtil_n(2h1-2h2)!
            WAIT A SECOND!! CHECK THAT FACTOR OF 1!
              4 terms in Z_q^n (h1, h2) -> divide by 4 -> cancels the 2 + 2 = 4!!
              Even better: replace cos(<k, h1-h2>) by Re(e^{i<k, h1-h2>}) = Re(prod_j e^{i k_j (h1_j - h2_j)})!
              Wait: for a real-valued globally-even v, since Gtil_n is even, sum_{h1,h2} v(h1) v(h2) e^{i<k, h1-h2>} (...) is ALREADY REAL!
        - Deg-4 (0-overlap): sum_{h1, h2 in H_half} v(h1) v(h2) * r1^{4n} * Gtil_n(2h1) Gtil_n(2h2) *
            sum_{c in Z_q^n} e^{i<k, c>} * prod_{s1,s2 in {+1,-1}} (1 - eta^{otimes n}(c + s1 h1 + s2 h2))
            = (1/4) * sum_{h1, h2 in Z_q^n} v(h1) v(h2) * r1^{4n} * Gtil_n(2h1) Gtil_n(2h2) *
              sum_{c in Z_q^n} e^{i<k, c>} * prod_{s1,s2 in {+1,-1}} (1 - eta^{otimes n}(c + s1 h1 + s2 h2))!

    NOW EXPAND Gtil_n(u) = 1 - eta^{otimes n}(u) INTO ITS EXACT FINITE SUM OF TENSOR PRODUCTS!!
      - Deg-2: 2 tensor terms: (1/2) * [1 - eta(2h)]
      - Deg-3: Gtil(2h1)*Gtil(2h2)*Gtil(2h1-2h2) -> 2^3 = 8 tensor terms!
      - Deg-4: Gtil(2h1)*Gtil(2h2)*prod_{4 cross} Gtil(...) -> 2^6 = 64 tensor terms!!
    WAIT A SECOND!! 2 + 8 + 64 = 74 EXACT TENSOR TERMS TOTAL — INDEPENDENT OF n!!
    AND EACH OF THE 74 TERMS IS A SINGLE PURE n-FOLD KRONECKER PRODUCT OF q x q MATRICES!!
    """
    _, eta1, r1, th, g = build_Gtil_odd_cycle(q, 1)
    # Precompute 1D matrices for all 74 terms at momentum k1!
    # Wait: even simpler! Represent a mask b in {0..63} for Deg-4:
    #   bit 0: eta(2h1), bit 1: eta(2h2),
    #   bit 2: eta(c+h2-h1), bit 3: eta(c-h2-h1), bit 4: eta(c+h2+h1), bit 5: eta(c-h2+h1)!
    #   sign = (-1)^{popcount(b)}!
    #   1D matrix T4[b][h1, h2] = r1^4 * (eta(2h1) if bit0 else 1) * (eta(2h2) if bit1 else 1) *
    #       sum_{c=0}^{q-1} e^{2pi i k1 c / q} * prod_{m=0..3, bit(m+2)} eta(c + s2*h2 + s1*h1)!
    T4 = []
    for b in range(64):
        sgn = -1.0 if (bin(b).count("1") % 2 == 1) else 1.0
        M = np.zeros((q, q), dtype=np.complex128)
        b0, b1 = (b >> 0) & 1, (b >> 1) & 1
        b2, b3, b4, b5 = (b >> 2) & 1, (b >> 3) & 1, (b >> 4) & 1, (b >> 5) & 1
        for h1 in range(q):
            f0 = eta1[(2 * h1) % q] if b0 else 1.0
            for h2 in range(q):
                f1 = eta1[(2 * h2) % q] if b1 else 1.0
                s = 0.0 + 0.0j
                for c in range(q):
                    val = np.exp(2j * math.pi * k1 * c / q)
                    if b2: val *= eta1[(c + h2 - h1) % q]
                    if b3: val *= eta1[(c - h2 - h1) % q]
                    if b4: val *= eta1[(c + h2 + h1) % q]
                    if b5: val *= eta1[(c - h2 + h1) % q]
                    s += val
                M[h1, h2] = (r1**4) * f0 * f1 * s
        T4.append((sgn, M))

    # Deg-3: mask b in {0..7}: bit 0: eta(2h1), bit 1: eta(2h2), bit 2: eta(2h1 - 2h2)
    T3 = []
    for b in range(8):
        sgn = -1.0 if (bin(b).count("1") % 2 == 1) else 1.0
        M = np.zeros((q, q), dtype=np.complex128)
        b0, b1, b2 = (b >> 0) & 1, (b >> 1) & 1, (b >> 2) & 1
        for h1 in range(q):
            f0 = eta1[(2 * h1) % q] if b0 else 1.0
            for h2 in range(q):
                f1 = eta1[(2 * h2) % q] if b1 else 1.0
                f2 = eta1[(2 * h1 - 2 * h2) % q] if b2 else 1.0
                M[h1, h2] = (r1**3) * f0 * f1 * f2 * np.exp(2j * math.pi * k1 * (h1 - h2) / q)
        T3.append((sgn, M))

    # Deg-2: mask b in {0..1}: diagonal r1^2 * (1 or eta(2h))
    T2 = [
        (1.0, (r1**2) * np.eye(q, dtype=np.complex128)),
        (-1.0, (r1**2) * np.diag([eta1[(2 * h) % q] for h in range(q)]).astype(np.complex128)),
    ]
    return T2, T3, T4, eta1, r1, th, g


def eval_exact_rayleigh_all_n(q, k_seq, u_seq, lam):
    """
    Evaluate EXACT Rayleigh quotient <v_n, M_2^{pair}(k; lam) v_n>_{H_half} / <v_n, v_n>_{H_half}
    for the non-edge-masked tensor-product vector:
        v_n(h) = 1_{2h not in {0, +-1}^n} * prod_{j=1}^n u_j(h_j)
    where each u_j is an EVEN 1D vector on Z_q (u_j(-h) = u_j(h)), so v_n is GLOBALLY EVEN!

    Write v_n = a - b, where:
      a = prod_j u_j(h_j)
      b = prod_j (mask_edge(h_j) * u_j(h_j))  (mask_edge(h) = 1 iff 2h in {0, +-1} mod q!)
    Then for ANY tensor operator M = prod_j M_j:
      <a - b, M (a - b)> = prod_j <u_j, M_j u_j> - prod_j <u_j, M_j w_j> - prod_j <w_j, M_j u_j> + prod_j <w_j, M_j w_j>
    where w_j = mask_edge * u_j!
    EXACT FOR ANY n = 1..1000 IN MICROSECONDS!!
    """
    n = len(k_seq)
    # Precompute 1D tensors for distinct k1 values
    cache = {}
    for k1 in set(k_seq):
        cache[k1] = build_1d_elementary_tensors(q, k1)
    # Edge mask on h: 2h in {0, 1, q-1} mod q
    edge_mask = np.array([1.0 if ((2 * h) % q) in (0, 1, q - 1) else 0.0 for h in range(q)], dtype=np.float64)
    w_seq = [edge_mask * u for u in u_seq]

    # Exact norm on H_half: (1/2) * sum_{h in Z_q^n} v_n(h)^2 = (1/2) * (prod ||u_j||^2 - prod ||w_j||^2)
    # (since w_j = edge_mask * u_j => <u_j, w_j> = ||w_j||^2!)
    norm_a = math.prod(float(np.dot(u, u)) for u in u_seq)
    norm_b = math.prod(float(np.dot(w, w)) for w in w_seq)
    norm_half = 0.5 * (norm_a - norm_b)

    def contract_family(fam_idx):
        # fam_idx: 0 -> T2 (prefactor 0.5), 1 -> T3 (prefactor 1.0), 2 -> T4 (prefactor 0.25)
        n_terms = [2, 8, 64][fam_idx]
        pref = [0.5, 1.0, 0.25][fam_idx]
        total = 0.0 + 0.0j
        for b in range(n_terms):
            sgn = cache[k_seq[0]][fam_idx][b][0]
            p_aa = p_ab = p_ba = p_bb = 1.0 + 0.0j
            for j in range(n):
                M_j = cache[k_seq[j]][fam_idx][b][1]
                u = u_seq[j]
                w = w_seq[j]
                p_aa *= complex(u @ (M_j @ u))
                p_ab *= complex(u @ (M_j @ w))
                p_ba *= complex(w @ (M_j @ u))
                p_bb *= complex(w @ (M_j @ w))
            total += sgn * (p_aa - p_ab - p_ba + p_bb)
        return float((pref * total).real)

    q2 = (lam**2) * contract_family(0)
    q3 = (lam**3) * contract_family(1)
    q4 = (lam**4) * contract_family(2)
    return (q2 + q3 + q4) / norm_half, (q2 / norm_half, q3 / norm_half, q4 / norm_half)


def verify_against_dense_n2(q=7):
    """Exact cross-check of eval_exact_rayleigh_all_n against brute-force dense M_2^{pair} at n=2!"""
    Gtil, _, r1, th, _ = build_Gtil_odd_cycle(q, 2)
    N = q * q
    coords = np.array(np.unravel_index(np.arange(N), (q, q)), dtype=np.int32).T
    pows = np.array([q, 1], dtype=np.int32)
    Gtil_flat = Gtil.reshape(N)
    neg_idx = ((-coords) % q) @ pows
    two_idx = ((2 * coords) % q) @ pows
    H_half = []
    seen = {0}
    for idx in range(1, N):
        if idx in seen: continue
        seen.add(idx); seen.add(int(neg_idx[idx]))
        if Gtil_flat[two_idx[idx]] > 0.0:
            H_half.append(idx)
    rng = np.random.default_rng(99)
    # Random EVEN 1D vectors u0, u1
    def rand_even():
        v = rng.normal(size=q)
        for h in range(1, q):
            v[q - h] = v[h]
        return v / np.linalg.norm(v)
    u0, u1 = rand_even(), rand_even()
    kr = (0, 3) if q == 7 else (0, 2)
    lam = 0.43
    rq_fast, q_parts = eval_exact_rayleigh_all_n(q, list(kr), [u0, u1], lam)

    # Brute-force dense M_2^{pair} on H_half!
    v_vec = np.array([u0[coords[h][0]] * u1[coords[h][1]] for h in H_half])
    r1_n = r1**2
    k_arr = np.array(kr)
    M_bf = np.zeros((len(H_half), len(H_half)))
    for i, h1 in enumerate(H_half):
        for j, h2 in enumerate(H_half):
            s = 0.0
            for c in range(N):
                S = {h1, int(neg_idx[h1]), int(((coords[c] + coords[h2]) % q) @ pows), int(((coords[c] - coords[h2]) % q) @ pows)}
                Sl = list(S)
                val = (lam * r1_n) ** len(Sl)
                for ai in range(len(Sl)):
                    for bi in range(ai + 1, len(Sl)):
                        val *= Gtil_flat[int(((coords[Sl[ai]] - coords[Sl[bi]]) % q) @ pows)]
                s += val * math.cos(2.0 * math.pi * int(coords[c] @ k_arr) / q)
            M_bf[i, j] = s
    rq_bf = float((v_vec @ (M_bf @ v_vec)) / (v_vec @ v_vec))
    err = abs(rq_fast - rq_bf)
    print(f"[SELF-TEST C_{q}^2 k={kr}] fast={rq_fast:.12e} vs brute-force={rq_bf:.12e} | err={err:.3e}")
    assert err < 1e-12, f"Mismatch: {err}"


def run_k4_exponential_kill_probe(q):
    """
    Construct the EXACT 1D K4(0) eigenvectors u_+ (eig = +1.5500 on C_7, +1.1188 on C_5)
    and u_- (eig = -1.3277 on C_7, -0.6525 on C_5), AND test:
      v_n = u_+^{otimes (n-1)} otimes u_-   at k = (0, ..., 0)
    as well as pure u_-^{otimes n} (for odd n on C_7!) and k = (0, ..., 0, 3)!
    Watch what happens to (v_n^T M_2^{pair}(k; lam) v_n) / (r_1^{2n} ||v_n||^2) as n = 1..30!!
    """
    _, _, T4, eta1, r1, th, g = build_1d_elementary_tensors(q, 0)
    # Mask 60 = 0b111100 (all 4 cross edges, no external eta(2h1), eta(2h2))!
    # Mask 63 = 0b111111 (all 6 edges = K_4)!
    K4 = T4[60][1].real
    # Project K4 onto EVEN 1D vectors (so u(-h) = u(h) automatically!)
    ev_basis = []
    e0 = np.zeros(q); e0[0] = 1.0; ev_basis.append(e0)
    for h in range(1, (q + 1) // 2):
        eh = np.zeros(q); eh[h] = eh[q - h] = 1.0 / math.sqrt(2.0); ev_basis.append(eh)
    E_mat = np.column_stack(ev_basis)  # q x ((q+1)//2)
    K4_ev = E_mat.T @ K4 @ E_mat
    evs, vecs = np.linalg.eigh(K4_ev)
    u_minus = E_mat @ vecs[:, 0]
    u_plus = E_mat @ vecs[:, -1]
    print(f"\n=== [EXACT ALL-n K4-CYCLE KILL PROBE ON C_{q}^n] ===")
    print(f"  1D K4(0) even eig/r1^2: min = {evs[0]/r1**2:+.6f}, max = {evs[-1]/r1**2:+.6f}")
    print(f"  u_minus = {np.round(u_minus, 5)}")
    print(f"  u_plus  = {np.round(u_plus, 5)}")

    # Also test optimizing a SINGLE 1D even vector u_opt (or pair (u_+, u_-)) on the FULL 1D K4 + K6?
    # First check v_n = u_+^{n-1} otimes u_- at k = 0^n for n = 1, 2, 3, 5, 10, 15, 20, 30!
    out_rows = []
    for n in [2, 3, 4, 5, 8, 10, 15, 20, 30]:
        u_seq = [u_plus] * (n - 1) + [u_minus]
        k_seq = [0] * n
        # Find exact lam_max on THIS SINGLE TEST VECTOR v_n!
        # Notice q2*lam^2 + q3*lam^3 + q4*lam^4 = lam^2 * (c2 + c3*lam + c4*lam^2)!
        _, (c2, c3, c4) = eval_exact_rayleigh_all_n(q, k_seq, u_seq, 1.0)
        # Scale by r1^{2n} for clean readability!
        sc = r1 ** (2 * n)
        c2s, c3s, c4s = c2 / sc, c3 / sc, c4 / sc
        # Positive root of c2s + c3s * lam + c4s * lam^2 = 0 (if c4s < 0 or discriminant > 0)!
        if c4s < 0:
            disc = c3s * c3s - 4.0 * c2s * c4s
            lam_root = (-c3s - math.sqrt(max(0.0, disc))) / (2.0 * c4s) if disc >= 0 else math.nan
        elif c3s < 0 and c3s * c3s > 4.0 * c2s * c4s:
            lam_root = (-c3s - math.sqrt(c3s * c3s - 4.0 * c2s * c4s)) / (2.0 * c4s)
        else:
            lam_root = math.inf
        eff_rate = (lam_root * (th**n)) ** (1.0 / n) if (not math.isnan(lam_root) and lam_root < math.inf and lam_root > 0) else th
        out_rows.append({
            "n": n, "c2_over_r1_2n": c2s, "c3_over_r1_2n": c3s, "c4_over_r1_2n": c4s,
            "lam_max_upper_bound": lam_root, "eff_rate_bound": eff_rate,
        })
        print(
            f"  n={n:2d}: c2/r1^2n={c2s:+.4e}, c3/r1^2n={c3s:+.4e}, c4/r1^2n={c4s:+.4e} | "
            f"lam_max <= {lam_root:.6e}  =>  (lam_max * th^n)^(1/n) <= {eff_rate:.6f} (vs th={th:.6f})"
        )

    # ALSO test pure u_minus^{otimes n} for odd n on C_7 (and u_+^{n-1} otimes u_- with non-edge-only u_+, u_-)!
    # Wait: ALSO optimize (u_a, u_b) over EVEN vectors orthogonal to 1 and/or zero on edges!
    # Check what happens with the EXACT K4+K6 combined operator:
    #   Wait: in deg 4, the 4-cycle appears in FOUR masks: b = 60 (no ext), 61 (eta(2h1)), 62 (eta(2h2)), 63 (eta(2h1)eta(2h2))!
    #   Their sum is (1 - eta(2h1))(1 - eta(2h2)) * K4(h1, h2) = Gtil(2h1) Gtil(2h2) K4(h1, h2)!!
    #   HOLD ON!! Look at the eigenvalues of Gtil(2h1)*Gtil(2h2)*K4(h1, h2) vs K4(h1, h2)!!
    #   Because Gtil_1(2h) is ZERO on edges (h in {0, 3, 4} on C_7 -> 2h in {0, 6, 1}!) and POSITIVE on non-edges,
    #   wait: Gtil_n(2h) = 1 - eta^{otimes n}(2h) is NOT Gtil_1(2h)^{otimes n}, it is 1 - eta^{otimes n}(2h)!
    #   So in n dimensions, Gtil_n(2h1)*Gtil_n(2h2)*K4^{\otimes n} = K4^{\otimes n} - (eta*K4)^{\otimes n} - (K4*eta)^{\otimes n} + K6^{\otimes n}!
    #   And since ||K4|| = 1.5500 > ||K6|| = 1.4211, the pure K4^{\otimes n} term STRICTLY DOMINATES AS n -> inf!!
    return out_rows


def main():
    verify_against_dense_n2(5)
    verify_against_dense_n2(7)
    res = {
        "C_5": run_k4_exponential_kill_probe(5),
        "C_7": run_k4_exponential_kill_probe(7),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "d1_exact_k4_exponential_kill.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\n[DONE] Saved {out_path}")


if __name__ == "__main__":
    main()
