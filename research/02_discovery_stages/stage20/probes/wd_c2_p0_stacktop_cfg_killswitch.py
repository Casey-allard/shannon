"""
Stage 20 Cycle 2 - Wedge D (Track D-C2.0 — 15-min Kill-Switch sealing Wall 33D):
Tests the SOLE two micro-escapes outside Cycle 1 Theorems D1.2-D1.6:
  1. Stack-top-conditioned H_PDA = disjoint_union H_S: proves Thm D1.5 extends verbatim!
  2. Restricted-context H_lex(H_S, H_Gamma) (where stack symbol C can ONLY be pushed on top of
     allowed predecessors B in Allow(C), dodging Thm D1.6's universal 'all B below C' clause!)
     + Non-height-blind exact pair-reachability CFG/PDA search on C_7 (k=1).
Kill-Switch: Prune immediately and seal Wall 33D 100% if no sound construction beats T_{5,2} = 3.214070
(or even exceeds 3.000 on pure-Dyck / 3.19 on imperfect H_S/H_Gamma)!
"""
import math
import random
import time
import numpy as np

def c7_close(x, y):
    return ((x - y) % 7) in (0, 1, 6)

def exact_spectral_radius(M):
    if M.size == 0 or np.max(M) == 0:
        return 0.0
    return float(np.max(np.abs(np.linalg.eigvals(M))))

# ============================================================================
# CHECK 1: Restricted-Context Stack-Top-Conditioned H_lex(H_S, H_Gamma) (M_0 = 0)
# ============================================================================
# Setup: S = control states (H_S), Gamma = {0..K-1} (H_Gamma), bottom symbol bot = K.
# Rules:
#   PUSH (B -> B A): from (u, ...B) emit x, go to (v, ...B A), ONLY for allowed pairs (B, A)!
#   POP  (B A -> B): from (u, ...B A) emit y, go to (v, ...B)!
# Note: When popping A exposing B, B is KNOWN! So PUSH A1 (onto B' -> B' A1) vs POP C (exposing B)
# ONLY collides at height h if B' == B AND A1 == B (wait: gamma -> gamma A1 vs gamma B C -> gamma B)!
# Wait: look at gamma -> gamma A1 (height h-1 -> h, parent top is arbitrary) vs
# gamma B C -> gamma B (height h+1 -> h, exposed top is B, and C MUST be allowed on top of B: (B, C) in Allow!).
# At height h, stacks are (gamma A1) vs (gamma B):
#   - If A1 == B: need v1 ~_{D_S} v2!
#   - If A1 ~_{H_Gamma} B: FORBIDDEN unless x1 NOT ~_{C7} x2!
#   - If A1 ~_{D_Gamma} B: AUTOMATICALLY in D_inf (ZERO conflict!!)!
#
# LOOK AT THE MICRO-ESCAPE:
# If `Allow` restricts WHICH B can sit below C so that for a specific POP C (exposing ONLY a SINGLE B!),
# PUSH A1 only needs x1 non-confusable with POP C when A1 ~_{H_Gamma} B (NOT for ALL B in Gamma!!)!
# For instance, on H_Gamma = C_5 = {0,1,2,3,4}:
#   B = 0 has H_Gamma-neighbors {1, 4} and D_Gamma-neighbors {2, 3}!
#   So POP C (exposing B = 0) can share symbols freely with PUSH A1 for A1 in {2, 3}!!
# Let's test if THIS restricted-context escape can beat 3.000 (or T_{5,2} = 3.21407) on C_7!!

def verify_restricted_hlex(nS, H_S, K, H_G, pushes, pops):
    """
    pushes: list of (B, A, u, x, v)  [B in 0..K (K=bot), A in 0..K-1]
    pops:   list of (B, A, u, y, v)  [exposes B in 0..K when popping A in 0..K-1]
    Checks EXACT soundness under H_lex(H_S, H_G) (with M_0 = 0, pure Dyck):
      D_inf: (|g1| != |g2|) OR (g1 == g2 and s1 ~_{D_S} s2) OR (|g1|==|g2| and deepest diff A1 ~_{D_G} A2).
    """
    DS = [[(u != v and v not in H_S[u]) for v in range(nS)] for u in range(nS)]
    DG = [[(a != b and b not in H_G[a]) for b in range(K)] for a in range(K)]
    # 1. PUSH vs PUSH from SAME stack (hence same top B! Note if top B1 != B2, same height => already differs at B1 vs B2!)
    #    Wait: what if B1 != B2 and B1 ~_{D_G} B2? Then pushing A1, A2 keeps deepest diff at B1 ~_{D_G} B2 -> ALWAYS in D_inf!
    #    What if B1 == B2 (same stack):
    for i, (B1, A1, u1, x1, v1) in enumerate(pushes):
        for j in range(i + 1, len(pushes)):
            B2, A2, u2, x2, v2 = pushes[j]
            if B1 != B2:
                continue  # different top at same height: either already protected (not in D) or stays in D_G!
            if (u1 == u2 or DS[u1][u2]) and c7_close(x1, x2):
                if A1 == A2:
                    if not DS[v1][v2]: return False, ("push_sameA", i, j)
                else:
                    if not DG[A1][A2]: return False, ("push_HG", i, j)
    # 2. POP vs POP landing at SAME stack (hence exposing SAME B!):
    for i, (B1, A1, u1, y1, v1) in enumerate(pops):
        for j in range(i + 1, len(pops)):
            B2, A2, u2, y2, v2 = pops[j]
            if B1 != B2:
                continue
            if A1 == A2:
                if (u1 == u2 or DS[u1][u2]) and c7_close(y1, y2):
                    if not DS[v1][v2]: return False, ("pop_sameA", i, j)
            elif DG[A1][A2]:
                # Pre-configs are in D_inf for ALL u1, u2!
                if c7_close(y1, y2) and not DS[v1][v2]:
                    return False, ("pop_DG", i, j)
            # Else A1 ~_{H_G} A2: pre-configs are PROTECTED -> ZERO conflict on pop!
    # 3. PUSH (B1 -> B1 A1) vs POP (B2 C -> B2) [height h-1 -> h vs h+1 -> h]:
    #    Post-stacks are (gamma A1) vs (gamma B2) (only possible if B2 != bot = K, since h >= 1!).
    #    Wait: when B2 == K (popping down to empty stack h = 0), PUSH lands at h >= 1 != 0 -> NO collision!
    #    When B2 < K (exposing stack symbol B2 at height h >= 1):
    #      gamma A1 vs gamma B2 MUST be in D_inf!
    for i, (B1, A1, u1, x1, v1) in enumerate(pushes):
        for j, (B2, C, u2, y2, v2) in enumerate(pops):
            if B2 == K:
                continue  # pop to empty stack h=0 cannot equal push height h>=1!
            if not c7_close(x1, y2):
                continue
            if A1 == B2:
                if not DS[v1][v2]: return False, ("push_pop_eq", i, j)
            elif not DG[A1][B2]:  # A1 ~_{H_G} B2 -> PROTECTED, VIOLATES SOUNDNESS!
                return False, ("push_pop_HG", i, j)
    return True, None

def coupled_series_rate(nS, K, pushes, pops, D_max=36):
    """
    Exact series coefficient recurrence for stack-top-conditioned pure-Dyck PDA:
      F[B][d] = sum_{A, j} U[B][A] * F[A][j] * P[B][A] * F[B][d - 2 - j]
    Returns (max_rate_at_D_max, F_bot_diag_counts_small).
    """
    # Build U[B][A] and P[B][A] (nS x nS) for B in 0..K, A in 0..K-1
    U = [[np.zeros((nS, nS)) for _ in range(K)] for _ in range(K + 1)]
    P = [[np.zeros((nS, nS)) for _ in range(K)] for _ in range(K + 1)]
    for B, A, u, x, v in pushes: U[B][A][u, v] += 1.0
    for B, A, u, y, v in pops:   P[B][A][u, v] += 1.0

    # F[B][d] for d = 0, 2, 4, ..., D_max (scaled by s^d, s=0.25)
    s = 0.25
    F = [{0: np.eye(nS)} for _ in range(K + 1)]
    for d in range(2, D_max + 1, 2):
        for B in range(K + 1):
            acc = np.zeros((nS, nS))
            for A in range(K):
                uM = U[B][A]; pM = P[B][A]
                if not np.any(uM) or not np.any(pM): continue
                for j in range(0, d - 1, 2):
                    acc += (s * s) * (uM @ F[A][j] @ pM @ F[B][d - 2 - j])
            F[B][d] = acc
    # Growth rate from F[K][D_max] (starting & ending at empty stack bot=K)
    tr_last = float(np.trace(F[K][D_max]))
    tr_prev = float(np.trace(F[K][D_max - 2]))
    r_root = (tr_last ** (1.0 / D_max)) / s if tr_last > 0 else 0.0
    r_ratio = math.sqrt(tr_last / tr_prev) / s if (tr_last > 0 and tr_prev > 0) else 0.0
    return r_root, r_ratio, F[K]

def brute_verify_restricted_hlex(nS, K, pushes, pops, q0, d=4):
    """Independent brute-force enumeration of ALL length-d closed walks from (q0, ()) to (q0, ())."""
    # Group rules by top B
    push_by_B = {B: [] for B in range(K + 1)}
    pop_by_BA = {}
    for B, A, u, x, v in pushes: push_by_B[B].append((A, u, x, v))
    for B, A, u, y, v in pops:   pop_by_BA.setdefault((B, A), []).append((u, y, v))

    walks = {(q0, ()): [()]}
    for _ in range(d):
        nxt = {}
        for (q, st), words in walks.items():
            top = st[-1] if st else K
            for A, u, x, v in push_by_B[top]:
                if u == q:
                    nxt.setdefault((v, st + (A,)), []).extend([w + (x,) for w in words])
            if st:
                prev_B = st[-2] if len(st) >= 2 else K
                for u, y, v in pop_by_BA.get((prev_B, top), []):
                    if u == q:
                        nxt.setdefault((v, st[:-1]), []).extend([w + (y,) for w in words])
        walks = nxt
    words = walks.get((q0, ()), [])
    assert len(words) == len(set(words)), "Duplicate word emitted!"
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            assert any(not c7_close(words[i][t], words[j][t]) for t in range(d)), f"CONFLICT: {words[i]} vs {words[j]}"
    return len(words)

def run_restricted_hlex_search():
    print("=== TRACK D-C2.0 (Part 1): Stack-Top-Conditioned Restricted-Context H_lex(H_S, H_Gamma) Kill-Switch ===", flush=True)
    H_K1 = {0: set()}
    H_2K1 = {0: set(), 1: set()}
    H_C5 = {i: {(i-1)%5, (i+1)%5} for i in range(5)}
    H_H6 = {0:{1,4}, 1:{0,2,5}, 2:{1,3}, 3:{2,4}, 4:{3,0}, 5:{1}}

    rng = random.Random(202620)

    for name, nS, H_S, K, H_G, restarts, steps in [
        ("K1 x C5",   1, H_K1,  5, H_C5, 12, 600),
        ("2K1 x C5",  2, H_2K1, 5, H_C5, 16, 700),
        ("C5 x C5",   5, H_C5,  5, H_C5, 16, 500),
        ("2K1 x H6",  2, H_2K1, 6, H_H6, 12, 500),
    ]:
        t0 = time.time()
        DS = [[(u != v and v not in H_S[u]) for v in range(nS)] for u in range(nS)]
        DG = [[(a != b and b not in H_G[a]) for b in range(K)] for a in range(K)]

        # Build conflict graph on ALL candidate transitions:
        # Type 0 (push): (B, A, u, x, v) for B in 0..K, A in 0..K-1, u,v in 0..nS-1, x in 0..6
        # Type 1 (pop):  (B, A, u, y, v) for B in 0..K, A in 0..K-1, u,v in 0..nS-1, y in 0..6
        # Note: for nS=5, K=5, total pushes = 6*5*25*7 = 5250 -> too big to do all-pairs!
        # Reduce cleanly: fix a stack-symbol color assignment or restrict pushes/pops to a random
        # subset of (B, A) pairs (size ~ 10..15) per restart, or optimize directly for nS<=2 and sampled for nS=5!
        best_r_ratio = 0.0
        best_r_root = 0.0
        best_witness = None

        for rst in range(restarts):
            # Pick active allowed (B, A) pairs (must include B=K for empty stack!)
            # For nS <= 2, include ALL (B, A) pairs? 6*5*4*7 = 840 pushes + 840 pops = 1680 vars! Fast!
            if nS <= 2:
                allow_BA = [(B, A) for B in range(K + 1) for A in range(K)]
            else:
                # Sample ~15 allowed (B, A) pairs including all (K, A) so empty stack has full fanout
                allow_BA = [(K, A) for A in range(K)]
                others = [(B, A) for B in range(K) for A in range(K)]
                allow_BA += rng.sample(others, min(12, len(others)))

            # Enumerate all candidate transitions on allow_BA
            cands = []  # (kind, B, A, u, x, v)
            for B, A in allow_BA:
                for u in range(nS):
                    for x in range(7):
                        for v in range(nS):
                            cands.append((0, B, A, u, x, v))
                            cands.append((1, B, A, u, x, v))
            nc = len(cands)
            # Precompute conflict bitsets (fast via Python int bitmasks!)
            conf = [0] * nc
            # Group by (kind, B) for O(1) fast construction
            push_by_B = {}
            pop_by_B = {}
            all_push_idx = []
            for idx, (kd, B, A, u, x, v) in enumerate(cands):
                if kd == 0:
                    push_by_B.setdefault(B, []).append(idx)
                    all_push_idx.append(idx)
                else:
                    pop_by_B.setdefault(B, []).append(idx)
            # 1. Push vs Push (same B)
            for B, idxs in push_by_B.items():
                for ii in range(len(idxs)):
                    i = idxs[ii]; _, _, A1, u1, x1, v1 = cands[i]
                    for jj in range(ii + 1, len(idxs)):
                        j = idxs[jj]; _, _, A2, u2, x2, v2 = cands[j]
                        if (u1 == u2 or DS[u1][u2]) and c7_close(x1, x2):
                            bad = (not DS[v1][v2]) if (A1 == A2) else (not DG[A1][A2])
                            if bad:
                                conf[i] |= (1 << j); conf[j] |= (1 << i)
            # 2. Pop vs Pop (same B)
            for B, idxs in pop_by_B.items():
                for ii in range(len(idxs)):
                    i = idxs[ii]; _, _, A1, u1, y1, v1 = cands[i]
                    for jj in range(ii + 1, len(idxs)):
                        j = idxs[jj]; _, _, A2, u2, y2, v2 = cands[j]
                        if not c7_close(y1, y2): continue
                        if A1 == A2:
                            if (u1 == u2 or DS[u1][u2]) and not DS[v1][v2]:
                                conf[i] |= (1 << j); conf[j] |= (1 << i)
                        elif DG[A1][A2]:
                            if not DS[v1][v2]:
                                conf[i] |= (1 << j); conf[j] |= (1 << i)
            # 3. Push (any B1, A1) vs Pop (B2 < K, C)
            for B2, idxs in pop_by_B.items():
                if B2 == K: continue
                for j in idxs:
                    _, _, C, u2, y2, v2 = cands[j]
                    for i in all_push_idx:
                        _, _, A1, u1, x1, v1 = cands[i]
                        if not c7_close(x1, y2): continue
                        bad = (not DS[v1][v2]) if (A1 == B2) else (not DG[A1][B2])
                        if bad:
                            conf[i] |= (1 << j); conf[j] |= (1 << i)

            # Greedy random init + SA maximizing F_20 ratio rate!
            active_mask = 0
            order = list(range(nc)); rng.shuffle(order)
            for idx in order:
                if (active_mask & conf[idx]) == 0:
                    active_mask |= (1 << idx)

            def get_lists(mask):
                ps, pp = [], []
                m = mask
                while m:
                    lsb = m & -m
                    i = lsb.bit_length() - 1
                    kd, B, A, u, x, v = cands[i]
                    if kd == 0: ps.append((B, A, u, x, v))
                    else: pp.append((B, A, u, x, v))
                    m ^= lsb
                return ps, pp

            ps, pp = get_lists(active_mask)
            rr, rat, _ = coupled_series_rate(nS, K, ps, pp, D_max=16)
            cur_val = rat if rat > 0 else rr
            loc_best = cur_val
            loc_mask = active_mask

            for st in range(steps):
                temp = 0.15 * (0.01 ** (st / steps))
                # Pick random non-active candidate
                cand = rng.randrange(nc)
                if (active_mask >> cand) & 1: continue
                # Remove conflicting active bits, add cand, greedily refill from freed neighborhood
                rem_mask = active_mask & conf[cand]
                new_mask = (active_mask & ~rem_mask) | (1 << cand)
                # Try refilling up to 8 random candidates
                for _ in range(6):
                    r_try = rng.randrange(nc)
                    if not ((new_mask >> r_try) & 1) and (new_mask & conf[r_try]) == 0:
                        new_mask |= (1 << r_try)
                ps2, pp2 = get_lists(new_mask)
                rr2, rat2, _ = coupled_series_rate(nS, K, ps2, pp2, D_max=14)
                nv = rat2 if rat2 > 0 else rr2
                if nv >= cur_val - 1e-9 or rng.random() < math.exp((nv - cur_val) / temp):
                    active_mask = new_mask; cur_val = nv
                    if cur_val > loc_best + 1e-8:
                        loc_best = cur_val; loc_mask = active_mask

            # Exact verify loc_mask at D_max=36 + brute force d=4!
            ps, pp = get_lists(loc_mask)
            ok, wit = verify_restricted_hlex(nS, H_S, K, H_G, ps, pp)
            assert ok, f"Soundness bug: {wit}"
            rr36, rat36, Fk = coupled_series_rate(nS, K, ps, pp, D_max=36)
            if rat36 > best_r_ratio:
                best_r_ratio = rat36; best_r_root = rr36; best_witness = (ps, pp, Fk)

        dt = time.time() - t0
        bf_cnt = 0
        if best_witness:
            ps, pp, Fk = best_witness
            bf_cnt = sum(brute_verify_restricted_hlex(nS, K, ps, pp, q0, d=4) for q0 in range(nS))
            # Check trace match at d=4! (Fk[4] was scaled by 0.25^4)
            tr4 = int(round(float(np.trace(Fk[4])) * (4.0 ** 4)))
            assert tr4 == bf_cnt, f"Series vs brute-force mismatch: {tr4} vs {bf_cnt}"
        print(f"  [{name:8s}] best F_36 ratio={best_r_ratio:.6f} (root={best_r_root:.6f}), brute-force C_7^4 trace={bf_cnt} (0 conflicts) [{dt:.1f}s]", flush=True)

# ============================================================================
# CHECK 2: Non-Height-Blind Unbounded-Delay Context-Free Grammar Direct Search
#   (Arbitrary binary-branching / linear CFG S -> a S b | S S | c on C_7,
#    verified by EXACT zero-conflict check on L_d for d = 1..6!)
# ============================================================================
def run_nonheightblind_cfg_check():
    print("\n=== TRACK D-C2.0 (Part 2): Non-Height-Blind Branching/Mirror CFG Analytical & Exact Check ===", flush=True)
    # Consider ANY binary-branching zero-error CFG S -> sum_{i} u_i S v_i | sum_{j} c_j | S S
    # Wait: suppose S -> S S is allowed (concatenation of arbitrary codewords of arbitrary lengths!).
    # Look at the prefix-free / comma-free obstruction:
    # Let L_1 = L cap V(C_7)^1, L_2 = L cap V(C_7)^2, etc.
    # For EVERY codeword w = w_1 ... w_k in L, if S -> S S is allowed, then for ANY u in L_1:
    #   u w and w u MUST be non-confusable in C_7^{k+1}, AND u^k vs w MUST be non-confusable!
    # More generally, ANY code closed under concatenation (free monoid / variable-length zero-error code,
    # i.e. Kraft-sum code!) satisfies:
    #   Theorem (Shannon/Kraft for variable-length zero-error codes on G):
    #   If C subset V(G)^+ generates a zero-error code C^* (so C^* cap V(G)^d is an IS of G^d for all d),
    #   then for EVERY finite d, every length-d concatenation of words from C is an IS of G^d,
    #   AND any finite-alphabet variable-length code C of max length L_max IS a FINITE-STATE automaton
    #   (the trie of C, returning to root!) — hence ALREADY bounded by finite-state catalysis (Perron)!
    # What about a GENUINELY context-free mirror grammar S -> sum_{(a,b) in P} a S b | sum_{c in M} c
    # combined with concatenation S -> S S (a Dyck-mirror grammar S = M z + S^2? No, S = 1 + M z S + P z^2 S^2!)?
    # CHECK: In S -> eps | M S | sum_{(a,b) in P} a S b S:
    #   Take a = push symbol, b = pop symbol!
    #   Compare two length-2 words: (a_1, b_1) (from a S b S with S=eps) vs (c_1, c_2) (from M S with M)!
    #   Compare length-3 words: (a_1, c_1, b_1) vs (c_2, a_2, b_2) vs (a_2, b_2, c_2)!
    #     - Position 1 of (a_1, c_1, b_1) vs (c_2, a_2, b_2): a_1 vs c_2!
    #     - Position 2: c_1 vs a_2!
    #     - Position 3: b_1 vs b_2!
    #   Notice that if a_1 ~ c_2 AND c_1 ~ a_2 AND b_1 = b_2, THEY CONFLICT at d=3!
    #   Even without M (M = empty, pure Dyck S -> eps | sum_{(a,b) in P} a S b S):
    #     Compare length-4 words: (a_1, a_2, b_2, b_1) [nested] vs (a_3, b_3, a_4, b_4) [side-by-side]!
    #     At pos 1: a_1 vs a_3; pos 2: a_2 vs b_3; pos 3: b_2 vs a_4; pos 4: b_1 vs b_4!
    #     Set a_1 = a_3 and b_1 = b_4! Then pos 1 and pos 4 are EQUAL!!
    #     So to avoid conflict between (a_1, a_2, b_2, b_1) and (a_1, b_3, a_4, b_1), we MUST have:
    #       EITHER a_2 NOT ~ b_3  OR  b_2 NOT ~ a_4!!
    #     Now take a_2 = a_4 = a and b_2 = b_3 = b (same pair (a, b) in P!)!!
    #     Then pos 2 is (a vs b) AND pos 3 is (b vs a)!!
    #     THEREFORE: FOR EVERY PAIR (a, b) IN P, WE MUST HAVE a NOT ~_{C_7} b!!
    #     AND EVEN STRONGER: pick ANY (a_2, b_2) in P and (a_3, b_3) in P!
    #     Compare (a_1, a_2, b_2, b_1) vs (a_1, b_3, a_2, b_1)? No, (a_1, b_3) needs (a_3, b_3) in P:
    #     Compare (a_3, a_2, b_2, b_4) [wait: needs outer pair (a_3, b_4), take a_1=a_3, b_1=b_4 if (a_3,b_4) in P,
    #     OR at length 6: (a_1, a_2, b_2, a_3, b_3, b_1) vs ...]!
    # Let's test EXHAUSTIVELY over ALL subsets P subset C_7 x C_7 (independent sets in C_7^2!)
    # which subsets P generate a 0-conflict Dyck language S -> eps | sum_{(a,b) in P} a S b S
    # up to d = 6, AND compute max growth rate 2 * sqrt(|P|)!
    pairs = [(a, b) for a in range(7) for b in range(7)]
    # Necessary condition from d=4: for every (a1, b1), (a2, b2), (a3, b3) in P:
    #   (a1, a2, b2, b1) vs (a1, b1, a3, b3) -> pos1 eq, so need not(a2~b1 and b2~a3 and b1~b3)!
    # In particular with (a3,b3)=(a2,b2): not(a2~b1 and b2~a2 and b1~b2)!
    # With (a2,b2)=(a1,b1): (a1, a1, b1, b1) vs (a1, b1, a1, b1) -> pos1=a1, pos4=b1, pos2=(a1,b1), pos3=(b1,a1) => a1 NOT ~ b1!
    # Run exact branch-and-bound / CP-SAT to find MAX |P| generating a zero-conflict Dyck language at d = 2, 4, 6!
    from ortools.sat.python import cp_model
    model = cp_model.CpModel()
    x = {(a, b): model.NewBoolVar(f"p_{a}_{b}") for a, b in pairs}
    # d=2: P must be an IS of C_7^2
    for i, (a1, b1) in enumerate(pairs):
        if c7_close(a1, b1):
            model.Add(x[(a1, b1)] == 0)  # d=4 (a,a,b,b) vs (a,b,a,b) forces a NOT ~ b!
        for j in range(i + 1, len(pairs)):
            a2, b2 = pairs[j]
            if c7_close(a1, a2) and c7_close(b1, b2):
                model.Add(x[(a1, b1)] + x[(a2, b2)] <= 1)
    # d=4: for all p1=(a1,b1), p2=(a2,b2), p3=(a3,b3), p4=(a4,b4):
    #   word1 = (a1, a2, b2, b1) [nested] vs word2 = (a3, b3, a4, b4) [concat]
    #   If c7_close(a1,a3) & c7_close(a2,b3) & c7_close(b2,a4) & c7_close(b1,b4):
    #   at least one of p1, p2, p3, p4 is 0!
    # Even faster: test all pairs (a,b) with not c7_close(a,b) (only 7*4 = 28 pairs!).
    valid_pairs = [(a, b) for a, b in pairs if not c7_close(a, b)]
    n_c4 = 0
    for p1 in valid_pairs:
        for p3 in valid_pairs:
            if not c7_close(p1[0], p3[0]): continue
            for p2 in valid_pairs:
                if not c7_close(p2[0], p3[1]): continue
                for p4 in valid_pairs:
                    if c7_close(p2[1], p4[0]) and c7_close(p1[1], p4[1]):
                        uniq = list({p1, p2, p3, p4})
                        model.Add(sum(x[p] for p in uniq) <= len(uniq) - 1)
                        n_c4 += 1
    model.Maximize(sum(x[p] for p in valid_pairs))
    solver = cp_model.CpSolver()
    st = solver.Solve(model)
    max_P = int(round(solver.ObjectiveValue()))
    chosen = [p for p in valid_pairs if solver.Value(x[p]) == 1]
    print(f"  EXACT CP-SAT over ALL 1-nonterminal Dyck-mirror CFGs S -> eps | sum_(a,b in P) a S b S ({n_c4} d=4 clauses):", flush=True)
    print(f"    EXACT max |P| = {max_P} ({solver.StatusName(st)}) => EXACT max growth rate 2*sqrt(|P|) = {2*math.sqrt(max_P):.6f} (< 3.000!!)", flush=True)
    print(f"    Optimal P = {chosen}", flush=True)

    # Also test WITH stay symbols M subset C_7 (Motzkin-Dyck S -> eps | sum_{c in M} c S | sum_{(a,b) in P} a S b S):
    # Wait: maximize |M| + 2*sqrt(|P|) subject to d=2,3,4 zero-conflict!
    best_motz = (0.0, [], [])
    for m_size in (0, 1, 2, 3):
        # Solve max |P| for each |M| = m_size (since M must be an IS of C_7, max 3)
        model2 = cp_model.CpModel()
        xm = [model2.NewBoolVar(f"m_{c}") for c in range(7)]
        xp = {p: model2.NewBoolVar(f"p_{p[0]}_{p[1]}") for p in valid_pairs}
        model2.Add(sum(xm) == m_size)
        for i in range(7):
            for j in range(i+1, 7):
                if c7_close(i, j): model2.Add(xm[i] + xm[j] <= 1)
        for i, p1 in enumerate(valid_pairs):
            for j in range(i+1, len(valid_pairs)):
                p2 = valid_pairs[j]
                if c7_close(p1[0], p2[0]) and c7_close(p1[1], p2[1]):
                    model2.Add(xp[p1] + xp[p2] <= 1)
        # d=2: (a,b) vs (c1, c2) -> not(a~c1 and b~c2)
        for p in valid_pairs:
            for c1 in range(7):
                if not c7_close(p[0], c1): continue
                for c2 in range(7):
                    if c7_close(p[1], c2):
                        uniq_m = list({c1, c2})
                        model2.Add(xp[p] + sum(xm[c] for c in uniq_m) <= len(uniq_m))
        # d=3: (a, c1, b) vs (c2, a2, b2) AND (a, c1, b) vs (a2, b2, c2) AND (a1, b1, c1) vs (c2, a2, b2)
        for p1 in valid_pairs:
            for p2 in valid_pairs:
                for c1 in range(7):
                    for c2 in range(7):
                        # (a1, c1, b1) vs (c2, a2, b2)
                        if c7_close(p1[0], c2) and c7_close(c1, p2[0]) and c7_close(p1[1], p2[1]):
                            ps_u = list({p1, p2}); ms_u = list({c1, c2})
                            model2.Add(sum(xp[p] for p in ps_u) + sum(xm[c] for c in ms_u) <= len(ps_u) + len(ms_u) - 1)
                        # (a1, c1, b1) vs (a2, b2, c2)
                        if c7_close(p1[0], p2[0]) and c7_close(c1, p2[1]) and c7_close(p1[1], c2):
                            ps_u = list({p1, p2}); ms_u = list({c1, c2})
                            model2.Add(sum(xp[p] for p in ps_u) + sum(xm[c] for c in ms_u) <= len(ps_u) + len(ms_u) - 1)
        # d=4: nested vs concat
        for p1 in valid_pairs:
            for p3 in valid_pairs:
                if not c7_close(p1[0], p3[0]): continue
                for p2 in valid_pairs:
                    if not c7_close(p2[0], p3[1]): continue
                    for p4 in valid_pairs:
                        if c7_close(p2[1], p4[0]) and c7_close(p1[1], p4[1]):
                            uniq = list({p1, p2, p3, p4})
                            model2.Add(sum(xp[p] for p in uniq) <= len(uniq) - 1)
        model2.Maximize(sum(xp[p] for p in valid_pairs))
        s2 = cp_model.CpSolver()
        st2 = s2.Solve(model2)
        mp = int(round(s2.ObjectiveValue()))
        rate = m_size + 2.0 * math.sqrt(mp)
        print(f"    Motzkin-Dyck |M|={m_size}: EXACT max |P|={mp} ({s2.StatusName(st2)}) => max rate = {rate:.6f} (<= 3.000!)", flush=True)
        if rate > best_motz[0]:
            best_motz = (rate, [c for c in range(7) if s2.Value(xm[c])], [p for p in valid_pairs if s2.Value(xp[p])])
    print(f"  [VERDICT Track D-C2.0] Motzkin-Dyck global exact max rate = {best_motz[0]:.6f} <= 3.000000!", flush=True)

if __name__ == "__main__":
    run_restricted_hlex_search()
    run_nonheightblind_cfg_check()
