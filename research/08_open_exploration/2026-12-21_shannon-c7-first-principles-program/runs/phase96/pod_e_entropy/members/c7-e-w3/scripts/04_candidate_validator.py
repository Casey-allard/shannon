#!/usr/bin/env python3
"""Phase 96 c7-e-w3 step 04: exact validator for F2 U candidates.

Accept a candidate spec (JSON):
  {"n": int, "A": "n12"|"n21"|12|21, "B": "n3"|..., "U": [[...],...]}
  or rank-1 form {"n":..., "A":..., "B":..., "ell":[...], "U":[-t_A * ell^T]}
  or explicit {"K": [[...]]} (F2/block structure auto-detected; B must be a
  pinned factor code).
Checks:
  * rank, RREF pivots, is_rref;
  * hitting certificate: exhaustive factor scan for rank<=7, otherwise
    certified recursively by the F2 factor theorem / block-diagonal product
    theorem with all leaf factors exhaustively scanned;
  * exact D size from target histogram x exact A coset sizes; explicit
    materialization when requested/feasible: kernel check, uniqueness,
    weight histogram, lex digest;
  * exact Decimal mixture metrics R_phi,R2,R_J,R_full,HminusL,Ea,target,Z,
    C_full using this member's own coset tries (A hitting => Z_A constant,
    q_y=p_B(y) exact); direct Decimal/float trie cross-check on materialized D;
  * LOWER/TIE/WORSE against current Phase95 record pins.
Self-test: validates all eight Phase95 records (TIE) and writes
outputs/04_validator_selftest.json.  No global Theta claim.
"""
from __future__ import annotations
import argparse, json, sys, time, hashlib
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as LB
import own_lib as O
import hit_lib as H

OUT = HERE.parent / "outputs"
DEC = 260
getcontext().prec = DEC

# freshly verified current record pins (own step 01 exact Decimal tokens)
J01 = json.loads((OUT / "01_factors_records.json").read_text())
RTOK = json.loads((OUT / "01_Rphi_tokens.json").read_text())
CURRENT = {int(r["n"]): Decimal(r["R_phi"]) for r in J01["records"]}
# old/factor records from own 01 tokens
for nm, n in (("n3", 3), ("n6", 6), ("n9", 9), ("n12", 12), ("n15", 15),
              ("n18", 18), ("n21", 21), ("n27", 27), ("n30new", 30)):
    if n not in CURRENT:
        CURRENT[n] = Decimal(RTOK[nm])
FACTOR_RPHI = {nm: Decimal(tok) for nm, tok in RTOK.items()}
for n in (24, 33, 36, 39, 42, 45, 48, 51):
    FACTOR_RPHI[f"n{n}"] = CURRENT[n]

# pinned canonical row spaces for factor names
PIN_NAMES = {3: "n3", 6: "n6", 9: "n9", 12: "n12", 15: "n15", 18: "n18",
             21: "n21", 24: "n24", 27: "n27", 30: "n30new"}
PIN_CANON = {}
for n, nm in PIN_NAMES.items():
    R, piv = O.rref_gf7(LB.K[n])
    PIN_CANON[tuple(map(tuple, R.tolist()))] = nm


def canon(K):
    R, piv = O.rref_gf7(K)
    return tuple(map(tuple, R.tolist())), piv


def scan_hitting(K, cache={}):
    K = np.asarray(K, dtype=np.int64) % 7
    key = (K.shape, K.tobytes())
    if key in cache:
        return cache[key]
    r = O.rank_gf7(K)
    if r > 7:
        out = dict(certified=False, reason=f"rank {r}>7 direct scan not attempted")
    else:
        h = H.scan_hitting(K, chunk=200000, collect=False)
        out = dict(certified=bool(h["bad"] == 0), method="direct_brute_scan",
                   bad=int(h["bad"]), nonzero=int(h["nonzero"]),
                   secs=round(h["secs"], 2))
    cache[key] = out
    return out


def detect_blockdiag(K):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    for c in range(1, n):
        left_rows = [i for i in range(r) if not np.any(K[i, c:] != 0)]
        right_rows = [i for i in range(r) if not np.any(K[i, :c] != 0)]
        if not left_rows or not right_rows:
            continue
        if set(left_rows) & set(right_rows):
            continue
        if len(left_rows) + len(right_rows) != r:
            continue
        K1 = K[left_rows, :c]
        K2 = K[right_rows, c:]
        if O.rank_gf7(K1) == len(left_rows) and O.rank_gf7(K2) == len(right_rows):
            return dict(cut=int(c), K1=K1, K2=K2)
    return None


def detect_f2_all(K):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    out = []
    for ylen in range(1, n):
        m = n - ylen
        bot = [i for i in range(r) if not np.any(K[i, ylen:] != 0)]
        if not bot or len(bot) == r:
            continue
        top = [i for i in range(r) if i not in set(bot)]
        K_B = K[bot, :ylen]
        U = K[top, :ylen]
        K_A = K[top, ylen:]
        if O.rank_gf7(K_A) != len(top):
            continue
        if O.rank_gf7(K_B) != len(bot):
            continue
        if O.rank_gf7(K) != len(top) + len(bot):
            continue
        out.append(dict(ylen=int(ylen), m=int(m), K_A=K_A, K_B=K_B, U=U,
                        top_rows=top, bottom_rows=bot))
    # prefer the largest ylen (typically the genuine source B block)
    out.sort(key=lambda x: -x["ylen"])
    return out


def detect_f2(K):
    alls = detect_f2_all(K)
    return alls[0] if alls else None


def detect_blockdiag_all(K):
    K = np.asarray(K, dtype=np.int64) % 7
    r, n = K.shape
    out = []
    for c in range(1, n):
        left_rows = [i for i in range(r) if not np.any(K[i, c:] != 0)]
        right_rows = [i for i in range(r) if not np.any(K[i, :c] != 0)]
        if not left_rows or not right_rows:
            continue
        if set(left_rows) & set(right_rows):
            continue
        if len(left_rows) + len(right_rows) != r:
            continue
        K1 = K[left_rows, :c]
        K2 = K[right_rows, c:]
        if O.rank_gf7(K1) == len(left_rows) and O.rank_gf7(K2) == len(right_rows):
            out.append(dict(cut=int(c), K1=K1, K2=K2))
    out.sort(key=lambda x: -max(x["cut"], x["K1"].shape[1]))
    return out


def detect_blockdiag(K):
    alls = detect_blockdiag_all(K)
    return alls[0] if alls else None


def certify_hitting(K, depth=0, cache={}):
    K = np.asarray(K, dtype=np.int64) % 7
    key = (K.shape, K.tobytes())
    if key in cache:
        return cache[key]
    r = O.rank_gf7(K)
    if r <= 7:
        out = scan_hitting(K)
        out["method"] = "direct_brute_scan(rank<=7)"
        cache[key] = out
        return out
    if depth < 7:
        # try every valid F2 split (largest ylen first)
        for f2 in detect_f2_all(K):
            cA = certify_hitting(f2["K_A"], depth + 1)
            if not cA["certified"]:
                continue
            cB = certify_hitting(f2["K_B"], depth + 1)
            if not cB["certified"]:
                continue
            out = dict(certified=True, method="F2_factor_theorem(any_U)",
                       ylen=f2["ylen"], m=f2["m"], K_A=cA, K_B=cB)
            cache[key] = out
            return out
        for bd in detect_blockdiag_all(K):
            c1 = certify_hitting(bd["K1"], depth + 1)
            if not c1["certified"]:
                continue
            c2 = certify_hitting(bd["K2"], depth + 1)
            if not c2["certified"]:
                continue
            out = dict(certified=True, method="blockdiag_product_theorem",
                       split=int(bd["cut"]), K1=c1, K2=c2)
            cache[key] = out
            return out
    out = dict(certified=False, method="uncertified",
               reason=f"rank {r}>7; no certified F2/blockdiag split found")
    cache[key] = out
    return out


def sizes_for_A(A):
    K = LB.K[A]
    r, n = K.shape
    shape = (7,) * r
    axes = [r - 1 - i for i in range(r)]
    sz = np.zeros(shape, dtype=np.int64)
    sz[(0,) * r] = 1
    for j in range(n):
        k = K[:, j]
        def shift(arr, kk):
            out = arr
            for i, ki in enumerate(kk):
                ki = int(ki) % 7
                if ki:
                    out = np.roll(out, -ki, axis=axes[i])
            return out
        sz = sz + shift(sz, k) + shift(sz, -k)
    return sz.ravel()


def combine_additive_bstats(a, b, names):
    """Exact additive direct-sum stats from two block stats dicts."""
    out = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"):
        out[k] = str(Decimal(a[k]) + Decimal(b[k]))
    out["Z"] = str(Decimal(a["Z"]) * Decimal(b["Z"]))
    out["C_full"] = str(Decimal(a["C_full"]) * Decimal(b["C_full"]))
    out["EC"] = list(a["EC"]) + list(b["EC"])
    out["EH"] = list(a["EH"]) + list(b["EH"])
    out["n"] = int(a["n"]) + int(b["n"])
    out["D"] = int(a["D"]) * int(b["D"])
    out["source"] = "additive(" + ",".join(names) + ")"
    return out


_ASTATS = {}


def get_astats(A):
    A = int(A)
    if A not in _ASTATS:
        _ASTATS[A] = AStats(A)
    return _ASTATS[A]


def ensure_factor_stats(Bname, depth=0):
    """Return and persist exact Decimal stats (incl. EC/EH level lists) for
    pinned factor Bname, computing from own tries / additive / F2 mixture."""
    bstats_file = OUT / "_exact_factor_stats.json"
    all_b = json.loads(bstats_file.read_text()) if bstats_file.exists() else {}
    if Bname in all_b:
        return all_b[Bname]
    if depth > 4:
        raise ValueError("factor stats recursion too deep")
    getcontext().prec = DEC
    n = 30 if Bname == "n30new" else int(Bname[1:])
    if Bname == "n24":
        a = ensure_factor_stats("n21", depth + 1)
        b = ensure_factor_stats("n3", depth + 1)
        rec = combine_additive_bstats(a, b, ["n21", "n3"])
    elif Bname == "n27":
        a = ensure_factor_stats("n18", depth + 1)
        b = ensure_factor_stats("n9", depth + 1)
        rec = combine_additive_bstats(a, b, ["n18", "n9"])
    elif Bname == "n30new":
        st9 = ensure_factor_stats("n9", depth + 1)
        D9, wt9, _ = LB.build_D("n9", cache=True)
        ast = get_astats(21)
        pb = LB.mix_probabilities(D9, wt9, prec=DEC)
        # targets t = y5*t*
        U = LB.U30
        targets = (-(D9.astype(np.int64) @ U.T)) % 7
        codes = LB.key7(targets)
        uniq, inv = np.unique(codes, return_inverse=True)
        M = [Decimal(0)] * len(uniq)
        S2 = [Decimal(0)] * len(uniq)
        for i in range(len(D9)):
            k = int(inv[i]); M[k] += pb["p"][i]; S2[k] += pb["p"][i] * pb["p"][i]
        cos = [ast.coset_stats(int(c)) for c in uniq.tolist()]
        Rphi = Decimal(st9["R_phi"]); R2 = Decimal(st9["R2"])
        Ea = Decimal(st9["Ea"]); tgt = Decimal(st9["target"])
        EC = [Decimal(x) for x in st9["EC"]]
        EH = [Decimal(x) for x in st9["EH"]]
        mixEC = [Decimal(0)] * 21
        mixEH = [Decimal(0)] * 21
        Cfull = Decimal(0)
        for k, st in enumerate(cos):
            Rphi += M[k] * st["R_phi"]; R2 += M[k] * st["R2"]
            Ea += M[k] * st["Ea"]; tgt += M[k] * st["target"]
            for lev in range(21):
                mixEC[lev] += M[k] * st["EC"][lev]
                mixEH[lev] += M[k] * st["EH_levels"][lev]
            Cfull += S2[k] * st["C_full"]
        EC = EC + mixEC
        EH = EH + mixEH
        RJ = -sum(x.ln() for x in EC) - tgt
        Rfull = -Cfull.ln() - tgt
        HminusL = sum(EH) - tgt
        Z = Decimal(st9["Z"]) * cos[0]["Z"]
        rec = {k: str(v) for k, v in dict(
            R_phi=Rphi, R2=R2, R_J=RJ, R_full=Rfull, HminusL=HminusL,
            Ea=Ea, target=tgt, Z=Z, C_full=Cfull).items()}
        rec["EC"] = [str(x) for x in EC]
        rec["EH"] = [str(x) for x in EH]
        rec["n"] = 30
        rec["D"] = int(len(D9)) * 0 + int(LB.build_D("n30new", cache=True)[0].shape[0])
        rec["source"] = "own F2 mixture n9 + K21 cosets (A hitting)"
    else:
        D, wt, _ = LB.build_D(Bname, cache=True)
        if len(D) > 15000:
            raise ValueError(f"cannot direct-trie {Bname} size {len(D)}")
        st = O.trie_decimal(D, prec=DEC)
        rec = {k: str(st[k]) for k in ("R_phi", "R2", "R_J", "R_full",
                                       "HminusL", "Ea", "target", "Z", "C_full")}
        rec["EC"] = [str(x) for x in st["EC"]]
        rec["EH"] = [str(x) for x in st["EH_levels"]]
        rec["n"] = int(D.shape[1]); rec["D"] = int(st["D_size"])
        rec["source"] = "own direct Decimal trie"
    all_b = json.loads(bstats_file.read_text()) if bstats_file.exists() else {}
    all_b[Bname] = rec
    bstats_file.write_text(json.dumps(all_b, indent=1))
    return rec


class AStats:
    """Exact Decimal coset stats for A=n12/n21 cached by target code."""
    def __init__(self, A):
        self.A = int(A)
        self.K = LB.K[self.A]
        self.eng = LB.CosetEngine(self.K)
        self.sizes = sizes_for_A(self.A)
        self.cache = {}
        self.r = LB.RN[self.A]

    def coset_stats(self, target_vec_or_code):
        if isinstance(target_vec_or_code, (int, np.integer)):
            code = int(target_vec_or_code)
            t = np.empty(self.r, dtype=np.int64)
            z = code
            for i in range(self.r):
                t[i] = z % 7
                z //= 7
        else:
            t = np.asarray(target_vec_or_code, dtype=np.int64) % 7
            code = int(LB.key7(t[None, :])[0])
        if code in self.cache:
            return self.cache[code]
        rows, wt = self.eng.coset(t)
        st = O.trie_decimal(rows, prec=DEC)
        self.cache[code] = st
        return st


def exact_mixture(A, B, U, D_B, wt_B, sizes_A, astats):
    """Exact Decimal metrics for K_new=[[U,K_A],[K_B,0]], A hitting."""
    t0 = time.time()
    getcontext().prec = DEC
    u = O.dec_u(DEC)
    # exact p_B
    pb = LB.mix_probabilities(D_B, wt_B, prec=DEC)
    # R_B exact from own 01 tokens (or recompute for small factors)
    Bname = B if isinstance(B, (str, np.str_)) else str(B)
    R_B = FACTOR_RPHI.get(Bname)
    if R_B is None:
        raise ValueError(f"no exact factor token for B={Bname}")
    # B exact full stats cache (computed from tokens only for R_phi; derive
    # other B metrics from own trie if small, else recompute cached)
    # target per y
    U = np.asarray(U, dtype=np.int64) % 7
    targets = (-(D_B.astype(np.int64) @ U.T)) % 7
    codes = LB.key7(targets)
    uniq, inv = np.unique(codes, return_inverse=True)
    masses = [Decimal(0)] * len(uniq)
    sum_sq = [Decimal(0)] * len(uniq)
    for i in range(len(D_B)):
        k = int(inv[i])
        masses[k] += pb["p"][i]
        sum_sq[k] += pb["p"][i] * pb["p"][i]
    cos = {}
    for k, code in enumerate(uniq.tolist()):
        st = astats.coset_stats(int(code))
        assert st["D_size"] == int(sizes_A[int(code)])
        cos[k] = st
    # exact full B stats: recompute if factor D small else derive from cached own 01?
    # For exact R2/RJ/Rfull/HminusL we need B's EC/EH; own token file only Rphi.
    # Recompute via trie_decimal when |D_B|<=15000, else use precomputed file.
    bkey = str(Bname)
    fb = ensure_factor_stats(bkey)
    bs = {k: Decimal(v) for k, v in fb.items()
          if k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")}
    EC_B = [Decimal(x) for x in fb["EC"]]
    EH_B = [Decimal(x) for x in fb["EH"]]
    m = int(astats.A)
    # B-first: y levels (nB) then x levels (m = full length nA)
    Rphi = bs["R_phi"]
    R2 = bs["R2"]
    Ea = bs["Ea"]
    tgt = bs["target"]
    ECmix = [Decimal(0)] * m
    EHmix = [Decimal(0)] * m
    Cfull = Decimal(0)
    for k in range(len(uniq)):
        M = masses[k]
        st = cos[k]
        Rphi += M * st["R_phi"]
        R2 += M * st["R2"]
        Ea += M * st["Ea"]
        tgt += M * st["target"]
        for lev in range(m):
            ECmix[lev] += M * st["EC"][lev]
            EHmix[lev] += M * st["EH_levels"][lev]
        Cfull += sum_sq[k] * st["C_full"]
    # R_J = -sum_y-levels ln EC_B - sum_x-levels ln ECmix - target
    ln = Decimal.ln
    RJ = -sum(ln(x) for x in EC_B) - sum(ln(x) for x in ECmix) - tgt
    Rfull = -ln(Cfull) - tgt
    HminusL = (sum(EH_B) + sum(EHmix)) - tgt
    # Z constant across A cosets? (hitting yes; exact up to Decimal rounding)
    ZAlist = [cos[k]["Z"] for k in range(len(uniq))]
    ZA_spread = max(ZAlist) - min(ZAlist)
    ZA_const = bool(ZA_spread < Decimal("1e-230"))
    Znew = bs["Z"] * cos[0]["Z"]
    return dict(
        R_phi=Rphi, R2=R2, R_J=RJ, R_full=Rfull, HminusL=HminusL,
        Ea=Ea, target=tgt, Z=Znew, C_full=Cfull,
        targets_codes=[int(x) for x in uniq.tolist()],
        target_masses=[str(x) for x in masses],
        n_distinct_targets=int(len(uniq)),
        Z_A_constant=ZA_const,
        Z_A_spread=str(ZA_spread),
        sec=round(time.time() - t0, 2),
    )


def materialize_D(A, B, U, D_B, wt_B, astats, cap=1500000):
    A = int(A)
    U = np.asarray(U, dtype=np.int64) % 7
    targets = (-(D_B.astype(np.int64) @ U.T)) % 7
    codes = LB.key7(targets)
    rA = LB.RN[A]
    nA = int(A)
    Dsize = int(astats.sizes[codes].sum())
    if Dsize > cap:
        return None, dict(materialized=False, D_size_estimate=Dsize, cap=cap)
    uniq, inv = np.unique(codes, return_inverse=True)
    # group row indices per target
    order = np.argsort(inv, kind="stable")
    inv_s = inv[order]
    bounds = np.searchsorted(inv_s, np.arange(len(uniq) + 1))
    parts = []
    wts = []
    hist_form = np.zeros(D_B.shape[1] + nA + 1, dtype=np.int64)
    for k, code in enumerate(uniq.tolist()):
        ys = order[bounds[k]:bounds[k + 1]]
        # decode rank-length target code (LSB first)
        t = np.empty(rA, dtype=np.int64)
        z = int(code)
        for i in range(rA):
            t[i] = z % 7
            z //= 7
        X, wtX = astats.eng.coset(t)
        hy = np.bincount(wt_B[ys].astype(np.int64), minlength=D_B.shape[1] + 1)
        hx = np.bincount(wtX.astype(np.int64), minlength=nA + 1)
        hist_form += np.convolve(hy, hx)
        # explicit rows: y repeated per X row
        mX = len(X)
        if mX == 0:
            continue
        blk = np.empty((len(ys) * mX, D_B.shape[1] + nA), dtype=np.int8)
        blk[:, :D_B.shape[1]] = np.repeat(D_B[ys], mX, axis=0)
        blk[:, D_B.shape[1]:] = np.tile(X, (len(ys), 1))
        parts.append(blk)
        wts.append((np.repeat(wt_B[ys].astype(np.int32), mX) +
                    np.tile(wtX.astype(np.int32), len(ys))).astype(np.int16))
    D = np.concatenate(parts) if parts else np.zeros((0, D_B.shape[1] + nA), dtype=np.int8)
    wt = np.concatenate(wts) if wts else np.zeros(0, dtype=np.int16)
    return D, wt, hist_form


def validate_spec(spec, materialize=True, direct_checks=True, verbose=True):
    t0 = time.time()
    checks = []
    def ck(name, ok, detail=""):
        checks.append(dict(check=name, ok=bool(ok), detail=str(detail)))
        if not ok:
            print("FAIL", name, detail, flush=True)
    res = dict(spec={k: v for k, v in spec.items() if k != "K"}, checks=checks)
    # resolve A,B,U
    if "A" in spec and "B" in spec:
        A = int(str(spec["A"]).replace("n", ""))
        Bname = str(spec["B"])
        if not Bname.startswith("n"):
            Bname = "n" + Bname
        K_A = LB.K[A]
        rA = LB.RN[A]
        if "U" in spec and spec["U"] is not None:
            U = np.array(spec["U"], dtype=np.int64) % 7
        elif "ell" in spec:
            ell = np.array(spec["ell"], dtype=np.int64) % 7
            U = np.outer((-LB.TSTAR[A]) % 7, ell) % 7
        else:
            raise ValueError("spec needs U or ell")
        K_B = LB.K30 if Bname == "n30new" else LB.K[int(Bname[1:])]
        nB = K_B.shape[1]
        ck("U_shape", U.shape == (rA, nB), f"{U.shape}")
        Knew = np.vstack([np.hstack([U, K_A]),
                          np.hstack([K_B, np.zeros((K_B.shape[0], K_A.shape[1]), dtype=np.int64)])]) % 7
    elif "K" in spec:
        Knew = np.array(spec["K"], dtype=np.int64) % 7
        A = None; Bname = None
    else:
        raise ValueError("spec must have A,B,U/ell or K")
    n = int(spec.get("n", Knew.shape[1]))
    rk = O.rank_gf7(Knew)
    Rr, piv = O.rref_gf7(Knew)
    is_rref = bool(Knew.shape == Rr.shape and np.array_equal(Knew % 7, Rr))
    if "A" in spec:
        exp_rank = rA + K_B.shape[0]
        ck("rank", rk == exp_rank, f"{rk} vs {exp_rank}")
    res.update(n=n, shape=list(Knew.shape), rank=int(rk), pivots=[int(x) for x in piv],
               is_rref=is_rref, K=Knew.tolist())
    # hitting certificate: if the F2 factorization (A,B) is given, certify the
    # two factors directly (the factor theorem applies to every U); otherwise
    # recursively discover a decomposition of explicit K.
    if "A" in spec and "U" in spec or ("A" in spec and "ell" in spec):
        cA = certify_hitting(K_A)
        cB = certify_hitting(K_B)
        cert = dict(certified=bool(cA["certified"] and cB["certified"]),
                    method="F2_factor_theorem_from_spec(any_U)", K_A=cA, K_B=cB)
    else:
        cert = certify_hitting(Knew)
    ck("hitting_certified", cert["certified"], cert.get("method"))
    res["hitting_certificate"] = cert
    # D_B + A stats
    if A is None:
        # try to identify F2 structure and B factor
        f2 = detect_f2(Knew)
        if f2 is None:
            raise ValueError("explicit K without F2 structure unsupported")
        A = 12 if f2["K_A"].shape == LB.K12.shape and O.rank_gf7(f2["K_A"]) == 4 else 21
        Bname = PIN_CANON.get(canon(f2["K_B"])[0])
        if Bname is None:
            raise ValueError("B block is not a pinned factor")
        U = f2["U"]
        rA = LB.RN[A]
        K_A = LB.K[A]
        nB = f2["ylen"]
    D_B, wt_B, _ = LB.build_D(Bname, cache=True)
    astats = AStats(A)
    U = np.asarray(U, dtype=np.int64) % 7
    # D size from target histogram
    targets = (-(D_B.astype(np.int64) @ U.T)) % 7
    codes = LB.key7(targets)
    Dsize = int(astats.sizes[codes].sum())
    res["D_from_hist"] = Dsize
    res["target_hist_unique"] = int(len(np.unique(codes)))
    # exact Decimal mixture
    mix = exact_mixture(A, Bname, U, D_B, wt_B, astats.sizes, astats)
    res["mixture_exact"] = {k: (str(v) if isinstance(v, Decimal) else v) for k, v in mix.items()}
    ck("Z_A_constant_on_targets", mix["Z_A_constant"],
       f"spread={mix['Z_A_spread']}")
    # materialize explicit D and check
    mat_info = dict(materialized=False, D_size_estimate=Dsize)
    if materialize:
        mres = materialize_D(A, Bname, U, D_B, wt_B, astats)
        if len(mres) == 2:
            mat_info = mres[1]
            Dmat = None
        else:
            Dmat, wtmat, hist_form = mres
        if Dmat is not None:
            Dm = Dmat
            errk = (Dm.astype(np.int64) @ Knew.T) % 7
            ck("explicit_D_kernel", not np.any(errk))
            ck("explicit_D_size_matches_hist", len(Dm) == Dsize, f"{len(Dm)} vs {Dsize}")
            # uniqueness
            vv = Dm.view(np.dtype((np.void, Dm.dtype.itemsize * Dm.shape[1]))).ravel()
            ck("explicit_D_unique", len(np.unique(vv)) == len(Dm))
            hist_true = np.bincount(wtmat.astype(np.int64), minlength=len(hist_form))
            ck("explicit_D_weight_hist_formula", np.array_equal(hist_true, hist_form))
            dig = LB.lex_digest(Dm)
            mat_info = dict(materialized=True, D_size=int(len(Dm)),
                            weight_hist_matches=True, digest=dig)
            if direct_checks:
                # direct Decimal trie if small enough; direct float otherwise
                if len(Dm) <= 30000:
                    direct = O.trie_decimal(Dm, prec=DEC)
                    diffs = {}
                    for key in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full"):
                        diffs[key] = str(direct[key] - mix[key])
                        ck(f"direct_Decimal_{key}_matches_mixture",
                           abs(direct[key] - mix[key]) < Decimal("1e-200"),
                           f"diff={direct[key]-mix[key]:.3e}")
                    mat_info["direct_decimal"] = {k: str(direct[k]) for k in
                                                   ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")}
                    mat_info["direct_decimal_diffs"] = diffs
                elif len(Dm) <= 1500000:
                    direct = O.trie_float(Dm)
                    diff = float(direct["R_phi"]) - float(mix["R_phi"])
                    ck("direct_float_Rphi_matches_mixture", abs(diff) < 1e-8, f"diff={diff:.3e}")
                    mat_info["direct_float"] = dict(R_phi=float(direct["R_phi"]),
                                                    R2=float(direct["R2"]),
                                                    diff_Rphi=diff)
                else:
                    mat_info["direct_checks"] = "skipped_size>1500000"
        else:
            mat_info = Dmat
    res["materialized"] = mat_info
    # classification
    rphi = mix["R_phi"]
    if n in CURRENT:
        cur = CURRENT[n]
        delta = rphi - cur
        if abs(delta) < Decimal("1e-200"):
            delta = Decimal(0)
        cls = "LOWER" if delta < 0 else ("TIE" if delta == 0 else "WORSE")
        res["classification"] = dict(current_R_phi=str(cur), delta=str(delta),
                                     result=cls)
        ck("classification_computed", True)
    else:
        res["classification"] = dict(result="UNKNOWN_LENGTH")
    res["checks_total"] = len(checks)
    res["checks_passed"] = sum(1 for c in checks if c["ok"])
    res["checks_failed"] = sum(1 for c in checks if not c["ok"])
    res["verdict"] = "PASS" if res["checks_failed"] == 0 else "FAIL"
    res["wall_seconds"] = round(time.time() - t0, 2)
    if verbose:
        print(f"n={n} rank={rk} D={Dsize} Rphi={str(rphi)[:45]} "
              f"class={res['classification']['result']} checks={res['checks_passed']}/{res['checks_total']} "
              f"time={res['wall_seconds']}s", flush=True)
    return res


def clean(o):
    if isinstance(o, Decimal):
        return str(o)
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--no-materialize", action="store_true")
    args = ap.parse_args()
    if args.candidate:
        spec = json.loads(Path(args.candidate).read_text())
        res = validate_spec(spec, materialize=not args.no_materialize)
        outpath = args.out or str(OUT / "04_candidate_validation.json")
        Path(outpath).write_text(json.dumps(clean(res), indent=1))
        print("VERDICT", res["verdict"], "checks", res["checks_passed"], "/", res["checks_total"])
        return
    if args.selftest:
        t0 = time.time()
        results = []
        # 1) all eight current records -> must TIE
        for rec in J01["records"]:
            spec = dict(n=rec["n"], A=rec["A"], B=rec["B"], U=rec["U"])
            print("SELFTEST record", rec["n"], flush=True)
            r = validate_spec(spec, materialize=True, direct_checks=True)
            results.append(dict(kind="record", n=rec["n"], result=r))
            assert r["verdict"] == "PASS"
            assert r["classification"]["result"] == "TIE", (rec["n"], r["classification"])
        # 2) old additive n24 via U=0 -> WORSE vs current new n24, D=23163
        spec = dict(n=24, A="n21", B="n3", U=np.zeros((7, 3), dtype=np.int64).tolist())
        r0 = validate_spec(spec, materialize=True, direct_checks=False)
        results.append(dict(kind="U0_n24_direct_sum", result=r0))
        assert r0["classification"]["result"] == "WORSE"
        # 3) rank-1 ell spec equals U spec for n24 (ell=e0)
        spec = dict(n=24, A="n21", B="n3", ell=[1, 0, 0])
        r1 = validate_spec(spec, materialize=True, direct_checks=False)
        results.append(dict(kind="ell_n24", result=r1))
        assert r1["classification"]["result"] == "TIE"
        out = dict(phase=96, member="c7-e-w3", step="04_validator_selftest",
                   records=results,
                   wall_seconds=round(time.time() - t0, 2))
        (OUT / "04_validator_selftest.json").write_text(json.dumps(clean(out), indent=1))
        print("SELFTEST complete wall", out["wall_seconds"], flush=True)
        return
    ap.print_help()


if __name__ == "__main__":
    main()
