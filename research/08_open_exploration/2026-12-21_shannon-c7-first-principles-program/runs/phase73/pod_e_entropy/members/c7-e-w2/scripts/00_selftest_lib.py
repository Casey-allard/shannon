#!/usr/bin/env python3
r"""00_selftest_lib.py -- unit tests for p73_lib incremental engine.
Cross-checks the incremental CodeState/Overlay against fresh full recomputation
and the Phase72 w1 n21_lib evaluator on random states.
"""
from __future__ import annotations
import sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p73_lib as P  # noqa: E402
import n21_lib as L  # noqa: E402
import search_util as U  # noqa: E402

rng = np.random.default_rng(7302)
checks = []


def chk(name, ok, detail=""):
    checks.append(bool(ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}", flush=True)


def fresh(K):
    return P.CodeState(K)


# 1. baseline & peer evaluations
t = time.time()
rec_b = P.record_from_K_full(P.BASE_K)
rec_p = P.record_from_K_full(P.PEER_K)
print(f"eval two seeds {time.time()-t:.2f}s")
chk("base_rphi", abs(rec_b["R_phi"] - P.BASE_RPHI) < 1e-11, repr(rec_b["R_phi"]))
chk("base_D", rec_b["D"] == 7317 and rec_b["pivots"] == [0, 1, 2, 3, 4, 8, 12], str(rec_b["D"]))
chk("peer_rphi_matches_podS", abs(rec_p["R_phi"] - 0.967705039632162) < 1e-9,
    f"{rec_p['R_phi']!r} reported 0.967705039632162")
chk("peer_D", rec_p["D"] == 7317, str(rec_p["D"]))
chk("peer_hitting", rec_p["hit_bad"] == 0)
print("peer pivots", rec_p["pivots"], "R2", rec_p["R2"], "R_J", rec_p["R_J"])

# 2. OrderEvaluator exactness on BASE_K with peer order and random perms
D, wt = L.buildD(P.BASE_K)
oe = P.OrderEvaluator(D, wt)
v_id = oe.rphi(list(range(21)))
chk("order_id_equals_statsBASE", abs(v_id - rec_b["R_phi"]) < 1e-12, f"{v_id!r} vs {rec_b['R_phi']!r}")
v_peer = oe.rphi(P.PEER_ORDER)
chk("order_peer_perm_equals_peer_Rphi", abs(v_peer - rec_p["R_phi"]) < 1e-11,
    f"{v_peer!r} vs {rec_p['R_phi']!r}")
r2_id = oe.r2(list(range(21)))
chk("order_r2_id_equals_statsBASE", abs(r2_id - rec_b["R2"]) < 1e-12, f"{r2_id!r}")
for tno in range(3):
    perm = rng.permutation(21)
    st = L.stats_from_D(D[:, perm], wt)
    vv = oe.rphi(perm)
    chk(f"order_random_match_{tno}", abs(vv - st["R_phi"]) < 1e-12,
        f"{vv!r} vs {st['R_phi']!r}")

# 3. CodeState correctness and incremental move consistency
st = P.CodeState(P.PEER_K)
chk("state_initial_bad0", st.bad == 0 and int(st.total.min()) >= 1,
    f"min total={int(st.total.min())} bad={st.bad}")
# cross-check a few random rows against n21_lib code values
idx = rng.choice(len(L._COF), size=30, replace=False)
Vref = (np.rint(L._COF[idx] @ P.PEER_K.astype(np.float32)).astype(np.int16) % 7)
chk("state_V_sample_matches_ref", np.array_equal(st.V[idx], Vref), "30 random rows")

# 4. feasible column moves through overlay vs fresh state
ov = st.overlay()
n_ok = 0
t0 = time.time()
for j in [3, 11, 15, 0, 9, 14, 8, 10, 16]:
    est = ov.estruct(j)
    sols = []
    for _ in range(3):
        v = ov.sample_feasible(j, rng, est)
        tr = ov.trial_col(j, v)
        if tr is not None:
            sols.append((j, v))
            if len([x for x in sols if x[0] == j]) >= 1:
                break
    for jj, vv in sols:
        tr = ov.trial_col(jj, vv)
        if tr is not None:
            ov.commit(tr)
            n_ok += 1
            st2 = ov.to_state()
            f2 = fresh(ov.Kmod)
            chk(f"overlay_matches_fresh_after_col{n_ok}", st2 is not None and
                np.array_equal(st2.V, f2.V) and np.array_equal(st2.hit, f2.hit) and
                np.array_equal(st2.total, f2.total) and f2.bad == 0,
                f"j={jj}")
            st = st2
print("col moves accepted", n_ok, "time", round(time.time() - t0, 2))

# 5. rank-1 sparse updates vs fresh state
for k in range(6):
    u = rng.integers(0, 7, size=7)
    w = np.zeros(21, dtype=np.int64)
    cols = rng.choice(21, size=int(rng.integers(1, 5)), replace=False)
    w[cols] = rng.integers(1, 7, size=len(cols))
    ov = P.CodeState(P.PEER_K).overlay()
    tr = ov.trial_rank1(u, w, require_bad0=False)
    if tr is None:
        print("skip trivial rank1")
        continue
    f2 = fresh(tr["Kmod"]) if L.rref_mod7(tr["Kmod"]) is not None else None
    if f2 is None:
        chk(f"rank1_rank_loss_{k}", True, "rank lost, trial bad irrelevant")
        continue
    chk(f"rank1_total_matches_fresh_{k}", np.array_equal(tr["total"], f2.total),
        f"bad_trial={tr['newbad']} fresh_bad={f2.bad}")
    if tr["newbad"] == 0:
        ov.commit(tr)
        st2 = ov.to_state()
        chk(f"rank1_commit_matches_fresh_{k}", st2 is not None and
            np.array_equal(st2.V, f2.V) and np.array_equal(st2.total, f2.total))

# 6. E_j feasibility equivalence: overlay.estruct vs n21_lib.near_bad_sets
E0 = L.near_bad_sets(P.PEER_K)
for j in [3, 11, 8, 10, 16, 0]:
    sel = np.flatnonzero((st.total == 1) & st.hit[:, j]) if False else None
ov0 = P.CodeState(P.PEER_K).overlay()
for j in [0, 3, 8, 10, 16]:
    est = ov0.estruct(j)
    sel = np.flatnonzero((ov0.total == 1) & ov0.get_hit(j))
    chk(f"ej_rows_match_nearbad_{j}",
        np.array_equal(L._CO[sel], E0[j]["A"]) and
        np.array_equal(ov0.get_v(j)[sel], E0[j]["cj"]),
        f"m={len(sel)} ref={len(E0[j]['cj'])}")

# 7. timing of incremental screening and full eval
ov = P.CodeState(P.PEER_K).overlay()
est8 = ov.estruct(10)
t = time.time(); n = 50
for _ in range(n):
    v = ov.sample_feasible(10, rng, est8)
    ov.trial_col(10, v)
print(f"screen col move ms={(time.time()-t)/n*1000:.2f}")
t = time.time(); rec = P.record_from_R(*P.key_of_rows(st.K)[1:]) if False else None
t = time.time()
rr = L.rref_mod7(st.K); rec2 = P.record_from_R(rr[0], rr[1])
print(f"full record eval s={time.time()-t:.3f}, Rphi={rec2['R_phi']!r}")
print("ALL PASS" if all(checks) else "SOME FAILED", sum(checks), "/", len(checks))
sys.exit(0 if all(checks) else 1)
