"""Shared candidate tensors for phase-1 w3."""
import sys, os, json, random
from fractions import Fraction
from pathlib import Path
import w3p2_lib as L

HERE = Path(__file__).resolve().parent.parent
ROOT = HERE.parent.parent.parent.parent
PH0_W4 = ROOT / "phase0" / "pod_t_tensor" / "agents" / "c7-t-w4" / "outputs"
PH0_LEAD = ROOT / "phase0" / "pod_t_tensor" / "agents" / "c7-pod-t" / "outputs"

def get_candidates():
    cands = {}
    cands["T_clique_K3_allones"] = (L.all_ones_clique(), "clique K3 support all-ones (49)")
    cands["T_P3_allones"] = (L.all_ones_p3(), "P3-star support all-ones (63)")
    for fam in ["S357","S367","S567"]:
        cands[f"T_77_{fam}_allones"] = (L.all_ones_77(fam), f"maximal sound 77-support family {fam} all-ones")
    p = PH0_W4 / "tensor_p3_rank4_Q4.json"
    if p.exists():
        d = json.loads(p.read_text())
        T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
        for (u,a,b), v in d["nonzero_entries"]:
            T[int(u)][int(a)][int(b)] = Fraction(str(v))
        cands["T_w4_rank4_P3"] = (T, "w4 P3 tensor with exact <4><=T and tensor rank 7 (14 entries)")
    p = PH0_LEAD / "minimal_hitting.json"
    if p.exists():
        d = json.loads(p.read_text())
        T = L.sparse_tensor(L.p3_mask(), [tuple(t) for t in d.get("O", [])])
        cands["T_lead_minO_allones"] = (T, "diagonal + lead 20-entry minimal hitting set O")
    p3mask = L.p3_mask()
    m357 = L.mask_77("S357"); m367 = L.mask_77("S367"); m567 = L.mask_77("S567")
    edge01 = [(u,a,b) for u in (0,1) for a in (0,1) for b in (0,1) if not (u==a==b)]
    cands["T_sparse_edge01"] = (L.sparse_tensor(p3mask, edge01), "diagonal + 6 edge-{0,1} nonconstant triples")
    cyc = [(i,i,(i+1)%7) for i in range(7)]
    cands["T_sparse_cycle7"] = (L.sparse_tensor(p3mask, cyc), "diagonal + 7 triples (i,i,i+1)")
    extra14 = [(u,a,b) for u in range(7) for a in range(7) for b in range(7)
               if p3mask[u,a,b] and not L.clique_mask()[u,a,b]]
    cands["T_sparse_p3_extra14"] = (L.sparse_tensor(p3mask, extra14), "diagonal + 14 P3 non-clique extra triples")
    rng = random.Random(20261221)
    p3_off = [(u,a,b) for u in range(7) for a in range(7) for b in range(7) if p3mask[u,a,b] and not (u==a==b)]
    for size in (8, 12, 16, 20):
        pos = sorted(rng.sample(p3_off, size))
        cands[f"T_sparse_random_P3_{size}"] = (L.sparse_tensor(p3mask, pos), f"diagonal + {size} random P3 off-diagonal triples (seed 20261221)")
    for fam, m in [("S357",m357),("S367",m367),("S567",m567)]:
        off = [(u,a,b) for u in range(7) for a in range(7) for b in range(7) if m[u,a,b] and not (u==a==b)]
        pos = sorted(rng.sample(off, 20))
        cands[f"T_sparse_random_77_{fam}_20"] = (L.sparse_tensor(m, pos), f"diagonal + 20 random off-diagonal triples in {fam} (seed 20261221)")
    cands["T_cover"] = (L.cover_clique(), "4-clique cover direct sum = <4>")
    return cands
