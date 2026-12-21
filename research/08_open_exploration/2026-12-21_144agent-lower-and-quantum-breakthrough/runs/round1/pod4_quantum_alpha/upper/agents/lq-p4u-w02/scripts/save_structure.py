#!/usr/bin/env python3
"""Save the exact Aut(C7^2) character data and M2 block sizes (no solver)."""
import itertools, json
from pathlib import Path
import numpy as np

OWN = Path(__file__).resolve().parent.parent

def d14_char(name, g):
    k, j = g
    if name == "A1": return 1.0
    if name == "A2": return (-1.0) ** j
    m = int(name[1])
    return 2.0 * np.cos(2 * np.pi * m * k / 7) if j == 0 else 0.0

def d14_mat(name, g):
    k, j = g
    if name == "A1": return np.array([[1.0]])
    if name == "A2": return np.array([[(-1.0) ** j]])
    m = int(name[1]); th = 2 * np.pi * m * k / 7
    R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    if j == 0: return R
    return R @ np.array([[1.0, 0.0], [0.0, -1.0]])

def mul(a, b):
    k, j = a; l, m = b
    return ((k + ((-1) ** j) * l) % 7, (j + m) % 2)

D14 = [(k, j) for k in range(7) for j in range(2)]
AUT = [(g1, g2, sw) for g1 in D14 for g2 in D14 for sw in (0, 1)]

def ch_1d(rho, sign):
    def f(el):
        g1, g2, sw = el
        return float(d14_char(rho, g1) * d14_char(rho, g2) * (sign if sw else 1))
    return f

def ch_diag(rho, sign):
    def f(el):
        g1, g2, sw = el
        if sw == 0: return float(d14_char(rho, g1) * d14_char(rho, g2))
        return float(sign * np.trace(d14_mat(rho, g1) @ d14_mat(rho, g2)))
    return f

def ch_cross(a, b):
    def f(el):
        g1, g2, sw = el
        if sw: return 0.0
        return float(d14_char(a, g1) * d14_char(b, g2) + d14_char(b, g1) * d14_char(a, g2))
    return f

IR = []
for r in ("A1", "A2"):
    for s in (1, -1):
        IR.append((f"{r}_{'p' if s>0 else 'm'}", 1, ch_1d(r, s)))
for m in (1, 2, 3):
    for s in (1, -1):
        IR.append((f"E{m}_{'p' if s>0 else 'm'}", 4, ch_diag(f"E{m}", s)))
base = ["A1", "A2", "E1", "E2", "E3"]
for a, b in itertools.combinations(base, 2):
    dim = 2 * (1 if a[0] == "A" else 2) * (1 if b[0] == "A" else 2)
    IR.append((f"{a}x{b}", dim, ch_cross(a, b)))
assert len(IR) == 20 and sum(d * d for _, d, _ in IR) == 392

VERTS = [(x, y) for x in range(7) for y in range(7)]
def act(el, v):
    (k1, j1), (k2, j2), sw = el
    def d(g, x):
        k, j = g
        return (k + x) % 7 if j == 0 else (k - x) % 7
    x, y = v
    return (d((k1, j1), x), d((k2, j2), y)) if sw == 0 else (d((k1, j1), y), d((k2, j2), x))

fixv = np.array([sum(1 for v in VERTS if act(g, v) == v) for g in AUT], dtype=float)
CH = np.array([[f(g) for g in AUT] for _, _, f in IR])
# orthogonality
G = CH @ CH.T / 392.0
assert np.max(np.abs(G - np.eye(20))) < 1e-9
m_V = CH @ fixv / 392.0
m_PP = CH @ (fixv ** 2) / 392.0

out = {
    "group": "Aut(C7^2) = (D14 x D14) : S2, order 392",
    "num_irreps": 20,
    "sum_dim_squared": 392,
    "irreps": [],
    "M2_degree4_block_sizes_m10_m11": {},
}
for i, (name, dim, _) in enumerate(IR):
    out["irreps"].append({
        "name": name, "dim": int(dim),
        "mult_P_V": float(round(m_V[i])), "mult_P_V_x_P_V": float(round(m_PP[i])),
    })

for m in (10, 11):
    blocks = []
    for lam in ("triv", "std", "(m-2,2)", "(m-2,1,1)"):
        for i, (name, dim, _) in enumerate(IR):
            s = 0
            if lam == "triv":
                s = (1 if name == "A1_p" else 0) + int(round(m_V[i])) + 2 * int(round(m_PP[i]))
            elif lam == "std":
                s = int(round(m_V[i])) + 3 * int(round(m_PP[i]))
            else:
                s = int(round(m_PP[i]))
            if s > 0:
                blocks.append({"sector": lam, "irrep": name, "irrep_dim": int(dim), "block_size": int(s)})
    # dimension check: sum over blocks irrep_dim(lam)*irrep_dim(mu)*block_size = 1+m*49+m^2*2401
    dim_lam = {"triv": 1, "std": m - 1, "(m-2,2)": m * (m - 3) // 2, "(m-2,1,1)": (m - 1) * (m - 2) // 2}
    total_dim = sum(dim_lam[b["sector"]] * b["irrep_dim"] * b["block_size"] for b in blocks)
    assert total_dim == 1 + m * 49 + m * m * 2401, (m, total_dim)
    out["M2_degree4_block_sizes_m10_m11"][str(m)] = {
        "num_blocks": len(blocks),
        "max_block": max(b["block_size"] for b in blocks),
        "sum_block_squares": int(sum(b["block_size"] ** 2 for b in blocks)),
        "total_reconstructed_dim": int(total_dim),
        "blocks": blocks,
    }

with open(OWN / "outputs" / "orbit_counts.json", encoding="utf-8") as _fh:
    out["orbit_counts"] = json.load(_fh)
out["full_degree4_relation_rank"] = {
    "source": "w01 lq-p4u-w01/explore_k4.py run at m=4 (all 15 message patterns active; identical relation structure to m=10,11)",
    "k4_slots_cyclic": 33784,
    "rank_message_sum_identities": 2340,
    "quotient_dim": 31444,
    "note": "rank mod 1e9+7; observed in /tmp/w01_k4_m4.log; rank <= 7502 distinct rows",
}
with open(OWN / "outputs" / "block_structure.json", "w", encoding="utf-8") as fh:
    json.dump(out, fh, indent=2)
print("wrote", OWN / "outputs" / "block_structure.json")
print("m=11 M2 blocks:", out["M2_degree4_block_sizes_m10_m11"]["11"]["num_blocks"],
      "max", out["M2_degree4_block_sizes_m10_m11"]["11"]["max_block"],
      "sum sq", out["M2_degree4_block_sizes_m10_m11"]["11"]["sum_block_squares"])
