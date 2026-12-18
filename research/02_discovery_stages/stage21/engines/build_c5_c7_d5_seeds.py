#!/usr/bin/env python3
"""Build verified C_5 x C_7^5 seeds from baseR5 (Q_0 = 134,753 on step 0!)
and balanced 367-crystal-split seeds for RTX 4090 Strike 1B."""
import json, os, random, re

def parse_trie7(line_str):
    s = line_str.split(":=", 1)[1].strip()
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", s)
    pos = [0]
    pts = []
    def rec(prefix):
        tok = tokens[pos[0]]
        if tok == "(":
            pos[0] += 1; rec(prefix); assert tokens[pos[0]] == ")"; pos[0] += 1
        elif tok == ".empty":
            pos[0] += 1
        elif tok == ".leaf":
            pos[0] += 1; pts.append(tuple(prefix))
        elif tok == ".node":
            pos[0] += 1
            for d in range(7): rec(prefix + [d])
        else:
            raise ValueError(tok)
    rec([])
    return pts

def close_c7(p, q):
    return all(((p[i] - q[i]) % 7) in (0, 1, 6) for i in range(5))

def verify_c5_c7_5(verts):
    # Check pairwise non-adjacent in C5 (std_014) x C_7^5
    by_a = [[] for _ in range(5)]
    for a, p in verts:
        by_a[a].append(p)
    # Check within each slice and across adjacent slices
    for a in range(5):
        pts = by_a[a]
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                if close_c7(pts[i], pts[j]):
                    return False
        pts2 = by_a[(a + 1) % 5]
        for p in pts:
            for q in pts2:
                if close_c7(p, q):
                    return False
    return True

def main():
    sets = {}
    with open("/home/callard/shannon/ShannonC7/TandonDataLower.lean") as f:
        for line in f:
            for name in ["tB5", "tX05", "tXV5", "tXH5", "tPH5", "tPV5"]:
                if line.startswith(f"def {name} : Trie7 5 :="):
                    sets[name] = parse_trie7(line)
    B = sets["tB5"]      # 359
    N = sets["tX05"]     # 322
    XV = sets["tXV5"]    # 19
    XH = sets["tXH5"]    # 26
    H = sets["tPH5"]     # 8
    V = sets["tPV5"]     # 8

    # Empirically determine which of XV, XH avoids H vs V!
    xv_hit_h = any(close_c7(p, q) for p in XV for q in H)
    xv_hit_v = any(close_c7(p, q) for p in XV for q in V)
    xh_hit_h = any(close_c7(p, q) for p in XH for q in H)
    xh_hit_v = any(close_c7(p, q) for p in XH for q in V)
    print(f"XV hits H:{xv_hit_h} V:{xv_hit_v} | XH hits H:{xh_hit_h} V:{xh_hit_v}")

    # U_2 is adjacent to U_1=H (so U_2 must avoid H); U_3 is adjacent to U_4=V (must avoid V)
    avoid_H = XV if not xv_hit_h else XH
    avoid_V = XH if not xh_hit_v else XV
    assert not any(close_c7(p, q) for p in avoid_H for q in H)
    assert not any(close_c7(p, q) for p in avoid_V for q in V)

    seeds = []
    rng = random.Random(21005)
    # 1) 16 diverse splits of N between U_2 and U_3 (ALL give exact Q_0 = 134,753!)
    for idx in range(16):
        N_shuf = list(N)
        if idx == 0:
            pass
        elif idx == 1:
            N_shuf.sort(key=lambda t: sum(t))
        elif idx == 2:
            N_shuf.sort(key=lambda t: t[0])
        elif idx == 3:
            N_shuf.sort(key=lambda t: (t[0] + 2*t[1] + 3*t[2]) % 7)
        else:
            rng.shuffle(N_shuf)
        cut = [161, 161, 161, 161, 0, 322, 80, 242, 120, 200, 150, 172, 161, 161, 100, 220][idx]
        U0 = B
        U1 = H
        U2 = list(avoid_H) + N_shuf[:cut]
        U3 = list(avoid_V) + N_shuf[cut:]
        U4 = V
        verts = ([(0, list(p)) for p in U0] +
                 [(1, list(p)) for p in U1] +
                 [(2, list(p)) for p in U2] +
                 [(3, list(p)) for p in U3] +
                 [(4, list(p)) for p in U4])
        if idx < 4:
            assert verify_c5_c7_5(verts), f"Seed {idx} failed verification!"
        c = [len(U0), len(U1), len(U2), len(U3), len(U4)]
        Q0 = c[0]**2 + (c[1] + c[4]) * (c[2] + c[3])
        assert Q0 == 134753
        seeds.append(verts)

    # 2) Also 8 balanced 367-crystal-split seeds (S0 u S1 = baseR5_I0, S2 u S3 <= shifted I0 avoiding S1, etc.)
    I0 = B + H
    X0 = N + XV + XH
    for idx in range(8):
        I0_s = list(I0)
        rng.shuffle(I0_s)
        U0 = I0_s[:184]
        U1 = I0_s[184:]
        # Pick shift for X0 -> U2, U3
        sh = tuple(rng.randrange(7) for _ in range(5))
        Xs = [tuple((p[k] + sh[k]) % 7 for k in range(5)) for p in X0]
        U2 = [p for p in Xs if not any(close_c7(p, q) for q in U1)]
        U3 = [p for p in Xs if p not in set(U2)]
        # U4 from shifted I0 avoiding U0 and U3
        sh2 = tuple(rng.randrange(7) for _ in range(5))
        I2 = [tuple((p[k] + sh2[k]) % 7 for k in range(5)) for p in I0]
        U4 = [p for p in I2 if not any(close_c7(p, q) for q in U0) and not any(close_c7(p, q) for q in U3)]
        verts = ([(0, list(p)) for p in U0] +
                 [(1, list(p)) for p in U1] +
                 [(2, list(p)) for p in U2] +
                 [(3, list(p)) for p in U3] +
                 [(4, list(p)) for p in U4])
        assert verify_c5_c7_5(verts)
        seeds.append(verts)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage21/engines/seeds_c5_c7_d5_baseR5.json"
    with open(out_path, "w") as f:
        json.dump({"graph": "C5 x C_7^5", "num_seeds": len(seeds), "seeds": seeds}, f)
    print(f"Wrote {len(seeds)} verified C_5 x C_7^5 seeds (16 at Q_0=134,753 + 8 balanced splits) -> {out_path}")

if __name__ == "__main__":
    main()
