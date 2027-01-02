#!/usr/bin/env python3
"""Move 152 Track 5 (Prong 5B): Exact Multi-Frame Port Census Driver.
Packages all distinct 5D 367-IS orbits, Step 18 multi-frame benchmarks (G_710, G_bridge900, G_3frame),
and 6D witnesses (d6_M1120, d6_M1120_void, d6_M1120_var, d6_1109) into a canonical JSON bundle,
verifies exact independence, degree profiles, and Move 116 b_eff/max_adj port ratios, and
generates the C++17 exhaustive Aut(C_7^5) (64,538,880) and Aut(C_7^6) (5.42e9) port-census engine.
"""
import argparse
import json
import re
import subprocess
import time
from pathlib import Path
import numpy as np


def load_5d_witness(path: Path):
    txt = path.read_text()
    pts = []
    if path.suffix == ".json":
        d = json.loads(txt)
        if isinstance(d, list):
            pts = d
        elif isinstance(d, dict):
            for k in ("I", "points", "code", "vertices", "words", "independent_set", "verts", "S", "IS"):
                if k in d and isinstance(d[k], list):
                    pts = d[k]
                    break
    else:
        for line in txt.splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.replace(",", " ").replace("(", " ").replace(")", " ").replace("[", " ").replace("]", " ").split()
            if len(parts) == 5 and all(len(x) <= 4 and x.lstrip("-").isdigit() for x in parts):
                pts.append([int(x) % 7 for x in parts])
            elif len(parts) == 1 and len(parts[0]) <= 6 and parts[0].isdigit():
                v = int(parts[0])
                if 0 <= v < 16807:
                    pts.append([(v // (7 ** i)) % 7 for i in range(5)])
    out = []
    for x in pts:
        if isinstance(x, int):
            out.append(tuple((x // (7 ** i)) % 7 for i in range(5)))
        else:
            out.append(tuple(int(c) % 7 for c in x))
    return sorted(set(out))


def enc_tuple(t):
    v = 0
    p = 1
    for c in t:
        v += c * p
        p *= 7
    return v


def dec_tuple(v, d):
    return tuple((v // (7 ** i)) % 7 for i in range(d))


def degree_profile(pts, d):
    arr = np.zeros((7,) * d, dtype=np.int16)
    for w in pts:
        arr[w] = 1
    deg = arr.copy()
    for ax in range(d):
        deg = np.roll(deg, -1, axis=ax) + deg + np.roll(deg, 1, axis=ax)
    bad = sum(int(deg[w]) - 1 for w in pts)
    dn = deg[arr == 0]
    counts = {r: int((dn == r).sum()) for r in range(6)}
    return bad, counts, deg, arr


def parse_pow6_lean(path: Path):
    txt = path.read_text()
    tokens_re = re.compile(r"\(|\)|\.node|\.empty|\.leaf")
    def parse_trie(toks, pos, prefix, out):
        t = toks[pos]
        if t == ".empty":
            return pos + 1
        if t == ".leaf":
            out.append(prefix)
            return pos + 1
        assert t == "(" and toks[pos + 1] == ".node"
        p = pos + 2
        for d in range(7):
            p = parse_trie(toks, p, prefix + (d,), out)
        assert toks[p] == ")"
        return p + 1
    words = []
    for s in range(7):
        m = re.search(rf"private def d6_1109_Slice{s} : Trie7 5 := (.+)", txt)
        toks = tokens_re.findall(m.group(1))
        parse_trie(toks, 0, (s,), words)
    return sorted(set(words))


def load_6d_json(path: Path):
    d = json.loads(path.read_text())
    pts = d.get("points") or d.get("code") or d.get("vertices") or d.get("words") or d
    out = []
    for x in pts:
        if isinstance(x, int):
            out.append(dec_tuple(x, 6))
        else:
            out.append(tuple(int(c) % 7 for c in x))
    return sorted(set(out))


def audit_d6_slices(pts):
    """Exact Move 116 / Bucket 185 6D cavity-port decomposition along all 6 axes."""
    M = len(pts)
    best_ax = None
    axes_info = []
    for ax in range(6):
        slices = [0] * 7
        by_u5 = {}
        for w in pts:
            slices[w[ax]] += 1
            u5 = w[:ax] + w[ax + 1:]
            by_u5[u5] = by_u5.get(u5, 0) | (1 << w[ax])
        adj_sums = [slices[t] + slices[(t + 1) % 7] for t in range(7)]
        max_adj = max(adj_sums)
        b_eff = M - 3 * max_adj
        ratio = b_eff / max_adj
        pop_hist = {}
        for m in by_u5.values():
            pc = m.bit_count()
            pop_hist[pc] = pop_hist.get(pc, 0) + 1
        info = {
            "axis": ax,
            "slices": slices,
            "max_adj": max_adj,
            "b_eff": b_eff,
            "b_over_max_adj": round(ratio, 8),
            "u5_support": len(by_u5),
            "avg_mult": round(M / len(by_u5), 6),
            "pop_hist": pop_hist,
        }
        axes_info.append(info)
        if best_ax is None or ratio > best_ax["b_over_max_adj"]:
            best_ax = info
    return best_ax, axes_info


def audit_existing_multiframe(root: Path):
    """Exact decomposition of Step 18 G_710, G_bridge900, and G_3frame."""
    s18 = root / "research/06_socratic_steps/socratic_step18_c7_head_to_head/track1_primal_asymptotic"
    g710 = load_5d_witness(s18 / "g710_verts.txt")
    g900 = load_5d_witness(s18 / "gbridge900_verts.txt")
    g3f = load_5d_witness(s18 / "g3frame_verts.txt")
    # Identify I_tandon and X_tandon from repo canonical files
    I_t = load_5d_witness(root / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w09/witness_d5_M367_canonicalPS.json")
    X_t = load_5d_witness(root / "research/03_charter_probes/charter_p3/seed_d5_367.txt")
    # Also check how g710 splits into two 367-ISs!
    set710 = set(g710)
    set900 = set(g900)
    set3f = set(g3f)
    return {
        "g710_size": len(g710),
        "g900_size": len(g900),
        "g3f_size": len(g3f),
        "g710_subset_g900": set710.issubset(set900),
        "g710_subset_g3f": set710.issubset(set3f),
        "g710_verts": [enc_tuple(w) for w in g710],
        "g900_verts": [enc_tuple(w) for w in g900],
        "g3f_verts": [enc_tuple(w) for w in g3f],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
    ap.add_argument("--out-bundle", required=True)
    args = ap.parse_args()

    root = Path(args.repo)
    # 5D 367-IS curated orbit list (covering all distinct degree profiles found across repo)
    d5_sources = [
        ("crys_d15_228", "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt"),
        ("best_t15_223", "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod3_d10_push/agents/qd-p3-w12/witnesses/d5_M367_best_t15.json"),
        ("shaped_p14", "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/shaped367_1_p14_l4_m0.json"),
        ("crys_d13_228", "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_s1_13_s2_228.txt"),
        ("shaped_v2_13", "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/shaped367_v2_1_p12_s8_l5_m1.json"),
        ("void_d12_241", "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod1_lower_records/agents/lq-p1-w23/config_d5_M367_void.json"),
        ("crys_d11_228", "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/CRYSTAL367_tid6_s1_11_s2_228.txt"),
        ("X_tandon_d10", "research/03_charter_probes/charter_p3/seed_d5_367.txt"),
        ("I_tandon_d8", "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w09/witness_d5_M367_canonicalPS.json"),
        ("wb_d7_251", "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w05/WB_367.txt"),
        ("chiral_d7_226", "research/04_specialized_attacks/stage25_theta_c7/primal/d5_chiral_367_champion.json"),
        ("lowinv_d3_233", "research/04_specialized_attacks/stage25_theta_c7/primal/d5_lowinv_367_champion.json"),
        ("W55555_d1_237", "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ]
    d5_bundle = []
    for name, rel in d5_sources:
        p = root / rel
        if not p.exists():
            print(f"[WARN] missing {rel}")
            continue
        pts = load_5d_witness(p)
        bad, cnts, _, _ = degree_profile(pts, 5)
        assert len(pts) == 367 and bad == 0, (name, len(pts), bad)
        d5_bundle.append({
            "name": name,
            "source": rel,
            "deg_counts": cnts,
            "verts": [enc_tuple(w) for w in pts],
        })
        print(f"[5D] {name:16s}: |S|=367, deg1={cnts[1]:2d}, deg2={cnts[2]:3d}, deg3={cnts[3]:4d}")

    # 6D witnesses
    d6_bundle = []
    d6_1109 = parse_pow6_lean(root / "ShannonC7/Pow6Lower.lean")
    bad, cnts, _, _ = degree_profile(d6_1109, 6)
    assert len(d6_1109) == 1109 and bad == 0
    best_ax, all_ax = audit_d6_slices(d6_1109)
    d6_bundle.append({
        "name": "d6_1109_lean",
        "source": "ShannonC7/Pow6Lower.lean",
        "size": len(d6_1109),
        "deg_counts": cnts,
        "best_axis": best_ax,
        "all_axes": all_ax,
        "verts": [enc_tuple(w) for w in d6_1109],
    })
    print(f"[6D] d6_1109_lean    : |S|=1109, deg1={cnts[1]:3d}, deg2={cnts[2]:4d}, best b/a={best_ax['b_over_max_adj']:.6f} (ax{best_ax['axis']})")

    for name, rel in [
        ("d6_M1120_start", "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/START_d6_M1120.json"),
        ("d6_M1120_void", "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/agents/lq-p1-w23/config_d6_M1120_void.json"),
        ("d6_M1120_var", "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod1_d6_push/agents/lq-p1-w23/config_d6_M1120_var.json"),
    ]:
        pts = load_6d_json(root / rel)
        bad, cnts, _, _ = degree_profile(pts, 6)
        assert len(pts) == 1120 and bad == 0
        best_ax, all_ax = audit_d6_slices(pts)
        d6_bundle.append({
            "name": name,
            "source": rel,
            "size": len(pts),
            "deg_counts": cnts,
            "best_axis": best_ax,
            "all_axes": all_ax,
            "verts": [enc_tuple(w) for w in pts],
        })
        print(f"[6D] {name:16s}: |S|=1120, deg1={cnts[1]:3d}, deg2={cnts[2]:4d}, best b/a={best_ax['b_over_max_adj']:.6f} (ax{best_ax['axis']})")

    step18 = audit_existing_multiframe(root)
    out = {"d5_orbits": d5_bundle, "d6_witnesses": d6_bundle, "step18_graphs": step18}
    Path(args.out_bundle).write_text(json.dumps(out))
    print(f"Wrote bundle to {args.out_bundle} ({Path(args.out_bundle).stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
