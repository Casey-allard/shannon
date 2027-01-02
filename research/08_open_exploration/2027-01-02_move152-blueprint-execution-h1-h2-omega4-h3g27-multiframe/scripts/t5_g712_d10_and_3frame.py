#!/usr/bin/env python3
"""Move 152 Track 5 (Prong 5B):
1. Exhaustive 3-frame X_tandon port audit (64,538,880 auts for 3rd frame C on top of G_712's (A, B)).
2. Uncompressed G_712^{boxtimes 2} vs G_710^{boxtimes 2} exact port-neighborhood quotient &
   direct uncompressed C++17 product MIS search vs 134,753 (G_710) and Ocean 135,101 (+412).
"""
import argparse
import itertools
import json
import subprocess
import time
from collections import defaultdict
from pathlib import Path
import numpy as np
import highspy

ALL_PERMS_5 = list(itertools.permutations(range(5)))


def dec5(v):
    return tuple((v // (7 ** i)) % 7 for i in range(5))


def enc5(t):
    s = 0; p = 1
    for c in t: s += c * p; p *= 7
    return s


def apply_aut5(verts, pid, smask, shift):
    perm = ALL_PERMS_5[pid]; sh = dec5(shift)
    out = []
    for v in verts:
        c = dec5(v)
        nc = [(((7 - c[perm[i]]) % 7 if ((smask >> i) & 1) else c[perm[i]]) + sh[i]) % 7 for i in range(5)]
        out.append(enc5(nc))
    return sorted(out)


def build_adj5(verts):
    pts = np.array([dec5(v) for v in verts], dtype=np.int16)
    d = np.abs(pts[:, None, :] - pts[None, :, :])
    d = np.minimum(d, 7 - d)
    A = np.all(d <= 1, axis=2)
    np.fill_diagonal(A, False)
    return A


def compute_deg5(verts):
    arr = np.zeros((7, 7, 7, 7, 7), dtype=np.int8)
    for v in verts: arr[dec5(v)] = 1
    deg = arr.astype(np.int16)
    for ax in range(5): deg = np.roll(deg, -1, axis=ax) + deg + np.roll(deg, 1, axis=ax)
    return arr, deg


def inspect_c5_gadgets(verts, A_set, B_set, ports):
    """Find exact vertex-disjoint C_5 subgraphs anchored at the CORE_ACT ports of G."""
    adj = build_adj5(verts)
    v2i = {v: i for i, v in enumerate(verts)}
    O = A_set & B_set
    Ip = A_set - B_set
    Xp = B_set - A_set
    p_idxs = [v2i[v] for v in ports]
    # For each port p, find its unique neighbor a in Ip and b in Xp, and all 2-edge paths a - x - i - b (length 5 cycle!)
    c5s = []
    for pi in p_idxs:
        na = [v2i[v] for v in Ip if adj[pi, v2i[v]]]
        nb = [v2i[v] for v in Xp if adj[pi, v2i[v]]]
        assert len(na) == 1 and len(nb) == 1
        a, b = na[0], nb[0]
        # Find all pairs (x in Xp, i in Ip) with a ~ x, x ~ i, i ~ b
        nbrs_a = [v2i[v] for v in Xp if adj[a, v2i[v]] and v2i[v] != b]
        nbrs_b = [v2i[v] for v in Ip if adj[b, v2i[v]] and v2i[v] != a]
        local_c5 = []
        for x in nbrs_a:
            for i in nbrs_b:
                if adj[x, i]:
                    local_c5.append((pi, a, x, i, b))
        c5s.append((pi, a, b, len(local_c5), local_c5[:3]))
    # Also check how many port-pairs {p, q} share neighborhoods!
    pairs_info = []
    for idx1 in range(len(p_idxs)):
        for idx2 in range(idx1 + 1, len(p_idxs)):
            if adj[p_idxs[idx1], p_idxs[idx2]]:
                p1, a1, b1, cnt1, _ = c5s[idx1]
                p2, a2, b2, cnt2, _ = c5s[idx2]
                pairs_info.append({
                    "p1_p2": (p1, p2),
                    "same_a": a1 == a2, "same_b": b1 == b2,
                    "a1_b2_edge": bool(adj[a1, b2]), "a2_b1_edge": bool(adj[a2, b1]),
                    "c5_counts": (cnt1, cnt2),
                })
    return c5s, pairs_info


def run_cpp_uncompressed_d10_mis(name, verts, A_set, B_set, work_dir: Path, time_sec=20.0):
    """Run direct uncompressed G^{boxtimes 2} MIS search in C++17 (exact conflict-free verification!):
    Starts from A x A (367^2 = 134,689), searches for:
      (a) Exact 1-row/1-col & k-row/k-col port-switch augmentations,
      (b) Iterated local search (1-for-k, 2-for-k, and C_5-block swaps) directly on the
          full uncompressed ~506,944-vertex strong product G^{boxtimes 2}!
    """
    n = len(verts)
    adj = build_adj5(verts)
    v2i = {v: i for i, v in enumerate(verts)}
    A_idx = sorted(v2i[v] for v in A_set)
    B_idx = sorted(v2i[v] for v in B_set)

    # Write compact graph file for C++17 solver
    gfile = work_dir / f"g_{name}.txt"
    with open(gfile, "w") as f:
        f.write(f"{n} {len(A_idx)} {len(B_idx)}\n")
        f.write(" ".join(map(str, A_idx)) + "\n")
        f.write(" ".join(map(str, B_idx)) + "\n")
        for i in range(n):
            nbrs = np.where(adj[i])[0].tolist()
            f.write(f"{len(nbrs)} " + " ".join(map(str, nbrs)) + "\n")

    cpp_path = work_dir / "t5_d10_product_mis.cpp"
    bin_path = work_dir / "t5_d10_product_mis"
    if not bin_path.exists():
        cpp_src = r"""
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <vector>

int main(int argc, char **argv) {
    if (argc < 3) return 1;
    std::ifstream f(argv[1]);
    double max_sec = std::stod(argv[2]);
    int n, nA, nB;
    f >> n >> nA >> nB;
    std::vector<int> A_idx(nA), B_idx(nB);
    for (int i = 0; i < nA; ++i) f >> A_idx[i];
    for (int i = 0; i < nB; ++i) f >> B_idx[i];
    std::vector<std::vector<int>> adj(n), cl_adj(n);
    std::vector<uint8_t> is_adj(n * n, 0);
    for (int i = 0; i < n; ++i) {
        int d; f >> d; adj[i].resize(d);
        cl_adj[i].push_back(i);
        is_adj[i * n + i] = 1;
        for (int k = 0; k < d; ++k) {
            f >> adj[i][k];
            cl_adj[i].push_back(adj[i][k]);
            is_adj[i * n + adj[i][k]] = 1;
        }
    }

    int N = n * n;
    std::vector<uint8_t> inS(N, 0);
    std::vector<uint16_t> deg(N, 0);
    int cur_sz = 0;

    auto add_v = [&](int u) {
        int r = u / n, c = u % n;
        inS[u] = 1; cur_sz++;
        for (int r2 : cl_adj[r]) {
            int base = r2 * n;
            for (int c2 : cl_adj[c]) {
                int w = base + c2;
                if (w != u) deg[w]++;
            }
        }
    };
    auto rem_v = [&](int u) {
        int r = u / n, c = u % n;
        inS[u] = 0; cur_sz--;
        for (int r2 : cl_adj[r]) {
            int base = r2 * n;
            for (int c2 : cl_adj[c]) {
                int w = base + c2;
                if (w != u) deg[w]--;
            }
        }
    };

    // Init with A x A (367^2 = 134,689)
    for (int r : A_idx) for (int c : A_idx) add_v(r * n + c);
    std::vector<uint8_t> inA(n, 0); for (int r : A_idx) inA[r] = 1;
    std::vector<uint8_t> inB(n, 0); for (int r : B_idx) inB[r] = 1;
    // Identify ports (vertices outside A u B) and their neighbors
    std::vector<int> ports;
    for (int i = 0; i < n; ++i) if (!inA[i] && !inB[i]) ports.push_back(i);

    int best_sz = cur_sz;
    std::vector<uint8_t> bestS = inS;

    // Strategy 1: Deterministic greedy 1-for-k and 2-for-1 (plateau) + multi-restart ILS
    // Maintain list of free vertices (deg==0, !inS) and 1-tight vertices (deg==1, !inS)!
    // Wait: we can also explicitly test structured C_5-block injections!
    // In G^2, if u = (r, c) has deg[u] == 1, we can swap u with its unique blocker b in S (0-change),
    // and check if any new deg==0 vertices appear (immediate +1 augmentation!!).
    std::mt19937_64 rng(20270102);
    auto t0 = std::chrono::steady_clock::now();

    // First: structured port-first seeding! Try adding port-involved vertices (p, p'), (p, x), (x, p)
    // and completing maximally!
    auto greedy_fill_around = [&](const std::vector<int> &cands) {
        for (int u : cands) {
            if (!inS[u] && deg[u] == 0) add_v(u);
        }
    };

    // Build focused active pool: all (r, c) where r or c is within distance 2 of a port!
    std::vector<uint8_t> near_p(n, 0);
    for (int p : ports) {
        near_p[p] = 1;
        for (int v1 : adj[p]) {
            near_p[v1] = 1;
            for (int v2 : adj[v1]) near_p[v2] = 1;
        }
    }
    std::vector<int> active_u;
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            if (near_p[r] || near_p[c]) active_u.push_back(r * n + c);
        }
    }
    // Actually also include B x B, A x B, B x A where near_p!
    // Wait: let's test BOTH: (i) full-graph 1-1 swap plateau search (scanning deg==1), AND
    // (ii) port-anchored kick + greedy refill!
    // Even better: maintain exact list of deg<=1 outside vertices!
    auto find_free_and_add = [&]() -> int {
        int added = 0;
        for (int u = 0; u < N; ++u) {
            if (!inS[u] && deg[u] == 0) { add_v(u); added++; }
        }
        return added;
    };

    // Quick test of C_5^2-style block: pick a subset of ports P_sub, force (p, q) in S for independent port pairs,
    // remove their blockers in A x A, and greedily refill from ALL of G^2 prioritizing low-degree vertices!
    auto try_seed_with_ports = [&](const std::vector<int> &forced_pairs) {
        // Reset to A x A
        std::fill(inS.begin(), inS.end(), 0);
        std::fill(deg.begin(), deg.end(), 0);
        cur_sz = 0;
        for (int r : A_idx) for (int c : A_idx) add_v(r * n + c);
        // Force pairs
        for (int u : forced_pairs) {
            if (inS[u]) continue;
            int r = u / n, c = u % n;
            // Remove all blockers in closed nbrhood of (r, c)
            for (int r2 : cl_adj[r]) {
                int base = r2 * n;
                for (int c2 : cl_adj[c]) {
                    if (inS[base + c2]) rem_v(base + c2);
                }
            }
            add_v(u);
        }
        // Greedily add all deg==0 vertices, prioritizing ports/B first, then rest!
        bool prog = true;
        while (prog) {
            prog = false;
            // First pass: outside A x A
            for (int u : active_u) {
                if (!inS[u] && deg[u] == 0 && !(inA[u / n] && inA[u % n])) {
                    add_v(u); prog = true;
                }
            }
            if (find_free_and_add() > 0) prog = true;
        }
        if (cur_sz > best_sz) { best_sz = cur_sz; bestS = inS; }
    };

    // Enumerate port-pair injections: every pair (p1, p2) of ports, plus all maximal independent sets of ports!
    // For each port p, its unique neighbor in A is a(p) and in B is b(p).
    // Remember C_5^2 = 5: for a 5-cycle (p - a - x - i - b - p), the 5-IS in C_5^2 is
    // {(p, p), (a, x), (x, b), (b, i), (i, a)} — replacing 4 vertices {(a,a),(a,i),(i,a),(i,i)} in A x A
    // with 5 vertices (+1 per C_5 x C_5 copy!!)!
    // WAIT: EVEN BETTER! For TWO ports p1, p2 (even if p1==p2), test forcing {(p1, p2)} + 1-1 swap ILS!
    // Let's run ILS directly from A x A + from ALL C_5-block seeds!
    std::vector<int> p_diag;
    for (int p : ports) p_diag.push_back(p * n + p);
    // Find maximal IS of ports (up to 5 ports in G_712!)
    std::vector<int> max_p_is;
    for (int p : ports) {
        bool ok = true;
        for (int q : max_p_is) if (is_adj[p * n + q]) { ok = false; break; }
        if (ok) max_p_is.push_back(p);
    }
    // Seed 1: force {(p, q) for p, q in max_p_is} (5x5 = 25 port-port vertices!)
    {
        std::vector<int> fp;
        for (int p : max_p_is) for (int q : max_p_is) fp.push_back(p * n + q);
        try_seed_with_ports(fp);
    }
    // Seed 2: force each single (p, p) and diagonal
    try_seed_with_ports(p_diag);

    // Now run fast ILS (1-for-1 swap + 2-for-1 augmentation + random port-neighborhood kicks) for max_sec!
    // Start from bestS
    std::fill(inS.begin(), inS.end(), 0);
    std::fill(deg.begin(), deg.end(), 0);
    cur_sz = 0;
    for (int u = 0; u < N; ++u) if (bestS[u]) add_v(u);

    long long steps = 0;
    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() < max_sec) {
        // Scan active_u for 1-tight vertices (deg == 1) that enable a +1 augmentation (2-for-1 swap!)
        bool aug = false;
        // Collect deg==1 vertices in active_u (random order)
        std::vector<int> tight;
        for (int u : active_u) if (!inS[u] && deg[u] == 1) tight.push_back(u);
        std::shuffle(tight.begin(), tight.end(), rng);
        for (int u : tight) {
            if (inS[u] || deg[u] != 1) continue;
            // Find unique blocker b in S
            int r = u / n, c = u % n, b = -1;
            for (int r2 : cl_adj[r]) {
                int base = r2 * n;
                for (int c2 : cl_adj[c]) {
                    if (inS[base + c2]) { b = base + c2; break; }
                }
                if (b >= 0) break;
            }
            if (b < 0) continue;
            // Swap b -> u and check if ANY neighbor of b became free (deg==0)!
            rem_v(b);
            add_v(u);
            steps++;
            int br = b / n, bc = b % n;
            int found_extra = 0;
            for (int r2 : cl_adj[br]) {
                int base = r2 * n;
                for (int c2 : cl_adj[bc]) {
                    int w = base + c2;
                    if (!inS[w] && deg[w] == 0) {
                        add_v(w);
                        found_extra++;
                    }
                }
            }
            if (found_extra > 0) {
                aug = true;
                if (cur_sz > best_sz) { best_sz = cur_sz; bestS = inS; }
            } else {
                // Keep plateau move with 25% probability to explore!
                if ((rng() % 4) != 0) { rem_v(u); add_v(b); }
            }
            if (std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() >= max_sec) break;
        }
        if (!aug) {
            // Kick: pick a random port-involved vertex (r, c) with deg <= 3, force it in, and refill!
            std::vector<int> kc;
            for (int u : active_u) if (!inS[u] && deg[u] >= 2 && deg[u] <= 4 && !(inA[u/n] && inA[u%n])) kc.push_back(u);
            if (kc.empty()) break;
            int n_kicks = 1 + (rng() % 3);
            for (int kk = 0; kk < n_kicks; ++kk) {
                int u = kc[rng() % kc.size()];
                if (inS[u]) continue;
                int r = u / n, c = u % n;
                for (int r2 : cl_adj[r]) {
                    int base = r2 * n;
                    for (int c2 : cl_adj[c]) if (inS[base + c2]) rem_v(base + c2);
                }
                add_v(u);
            }
            // Refill greedily (preferring active_u then all)
            for (int u : active_u) if (!inS[u] && deg[u] == 0) add_v(u);
            find_free_and_add();
            if (cur_sz > best_sz) { best_sz = cur_sz; bestS = inS; }
            // Reset to bestS periodically if drifted far below
            if (cur_sz < best_sz - 12) {
                std::fill(inS.begin(), inS.end(), 0);
                std::fill(deg.begin(), deg.end(), 0);
                cur_sz = 0;
                for (int u = 0; u < N; ++u) if (bestS[u]) add_v(u);
            }
        }
    }

    // Independent exact verification of bestS!
    int verified = 0;
    for (int u = 0; u < N; ++u) {
        if (!bestS[u]) continue;
        verified++;
        int r = u / n, c = u % n;
        for (int r2 : cl_adj[r]) {
            int base = r2 * n;
            for (int c2 : cl_adj[c]) {
                int w = base + c2;
                if (w != u && bestS[w]) { std::cerr << "CONFLICT!\n"; return 2; }
            }
        }
    }
    std::cout << "BEST_MIS=" << verified << " PLUS=" << (verified - 367*367) << " STEPS=" << steps << "\n";
    return 0;
}
"""
        cpp_path.write_text(cpp_src)
        subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", str(cpp_path), "-o", str(bin_path)], check=True)

    out = subprocess.check_output([str(bin_path), str(gfile), str(time_sec)]).decode().strip()
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", default="/home/callard/shannon/scratch/move152_t5/t5_port_bundle.json")
    ap.add_argument("--core", default="/home/callard/shannon/scratch/move152_t5/t5_port_census_core_out.json")
    ap.add_argument("--work", default="/home/callard/shannon/scratch/move152_t5")
    ap.add_argument("--out", default="/home/callard/shannon/scratch/move152_t5/t5_g712_d10_3frame_out.json")
    args = ap.parse_args()

    work = Path(args.work)
    bundle = json.loads(Path(args.bundle).read_text())
    core = json.loads(Path(args.core).read_text())
    by_name5 = {w["name"]: w["verts"] for w in bundle["d5_orbits"]}
    cmap5 = {(p["A"], p["B"]): p["best_core_act"] for p in core["d5_core_pairs"]}

    res = {}
    for a_name, b_name, tag in [
        ("X_tandon_d10", "X_tandon_d10", "G_712_XX_10act"),
        ("X_tandon_d10", "I_tandon_d8", "G_710_XI_6act"),
    ]:
        rec = cmap5[(a_name, b_name)]
        A_v = by_name5[a_name]
        B_v = apply_aut5(by_name5[b_name], rec["pid"], rec["smask"], rec["shift"])
        arrA, degA = compute_deg5(A_v); arrB, degB = compute_deg5(B_v)
        setA, setB = set(A_v), set(B_v)
        O = setA & setB; arrO, degO = compute_deg5(list(O))
        coords11 = np.argwhere((arrA == 0) & (arrB == 0) & (degA == 1) & (degB == 1))
        ports = [enc5(tuple(int(x) for x in r)) for r in coords11 if degO[tuple(int(x) for x in r)] == 0]
        verts = sorted(setA | setB | set(ports))
        c5s, pinfo = inspect_c5_gadgets(verts, setA, setB, ports)
        print(f"\n=== {tag} (n={len(verts)}, ports={len(ports)}) ===", flush=True)
        print(f"  C_5 counts per port: {[x[3] for x in c5s]}", flush=True)
        print(f"  Port-pair anatomy ({len(pinfo)} pairs): {pinfo}", flush=True)
        mis_line = run_cpp_uncompressed_d10_mis(tag, verts, setA, setB, work, time_sec=25.0)
        print(f"  UNCOMPRESSED {tag}^{{x2}} MIS (25s ILS): {mis_line}", flush=True)
        res[tag] = {"n": len(verts), "n_ports": len(ports), "c5_counts": [x[3] for x in c5s], "pairs": pinfo, "d10_mis": mis_line}

    # Also test G_712 + br<=2 (n=727) and G_712 + br<=3 (n=~900)
    rec = cmap5[("X_tandon_d10", "X_tandon_d10")]
    A_v = by_name5["X_tandon_d10"]
    B_v = apply_aut5(A_v, rec["pid"], rec["smask"], rec["shift"])
    arrA, degA = compute_deg5(A_v); arrB, degB = compute_deg5(B_v)
    setA, setB = set(A_v), set(B_v)
    br_le2 = [enc5(tuple(int(x) for x in r)) for r in np.argwhere((arrA == 0) & (arrB == 0) & (degA <= 2) & (degB <= 2))]
    verts_727 = sorted(setA | setB | set(br_le2))
    mis_727 = run_cpp_uncompressed_d10_mis("G_727_XX_le2", verts_727, setA, setB, work, time_sec=25.0)
    print(f"  UNCOMPRESSED G_727_XX_le2^{{x2}} MIS (25s ILS): {mis_727}", flush=True)
    res["G_727_XX_le2"] = {"n": len(verts_727), "d10_mis": mis_727}

    Path(args.out).write_text(json.dumps(res, indent=2))
    print(f"Saved to {args.out}", flush=True)


if __name__ == "__main__":
    main()
