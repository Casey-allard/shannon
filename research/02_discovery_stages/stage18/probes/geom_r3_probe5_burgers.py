import itertools
import sys
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage18/probes")
from geom_r1_probe1 import compute_void_complex_stats, is_indep


def test_mod11_burgers_dislocation():
    print("=" * 80)
    print("PROBE 5: EXPLICIT PERIOD-11 O(1)-TIED BURGERS DISLOCATION FOR d=3 M=33 (BEATING Thm 3B=31!)")
    print("=" * 80)
    M = 33
    a = np.array([1, 3, 10])
    phase = np.array([0, 6, 27])
    ks = np.arange(M)[:, None]
    base = ((7 * ks * a[None, :] + phase[None, :]) // M) % 7

    def count_edges(coords):
        diffs = (coords[:, None, :] - coords[None, :, :]) % 7
        adj = np.all((diffs <= 1) | (diffs == 6), axis=2)
        np.fill_diagonal(adj, False)
        return int(np.sum(adj)) // 2

    # Look at the 3 periodic colliding pairs (6,9), (17,20), (28,31):
    # Notice k mod 11 = 6 collides with k mod 11 = 9!
    # Print the actual 3D points for k=6,9, 17,20, 28,31!
    for i, j in [(6, 9), (17, 20), (28, 31)]:
        print(f"  Defect pair ({i:2d}, {j:2d}): {base[i].tolist()} vs {base[j].tolist()}, diff={((base[j]-base[i])%7).tolist()}")

    # Test periodic mod-11 zone shift: for all k with (k % 11) in [r1, r2), apply O(1)-tied Burgers shift b in {-1,0,1}^3!
    b_vecs = [np.array(v) for v in itertools.product((-1, 0, 1), repeat=3) if 1 <= sum(x != 0 for x in v) <= 2]
    found = None
    for r1 in range(11):
        for r2 in range(r1 + 1, 12):
            mask = ((np.arange(M) % 11) >= r1) & ((np.arange(M) % 11) < r2)
            for bv in b_vecs:
                c = base.copy()
                c[mask] = (c[mask] + bv) % 7
                if count_edges(c) == 0:
                    found = (r1, r2, bv.tolist(), [tuple(int(x) for x in row) for row in c])
                    break
            if found:
                break
        if found:
            break

    if found:
        r1, r2, bv, pts = found
        assert is_indep(7, pts) and len(set(pts)) == 33
        print(f"\n  *** BOOM!! EXPLICIT MOD-11 O(1)-TIED BURGERS DISLOCATION HITS M=33 (0 EDGES)!! ***")
        print(f"  Closed-form rule: s_k = floor((7*k*[1,3,10] + [0,6,27])/33) + {bv} * 1_{{k mod 11 in [{r1},{r2})}} (mod 7)")
        compute_void_complex_stats(7, 3, pts, "Mod11-Burgers d=3 M=33")
    else:
        # Try shifting just a single residue class (or 2 residue classes mod 11) OR per-block Burgers shift on blocks 0,1,2!
        for r_mask in itertools.combinations(range(11), 1):
            mask = np.isin(np.arange(M) % 11, r_mask)
            for bv in b_vecs:
                c = base.copy()
                c[mask] = (c[mask] + bv) % 7
                if count_edges(c) == 0:
                    pts = [tuple(int(x) for x in row) for row in c]
                    assert is_indep(7, pts) and len(set(pts)) == 33
                    found = (r_mask, bv.tolist(), pts)
                    break
            if found:
                break
        if found:
            r_mask, bv, pts = found
            print(f"\n  *** BOOM!! SINGLE-RESIDUE MOD-11 BURGERS SHIFT HITS M=33 (0 EDGES)!! ***")
            print(f"  Rule: shift k == {r_mask} (mod 11) by {bv} mod 7")
            compute_void_complex_stats(7, 3, pts, "Res11-Burgers d=3 M=33")
        else:
            # Try general 2-coord-tied shift on {k : k%11 in S} for |S|<=3 (fast!)
            for sz in [2, 3]:
                for r_set in itertools.combinations(range(11), sz):
                    if 6 not in r_set and 9 not in r_set:
                        continue
                    mask = np.isin(np.arange(M) % 11, r_set)
                    for bv in b_vecs:
                        c = base.copy()
                        c[mask] = (c[mask] + bv) % 7
                        if count_edges(c) == 0:
                            pts = [tuple(int(x) for x in row) for row in c]
                            assert is_indep(7, pts) and len(set(pts)) == 33
                            found = (r_set, bv.tolist(), pts)
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                r_set, bv, pts = found
                print(f"\n  *** BOOM!! PERIOD-11 O(1)-TIED BURGERS SHIFT HITS M=33 (0 EDGES)!! ***")
                print(f"  Closed-form rule: s_k = floor((7*k*[1,3,10] + [0,6,27])/33) + {bv} * 1_{{k mod 11 in {r_set}}} (mod 7)")
                compute_void_complex_stats(7, 3, pts, "Mod11-Burgers d=3 M=33")
            else:
                print("  Mod-11 single Burgers vector didn't clear all 3 pairs; checking individual defect shift (3 points)...")
                # Check minimal Burgers shift on just {6, 17, 28} with independent b_0, b_1, b_2!
                best_e = 99
                for b0 in b_vecs:
                    c = base.copy()
                    for idx_p in (6, 17, 28):
                        c[idx_p] = (c[idx_p] + b0) % 7
                    e = count_edges(c)
                    if e < best_e:
                        best_e = e
                print(f"  Min edges shifting {{6,17,28}} uniformly: {best_e}")


if __name__ == "__main__":
    test_mod11_burgers_dislocation()
