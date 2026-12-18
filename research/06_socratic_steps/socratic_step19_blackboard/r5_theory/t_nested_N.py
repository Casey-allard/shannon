"""Seat T: H6-type loss at m=2 as the pendant weight N approaches B (lights fixed 9,8,8,10, B=30); and real-H6 core
ratios.  Uses t_nested_scaling.run (explicit-word pattern graph, CLARABEL)."""
import sys
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import t_nested_scaling as S

for N in [12, 20, 25, 28, 29]:
    t1, L = S.run(f"h6N{N}", "BAVHDN", [30, 9, 8, 8, 10, N], ["BA", "AV", "VH", "HD", "DB", "BN"], "BN", "AVHD")
    print(f"B=30 N={N} lights(9,8,8,10): theta={t1:.6f} loss(m=2)={L:.3e}", flush=True)
for (B, N, A, V, H, D) in [(359, 322, 19, 8, 8, 26), (359, 300, 19, 8, 8, 26), (359, 250, 19, 8, 8, 26), (359, 150, 19, 8, 8, 26), (359, 50, 19, 8, 8, 26)]:
    t1, L = S.run(f"h6r{N}", "BAVHDN", [B, A, V, H, D, N], ["BA", "AV", "VH", "HD", "DB", "BN"], "BN", "AVHD")
    print(f"H6 weights B={B} N={N}: theta={t1:.6f} loss(m=2)={L:.3e}", flush=True)
