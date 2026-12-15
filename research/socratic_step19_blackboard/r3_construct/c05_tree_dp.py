"""r3 constructor c05: best binary-hierarchy (ultrametric) preference system for the mutual-top
fraction F = (2 rho / m) sum_v n1 n2 x^(n-2)  (cherries of the induced tree), via the exact DP
f(n) = max_{n1+n2=n} f(n1)+f(n2)+n1 n2 x^(n-2).  Prints F for the optimal tree on n leaves."""
import sys
rho = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1226
N = int(sys.argv[2]) if len(sys.argv) > 2 else 2048
x = 1 - rho
f = [0.0] * (N + 1); arg = [0] * (N + 1)
for n in range(2, N + 1):
    best = -1; ba = 0
    xp = x ** (n - 2)
    for a in range(1, n // 2 + 1):
        v = f[a] + f[n - a] + a * (n - a) * xp
        if v > best: best = v; ba = a
    f[n] = best; arg[n] = ba
for n in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048):
    if n <= N:
        print(n, "F_opt", 2 * rho * f[n] / n, "split", arg[n], n - arg[n])
