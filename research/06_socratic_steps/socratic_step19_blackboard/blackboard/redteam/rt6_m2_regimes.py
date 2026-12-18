"""rt6: map exact m=2 PP failures (= OSL(H) failures, G=H in class K) by regime. Exact HiGHS,
each failure double-checked by CP-SAT. Regimes: ratio r = q_B / max(other q)."""
import sys, random, math
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/blackboard/redteam')
from rt_lib import *
rng = random.Random(5); stats = {}; ex = {}
for t in range(int(sys.argv[1])):
    qb = rng.randint(3, 60); rest = [rng.randint(1, qb) for _ in range(4)]
    q = [qb] + rest; n = rng.randint(qb, 12 * qb)
    r = qb / max(rest); band = "tie(=1)" if r == 1 else ("1-1.25" if r < 1.25 else ("1.25-1.5" if r < 1.5 else ">=1.5"))
    a = [1, alpha_w_highs(5, QE, q, 1)[0], alpha_w_highs(5, QE, q, 2)[0]]
    v = alpha_w_highs(6, HE, H_weights(q, n), 2)[0]; z = Z(2, a, n)
    s = stats.setdefault(band, [0, 0]); s[0] += 1
    if v != z:
        assert alpha_w_cpsat(6, HE, H_weights(q, n), 2, 60)[0] == v
        s[1] += 1; ex.setdefault(band, []).append((q, n, z - v))
for b, (tot, f) in sorted(stats.items()):
    print(f"q_B/max(other) {b:9s}: {f}/{tot} m=2 PP failures; examples {ex.get(b, [])[:4]}")
