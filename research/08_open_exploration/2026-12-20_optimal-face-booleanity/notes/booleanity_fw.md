# Frank–Wolfe / LP-oracle lower bounds for the optimal-face Booleanity $\Phi_d$

Owner: `booleanity-fw` (task-16, tree `tree-9397f39c91e7da39`, shared task `p1a`).

Artifacts:

* script: [`../checks/booleanity_fw.py`](../checks/booleanity_fw.py)
* raw result: [`../results/booleanity_fw.json`](../results/booleanity_fw.json)

**All numbers in this note are feasible-point LOWER bounds** on
$\max_{x\in P_d(\vartheta)}\Phi_d(x)$. No upper bound is proved or claimed.
The run actually executed is the reduced **pilot-budget** schedule recorded in
`results/booleanity_fw.json` (`config.pilot = true`); the script's default
schedule is larger and was not executed. The reason is wall-clock: a single
`d=4` LP takes ~9 s single-core and ~15–25 s under the shared CPU load of the
parallel team runs, so 25 seeds x (initial + 3 FW iterations) already took
362.6 s wall and 106 LP calls.

## Definition used

$$
P_d(\vartheta)=\Big\{x\in[0,1]^{\mathbb Z_7^d}:\ \sum_v x_v=\vartheta^d,\
\widehat x(k)=0\ \ (k\in B_0\setminus\{0\}),\
\sum_{e\in\{0,1\}^d}x_{v+e}\le 1\ \ \forall v\in\mathbb Z_7^d\Big\},
$$

with $B_0=\{0,\pm1,\pm2\}^d$, and

$$
\Phi_d(x)=\frac{\|x\|_2^2}{\vartheta^d}
=\frac{\sum_v x_v^2}{\vartheta^d}
=1-\frac{\sum_v x_v(1-x_v)}{\vartheta^d}\qquad(\text{on }\sum_v x_v=\vartheta^d).
$$

At $d=1$ the constraints have $n=7$, $4$ real Fourier rows (the pairs
$\{\pm1\},\{\pm2\}$), a normalisation row, and $7$ two-cliques. At $d=2$:
$n=49$, $24$ Fourier rows, $49$ four-cliques. At $d=3$: $n=343$, $124$ Fourier
rows, $343$ eight-cliques. At $d=4$: $n=2401$, **624 real Fourier rows**
(312 $\pm$ pairs), one normalisation row, and $2401$ $16$-cliques. The counts
and the feasibility of the uniform point $u_v=\vartheta^d/7^d$ are verified in
`results/booleanity_fw.json["polytope_counts"]`.

The affine constraints are equivalent to $B^{\otimes d}x=\mathbf 1$ for the
1D Lovász umbrella matrix $B$; thus the set above is the Fourier description
of the Lovász-tight polytope $K_d(\vartheta^d)$. This is context, not a new
claim.

## Algorithm

For a feasible vertex $x$ of $P_d$, one FW step solves

$$
y=\operatorname*{arg\,max}_{z\in P_d}\langle x,z\rangle ,
$$

using `scipy.optimize.linprog` (HiGHS). The gradient of the convex quadratic
$\|x\|_2^2$ is $2x$, so this is the exact linear oracle of Frank–Wolfe.
Because the quadratic is convex, the maximum along the segment
$(1-\gamma)x+\gamma y$ is attained at an endpoint; accepting $y$ whenever
$\|y\|_2^2/M$ exceeds the current value is therefore the monotone exact-line-search
FW step. The loop stops at the first oracle step with no increase $>10^{-9}$.

* The first LP from a seed objective $c$ ("LP projection") produces a feasible
  starting vertex. Objective maximisation is over $P_d$ exactly as defined.
* Primary solver: `highs` (presolve on) for $d\le3$; for $d=4$
  `highs-ipm` with `presolve=False`. The HiGHS presolve spent 15.8 s in its
  dependent-equations search on the 625 dense equality rows; turning presolve
  off reduced a single idle LP from ~32 s to ~9 s. `highs` with
  `presolve=False` is the automatic fallback.
* Every LP result is checked for sum/Fourier/clique/bound violations before
  being accepted. Independent verification uses both the real cos/sin matrix
  and a full $7^d$-point FFT on the canonical $B_0\setminus\{0\}$ frequencies.
* For every recorded chain endpoint we report the raw point and a numerically
  certified feasible floor: orthogonal projection onto the affine subspace
  (the equality rows are mutually orthogonal on $\mathbb Z_7^d$), followed if
  necessary by a minimal convex blend with the strictly feasible uniform point
  $u_v=\vartheta^d/7^d$ (clique max $(2/7)^d\vartheta^d<1$ for $d=1,\dots,4$).
  The blend weights are tiny (for the best d4 point
  $5.88\times10^{-12}$), and both raw and certified values are in the JSON.

## Operational definitions of the structured seeds

The task prompt named the structured seeds without formulas; the lead confirmed
that these operational definitions are acceptable. All structured seeds are
used as **LP objectives** $c$ (maximise $c\cdot x$ over $P_d$), then followed
by the FW dynamics.

1. **Actual $C_7^4$ size-108 code.** Read from
   `research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt`.
   Verified in the script: 108 distinct points, **0 adjacent pairs** (so a
   genuine independent set of $C_7^{\boxtimes4}$), and its indicator has clique
   max exactly 1.0. Its normalised value if it were feasible with
   $\sum x=\vartheta^4$ would be $108/121.152193=0.8914407$. The indicator is
   not itself in $P_4$ (sum 108 instead of 121.152 and nonzero $B_0$ Fourier
   coefficients); it is used as an LP objective.
2. **$b=1$ and $b=2$ cosine waves** (lead's operational definition):
   $$
   c^{\rm prod}_b(v)=\prod_{j=1}^4(1+\cos(2\pi b v_j/7)),\qquad
   c^{\rm plane}_b(v)=\cos\!\Big(2\pi b\sum_j v_j/7\Big).
   $$
   **All four objectives are exactly constant on the affine hull of $P_4$.**
   Their Fourier support lies entirely in $B_0$, whereas every feasible
   $x\in P_4$ has fixed $B_0$ Fourier coefficients (only $\widehat x(0)=M$) and
   all its remaining Fourier mass on modes outside $B_0$. Numerically, the
   high-mode energy fractions are $1.20\times10^{-16}$,
   $6.43\times10^{-16}$, $1.75\times10^{-16}$, $1.87\times10^{-15}$ for
   `cosine_prod_b1`, `cosine_plane_b1`, `cosine_prod_b2`, `cosine_plane_b2`.
   Hence the cosine LP is flat/degenerate: any feasible point is an optimum and
   HiGHS returns an arbitrary basic feasible vertex. These four seeds therefore
   do not inject cosine structure into the vertex; they are reported for
   completeness.
   As extra genuinely face-active waves (frequency $\pm3$ is outside $B_0$) we
   also ran `face_cosine_prod_b3`, `face_cosine_plane_b3`,
   `face_cosine_coord_b3` (high-mode fraction $0.8958$ for the positive
   product; they are labelled `face_cosine_extra`).
3. **Dual-subspace / affine-hyperplane seeds $H=a^\perp$.** A canonical normal
   $a\in\mathbb Z_7^4$ (first nonzero entry 1) is called admissible when every
   nonzero multiple $t a$ has at least one coordinate in $\{\pm3\}=\{3,4\}$.
   Exhaustive enumeration finds **128 admissible classes** in $d=4$: 96 with
   raw clique max 3 and 32 with raw clique max 4. For
   $x_H=(\vartheta^4/|H|)\mathbf 1_H$ with $|H|=343$ (all admissible normals
   define hyperplanes of size $343$), the sum and all $B_0$ Fourier modes
   vanish to $\lesssim10^{-13}$, but
   $$
   \max_v\sum_{e\in\{0,1\}^4}x_H(v+e)\in\{1.0596401738,\ 1.4128535651\}.
   $$
   **None of the 128 scaled hyperplane indicators is feasible** (all exceed the
   clique bound 1; min 1.05964, max 1.41285). The lead example
   $a=(1,2,3,1)$ is in the closest class with raw clique max 3 and scaled
   clique max 1.0596401738; its scaled $\Phi$ if it were feasible would be
   $M/343=0.3532133913$. The indicator $1_H$ itself is used as an LP objective
   for the eight normals
   $(1,2,3,1),(1,1,2,3),(1,2,2,3),(1,2,3,4),(1,2,3,5),(0,1,2,3),(1,5,0,3),(1,2,1,3)$
   (labels `hyperplane_...`).
4. **Tensor-product / lifted feasible seeds.** Let $u_1$ be the d=1 best
   vertex (from the d=1 run), $x_2^{\rm best}$ the d=2 best vertex, and
   $x_3^{\rm best}$ the d=3 best vertex of this run. We used
   $u_1^{\otimes4}$, $x_2^{\rm best}\otimes x_2^{\rm best}$, and
   $x_3^{\rm best}\otimes u_1$ as LP objectives (labels `tensor_...`). Each is
   itself a feasible product point in $P_4$, but its own $\Phi$ is small
   ($0.49176^4=0.0585$, $0.43276^2=0.1873$, etc.); the LP direction was the
   only seed role.
5. **Random seeds.** Four Gaussian objectives `c~N(0,I_2401)` and two sparse
   0/1 subset indicators of sizes 108 and 150 (`random_subset_*`). The full
   script default (not executed here) has 32 Gaussian and 4 subset starts.

## Baselines $d=1,2,3$ (pilot run: 4, 12, 12 random starts)

All three are certified feasible lower bounds. `best_phi_certified` is the
value after the affine-projection/blend certification; raw values are within
$10^{-12}$.

| $d$ | supplied baseline | best found here | seed | delta vs supplied | raw feasibility residuals of best |
|---:|---:|---:|---|---:|---|
| 1 | 0.491760 | **0.4917601403006564** | `d1_random_gauss_002` | $+1.403\times10^{-7}$ | sum $4.4\times10^{-16}$, Fourier $6.7\times10^{-16}$ (FFT $8.6\times10^{-16}$), cliquemax $1+6.7\times10^{-16}$ |
| 2 | 0.429810 | **0.4327566324773701** | `d2_random_gauss_010` | $+0.0029466325$ | sum $1.8\times10^{-15}$, Fourier $1.1\times10^{-14}$ (FFT $1.6\times10^{-14}$), cliquemax $1+2.2\times10^{-15}$ |
| 3 | 0.357178 | **0.3742609274512707** | `d3_random_gauss_001` | $+0.0170829275$ | sum $7.1\times10^{-15}$, Fourier $2.1\times10^{-13}$ (FFT $2.2\times10^{-13}$), cliquemax $1+2.2\times10^{-16}$ |

Conclusions from the baseline check:

* $d=1$ reproduces the supplied `0.491760` (it is the 6-decimal rounding of
  `0.491760140300656`).
* $d=2$ **exceeds** the supplied `0.429810` by $2.95\times10^{-3}$; this
  confirms the prior note that `.429810` was only a prior lower bound, not the
  maximum. The value `0.432756632` matches the older W20.3 FW value
  `0.432757`.
* $d=3$ **exceeds** the supplied `0.357178` by $1.71\times10^{-2}$ already in
  the pilot's 12 starts; the lead's independent `0.3747991262` is also above
  the supplied baseline. In a separate scratch exploration (not part of the
  stored JSON) a 150-start FW run with an iteration cap 20 reached
  `0.3807422816` (valid, FFT residual $<10^{-11}$, clique max 1); the chains
  were still improving at the cap. Thus `0.357178` must be treated only as an
  old lower bound.

## $d=4$ results (25 seeds x 3 phase-1 FW iterations, top-2 continuation x 3)

Solver/geometry checks before the search:

* $n=2401$, $\vartheta^4=121.15219320529195$, 624 real Fourier equalities,
  2401 $16$-clique inequalities; uniform $x_v=\vartheta^4/2401$ is strictly
  feasible with clique max $16\vartheta^4/2401=0.807318...$ and $\Phi=0.050453$.
* Code seed valid (108 points, 0 adjacent pairs, clique max 1).
* 128 admissible dual-hyperplane classes; 0 feasible scaled indicators;
  scaled clique max range $[1.059640,1.412854]$.
* All four $b=1,2$ cosine objectives are flat on the affine hull
  (high-mode fraction $<2\times10^{-15}$); see above.

Phase-1 results (all seeds, best-effort at the iteration cap; none of the
top chains is converged):

| seed | kind | $\Phi$ after 3 FW iters (raw) | initial vertex |
|---|---|---:|---:|
| `tensor_u1_pow4` | tensor lift | **0.319983563468** | 0.236025 |
| `face_cosine_prod_b3` | face cosine extra | 0.316650375163 | 0.282968 |
| `code_d4_108` | actual $C_7^4$ 108-code indicator | 0.304478736954 | 0.291210 |
| `tensor_x3best_x_u1` | tensor lift | 0.302093179935 | 0.229648 |
| `tensor_x2best_pow2` | tensor lift | 0.300685848320 | 0.216256 |
| `random_subset_108_0` | random 0/1 subset | 0.273301622225 | 0.239733 |
| `hyperplane_0123` | dual hyperplane | 0.268811332336 | 0.178851 |
| `random_subset_150_1` | random 0/1 subset | 0.268646230019 | 0.234890 |
| `hyperplane_1123` | dual hyperplane | 0.267281553305 | 0.249980 |
| `random_gauss_03` | Gaussian | 0.266819347291 | 0.219511 |
| `cosine_plane_b1` | b=1 cosine (flat obj.) | 0.265869782 | 0.191530 |
| `cosine_prod_b1` | b=1 cosine (flat obj.) | 0.264936608 | 0.189339 |
| `hyperplane_1234` | dual hyperplane | 0.264180953 | 0.249671 |
| `cosine_plane_b2` | b=2 cosine (flat obj.) | 0.263271639 | 0.190170 |
| `random_gauss_01` | Gaussian | 0.263017813 | 0.219734 |
| `random_gauss_02` | Gaussian | 0.262955994 | 0.222306 |
| `hyperplane_1235` | dual hyperplane | 0.262651235 | 0.249814 |
| `hyperplane_1213` | dual hyperplane | 0.262359429 | 0.249995 |
| `hyperplane_1503` | dual hyperplane | 0.261683056 | 0.181484 |
| `random_gauss_00` | Gaussian | 0.261580751 | 0.220206 |
| `hyperplane_1223` | dual hyperplane | 0.259779692 | 0.249643 |
| `cosine_prod_b2` | b=2 cosine (flat obj.) | 0.257433083 | 0.190192 |
| `face_cosine_plane_b3` | face cosine extra | 0.256432336 | 0.186972 |
| `hyperplane_1231` | dual hyperplane (lead normal) | 0.256261852 | 0.249382 |
| `face_cosine_coord_b3` | face cosine extra | 0.247352885 | 0.156701 |

Phase-1 distribution: min 0.247353, median 0.264181, max 0.319984.
Continuation from the top two non-converged chains (3 more FW iterations each):

| continuation, starting from the phase-1 endpoint | $\Phi$ after 3 more FW iters | history from phase-1 endpoint |
|---|---:|---|
| `tensor_u1_pow4_cont` | **0.327797200015** | 0.319983563 -> 0.324216473 -> 0.326914426 -> 0.327797200 |
| `face_cosine_prod_b3_cont` | 0.321275307991 | 0.316650375 -> 0.318733007 -> 0.320449208 -> 0.321275308 |

### Best verified $d=4$ lower bound in this run

* **Best seed:** `tensor_u1_pow4_cont` (the direction
  $u_1^{\otimes4}$, continued 3 more FW steps from its phase-1 endpoint).
* **Raw $\Phi_4$:** `0.3277972000147401`.
* **Certified feasible floor $\Phi_4$:** `0.32779720001147816` (blend weight
  $t=5.88\times10^{-12}$ with the uniform point after affine projection; the
  difference is ~$3.3\times10^{-12}$).
* **Iterate count:** phase 1 accepted 3 FW steps (4 LP calls), continuation
  accepted 3 more (3 LP calls); **not converged** at the 6-step cap.
  Phase-1 $\Phi$ history: 0.2360252718 -> 0.2878890959 -> 0.3099021477 ->
  0.3199835635; continuation: 0.3242164728 -> 0.3269144262 -> 0.3277972000.
* **Raw feasibility residuals of the best point:**
  sum residual $5.97\times10^{-13}$; real-Fourier $\ell_\infty$ residual
  $1.60\times10^{-11}$; independent FFT-Fourier $\ell_\infty$ residual
  $1.75\times10^{-11}$; clique max $1.0000000000000004$ (violation
  $4.4\times10^{-16}$); $x_{\min}=0.0$, $x_{\max}=0.6716613642$,
  $889$ entries $>10^{-8}$, $50$ entries $>1/2$, $0$ entries within $10^{-8}$
  of 1.
* **Certified floor feasibility residuals:** sum $4.26\times10^{-14}$; real
  Fourier $4.66\times10^{-15}$; FFT Fourier $1.40\times10^{-13}$; clique max
  $0.9999999999998063<1$; $x_{\min}=1.05\times10^{-13}$, $x_{\max}=0.6716613642$.
* **Runtime:** phase 1 $362.6$ s wall for 25 chains (100 LP calls);
  continuation $33.6$ s for 2 chains (6 LP calls); total $d=4$ wall
  $396.2$ s and total script wall $406.5$ s. Aggregate LP solve time summed
  over workers: $2474.9$ s. Individual chain runtimes in phase 1:
  $52$–$134$ s; `tensor_u1_pow4` $116.4$ s, its continuation $30.5$ s.

## What this says about $\Phi_4$: lower bounds only

The best d4 local lower bound found here is `0.32779720001147816`. It is
**below** the old reference `0.357178` by $0.029381$ and below the d3 best
found here ($0.374261$) by $0.046464$. All 27 recorded d4 endpoints are below
`0.357178`; the largest phase-1/continuation values are those listed above.

However:

* This is a **lower bound**, so being below $0.357178$ does **not** prove
  $\Phi_4<0.357178$ or that the true maximum declines. A lower bound can be
  low simply because the search is shallow.
* All top chains were still strictly improving when the pilot budget ended
  (`converged=False` on every phase-1 top-10 seed and both continuations).
  The d3 experience (a 12-start pilot head `0.37426`; 150 scratch starts
  reached `0.38074`) shows these FW maxima have a heavy upper tail and need
  many starts/iterations.
* Therefore the honest answer at this budget is: **no rebound toward 1 was
  observed, and no value at or above $0.357178$ was reached at d=4; the true
  $\Phi_4$ question is not settled.** Treating `.357178` as the d4 maximum
  would be unjustified: it was only an old lower/reference value, and already
  at d=3 the pilot reaches `.374261` and scratch exploration reaches `.380742`.
  No upper-bound claim is made anywhere.

Other observations useful for the campaign:

* The actual $C_7^4$ 108-code indicator is a legitimate independent set but
  its LP projection vertex starts at `0.291210` and reaches only `0.304479`
  after 3 FW steps; the tensor product direction $u_1^{\otimes4}$ was the
  strongest start in this small pilot (`0.319984`, `0.327797` after 6 steps),
  followed by the $b=3$ face cosine product (`0.316650`, `0.321275`) and the
  code seed (`0.304479`). Since the b=1,2 cosine objectives are flat on the
  affine hull, they give no special vertex (their endpoints `0.257–0.266` are
  just arbitrary LP basic vertices at this budget).
* The dual-hyperplane scaled indicators are all clique-infeasible, so the
  “dual-subspace starting candidate” cannot be used directly as a feasible
  point; only its indicator direction as an LP objective is meaningful in
  $P_d$. The closest class is $a=(1,2,3,1)$ with clique violation
  $0.05964$.
* Reproducibility: the JSON stores `x_raw` and `x_certified` for the best
  point (and the certified vectors for the top 3), together with every
  seed's history, LP call count, timing, and residuals. The pilot run wrote
  its JSON through `--pilot --out /tmp/boolfw/pilot.json`, which was copied
  verbatim to `results/booleanity_fw.json` and then annotated with the
  corrected flat-objective flags and the lower-bound interpretation fields;
  no numerical result was changed by the annotation. The script defaults are
  a larger schedule for a future full run.
