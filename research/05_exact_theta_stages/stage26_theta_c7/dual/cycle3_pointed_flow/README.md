# The origin as a geometric basepoint

Perelman's construction fixes a spacetime point $(p,t_0)$ in a Ricci flow. At backward time $\tau$ he minimizes a weighted path length from that event to each $q$ on the earlier time slice. The integrand contains both scalar curvature and squared path speed. The resulting reduced distance $\ell_p(q,\tau)$ defines a normalized volume

$$\widetilde V_p(\tau)=(4\pi\tau)^{-d/2}\int e^{-\ell_p(q,\tau)}\,d\mu_{g(t_0-\tau)}(q).$$

This volume is nonincreasing as backward time grows. This was one of the tools used to establish geometric control in the Ricci-flow program for three-manifolds. The marked point specifies where to measure geometry. In a heptagon packing, a common translation can similarly place any chosen codeword at the origin. Changing that choice preserves cardinality and can change its local environment. The ordinary flat torus has zero Ricci curvature and is stationary under Ricci flow. Its ambient reduced volume cannot distinguish two packings in that torus. [Perelman, sections 6–7](https://arxiv.org/abs/math/0211159) · [Prior lab's curvature and entropy blackboard](../../../../01_spectral_and_upper_atlas/c7_frontier_v2/seminar4/field_fluid_sem4_r1.md)

## A monotone that sees the packing at every marked point

Let $C\subset\mathbb Z_7^n$ be a physical code and $f=1_C$. Let $P$ be the product of a symmetric, stochastic, nearest-neighbor kernel on the circle. Start a walk at the marked word $p$. The naive return $u_t(p)=(P^t f)(p)$ measures the probability of landing on the code after $t$ steps. It can increase with scale. For $C=\{0,2,4\}$, the walk with probabilities $(1/4,1/2,1/4)$ at offsets $(-1,0,1)$ returns to the code from zero with probability $107/256$ at time five and $1717/4096$ at time six. The latter is larger by $5/4096$.

There is a basepoint monotone on the same packing. For a fixed horizon $T$ define

$$V_{p,T}(s)=\big(P^{T-s}[(P^s f)^2]\big)(p),\qquad 0\le s\le T.$$

At every basepoint, $V_{p,T}(s)$ is nonincreasing in $s$. Its one-step loss is the expected local variance

$$V_{p,T}(s)-V_{p,T}(s+1)=P^{T-s-1}\big(P(u_s^2)-(Pu_s)^2\big)(p)\ \ge0.$$

The proof uses conditional Jensen at each position reached by the walk. The endpoints are $P^Tf(p)$ and $(P^Tf(p))^2$. Product codes, product kernels and product basepoints give exactly $V_{(p,q),T}^{C\times D}(s)=V_{p,T}^C(s)V_{q,T}^D(s)$. The intermediate values depend on pairs of codewords reached from local neighborhoods. Choosing $p$ from the code supplies a third marked word. This is a discrete forward/backward heat identity. Its time variable counts smoothing steps inside one power of the graph. The block length $n$ is a separate variable. [Exact rational tests](check_heat.py)

## What the averaged return proves

Average $u_t(p)$ over a uniform codeword to obtain $R_C(t)=\langle f,P^t f\rangle/|C|$. If $P$ is positive semidefinite, the spectral theorem makes this nonincreasing in $t$. For the kernel proportional to $I+aA(C_7)$, take $a=1/(2\cos(\pi/7))$. It is a stochastic positive semidefinite kernel after dividing by $1+2a$. At time one, distinct independent codewords cannot communicate through its support, giving

$$R_C(1)=(1+2a)^{-n}=(\vartheta(C_7)/7)^n,\qquad R_C(\infty)=|C|/7^n.$$

Thus monotonicity alone recovers Lovász's bound. For example, a new proof that for some $\epsilon>0$ a time $T(n)$ satisfies $R_C(T(n))\le e^{-\epsilon n}R_C(1)$ for every physical code and all sufficiently large $n$ would give $\Theta(C_7)\le e^{-\epsilon}\vartheta(C_7)$. The missing step is a geometric argument forcing loss proportional to block length in the logarithm. The nonnegative one-step variance identity itself gives no such estimate.

The pentagon tests the equality side. Use the corresponding pentagon kernel and the five words $(j,2j)$ in two coordinates. These attain the Lovász bound exactly. The averaged return after one step already equals its equilibrium value $1/5$. In the spectral decomposition every remaining nonconstant term is nonnegative, hence one application of $P$ annihilates every nonconstant component of the indicator. Thus $Pf$ is identically $1/5$ at every ambient basepoint, and all later pointed variance losses vanish. In the heptagon, the irrationality of every positive power of $\vartheta(C_7)$ rules out identical finite attainment, by its larger-modulus algebraic conjugate. A positive finite loss can still have vanishing per-coordinate logarithm along a sequence of powers. [Algebraic distinction](../../primal/cycle3_fibonacci/README.md)

One exact control narrows the next experiment. Reflecting the first coordinate exchanges the two handedness components of optimal square packings. Any of these isotropic heat profiles about a correspondingly reflected basepoint remains identical at every scale. A potentially discriminating rooted quantity would compare the relative orientations or matching cycles of neighboring sections in the same packing. The loss estimate for arbitrary large powers is open. [Geodesic motion and handedness](../cycle3_deformation/README.md) · [Matching cycles with positive slack](../cycle3_box_gluing/SLACK_HOLONOMY.md)

There is a concrete orientation-sensitive observable. At each marked word of an optimal integer square packing count the neighbors at $\pm(1,2)$ and subtract the count at $\pm(1,-2)$. All nonzero signs agree within that packing, at least seven of its ten roots have nonzero sign, and the sign distinguishes its two possible path components. This has been verified for every one of the 9,800 marked optimal square packings. It is a finite invariant of pointed packing geometry. [Exact sign, vacancy and path-component tests](../cycle3_deformation/check_slides.py)

The occupied-cell entropy profile gives another monotone that adds exactly on product codes. A puncturing argument forces at least $n|C|$ unordered private-coordinate pairs on every exact heptagon optimizer. A feedback concatenation distinguishes that unweighted necessity from sampling via common suffix cliques or heat kernels, including a pentagon control that stays exactly optimal in every even dimension. [Entropy identities, constructive obstructions and exact checks](ENTROPY_AND_PRIVATE_PAIRS.md)
