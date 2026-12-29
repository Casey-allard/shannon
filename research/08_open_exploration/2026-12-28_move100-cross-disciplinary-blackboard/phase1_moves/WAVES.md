# Seven shifts and four moving coordinates

[Play two melodies](../checks/waves.html) · [Reproduce the checks](../checks/waves.py) · [Five-note precedent](MELODY.md) · [Lovász's graph representation](https://people.orie.cornell.edu/miketodd/orie6327/lovshannon.pdf)

Casey's question about waves, octaves and rotational slack suggests using phase as the graph coordinate. B108 tried to compress one ending of a fixed linear phrase. Here the pair test applies to every melody, including nonlinear compositions. We damp the two moving harmonics at different rates and control the log rate of an actual family in both directions.

## A waveform and a dimension theorem

Take $u=1/(2\cos(\pi/7))$, $T=7/(1+2u)$ and $p_j=(1+2u\cos(2\pi j/7))/7$. Thus $p_3=p_4=0$. Use the real wave
$$
 w(t)=\sqrt{2p_0}\cos(14\pi t)+2\sqrt{p_1}\cos(2\pi t)+2\sqrt{p_2}\cos(4\pi t).
$$
The seventh harmonic is invariant under every allowed shift $a/7$. In the fundamental plane a shift rotates through $2\pi a/7$ and in the octave plane it rotates twice as far. Orthogonality over one period and Fourier inversion give
$$
 \int_0^1 w(t)w(t+d/7)\,dt=p_0+2p_1\cos(2\pi d/7)+2p_2\cos(4\pi d/7)
 =K(d)=\mathbf1_{d=0}+u\mathbf1_{d=\pm1}
$$
on residues. Pythagoras adds the three powers to one. Multiplying these correlations over successive notes gives zero precisely for a distinguishable pair. Concatenating audio alone would average correlations. The product test is essential. A pitch guide and playback envelope are listening aids only.

**Rigidity.** Let seven real unit vectors be orthogonal at separations two and three and admit a unit handle with squared projections at least $1/T$. Orient them to make projections positive. Their Gram is necessarily $K$, of rank five, and their centered span has dimension **four**.

Indeed their sum has squared length at least $49/T$. Average the Gram over cyclic shifts. The result has diagonal one and common edge value $v$. Its frequency-three eigenvalue forces $v\le u$. Hence the sum has squared length $7(1+2v)\le49/T$. Equality forces all projections equal and the mean parallel to the handle. Frequency three has zero quadratic form in every summand of the average by positivity. Thus the original Gram kills the complex frequency-three vector. In row $a$ this gives $1+e_{a-1}\exp(-6\pi i/7)+e_a\exp(6\pi i/7)=0$ where $e_a$ is the forward edge weight. Imaginary and real parts give both weights equal to $u$. The nonzero modes are $0,\pm1,\pm2$. Centering removes exactly mode zero. This conclusion concerns the optimal single-note representation.

## Angular response of a whole code

For a separated family $C$ of $M$ melodies of length $n$, put $b_j=p_j/p_0$, $k\in\{0,\pm1,\pm2\}^n$, $E_k=\sum k_i^2$ and $f(k)=M^{-1}\sum_{x\in C}\exp(2\pi i k\cdot x/7)$. Define
$$
 Z(s)=\sum_k |f(k)|^2\Big(\prod_i b_{k_i}\Big)e^{-s E_k},\qquad
 R(s)=-\frac1n\frac{d}{ds}\log Z(s).
$$
The octave costs four times the fundamental in the squared angular derivative. Form the torus wave with coefficients $f(k)\sqrt{\prod b_{k_i}}e^{-sE_k/2}$ on $\exp(i k\cdot\phi)$. By Parseval, $R$ is its integrated squared gradient divided by $n$ times its integrated squared amplitude. This measures angular variation without assuming a mechanical torque.

Expanding the product leaves only identical pairs, so $Z(0)=T^n/M$. The constant term gives $Z(\infty)=1$. Normalizing the summands makes $R$ mean energy per note, with derivative $-\operatorname{Var}(E_k)/n$. Thus the log deficit per note is exactly
$$
 g_C=\log T-\log(M)/n=\int_0^\infty R(s)\,ds.
$$
For every $s,\ell>0$, writing $r=R(s)$,
$$
 sr\le g_C\le s(R(0)-r)+\ell r+\log(1+2b_1 e^{-\ell}+2b_2 e^{-4\ell}). \tag{1}
$$
The lower estimate follows from monotonicity. For the upper estimate, the integral up to $s$ is at most $sR(0)$. For the rest use the normalized summands at $s$ as a probability law. Its relative entropy against the product law proportional to $\prod b_{k_i} e^{-\ell E_k}$ is nonnegative. Dropping the expected $\log|f(k)|^2\le0$ gives $\log Z(s)/n\le(\ell-s)r+\log(1+2b_1e^{-\ell}+2b_2e^{-4\ell})$.

**Exact decision.** Strictness is equivalent to some fixed $s>0$ giving a uniform positive lower bound on $R(s)$ over all separated codes. A bound $R(s)\ge c$ gives capacity at most $Te^{-sc}$. Conversely if the log gap is $\delta>0$, choose $4s<\delta/3$ and then $\ell>s$ making the logarithm in (1) below $\delta/3$. Since $R(0)\le4$, this forces $R(s)\ge\delta/(3\ell)$. For equality it suffices to construct codes with $s\downarrow0$ and $R(s)\to0$, taking $\ell$ large after the limit. Repeating a code preserves $R$ and its rate.

## Computing the endpoint and testing the premise

For note $h$ put $A_d=M^{-1}\sum_{x,y}\prod_{j\ne h}K(x_j-y_j)$ summing over pairs at circular distance $d$ on $h$. Separation gives $A_0=1,A_1=0$. Expanding the other coordinates, the marginal probability of mode $k$ at $s=0$ is
$$
 p_k(1+A_2\cos(4\pi k/7)+A_3\cos(6\pi k/7)).
$$
Thus only pairs with a unique separating note affect the endpoint beyond the diagonal. Nonnegativity at mode one gives $A_3\le1/\cos(\pi/7)$. Writing $c_j=\cos(2\pi j/7)$, the contribution to mean energy is
$$
 2p_1+8p_2+(2p_1 c_2+8p_2 c_4)A_2+(2p_1 c_3+8p_2 c_6)A_3.
$$
The first coefficient of a contact is negative, the second positive. In particular the endpoint is bounded above by $2p_1+8p_2+(2p_1c_3+8p_2c_6)/\cos(\pi/7)$, about 1.4562, even before damping. For sign checks use $0.90096<q=\cos(\pi/7)<0.90098$ from the largest root of $8q^3-4q^2-4q+1$, with $c_3=-q$, $c_6=2q^2-1$.

On the pentagon take $m$ pairs $(x_i,2x_i)$ with $\sum_i x_i=0$ modulo five. There are $5^{m-1}$ separated words, approaching the known optimum per note. Now $b=b_1=(\sqrt5-1)/2$, with modes $0,\pm1$. The surviving pairs of frequencies $(a_i,c_i)$ have $a_i+2c_i$ constant across all pairs. Zero has only the zero lift. Each nonzero constant has one lift of energy one and one of energy two by enumeration. Thus
$$
 Z(s)=1+4(be^{-s}+b^2e^{-2s})^m.
$$
Using $b+b^2=1$ gives $R(0)=2(b+2b^2)/5>0$ while every fixed $s>0$ gives $R(s)\to0$. My first count omitted the energy-two lifts. Independent review caught this and sharpened (1) by retaining $-sr$. A nonlinear keyed perfect pentagon code has $Z(0)=1$ and hence $R\equiv0$. The argument uses cyclic kernels with this spectrum and makes no assertion about W32.3 or the Haemers graph.

## The playable family

Take Champagne's [pinned sets and 18 terminal patterns](EXTERNAL.md) with all three private trees replaced by single forward leaves. For each pattern take the Cartesian product of its three five-note sets. The checker compares actual letter differences within each set and checks all 153 pattern pairs have some position with completely separated sets. The union has 49,496,015 words versus $367^3=49,430,863$ for independent repetition. Its rate is about 3.258152, below the audited lower bound. The player uses mixed-radix indexing and stores only the sets and patterns.

**Open step.** Either construct higher-order melodies with vanishing response at shrinking damping, or force a positive response with damping independent of length. The dimension theorem and identity alone give neither. Replacing any resonance by a listening cue outside the phase model would change the problem.

## A crossing on actual heptagon words

The family with **more** messages has **higher** response at $e^{-s}=1,19/20$ and **lower** response at $e^{-s}=4/5$ than three independent copies of the 367-word set $N\cup A\cup D$. Thus even the ordering at one positive damping can mislead. The integrated response per note drops by exactly $\log(49496015/49430863)/15$.

The [checker](../checks/waves.py) evaluates both $Z$ and $-Z'$ up to the same positive scale. The factor for distance $d$ is $1+2b_1z\cos(2\pi d/7)+2b_2z^4\cos(4\pi d/7)$ with $z=e^{-s}$. Apply $z\partial_z$ by the product rule. Count five-note distances by set pair, then multiply over three phrases and sum over ordered patterns. All three signs use exact cubic arithmetic and rational root isolation. See [G94](../G94.md#four-dimensional-closure-for-one-input-note) for a second way to measure the slack when substituting entire phrases for notes.
