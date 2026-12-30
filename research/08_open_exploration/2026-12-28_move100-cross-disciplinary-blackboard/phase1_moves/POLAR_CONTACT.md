# What four real coordinates measure

[Polar](POLAR.md) ruled out a stationary rank-four Gram matrix with the required zeros. Drop the assumption that the **constant** component has to be drawn. With $\omega=e^{2\pi i/7}$ and $\lambda_j(t)=1+2t\cos(2\pi j/7)$ put
$$
 v_a=(\sqrt{2\lambda_1(u)/7}\,\omega^a,\sqrt{2\lambda_2(u)/7}\,\omega^{2a})\in\mathbb C^2 .
$$
By Fourier inversion, since $\lambda_3(u)=0$,
$$
 1/T+\Re\langle v_a,v_b\rangle=\begin{cases}
 1&a=b,\\ u&a-b=\pm1,\\0&\text{otherwise}.
 \end{cases}
$$
The phases wind once and twice on a torus of squared radius $1-1/T$. The offset belongs **inside** the product over notes. The full Gram still has rank five. For an independent code the product matrix is the identity, so a uniform code has energy $1/M$. Its constant contribution is $T^{-n}$ and the other terms are nonnegative squares. This recovers the theta bound.

## Where the picture changes

For $u<t<1$, the third harmonic turns negative. In the expansion
$$
 E_t(P)=7^{-n}\sum_{j\in\mathbb Z_7^n}|\mathbb E_P\omega^{j\cdot X}|^2\prod_i\lambda_{j_i}(t)
$$
the sign is the parity of the number of $\pm3$ modes. This is a signed measurement. It cannot be implemented by changing the two radii. The following test asks whether an interior setting is required by [the common measure](COMMON_TILT.md).

Fix any $t<1$ in its support. For any sequence with $B\to R$ sample a confusable ordered pair x,y with probability proportional to $P(x)P(y)t^{|D|}$, where D is the set of differences. Complete D to S by including every other site independently with probability t. Write $\mu_t$ for iid Bernoulli t and $\rho=t^2/(u h(t)^2)$. The completed law L satisfies
$$
 L(S)=\mu_t(S)Z_S/E_t,\qquad
 \sum_S L(S)^2/\mu_\rho(S)=h(t)^{2n}\|Z\|_2^2/E_t^2=e^{o(n)}.
$$
Indeed $\mu_t^2/\mu_\rho=h(t)^{2n}\mu$ pointwise, and the exponent is $2n(A_t-B)$.

Consequently for any prescribed sequence of site sets J, $|S\cap J|=\rho|J|+o(n)$ in probability by Cauchy–Schwarz and exponential binomial tails at every fixed linear tolerance. Conditional binomial concentration then gives
$$
 |D\cap J|=a|J|+o(n),\qquad a=(\rho-t)/(1-t).
$$
This holds for prescribed J, without simultaneous control over an adaptive choice. Relative entropy to $\mu_\rho$ is $o(n)$ by Jensen, so $H(S)=nH_b(\rho)+o(n)$ by the mean count. Subtracting the conditional entropy of completion gives
$$
 H(D)\ge n[H_b(\rho)-(1-a)H_b(t)]-o(n).
$$
Here $H_b$ is binary entropy. The bracket is positive for interior t by strict concavity since $\rho=a+(1-a)t$. At u the change count is sublinear.

An interior contact also forces $U_q<U_2$ for every fixed $q>2$. Otherwise a q-optimal sequence is B-optimal by norm monotonicity. Hölder gives $E_t\le\|Z\|_q\|d\mu_t/d\mu\|_{q/(q-1)}$. The second factor has per-site base strictly below $h(t)$ by strict norm monotonicity on the nonconstant one-site likelihood. This contradicts contact. Thus proving an interior contact would certify strict capacity via a fixed larger moment. We have not proved one exists. In particular the pentagon equality control allows only u.

## Testing three, four, five and eight directions

On one note harmonics 4,5,6 are conjugates of 3,2,1. Harmonic 7 is constant and 8 repeats 1. On two notes p=(x,y), instead use the phase of $x+jy$ for each residue j and the phase of y. Keep the full seven-bin histogram in each direction, more information than one mean complex amplitude. For distinct p and q exactly one direction agrees, since their difference has one perpendicular line. Thus for any probability law the sum of the eight projected masses at the bins of p is $1+7P(p)$. Omit any direction and the uniform law on its zero line looks uniform in every remaining direction, just like the full plane.

Even doing this for **every** pair of sites misses the code constraint. Compare the two uniform sets over all x,y modulo seven
$$
 (x,y,2x+2y,2x-2y),\qquad (x,y,x+y,x+2y).
$$
Every pair of columns in either set is invertible, giving exactly the same two-site data. In the first, a nonzero input difference in the small square gives a sum or difference of absolute value one or two, which doubles to a separating gap. In the second, input difference (1,0) survives as (1,0,1,1). [Enumeration](../checks/polar_contact.py) gives 49 versus 245 confusable ordered pairs including diagonals. Products preserve all two-site data while the collision ratio grows as $5^m$ on m blocks. These examples lie below target rate. They disprove recovery of general collision counts from those observations, leaving rate-specific arguments open.
