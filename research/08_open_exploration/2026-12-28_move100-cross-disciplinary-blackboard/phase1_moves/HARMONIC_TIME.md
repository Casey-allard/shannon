# A rotating fractal with an exact decoding deadline

[Interactive experiment](../checks/harmonic_time.html). The [temporal study](../../2026-12-18_complex-riemannian-lens/seats/temporal.md) used a transfer matrix. Here an infinite word is a single point. The difference from [F19-C2](../../2026-12-18_pan-math-synthesis/wave1/LEDGER.md#f19-c2--stationary-zero-error-sources-collapse-to-alphag) is that we permit decoding after more frames, without requiring every one-frame projection to separate.

## The geometric measurement

Put $\omega=e^{2\pi i/7}$ and fix any angle $\phi$. For frames indexed from zero write
$$
 z_t(x)=\sum_{j\ge0} 7^{-j}e^{ij\phi}\omega^{x_{t+j}}.
$$
The first digit is the unique nearest seventh root since the remaining radius is at most $1/6$. Subtract the root and multiply by $7e^{-i\phi}$ to move forward. This reconstructs an exact address from an exact point. Each step multiplies measurement error by seven. The dimension alone forgets the address.

For **every** angle, two normalized tails at t have distance at most $2\sin(\pi/7)+1/3<1.21$ for confusable letters and at least $2\sin(2\pi/7)-1/3>1.22$ for distinguishable letters. Thus 1.215 is an exact separator. For finite words use zero continuation in the complex sum. These are direct chord bounds. For instance $\sin(\pi/7)<0.434$ and $\sin(2\pi/7)>0.781$ by the alternating Taylor bounds through powers five and seven respectively with $3.14159<\pi<3.14160$.

If the first differing digit is at j, distance between initial points is between $(2\sin(\pi/7)-1/3)7^{-j}$ and $(2+1/3)7^{-j}$. This proves uniform bi-Lipschitz equivalence to the prefix metric, including for an irrational angle. A second harmonic can be added as a second complex coordinate with twice the phases. It preserves the same dimension because the first coordinate supplies the lower bound and both obey the upper bound.

## Exact dimension with timely recovery

For a compact stream set F require that whenever two streams differ within the first n digits, some t before $n+d(n)$ has tail distance above 1.215, with $d(n)\ge0$ an integer and $d(n)=o(n)$. This is exactly worst-case prefix recovery by that deadline for the channel returning either digit x or $x+1\bmod7$. Indeed common observations are possible independently in each frame precisely for confusable letters.

Writing $A_n=\alpha(C_7^{\boxtimes n})$, we have
$$
 \boxed{\max_F \dim_H z_0(F)=\log_7\Theta(C_7).}
$$
Take one continuation per n-prefix. Truncating to the deadline gives a code, hence at most $A_{n+d(n)}$ prefixes. The diameter bound proves the upper bound even for upper box dimension. Conversely concatenate independently chosen maximum codes of lengths $1,2,3,\dots$. Finish the block containing digit n to decode. Delay is $O(\sqrt n)$. Uniform independent block choices give any n-cylinder mass at most the reciprocal of the product of the completed block sizes, which is $\Theta(C_7)^{-n+o(n)}$ by convergence of the rates. Balls below a constant times $7^{-n}$ lie in n-cylinders. Summing this mass bound over any fine cover gives the Hausdorff lower bound. The maximizing set need not be stationary. This existence proof uses unknown optimal block codes.

## Removing the deadline gives a false answer

Reserve positions $2^j$, $j\ge1$, counting positions from one. At the other positions send arbitrary digits. In consecutive pairs of reserved positions send the successive data digits encoded by distinct pairs from $\{0,2,4\}^2$. The ith data digit is available before its first check. Every distinct pair eventually separates. Yet the free digits have density one, and the uniform law gives dimension one by the same mass estimate. This family cannot satisfy a sublinear deadline.

For deadlines $m=\lceil\lambda n\rceil$ with fixed $\lambda\ge1$ there is a second upper bound. In the suffixes after each n-prefix, keep the intersection with a best translate of a maximum $(m-n)$-code. A fraction at least $A_{m-n}/7^{m-n}$ survives in each fiber. Different prefixes separate by the deadline. Thus the total number of m-prefixes is at most $A_m7^{m-n}/A_{m-n}$, with $A_0=1$. The upper box dimension is at most $1-(1-\log_7\Theta)/\lambda$ since successive m differ by bounded amounts. This excludes dimension one for any fixed linear delay.

## A dimension that detects overlap

For any nonempty n-block alphabet W let F repeat arbitrary blocks from W. Let B be the set of ordered pairs of streams of F that stay confusable at every frame, diagonal included. In the product metric the dimensions are $\dim F=\log_7|W|/n$ and $\dim B=\log_7 N_W/n$, where $N_W$ counts ordered confusable word pairs. This follows from uniform block measures and equal-scale covers. Therefore
$$
 2\dim F-\dim B=-n^{-1}\log_7 E_1(U_W)\le\log_7\Theta(C_7).
$$
The reciprocal collision bound follows by merging as in [G178](../G178.md). The two [four-note sets](POLAR_CONTACT.md) both give dimension one half. The B dimension differs by $\log_7(5)/4$. The [exact extraction check](RESET_COST.md#exact-test-on-the-two-four-note-phase-laws) shows why the collision bound alone can be loose. The rotation does not change the dimensions. To attain theta one needs a construction with full message dimension and no exponential excess of confusable pairs at the target rate.
