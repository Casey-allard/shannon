# What the decoder knows about the noise

[Bulk sign](BULK_SIGN.md) chooses a label for each input word.
[G216](../G216.md#review) challenged the need for any particular
choice. Here the sign is fixed **inside each output cube**. The
decoder knows both the input and the particular corner that arrived.
[G217](../G217.md#review) challenged the separation of the other two
observers. We give one observer both words and all other information
except the hidden bits and their noisy outputs.

## Experiment on every separated packing

Use [oriented triples](ORIENTED_TRIPLES.md) notation and write
$S=(F_++F_-)/2=T(V_{xy}+V_{yz}+V_{zx})/3$.
Start with three iid uniform messages from the **same** length n
packing C of size M. In the noisy version add independent fair
bits to every letter of each message modulo seven. In the clean
version use the letters directly. Draw a fair orientation at each
site independently. Reweight the whole experiment by the product
of the corresponding F entries at the three resulting letters,
then divide by its expectation Z. The tilt defines a test
distribution. It does not change which input pairs are confusable.

Fix any k sites J. Hide either

* the first message's k noise bits and the resulting first outputs
  at J in the noisy version, or
* the k orientations in either version.

Reveal everything else, including the original three messages.
For the optimal guess of the parity, twice its success probability
minus one is bounded above by
$$
 \boxed{Z^{-1}(T^n/M)^{3/2} c^k},\qquad Z\ge1,
 \qquad c=\begin{cases}.529&\text{noise},\\ .657&\text{orientation}.\end{cases}
$$
For guessing the entire hidden vector, success is at most
$Z^{-1}(T^n/M)^{3/2}((1+c)/2)^k$. For this last bound expand
the product of the posterior maxima, or average the parity bounds
over all subsets. An observer may use any joint decision rule.
The set J is prescribed. The exponent need not survive a choice
of J from all the revealed words.

## Why no choice of translations is needed

At fixed z the slice $S(\cdot,\cdot,z)$ is PSD. Represent V by
unit vectors $v_j$ and let h be the common handle scaled to
$\langle h,v_j\rangle=1$, $\|h\|^2=T$. Up to the positive
factor T/3 the form on $w=\sum a_i v_i$ is
$$
 \|w\|^2+2\langle w,h\rangle\langle w,v_z\rangle
 \ge(2-\sqrt T)\|w\|^2.
$$
The two-vector symmetric cross term has least eigenvalue
$1-\sqrt T$. Products of slices remain PSD. By symmetry the
Hessian of $p\mapsto S^{\otimes n}(p,p,p)$ on nonnegative
vectors is a nonnegative combination of those slices. Average p
over translations and use convexity. For any probability law the
value is at least the uniform value one, proving the assertion
for the common law of the three output strings. This reasoning
uses independent randomized orientations.

## Joint prediction certificate

For a fixed visible record, sum the unnormalized likelihood over
hidden bits with their parity sign and take absolute value.
Summing these absolute values gives Z times the optimal bias.
The hidden variables factor given the record. Thus on each marked
site one needs the nonnegative kernel
$$
 H_e(x,y,z)=|F_+(x,y,z)-F_+(x+1,y,z)|/2
 \quad\text{or}\quad
 H_o=|F_+-F_-|/2.
$$
For negative orientation in the first case reflect all letters
and shift the reflected first letter by minus one. At unmarked
sites keep F. All still-random translations and visible signs can
be fixed before the estimate and averaged afterwards.

The [rational certificate](../checks/decoder_parity.py) contains
the two majorants. In each table divide by a million. Read the
first entry as c and the next pairs as cosine and sine coefficients
at $i(y-x)+j(z-x)$ in the displayed frequency order in the checker,
angles in units of $2\pi/7$. They were found by minimizing the
constant coefficient subject to pointwise majorization. Only
feasibility is claimed. The checker verifies all 49 differences,
with slack above $1/2000$, using rational intervals for the cubic
and sine values. The majorants are therefore nonnegative. In the
normalized Fourier tensor of oriented triples the constant is c,
the pair entries have modulus below c/3 and the resonances below
c/2. The same symmetric absolute tensor argument there with
resonance coefficient $1/2$ bounds the trilinear norm by c.
Translations change only phases. The coefficientwise absolute
bound tensorizes for mixed factors (unmarked cost one). Each
uniformly averaged message feature has norm $(T^n/M)^{1/2}$
by separation, also after any fixed string of shifts. This
proves the displayed result, bypassing a factorization of the
observer's decision.

The slice proof also works for the symmetrized pentagon kernel,
as $\sqrt5<4$. Its two orientations coincide. The numerical
majorants are heptagon specific, with no claim for W32.3 or G27.

## What would change capacity

A family with $Z\,\mathrm{bias}\ge c^k e^{\epsilon n}$ forced
on every candidate code would give an upper bound
$T e^{-2\epsilon/3}$. The [shared-parent calculation](SHARED_PARENTS.md)
rules out that route using these two tests alone, even with joint
observation. It also identifies a broader class of tests which
must be checked for the same failure.
