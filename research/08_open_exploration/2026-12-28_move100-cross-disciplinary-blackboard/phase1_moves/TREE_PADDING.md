# Half the first-order cost for arbitrary optimal bodies

Set $R=\log\Theta(C_7)$, $b=\log(7/3)$, and use the attainable
log rate $A(s)$ at Fourier bias exponent s from [Priority](PRIORITY.md).
Then
$$
 0\le\limsup_{s\downarrow0}\frac{R-A(s)}s
 \le\frac{R-b}{b}\le .415396 .
$$
This halves the guaranteed first-order loss. It does not identify
the actual derivative. If a converse gives
$A(s)\le\log T-cs$ on a sequence tending to zero for any
$c>(\log T-b)/b$, then $\Theta<T$. The old threshold was twice this.

[Variable padding](VARIABLE_PADDING.md) used the finite spectrum of
one five-letter block. Instead of assuming uniform control as the
block grows, use [Last block](LAST_BLOCK.md) inside each proposal,
before the fresh permutation. The tree can have large peaks. Its
last active level makes their contribution small after averaging.

## More generally

Take any fixed nonempty separated seed S in k letters with closed
neighborhood fraction $v_0<1$, log rate $r=(\log |S|)/k$ and
$\lambda=-(\log v_0)/k$. Then
$$
 \limsup_{s\downarrow0}(R-A(s))/s
 \le (R-r-\lambda)/\lambda.                                  \tag{1}
$$
[Priority](PRIORITY.md) gives $r+\lambda\le R$. A singleton gives
the headline. One may infimize (1) over all seeds **after** taking
the limsup. No uniformity in seed length is required.

Fix $0<\epsilon<1$, then a sufficiently small constant p. Use
$m^2$ body letters and $h=k\lceil pm^2/(k(1-p))\rceil$ seed letters,
$n=m^2+h$, $p_n=h/n=p+O(1/n)$. In each independent placement use
$S^{h/k}$ times the following independent random tree. Take m levels
with the same separated m-letter code of size $a_m=\exp(Rm-o(m))$,
translated independently and uniformly at every parent. Leaves
separate at the first branch disagreement. Any unbounded sequence
of block lengths achieving R suffices. Block by the product seed
neighborhood times the entire body, so $v=v_0^{h/k}$.
Permute all coordinates and translate as in Variable padding, with
$L=\lceil1/v\rceil=\exp(\lambda pn+O(1))$ rounds.

## Permuted second moments

Write $z=\log(1/p)$, $d=(1-\epsilon)\lambda p/z$.
For either the placement probability density or the normalized
blocking cylinder before the final translation, we have uniformly
$$
 \mathbb E|\widehat f(k')|^2\le
 e^{o(n)}B(k'),\qquad B(k')=\exp[-z\min(w(k'),dn)] .
$$
For the cylinder the support must fall inside h positions, probability
at most $p_n^{w(k')}$. For the placement, condition on the permutation.
If the last nonzero body block is j, the squared coefficient in
expectation is at most $a_m^{-(j-1)}$. Indeed later normalized sums
are one and the $a_m^{j-1}$ parent contributions, conditional on
earlier translations, have independent mean-zero phases at block j.
Seed coefficients have modulus at most one. For $y=jm/n$, the
probability of this last block is at most $(p_n+y)^{w(k')}$ by
sampling support without replacement. Include j zero at cost one.
With $u=\min(w(k'),dn)$ each of the $m+1$ contributions is at most
$$
 e^{-Ryn+o(n)} (p_n+y)^u
 \le e^{-Ryn+o(n)}p_n^u e^{uy/p_n}\le e^{o(n)}p^u
$$
since $d/p<R$ eventually. Errors are uniform in j and frequency,
with p fixed. This step does not need any rate of convergence to R.

## The mask and the correction

Let $D(x)=H(x)+x\log6$ as in Variable padding. For small p,
$$
 D'(d)>z,\qquad zd<\lambda p,\qquad
 D(d)<(\lambda p+zd)/2 .
$$
Indeed $D'(d)-z=\log(6p(1-d)/d)$ tends to infinity and
$D(d)/(\lambda p)\to1-\epsilon$.

There is one necessary change to the [mask proof](VARIABLE_PADDING.md#the-changing-mask).
The coarse Azuma bound on mask coefficients outside zero is still
$n/\sqrt L$. In (2) there, sum the low-weight terms $j\ne k'$
**with their weights**. Their contribution before stopping is at most
$$
 e^{-\lambda pn+o(n)}
 \sum_{w(j)\le dn}B(j)
 \le e^{n(D(d)-zd-\lambda p)+o(n)}\le e^{-zdn+o(n)}
$$
by monotonicity and $D(d)<\lambda p$. The unweighted count need
not suffice. The diagonal term uses the permuted estimate and the
high terms use Parseval. Thus the conditional variance is at most
$e^{o(n)}B(k')$. The fresh tree randomness is independent of the
past and of the translation producing character orthogonality.
The stopped Freedman proof goes through with deterministic
subexponential factors in place of polynomials because
$L\min B$ grows exponentially. The initial uniform code law has
off-zero coefficients at most $e^{o(n)}\sqrt{B(k')/L}$ and the
retained count is $(1-e^{-1}+o(1))L |S|^{h/k}a_m^m$.

The low projection has sup exponent at most
$D(d)-(\lambda p+zd)/2<0$. The residual after multiplying the density
by one minus that projection has exponent at most
$D(d)-\lambda p-zd<-(\lambda p+zd)/2$ by the same two square sums.
Thinning contributes negligible noise since the log rate
$(1-p)R+p(r+\lambda)$ exceeds $\lambda p+zd$ for small p. Hence
$$
 A((1-\epsilon/2)\lambda p)\ge (1-p)R+p(r+\lambda).
$$
Set $p=s/((1-\epsilon/2)\lambda)$ for every sufficiently small s,
take limsup, then send epsilon to zero. This proves (1).

## The obstruction is on real codes too

For singleton padding, any output supported on L placements has a
placement carrying at least $1/L$ of its probability, even if the
coordinates, bodies and weights were chosen adaptively. On the h
coordinates frozen by that placement, the marginal has an atom of
at least $1/L$. Fourier inversion at this atom implies
$$
 \beta\ge (1/L-7^{-h})/(1-7^{-h}).
$$
Thus $s\le bp$ at the stated placement count. And a separated subset
of those placements has size at most $L A_{n-h}$ by partitioning
according to a containing placement. Its log rate is at most
$R-(R-b)p+o(1)$. This proves sharpness to first order within that
class even allowing arbitrary postprocessing on its support.
It is stronger than a failure of a particular triangle inequality.
It does not control arbitrary codes, larger placement counts or
non-singleton seeds.

For the pentagon replace b by $\log(5/3)$ and 6 in D by 4.
The translated tree works with keyed optimal bodies as well.
No multiplicative functional, W32.3 inference or Schläfli bound is
used. The first-order result concerns separated indicators, with
no random maximality assumption.

For iid singleton-padded placements under this exact priority rule,
even arbitrarily many proposals do not escape. After
$J=\lceil 3n/v\rceil$ proposals the expected number of uncovered
ambient words is $7^n(1-v)^J\le7^n e^{-3n}=o(1)$.
Thus with high probability only the first J can contribute at all.
Since $\log J=bpn+o(n)$ the same atom and size bounds apply.
The covering estimate is independent of the body, but it uses the
whole cylinders, including those from rejected proposals.

[Noisy labels](NOISY_LABELS.md) limits the general seed bound under
theta equality and tests varying padding inside one placement.
