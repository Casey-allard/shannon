# Rare markers and a finite threshold for the heptagon

[G125](../G125.md#adjudication) proposed examining rare markers in [the 707-word construction](THREE.md#a-construction-on-707-words). Its proposed limit left the error at the actual weights uncontrolled. Here the two easy operations of erasing a clique and joining two pentagons control the error in opposite directions.

Use the pentagon with weights $(x,x,1,1,x)$ and call 0, 1, 4 light. Let $F_d(x)$ be the maximum total product weight of a separated code in $d$ letters. Let $f(x)=\sup_d F_d(x)^{1/d}$, also the limit by concatenation. This uses only the guaranteed separations between the five labels. The physical channel has at least the resulting capacity per five pitches
$$
 32+330f(1/66).
$$
Indeed each pattern gives all independent choices of actual words in its groups, with cardinalities $(5,5,330,330,5)$. The 32 common words separate from every group. Choose the common positions freely and apply the binomial theorem on the rest, using repeated finite codes and a bounded leftover.

## A derivative determined by finite codes

For $0\le t\le1$, retain sites independently with probability $t$ and require the rest to be heavy. Their letters form a clique, so for any such restriction projection onto the retained set preserves separation and injectivity. Taking expected retained weight gives
$$
 F_d(tx)\le(1-t+t f(x))^d.
$$
Hence $(f(x)-1)/x$ is nondecreasing for positive $x$ and has finite limit $c=f'(0+)$. In particular $f(x)\ge1+cx$ at **every** positive weight.

The [two-site join](../G119.md#codex-extension-by-balanced-recursion) has noncommon weights $(2x,2x,1,1,2x)$ and an independent common choice 00 of weight $x^2$. Choosing common sites freely as above proves $f(2x)+x^2\le f(x)^2$. Dropping the common term and iterating gives $f(x)\le e^{cx}$.

Let $A(d,k)$ be the largest separated set with exactly $k$ light positions in each word, with arbitrary supports and no type symmetry assumed. Then
$$
 \boxed{c=\sup_{d\ge k\ge1}\frac{k}{ed} A(d,k)^{1/k}.}
$$
Indeed $A(d,k)x^k\le e^{cdx}$ and use $x=k/(cd)$, with $c\ge1$ by letters 0 and 2. Conversely call the supremum $b$. Each weight layer in a code contributes at most $(ebdx/k)^k\le\exp(bdx)$ by maximizing over real $k>0$. The zero layer has size at most one. Taking roots in the sum over $d+1$ layers gives $f(x)\le e^{bx}$ and $c\le b$. This avoids assuming that two nested limits commute.

A useful upper control is $c\le 4-2\sqrt2$. In the G119 upper handle replace 5 by $x$, 330 by 1 and take $\tan u=a\sqrt x$ with $a>\sqrt2-1$. For small positive $x$ the marker overlap divided by $\sqrt x$ tends to $(1+a)/\sqrt2>1$. The handle has squared norm $1+(1+a^2)x$. Take $a$ down to the threshold.

## Sufficient and necessary performance in this model

* **Sufficient.** A finite layer score above 1.111921 improves the certified heptagon lower bound, since $362+5(1.111921)>3.25885888402^5$.
* **Necessary.** If $c\le1.1101$, the five guaranteed groups with the 32 common words alone cannot give this improvement. They may still have additional physical separations.
* **Checked lower control.** $c>1.102869$. Thus a construction effective to first order exists even though any fixed length with a heavy word yields slope at most one at zero.

For necessity let $a=1.1101$, $b=.119$, $Y(x)=1+ax+bx^2$. Then for $0<x\le1/66$,
$$
 Y(2x)-Y(x)^2+x^2=x^2[1+2b-(a+bx)^2]>0.
$$
If $c<a$ then $f(x)\le Y(x)$ sufficiently close to zero. Double from arbitrarily small dyadic fractions of $1/66$ using the join inequality. If $c=a$, increase $a$ slightly and take a limit. Thus $32+330 f(1/66)\le362+5(a+b/66)<3.25885888402^5$.

## Checking the lower control

Assume $c\le a=1.102869$. Use $b=.109$ in the same comparison up to $.6/1024$. For a desired positive intensity $t\le .6$, start at $x=t/1024$ with $y=Y(x)$ and repeat $(x,y)\mapsto(2x,y^2-x^2)$ ten times rounding $y$ upwards. We use the resulting weights $(t,t,1,1,t)/y$ **together at different sites**. Separate bounds on six unrelated capacities would not justify this.

To see simultaneous realizability, start instead from one microscopic pentagon with weights $(h,h,1,1,h)/f(h)$. Here $h$ tends to zero along common divisors of the six rational $t/1024$. Any separated family of finite partial patterns using these weights, giving stars weight one, has total weight at most one. Otherwise concatenate many copies and fill unused sites in order with a code of normalized weight $\exp(-o(n))$ on those sites. For every fixed positive loss tolerance $\eta$, the filler weights at all lengths $j$ are at least $C_\eta e^{-\eta j}$ for some positive constant, by the definition of the limit. The total weight would exceed one at a fixed length, a contradiction. Separation between distinct partial patterns survives any filling.

Join $t/(1024h)$ microscopic systems before the ten doublings. A join of systems $(x_i,x_i,1,1,x_i)/y_i$ gives $(x_1+x_2,y_1y_2-x_1x_2)$ in parameter notation, by summing the common prefix series of [G119](../G119.md). Each finite truncation uses aligned finite intervals with blanks. All denominators stay positive since $y_i\ge1+x_i$. Take truncation lengths to infinity at each fixed finite tree. The comparison $y\le Y(x)$ persists even at unequal splits since
$$
 Y(x+z)-Y(x)Y(z)+xz=xz[1+2b-(a+bx)(a+bz)]\ge0
$$
in the initial range. As before use $a+\delta$ first if necessary. The upper estimates on denominators thus give simultaneous lower estimates on the available weights. All pattern sums are continuous, so it suffices to find a strict excess in the limit.

Use [REUSE](REUSE.md) with intensities $.11963,.41847,.11371,.59609,.59291,.21881$ replacing the six tree sizes in order, keeping its final rotated join with ten allowed prefix counts. The [exact checker](../checks/sparse.py) obtains excess above $7\cdot10^{-7}$, a contradiction. Run from the campaign directory.

~~~bash
python3 -I -B checks/sparse.py
~~~

This improves the sparse lower control. It does not improve the unrestricted rate. The finite score test is useful only if the growth in the number of light positions compensates for the factor $k/(ed)$.
