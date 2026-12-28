# All two-bit truth tables, with bounded overlap of distinct gates

The [parity obstruction](PARITY_EXCLUSION.md) extends as follows. Allow **any Boolean function on two bits** as a gate. Allow a fixed bound $d$ on how many distinct gates in the catalog can use each bit, with no bound on how often a particular gate is reused by different flags. Within a single parity row the gates must still have disjoint inputs. The one-site and four-site gates of the original theorem may coexist with these.

The issue with a directed test such as $01$ is that it can fire rarely even while the second input is frequently silent. We charge only the first silence and carry the other bit as extra data when inverting a sparse sample. Two finite Gram comparisons supply the missing costs.

## Reducing the truth tables

Constants and output complements are free in a parity. A balanced two-bit gate is a literal or an XOR up to a constant, so split it into singletons as appropriate. The four remaining cases up to complementation test an individual pattern. The $00$ case is a single empty pair. Treat $11$ by its complement, which fires if either site is silent. Exchange coordinates for $10$, leaving $01$.

## Test of a missing double report

For a gate testing the complement of $11$, firing is forced exactly when at least one letter is interior. There are 40 such ordered inputs. Write $w_a$ for pivot report probability,
$$
 R_{ac}=w_a w_c+(1-w_a)(1-w_c)/s.
$$
On these inputs the first [exact certificate](checks/pair_gates.py) gives a matrix with diagonal $0.99$, zero on separated pairs, dominating the restriction of $R\otimes R$. Thus on conditioning on the set of forced gates we can scale all projected amplitudes there by $1/\sqrt{0.99}$. This is the Gram realization used in GATE_COST. Each forced gate gains $-\log(0.99)>0.01$ without any cost of naming which site was responsible. GATE_COST (1) therefore applies with its original weaker constant, together with the other undirected gates. To recover the gate later keep both silent singleton positions, at most two per firing.

## The directed test

For $01$, the test is always false when the first letter is zero. Among the other 42 input pairs $(a,b)$ the deterministic cases are exactly
$$
 a\ne0,\ b\in\{2,3,4,5\},
 \qquad\text{or}\qquad
 a\in\{2,3,4,5\},\ b=0.
$$
Call these good pairs in this section only. All remaining pairs with $a\ne0$ are variable. Put $P=I+u\,{\rm Adj}(C_7)$. For $a=0$ keep the vector $e_1\otimes v_b$ with $e_1$ the report direction on the first site. The prescribed components for $a\ne0$ are
$$
 w_a e_1\otimes v_b+
 \frac{1-w_a}{\sqrt s} e_0\otimes\left(w_b e_1+\frac{1-w_b}{\sqrt s}e_0\right)
$$
where $e_0$ denotes silence and the second site's report and silence directions are those of the original heptagon representation. Thus the projected components in the four report directions are the original ones. The Gram of these prescriptions is
$$
 B_{ab,cd}=w_a w_c P_{bd}+(1-w_a)(1-w_c)R_{bd}/s .
$$
Multiply these prescribed vectors by one on the good pairs and $10^{-5}$ on variable pairs, with diagonal multiplier matrix $D$. The second certificate gives a matrix with diagonal $0.92$ on good pairs and one elsewhere, zero on separated pairs, dominating $DBD$. Add residual components perpendicular to the entire prescribed ambient space, then normalize. The cross comparisons with the rows having $a=0$ are preserved because $w_a P_{bd}$ is zero for every required separation.

Thus on all directed gates simultaneously within a disjoint family the gain is at least $-\log(0.92)$ per good pair and the loss is $10\log 10$ per variable pair. There is no need to select the good pairs before applying Bessel. If the family depends on the good-row set $J(X)$ of PARITY_EXCLUSION, first condition on that set at cost at most $H(J)$. For expected counts $N',M'$ of good and variable directed pairs we get
$$
 (-\log 0.92)N'\le g_++H(J)+(10\log10)M'.
$$
In particular the first coordinate can be silent only on the counted good or variable pairs.

Both certificates were located by small numerical semidefinite searches. The verifier stores rational entries by symmetry orbits and checks the residuals by fraction-free elimination at $u_0=0.554958132$ after subtracting $10^{-6}I$. The cubic gives $|u-u_0|<10^{-9}$. Since $s>2,|s'|<4$ the derivative of each entry of $R$ has magnitude at most 4, and $0\le R_{ac}\le1$ by the projected overlaps. Differentiating both displayed Gram formulas gives entry derivatives below 10 in magnitude, hence operator movement below $42\cdot10^{-8}$. No numerical solver tolerance is needed for the result.

## Recovering the flags

Carry out the heavy-gate split in PARITY_EXCLUSION after the truth table reductions. Given $J$, each bit occurs in at most $dB$ light occurrences. Greedily color these occurrences by whether they share a site, using at most $4dB+1$ colors. Each color consists of disjoint gates. Use separate charges for directed and undirected gates. Summing over colors still costs $o(k)$ in repeated slack and side entropy. The total expected variable count is $O(k)$. The two estimates above and GATE_COST therefore bound the total expected number of good directed pairs and forced undirected gates by $O(k)$. The conditional mark divergence sum also gains at most the fixed factor $d$ in addition to $B$.

In the sparse set for a directed gate keep an item only when the first report is silent. Decorate it by the second silence indicator. Under ideal thinning at rate $t\le u^2$, retain the first mark with an extra coin of probability $t/u$. Conditional on the retained items the second marks are independent and equal to independent $u$-thinnings of the decorations, since inputs within each row are disjoint. For a fixed retained size $l$, recover the desired bounded test in expectation by its multilinear expansion on the at most $l$ decoration bits, substituting the second mark divided by $u$. The resulting bound depends only on $l$, which is held fixed in the analytic argument. Each retained set thus has exactly the test expectation required for the coefficient proof of PARITY_EXCLUSION. Tightness is used only after the signed coefficients are recovered, so the growing decoration bound is harmless.

This excludes, for example, simultaneous parities of arbitrary truth tables on a common matching, and on row-dependent matchings drawn from a bounded-degree graph. It does not justify treating interacting terms on the same bit within a row as independent.
