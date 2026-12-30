# A seventh-root obstruction for additive encoders

[Reverse Path](REVERSE_PATH.md#where-extra-physical-rate-would-have-to-enter) left open the case of two nontransitive state relations. In particular eleven messages every two uses would give $\sqrt{11}=3.31662\ldots$ if the terminal-state test passed. **It cannot pass.** The bound is ten, attained by ordinary square codes. This covers arbitrary state differences and does not require a ten-point core as in the [variable-gain audit](../../../05_exact_theta_stages/stage26_theta_c7/primal/cycle3_trellis/VARIABLE_GAINS.md).

The change from single-kernel estimates in B17 is to subtract the unavoidable squared amplitude separately for each independent input choice **before** multiplying. A single subtraction on the full code need not survive taking roots. The input choices may share physical coordinates.

## Product inequality

Let digit $j$ have $m_j$ labels. Encode all digit strings by summing arbitrary per-digit vectors $a_{ji}$ in $\mathbb F_7^n\times\mathbb F_7^t$, allowing a fixed offset. The first $n$ letters use the physical heptagon and the final $t$ symbols are perfect tags. Assume every distinct input pair separates on the physical channel or differs in the tags. Define
$$
 r_m=\min_{z_i^7=1}\left|\sum_{i=1}^m z_i\right|^2,
 \qquad L_m=\frac{m^2-r_m}{m-r_m}\quad(m\ge2),\qquad L_1=1.
$$
Then
$$
 \boxed{\prod_j L_{m_j}\le T^n7^t,\qquad T=\vartheta(C_7).} \tag{1}
$$
Here $r_m<m$ since the average over independent roots is $m$ and the all-equal value is larger. The minimum vanishes exactly when $7\mid m$ by the cyclotomic polynomial. Thus $L_m>m$ for every nontrivial digit size not divisible by seven.

**Proof.** Draw a random character $\chi$ using independent physical frequencies with probabilities
$$
 (1+2u\cos(2\pi j/7))/7,\qquad u=1/(2\cos(\pi/7)),
$$
and independent uniform tag frequencies. Its expected value on any separating difference is zero, by Fourier inversion. The trivial character has probability $T^{-n}7^{-t}$. For each nontrivial digit form the nonnegative random variable
$$
 B_j=\frac{|\sum_i\chi(a_{ji})|^2-r_{m_j}}{m_j-r_{m_j}}
 =1+\frac{\sum_{i\ne l}\chi(a_{ji}-a_{jl})}{m_j-r_{m_j}}.
$$
Expand $\prod_j B_j$. Each nonconstant summand is a character on a separating difference: use the indicated ordered pair on selected digits and any identical choice on the remaining digits. Thus the expectation is exactly one. The trivial character contributes $T^{-n}7^{-t}\prod_j L_{m_j}$, proving (1). No independence of the $B_j$ was used.

## Eleven labels and changing memory

For eleven labels the [rational checker](../checks/phase_price.py) enumerates all $\binom{17}{6}=12376$ multiplicity vectors $v$ of seventh roots. It uses
$$
 |\sum_j v_j\zeta^j|^2=\sum_j v_j^2+
 \sum_{a=1}^3 2\cos(2\pi a/7)\sum_j v_j v_{j+a}.
$$
Isolating the three roots of $x^3+x^2-2x-1$ gives $r_{11}>0.01878$ and
$$
 L_{11}>11.0171>11.00692>T^2.
$$

Allow time-dependent affine state updates and outputs
$$
 h_j=F_j h_{j-1}+b_j(i_j),\qquad y_j=A_j h_{j-1}+a_j(i_j)
$$
over $\mathbb F_7$, starting at a prescribed state. All label tables may be nonlinear in the label. The matrices and dimensions are fixed by the schedule. Induction makes the concatenated outputs and final state additive in the input choices. Therefore if distinct paths with a common terminal state must separate, (1) holds with $t$ the final state dimension, irrespective of intermediate dimensions. In particular $k$ eleven-way choices and $2k$ physical letters require $t>k/2200$. This excludes bounded and sublinear terminal memory. The paired rule corresponds to identity matrices and increments $b_j(i)=d_i-s_i$. More than eleven labels would allow restriction to eleven. Ten labels work by taking the same [separated square code from the ten-square torus diagram](../checks/phase_price.py) in both directions and holding the state constant.

## Pruning by additive observations

Suppose the encoder need only work on a nonempty subset specified by
$$
 \sum_j s_j(i_j)\in U\subseteq\mathbb F_7^r,
$$
where $U$ and all tables are arbitrary. Even the encoder coefficients may be selected by the observed total if we first fix a single accepted syndrome. There is a set $J$ of at most $6r$ digits for which
$$
 \prod_{j\notin J} L_{m_j}\le T^n7^{t+r}. \tag{2}
$$

For a proof fix any attained accepted total $s$. Over $\mathbb F_7$ its indicator is the product over $r$ coordinates of one minus the sixth power of the discrepancy. Each discrepancy is a sum of single-digit functions and a constant. Use as a basis at each digit the constant and the indicators of all labels except one. Multiplication of indicators at a single digit reduces back to this basis. Thus each monomial in the tensor expansion uses at most $6r$ distinct digits. Choose a nonzero coefficient of largest support size, on $J$. Fixing all digits outside $J$ arbitrarily leaves this coefficient unchanged, since no strict superset occurs. The remaining indicator is not identically zero. Every outside string therefore extends to total $s$.

Two outside strings with equal partial syndrome admit the **same** extension. If distinct, they must separate through their outside contributions or their original tags, since the added terms cancel. Append the outside syndrome as $r$ extra perfect tags and apply (1) to the unrestricted outside product. This proves (2).

For $k$ eleven-way digits and $2k$ outputs the checker establishes a rational price lower bound $L$ with $L^4<7^5$ and $(L/T^2)^{2200}>7$. Thus $L^k\le T^{2k}7^{t+r}L^{6r}$ forces $t+9r>k/2200$. No nonempty fiber chosen by sublinear additive checks suffices with sublinear terminal memory. This includes nonlinear decisions based on the observed total. It does not include arbitrary pruning.

## Scope

For an ordinary code treated as a single digit the gain may be zero or negligible. For any alphabet of size $m$ one can cancel complete groups of seven roots, giving $r_m\le36$, so $L_m/m\to1$. Nor does the proof exclude label-dependent linear actions on the old state or arbitrary nonlinear feedback. The pentagon control uses fifth roots and its five-way square code has zero penalty. Nonlinear keyed codes need an additive representation before this argument applies. No claim about Haemers graphs or equality with a complementary capacity is needed.

## A precise failure for nonlinear encoders

For an arbitrary separated array of words $x_{ij}$ indexed by two eleven-way digits, put $v_{ij}=\chi(x_{ij})$. With $a=0.01878$, the natural two-digit numerator for (1) is
$$
 |\sum_{ij}v_{ij}|^2
 -a\left(\sum_i|\sum_j v_{ij}|^2+\sum_j|\sum_i v_{ij}|^2\right)+121a^2 .
$$
Its expectation is still $(11-a)^2$ by separation. For additive outputs the phase matrix factors and the numerator is nonnegative. For general codes it can be negative even at a frequency in the support of the theta law.

Take the first output letter to contain each residue seventeen times among the 121 entries, plus one extra each of 0 and 3. Put eleven of the zeros along the first row. Append any distinct ternary words of length five over $\{0,2,4\}$ to separate all labels. Use frequency one on the first letter and zero elsewhere. The squared total is $2-2\cos(\pi/7)<0.2$, while the first row contributes 121. Thus the numerator is at most $0.2-121a+121a^2<0$. Only the first letter is needed to witness the failure. This example refutes pointwise positivity, not the possibility of a different test on high-rate families.

On the positive side, every unrestricted code containing a full additive subcode with $k$ independent eleven-way digits and any further independent digit sizes satisfies $|C_{\rm sub}|\le T^n(11/11.0171)^k$. Hence if $c=T$, a subcode retaining rate $T$ cannot have a linear number of such digits. This does not imply that every large code contains a product.
