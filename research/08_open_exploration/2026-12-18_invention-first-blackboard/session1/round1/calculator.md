# Calculator — Round 1 report (exact finite checks)

Scope: read only `BLACKBOARD.md` and `round0/inventor-{a,b,c}.md`. No archive/web/prior-art
search was done. All arithmetic below is direct verification from the definitions; floating
values are reported only as residuals. Exact computations used `fractions.Fraction`, or the
cyclotomic field \(\mathbb Q(T)\), \(T=2\cos(\pi/7)\), with \(T^3=T^2+2T-1\).

## 1. Critical-coordinate identity (A-I1): ten-point code of inventor-c §4.1

The list, with coordinates \(1,2\), is
\[
C=\{(0,2),(0,4),(1,0),(2,3),(2,5),(3,1),(4,3),(4,5),(5,1),(6,6)\}.
\]
All ten points are distinct. For a pair \(x,y\), compute cyclic distances
\(d_7(a,b)=\min((a-b)\bmod7,(b-a)\bmod7)\) and
\(E(x,y)=\{i:d_7(x_i,y_i)\ge2\}\).

Among the \(\binom{10}{2}=45\) unordered pairs:
\[
\#\{E=\{1\}\}=16,\qquad \#\{E=\{2\}\}=16,\qquad
\#\{E=\{1,2\}\}=13,\qquad \#\{E=\varnothing\}=0.
\]
Hence \(C\) **is a code**. Explicit critical pairs (one per coordinate):
\[
\begin{array}{c|c|c}
i & \{x,y\} & x-y\pmod7\\ \hline
1 & \{(0,2),(2,3)\} & (-2,-1)\\
2 & \{(0,2),(0,4)\} & (0,-2)
\end{array}
\]
so \(E=\{1\}\) and \(E=\{2\}\) respectively. This checks the conclusion of A-I1 on this
code; the pack's \(\alpha_2=10\) (not re-proved here) makes it maximum. No correction.

**List discrepancy (not a failure).** The ten-point list in inventor-b §1.2 is different
from inventor-c §4.1. It is also a valid code: its 45 pairs have the same partition
\(16,16,13\) into \(E=\{1\},\{2\},\{1,2\}\), respectively. I used inventor-c's list as
instructed.

## 2. Proximity polynomial (A-I3)

Definition checked:
\[
P_C(t)=\frac1{|C|^2}\sum_{x,y\in C}t^{r(x,y)},\qquad
r(x,y)=\#\{i:d_7(x_i,y_i)\le1\}=n-|E(x,y)|.
\]

For \(n=1\), every code of size \(1,2,3\) has all off-diagonal pairs escaping (difference
\(\pm2,\pm3\)), hence only \(r=0\) off the diagonal and \(r=1\) on it:
\[
\begin{array}{c|c|c}
|C| & P_C(t) & \text{roots}\\ \hline
1 & t & \{0\}\\
2 & (t+1)/2 & \{-1\}\\
3 & (t+2)/3 & \{-2\}
\end{array}
\]
All are real and in \((-\infty,0]\).

For the ten-point code, the 100 ordered pairs have
\[
\#\{r=2\}=10,\qquad \#\{r=1\}=64,\qquad \#\{r=0\}=26.
\]
Thus
\[
P_C(t)=\frac{10t^2+64t+26}{100}
=\frac{t^2}{10}+\frac{16}{25}t+\frac{13}{50}
=\frac{5t^2+32t+13}{50}.
\]
The exact roots are
\[
t=\frac{-16\pm\sqrt{191}}5
\quad\approx\quad -0.435945007782949,\quad -5.964054992217051 .
\]
The discriminant is \(191/25>0\) for \(5t^2+32t+13\) (equivalently \(191/625\) for the
normalized polynomial), and both roots are negative. Also
\([t^2]P_C=1/10=1/|C|\), and \(P_C(1)=1\). As a cross-check,
\(P_C'(1)=16/25+1/5=21/25\), so \(W(C)=2-21/25=29/25\), matching
\(\mathbb E|E(X,Y)|=(64+2\cdot26)/100=29/25\).

**No counterexample to A-I3 in these first tests.** All roots are real and nonpositive.
This is evidence only; the general conjecture remains open.

## 3. Uniform umbrella (A-I4 / B-2.10): exact algebraic check

Let \(T=2\cos(\pi/7)\), so \(T^3=T^2+2T-1\), and put \(A=a^2,B=b^2,C=c^2\). With
\[
\theta=\frac{7\cos(\pi/7)}{1+\cos(\pi/7)}=\frac{7T}{2+T},
\qquad
\frac1\theta=\frac{2+T}{7T}=\frac{5+2T-2T^2}{7},
\]
the exact solution of the three displayed equations of §2.10 is
\[
A=\frac{5+2T-2T^2}{7},\qquad
B=\frac{-6-2T+4T^2}{7},\qquad
C=\frac{8-2T^2}{7}.
\]
All three are positive:
\[
A=0.301416609167820340406\ldots,\quad
B=0.483434706180027391322\ldots,\quad
C=0.215148684652152268271\ldots
\]
(matching the printed rounded values). In \(\mathbb Q(T)\), exactly,
\[
A+B+C=1,
\]
\[
A+B\cos\frac{4\pi}{7}+C\cos\frac{8\pi}{7}=0,
\qquad
A+B\cos\frac{6\pi}{7}+C\cos\frac{12\pi}{7}=0.
\]
Equivalently, with \(\cos(2\pi/7)=T^2/2-1\), \(\cos(4\pi/7)=(1+T-T^2)/2\),
\(\cos(6\pi/7)=-T/2\):
\[
\langle u_x,u_y\rangle
=A+B\cos\frac{2\pi(x-y)}7+C\cos\frac{4\pi(x-y)}7
=\begin{cases}
1,&x-y=0,\\
2+T-T^2\approx0.554958132087371,&x-y=\pm1,\\
0,&x-y\in\{\pm2,\pm3\}.
\end{cases}
\]
The four zeros for \(d=2,3,4,5\) are exact in \(\mathbb Q(T)\) (60-digit evaluation leaves
\(|\langle u_x,u_y\rangle|<2\times10^{-59}\)). Also
\[
\langle u_x,h\rangle=a,\qquad
|\langle u_x,h\rangle|^2=A=\frac1\theta\quad\text{for every }x,
\]
and \(\|u_x\|^2=A+B+C=1\), \(\|h\|=1\), with \(a,b,c>0\). Therefore the vectors of
B-2.10 exist as claimed, and taking the seven umbrella vectors to be these \(u_i\)
with handle \(c=h\) gives
\[
a^\ast=(1/\theta,\ldots,1/\theta)\in\mathcal U(C_7).
\]
**A-I4 is settled affirmatively by this exact check.**

Residuals when the printed 10-digit decimals of \(A,B,C\) are substituted directly are
only rounding: \(A+B+C-1=1.0\times10^{-10}\), and the two orthogonality expressions are
\(-1.54\times10^{-11}\) and \(4.40\times10^{-11}\). Using the exact algebraic values gives
identically zero. No correction to B-2.10.

## 4. Fourier-collision identity (C-3.1 / C-2.2)

Definitions checked:
\[
p_S(k)=\frac{|\widehat{1_S}(k)|^2}{7^n|S|},\qquad
m(k)=\prod_{i=1}^n(1+2\cos(2\pi k_i/7)),\qquad
D(S)=\sum_k p_S(k)m(k)-1.
\]
Equivalent exact form: \(D(S)=\frac1{|S|}\sum_{b\in B_n}r_S(b)-1=\frac{2e(S)}{|S|}\).

**Ten-point code.** It has \(e(C)=0\). Its exact autocorrelation counts on
\(B_2=\{-1,0,1\}^2\) are \(r_C(0,0)=10\) and \(r_C(b)=0\) for every other
\(b\in B_2\); hence \(\sum_{b\in B_2}r_C(b)=10=|C|+2e(C)\). Direct float64 Fourier
summation over all 49 characters gives
\[
\sum_k p_C(k)=0.9999999999999986,\qquad
\sum_k p_C(k)m(k)=1.000000000000001,
\]
\[
D(C)=1.11\times10^{-15}=0+O(10^{-15})=2e(C)/|C|.
\]
The exact value is \(D(C)=0\).

**Non-code \(S=\{0,1,3\}\subset\mathbb Z/7\mathbb Z\) at \(n=1\).** There is exactly one
conflicting pair, \(\{0,1\}\), so \(e(S)=1\) and \(|S|=3\). Exact autocorrelation on
\(B_1\): \(r_S(-1)=1,r_S(0)=3,r_S(1)=1\), total \(5=3+2\). Its spectral measure is
\[
p_S(0)=\frac37,\qquad p_S(k)=\frac2{21}\quad(k=1,\ldots,6).
\]
Then exactly
\[
\sum_k p_S(k)m(k)
=\frac37\cdot3+\frac2{21}\sum_{k=1}^6\left(1+2\cos\frac{2\pi k}{7}\right)
=\frac97+\frac8{21}=\frac53,
\]
so
\[
D(S)=\frac53-1=\frac23=\frac{2e(S)}{|S|}.
\]
Float64 summation gives \(\sum p_Sm=1.6666666666666663\), residual
\(-3.33\times10^{-16}\); the exact value is \(2/3\). As a further check, \(S=G_1\) has
\(e=7,|S|=7,D=2\) and \(p_{G_1}\) is concentrated at \(k=0\) with \(m(0)=3\), giving
\(D=3-1=2\).

**Summary of verdicts.** A-I1: verified on the ten-point code (no correction).
A-I3: passes all requested tests, no counterexample. A-I4: true, exact algebraic
verification. C-3.1/C-2.2: verified on both requested sets, with exact values \(0\) and
\(2/3\).
