# A six-variable obstruction for the order-nine kernel

The scalar-orbit Fourier kernel gives $69629/57$ as an upper bound on the relevant quotient theta number for every common field basis. Averaging its six freely optimized Hamming weights over the three remaining field twists cannot improve that bound for every basis. In one explicit basis the optimum of this kernel family is exactly $69629/57$. This constrains a method of certification. The actual quotient graph could have a smaller theta number. [Scalar certificate](CYCLE3_SCALAR_TWISTS.md)

Take the standard column action $A_0(x,y,z)=(2z,x,y)$, let $S=I+4E_{23}$ with one-based indices, and set

$$A=SA_0S^{-1}=\begin{pmatrix}0&0&2\\1&4&5\\0&1&3\end{pmatrix},\qquad T=\operatorname{diag}(A,A).$$

Normalize $g(0)=1$. For each nonzero signed ternary vector of Hamming weight $j$, assign the real value $w_j$ on its three scalar images $d,2d,3d$. Set $g$ to zero elsewhere. The averaged kernel is $f(x)=\sum_{i=0}^2g(T^{-i}x)/3$, with $f(0)=1$ and

$$\widehat f(0)=1+\sum_{j=1}^6 D_j w_j,\qquad D_j=3\binom 6j 2^j.$$

For a row character $k$, define

$$R_j(k)=\frac{1}{2}\sum_{i=0}^2\sum_{\substack{d\in\{0,\pm1\}^6\\|d|=j}}
\bigl(7\,\mathbf1_{kT^id=0\bmod 7}-1\bigr).$$

Pairing $d$ and $-d$ gives an integer and $3\widehat f(k)=3+\sum_j R_j(k)w_j$. The [exact checker](verify_radial_twist_limit.py) supplies six characters and positive rational multipliers $\lambda_k$. It verifies $\sum_k\lambda_k R_j(k)=-D_j$ for all six weights and $1+3\sum_k\lambda_k=2793/29$. Thus $\widehat f\ge0$ implies $\widehat f(0)\le2793/29$. The scalar certificate's weights $(16,9,5,3,2,2)/87$ attain that maximum. Indeed the unaveraged kernel is positive definite and averaging preserves this property and its mean.

The smallest available objective $7^6 f(0)/\widehat f(0)$ for this basis and ansatz is therefore $69629/57$. It exceeds $277\vartheta(C_9)$, since $\cos(\pi/9)<19/20$ by the triple-angle identity and hence $\vartheta(C_9)<57/13$. The test leaves open kernels depending on more than Hamming weight. It also leaves open stronger certificates for individual bases using other methods.

Run `python3 research/05_exact_theta_stages/stage26_theta_c7/primal/verify_radial_twist_limit.py` from the repository root. The six inequalities use integer and rational arithmetic throughout.
