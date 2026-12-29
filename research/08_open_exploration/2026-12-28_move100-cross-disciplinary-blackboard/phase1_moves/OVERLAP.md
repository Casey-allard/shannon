# Two overlapping outputs can preserve theta

[Network restrictions](NETWORK.md) · [Moment criterion](MIXING.md#fourier-criterion) · [Checker](../checks/network.py) · [Basis](../checks/star_basis.txt)

B111 excludes mixing two outputs on the same pair at positive density. Change the incidence pattern to three inputs, with central board $(a_0,b_0)$ and two leaves. Attach
$$2b_0+a_1+2b_1,\qquad 2b_0+a_2+2b_2.$$
The induced graph on all $49^3$ inputs with these outputs has ordinary theta **exactly $t^3T^2$**. In contrast, for three boards arranged as a directed triangle with one fixed affine rule repeated cyclically,
$$h_i=p\cdot x_i+q\cdot x_{i+1}+c_i,\qquad i\bmod 3,\quad p,q\ne0,$$
ordinary theta is **strictly less than $t^3T^3$**. This includes changes of coordinates by board automorphisms and output reflections applied to the whole example. The later [full classification](TRIANGLES.md) covers arbitrary nonidentical affine rules.

## Verification

Use the [same Fourier criterion](MIXING.md#fourier-criterion) with $D^3,A^3$ and the indicated rows. All constant terms drop out. In addition to simultaneous inversion we use symmetries of the rows. It suffices to consider an invariant frequency law by averaging. One column is now a uniform orbit of frequencies, and a row records its cosine moment at an orbit representative of a nonzero conflict difference. Averaging over a group with repeated orbit members still gives the uniform orbit measure.

For the two outputs use exchange of the leaves and reflection of $a_0$. The only contribution to zero comes from the zero tuple. The 1147 sign representatives of conflict differences including zero reduce to 417 rows. The 23743 allowed sign representatives of frequencies reduce to 6461 columns. The stored basis gives 417 strictly positive orbit weights by the [rounded inverse certificate](MIXING.md#positive-certificate-for-the-first-output). The matrix is an average of four cosine matrices. The integer check uses a denominator multiplied by four and bounds the summed entry error by $8/10^{14}$ before averaging.

For the triangles use rotation. Reversing the cycle interchanges $p,q$. Sort their coordinatewise absolute-value tuples, then reflect the two board axes identically at every vertex to make the first tuple nonnegative. Retain every possible sign for the second tuple. The resulting 420 cases need not be inequivalent. In 319 cases extra mass at frequency zero already gives strict loss. For the other 101, the Wick replay constructs a strict separator on the nonzero moment rows, positive on every allowed frequency orbit, contradicting the vanishing moments. With three rotations the scaled cosine error is at most $6\|y\|_1$ in the sum. The checker enforces $3\|y\|_1<10^9$ before signed 64-bit multiplication. Linear programming only proposes separators.

Any linear packing of vertex-disjoint triangles of the specified type therefore incurs an exponential loss by multiplying the strict bounds, even with other outputs unrestricted. The positive two-output example is a local test. It does not separate all inputs or supply a rate-achieving network.
