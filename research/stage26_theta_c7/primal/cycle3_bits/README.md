# XOR and popcount as physical channel operators

Give letter $j$ the seven-bit mask with bits $j,j+1\bmod 7$ set. Its support is the physical two-cell footprint. For two letters, the popcount of their XOR equals 0 for equal letters, 2 for cyclic neighbors and 4 for physically separated letters. Two words can be decoded without confusion precisely when at least one coordinate gives 4. Total popcount across a whole word is insufficient. Comparing $(0,0)$ with $(2,0)$ or with $(1,1)$ gives total four in both cases, but only the first pair is separated.

A smaller lookup that uses only XOR and one table lookup exists. Encode the seven cyclic letters by integers $(0,1,5,7,15,12,8)$. Two letters are equal or neighbors exactly when bit $(a\mathbin\oplus b)$ of the integer mask `0x11F` is set. Four bits are minimal for this kind of lookup. A single small-popcount threshold needs six bits, and exactly rotation-invariant Hamming distances need seven. [Minimum widths and proofs](XOR_EMBEDDINGS.md)

The replay also uses a compact physical representation. Store three bit planes for the binary digits of the heptagon letters, and three for their cyclic successors. Equality of two corresponding coordinate letters is tested in parallel by three XORs and two ORs. A separation mask is the AND of three inequality masks testing $a\ne b$, $a\ne b+1$, and $a+1\ne b$ modulo seven. Its popcount is the exact number of physical separating coordinates, including for words wider than a hardware register if chunked. The verifier applies this operator to all 5,880,735 distinct pairs in the 3430-word two-layer construction. Zero pairs lack a separating coordinate, and 172,186 pairs have exactly one. All seven coordinate-deletion projections are injective. [Bitwise replay](check_bits.py) · [Physical words](../cycle3_wrappers/coset_3430.txt)

## Designing a wrapper from XOR differences

Consider a local lookup $f:\mathbb F_2^3\to\mathbb Z_7$. Call a difference $d$ universally separating if $f(x)$ and $f(x\mathbin\oplus d)$ are physically separated for every $x$. Write $D_f$ for this set. It cannot contain $u,v,u\mathbin\oplus v$ together: the four inputs $0,u,v,u\mathbin\oplus v$ would give a four-letter independent set on a heptagon that holds at most three.

Every such set in $\mathbb F_2^3$ lies in one affine hyperplane $\ell(d)=1$. Choose a basis for the span from the set. If its rank is at most two, the prohibition just proved leaves only the chosen basis vectors. At rank three the only possible extra vector is the sum of all three basis vectors, since sums of two are prohibited. Giving each chosen basis vector parity one works in each case, and the functional extends to the full space. For an empty set take any nonzero parity functional.

Consequently a scheme requiring every message pair to have a coordinate whose local XOR difference is universally separating carries at most $2^n$ messages in $n$ physical uses, even for different tables and arbitrary local three-bit inputs. Indeed assigning one parity bit $\ell_i$ of the local input at each position separates every message pair. This gives an injective binary label of length $n$. Using a pair of nonadjacent physical letters at each position attains the rate in this model. For the specific cube fold $f(000)=f(111)=0$ with the six other values assigned bijectively, the 720 tables have respectively $0,1,2,3$ universally separating differences in 96, 336, 240, 48 cases.

Letting the *location* of the separating coordinate depend on both messages exceeds that ceiling. Label the following eight physical square words by the three-bit integers 0 through 7 in order:

$$ (0,0),\ (1,4),\ (2,6),\ (2,1),\ (3,3),\ (4,5),\ (5,2),\ (6,4). $$

All 28 pairs are physically separated. Labels 0 and 2 have XOR 2 and separate only in the first coordinate. Labels 1 and 3 have the same XOR 2 and separate only in the second. Each coordinate is itself an eight-entry table using all seven physical symbols. This gives three payload bits in two uses. There is also a five-bit encoder in three uses. Its three four-bit addresses are $(t,b),(t,a),(t,a\oplus b)$, with $t$ the three high bits and $a,b$ the low bits. The executable specification passes the independent 496-pair collision count. [Five-bit table specification](rank4_32.json) · [Optimal input rank, density bound and archive provenance](PAIR_DEPENDENT.md)

A candidate twelve-bit, seven-use encoder must distinguish all 4096 messages. Its verification can use the exact bitwise operator without imposing the local universal-XOR rule. [Information target and wrapper thresholds](../cycle3_wrappers/README.md)

## A popcount energy for searching lookup tables

Represent a candidate encoder by $k$ binary payload bits, local binary linear maps $L_i$ and physical lookup tables $f_i$. Precompute an integer bitset $B_{i,u}$ whose bit $m$ is one if $f_i(L_i m)$ and $f_i(L_i m\mathbin\oplus u)$ are equal or heptagon neighbors. For global payload difference $d$, the bitwise AND over all $B_{i,L_i d}$ identifies exactly the messages $m$ for which the pair $m,m\mathbin\oplus d$ remains physically confusable. This gives a computable objective

$$C=\frac12\sum_{d\ne0}\operatorname{popcount}\!\left(\bigwedge_i B_{i,L_i d}\right).$$

$C$ counts unordered conflicting message pairs. A zero is a complete physical separation certificate for the supplied encoder. For two uniform independent draws the collision energy including a self-hit is $(2^k+2C)/2^{2k}$. Evaluating all nonzero XOR differences uses $2^k-1$ bitset intersections across the coordinates. At $k=12$ each operand occupies 4096 bits. In particular, every coordinate can have a nonempty bad-input set at a given difference while their intersection is empty.

Two five-bit, three-use packets plus two switch bits suggest a concrete twelve-bit test. If each of the four switch settings uses a full Cartesian product of two independent 32-word cube codes, even an arbitrary seventh-letter check must fail. Every four 32-word cube books have at least 22 common observation cells, so the two-block products have at least 484. The next search needs genuinely coupled first and second blocks. [Geometric four-switch obstruction](FOUR_SWITCHES.md)

Run the checker with no arguments for a valid and a deliberately faulty control. To test an encoder, give it a JSON file with integer field `bits` and array `coordinates`. Each coordinate supplies an array `masks` of binary parity masks and an array `table` of heptagon letters. The parity of mask position $i$ forms bit $i$ of the table index, starting at bit zero. The output includes the exact pair count and a counterexample when the count is positive. A supplied encoder exits successfully exactly when its conflict count is zero. [Executable XOR encoder check](check_xor_encoder.py) · [Collision-energy interpretation](../../dual/cycle3_energy/README.md)
