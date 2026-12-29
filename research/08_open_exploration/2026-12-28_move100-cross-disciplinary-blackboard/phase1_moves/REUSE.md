# Conditional use of a later interval

In [three windows](THREE_WINDOWS.md) all rows selecting the same third label received the same menu. Casey's question about unchosen positions suggests retaining the first two labels when deciding what can go into the third window. A row needs to separate only from itself and the rows still confusable after those first two choices. This gives **above 367.522567 per five uses** on the 707 words of [THREE](THREE.md#a-construction-on-707-words), below Ocean.

## Witness

Each entry is a label on the pentagon. A star leaves an entire interval free. Read the first column as two labels, select any pair in the second column and leave the fifth interval free. Alternatively where the last column has a digit, use 00 for the pair and put that digit in the fifth interval.

| First two | Ordinary pairs | Fifth label after 00 |
|---|---|---|
| 00 | 22 or 43 | |
| 21 | 33 | 0 |
| 42 | 33 | |
| 13 | 22 | |
| 34 | 22 | 4 |
| 0* | 01 or 14 or 30 | |
| 32 | 12 or 31 | 3 |
| 23 | 24 or 43 | 1 |
| 20 | 02 or 20 | 2 |

For example 21 and 42 both use 33. The first labels already separate. Only 21 also gets the continuation after 00. Giving that same option to 42 would collide with 0* followed by 01 because the latter has a free fifth interval. Among the five continuing rows the remaining conflict edges form a pentagon, so one more five-group tree suffices. The [checker](../checks/reuse.py) verifies all 190 comparisons of the 20 patterns by looking for a jointly occupied position at cyclic distance two. This is a joint codebook with no feedback or side information.

## Rate

Use the balanced trees $V_n$ of [G119](../G119.md) with zero through nine repeats at each join $J$. Write $R_k$ for left rotation by $k$. In order the five systems are
$$
 V_8,\quad V_{28},\quad V_7,\quad R_2 V_{39},\quad
 R_3 J(R_3 V_{39},V_{14}).
$$
Rotations preserve the distance test. At each join reserve fixed intervals for ten pairs of children. A shorter choice leaves its unused positions free. Different repeat counts separate where the earlier exit meets 00. For equal counts use the child guarantees, including internal separation for different choices in the same label. Thus choices inside any one pattern also separate.

At price $r=335.522567$ start with $(5,5,330,330,5)/r$. Sum products over each exit menu times the finite geometric sum for its repeats. Round down to multiples of $10^{-24}$ after each join. Multiplying across the five intervals with stars of weight one and adding over the table gives more than $1+3\cdot10^{-8}$ by rational arithmetic. Increase $r$ slightly by continuity. Fill all unused positions and the tail in order with a shorter noncore code. The positive number of occupied blocks in every choice and the weight sum prove a lower bound $c r^n$ by induction as in THREE_WINDOWS. Restoring freely placed common words gives $c(32+r)^n$. This proves a per-use rate above 3.25879320.

The search first tried a common repeat rule across all rows. With the fixed splits tested this gave no improvement. It then allowed row-dependent repeats. After 00 the remaining five rows admit a new assignment of tree sizes and rotations. The table uses this assignment immediately. No optimality claim for the search is required. Run python3 -I -B checks/reuse.py from the campaign directory.
