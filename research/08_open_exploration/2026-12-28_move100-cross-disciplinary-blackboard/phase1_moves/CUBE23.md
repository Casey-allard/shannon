# Renewing entire squares

[G147](../G147.md) proposed working one dimension higher. We allow arbitrary inventories of $P,H,H^2$, with the one-letter rule in [Overlap23](OVERLAP23.md), but not its other groups simultaneously. Write $H=C_7$. Assign values $1,t,t^2$ with $t=13/4$. Then value grows by at most $t$ per step. This is below the known lower bound and rules out these inventories as an exact construction.

A split output ring costs at least four representatives across the receiving containers. A split output square costs at least eleven: a part with $r$ labels has independence at least $10r/49$ by translating a ten-set, strictly so for a proper nonempty part by integrality. Select representatives separately in the different containers. Both replacements pay the entire original price. The input point and ring cases follow from Wrap23, allowing also an intact square in the square container, which leaves no room for anything else.

Consider therefore $l$ squares, $m$ rings and $p$ points mapping preserving distinctions into $H^3$. Put $a=10l+3m+p\le33$ by the known [third power theorem, Table 1](https://cs.rit.edu/~spr/COURSES/CCOMP/shanc7.pdf#page=2). For one axis take the seven adjacent slice pairs and project each onto a square. For each output group take the independence numbers $q_i$ of the preimages of those pairs. The combined number in pair $i$ is at most ten since the projected distinctions persist. Call the unused amount slack. The sum over all groups of $\sum q_i-2\alpha$ plus the total slack equals $70-2a$. Each difference is nonnegative by restricting a maximum set.

For $a\ge31$ a square contributes at least one to this difference. Here $\alpha=10$ counts the whole intact group. The seven preimage sizes sum to 98, so their translated-set bounds sum to 20 before rounding. Any proper nonempty preimage forces strictness. Otherwise equality in all seven translated-set estimates would require every preimage to be empty or the entire square. The group lies in a single slice. No other group can use it or either neighboring slice since projection already takes ten. Four remaining slices carry at most twenty, contradicting $a>30$. A ring likewise contributes at least one unless constant on that axis, using $3/7$ in place of $10/49$. A constant ring forces slack in both pairs containing it by the square fact at three. Each such pair accommodates at most three constant rings. Thus for $h$ constant rings the slack is at least $2h/3$. A ring is constant on at most two axes. Averaging yields $l+7m/9\le70-2a$ for $a\ge31$. At $a\le30$ this inequality holds numerically from $10l+3m\le a$.

The [integer check](../checks/cube23.py) leaves only $(a,l,m)=(33,3,0),(33,3,1),(33,2,1),(33,2,2)$ for which $a+l(t^2-10)+m(t-3)>t^3$.

### Concentration forced by a tight projection

For one square let $r_i$ count its 49 labels projected into pair $i,i+1$. Then $\sum r_i=98$ and $r_i\le U_i=\lfloor49q_i/10\rfloor$. At zero slack in pair $i$, if $q_i\le5$ we may reduce $U_i$ to $4q_i$: fix the other groups' $10-q_i$ separated representatives and apply the square fact to the projected alternatives. A color class pulls back to a clique of the original square, of size at most four. This counts labels even for noninjective maps.

For $\sum q_i=21$ with at most one slack pair, some $r_i\ge39$. With two adjacent slack pairs this weakens to 29. For $\sum q_i=22$ and no slack it is at least 29. The checker tries every seven-tuple with entries from zero through ten, rotating the possible exceptions first. Slice $i$ contains at least $L_i=\max(0,49-U_{i+1}-U_{i+3}-U_{i+5})$ labels by covering its complement. Check $r_i\ge\max(L_i+L_{i+1},98-\sum U_j+U_i)$ and discard incompatible bounds. These estimates suffice.

For the same square, two distinct axes cannot have concentrations 39 and 29. At least 19 labels would then project into a pair on both axes. Their images have independence at most three by projection to the remaining axis, but $19\cdot10/49>3$.

### Using the four units of slack and excess

* Three squares leave at most one unit after their mandatory three. Thus in every axis at least two squares have concentration 39. Two axes share one such square.
* Two squares and one ring leave one unit if the ring varies on the axis. At least one square then has concentration 39 and the other at least 29. A constant ring uses two adjacent slack pairs and leaves both squares at sum 21, hence both reach 29. Use an axis where the ring varies and any other axis.
* Two squares and two rings leave no units when both vary, giving 39 on both squares. Exactly one constant ring is impossible since it would need two slack pairs. Two constant rings require the same two adjacent slack pairs, hence both squares reach 29. Again some axis has both rings varying.

This excludes every exception. It uses neither a conjectured fourth-power optimum nor an assumption that the renewal repeats identically. The numerical projection inputs are heptagon-specific and do not price arbitrary graphs.
