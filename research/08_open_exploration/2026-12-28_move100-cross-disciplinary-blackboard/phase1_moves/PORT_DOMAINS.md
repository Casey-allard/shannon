# Can the cascade force zero?

[Layered control](../G79.md#a-cascade-with-the-exact-b131-socket-counts) · [Port and budget checks](../checks/port_domains.py)

**B166.** The [B165](BOUNDARY.md) path rule marks boards to prevent two repairs interfering. Reaching a board by this rule does not force its variable to vanish. Even iterating exact projections from large locally sparse constraint systems has the following limitation.

Use arbitrary [B131 socket wiring](POOLS.md#wiring-and-sizes) without a repeated board inside a row, any signs, and physical difference domains $J^3$ with $J=\{0,\pm1\}$. Pin $p$ arbitrary boards to zero. At each step select rows, solve their constraints exactly with current domains, and replace any individual board domain by its projection from the solution set. Retain only individual domains between steps. Allow every forest of rows. Also allow row sets whose incidence graph has the following property on **every connected subgraph** with $v$ boards and positive cycle rank $r$:
$$16(r+1)\le v.$$
Cycle rank counts edges minus vertices plus one. The property needs checking only after deleting the pinned boards and any further zero boards specified below. Checking it on the original graph is sufficient.

There is a fixed choice of at most $93p$ zero boards including the pins such that even imposing those additional zeros leaves at least nine possible triples on every other board throughout every sequence of these operations. Outside at most $558p$ boards all 27 triples remain possible. In particular sublinear pins cannot propagate to a linear fraction. With local tree convergence any boards in repeated incidences may be included in the initial pins at $o(m)$ cost, interpreting tests after this deletion.

## A bounded zero set

Assign weights to ports in units of $1/24$. Give the first two ports eight each. On ports 3,4,5 give R the weights $(12,12,6)$, U the weights $(12,9,9)$, long V the weights $(6,9,9)$, and short V and W the weights $(6,12,12)$. This coarse version of [row allocation](ANNEAL.md#wiring) needs no position balance. Every row has weight one and each board gets at most $23/12$. Thus any set of boards contains at most $23/12$ times its size in internal rows.

Starting at the pins grow a set $A$ by adding any nonempty disjoint set $Q$ making at least $31|Q|/16$ rows newly internal. At termination
$$
(31/16)(|A|-p)\le (23/12)|A|,\qquad |A|\le93p.
$$
Set $A$ to zero. Each remaining board has at most one private row (one surviving incidence), else it could be added. For a board with such a row retain the triples sending its port into $J$. Call this a restricted board. Others retain all triples. Each private row touches $A$, so at most $5|A|$ boards are restricted. The finite check gives at least nine triples per restricted domain. Any other port on a restricted board can meet an arbitrary translate of $J$. An unrestricted board can meet arbitrary translates simultaneously on any two distinct ports. Signs merely reflect translates.

## Why every permitted projection preserves these domains

Fix any retained value at one surviving board. Ignore private rows, already satisfied. On the chosen remaining rows repeatedly remove a nonroot unrestricted board of degree at most two or a nonroot restricted board of degree at most one, removing its whole incident rows. Reverse reinsertion always works by the port checks because all other terms of a row are then known.

Components disjoint from the root can take all zeros. An isolated root needs no argument. In a remaining nontrivial root component let $a$ count restricted boards among $v$ boards, $e$ the number of rows and $t$ the number of triples. Its cycle rank is $r=e+t-v+1$. Nonroot degrees are at least three except for restricted boards where they are at least two. The root has degree at least one. Hence
$$
2e+t\ge3v-a-2,\qquad a\ge v-2r+t,\qquad e+a\ge2v-1-r.
$$
A tree is impossible because all leaves except possibly the root are excluded. For $r>0$, adding these $v$ boards to $A$ makes the $e$ rows and the $a$ distinct private rows internal. By the cycle hypothesis this is at least $31v/16$, contradicting termination. Thus the desired extension exists. Since it uses only retained domains, induction proves the claim even for adaptive repetitions.

For example, a sequence with growing girth allows every row set with bounded cycle rank per component eventually. Under B131 expansion, even any selected row set on at most $\tau m$ boards is allowed for sufficiently large girth. Indeed $r\le h(U)-v+1\le v/34+1$ on each connected subgraph with board set $U$, and a cycle requires growing $v$.

**Limits.** Independent review checked the strengthened cycle threshold and replayed the arithmetic. This is a limitation of retaining single-board projections. Joint relations and a global assignment are different requirements. No independent-density conclusion follows. The port tests depend on this heptagon design and impose no universal bound on pentagon or G27 codes.
