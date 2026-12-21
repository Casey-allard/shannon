# p1b-w1 — Round 2 T-1: high-order slice-rank / partition-rank / multiplicity certificates

**Agent:** `p1b-w1` (Pod 1b, `algebraic_geometry`). **Round:** 2, workstream T-1
(`runs/round2/t1_auxpoly/`).
**Status:** `killed` (every audited variant is obstructed above
$\vartheta(C_7)=3.3176672073940954$; no candidate, `is_candidate=false`,
`gate_passed=false`). The obstruction and exact computations below are proved /
exact in the written-proof / exact-arithmetic sense.

**Task.** Find a genuinely new all-$d$ rate strictly below $\vartheta(C_7)$ from
higher-order slice-rank / partition-rank / multiplicity (Hasse-jet) / asynchronous
multidegree-in-slot certificates for the $C_7$ difference-set problem
$(I-I)\cap(\{0,\pm1\}^d\setminus\{0\})=\varnothing$.

## Verdict (one paragraph)

No variant beats $\vartheta(C_7)$; the whole closed-clique diagonal-fitting tensor
family is cut off by an exact floor $\operatorname{prank}(T)\ge (7/2)^d$ for every
order $k\ge2$ and every field (Theorem 1: contract $T(x,y,\dots,y)$ to a
$C_7^{\boxtimes d}$ fitting matrix and apply the fractional-Haemers / minrank bound
$(7/2)^d$). This is stronger than the Round-1 multidegree floor $5^d$ and works for
arbitrary (non-circulant, non-translation-invariant) $k$-tensors. Independently,
exact minimal degrees $D_{\min}(k,1)$ over $\mathbb F_7$ are $4,10,14,20,24$ for
$k=2,\dots,6$ (over $\mathbb F_5$: $2,6,8,12$ for $k=2,\dots,5$); the exact Tao
symmetric-split exponential rates are $6.156205,7,7,7,7$ ($C_7$) and
$3.834437,5,5,5$ ($C_5$), all above $\vartheta(C_7)$ resp. $\sqrt5$. The exact
$D_{\min}(5,1)=20$ and $D_{\min}(6,1)=24$ both give $D_{\min}/k=4.0$, outside the
beating windows $k=5:(3.68482,3.79212)$ and $k=6:(4.42178,4.55054)$.

## Theorem 1 (closed-clique diagonal-fitting partition-rank floor; written proof)

Let $F$ be any field, $d\ge1$, $k\ge2$, and $D_d=\{0,\pm1\}^d$. Let
$T\in F^{(\mathbb F_7^d)^k}$ satisfy:

1. $T(x_1,\dots,x_k)=0$ whenever some pair $x_i-x_j\notin D_d$ (i.e. the tuple is
   not a closed clique of $C_7^{\boxtimes d}$);
2. $T(x,\dots,x)\ne0$ for all $x\in\mathbb F_7^d$ (diagonal-nonzero).

Then, with $M_{x,y}:=T(x,y,\dots,y)$,
$$
\operatorname{srank}_F(T)\ge\operatorname{prank}_F(T)\ge\operatorname{rank}_F(M)
   \ge \operatorname{minrank}_F(C_7^{\boxtimes d})
   \ge \mathcal H_f^F(C_7^{\boxtimes d})
   = \mathcal H_f^F(C_7)^d = (7/2)^d .
$$

**Proof.** $M_{x,y}=0$ if $x-y\notin D_d$ and $M_{x,x}=T(x,\dots,x)\ne0$, so $M$ is a
fitting matrix of $C_7^{\boxtimes d}$. $M$ is obtained from $T$ by contracting
$k-2$ tensor factors to basis vectors, hence $\operatorname{rank}M\le$ any flattening
rank of $T\le\operatorname{prank}T\le\operatorname{srank}T$. For any independent
set $I$, $M|_I$ is diagonal with nonzero diagonal, so $|I|\le\operatorname{rank}M$.
The minrank/Haemers bound is Bucket 16/28: $\mathcal H_f^F(C_7)=7/2$ for every field
and fractional Haemers is multiplicative under strong product (Bukh–Cox), giving
$\operatorname{minrank}_F(C_7^{\boxtimes d})\ge(7/2)^d$. $\square$

Since $7/2=3.5>\vartheta(C_7)=3.3176672\ldots$, **no** such tensor can certify
$|I|<\vartheta^d$. This covers: the $s=1$ $k$-variable polynomial-method tensors
(any $k$, any degree), Tao symmetric splitting, every asynchronous multidegree-in-slot
split, all higher-order $3$-var/$4$-var/$k$-var partition-rank certificates, and the
translation-invariant multidegree/downset certificates of Round 1 (the $5^d$ floor is
weakened to the universal $(7/2)^d$ floor).

*Scope caveat.* Multiplicity-$s$ Hasse-jet tensors that are not themselves supported
on the closed-clique locus are handled separately by the exact degree barrier below;
the theorem applies to any simple derivative $Q=\partial^\delta P$ that is nonzero on
the whole diagonal.

## Exact minimal degrees $D_{\min}(k,1)$ (exact $\mathbb F_7,\mathbb F_5$ arithmetic)

$D_{\min}(k,1;G)$ is the minimal total degree of
$P\in\mathbb F_p[x^{(1)},\dots,x^{(k)}]$ with $P(x,\dots,x)=1$ for all $x\in\mathbb F_p$
and $P=0$ whenever some pair difference is not in $\{0,\pm1\}$ (i.e. $P$ vanishes on
non-cliques of $C_7^1$). With $t=x_1$, $y_i=x_i-x_1$ ($i=2,\dots,k$), the allowed set is
$\mathbb F_p\times B_{k-1}$ with $B_m=\{0,1\}^m\cup\{0,-1\}^m$. Expanding
$P(t,y)=\sum_{a=0}^{p-1}t^aP_a(y)$, each $P_a$ must vanish outside $B_m$; hence

$$D_{\min}(k,1)=E_p(k-1):=\min\{\deg P: \operatorname{supp}(P)\subseteq B_{k-1},\ P(0)=1\}.$$

| $k$ | $m=k-1$ | $D_{\min}(k,1)$ over $\mathbb F_7$ | over $\mathbb F_5$ | source |
|---:|---:|---:|---:|---|
| 2 | 1 | 4 | 2 | direct elimination (both) |
| 3 | 2 | 10 | 6 | direct elimination (both) |
| 4 | 3 | 14 | 8 | direct elimination (both) |
| 5 | 4 | 20 | 12 | exact invariant rank ($\mathbb F_7$,$\mathbb F_5$) |
| 6 | 5 | 24 | — | exact invariant rank ($\mathbb F_7$) |

**Method.** For $m\le6$, the group $S_m\times\{\text{global sign}\}$ has order
$2\,m!$ invertible mod 7 (2,4,12,48,240,1440 are all nonzero mod 7), so averaging any
feasible $P$ over the group yields an even symmetric feasible $P$ of no larger degree,
supported on $B_m$. In the even symmetric basis (monomial symmetric functions
$m_\lambda$ with $|\lambda|$ even, parts $\le p-1$), the first feasible total degree was
found by exact rank over $\mathbb F_p$: $m=1..5$ give $D=4,10,14,20,24$ with
$(\text{basis dim},\text{bad orbits},\text{rank bad},\text{rank augmented})=$
$(3,4,2,3),(15,23,13,14),(41,77,40,41),(107,201,105,106),(228,451,227,228)$.
For $m=1,2,3$ the direct full-monomial-basis elimination gives the same values; e.g.
$m=3,p=7$: $D=12$ (287 cols) full rank 287; $D=13$ (308 cols) full rank 308; $D=14$
(323 cols, 328 outside rows) rank_outside 322, rank augmented 323 → feasible.
The script recomputes all direct cases ($p=5,7$; $m=1,2,3$) in under a second; the
$m=4,5$ invariant-rank records are stored in `exact_dmin_snapshot.json`.
($k=7$, $m=6$, invariant run was stopped as too slow; no $k=7$ value is claimed.)

## Exact Tao symmetric-split rates

For $D=D_{\min}(k,1)d$, Tao's symmetric slicing gives
$|I|\le k\,N_p(\lfloor D/k\rfloor)$ with
$N_p(M)=\#\{\alpha\in[0,p-1]^d:\sum\alpha_i\le M\}$. The exponential base is
$\lim_d N_p(md)^{1/d}$ with $m=D/(kd)$:

- for $m\le (p-1)/2$: $\min_{0<u\le1}(1+u+\dots+u^{p-1})/u^m$;
- for $m>(p-1)/2$: $p$ (the cumulative count is almost all of $\mathbb F_p^{md}$).

| $k$ | $D_{\min}(k,1)$ | $D_{\min}/k$ | rate $C_7$ | rate $C_5$ |
|---:|---:|---:|---:|---:|
| 2 | 4 | 2.0 | 6.156204863 | 3.834437249 |
| 3 | 10 | 10/3 | 7.000000000 | 5.000000000 |
| 4 | 14 | 3.5 | 7.000000000 | 5.000000000 |
| 5 | 20 | 4.0 | 7.000000000 | 5.000000000 |
| 6 | 24 | 4.0 | 7.000000000 | — |

All $C_7$ rates exceed $\vartheta(C_7)$; all $C_5$ rates exceed $\sqrt5=2.2360679$
(calibration not killed). **Correction to a tempting number:** the symmetric saddle
formula $\min_{u>0}P(u)/u^{10/3}$ evaluates to $6.903170663$; it is not the cumulative
monomial-count rate for $m=10/3>3$ (Markov requires $u\le1$), where
$N_7((10/3)d)=7^{d(1-o(1))}$ and the true rate is $7$. The prior cycle19 `EG=7.0` is
the correct cumulative value. The brief's $6.903$ is the saddle value only.

### Optimistic Alon–Füredi window (lead cross-check)

Alon–Füredi gives only $D\ge4d$, so the optimistic $m=4/k$ rates are
$6.156205\,(k=2),4.800575\,(k=3),3.965093\,(k=4),3.431078\,(k=5)$ and for $k\ge6$ drop
below $\vartheta$ ($k=6:3.064802$, $k=7:2.798774$, …). To beat $\vartheta(C_7)$
(while staying above the verified lower endpoint $3.258840$), one needs
$D_{\min}(k,1)/k\in(m_{\mathrm{lower}},m_\theta)=(0.7369639,0.7584234)$; the $k=6$
window is $(4.421783,4.550540)$ and the $k=5$ window is $(3.684819,3.792117)$.
**Exact results:** $D_{\min}(5,1)=20$ ($20/5=4.0$) and $D_{\min}(6,1)=24$ ($24/6=4.0$)
are far outside; so the optimistic window is not realized for $k=5,6$. Any claimed
beating certificate at $k=6$ must have $D_{\min}(6,1)\in(26.53,27.30)$, i.e. integer
$27$, contradicted by the exact value $24$.

## Asynchronous multidegree-in-slot versions (no-go)

Assign separate degree thresholds $t_i\ge0$ to slot $i$. Slicing slot $i$ by
$|\alpha_i|\le t_i$ covers all monomials of total degree $\le D$ if
$\sum_i(t_i+1)>D$. With $\tau_i=t_i/d$, the resulting bound has exponential base
$\max_i\Gamma_{\mathrm{cum},p}(\tau_i)$. If every slot rate were below $\vartheta$
on $C_7$, then every $\tau_i<m_\theta=0.7584234$; coverage would require
$\sum_i(\tau_i+1)<k(1+m_\theta)$. For $k=2,\dots,6$ this upper bound is
$3.5168,5.2753,7.0337,8.7921,10.5505$, while the required values are
$D_{\min}(k,1)=4,10,14,20,24$ respectively — all impossible. Hence **no
asynchronous slot allocation beats $\vartheta$**; symmetric splitting is already
optimal for the cumulative count. (The script prints the table.)

## Multiplicity-$s$ (Hasse-jet) versions

**Formulation.** $P$ vanishes to Hasse order $s$ on every bad tuple (all Hasse
derivatives of order $<s$ vanish there) and its order-$<s$ diagonal Hasse block is
nonzero. This is strictly stronger than $s=1$: every derivative
$\partial^\delta P$ of order $<s$ is itself a simple fitting polynomial vanishing on
bad tuples, so the degree floor cannot decrease and the slice-rank tensor of any
simple diagonal-nonzero derivative still has the $(7/2)^d$ partition-rank floor.

**Fixed-$s$ multiplicity/CLP bases** (from prior audit Theorem G33(a)', recomputed
exactly as $\inf_{0<t<1}(1-t^{ps})/((1-t)t^2)$):

| $s$ | $C_7$ base | $C_5$ base |
|---:|---:|---:|
| 1 | 6.156204863 | 5.000000000 |
| 2 | 6.725432… | 6.609295… |
| 3 | 6.748637… | 6.733868… |
| $\infty$ | $27/4=6.75$ | $27/4=6.75$ |

All exceed $\vartheta(C_7)$ and $\sqrt5$; fixed $s$ only worsens the base. Scaling
$s=\alpha d$ is flagged open in prior art (`gen11_phase_d.md` G33(a)' part 3); all
shell-patching constructions have degree $\Theta(d^2)$ and there is no sub-$\vartheta$
construction. No multiplicity-$s$ variant gives an all-$d$ rate below $\vartheta$.

**Exact small Hasse-jet computation ($k=2$, $d=1$, unreduced monomials).** Let
$P\in\mathbb F_p[x,y]$ have all Hasse derivatives of order $<s$ vanish at every bad
point $(x,y)$ with $x-y\notin\{0,\pm1\}$, and some order-$<s$ Hasse derivative nonzero
at $(0,0)$. Exact rank over $\mathbb F_p$ (unreduced monomials $x^iy^j$, $i+j\le D$;
$D=0,1,\dots$ augmented by the diagonal jet rows) gives:

| $s$ | $D^{(s)}_{\min}(2,1)$ over $\mathbb F_7$ | $D/k$ | Tao rate $C_7$ | over $\mathbb F_5$ | Tao rate $C_5$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 2 | 6.156205 | 2 | 3.834437 |
| 2 | 8 | 4 | 7.000000 | 4 | 5.000000 |
| 3 | 12 | 6 | 7.000000 | 6 | 5.000000 |

Ranks at the first feasible degrees (cols, constraint rows, rank_bad, rank_aug):
$\mathbb F_7$: $(15,28,14,15),(45,84,44,45),(91,168,90,91)$ for $s=1,2,3$; $\mathbb F_5$:
$(6,10,5,6),(15,30,14,15),(28,60,27,28)$. Thus $D_{\min}^{(s)}(2,1)=4s$ ($\mathbb F_7$)
and $2s$ ($\mathbb F_5$); the multiplicity-$s$ degree grows, and the Tao rate jumps to
$7$ / $5$, so no sub-$\vartheta$ or sub-$\sqrt5$ rate appears.

## Calibration

$C_5$: $D_{\min}(2..5,1)=2,6,8,12$; rates $3.834437,5,5,5>\sqrt5=2.236068$, so no
bound kills $C_5$. The theorem allows any $(7/2)^d$ floor; for $C_5$ the analogous
fractional-Haemers value is $5/2=2.5>\sqrt5$ (also above target), consistent with
$\alpha(C_5^{\boxtimes 2})=5$.

## Prior-art overlap and closed buckets

Closest closed buckets: **11** (CLP/Tao slice rank on $\mathbb F_7^d$), **8**
(characteristic-$p$ $P_3$ slice rank), **2/16** (minrank/Haemers), also **6** and
**24**. Prior art used: `cycle19_packing.md:28` ($D_{\min}=4,10,14$ for $k=2,3,4$;
$C_5:2,6,8$; slice-rank floor 4 for all fields); `cycle25_algebra.md:92-113`
(Alon–Füredi $D\ge4n$); `gen11_phase_d.md:19-29` (multiplicity-CLP bases
$6.156,6.725,6.749\to6.75$); Round-1 `p1b-w3/proof_operations.md` Operations 1–10
(multidegree downset $5^d$, total-degree $7^d$). **Specific closed assumption
broken:** the total-degree / symmetric-split assumption is refined to exact
asynchronous slot degrees and multiplicity-$s$ jets; nevertheless every such
closed-clique fitting tensor collapses to the fractional-Haemers minrank floor
$(7/2)^d$. This is a kill/reduction, not a survivor candidate.

## Falsifier (smallest runnable check)

Find $k\ge2$, $d\ge1$, and a tensor $T$ on $(\mathbb F_7^d)^k$ supported on the
closed-clique locus (zero whenever some pair is non-adjacent) with nonzero diagonal
and $\operatorname{prank}(T)<(7/2)^d$; equivalently a $C_7^{\boxtimes d}$ fitting
matrix of rank $<(7/2)^d$ (which would contradict the fractional-Haemers minrank
bound). Or produce an exact $D_{\min}(k,1)$ with $k\ge6$ lying in the open window
$(k m_{\mathrm{lower}},k m_\theta)$: for $k=6$, $D_{\min}(6,1)=27$ (exact value is
$24$); for $k=7$, in $(36.11,37.16)$. The script's direct exact ranks for $m=1,2,3$
and stored invariant ranks for $m=4,5$ are the runnable counter-checks.

## Reproduce

```sh
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/t1_auxpoly/contrib/p1b-w1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

- `script.py` (offline, deterministic, ~0.9 s, prints one JSON object; reads
  `exact_dmin_snapshot.json`).
- `output.json` = exact captured stdout.
- `exact_dmin_snapshot.json` = exact rank records (direct $m\le3$, invariant
  symmetric $m=1..5$ for $\mathbb F_7$ and $m=1..4$ for $\mathbb F_5$).
- `evidence/` = extended computation notes / audit trail (see files there).
