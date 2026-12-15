# Seat T working notes (round 5) — proofs referenced from blackboard/r5_theory.md

## N1. Wall-pinning lemma [PROVED]
Base graph G with a set H of heavy letters forming a clique (loops implicit). In any code C ⊆ V(G)^m (pairwise
non-confusable words), two distinct words cannot have the same light configuration (positions + labels):
they would agree on every light position and be heavy-vs-heavy elsewhere, hence confusable.
So a code is a set of light configurations plus a background map β(config) ∈ H^{non-light positions}.
Pattern codes: β constant on each gap and depending only on the label sequence. k-zone codes: β constant on each
gap ∩ zone. General codes: β arbitrary. Consequence: inside a pattern class (all supports), a wall strictly inside a
gap cannot float — two realisations differing only in the wall position are confusable. Walls must be pinned to
lights (plain patterns), to absolute positions (zones), to block phases (blocked patterns), or to geometry.

## N2. Decoration lemma [PROVED]
Decorated pattern = plain pattern whose lights carry fixed heavy words of radius r on each side (walls at bounded
offsets from the lights). For codes valid at every zone length (in particular every Poisson-limit family), a set of
decorated patterns is valid only if the underlying plain patterns (outer gap letters) are valid, and two decorations
of the same plain skeleton are always confusable (same support ⇒ differ only on heavies). Proof of the first claim:
any confusable plain arrangement is realised by decorated words whose lights are > 2r apart (every light then sees
the other word's OUTER gap letter) or tied (ties compare labels only; heavy-vs-heavy never separates). Hence
decorated codes ≤ plain codes, with weight loss from the spacing restriction. Bounded-offset walls are useless
asymptotically; they matter only through finite-length effects (e.g. the exact P*^4 optimum's words HDDB, DVBD).

## N3. Hierarchy lemma [PROVED]
An outer pattern code whose super-letters are inner-zone patterns of length m_z produces a word set that is a union
of products of inner pattern classes over fixed positions. Validity of all words ⇒ the set of tuples is independent
in G_{m_z}^{⊠k} (if two tuples were adjacent in every zone, combine the confusable realisation pairs zone by zone).
So zones-of-zones are capped by U's c(m_z): hierarchy is not an escape.

## N4. Blocked patterns PC(s, M) [PROVED facts]
Super-alphabet Σ_s = V(P*)^s with strong-product confusability; heavy super-letters H_s = {B,D}^s (a clique: B/D
are equal or adjacent in each coordinate). A blocked pattern of level ℓ = (λ ∈ (Σ_s∖H_s)^ℓ, g ∈ H_s^{ℓ+1}),
realised on every ℓ-subset of M super-positions.
(a) Nesting: PC(1, sM) ⊆ PC(s, M). A plain pattern's realisations at length sM split by "which lights share a block
    and at which phases" into blocked classes; inside a block the heavy positions before/after a light carry the
    plain gap letters of the gaps on either side (a light super-letter may contain a wall, e.g. "B a D" for s = 3);
    between blocks the gap super-letter is (g_i)^s. Each piece's realisations are plain realisations, the union is
    exactly the plain class, and pieces of a valid plain code are pairwise compatible because all words are
    pairwise separated (compatibility of two blocked classes = all realisation pairs separated).
(b) Ceiling: c^{(s)}(M) := ϑ_w(G^{(s)}_M)^{1/(sM)} ≥ c(sM) by the quotient lemma (each plain vertex ↦ the
    independent set of its pieces; plain adjacency ⊇ induced adjacency; shared pieces are closed twins).
    c^{(s)}(1) = ϑ_w(P*) because G^{(s)}_1 = P*^{⊠s} up to closed twins.
(c) Strictly larger: blocked classes contain words with walls inside gaps at phase-fixed positions (gap
    super-letter BD ⇒ background BDBD…; super-letter "hB" ⇒ wall right after a light). No plain class of a zone of
    length ≥ 2 contains a word with a non-uniform gap, so these words lie outside every plain zone family with
    zones ≥ 2.
(d) Corner (Poisson) form: s fixed, K → ∞. Every one-light super-letter is a light with a colour (its phase
    p ∈ Z_s) plus a local heavy context; a gap super-letter is a function g: Z_s → {B,D}; a light of phase p
    landing in a gap sees g(p). Multi-light super-letters are lower order in K. Each level-ℓ blocked pattern has
    Poisson weight (T/s)^ℓ/ℓ!. So blocking = splitting supports into s^ℓ parity classes, each with its own pattern
    family; a light of one class never ties with a light of a different phase, so cross-class arrangements are
    FEWER than plain arrangements. Blocking beats plain at level ℓ iff N_ℓ(s) > 2·s^ℓ, where N_ℓ(s) is the
    maximum number of mutually compatible self-feasible level-ℓ blocked patterns (plain: N_ℓ(1) = 2, r4 Lemma 3.1).

## N5. Zone ceiling at T → 0 [PROVED]
Lower: G(T) ⊇ induced pentagon Bbar – B|a|D – B|v|B – D|h|B – Dbar (cyclic order B,A,V,H,D) with Poisson weights
(1,T,T,T,1). Adjacencies: Bbar~B|a|D (a~B), B|a|D~B|v|B (tie a~v), B|v|B~D|h|B (tie v~h), D|h|B~Dbar (h~D),
Dbar~Bbar. Non-adjacencies: Bbar vs v-, h-patterns (v,h separate from B); Dbar vs a-, v-patterns; B|a|D vs D|h|B
(t<s: the a meets the left gap D of D|h|B; s<t: the h meets the left gap B of B|a|D; tie: a vs h — all separating). So
ϑ(G(T)) ≥ ϑ_w(C5[1,T,T,T,1]) = 1 + (4−2√2)T + O(T²). Upper: quotient lemma, ϑ(G(T)) ≤ lim ϑ_w(P_K)^{TK}/K^{TK}
= e^{(4−2√2)T}. Hence lim_{T→0} c(T) = 4 − 2√2. Numerically the whole level ≤ 1 zone graph has slope 1.171622.

## N6. Sign-revelation form of the corner [PROVED]
P_K letters as (type, value): B = (heavy,+), D = (heavy,−), A = (light,+), H = (light,−), V = (light,0).
Separation at a coordinate iff: both light with values +/− (A vs H); exactly one light and its value differs from
the heavy's value (A vs D, H vs B, V vs B, V vs D); never when both heavy. So x ≁ y iff ∃ t ∈ L_x ∪ L_y with
σ_x(t) ≠ σ_y(t), where a V-light counts as "equal" to any other light (V~A, V~H, V=V).
Every 4-letter restriction is a perfect graph (an induced P4) with α_w = K+1 (P_K) or 367 (P*: max over the five
restrictions = 367 in each case); so every gain over 367 uses all five letters.

## N7. Product-event (Bollobás–Tuza) bounds equal χ̄_f [PROVED]
Any bound of the form "assign each word x an event E_x = ∩_t E_{x_t} in a product space, with E_x ∩ E_y = ∅ for
separated x, y" gives Σ_x ∏_t P(E_{x_t}) ≤ 1, and the per-coordinate events form a random clique of the
confusability graph; optimising gives χ̄_f(P_K) = K + 3/2 (corner constant 3/2) and χ̄_f(P*) = 742/2 = 371. The Tuza
inequality for weakly cross-intersecting set-pair systems is this bound in the sign encoding
(A_x = {(t, −σ_x(t)) : t ∈ L_x}, B_x = graph of σ_x). Any sub-ϑ route must correlate positions.

## N8. ϑ-optimal matrix is entrywise nonnegative at the corner and on P* [NUMERICAL, CLARABEL]
min X_ij ≥ −4e-12 (solver noise) for K = 2…10⁴ and P*. Hence X^{⊗m} is feasible for Schrijver's ϑ′ (and every
doubly-nonnegative strengthening) of the m-th power with value ϑ^m: ϑ′(P_K^m) = ϑ(P_K)^m. Nonnegativity
strengthenings are blind here, as on C7 (Stage 37 autopsy: X_1(C7) ≥ 0).

## N9. Corner type of ϑ and the intensity identity [NUMERICAL / PROVED]
Marton type of ϑ_w(P_K): K·p(light) → 1.1720 at K = 10⁴ (→ 4−2√2), light subtype (A,V,H) → (1/4, 1/2, 1/4).
Identity [PROVED, calculus]: for any scalable code family with Poisson generating function F(T), at the optimal
zone length T*, (d/dT) log F = (1/T)·E_w[#lights] equals log F(T*)/T* = c. So the weighted mean light intensity of
an optimal-length code equals its corner constant (checked on Π₅: F′/F = 1.1036 at T = 1.784, c = 1.1034).

## N10. Subadditivity closure from two certificates [PROVED reduction]
c(n)^n ≤ c(a)^a c(n−a)^{n−a} (U's subadditivity). With c(1..5) certified and c(6) ≤ 367.5496, c(7) ≤ 367.5415,
c(8) ≤ 367.5344 (pending certificates), splits n = 8 + r give c(9..15) ≤ 367.5404, .5438, .5459, .5451, .5452,
.5409, .5377 and all n ≥ 16 by induction (n = 8 + (n−8)): every zone length ≥ 7 is below 367.549380.

## N11. Second-order corner coefficient [NUMERICAL]
Levels ≥ 3 change ϑ(G(T)) by O(T³) (monotonicity + subadditivity). Level ≤ 2 zone graph: a₂ = 0.6765,
γ₂ = (4−2√2)²/2 − a₂ ≈ 0.0098, c(T) = 4 − 2√2 − γ₂ T + O(T²).

## N12. Marton type ceiling [standard duality, NUMERICAL use]
log ϑ(G,P) = min_u [log ϑ_u(G) − Σ P log u]; codes of constant type P have rate ≤ exp(Σ P log w + log ϑ(G,P)).
Used heuristically on the weighted type of zone codes (concentrates under concatenation).
