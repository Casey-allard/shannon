# Seat S working notes (round 6) — theory drafts (moved into blackboard/r6_spectrum.md when final)

## Lemma S6-0 (shadow / box-cover form of H^n <= T)  [PROVED]
For any base graph H, n >= 1 and any graph T:
H^{⊠n} <= T  iff  there are maps sigma_j : V(T) -> Cliques(H) (j = 1..n) with
 (a) sigma_j(t) ∪ sigma_j(t') is a clique of H whenever t = t' or t ~_T t';
 (b) V(H)^n = ∪_t sigma_1(t) x ... x sigma_n(t).
Proof. (=>) given a cohomomorphism f, put sigma_j(t) = pi_j(f^{-1}(t)). If t = t' or t ~ t', then
f^{-1}(t) ∪ f^{-1}(t') is a clique of H^n (two of its vertices that were non-adjacent would map to
distinct non-adjacent vertices), and the projections of a clique of a strong product are cliques;
the union of projections is the projection of the union, so (a). (b): every vertex lies in its own box.
(<=) define f(p) = any t whose box contains p. If p != q are non-adjacent in H^n then some coordinate
j has p_j != q_j non-adjacent in H. If f(p) = f(q) = t or f(p) ~ f(q), (a) says
sigma_j(f(p)) ∪ sigma_j(f(q)) ∋ p_j, q_j is a clique: contradiction. So f(p) != f(q), non-adjacent. []

## Lemma S6-5 (tight split)  [PROVED]
If f : A -> B = ⊔_c B_c is a cohomomorphism, A_c := A[f^{-1}(V(B_c))], then A <= ⊔_c A_c and
A_c <= B_c. Hence vartheta(A) <= sum_c vartheta(A_c) <= vartheta(B), and if vartheta(A) = vartheta(B)
then vartheta(A_c) = vartheta(B_c) for every component c.
