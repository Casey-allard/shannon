# Fresh-eyes wildcard proposals (not yet tested)

Two independent agents were asked to re-read the program and propose a
genuinely new route. These are proposals only; no claim is accepted.

## Theory wildcard — positivity-aware Fourier-width lemma

For `p∈P_n=ker R_n∩Δ` at the `u1` face, let
`q_ξ=|(Fp)_ξ|² / ||Fp||₂²`.  Finite-group Rényi-2 uncertainty gives
`H₂(p)+H₂(q)≥n ln7`.  Hence the missing collision bound
`||p||₂²≤7^{-2n/3}` follows from the dual **Fourier-width lemma**

`H₂(q)≤(n/3) ln7` for every nonnegative `p∈ker R_n∩Δ`.

Equivalently, a quartic inequality on the full Fourier vector:
`Σ_ξ |\hat p(ξ)|^4 ≥ |G|^{5/3} ||p||₂^4` (equivalently normalized Fourier
mass cannot be spread beyond effective support `7^{n/3}`).

This differs from all killed routes: it is not a diagonal-atom/Gibbs bound,
not a degree-2 moment/PZ bound, not linear-code rigidity, not a
spectral/LSI gap assumption.  It uses positivity and the full Fourier vector.
The natural first test is an exact extreme-ray enumeration of the rational
polyhedral cone `C_3={p≥0: supp(Fp)⊆S_3}` at n=3, then checking
`H₂(q)≤ln7`.  If every extreme ray passes, test `n=6` and a cone
tensor-generation conjecture.

Confidence: equivalence solid; truth for nonlinear n=3 vertices 20–30%;
full all-n proof this campaign 5–10%.

## Computational wildcard — new equality engines and exact certificates

1. **m=4 theta-tight independent-line quotients.** For independent lines
   `H≤F7^4` with no nonzero multiple in `D_4={0,±1}^4`, form the 343-vertex
   Cayley graph `Q_H=C7^⊠4/H`.  Symmetry-reduced Delsarte LP gives five line
   orbit types with
   `theta(Q_H)=theta(C7)^4/7=17.307456172184565`; for these,
   `Theta(Q_H)=theta(Q_H)` would imply `Theta(C7)=theta(C7)`.
   A 100 s HiGHS run found an independent set of size ≥14 in one
   representative; `α≤17`.  First test: exact α for the five types, then
   `α(Q_H²)` (target ≥300 would be a serious signal).
   These quotient graphs are new; only their theta was previously screened.
2. **Period-7 quotient diagnostic (negative).** The exact 21-point optimum
   in Q_H² has a period-7 symmetry; its 343-vertex quotient Q' has
   α(Q')=3 but theta(Q')=6.168585526, whereas lifting forces
   Theta(Q')≤3.887790021.  So that obvious period quotient is not theta-tight.
3. **Proof-carrying interval branch-and-bound** for the exact n=2 global
   optimum and for `max ||p||²` on P₂.  No global interval tree has been run
   yet; it would turn the current numerical/DNN/local-KKT evidence into an
   exact rational certificate.
4. **Gibbs variational dual with local potentials** for the u1 entropy floor:
   maximize over translation-invariant 1- and 2-body potentials f the dual
   `E_p[f]+log Σ_x e^{-f(x)}` using the inner LP over P_n.  At n=3 compare
   with ln49; if strict below, entropy needs nonlocal terms.
