# qd-p4-w17 proof notes and scope

## Rank inequality (exact, any field)

Let `S={0,1,6}` and `M_f[a,b]=f(a-b)` on `F_7^3`. If `A ⊆ F_7^3` is independent
in `C7^⊠3`, then for distinct `a,b∈A`, `a-b ∉ S^3` (else adjacent), so `f(a-b)=0`
(f is supported inside `S^3`). The diagonal entries are `f(0)≠0`. Hence
`M_f|_A = f(0)·I_A`, so `rank_F(M_f) ≥ rank(M_f|_A) = |A|`. Thus `|A| ≤ rank_F(M_f)`.

## No-go over `F_p`, `p≠7` (proved)

For `f:F_7^3→F_p`, extend scalars to `K=F_p(ζ_7)`. On the 343 character basis
`χ∈(Z/7)^3`, `M_f` is the convolution operator, eigenvalue
`λ_χ = Σ_{t∈S^3} f(t) ζ^{χ·t}`. Since `p≠7`, `7` is invertible in `K` and the DFT is
invertible; `f≠0` implies `λ` is not identically zero, i.e. the polynomial
`g(z_1,z_2,z_3) = Σ_{t∈S^3} f(t) z_1^{t_1}z_2^{t_2}z_3^{t_3}` (where `z_i=ζ^{χ_i∈μ_7}`)
is a nonzero function on `μ_7^3`. Multiplying by `(z_1z_2z_3)` yields a polynomial of
individual degree ≤2 in each variable; it is still nonzero on `μ_7^3`. By the
Alon–Füredi / Combinatorial Nullstellensatz grid bound, a nonzero polynomial with
`deg_{z_i}≤2` on a Cartesian grid of 7 values per coordinate is nonzero at least
`(7-2)^3=125` points. Hence `# {χ: λ_χ≠0} = rank_K(M_f)`? Precisely, `rank_K(M_f)` equals
the number of nonzero eigenvalues `λ_χ` (diagonalisable), hence `≥125`; rank is invariant
under scalar extension, so `rank_{F_p}(M_f)≥125`.

## Over `F_7` (computed, partial theorem)

`h(t)=(t-2)(t-3)(t-4)(t-5)=t^4+t^2+1` in `F_7[t]` takes values `(1,3,0,0,0,0,3)`
on `t=0..6`. The group-algebra element of the univariate convolution is
`H(x)=1+3x+3x^6` with `x=1+u`: `H(1+u)=u^2(3+4u+3u^2+4u^3+3u^4)`, so multiplication
has kernel dimension 2 and rank 5. `M_{h⊗h⊗h}=M_h^{⊗3}` gives `rank=5^3=125`.
This matches the `d=1` exhaustive min 5 and `d=2` symmetric min 25.

## Multi-copy closures (cited from prior campaign)

* `k=2`: any closed-clique fitting matrix for `C7^3` has rank `≥ H_f(C7)^3=3.5^3=42.875`
  (fractional Haemers, Bucket 2/16).
* `k=3` tensor at `d=1`: prior exact minimum total degree 10, min support count 5
  (`p1b-w3`), so the tensor lift is `≥5^d`; the k≤5 total-degree window is closed below
  `Γ_7(4/5)=3.431078>θ` (`t1_auxpoly` Round 2).
* Hasse multiplicity: reduced `s≥2` forces the zero polynomial (`4s>6` on a line);
  formal Hasse jets have rank `≥5^d`.
* `α(C7^3)=33` is the certified repository value (d=3 row); not re-proved here.
