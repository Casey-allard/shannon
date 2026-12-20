# Independent verification of the degree-3 (NPA-2) symmetry reduction

Task: `task-13` (`npa2-verifier`), tree `tree-2741210b4d3f76c9`.
Campaign: `research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close`.

- Independent verifier: [`checks/npa2_verify.py`](../checks/npa2_verify.py)
- Raw result: [`results/npa2_verify.json`](../results/npa2_verify.json)
- Run (CPU only, no GPU, no writes outside the three allowed files):

```bash
cd research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
python3 -B -W error checks/npa2_verify.py
# optional slow independent SDP evidence: append --independent-sdp
```

The verifier shares no code with `checks/npa2_sdp.py`. It independently derives
the orbit/representation reduction, builds full unreduced moment and localizing
matrices at small `m`, checks their symmetry decomposition, and reads the
specialist's JSON only for auditing its reported witness/residuals.

---

## 1. Bottom line

1. **The structural reduction is correct and independently reproduced.**
   - Unrestricted CLMW ensemble form E, `G = C7 ⊠ C7`: pair-orbit count 10,
     ordered vertex-triple orbits 325 (`Aut(G)`) and 109 (`Aut(G) x C3`);
     Hermiticity reversal fixes 37 orbits in each of the three message
     families; zero products kill 117 two-equal and 55 all-distinct orbits;
     nonzero third-moment real parameters `109+208+54 = 371`.
   - Including the 21 level-1 slots `(p, a_0..a_9, b_0..b_9)` gives **392
     parameter slots**. Three of those (`b` on the three closed pair orbits)
     are fixed to zero, so the affine feasible set lives in **389 free real
     parameters**. (The number 392 is a slot count, not the dimension of the
     affine hull; this is harmless if stated.)
   - D4 multiplicities are `(10, 3, 6, 6, 12)`; the ten localizing block
     orders are exactly `21, 6, 12, 12, 24` (S_{m-1}-trivial) and
     `10, 3, 6, 6, 12` (S_{m-1}-standard), total block order 112.
   - Full `M` and `L` reconstructed from reduced blocks at `m=2` (5 trivial
     blocks) and `m=3` (10 blocks) agree with direct assembly of the full
     matrices to `<= 6e-14` (most quantities `~1e-15`); PSD/spectrum
     equivalence holds. At `m=2` the standard S_m sector is absent.
   - The lead's `Q_E` hint is verified: with `r:(a,b)->(-b,a)`,
     `s:(a,b)->(a,-b)`, `P_+=(U_r+iI)/(2i)`, an orthonormal basis `Q_E`
     (49x12) of `im(P_E P_+)` satisfies `U_r Q_E = i Q_E`; the +i eigenblock
     `Q_E^H L Q_E` equals the real-basis E block to `2e-14` at `m=11`.

2. **Exact corrections to the specialist's derivation/script.**
   - **Missing level-2 sum consistency:** the first script omitted
     `S_a = S_b`, i.e. `sum_d n_d a_d = sum_d n_d b_d`. It is independent of
     the 23 third-moment sum-identity rows. The specialist added it after an
     early audit message; the final script contains it.
   - **Weak scalar bound:** `S <= N p` is valid but much weaker than the true
     operator bound **`S <= p`**. Derivation (exact):
     `S := sum_d n_d a_d = tau(H A_{i,v})` for every site `(i,v)`, so summing
     over `v` gives `N S = tau(H^2)`. Since `H = sum_u A_{i,u}` is PSD and
     `Tr H = 1`, `0 <= H <= I`, hence `tau(H^2) <= tau(H) = N p` and
     **`S <= p`**. The specialist added `S <= p` after the early audit message.
   - **Additional valid pair bounds:** `tau(A_a A_b) <= tau(H A_b) = S` for
     every pair (same or different message), hence `a_d <= S` and `b_d <= S`.
     These are valid (`0 <= A_a <= H`) and the specialist added them too.
   - **Validation caveat:** the original `validate_against_full` drew
     unconstrained Gaussian `x`, but full `L`/`M` hard-zero different-message
     closed pairs and zero-product third orbits while the block coefficient
     arrays still carry `b_d` on closed pair orbits. Random `x` can therefore
     show a spurious spectrum mismatch; restrict validation `x` to the
     nullspace of the equality rows (`b_closed=0`, `S_a=S_b`, third-moment
     sum identities). This does not affect the feasible-set definition once
     the equality constraints are imposed, but it affects reported
     validation residuals.
   - **392 vs 389:** see above; the 392 slot count is standard in the
     specialist's naming but the 3 fixed `b` slots are not free parameters.

3. **Numerical status at the time of this writing (honest, not an exclusion).**
   With the corrected equalities and all valid inequalities above, my own
   independent SCS run at `m=11` finds positive-`p` near-feasible points:
   - fixed `p=0.001`, SCS `eps=1e-8` (`optimal`, 1.0 s):
     `N p=0.049`, `S=5.7177265e-5`, max equality residual `2.426e-12`,
     minimum block eigenvalue `-1.5516e-8`, `min a=3.3848e-10`,
     `min b=-1.3497e-13`, `a_0/S=0.99953`, `S/(N p^2)=1.16688`
     (so `H=I/d` is not being enforced: scalar-H would give `S=Np^2`);
   - max `p`, SCS `eps=1e-5` (`optimal_inaccurate`, 29.2 s):
     `p=0.005260188`, `N p=0.25775`, `S=0.001359886`,
     `S/(N p^2)=1.00301`, max equality residual `1.047e-8`,
     minimum block eigenvalue `-3.786e-5`, `min a=-1.245e-5`,
     `min b=-5.82e-10` (residual caveat).
   `p=0.02` (near the trivial bound `1/N=0.020408`) is declared infeasible by
   SCS. Thus the degree-3 localizing relaxation has positive-`p` near-feasible
   evidence at `m=11` but provides **no certified exclusion**; the numerical
   residuals preclude a rigorous feasible certificate from these runs alone.
   The specialist's final JSON/notes audit is recorded in §6 and §10.

The structural PASS/FAIL matrix is in §7.

---

## 2. Restriction-free moment system (form E)

`G=C7⊠C7` on `V=Z7^2`; `u≃v` means `u=v` or Chebyshev distance 1
(closed 3x3 neighborhood). The unrestricted CLMW ensemble is:

- finite dimension `d`, `H⪰0`, `Tr H=1`, `A_{i,u}⪰0` (`i=1..m`, `u∈V`);
- `sum_u A_{i,u}=H` for every `i`;
- `A_{i,u} A_{j,v}=0` for `i≠j` and `u≃v`.

No idempotence (`A²=A`), no commutation with `H` or between `A`'s, and no
`H=I/d` are assumed. The moment formulation below only uses degree≤2 trace
identities from `sum_u A_{i,u}=H`, PSD Gram matrices, trace cyclicity and
Hermiticity, plus the degree-2 zero products (multiplied by one operator for
degree-3 zeros). In particular:

- a monomial `A_a` is merely PSD; `A_a²` is only used through
  `a_0=tau(A_a²)` and no `A_a²=A_a` identity is imposed;
- no commutator relation is imposed (third moments remain complex and are only
  constrained by tracial Hermiticity);
- `H` is allowed to be non-scalar: if `H=I/d` then `S=N p²`; the positive-`p`
  near-feasible points above have `S/(N p²)≈1.17` at `p=0.001`, so scalar-`H`
  is not enforced by the relaxation.

With `tau(X)=Tr(X)/d`, `tau(1)=1`:

```
p       = tau(A_a)                         (independent of site)
a_d     = tau(A_{i,u} A_{i,v})             same message, v-u in pair orbit d
b_d     = tau(A_{i,u} A_{j,v})             i!=j, d=orb(v-u); b_d=0 on closed d
T_{abc} = tau(A_a A_b A_c)                 a,b,c sites
M[0,0]=1; M[0,a]=M[a,0]=p; M[a,b]=tau(A_a A_b)
L[b,c]  = tau(A_b A_{a0} A_c),  a0=(message 0, vertex 0), L[0,0]=p
          L[0,b]=L[b,0]=tau(A_{a0} A_b)=M[a0,b]
```

Traciality and Hermiticity give
`T_{abc}^* = T_{cba}` and `T_{abc}=T_{bca}=T_{cab}`. After group averaging
over `S_m x Aut(G)` the moments are invariant; all sites are one orbit so one
representative localizing matrix `L_{a0}` suffices (every other `L_a` is a
unitary conjugate, and `L_H=sum L_a` adds no new constraint).

The exact zero-product orbit rules used independently:

- degree 2: `b_d=0` for `d∈{(0,0),(0,1),(1,1)}` (3 closed pair orbits);
- exactly-two-equal canonical pattern `(i,i,j)` with vertices `(u,v,w)`,
  `i≠j`: `T=0` if `v≃w` or `w≃u`;
- all-distinct `(i,j,k)` with vertices `(u,v,w)`: `T=0` if any of
  `u≃v`, `v≃w`, `w≃u`;
- all-equal: no zero-product rule.

All degree≤2 trace identities from `H_i=H_j` (`H_i=sum_u A_{i,u}`):

- degree 1: trivial (`N p=N p`);
- degree 2: `sum_u tau(A_{i,u}A_{j,v})` independent of `i` gives
  `S_a=S_b`, with `S_a=sum_d n_d a_d`, `S_b=sum_d n_d b_d`;
- degree 3: for each word `B=A_{j,v}A_{k,w}`,
  `F(i)=sum_u T_{i,u;j,v;k,w}` independent of `i`. By `S_m` symmetry the
  cases reduce to (a) `j=k` same-message pairs (compare all-equal i=j vs
  two-equal i≠j) and (b) `j≠k` distinct-message pairs (compare
  i=j, i=k, and i distinct from j,k; for m=2 only two classes). By
  `Aut(G)` symmetry, 10 pair-orbit representatives `(u,v)` suffice.

My independent linear-equality assembly has **34 complex rows = 35 real rows**
(most rows real; a few pure imaginary), rank **27** over Q/mod-p and over
SVD, decomposed as **3 (b closed) + 1 (S_a=S_b) + 23 (third-moment sum
identities)**. Nullspace dimension after equalities: `392-27=365`. At `m=2`
the system has 21 real rows of rank 20 in 338 slots; at `m=3` it has 35 real
rows of rank 27 in 392 slots (consistent with the m=11 rank).

Additional valid scalar inequalities used in the independent cross-check:
`p≥0`, `N p≤1` (`N p=tau(H)=1/d`), `a_d≥0`, `b_d≥0`, `S≤p`,
`a_d≤S`, `b_d≤S`. None of these assumes scalar `H`; the last three are the
exact `0≤A_a≤H≤I` bounds.

---

## 3. Orbits and representation reduction

**Pair orbits** (`Aut(G)` on vertex pairs) in lexicographic order:
`(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)` with counts
`1,4,4,4,4,8,8,4,8,4`; closed orbits are the 0th, 1st and 4th.

**Vertex triples under `Aut(G)`:** 325 orbits (Burnside: `(2401+3+4·49)/8 =325`).
Under `Aut(G) x C3` (trace cyclic rotation): 109 orbits. Reversal maps:
- all-equal/all-distinct: `(u,v,w)->(w,v,u)`; 37 fixed orbits among 109;
- exactly-two-equal: canonical `(i,i,j)` vertices `(u,v,w)` with swap
  `u<->v`; 37 fixed orbits among 325.
Zero-product set is reversal-invariant; fixed zeros: 7 in the two-equal
family, 21 in the all-distinct family. Nonzero families: 109 (same), 208
(two), 54 (distinct) = 371 real third-moment parameters. `543-371=172`
third-moment real parameters are killed by zero products (same as the 172
zero orbit variables, because each family has 37 self-reverse orbits).

**D4 (point stabilizer of vertex 0).** With `r(a,b)=(-b,a)`,
`s(a,b)=(a,-b)` (order 8, `s r s=r^{-1}`). Character table for
`A1,A2,B1,B2,E` gives isotypic multiplicities on `C[V]`:
`(10,3,6,6,12)` (checked independently via projectors and an explicit
intertwining basis). The algebra `End_{D4}(E⊗M)=End(M)⊗I_E` explains why only
one E component is needed for the multiplicity block; equivalently, use the
complex +i eigenspace basis.

For the fixed site `a0=(0,0)`, the index space decomposes under
`H=S_{m-1} x D4` as
`triv_{S}⊗[C ⊕ 2V] ⊕ std_S⊗V`; with `V≅⊕_ρ (C^{cρ}⊗ρ)` this gives:
- S_{m-1}-trivial block for ρ: size `δ_{ρ,A1}+2 cρ`;
- S_{m-1}-standard block for ρ: size `cρ`.
Thus ten block orders exactly as claimed (total 112). The standard block is
copied over the `m-2` standard coordinates of `S_{m-1}`; for ρ=E it is also
copied over the two real carrier components (or, in the complex `Q_E` basis,
`Q_E^H L Q_E` is the single 24/12-size Hermitian block and the -i part is
unitarily equivalent).

**Lead-hint check.** `P_+=(U_r+iI)/(2i)` gives a 12-column orthonormal
`Q_E` with `U_r Q_E=i Q_E`; `Q_E^H L Q_E` matched the real-basis E block at
m=11 to `1.96e-14` (standard `1.60e-15`, cross/off-block `<=9.2e-16`). The
specialist's `build_d4_adapted` uses the conjugate reflection
`s=(a,b)->(b,a)` and a real matrix-coefficient basis `(V0,V1=(U_r V0))`;
this is an equivalent D4 realization (intertwining errors `<=6.7e-16` in its
own run and independently `<=5.2e-16` in my separate basis). For its E basis,
`Q_E=(V0-iV1)/sqrt2` is a valid +i eigenbasis and `V0^T L V0 = Q_E^H L Q_E`;
the same identity holds for my basis. No block-order or rank discrepancy was
found.

---

## 4. Reconstruction tests at m=2, m=3 and invariance at m=11

I built real orthonormal adapted bases `Q_L` (H=S_{m-1}xD4) and `Q_M`
(S_m) and extracted canonical blocks from `Q^T L Q` / `Q^T M Q`. For random
vectors in the nullspace of all equalities:

| test | m=2 worst | m=3 worst |
|---|---:|---:|
| `Q_L` orthonormality (`I-Q^TQ`) | 1.1e-15 | 1.1e-15 |
| `L` off-block leakage | 1.16e-15 | 1.60e-15 |
| repeated same-type block mismatch | 6.7e-16 | 9.9e-16 |
| `L` reconstruction from blocks | 1.48e-15 | 1.27e-15 |
| `L` Hermiticity | 0.0 | 0.0 |
| `L` spectrum vs block union | 2.66e-14 | 5.51e-14 |
| `M` off-block leakage | 4.2e-17 | 9.3e-17 |
| `M` repeated-block mismatch | 0.0 | 4.4e-16 |
| `M` reconstruction | 4.4e-16 | 4.4e-16 |
| `M` triv/std vs closed formulas | 2.2e-16 | 4.4e-16 |

At `m=2` only the five S_{m-1}-trivial block types exist (`21,6,12,12,24`);
at `m=3` all ten (`+10,3,6,6,12`) appear because `S_2` has a standard
representation. Full `M`/`L` are exactly invariant under message swaps and
lattice generators (residual 0.0 for the tested generators; `Q^T L Q`
block-diagonal leakage `<= 1.6e-15`). The independently assembled reduced
coefficient blocks match direct full-space projection:
`1.40e-15` (m=2), `2.22e-15` (m=3), `4.80e-14` (m=11). All 10 block
coefficient matrices are Hermitian before symmetrization to `<=1.4e-15`.

---

## 5. What the relaxation does and does not say

- The SDP constraints are exactly the degree-3 localizing/tracial moment
  consequences of E: `M⪰0`, `L_{a0}⪰0`, all sum identities, all zero-product
  identities, plus valid scalar operator bounds. There are no degree-4
  identities, no projectivity, no commutation, and no `H=I/d`.
- `L_{a0}⪰0` plus sum identities covers the localizing matrix at every site
  after symmetry averaging; `L_{H}=sum_u L_{(i,u)}⪰0` is a sum of these and
  adds no new constraint. `H-A_{i,u}=sum_{v≠u}A_{i,v}⪰0` is likewise a sum of
  already-PSD localizing matrices, so no separate "upper localizing" matrix
  is needed at this level.
- Positive `p` at `m=11` is **relaxation feasibility**, not a quantum code;
  negative `p` residue or an SDP dual certificate would be needed to exclude
  `m=11`. No such exclusion is currently supported.

---

## 6. Audit of `npa-specialist` artifacts

At the time of the structural verification the specialist script
`checks/npa2_sdp.py` (read-only audit; it is outside my write scope) had:

- counts `VO=325`, `CY=109`, `zero_two=117`, `zero_dist=55`,
  `npar=392` for m=3,10,11; `D4_multiplicities=(10,3,6,6,12)`;
- correct localizing block formulas (checked against my independent full
  projection and lead `Q_E` relation);
- three substantive issues found and reported in early audit messages:
  missing `S_a=S_b`, weak `S<=Np` (should be `S<=p`), and random-`x`
  validation with `b_closed` not zeroed. The script was updated at
  14:22 local time to add `S_a==S_b`, `S<=p`, and `a_d,b_d<=S`; the
  validation caveat remains a caution.
- `build_sum_constraints` initially had 48 real rows of rank 23 (degree-3
  rows only). The final script/JSON adds the level-2 row: **50 real rows,
  rank 24** (`symmetry_validation` reports this); adding the independent
  `b_closed` (3) gives the full rank 27. Do not confuse the specialist's
  "sum_identity_rank=24" with the rank of *all* linear moment equalities.

At the closing time of this verification (2026-12-20 ~14:33 local),
`results/npa2_sdp.json` and `notes/npa2_sdp.md` were **not present**, and
`checks/npa2_sdp.py` was last modified at 14:33 (1077 lines, 39818 bytes;
it had been 1030 lines at 14:22:10 when the first corrections were verified,
and at 14:33 acquired an `assemble_sdp2`/`column_norm_scale` scaling helper
while retaining `S_a==S_b`, `S<=p`, and `a_d,b_d<=S`). The specialist's long
SCS `pfix in [0.005,0.002,0.001,0.0005]` run was still in progress.
Therefore no numerical witness, dual certificate, or exact
rational certificate from the specialist could be audited at close; the
machine-readable field `extra.solver_audit` in `results/npa2_verify.json`
records `{"present": false, ...}` and the 29 independently passed checks are
all structural/derivation checks plus the independent SCS evidence in §1.3.
If `results/npa2_sdp.json` appears later, rerun the verifier; its
`audit_solver_results` will map the witness into my independent parameter
order via orbit representatives, rebuild all constraints/blocks with my own
code, and append the witness audit and a `solver_witness_*` PASS/FAIL check.
The script audit above (corrected `S_a==S_b`, `S<=p`, `a_d,b_d<=S`, D4 bases,
10 block orders, rank-23 degree-3 rows) was already completed from the
available script at close.

**Addendum (after task-13 reopening).** The specialist files appeared at
14:40–14:42 local; `results/npa2_sdp.json` was audited and the note's
residual typo/overclaim qualified in §10. The "not present" statement above
is retained only as the historical state at the first close (14:33).

---

## 7. PASS/FAIL matrix (independent checks)

All 29 structural checks plus 9 addendum audit checks pass
(`results/npa2_verify.json`: **38 PASS, 0 FAIL**).

| # | check | verdict | evidence |
|---:|---|---|---|
| 1 | 10 pair orbits, counts `[1,4,4,4,4,8,8,4,8,4]` | PASS | independent enumeration |
| 2 | closed pair orbits `(0,0),(0,1),(1,1)` | PASS | enumeration |
| 3 | D4 order 8 and `srs=r^{-1}` | PASS | group closure |
| 4 | D4 fixed-point counts | PASS | 49 for id, 1 for rotations r,r²,r³, 7 for 4 reflections |
| 5 | D4 multiplicities `(10,3,6,6,12)` | PASS | projectors; independent basis |
| 6 | D4 bases orthonormal/intertwining | PASS | max errors `<=6.7e-16` |
| 7 | `Q_E` +i eigenbasis rank 12, `U_r Q_E=iQ_E` | PASS | `8.9e-16`/`3.6e-16` |
| 8 | ten block orders `21,6,12,12,24,10,3,6,6,12` | PASS | representation decomposition |
| 9 | triple orbits 325 / 109 | PASS | independent orbit enumeration |
| 10 | reversal fixed 37 in each family; involutions | PASS | all three families |
| 11 | zero orbits 117 (two) + 55 (dist), rev-invariant | PASS | counts and involution check |
| 12 | parameter slots 392 (371 third + 21 level-1) | PASS | 3 `b` closed fixed → 389 free noted |
| 13 | third slots `543=109+325+109`; 172 killed | PASS | orbit count |
| 14 | full m=11 equality system: 35 real rows rank 27 | PASS | mod-p and SVD agree |
| 15 | rank split `3+1+23=27` | PASS | exact row subsets |
| 16 | m=2/m=3 rank consistency | PASS | 20/338 and 27/392 |
| 17 | adapted bases orthonormal (m=2,3,11) | PASS | `<=3.1e-15` |
| 18 | block-type decomposition into repeated copies | PASS | 60 groups at m=11, 540 columns |
| 19 | reconstruction m=2 (5 trivial blocks) | PASS | worst residual `2.7e-14` (spectrum) |
| 20 | reconstruction m=3 (10 blocks) | PASS | worst residual `5.6e-14` (spectrum) |
| 21 | full L is H-invariant at m=11 | PASS | generator residuals 0.0 |
| 22 | full M is S_m x Aut(G)-invariant at m=11 | PASS | generator residuals 0.0 |
| 23 | E block via lead `Q_E` hint (m=2,3,11) | PASS | errors `2e-14`/`1.6e-15` |
| 24 | independent block coeffs Hermitian/sizes | PASS | asym `<=1.4e-15` |
| 25 | independent coeff vs full projection m=2 | PASS | `1.4e-15` |
| 26 | independent coeff vs full projection m=3 | PASS | `2.2e-15` |
| 27 | independent coeff vs full projection m=11 | PASS | `4.8e-14` |
| 28 | no projectivity/commutation/scalar-H relations | PASS | derivation/code audit; see §2 |
| 29 | corrected independent SDP near-feasible at p>0 | numerical witness only | §1.3 and JSON; residuals not a rigorous certificate |
| 30 | specialist `results/npa2_sdp.json` present/parseable | PASS | top-level schema with m11 witness entries |
| 31 | fixed p=0.001 witness rebuilt/matches reported | PASS | residual diff `<=1.4e-20`; block eigen diff `<=5.6e-12` |
| 32 | fixed p=0.001 witness numerically near-feasible | PASS | min block eig `-1.527e-8`; eq `1.65e-12`; PSD within `1e-8` false (matches report) |
| 33 | fixed p=0.001 reported PSD threshold consistent | PASS | reported false = independent false |
| 34 | fixed p=0.0005 witness rebuilt/matches reported | PASS | residual diff `<=1.7e-21`; block eigen diff `<=1.3e-12` |
| 35 | fixed p=0.0005 witness numerically near-feasible | PASS | min block eig `-1.920e-9`; eq `3.82e-13`; PSD within `1e-8` true |
| 36 | fixed p=0.0005 reported PSD threshold consistent | PASS | reported true = independent true |
| 37 | 0.0005 reported full 540x540 M/L checks match | PASS | max diff `2.17e-20`; dims 540; herm/imag 0 |
| 38 | clique localizing redundancy independently verified | PASS | Q clique; site spectra equal to `a0` to `4.5e-22`; sum min eig `-2.849e-9`; clique-zero third moments 0 |

---

## 8. Exact corrections (ready to apply to specialist notes/results)

1. If `npa2_sdp.md` or its JSON still says `S<=N*p`, replace by
   `S<=p` (and keep `N p<=1`). The proof is: `tau(H)=N p`, `tau(H^2)=N S`,
   `0<=H<=I` ⇒ `N S<=N p`.
2. The final `symmetry_validation` reports `sum_identity_rows=50`,
   `sum_identity_rank=24` (level-2 row + degree-3 rows); total linear
   equality rank is **27** = 24 + 3 (`b` closed). The earlier 48/23 count
   was the degree-3 subset before the level-2 row was added.
3. State the 392 count as **392 parameter slots (389 free after the three
   fixed `b` closed variables)**; this is not a contradiction, but the affine
   dimension is 389.
4. If reporting a `validate_against_full` residual, say it was evaluated on
   a point satisfying the equality constraints (or project `b_closed=0`);
   unconstrained random `x` tests the wrong object because full `L`/`M`
   hard-zero closed different-message entries.
5. Do not describe `p>0` near-feasibility as an exact `m=11` pseudo-moment
   witness or as a proof that the relaxation does not exclude `m=11`; the
   SCS witness has a negative eigenvalue at the `1e-9` to `1e-8` level.
   SCS residuals should be reported with the numeric witness; a rigorous
   exclusion would need an exact/rational dual certificate (or a much
   tighter and independently certified bound).

---

## 9. Reproduction and dependency notes

- Independent verifier requires only `numpy`; the optional `--independent-sdp`
  additionally uses `cvxpy` and `scs` (both present in the environment).
- No GPU (`CUDA_VISIBLE_DEVICES=""`); BLAS/OMP threads fixed to 1;
  `PYTHONDONTWRITEBYTECODE=1`; no `__pycache__` files were created in my scope.
- Only the three allowed files were written:
  `checks/npa2_verify.py`, `results/npa2_verify.json`, `notes/npa2_verify.md`.

---

## 10. Addendum: audit of specialist final JSON and notes (14:40–14:42)

The specialist's `results/npa2_sdp.json` and `notes/npa2_sdp.md` appeared
after the first close. `results/npa2_verify.json` now contains the fresh
audit in `extra.solver_audit`; the final run has **38 PASS, 0 FAIL**.

### 10.1 Mapping and independent rebuild

The JSON stores witnesses at `m11.fixed_p_SCS["0.0005"].x_vector` and
`m11.fixed_p_SCS["0.001"].x_vector` (length 392). I mapped each into my
independent parameter order via `Aut(G)` orbit representatives (zero
mapping mismatches, using the solver's orbit labels only as labels) and then
rebuilt **all** constraints and the ten localizing blocks with my own code.
All reported residuals match:

- residual differences (p, S, Np, S-p, S_a-S_b, sum residual, b_closed,
  min a, min b): `<=1.4e-20` (0.001) and `<=1.7e-21` (0.0005);
- block min/max eigenvalue differences: `<=5.53e-12` (0.001) and
  `<=1.28e-12` (0.0005). The tiny `M2_std` difference is from the nonzero
  `b_closed ~1e-13` carried in the reduced block vs hard-zeroed full M.
  My D4 generator is `s:(a,b)->(a,-b)`, the specialist's is
  `s:(a,b)->(b,a)`, so the labels **B1 and B2 are interchanged**; matching
  spectra requires comparing my B1 with their B2 and vice versa. Under that
  interchange every reported block eigenvalue agrees to solver roundoff.
- both witnesses satisfy the corrected linear equalities to `1e-12` and
  `3.8e-13`, and the valid constraints `a_d,b_d<=S`, `S<=p`, `Np<=1` are
  satisfied (max `a/S=0.9995`, `b/S<=0.047`).

Independent values:

| quantity (m=11) | p=0.0005 witness | p=0.001 witness |
|---|---:|---:|
| p | 0.000500000000000013 | 0.00100000000000034 |
| S | 1.40950860354513e-5 | 5.63838083120541e-5 |
| Np | 0.0245000000000006 | 0.0490000000000168 |
| S_a - S_b | -3.82380003447e-13 | -1.65322063764e-12 |
| full equality residual | 3.82380001753e-13 | 1.65322063764e-12 |
| max abs b_closed | 1.4887857215e-13 | 6.4367679756e-13 |
| min a_d | 1.2250148584e-10 | 5.0076142434e-10 |
| min b_d | -1.4887857215e-13 | -6.4367679756e-13 |
| max a_d/S | 0.9994698814 | 0.9994616033 |
| max b_d/S | 0.0467356290 | 0.0468171897 |
| S/(N p^2) | 1.1506192682 | 1.1506899656 |
| min block eigenvalue | -1.920352989609e-9 | -1.527363783777e-8 |
| all blocks PSD within 1e-8 | true | **false** (E_triv -1.527e-8) |
| full M min/max eigenvalue | -1.661932356e-12 / 1.0001347527 | -7.185367638e-12 / 1.0005390438 |
| full L min/max eigenvalue | -1.920352989609e-9 / 5.005078504e-4 | -1.527363783777e-8 / 1.0040640447e-3 |
| full M/L Hermiticity error | 0.0 | 0.0 |
| max abs imaginary part of L | 0.0 | 0.0 |

The reported `witness_full_matrix_checks` (540x540, for the 0.0005 witness)
agree with my independent rebuild to `2.17e-20` on minimum eigenvalues, and
exactly on dimensions, max eigenvalues, Hermiticity and imaginary part.
There is no full-matrix check stored for the 0.001 witness in the JSON; my
independent rebuild of its 540x540 matrices is included in the table above.

**Is the 0.0005 witness numerically feasible enough?** At its SCS accuracy
(`eps_abs=eps_rel=1e-8`, `status=optimal`) yes as a **near-feasible
pseudo-moment**: worst PSD violation is `-1.92e-9`, the linear residual is
`3.82e-13`, and all operator inequalities hold within `1.5e-13`. It is not
an exact feasible point (the negative eigenvalue remains), so it supports
the conclusion "positive-p near-feasible / no certified exclusion" rather
than a rigorous proof that the relaxation is feasible. The 0.001 witness is
weaker at `-1.53e-8`, exceeding the specialist's own `all_blocks_psd_within_1e-8`
threshold; the JSON correctly records `all_blocks_psd_within_1e-8=false`
for 0.001 and `true` for 0.0005.

### 10.2 Clique-localizing redundancy claim

Independently verified on the p=0.0005 witness:

- `Q={(0,0),(0,1),(1,0),(1,1)}` is a clique (all pairs closed).
- The four site localizing matrices `L_{A_{0,u}}` have minimum eigenvalues
  `-1.920352989609e-9` each, and their spectra equal the `a0` matrix spectrum
  to `4.5e-22`; a message-1 centered matrix also matches to `6.8e-22`.
- Their sum (the clique-localized matrix `L_{A_i(Q)}`) has min eigenvalue
  `-2.8490962929653216e-9`, exactly matching the specialist's reported value
  and consistent with four copies of the same tiny solver residual.
- Every third moment with a clique zero-pair, `T(A_{0,u} A_{1,v} A_{k,w})`
  for `u,v in Q` and all `w`, `k in {0,1,2}`, is **exactly 0.0** in my
  independent evaluation.

The mathematical claim is correct for this symmetry-reduced degree-3
relaxation: `B=A_i(Q)` is a sum of PSD site operators, its localizing matrix
is the sum of the site localizing matrices, all sites are conjugate under
`S_m x Aut(G)` to `a0`, and localizing by `H-B` is the complementary sum;
`A_i(Q)A_j(Q)=0` is a sum of already-imposed site zero products. A genuinely
new clique constraint would require degree-4 moments. No new independent
PSD constraint is added at this level.

### 10.3 Overclaims / exact corrections to `notes/npa2_sdp.md`

**Resolution status:** the specialist applied the wording-only corrections
below after this addendum was first written and reported them at 14:45:41;
the current `notes/npa2_sdp.md`, `results/npa2_sdp.json` and
`checks/npa2_sdp.py` use the corrected residual, the qualified
"no certified exclusion" verdict, and the p=0.0005-only tolerance wording.
The list below is retained as a historical audit record.

1. **Residual typo (resolved):** `npa2_sdp.md` reports for `p=0.001` "sum residual
   `3.8e-13`"; the JSON and my independent rebuild give
   **`1.6532206309e-12`** for the 0.001 witness. The `3.8e-13` value belongs
   to the `p=0.0005` witness.
2. **"Does not exclude m=11" wording (resolved):** the JSON verdict is appropriately
   "positive-p near-feasible/inconclusive", but `npa2_sdp.md` lines 43,
   250 and the JSON `verdict` phrase "does NOT exclude m=11" state a
   mathematical conclusion stronger than the evidence: a point with
   `lambda_min=-1.92e-9` (or `-1.53e-8`) is not an exact feasible point.
   Correct wording: **"no certified exclusion; SCS finds a positive-p
   near-feasible pseudo-moment witness"**, and "the degree-3 relaxation is
   too weak *numerically* to certify `<=10`" (not a proof).
3. **Threshold status is honest (clarified in current files):** `threshold_bisection.status` says no
   continuous `m*` established and `m=10` feasible / `m=11` numerically
   near-feasible; no overclaim there. The phrase "numerically feasible
   (fixed p=0.0005/0.001)" should mention that only p=0.0005 passes the
   `1e-8` block tolerance; p=0.001 has E_triv `-1.527e-8`.
4. **Block ordering:** the JSON/notes list `21,10,6,3,12,6,12,6,24,12`
   (paired A1_triv/A1_std etc.); this is the same ten sizes as the claimed
   multiset `21,6,12,12,24,10,3,6,6,12`, just a different ordering. No
   discrepancy.
5. `sum_identity_rows=50, rank=24` in the final JSON is consistent with my
   rank-27 total once the three separately imposed `b_closed=0` rows are
   counted. The old 48/23 wording applies only to the degree-3 subset.

Everything else in the specialist notes' bottom-line numerics, the 392
parameter count, block sizes, reconstruction checks, and the clique
redundancy statement matches my independent reconstruction.
