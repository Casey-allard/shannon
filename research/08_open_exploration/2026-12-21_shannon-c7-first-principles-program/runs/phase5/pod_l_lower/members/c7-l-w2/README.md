# c7-l-w2 — Phase 5: Q theta-tightness status and H3 context

Worker `c7-l-w2`, Pod L (`task-73`). Read `PHASE4_SYNTHESIS.md` and my
Phase-4 README/outputs. Wrote only under this Phase-5 member dir.
No heavy Pod A/S searches were duplicated; this round is a consolidation
plus a precise conditional statement and outstanding-obligation list.

## 1. Consolidated Q status (after Phase 4)

```
theta(Q)=5.216754752740535... (= theta(C7)^3/7).
Theta(Q) in [sqrt(21), theta(Q)] = [4.58257569495584, 5.216754752740535].
alpha(Q^2) in {21,22}          (Phase-4 synthesis, audited exact chain)
alpha(G')  in {20,21}           (G'=Q^2[Nbar(0)])
theta(Q^2)=theta(Q)^2=27.214530150240957...
theta(G') in [20, 27.214530150240957]  (value still open)
```

- theta, Schrijver theta' and the Delsarte LP all equal `theta(Q)` on Q
  (Phase-2/3); `theta(complement Q)=9.392812643580513`, product
  `theta(Q)*theta(complement Q)=49`.
- `G_p` best explicit value on Q (Phase-4 synthesis): 6.398402 > theta(Q).
- Fractional Haemers: `sqrt(21)=4.582575695 <= Theta(Q) <= H_f(Q;F) <=
  chi_f(complement Q)=49/omega(Q)=49/8=6.125`. No `(n,d)`-presentation with
  `n/d<5.21675475274` found (d=1 rank<=5 probes negative; only symmetric F2
  `M=BB^T` rank<=5 excluded). Fractional Haemers remains open.
- **No strict multiplicative upper bound below theta(Q) is known.**

## 2. Conditional H3 statement (NOT proved here; cite Pod S)

Pod S Phase-4 result: the level-2 Lasserre parameter `rho_2` has
`rho_2(Q)=alpha(Q)=4` (finite numeric certificate `4<=rho2(Q)<=4.00657`),
`F_2=lim_n rho_2(Q^n)^{1/n}` is an all-n upper bound for `Theta(Q)` (given
the H3 law), and the **H3 inequality**
`rho_2(G⊠H) <= C rho_2(G) rho_2(H)`
is **open** (C=1 false; C>=5/4 is forced in general, observed sup ratio 1.25).

If H3 holds with any constant `C < theta(Q)/4 = 1.3041886881851337...`
(e.g. `C<=5/4` suffices since `theta(Q)/4>5/4`), then

```
Theta(Q) <= F_2(Q) = lim rho2(Q^n)^{1/n} <= C rho_2(Q) = 4C <= 5 < theta(Q)=5.21675475...
```

**This would refute the equality route for Q (`Theta(Q)=theta(Q)` would be
false), hence also the conditional statement `Theta(Q)=theta(Q) => Theta(C7)=theta`.
It would NOT give `Theta(C7)<theta`.** It is conditional on the unproved
all-graph H3 law; no H3 constant is currently available.

## 3. theta(G') numerics status

The symmetry reduction is complete and exact:
`G0=(C6xC6)⋊S2` order 72; 27 irreps (12 one-dim + 15 two-dim);
`Σ d m=1672`, `Σ m²=42816`; 6759 edge orbits; the adapted orthonormal
isotypic basis is built (`gprime_adapted_bases.npz`; orthonormality
`6.36e-14`). The reduced theta SDP has 27 PSD blocks (total side 1672),
42816 real variables and 6759 edge-orbit constraints.

My Phase-4 matrix-free log-det barrier for the dual theta SDP was too
slow/poorly conditioned: only a strictly feasible point at `y≈1915` was
reached (block min eigenvalue ≈244), no useful bound. **No theta(G') value
or `<26` certificate was obtained**; the bounds remain `[20,
27.21453015024]`. Since `alpha(Q^2)` is already in `{21,22}`, a proof of
`theta(G')<26` would only give the weaker `alpha(Q^2)<=25`; to improve to
`<=22` one would need `theta(G')<=21`, not attempted successfully.

## 4. Bottom line / live obligations

- Q theta-tightness remains **open**; no all-n code family approaching
  theta(Q) and no multiplicative upper bound below theta(Q).
- Finite-only separations: `rho_2(Q)=4<theta(Q)`, `VSC(Q)=5.07863647<theta(Q)`
  (not submultiplicative), `alpha(Q^2)∈{21,22}` — none is a Theta proof.
- Missing: H3 constant `C<1.3041887` (conditional refutation of Q equality
  route), a fractional-Haemers `(n,d)` presentation `n/d<5.21675475`, or a
  new monotone multiplicative functional with value below theta(Q);
  alternatively a block-SDP solution of theta(G') (ideally <=21) or an
  all-n Q-code family reaching theta(Q).
- Any strict Q bound refutes only the finite equality candidate; it does not
  prove `Theta(C7)<theta`.

## 5. Files

- `scripts/phase5_consolidate.py` — writes the status/bounds summary.
- `outputs/phase5_summary.json` — consolidated numbers and conditional note.
- Phase-4 artifacts referenced live under
  `runs/phase4/pod_l_lower/members/c7-l-w2/` (bases, edge orbits, barrier log).

No installs, network, git, binaries or writes outside this member dir.
