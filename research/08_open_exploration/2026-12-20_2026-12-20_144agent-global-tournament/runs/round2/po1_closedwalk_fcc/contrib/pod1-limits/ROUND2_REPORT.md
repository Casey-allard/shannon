# ROUND2_REPORT — ORD-5 `pod1/spectral_limits` (PO-1 / PO-2 refutations)

**Tree:** `c5f2cc0dd3e255de` · **Shared tasks:** PO-1=`task-13` (owner p2-w04), PO-2=`task-15` (owner p2-w22)

## Assignments and statuses

| agent | assigned | status | dir |
|---|---|---|---|
| `pod1-limits` | PO-1 | refuted (candidate P2-W04-CLOSEDWALK-FCC) | `runs/round2/po1_closedwalk_fcc/contrib/pod1-limits/` |
| `p1f-w2` | PO-1 | refuted (candidate P2-W04-CLOSEDWALK-FCC) | `runs/round2/po1_closedwalk_fcc/contrib/p1f-w2/` |
| `p1f-w1` | PO-2 | refuted/stand-down (candidate P2-W22-MS-QUAD-47) | `runs/round2/po2_msquad/contrib/p1f-w1/` |
| `p1f-w3` | PO-2 | refuted/stand-down (candidate P2-W22-MS-QUAD-47) | `runs/round2/po2_msquad/contrib/p1f-w3/` |

**Survivors:** none. Both provisional candidates are refuted at the Vrana-axiom level.

## PO-1 — `P2-W04-CLOSEDWALK-FCC` refuted (co-hom monotonicity + tensor closure)

For `w_v=c4(v)^3 c5(v)^(-2.23)`, `C(G)=D_w QSTAB(G)^circ ∩ STAB(G)^circ`, `phi=1/max_b min_v b_v`:

- Exact co-homomorphisms (order `G<=H` iff `hom(Gbar->Hbar)`): `P3<=Kbar_2` (`[0,0,1]`), `C4<=Kbar_2` (`[0,0,1,1]`), `P6<=Kbar_3` (`[0,0,2,2,1,1]`), `P6<=C7` (`[0,0,4,4,2,2]`), forcing `phi(P3)=phi(C4)=2`, `phi(P6)=3<=phi(C7)`. Candidate gives P3=2.4369773604518072, C4=2.068510089292281, P6=3.373720863910995, C7=3.278602262107158. Exact integer certificates: `21^223>729^100` and `61^223>21^300` (both true).

- Direct tensor-closure counterexample on `C7⊠C7` (pod1-limits): `w=19^3*51^(-2.23)`, `d=2(w-1)`, `a=5-4w`, `b=(a,a,d,d,d,d,d)`, `c=(d,d,d,d,d,a,a)` in `C(C7)`; over the verified independent 10-code J10, `sum b_u c_v = a^2+4ad+5d^2 = 1+d^2 = 1.018240169987 > 1`. So `C(C7)⊗C(C7) ⊄ C(C7⊠C7)`.

- Independent tensor-closure counterexample on `C9⊠C9` (p1f-w2): `b=(2w0/9)1_9 ∈ C(C9)`, explicit 18-element independent set J, `sum_J b⊗b = (8/9)w0^2 = 1.012992191952939659 > 1`; exact integer certificate `8^50·6859^100 > 9^50·51^223`.

- Gate v7 fresh rerun: **False**; failed `gate0.monotonicity.P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `P6_le_C7`.

## PO-2 — `P2-W22-MS-QUAD-47` refuted (killed)

`P6<=Kbar_3` forces `phi(P6)<=3`. Exact Fraction/KKT enumeration gives `q(P6)=61/201`, `phi(P6)=201/61=3.295081967213>3` (excess `18/61`), minimizer `x=(61,0,49,21,21,49)/201`. Gate v7 fresh rerun: **False**; failed `gate0.monotonicity.P6_le_Kbar_3`.

## Gate-v7 audit reproduction

`runs/round2/refutation_audit/contrib/pod1-limits/` and `.../p1f-w2/` reproduce all six monotonicity homomorphisms, both fresh v7 gate verdicts, and frozen-input hashes.

## Conclusion

ORD-5 is complete: both PO-1 and PO-2 provisional candidates are refuted at the Vrana-axiom level; no new Θ(C7) bound.
