# Pod L — PHASE 8 BLOCKER: a=1,2,3 cases closed; a=0 binary and a≥4 remain; `21 ≤ α(Q²) ≤ 22`

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-90`.
**Status:** rigorous **`21 ≤ α(Q²) ≤ 22`** unchanged (`α(G′)∈[20,21]`);
exact open `{21,22}`. No new orbit; no22-set; no full exhaustion proof.
**New exact:** no unknown size-22 row-fibre orbits with a=#twos ∈{1,2,3}.
Theta-tightness open; H3 route dead for all C; no finite-only Θ claim.

## 1. Remaining cases

Known90 orbits by a=#rows with m=2: **a=0:84, a=1:3, a=2:1, a=3:2**, none
a≥4. For a≥1, W={m=2} up to Aut(Q) (translate a doubled row to0, then
Stab(0) order6); fix W and reduce to49 binary u=[m≥1], Σu=22-a, clique rows
Σ_{C}u≤4-|W∩C|, sparse no-good cuts on known same-a u-supports.

> **a=1:** 1 W-rep,15 cuts → HiGHS kInfeasible (6.2s).
> **a=2:** 10 W-reps → all10 kInfeasible.
> **a=3:** 198 W-reps → all198 kInfeasible (10.8s).
> ⇒ no unknown size-22 row-fibre orbit with a=1,2,3.

Remaining:
> **a=0 (binary):** 84 known binary orbits;49 binary vars,1379 clique rows,
> sum22,u0=1,cuts `u(S')≤21` for all u0=1 images (10,142 cuts); HiGHS
> **kTimeLimit at55s** no x/no infeasibility. Open.
> **a≥4:** known0; `|W∩C|≤2` allows max|W|=10 (MILP); fixed-histogram SA
> a=4..11 found no penalty0 (bestP≥2) but no proof. Open.

If a=0 has no unknown and a≥4 infeasible ⇒ only known90 orbits; with all
known lifts UNSAT ⇒ `α(Q²)≤21`, exact21. Any SAT lift/new pattern ⇒ verified
22-set ⇒ exact22. Currently no completion.

## 2. Established / negative

| id | statement | evidence |
|---|---|---|
| P8-1 | known90 histogram a0:84,a1:3,a2:1,a3:2; max|W| with cap2=10 | lead counts; sa_hist |
| P8-2 | a=1 (1 Wrep,15cuts),a=2 (10),a=3 (198) fixed-W MILPs all kInfeasible | lead `fixedW_a*.json` |
| P8-3 | a=0 49-var binary MILP 10142 cuts kTimeLimit55s | lead `binary_result.json` |
| P8-4 | a≥4 fixed-hist SA bestP≥2 no feasible | lead `sa_hist.cpp` |
| P8-5 | lead SA >10.2M steps & w5 SA 914 chains zero-penalty only known,0 new | lead/w5 |
| P8-6 | w3 raw count23912=known90 images valid; B&B prototypes unfinished | w3 `known_raw_verification.json` |
| P8-7 | w1/w4 long MILPs timeouts/no status2 | w1/w4 outputs |
| P8-8 | **21≤α(Q²)≤22; exact open{21,22}; no22-set; no full proof α≤21** | this report |
| P8-9 | H3 route dead for all C via U1,U2; universal finite H3 open; no new mult upper<θ(Q); θ(G′) unsolved; frac Haemers√21..6.125 | w2; Phase6 synthesis |
| P8-10 | finite rates α21/α22; one-way Θ(Q)=θ(Q)⇒Θ(C7)=θ(C7); converse not established | w2/w1 |

## 3. Next steps

1. **a=0 binary:** decide 49-binary MILP (try symmetry-breaking under Stab0,
   stronger cuts/CG, custom exact search, different solver). Infeasible +
   no a≥4 + lifts UNSAT ⇒ α=21; SAT lift ⇒22.
2. **a≥4:** prove infeasible or find pattern+lift. SA bestP>0; no known.
3. **Theta-tightness:** H3 route closed; fractional Haemers, θ(G′) SDP, new
   multiplicative functional, theta-rate family open.
4. Uniform defect gap.

**Bottom line.** New exact a=1,2,3 closure; a=0 binary and a≥4 open; rigorous
`21≤α(Q²)≤22`; exact open; no22-set; no proof21; theta-tightness open; no
finite-only Θ claim.
