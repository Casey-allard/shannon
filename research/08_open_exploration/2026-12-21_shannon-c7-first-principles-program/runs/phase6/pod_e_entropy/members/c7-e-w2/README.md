# c7-e-w2 — Phase 6: certified GLOBAL counterexample to TRMI(1/8) at n=3, s=u1

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w2` (Pod E, lead `c7-pod-e`, shared task `task-78`) |
| Target | exact rational KKT counterexample search + s=u1 face exact calculations |
| Status | **counterexample (global at u1; boundary KKT for all s∈[u1,.6])** — exact rational global minimizer at n=3, s=u1 with TRMI(1/8) ratio `0.093411091947 < 1/8`; the same hyperplane `p_H` is exact boundary KKT for all `s∈[u1,.6]` (at `s=3/5`: `m=179/6125`, off-slack `13/6125`, TRMI ratio `.116944948<1/8`, RENYI(3/2) `.90317<1`, RENYI-LP fails), so ALL-KKT/SOSC strengthenings are also refuted for `s>u1`. Remaining open target: GLOBAL-MINIMIZER TRMI/RENYI only on `(u1,3/5]`. |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no finite-only Theta claim; EOH out of scope |
| Artifacts | `README.md`, `submission.json`, `scripts/{verification_lib.py,k1_lib.py,01_u1_face.py,02_rational_face_search.py,03_global_counterexample_u1.py,04_structured_kkt_search.py}`, `outputs/{01_u1_face.json,02_rational_face_search.json,03_global_counterexample_u1.json,04_structured_kkt_search.json}` |

---

## 0. Headline: exact global counterexample at n=3, s=u1

`s=u1` is the left endpoint of the stated window `[u1,3/5]`. Let `u=u1` be the
positive root of `u^3-2u^2-u+1=0` (`u=0.5549581320873712...`) and
`theta=7/(1+2u)`. Consider any of the 8 frequency lines

```
k in {(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)},
H = { x in (Z7)^3 : k . x = 0 mod 7 }   (|H| = 49),
p_x = 1/49  if x in H,   p_x = 0 otherwise.
```

Then:

1. **p is an exact rational point of the global-minimizer face.**
   Its Fourier transform is supported on `{0} union span(k)`, and all 6
   nonzero frequencies on any listed line have at least one coordinate in
   `{3,4}`, i.e. are zero modes of `W_{u1}`. Hence
   `p in ker(R_3) cap Delta`, where `R_3 = W_{u1}^{⊗3} - theta^{-3} J_343`.
   By the Phase-5 theorem `ker(R_3) cap Delta = Argmin_3(u1)`, so **p is a
   GLOBAL minimizer** of `p^T W_{u1}^{⊗3} p` with `m_3(u1)=theta^{-3}`.
2. **Exact field check.** In the cubic field `Q(u)` (arithmetic mod
   `u^3=2u^2+u-1`, `Fraction` coefficients), we verified
   `W_{u1}^{⊗3} p = theta^{-3} 1` for **every one of the 343 states** by
   integer counts of confusable `x in H`; the check passed for all 8 lines.
   `p` is nonnegative, sums to 1, support size 49.
3. **TRMI(1/8) fails.** With 80-digit `Decimal` logs (`u` by Newton on the
   cubic, `theta=7/(1+2u)`):

   | quantity | value |
   | :--- | ---: |
   | `H(p)` | `ln 49 = 3.8918202981106266...` |
   | `Delta = (H(p)+ln m)/3` | `0.09801154512348406...` |
   | `Lambda = E_q[a]/3` | `0.25474932103706683...` |
   | `I_q = 3 Lambda ln u + 3 ln theta` | `3.1477486157344568...` |
   | **TRMI ratio `3 Delta / I_q`** | **`0.09341109194701235... < 1/8 = 0.125`** |
   | TRMI margin | `-0.03158890805298765` |
   | RENYI(3/2) ratio `8*3 Delta / D_{3/2}` | `0.7184530841448684 < 1` |

   All 8 listed lines give the identical ratio. Thus **TRMI(1/8) is FALSE
   as stated on `[u1,3/5]`** (at `n=3, s=u1`), and **RENYI(3/2) also fails**
   at this exact global minimizer. This does not by itself decide TRMI on
   the open interval `(u1,3/5]`; any proof must exclude or alter the
   endpoint `u1` (e.g. prove on `(u1,3/5]` or `[s1,3/5]` with `s1>u1`).

Reproduction: `scripts/03_global_counterexample_u1.py` →
`outputs/03_global_counterexample_u1.json` (contains `support_H` list, field
check, Decimal strings, all 8 lines).

---

## 0.1 FURTHER CRITICAL CORRECTION (lead/w1/w3 verified): `p_H` is boundary KKT for all `s∈[u1,.6]`

The same hyperplane point `p_H = uniform on H`, `|H|=49`, is **not only** the
`u1` global minimizer: it is an **exact strict boundary KKT point for every
`s∈[u1,.6]`** (and by continuity a little beyond, up to `s≈.614`).

Verified here independently (`scripts/05_hyperplane_kkt_s.py`,
`outputs/05_hyperplane_kkt_s.json`) with exact rational arithmetic at
`s∈{14/25,57/100,29/50,59/100,3/5,61/100,31/50}`:

| `s` | `m` exact | on-`H` `Wp=m` | min off-support `Wp` | off-slack | TRMI ratio |
| ---: | :--- | :--- | :--- | :--- | ---: |
| `14/25` | `21113/765625` | yes | `3042/109375` | `181/765625` | `.095906178` |
| `57/100` | `685193/24500000` | yes | `1404993/49000000` | `34607/49000000` | `.100960697` |
| `29/50` | `86889/3062500` | yes | `180989/6125000` | `7211/6125000` | `.106153849` |
| `59/100` | `705379/24500000` | yes | `1491579/49000000` | `80821/49000000` | `.111482934` |
| **`3/5`** | **`179/6125`** | **yes** | **`192/6125`** | **`13/6125`** | **`.116944948`** |
| `61/100` | `726981/24500000` | yes | `32269/1000000` | `127219/49000000` | `.122536596` |
| `31/50` | `92291/3062500` | yes | `203391/6125000` | `2687/875000` | `.128254311` |

At `s=3/5`: `m=179/6125=.02922449`, off-support slack `13/6125>0`,
positive weights, and **strict SOSC** (tangent curvature positive; numeric
`lam_min(W_HH|_T)>0`). It is **non-global for `s>u1`** because
`m_H=.02922449 > m(p*)=.028437990688` at `s=.6` (p* is a better feasible
point). It **violates TRMI(1/8)** at every listed `s∈[u1,.6]` (ratio
`.0934–.1169 < .125`), **violates RENYI(3/2)** at `s=.6` (ratio `.90317<1`),
and **violates RENYI-LP** (lead/w1/w3). At `s=u1` it is the global minimizer
of §0.

**Consequences:** the ALL-KKT / ALL-KKT+SOSC strengthenings of TRMI(1/8),
RENYI(3/2) and RENYI-LP are **FALSE for `s>u1`** (at `s=.6` and by continuity
on `(u1,~.614]`). Our earlier structured/support KKT search below **missed
this hyperplane support** (it is not a random point-group orbit union or a
small line-coset union in the sampled families), so the statement “no
s>u1 KKT counterexample found” in earlier drafts is corrected: no s>u1
**global-minimizer** counterexample was found; an exact s>u1 **KKT**
counterexample `p_H` exists. The remaining open target is
**GLOBAL-MINIMIZER TRMI/RENYI only on `(u1,3/5]`** (global counterexample at
u1 already refutes the closed-interval statement; p_H is non-global for
s>u1).

---

## 1. s=u1 face characterization and exact rational face points

- **Zero-mode Fourier characterization.** `W_{u1}` has eigenvalues
  `1+2u1 cos(2pi k/7)`, zero exactly at `k=3,4`. Hence
  `ker(R_n)` = span of Fourier modes `0` and all frequency tuples with at
  least one coordinate in `{3,4}`; nullities verified: `n=1:3`, `n=2:25`,
  `n=3:219` = `7^n-5^n+1`. `outputs/01_u1_face.json`.
- **Rational points.** A rational sequence has Galois-stable Fourier support
  under multiplication by units mod 7. For `n=1,2` the only Galois-stable
  allowed frequency is `0`, so the only rational face point is uniform
  (consistent with the sampled irrational vertices). For `n=3`, exactly
  **8 scalar lines** are fully contained in the allowed set (the 8 listed
  above; 48 nonzero frequencies). Each gives orbit sums
  `S_j(x)=6` if `k.x=0` else `-1`, and rational face points
  `p(x)=1/343 (1 + sum_j c_j S_j(x))` for integer `c_j`.
- **Rational face-point search (`scripts/02_rational_face_search.py`,
  `outputs/02_rational_face_search.json`).** 14 distinct exact rational face
  points tested (LP-rounded and small-integer combinations);
  **8 violate TRMI(1/8)**, minimum ratio `0.093411091947` at the support-49
  uniform-on-`H` point above (the same point, reached by several random LP
  objectives). The remaining points include uniform (ratio `.83941`) and
  other rational combinations; no claim of exhaustive enumeration of all
  rational face points, but the counterexample itself is exact.
- **Irrational LP vertices (`outputs/01_u1_face.json`).** n=2: 90 distinct
  LP vertices of `{p>=0: W_n p=theta^{-n}1}`, min TRMI ratio `.23099283`,
  min Delta `.248193`, 0 violations. n=3: 70 distinct LP vertices, min
  TRMI ratio `.28656897`, min Delta `.289263`, 0 violations. RENYI(3/2)
  holds at these sampled vertices (the rational support-49 point is not an
  LP vertex of the full face with our random directions; it is a rational
  interior/low-support point found via Galois orbit coefficients).
- **Sufficient floors:** at the counterexample `Delta=.09801 <
  (1/8)log theta=.149908`, so the proposed entropy floor `Delta>=
  (1/8)log theta` is also false at `n=3,u1`; `q_x=.745251 > theta^{-3/8}`
  (`theta^{-3/8}≈0.638`), so the collision floor `q_x<=theta^{-n/8}` is
  false too. Any `u1`-face proof must be pointwise/entropy-ratio based
  rather than these sufficient floors.

---

## 2. Structured/support KKT search for `s>u1` (families tested; p_H was missed)

**Correction:** this search found no violations within its sampled families,
but it **missed the hyperplane support `H=ker(k·)`**, which is an exact KKT
violation at `s>u1` (see §0.1, `05_hyperplane_kkt_s.py`). The results below
are therefore only negative for the listed families, not a proof about all
KKT points.

At `s=3/5` (the tightest s>u1), using numeric screening `W_SS p=m1`,
positivity and off-support slack, then **exact rational re-solve** over Q and
Decimal TRMI/RENYI evaluation (`scripts/04_structured_kkt_search.py`,
`outputs/04_structured_kkt_search.json`):

- **n=2:** 270 distinct exact KKT points from:
  all 1023 nonempty unions of point-group orbits; all nonempty unions of
  cosets of all 8 translation line subgroups; all supports of size <=3;
  3000 random size-4 supports; +/-1 state perturbations of S20; full V.
  **0 TRMI violations**; min ratio `.163600814312` (S20 candidate).
- **n=3:** 6 exact KKT points from: all single-state additions/removals
  around `p*` (S87), `S62`, `S65`; 400 random point-group-orbit unions;
  30 translation lines ×8 random coset unions; 200 random subsets; full V.
  **0 TRMI violations**; min ratio `.127297842165` (S62). (Larger exact
  searches from Phase 5 already found 0 violations: n=1 all 127 supports ×11
  rationals, n=2 39–40/s, n=3 7–12/s.)
- **Correction:** the statement “no s>u1 KKT counterexample found” is
  withdrawn. The hyperplane `p_H` of §0.1 is an exact KKT counterexample for
  `s∈[u1,.6]`, including `s=3/5`; it is non-global for `s>u1`. The search
  above simply did not include `H` (a 2D subspace) among its support families.
  No s>u1 **global-minimizer** counterexample was found.

---

## 3. Consequences / ledger

1. **TRMI(1/8) as stated on the closed interval `[u1,3/5]` is REFUTED** by
   an exact rational global minimizer at `n=3, s=u1` (support 49, `m=theta^{-3}`,
   ratio `.093411091947`, margin `-.031588908`).
2. **RENYI(3/2) is also REFUTED at the same point** (ratio `.718453084145 < 1`),
   so that proof route cannot survive at `u1` either.
3. **ALL-KKT / SOSC strengthening is REFUTED for `s>u1`:** the same
   hyperplane `p_H` is exact strict boundary KKT for all `s∈[u1,.6]` (at
   `s=3/5`: `m=179/6125`, off-slack `13/6125>0`, strict SOSC; TRMI ratio
   `.116944948<1/8`; RENYI(3/2) ratio `.90317<1`; RENYI-LP fails), and it is
   non-global for `s>u1` (`m_H=.02922449 > p* m=.02843799` at `s=.6`). By
   continuity the KKT violation persists on `(u1,~.614]`. **Only
   GLOBAL-MINIMIZER TRMI/RENYI on `(u1,3/5]` remains open.**
4. The Phase-5 stationary classification remains correct; the new point is at
   the boundary s=u1 where the stationary face is large; it does not affect
   the `s>u1` stationary-uniqueness theorem.
5. The Phase-5 statement “known/sampled face points pass with min Delta~.224”
   was based on random LP vertices and missed the rational Galois-orbit
   face points; it is corrected here.
6. No finite-only Theta bound is claimed; the corridor is unchanged. The
   conditional Theta upper bounds derived from TRMI/RENYI must be withdrawn
   or restricted to an interval not containing `u1` (and cannot be based on
   all-KKT statements on any interval reaching above `u1` past ~.614).
7. K1/K2/global certification status is unchanged from Phase 4.

---

## 4. Files and reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase6/pod_e_entropy/members/c7-e-w2
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_u1_face.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_rational_face_search.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_global_counterexample_u1.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_structured_kkt_search.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_hyperplane_kkt_s.py
```

| file | content |
| :--- | :--- |
| `scripts/01_u1_face.py` → `outputs/01_u1_face.json` | Fourier zero-mode nullities, rational Galois support analysis, LP vertex sampling |
| `scripts/02_rational_face_search.py` → `outputs/02_rational_face_search.json` | exact rational face points via 8 stable Galois lines; 8/14 TRMI violations |
| `scripts/03_global_counterexample_u1.py` → `outputs/03_global_counterexample_u1.json` | exact field `Q(u)` proof `W^⊗3 p=theta^{-3}1`, stats, counterexample certificate |
| `scripts/04_structured_kkt_search.py` → `outputs/04_structured_kkt_search.json` | structured/support KKT search at s=3/5 (n=2:270, n=3:6 exact KKT), 0 violations in tested families (missed p_H) |
| `scripts/05_hyperplane_kkt_s.py` → `outputs/05_hyperplane_kkt_s.json` | exact `p_H` boundary KKT verification for s∈[u1,.62]; at .6 m=179/6125, off-slack=13/6125, TRMI ratio .116944948, strict SOSC |

CPU only; no installs/network/git; writes only this member directory; no
pycache.

---

## 5. Handoff to `c7-pod-e`

- **CERTIFIED GLOBAL COUNTEREXAMPLE:** `n=3, s=u1`, `p=uniform on H=ker(k·)`
  (`|H|=49`) for any of 8 stable lines `k` listed in §0; `m=theta^{-3}`;
  exact `Q(u)` check `W_{u1}^{⊗3}p=theta^{-3}1`; TRMI ratio
  **`.093411091947` < 1/8**; RENYI(3/2) ratio `.718453084145 <1`.
  Artifacts `outputs/03_global_counterexample_u1.json`,
  `scripts/03_global_counterexample_u1.py`; lead/w5 independent numpy check
  confirmed.
- **CRITICAL CORRECTION (lead/w1/w3 verified, independently reproduced here):**
  the same `p_H` is exact strict boundary KKT for all `s∈[u1,.6]`; at
  `s=3/5`, `m=179/6125`, `(Wp)_x=m` on all 49 H states, off-support min
  `192/6125`, slack `13/6125>0`, strict SOSC; TRMI ratio `.116944948<1/8`,
  RENYI(3/2) ratio `.90317<1`, RENYI-LP fails. It is non-global for `s>u1`
  (`m_H=.02922449 > p* m=.02843799` at `.6`). Therefore **ALL-KKT/SOSC
  strengthenings of TRMI(1/8), RENYI(3/2), RENYI-LP are refuted for `s>u1`**
  (at `.6` and by continuity on `(u1,~.614]`); my structured KKT search
  missed `p_H`.
- **Ledger consequences:** TRMI(1/8) and RENYI(3/2) are false on the closed
  window at `s=u1`; ALL-KKT versions also fail for `s>u1`; the remaining open
  target is **GLOBAL-MINIMIZER TRMI/RENYI only on `(u1,3/5]`**. Conditional
  Theta bounds from these candidates need correction/restriction.
- **s>u1 search status:** my structured/support family search (276 exact KKT)
  found 0 violations in its sampled families but missed `p_H`; min ratios
  `.163601` (n=2) and `.127297842165` (n=3, S62). No `s>u1` global
  counterexample found; no global certificate; no finite-only Theta claim;
  corridor unchanged.
