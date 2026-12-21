# BLOCKER (Phase 1) — missing all-`n` lemmas / falsifiers, Pod E

**Task:** `task-53` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No `Theta(C7)` bound is proved. This file replaces the phase-0 blocker with the
phase-1 status; phase-0 files remain read-only under `runs/phase0/`.

## Primary missing lemmas (two concrete sufficient forms, either one closes the gap)

### M-TRMI* — all-`n` two-replica mutual-information floor

Prove: for every `n >= 1`, every `s in [u1, 3/5]` and every **global minimizer**
`p in Argmin_n(s)` of `m_n(s) = min_{q in Delta(V_n)} q^T W_s^{otimes n} q`
(natural logs; `q(x,y)=p_x p_y W_s^{otimes n}(x,y)/m_n(s)`, `a(x,y)=#{i:x_i~y_i}`,
`Delta_n=(H(p)+log m_n)/n`, `I_q=2H(p)-H(q)`):

```
(1)  Delta_n(s;p) >= (1/8) I_q(X;Y)/n ,
(2)  non-crystallinity: no exact uniform-on-maximum-independent-set global
     minimizer at s in (u1,3/5] (equivalently Lambda_n(s;p)>0; at s=1 crystals
     have Delta_n=0, I_q=log alpha_n>0, so (1) fails there).
```

Proved Phase-1 reductions: with `I_q/n = Lambda_n log s + (1/n)(-log m_n)` and the
proved envelope `I_q/n >= log(vartheta u1)=0.6103992818`, M-TRMI* implies the
interval floor `Delta_n(s) >= 0.0762999102` and conditional
`Theta(C7) <= 3.3093664483` (via the stronger s-dependent Lambda-floor route,
w3; phase0's cruder `3.3140073572`). The smallest open tests are `n=3` at
`s in [u1,3/5)` and `n=4` at `s=3/5`.

**Falsifiers of M-TRMI*:**
- a *global* minimizer at some `n>=3` inside the window with
  `n Delta_n(s;p) < (1/8) I_q(X;Y)` (equivalently `7H(p)+H(Y|X)+8 log m_n<0`);
- an exact uniform-max-code global minimizer at any `s in (u1,3/5]` (crystal
  non-crystallinity fails);
- a certified-global violation at larger n; none found inside the window at n=3/4.
Outside the window, certified-global n=2 crystal points at `s=0.70,...,0.95`
have TRMI ratios `0.06071..0.06163 << 1/8`; s=1 crystals fail. These refute every
interval enlargement containing `s>=0.70`, not the stated window.

### M-EOH* — all-`n` excess-entropy / overlap Hölder floor

Prove: for every `n >= 1`, every `s in [14/25, 3/5]` and every global minimizer `p`:

```
(1)  Lambda_n(s;p) > 0   (non-crystallinity on the window), and
(2)  Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2} .
```

With the proved reverse envelope `Delta_n <= F_s(Lambda_n)=h_2(Lambda_n)+Lambda_n log(2s)`,
`(2)` forces `Lambda_n(s;p) >= x_0(s)>0` (`x_0 in [0.004749439,0.004898177]` on
the window) and conditional `Theta(C7) <= 3.3165633946` (exact s-dependent
integral, w3; phase0 constant-floor `3.3165802608`). `(1)` is a separate open
obligation; at `Lambda=0`, `(2)` reads `0>=0` and gives no floor.

**Falsifiers of M-EOH*:**
- a *global* minimizer inside `[14/25,3/5]` with `Lambda_n(s;p)>0` and
  `Delta_n(s;p) < (9/20) Lambda_n(s;p)^{1/2}` (none found at n=3/4);
- an exact uniform-code global minimizer in the window (fails `(1)`);
- interval enlargement is independently refuted: certified-global n=2 crystal
  points at `s=0.70..0.95` have EOH ratios `0.30190..0.30952 << 9/20`; strict-local
  n=2 S20 branch crosses 0.45 at `s≈0.612057` (not globally certified).
Smallest open tests: `n=3` at `s in [14/25,3/5)` (numeric only at .56-.59;
p* at .60 global open) and `n=4` at `s=3/5`.

## Phase-1 corrections that constrain any proof

1. **S62/S65 distinction:** at exact strict-local KKT `S62`/`S65` (`n=3,s=3/5`),
   **EOH fails** (`Delta/sqrt(Lambda)=0.340542/0.358362`) but **TRMI(1/8) holds**
   (`n Delta/I_q=0.127298/0.137190`); `TRMI(1/7)` fails at both. Thus EOH is
   refuted as a local/KKT inequality; TRMI is not refuted by these local points
   (random local-KKT scans find no TRMI(1/8) violation). EOH needs genuine
   outside-support global minimality; TRMI might be KKT+SOSC-accessible.
2. **Within-support methods are insufficient:** global minimality restricted to
   `supp p` is exactly `K_T>=0` (local SOSC); all positive reweightings and
   symmetry averaging reduce to it. Symmetry averaging is not even energy
   non-increasing (`D7 wr S2` average of `p2(.6)` raises energy 1.0592x because
   `W_s` is indefinite for s>u1). All 2-point copositivity cuts are automatic for
   `m<=1/2`. Genuine global content is outside-support copositivity; no
   quantitative entropy bound was extracted from it.
3. **Non-crystallinity via product-vs-code is closed in its naive direction:**
   proving `m_n(s)<1/alpha_n` from `m_n<=m_k^{n/k}` needs an **upper** bound
   `Theta<1/m_k(s)^{1/k}`; every feasible base is `>=1/vartheta`, and at s=3/5
   `1/m1=101/31=3.2580645<Theta_lo=3.2588408`. So `(1)` in both lemmas remains a
   genuinely separate open obligation (at s=1, crystals are global; on (u1,1) no
   crystal global minimizer is known or excluded).
4. **Global certification gap:** DNN lower bound is exactly `vartheta^{-n}` for
   all n,s>=u1; at s=3/5 gaps are 2.58% (n=2) and 3.71% (n=3); recorded
   Lasserre-2 leaves 3.24% at n=3; spectral PSD impossible at s=.6
   (`lambda_min(W_s)=-0.0811626<0`). Hence n=2 (s<1) and n=3 p* are
   strict-local KKT candidates only; n=4 global open. No n>=3/4 global
   counterexample exists in our data.

## Secondary / closed items from phase 0 (unchanged; not revived)

- Weighted-C5 strict gap is NOT a proved route to Theta(C7)<theta (Step-19
  letter inequality/Thm D2 put `Theta_w(P*)` on the lower-bound side; correction
  carried from phase 0). Not part of phase-1 targets.
- Collective-handle theta entropy collapses exactly to Marton lambda (obstruction);
  asymmetric lemma SL open; natural convex-corner families refuted.
- Mixed-LM: conditional affineness obstruction (L); missing all-d coupled
  non-DNN lemma M2; d=6 prediction `alpha(C7^6)>=1121`.

## Bottom line

No all-`n` proof of M-TRMI*/M-EOH* was obtained in Phase 1; no global
counterexample inside the stated windows at n=3/4 was found. The sharpest
remaining obligations are the two all-`n` global-minimizer inequalities above
(plus non-crystallinity for both, and global optimality of the n=2/n=3
candidates). Certified-global counterexamples exist only outside the stated
windows and rigorously show both intervals cannot be enlarged to s>=0.70.
