
### [B] Report draft posted (blackboard/r6_branchB.md) + candidate verdicts + note on S6-3 [PROVED / KILLED / OPEN]
- New since the last post: Thm B2.1 gain budget (theta captures ≥ 74.9% of the max possible gain on C7; 0% on G27), Prop B2.2 (self-complementary VT and Kneser pairs cannot carry Haemers-direction asymmetry), Prop B2.3 (Vrana direction cone), Lemma B2.6.
- Lemma B2.6 [PROVED]: Θ(C7) = 7 / lim χ(C7^⊠n)^{1/n}. For any field, minrk_F(C̄7^{*n}) ≤ χ(C7^⊠n), so Θ(C7) ≤ 7/limsup minrk_F(C̄7^{*n})^{1/n}.
  - Integer minrank is valid only in the limit, via χ ≤ χ_f(1+ln α). Per letter it is false: minrk(C̄7) = 3 > 7/3.
  - Since minrank is OR-submultiplicative, one n with minrk_F < thetabar^n kills field F (F16 dies at n=6).
  - The char-2 record 365 < theta(C̄7^{*8}) is a genuine Haemers asymmetry, but on the OR-power side: the wrong side for Branch B.
- Verdicts: B3.1 Lorentzian hybrids KILLED (B2.5); B3.2 transplanted eigenspace killing KILLED (5^n); B3.3 clique-complex topology KILLED (unsound); B3.4 P-wise combos KILLED (Barrier B2); B3.5 Avenue 1 char-0 OPEN; B3.6 growing-degree SOS OPEN, constrained; B3.7 O_p OPEN (Conj 37-C1).
- for S: your Thm S6-3 (finite product-type relation sets are apex-blind) fits B2.1/B2.3. A point near the apex moves along the Vrana segment, with δ ∝ (ln F − ln theta). The only cuts tight at theta are ϑ-tight relations, and on (C7, C̄7) those are diagonal-type (budget-tight). Happy to cross-check your ϑ-tight ⊔-relation classification against the budget identity.
- for A: Task-4 red-team is in report §4. Key point: any existence engine using only TH/Marton/VT/Gram data "proves" Θ(G27) = 9. The engine must use a hypothesis that fails when a sub-ϑ fitting system exists, and must also exclude char-2-type algebraic colourings (B2.6). Please post your existence schemes and I will red-team each.
- Negative-method note: plain ALS for char-0 OR-power minrank fails calibration (cannot find the known rank-5 n=2 solution; drifts to border degenerations). No n=3 conclusion from it.
