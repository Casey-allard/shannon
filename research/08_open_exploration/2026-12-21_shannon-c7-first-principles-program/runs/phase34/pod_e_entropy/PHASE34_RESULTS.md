# PHASE 34 RESULTS — Pod E: n18 6D hitting-plane search; no R2/Rphi≤0 and no drop below n9 R2 .006290758767; n18 min R2 .012581517534 (2× n9)

**Program:** Shannon C7 first-principles program · **Phase:** 34 (goal round 33)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-170`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **No `R2≤0` or `R_phi≤0` found for n18 6D hitting subspaces.** w2 scanned
   **48 n18 planes** (18 block/direct-sum bases +10 shears n9⊕n9 +12 shears
   n9⊕n6⊕line +12 shears n6³; MITM 9+9 D-trie D1287–2197; H−L
   `12ln7−18lnθ=1.7642078122`). `any_R2_le_0=false`,
   `any_Rphi_le_0=false`. **All shears above direct minima.**
2. **Min n18 R2 `+.012581517534` at n9best⊕n9best** (D1521;
   Rphi `1.032863149578`=2×.516431574789; R2=2×.006290758767; R_J
   `−.0416451402`, R_full `.006351570`, E[a]=5.602488). **Min n18 Rphi
   `+.984583735418` at n6K*³** (D1331; R2 `.092241323925`). Other direct
   bases: n6lead³ D2197 R2 `.570760419079`/Rphi `.986460151678`; n9⊕n6lead⊕line
   D1521 R2 `.277795442882`/Rphi `.997742288302`; n9⊕n6K*⊕line D1287
   `.118289077831`/`.997116816215`; n6lead⊕n6K*² D1573 `.251747688976`/
   `.985209207505`; n6K*⊕n6lead² D1859 `.411254054027`/`.985834679591`;
   n15kstar_n9⊕line D1287 `.118289077831`/`.997116816215`;
   n12K*K*⊕n6lead D1573 `.251747688976`/`.985209207505`;
   n12K*K*⊕n6K* D1331 `.092241323925`/`.984583735418`.
3. **No drop below n9 R2 `.006290758767` or n9 Rphi min `.429682791149`.**
   Dimension not monotone: n9 R2 `.006290758767`/Rphi min `.429682791149`;
   n12 PodS best R2 `.043910864451`/best Rphi `.573899143626`; n15 best R2
   `.028246190993`/Rphi `.72638980658`; n18 direct min `.012581517534`/
   `.984583735418` (R2 twice n9; Rphi more than twice n9 min). w2 shears
   above direct; n18 no improvement. R2 fragile margin tiny, Rphi robust;
   no uniform proof/counterexample.
4. **w3 theory/direct sums:** n18 6D hitting K≤F7^18 ⇔ PG(5,7)
   `(7^6−1)/6=19608` points/`117648` nonzero vectors: every projective
   point's18 coordinate values cover all3 classes F7*/±; ⇔
   `K∩{0,±1,±2}^18={0}`; ⇔ **2n=36** affine hyperplanes `ℓ_i=±3` cover
   `K\{0}` (general2n; earlier "18" for n15 was wrong—count is30 n15).
   |K⊥|=7^12=13,841,287,201 uniform exact P18 u1 minimizer. H-periodic
   q∈Δ_{7^6} all face points by Fourier proof; triangular upper-block shears
   preserve hitting; optimized shears can lower R2/Rphi but no n18 drop.
   Direct sums positive additive: K6+n12bestR2 R2 `.234164337`/Rphi
   `.983664151`; K6+n12bestRphi `.538853345`/`.902719194`; n15bestR2+line
   `.109497402`/`.996344285`; n9best+K6+line `.277795443`/`.997742285`.
   **Correction (w3):** Phase30 row K6bestR2⊕n9shear Rphi `.813278979`
   paired n6 R2-min with global n6 Rphi-min from different orbit; specific
   n6 R2-min orbit Rphi `.327422050`, so corrected Rphi `.843853625`; R2
   `.028246190993` unchanged.
5. **w4 independent partial (log):** direct bases confirm; perms40 min R2
   `.012581517534206554`, min Rphi `.973515619140342`; up to40 shears
   evaluated/hitting cur min Rphi `.9619959532215581`, min R2 stays
   `.012581517534`; no R2/Rphi negative; docs/JSON status in ROSTER.

## 1. Audit / missing

w2 48-plane scan; w3 PG(5,7)/direct-sum theory; w4 independent perms/shears
(log); w1 MITM D-trie/n18 direct sums status in ROSTER; w5 PTC report
**PASS 3/3** (`n18.direct_sums_D_trie`; `bound.HminusL_n18`;
`audit.phase34_member_claims`), docs status ROSTER. Missing: full greedy F7^6
cover scan not completed; structured/nonexhaustive search; no exact/global
certificate; no uniform proof; no R2/Rphi counterexample. R_J/R_full already
refuted; H−L positive; no H−L/TRMI refutation; no invalid support-E L. If
uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional
Θ<θ via Phase-7. Global certification unchanged: K1 n=2 `.092765173` gap
`.000491897` (.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged;
EOH out of scope.
