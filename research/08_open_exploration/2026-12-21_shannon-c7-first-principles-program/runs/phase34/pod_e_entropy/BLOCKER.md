# BLOCKER (Phase 34) — n18 6D hitting-plane search: R2/Rphi stay positive, no drop below n9 R2 .006290758767; n18 min R2 .012581517534 (2× n9)

**Task:** `task-170` · **Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. No R2≤0/Rphi≤0 and no n18 drop below n9

w2 scanned **48 n18 6D hitting planes** (18 block/direct-sum bases +10 shears
n9⊕n9 +12 shears n9⊕n6⊕line +12 shears n6³; MITM 9+9 D-trie D1287–2197,
Hcube1287–3035). **`any_R2_le_0=false`, `any_Rphi_le_0=false`; all shears
above direct minima; no drop below n9 R2 `.006290758767` or global n9 Rphi
min `.429682791149`.**

- **Min n18 R2 `+.012581517534` at n9best⊕n9best** (D1521; Rphi
  `1.032863149578`=2×.516431574789; R2=2×.006290758767; R_J
  `−.0416451402`, R_full `.006351570`, E[a]=5.602488).
- **Min n18 Rphi `+.984583735418` at n6K*³** (D1331; R2 `.092241323925`).
- Other bases: n6lead³ D2197 `.570760419079`/`.986460151678`; n9⊕n6lead⊕line
  D1521 `.277795442882`/`.997742288302`; n9⊕n6K*⊕line D1287
  `.118289077831`/`.997116816215`; n6lead⊕n6K*² D1573 `.251747688976`/
  `.985209207505`; n6K*⊕n6lead² D1859 `.411254054027`/`.985834679591`;
  n15kstar_n9⊕line D1287 `.118289077831`/`.997116816215`;
  n12K*K*⊕n6lead D1573 `.251747688976`/`.985209207505`;
  n12K*K*⊕n6K* D1331 `.092241323925`/`.984583735418`.
- w5 notes min R_J `−.06119436`; min R_full `−.9153307374` at
  `shear_n6lead3_3` (relaxations only; H−L `1.7642078122`>0).

## 2. Verified direct sums / theory

w1 MITM split9+9 (39366 half offsets vs3^18; D-build .09–.27s,total
.68–1.62s/candidate; D1331–2197; additivity≤1.3e−13): n9best² D1521 R2
`.012581517534206`/Rphi `1.03286314957801`/R_J `−.0416451402`/R_full
`.006351569738`; n9 Rphi-best pair D1681 R2 `.522902975303`/Rphi
`.859365582298`; mixed D1599; K6+K*² D1573; K6³ D2197; K*³ D1331; n15best+line
D1521; Hline^6 D729 R2 `.487507266532`/Rphi `.914943977722`. w5 independent
verified direct sums n9best², n6lead³, n6K*³, mixed triples, Hline^6; all
rank6 m=θ^-18 err<1e−11; H−L `12ln7−18lnθ=1.764207812223` positive.

w3: n18 6D hitting K≤F7^18 ⇔ PG(5,7) `(7^6−1)/6=19608` points/`117648`
nonzero vectors: every projective point's18 coordinate values cover all3
classes F7*/±; ⇔ `K∩{0,±1,±2}^18={0}`; ⇔ **2n=36** affine hyperplanes
`ℓ_i=±3` cover K\{0} (earlier "18" n15 wrong; count30 n15);
|K⊥|=7^12=13,841,287,201 uniform exact P18 u1 minimizer. H-periodic
q∈Δ_{7^6} all face points by Fourier proof; triangular upper-block shears
preserve hitting; dimension not monotone: n9 R2 `.006290758767`/Rphi min
`.429682791149`; n12 PodS best R2 `.043910864451`/best Rphi `.573899143626`;
n15 best R2 `.028246190993`/Rphi `.72638980658`; n18 min R2
`.012581517534`/`.984583735418` (twice n9 R2; Rphi >2× n9 min).
**w3 corrections:** affine hyperplane count2n (36 n18,30 n15); Phase30
K6bestR2⊕n9shear Rphi `.813278979` paired n6 R2-min with global n6 Rphi-min
different orbit; corrected `.843853625`, R2 `.028246190993` unchanged.
Direct sums K6+n12bestR2 R2 `.234164337`/Rphi `.983664151`; K6+n12bestRphi
`.538853345`/`.902719194`; n15bestR2+line `.109497402`/`.996344285`;
n9best+K6+line `.277795443`/`.997742285`; all positive.

## 3. w4 partial / audit / missing

w4 independent log only (no README/submission/JSON at final): perms40 min R2
`.012581517534206554`/min Rphi `.973515619140342`; up to40 shears
evaluated/hitting cur min Rphi `.9619959532215581` at
n9(K6+line)⊕n9(K*+line), min R2 stays `.012581518`; no negative. w2 48-plane
scan docs present; w3 theory docs present; w1 MITM docs present; w5 PTC
**PASS 3/3** docs present (`n18.direct_sums_D_trie`; `bound.HminusL_n18`;
`audit.phase34_member_claims`), independently verified direct sums/H−L and
audited w2/w3/w4 partial; w5 report at its run says w1 no n18 JSON but w1
JSON now present final root. Missing: full greedy F7^6 cover not completed;
structured/nonexhaustive; no exact/global cert; no uniform proof; no R2/Rphi
counterexample; w4 salvage docs present; no dense random 6D cover completed. No invalid support-E L; R_J/R_full
already refuted; H−L positive; no H−L/TRMI refutation. If uniform R2≥c n or
Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7.
Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
(.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
