# Phase 13 / Pod S / worker `c7-s-w1` — m=5 independent-line quotients `Q_H=C7^{⊠5}/H`

**Write scope:** only `runs/phase13/pod_s_spectral/w1_m5_graphs/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line

**Structural verification delivered; no Θ(C7) bound.** Independent enumeration: **2801** projective lines in F7^5, **2680** admissible (`H∩D5={0}`, `D5={0,±1}^5`), **14** orbits under signed coordinate permutations (`2^5·5!=3840`), sizes summing 2680 and matching lead `m5_line_orbits.json`. Simple quotient Cayley graphs on `F7^5/H` (2401 vertices), `S=π(D5\{0})` distinct cosets, are loopless, regular, connected. Spectra `λ_k=Σ_{s∈S}ω^{k·s}`, `k∈H^⊥`, inertia/theta are in the table.

- **Independent w1 computation completed for the first 11 reps before wrap** (enumeration+orbits all14; graphs/spectra/inertia/theta LP for 11). The last three reps `(1,1,1,2,3)`, `(1,1,1,3,3)`, `(1,1,2,2,3)` structural values are quoted from read-only w3/w2 outputs at wrap; w2 completed theta for all14. Values agree where both computed.
- **Theta target `θ^5/7=57.42037978586719`. Twelve theta-tight reps**: all except `(0,0,0,1,2)` with `θ=36.517283269=θ^3` and `(0,0,1,1,3)` with `θ=54.996518237`. This is w2's complete table; w1's independently computed first-11 theta LP agrees (including those two non-tight values and tight target for the other 9 among first11). The remaining three are theta-tight per w2.
- **Nonisomorphism:** inertia signatures (+,-,0) plus distinct-eigenvalue counts separate all 14 reps (note R04 `00112` and R12 `01123` share inertia `(827,1574,0)` but distinct counts107 vs56; all other inertia differ). So no two m=5 orbit reps are isomorphic from these invariants.
- **Lift/equality implication valid without injectivity/covering:** for every n, `α^H(C7^{5n})=7^n α(Q_H^n)` for line H of size7; π is generally not injective on D5, but the preimage/image argument for H^n-invariant independent sets only needs the simple quotient Cayley adjacency. Hence `Θ(C7)^5≥7Θ(Q_H)` and `Θ(Q_H)≤Θ(C7)^5/7≤θ^5/7`. **If ANY ONE of the 12 theta-tight reps satisfies `Θ(Q_H)=θ(Q_H)=θ^5/7`, then `Θ(C7)=θ`.** Existence of one suffices; non-theta-tight reps cannot force equality; converse not forced. Theta-tightness/Θ(Q_H) remains open for all.

## Full table (R00..R13 order; structural values from w1 for first11, w2/w3 read-only for last3)

| id | rep | orbit | degree | edges | inertia (+,-,0) | distinct eig | θ(Q_H) | theta-tight |
| :--- | :--- | ---: | ---: | ---: | :--- | ---: | ---: | :--- |
| R00 | (0,0,0,1,2) | 40 | 188 | 225694 | (185,2216,0) | 21 | 36.517283269 | no |
| R01 | (0,0,1,2,3) | 80 | 242 | 290521 | (819,1582,0) | 56 | 57.420379786 | yes |
| R02 | (1,1,1,1,2) | 80 | 226 | 271313 | (787,1614,0) | 86 | 57.420379786 | yes |
| R03 | (1,1,1,1,3) | 80 | 240 | 288120 | (845,1556,0) | 86 | 57.420379786 | yes |
| R04 | (0,0,1,1,2) | 120 | 206 | 247303 | (827,1574,0) | 107 | 57.420379786 | yes |
| R05 | (0,0,1,1,3) | 120 | 224 | 268912 | (833,1472,96) | 108 | 54.996518237 | no |
| R06 | (0,1,1,1,2) | 160 | 218 | 261709 | (925,1476,0) | 118 | 57.420379786 | yes |
| R07 | (0,1,1,1,3) | 160 | 236 | 283318 | (867,1534,0) | 133 | 57.420379786 | yes |
| R08 | (1,1,1,2,2) | 160 | 234 | 280917 | (899,1502,0) | 116 | 57.420379786 | yes |
| R09 | (1,1,1,3,3) | 160 | 238 | 285719 | (865,1392,144) | 114 | 57.420379786 | yes |
| R10 | (0,1,1,2,2) | 240 | 230 | 276115 | (803,1598,0) | 174 | 57.420379786 | yes |
| R11 | (1,1,1,2,3) | 320 | 242 | 290521 | (831,1570,0) | 53 | 57.420379786 | yes |
| R12 | (0,1,1,2,3) | 480 | 242 | 290521 | (827,1574,0) | 56 | 57.420379786 | yes |
| R13 | (1,1,2,2,3) | 480 | 242 | 290521 | (837,1564,0) | 53 | 57.420379786 | yes |

`θ^5/7=57.42037978586719`. Degrees range 188–242; edges=N·deg/2 with N=2401. Zero eigenvalues occur only R05 (96 zeros) and R09 (144 zeros); all graphs connected. w3 ILS lower alpha context (not w1 work): 28,37,37,36,38,36,37,36,38,36,36,37,37,37 for R00..R13.

**Theta-tight reps (12):** R01,R02,R03,R04,R06,R07,R08,R09,R10,R11,R12,R13 — i.e. all except `(0,0,0,1,2)` (36.517283269=θ³) and `(0,0,1,1,3)` (54.996518237).

## m=4 comparison

m=4: N=343, 8 signed-perm orbits, degrees62–80, **six** theta-tight with target `θ^4/7=17.307456172184565`; non-tight `0012=11.006915699=θ²`, `0113=16.576864043`. m=5: N=2401, 14 orbits, degrees188–242, **twelve** theta-tight with target `θ^5/7=57.420379785867`; non-tight R00 theta=θ³, R05. Both are normal abelian Cayley quotients on `F7^{m−1}`, but m=5 has more collisions in π(D5\{0}) hence varying degrees/zero modes; lift implication has identical form (line size7).

## Files / status

- `scripts/01_m5_lines_graphs_theta.py` — enumeration/orbits, quotient graph build (coset keys, S distinct, BFS connectivity), character spectrum, inertia, theta LP. It was run for 11 reps before wrap and stopped; it writes its JSON only at the end, so its full run output was not saved. The script is retained for reproduction.
- `outputs/01_m5_summary.json` — consolidated table, w1 verification status, theta values (w1 first11; w2 remaining/all), lift/implication notes.
- `README.md`, `submission.md`.

**Honest status:** w1 independent verification is partial (all14 enumeration/orbits + first11 graph/spectra/theta; remaining3 structural table quoted from w3/w2). No Θ(C7) bound; theta-tightness open. No files outside scope; no git/installs/`__pycache__`.
