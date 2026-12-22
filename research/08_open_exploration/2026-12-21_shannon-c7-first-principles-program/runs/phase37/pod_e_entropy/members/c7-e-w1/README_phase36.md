# c7-e-w1 — Phase 36: n=21 MITM 10+11 D-trie and direct-sum verification

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 36 (`task-176`) |
| Target | n21 D-trie via MITM split10+11 (`3^10=59049`, `3^11=177147`), syndromes in `F7^7` sum0; verify n9/n12/n18 baselines and n21 direct sums additive; report D sizes/timing/values |
| Status | **Implemented and verified.** MITM uses `236,196` half-offsets vs `3^21=10,460,353,203`; n21 D sizes `3993–6591`; D-build `.32–.57 s`, full trie `.67–1.19 s` per n21 direct sum. All additive residuals `≤4.2e−13`. **n12best⊕n9best D=4719: `R2=.050201623218`, `R_phi=1.171275675179`** (w2 min), `R_J=−.015467806`, `R_full=.099518007`; **n9best²⊕L3 D=4563 `R2=.093832728623`**; K*³⊕L3 D3993 `.173492535014`; K6³⊕L3 D6591 `.652011630167`; n12star⊕n9best D4719 `.067784974717` (w4 direct). All n21 R2/Rphi positive; `H−L=2.058242447593=14ln7−21lnθ`. No R2/Rphi≤0; no general indecomposable 7D search in w1 |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior: [README_phase35.md](README_phase35.md), [README_phase34.md](README_phase34.md), [README_phase33.md](README_phase33.md).
Natural logs. `p=uniform K⊥`, `|K⊥|=7^{21−7}=7^{14}`;
`D=K⊥∩{0,±1}^21`, `W_d=u1^{wt(d)}`, `Z=Σ_D W_d`; `K_x(x+d)=W_d/Z`,
`m=Z/7^{14}`.

---

## 0. Outcome in one screen

1. **MITM n21 evaluator implemented** (`scripts/trie21.py`): split 21
   coordinates into 10+11; enumerate `3^10=59049` and `3^11=177147` signed
   halves (236,196 total, not `3^21=10.46B`); compute 7-dimensional mod-7
   syndromes encoded base-7; bucket right halves and match `s_L+s_R=0`;
   combine signed halves to D with weights `W_d=u^wt`; ternary D-trie DP with
   leaf weights `W_d/Z` computes EC, E[-lnC], EH, Ephi, Cfull, Ea, target,
   R_J,R2,R_phi,R_full,H−L. D direct sums equal products of component D sizes.
2. **Baselines reproduced:** n9best (`R2=.006290759,Rphi=.516431575,RJ=−.020822570,Rfull=.003175785,D39`),
   n9 Rphi-best (`R2=.261451488,Rphi=.429682791,RJ=.202629573,Rfull=−.047144443,D41`),
   n12best order-min K*⊕K* (`R2=.043910864451,Rphi=.654844100390,RJ=.005354764,D121`),
   n12star K*⊕K* (`R2=.061494216,Rphi=.656389157,D121`),
   n18 n9best² (`R2=.012581518,Rphi=1.032863150`), n18 K*³
   (`R2=.092241324,Rphi=.984583735`); n6 K6/K* and L3 baselines for
   additivity.
3. **n21 direct sums verified** (`outputs/trie21.json`):

   | n21 candidate | dimK | `|D|` | E[a] | `R_J` | `R2` | `R_phi` | `R_full` | `H−L` |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | **n12best⊕n9best** | 7 | 4719 | 6.342027071 | −.015467806 | **.050201623** | **1.171275675** | .099518007 | 2.058242448 |
   | n9best²⊕L3 | 7 | 4563 | 6.366735874 | .039606071 | **.093832729** | **1.185353813** | .087602781 | 2.058242448 |
   | K*³⊕L3 | 7 | 3993 | 6.075422636 | .020056851 | **.173492535** | **1.137074398** | .225764544 | 2.058242448 |
   | K6³⊕L3 | 7 | 6591 | 6.801109530 | .398197512 | **.652011630** | **1.138950815** | −.114789791 | 2.058242448 |
   | n12star⊕n9best | 7 | 4719 | 6.342027071 | −.061618810 | **.067784975** | **1.172820732** | .099518007 | 2.058242448 |

   Additivity residuals max `≤4.2e−13` across Ea,target,RJ,R2,Rphi,Rfull,H−L
   (JSON `checks`). Key checks:
   - **n12best⊕n9best**: R2 `.043910864451+.006290758767=.050201623218`;
     Rphi `.654844100390+.516431574789=1.171275675179`; RJ
     `.005354764−.020822570=−.015467806`; Rfull
     `.096342222+.003175785=.099518007`. **Matches w2 minimum
     R2 `.050201623217949` and rphi `1.171275675`; D=4719.**
   - **n9best²⊕L3**: R2 `2×.006290758767+.081251211089=.093832728623`;
     Rphi `2×.516431574789+.152490662954=1.185353812532`;
     **D=39²×3=4563**.
   - **K*³⊕L3**: R2 `3×.030747107975+.081251211089=.173492535014`;
     Rphi `3×.328194578473+.152490662954=1.137074398372`;
     **D=11³×3=3993**.
   - **K6³⊕L3**: R2 `3×.190253473026+.081251211089=.652011630167`;
     Rphi `3×.328820050559+.152490662954=1.138950814632`;
     **D=13³×3=6591**.
   - **n12star⊕n9best**: R2 `.061494215950+.006290758767=.067784974717`;
     Rphi `.656389156946+.516431574789=1.172820731735`; **D=121×39=4719**.
   All n21 candidates hit `{3,4}` (all `7^7−1=823542` nonzero words checked
   each); H−L `2.058242447593=14ln7−21lnθ` matches all to `≤4e−14`.
4. **w2/w4 lead values:** w2 min R2 `.050201623217949` at
   n9_n6R2min2 D4719 / Rphi `1.171275675` confirmed by our
   n12best⊕n9best. w4 direct n12K*K*⊕n9best `.067784974717` confirmed by
   n12star⊕n9best. w2 min Rphi `1.011856245` at n9rphi²⊕line D5043 is
   consistent with additive Phase34 values:
   Rphi `2×.429682791149+.152490662954=1.011856245252`, R2
   `2×.261451488+.081251211089=.604154186?`; not re-evaluated in w1 rows
   (reported by w2). All positive.
5. **Timing/cost:** D-build `.32–.57 s`; full trie `.67–1.19 s` per n21
   candidate (pure Python/NumPy); D sizes 4563/3993/6591/4719; no `3^21`
   or `|K⊥|=7^14` arrays allocated. Baselines n18 D=1521 took `.14 s`.
6. **Positivity:** all n21 direct sums have R2>0 (`.05020–.65201`) and
   Rphi>0 (`1.1371–1.1854`). **Minimum tested n21 R2 `.050201623` is above
   n9best `.006290759`**; no further drop below n9best and no R2/Rphi≤0 in
   these direct sums. R_J negative at n12best⊕n9best and n12star⊕n9best
   (−.0155/−.0616); R_full negative at K6³⊕L3 (−.11479) while R2/Rphi
   positive. No general indecomposable 7D hitting search in this w1
   deliverable; no proof; no unconditional Theta claim.

---

## 1. Implementation notes

`build_D_mitm`: signed halves, 7 mod-7 syndromes encoded base-7 to integer
keys; right buckets; left matches negative key; concatenate; weight
`u^{wtL+wtR}`; D product box for direct sums naturally reproduced.
`trie_eval`: standard prefix DP over D, leaf mass `W/Z`; accumulates
EC/E[-lnC]/EH/Ephi; Cfull=Σ(W/Z)²; Ea=Σ(W/Z)wt; target=Ea ln(1/u);
R_J=Σ−ln(EC)−target; R2=ΣE[-lnC]−target; Rphi=ΣEφ(C)−target;
Rfull=−ln Cfull−target; H−L=ΣEH−target.
`hits_34`: all `7^dimK−1` nonzero coefficient words (dim7: 823,542) checked
in chunks for coordinate in `{3,4}`; all passed.

---

## 2. Status / missing

**Verified:** MITM n21 split10+11, baselines n9/n12/n18, five n21 direct
sums and additivity, hitting, D sizes/timings, H−L; all R2/Rphi positive;
minimum n21 R2 `.050201623` > n9 `.006290759`.

**Not done here:** general indecomposable 7D hitting K≤F7^21 / shears/twists/
greedy covers; no R2/Rphi≤0 and no drop below n9best. Global R2/Rphi
positivity proof open; no unconditional Theta claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase36/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/trie21.py
```
New script `scripts/trie21.py` -> `outputs/trie21.json`. Uses copied
`phi_collision.py`, `entropy_lib.py`. No pycache/network/installs/git; writes
only this member directory.

---

## 4. Handoff to lead

- n21 MITM split10+11 works: 236,196 half-offsets; D sizes3993/4563/4719/
  6591; D-build `.32–.57 s`, total `.67–1.19 s`/candidate.
- **n12best⊕n9best D4719: R2=.050201623218, Rphi=1.171275675179,
  RJ=−.015467806, Rfull=.099518007, HL=2.058242447593** — matches w2 min
  R2 `.050201623217949` / Rphi1.171275675; additivity residual ≤4.2e−13.
- n9best²⊕L3 D4563 R2=.093832728623,Rphi=1.185353812532; K*³⊕L3 D3993
  R2=.173492535014,Rphi=1.137074398372; K6³⊕L3 D6591
  R2=.652011630167,Rphi=1.138950814632; n12star⊕n9best D4719
  R2=.067784974717 (w4 direct),Rphi=1.172820731735.
- All n21 R2/Rphi positive; min n21 R2 .050201623 > n9 .006290759; no drop/
  R2/Rphi≤0. w2 min Rphi1.011856245 at n9rphi²⊕line D5043 additive-consistent
  (not re-evaluated in w1); no indecomposable 7D search in w1; no
  unconditional Theta claim.
