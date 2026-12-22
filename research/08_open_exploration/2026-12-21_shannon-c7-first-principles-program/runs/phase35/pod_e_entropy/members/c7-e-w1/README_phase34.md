# c7-e-w1 — Phase 34: n=18 MITM D-trie and direct-sum verification

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 34 (`task-170`) |
| Target | n18 D-trie via MITM split9+9 (`3^9=19683` halves), syndromes in `F7^6` sum0; verify n9/n12/n15 baselines and n18 direct sums; report D sizes/timing/additive values |
| Status | **Implemented and verified.** MITM uses `39366` half-offsets vs `3^18=387,420,489`; n18 D sizes `1331–2197`; D-build `.09–.27 s`, full trie `.68–1.62 s` per n18 direct sum. All n18 direct sums reproduce tensor additivity `≤1.3e−13`: **n9best⊕n9best D=1521, `R2=.012581517534`, `R_phi=1.032863149578`** (matches target); n9Rphi-best⊕n9Rphi-best D=1681 `R2=.522902975`, `R_phi=.859365582`; mixed; K6^3; K*^3; n6+n12; n15best+line. All `R2/R_phi>0`; `H−L=1.764207812223=12ln7−18lnθ`. No R2/Rphi≤0; no general indecomposable 6D search in w1 |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; no unconditional Theta claim |

Prior: [README_phase33.md](README_phase33.md), [README_phase32.md](README_phase32.md), [README_phase31.md](README_phase31.md).
Natural logs. `p=uniform K⊥`, `|K⊥|=7^{18−6}=7^{12}`;
`D=K⊥∩{0,±1}^18`, `W_d=u1^{wt(d)}`, `Z=Σ_D W_d`;
`K_x(x+d)=W_d/Z`, `m=Z/7^{12}`.

---

## 0. Outcome in one screen

1. **MITM n18 evaluator implemented** (`scripts/trie18.py`): split 18
   coordinates into 9+9; enumerate `3^9=19683` signed halves each
   (39366 total, not `3^18=387,420,489`); compute 6-dimensional mod-7
   syndromes for both halves; bucket right halves and match `s_L+s_R=0`;
   combine matching signed halves to D with weights `W_d=u^wt`; ternary D-trie
   DP from leaf weights `W_d/Z` gives EC, E[-lnC], EH, Ephi and `C_full`;
   then `R_J,R2,R_phi,R_full,H−L`.
2. **Baselines reproduced:** n6 K/K*, n3 L3, n9best
   (`R2=.006290758767,Rphi=.516431575,RJ=−.020822570,Rfull=.003175785`),
   n9 Rphi-best (`R2=.261451488,Rphi=.429682791,RJ=.202629573,Rfull=−.047144443`),
   n12 K*⊕K*, n15 `K6⊕n9best` (`R2=.196544232,Rphi=.845251625`).
3. **n18 direct sums verified** (`outputs/trie18.json`):

   | n18 candidate | dimK | `|D|` | E[a] | `R_J` | `R2` | `R_phi` | `R_full` | `H−L` |
   |---|---:|---:|---:|---:|---:|---:|---:|---:|
   | **n9best⊕n9best** | 6 | 1521 | 5.602487911 | −.041645140 | **.012581518** | **1.032863150** | .006351570 | 1.764207812 |
   | n9Rphi-best⊕n9Rphi-best | 6 | 1681 | 5.802575717 | .405259146 | **.522902975** | **.859365582** | −.094288885 | 1.764207812 |
   | n9best⊕n9Rphi-best | 6 | 1599 | 5.702531814 | .181807003 | **.267742246** | **.946114366** | −.043968658 | 1.764207812 |
   | K6⊕(K*⊕K*) | 6 | 1573 | 5.553070304 | .064852527 | **.251747689** | **.985209208** | .030995221 | 1.764207812 |
   | K6⊕K6⊕K6 | 6 | 2197 | 6.036861567 | .316946301 | **.570760419** | **.986460152** | −.196041002 | 1.764207812 |
   | K*⊕K*⊕K* | 6 | 1331 | 5.311174673 | −.061194360 | **.092241324** | **.984583735** | .144513333 | 1.764207812 |
   | (K6⊕n9best)⊕L3 | 6 | 1521 | 5.577779108 | .166077408 | **.277795443** | **.997742288** | .019079995 | 1.764207812 |

   Additivity residuals `≤1.3e−13` vs sums of component `R_J,R2,R_phi,R_full,
   Ea,target,H−L` (all checks in JSON; max mostly `≤1e−14`). In particular
   **n9best⊕n9best**: `R2=.012581517534206` = `2×.006290758767103`,
   `R_phi=1.03286314957801` = `2×.516431574789006`,
   `R_J=−.041645140200`, `R_full=.006351569738`, D=1521, matching target.
   n9 Rphi-best pair: Rphi `2×.429682791149=.859365582298`, R2
   `2×.261451487651=.522902975303`, D=1681. All candidates hit `{3,4}`
   (117,648 nonzero words checked each).
4. **Timing/cost:** half enumeration/matching D-build `.09–.27 s`; total
   `.68–1.62 s` per n18 candidate (pure Python/NumPy). D sizes:
   1521,1681,1599,1573,2197,1331,1521. No `3^18` array or `|K⊥|=7^12` dense
   arrays allocated. Baseline n15 `K6+shear` D=507 wall `.20 s`.
5. **Positivity:** every n18 direct sum has `R2>0` (`.01258–.57076`) and
   `R_phi>0` (`.85937–1.03286`). **n9best⊕n9best gives R2=.01258>, still
   above n9best `.00629076`**; no further drop below n9 best R2 and no
   R2/Rphi≤0 in these direct sums. `R_J` can be negative (n9best pair, K*^3);
   `R_full` can be negative (n9Rphi pair, mixed, K6^3) while R2/Rphi remain
   positive. No general indecomposable 6D hitting search in this w1
   deliverable; no proof; no unconditional Theta claim.

---

## 1. Formulas / implementation

`build_D_mitm`: signed halves `3^9` each; syndromes
`(K_L d_L, K_R d_R) mod7∈F7^6`; right bucket by syndrome; left matches
`−s_L`; concatenate halves, weight `u^{wtL+wtR}`; Z sum.
`trie_eval`: standard ternary prefix DP with leaf weights `W/Z`; accumulates
`EC,EL,EH,Ephi,nodes`; `Ea=Σ(W/Z)wt`; `target=Ea ln(1/u)`;
`Cfull=Σ(W/Z)²`; outputs `RJ,R2,Rphi,Rfull,H−L`.
`hits_34`: checks all `7^6−1=117648` nonzero combinations (Rank-6
constructions). `H−L` identity `=12ln7−18lnθ=1.76420781222271` matches all
n18 candidates to `≤9e−15`.

---

## 2. Status / missing

**Verified:** MITM 9+9 D enumeration; baselines; seven n18 direct sums and
all scalar additivities; D sizes/timings; H−L. All R2/Rphi positive; R2
minimum among n18 tested is n9best pair `.012581518` > n9 `.006290759`.

**Not done here:** search of genuinely indecomposable 6D hitting K≤F7^18 /
shears/twists/greedy covers; no R2/Rphi≤0 counterexample and no further drop
below n9best. Global R2/Rphi positivity proof open; no unconditional Theta
claim; EOH out of scope.

---

## 3. Reproduction

From `runs/phase34/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/trie18.py
```
New script `scripts/trie18.py` -> `outputs/trie18.json`. Uses copied
`phi_collision.py`, `entropy_lib.py`. No pycache/network/installs/git; writes
only this member directory.

---

## 4. Handoff to lead

- n18 MITM split9+9 implemented: 39366 half offsets; D sizes 1521/1681/1599/
  1573/2197/1331/1521; D-build `.09–.27 s`, total `.68–1.62 s` per n18
  candidate.
- **n9best⊕n9best D=1521: R2=.012581517534206, Rphi=1.03286314957801,
  RJ=−.041645140200, Rfull=.006351569738, HL=1.764207812223** — matches
  target; additivity residual ≤1.3e−13.
- n9Rphi-best pair D=1681: R2=.522902975303,Rphi=.859365582298; all other
  n18 direct sums as table; all R2/Rphi positive. R2 min among n18 direct
  sums remains n9best pair `.01258` > n9 `.00629076`; no further drop, no
  R2/Rphi≤0. No indecomposable 6D search in w1; no unconditional Theta claim.
