# c7-e-w3 — Phase 29: 4D hitting subspaces `K≤F7^12`, triangular shears, and why shears lower `R2`

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-155`) |
| Phase-29 target | theory of 4D hitting `K≤F7^12`; shears/twists preserving hitting; why shears lower R2; relate n9 shear min `.00629076`; characterize minima/obstruction |
| Status | `partial` — 4D covering reformulation and triangular-shear mechanism established. Exact n12 D-trie validates direct sums and `n9shear⊕line`; all positive. Own shear surveys (1500 upper-triangular shears of `K6⊕K6`, 160 of `K6⊕line⊕line`) all hitting, no R2/Rphi≤0 (min own `.324598`/`.734064`); optimized shears are needed to approach zero. Pod S n9 shear min `R2=.006290758767>0` (with `R_J=−.020822570`, `R_phi=.516431575`, `R_full=.003175785`); n9 Rphi min `.429682791>0`. **No R2≤0 or Rphi≤0 found anywhere**; no proof nonnegativity. Mechanism: shears mix columns across blocks, alter `D=K⊥∩{0,±1}^n`/trie and target, increase collision variance/Jensen gap; R_J/R_full can fail while pointwise `E[−lnC_i]` (R2) and `φ(C_i)` (Rphi) remain positive. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. 4D hitting as a covering of PG(3,7)

`K≤F7^12`, dim4; generator `G` 4×12; coordinate functionals `ℓ_i(v)=(vG)_i`. Hitting: every nonzero `v∈F7^4` has some `ℓ_i(v)∈{3,4}={±3}`.

- `|PG(3,7)|=(7^4−1)/6=400` projective points, 2400 nonzero vectors. Since all scalar multiples are in K, hitting iff every projective point's 12 coordinate values cover all three classes of `F7*/{±1}`.
- Equivalently `K∩{0,±1,±2}^12={0}` (scale a missing class to ±3), and the 18 affine hyperplanes `{ℓ_i=3}`, `{ℓ_i=4}` cover `K\{0}` (each 7^3=343 vectors).
- `K⊥` has dimension8, `|K⊥|=7^8=5,764,801`; uniform `p` on `K⊥` is an exact P12 u1 face minimizer (`W^{⊗12}p=θ^{-12}1`). Actual entropy gap `H−L=8ln7−12lnθ=1.17613854148...`.
- Translation invariance: `D=K⊥∩{0,±1}^12`, `W_d=u1^{wt(d)}`, `Z=ΣW_d`, leaf weights `W/Z`; D-trie computes `E[a]=Σwt W/Z`, target, `E C_i`, `E[−lnC_i]`, `Eφ(C_i)`; `R2=ΣE(−lnC_i)−target`, `Rphi=ΣEφ(C_i)−target`. Box size `3^12=531441` filtered by 4 linear constraints; our D sizes ~117–197.

---

## 2. Direct sums and validated n12 values (`scripts/01_n12_hitting.py` → `outputs/01_n12_hitting.json`)

Block direct sums of hitting spaces are hitting; uniform on `K⊥` is tensor product; R2/Rphi/RJ/Rfull are additive. Exact D-trie values (all hitting verified over 2400 nonzero v):

| n12 K | `R2` | `R_phi` | `R_J` | `R_full` | `E[a]` | |D| |
|---|---:|---:|---:|---:|---:|---:|
| `K6⊕K6` | .380506946 | .657640101 | .211297534 | −.130694002 | 4.024574 |169|
| `K*⊕K*` | .061494216 | .656389157 | −.040796240 | .096342222 | 3.540783 |121|
| `K6⊕K*` | .221000581 | .657014629 | .085250647 | −.017175890 | 3.782679 |143|
| `n9shear⊕line` | .087541970 | .668922238 | .060428641 | .084426996 | 3.565492 |117|

Additivity checks: `K6⊕K6` R2 `2·.190253473=.380506946`, Rphi `2·.328820051=.657640102`; `K*⊕K*` `2·.030747108=.061494216`, `2·.328194578=.656389157`; `K6⊕K*` `.190253473+.030747108=.221000581`, Rphi `.328820051+.328194578=.657014629`; `n9shear⊕line` R2 `.006290759+.081251211=.087541970`, Rphi `.516431575+.15249066=.668922235`. All positive; direct sums inherit positivity from positive factors.

---

## 3. Triangular shears/twists preserving hitting

A general safe family is **upper-triangular shear**: partition coordinates into blocks, with diagonal block rows forming hitting spaces; rows from an earlier block may have arbitrary entries in later blocks, while later rows have zero entries in earlier blocks. For a coefficient vector `v`, let the first nonzero block coefficient be `v_1`; its diagonal block contribution alone is a nonzero vector of a hitting code and lies entirely in that block (upper rows only affect later blocks), so some coordinate in that block is `±3`. Thus hitting is automatic.

Examples:
- **n9 shear** = `K6` in first6 coords + line `L=(1,2,3)` in last3; rows0,1 last3 arbitrary (`[1,0,0]`, `[6,1,1]` in Pod S best); row2 `(0...0,1,2,3)`. Hitting automatic by triangular argument; optimized shear gives the n9 best values.
- **n12 `K6⊕K6`** rows0,1 may have arbitrary last6 entries; rows2,3 are `K6` in last6. We sampled 1500 random shears; **all 1500 hitting** (no rejection); 12 evaluated had R2 `.3836–.47+`, Rphi `.83–.93`, all positive (not below direct `.3805` in sample).
- **n12 `K6⊕line⊕line`**: rows0,1 K6 first6 arbitrary shear into last6; row2 line in coords7–9 + shear into10–12; row3 line in10–12. 160 random shears all hitting; min own R2 `.324598`, Rphi `.734064`; direct no-shear value R2 `.190253+2·.081251=.352756`, so shears modestly lower R2 but not near zero. No negative.
- More general shears with lower rows contributing to earlier blocks can break hitting; must be checked over all 2400 nonzero vectors.

No exhaustive classification of all 4D hitting spaces; direct sums and these triangular families are subsets. Own random surveys are small; w2/w4 broader searches are authoritative for n12 minima (not available in this member at writing).

---

## 4. Why shears lower `R2`: n9 evidence and mechanism

Pod S n9 optimized shear (rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)`):
`R2=+.006290758767` (vs direct sums `.111998+`), `E[a]=2.80124396`, `target=1.64954782`, `C_full=.191527553`, `R_J=−.020822570`, `R_phi=.516431575`, `R_full=.003175785`. Another n9 shear has `R_phi=.429682791` with `R2=.261451488`, `R_J=.202629573`, `R_full=−.047144443`.

Mechanism:
1. Shear changes last-block coordinates as linear functions of earlier parameters; this changes which vectors lie in the box `{0,±1}^n`, hence changes `D`, its weights and the prefix trie. Conditional collision sequence `C_i` distribution changes, including high-collision/deterministic tails; `E[a]`/target also shifts.
2. `R_J=Σ−ln(E C_i)−target` is Jensen-before-log; high-collision tails inflate `E C_i`, so `R_J` can go negative (`.−020823` at best n9 shear). `R2=ΣE[−ln C_i]−target` keeps the pointwise log expectation and remains positive `.00629`; `R_phi≥R2` using exact `φ(C_i)≥−ln C_i` is even more robust (`.51643`; its own minimum `.429683`). `R_full` can be negative at some shears (`.−04714` at Rphi-min) and positive at others (`.00318` at R2-min), already dead as a uniform target.
3. Shear strength can drive the R2 margin from n6 `.021955` to n9 `.006291` (factor ~3.5), with no sign change: `R2` is close to zero but positive; `R_phi` remains >`.429`. No obstruction theorem to a negative value is known; finite scans are non-exhaustive. If an even stronger shear pushes R2 below0 while Rphi stays positive, that would falsify only R2, not entropy positivity; no such point found.

**Exact missing result:** a uniform proof of `R2≥c n` or `R_phi≥c n` on hitting-plane/shear families, or a certified counterexample R2/Rphi≤0, or a classification of shears minimizing R2. No overclaim; all numerical values are float64 D-trie plus exact additivity checks.

No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase29/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_n12_hitting.py` → `outputs/01_n12_hitting.json`, `outputs/01_run.log` | n12 D-trie evaluator; 2400-vector hitting checks; direct sums; random upper-triangular shear surveys; sample G/D/EC arrays; theory notes |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase28/27 results/synthesis, phase29 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| 4D hitting ⇔ PG(3,7) 400 projective points coordinate values cover three classes; ⇔ K∩{0,±1,±2}^12={0}; 18 affine hyperplanes cover K\{0}; |K⊥|=7^8 uniform P12 u1 minimizer; H−L=1.17613854148 | proof/reformulation | §1 |
| Direct sums exact positive: K6⊕K6 .380506946/.657640101; K*⊕K* .061494216/.656389157; K6⊕K* .221000581/.657014629; n9shear⊕line .087541970/.668922238; additive matches factors | exact D-trie | §2; `01_n12_hitting.json` |
| Triangular shears preserve hitting; 1500 K6⊕K6 random shears all hit, sampled R2≥.3836; 160 K6⊕L⊕L random shears all hit, min own R2 .324598,Rphi .734064; no negative | numeric non-exhaustive | §3 |
| n9 optimized shear R2 .006290758767>0,Rphi .516431575,RJ −.020822570,Rfull .003175785; Rphi min .429682791>0 with Rfull−.047144; mechanism shear-induced high-collision tails/Jensen gap; R2 close to zero but positive | Pod S/phase28 evidence + mechanism | §4 |
| Uniform proof R2/Rphi≥cn; counterexample R2/Rphi≤0; shear classification/minima | **OPEN**, none found | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
