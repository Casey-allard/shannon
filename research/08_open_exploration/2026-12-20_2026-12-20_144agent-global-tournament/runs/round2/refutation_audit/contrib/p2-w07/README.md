# p2-w07 — exact/LP certificate for the W04 `P6 <= C7` and `C4 <= Kbar_2` co-homomorphism failures

| Field | Value |
| :--- | :--- |
| Agent | `p2-w07` (Pod 2 `pod2_vrana`, refutation audit) |
| Assignment | exact/LP lower-bound certificate for `P2-W04-CLOSEDWALK-FCC` values `phi(P6)=3.3737208639... > 3.2786022621...=phi(C7)` (hence `P6 <= C7` violation) and `phi(C4)=2.0685100893... > 2=phi(Kbar_2)` |
| Status | **computer-assisted (exact arithmetic) / refuted** — proof-level co-homomorphism failures certified by closed forms, primal/dual LP certificates, and exact integer 100th-power comparisons |
| Shared gate | final v7 context (`GATE_VERSION 2026-12-20-v7`); no Round-1 artifact modified; no candidate evaluator imported |

## 1. Result

For the frozen Round-1 object `P2-W04-CLOSEDWALK-FCC`
(`w_v=c4(v)^3*c5(v)^(-2.23)`, `C(G)=D_w QSTAB(G)^o ∩ STAB(G)^o`,
`phi(G)=1/max_{b∈C(G)} min_v b_v`), clean-room LP + explicit certificates give:

- **`phi(P6) = 3.373720863910995344...`**  vs  **`phi(C7) = 3.278602262107158316...`**
  → **`phi(P6) > phi(C7)`**, excess **`0.095118601803837027...`**.
  The verified co-homomorphism `P6 <= C7` requires `phi(P6) <= phi(C7)`; hence **`P6_le_C7` fails**.
- **`phi(C4) = 2.068510089292281096...`**  vs  **`phi(Kbar_2) = 2`**
  → **`phi(C4) > phi(Kbar_2)`**, excess **`0.068510089292281096...`**.
  The verified co-homomorphism `C4 <= Kbar_2` requires `phi(C4) <= phi(Kbar_2)`; hence **`C4_le_Kbar_2` fails**.
- Corroborating the other two gate-v7 co-hom failures: `phi(P6)=3.3737208639... > 3=phi(Kbar_3)` (`P6 <= Kbar_3`) and `phi(P3)=2.436977360451807... > 2=phi(Kbar_2)` (`P3 <= Kbar_2`).

This independently reproduces the frozen Round-1 evaluator's numbers with **max absolute error `4.44e-16`** (clean-room HiGHS LP, no shared code), and upgrades them to exact certified values (below).

## 2. Exact closed forms and primal/dual LP certificates

For each graph, let `t* = max { t : ∃ b ∈ C(G), b_v ≥ t ∀v }`; then `phi(G)=1/t*`.
Write `w_v = c4(v)^3 / c5(v)^(223/100)`.

### 2.1 `P6`

Closed-walk data: `c4=[9,18,19,19,18,9]`, `c5=[21,46,51,51,46,21]`, so

- `w0 = 9^3 / 21^(223/100)` at vertices `0,5` (`≈0.8206887895048836`),
- `w1 = 18^3 / 46^(223/100)` at vertices `1,4` (`≈1.142529837612955`),
- `w2 = 19^3 / 51^(223/100)` at vertices `2,3` (`≈1.0675280867251489`).

Claimed and certified:
```
    1                 1           w0 w2
t* = ------------------- = --------------- ,    phi(P6) = 2/w0 + 1/w2
     2/w0 + 1/w2          w0 + 2 w2
   = 3.373720863910995344582690638281422103038707756740...
```
**Primal feasible point** (`b = t*·1`): choose edge clique weights
`lambda_{01}=lambda_{45}=t*/w0`, `lambda_{23}=t*/w2`, others `0`;
`sum lambda = t*(2/w0+1/w2)=1`; set `q_v=t*/w_v`, so `b_v=w_v q_v=t*`.
Coverage `Σ_{C∋v} λ_C ≥ q_v` holds with equality at `v=0,2,3,5` and slack at `v=1,4` (since `w1>w0`). STAB constraints:
triples sum to `3t* ≈ 0.889 < 1` (`phi(P6)>3` proved below), pairs to `2t*<1`.
Hence `b ∈ C(P6)` and `phi(P6) ≤ 1/t*`.

**Dual certificate** (proves `t ≤ t*` for every feasible point, hence `phi(P6) ≥ 1/t*`):
```
t* = w0 w2/(w0+2w2)
beta  = (beta0,0,beta2,beta2,0,beta0), beta0=w2/(w0+2w2), beta2=w0/(2(w0+2w2))
alpha = (t*,0,t*/2,t*/2,0,t*) ,  a0 = t*
```
Multiply the LP constraints `(Σλ ≤ 1)` by `a0`, the coverage constraints
`(q_v ≤ Σ_{C∋v}λ_C)` by `alpha_v≥0`, vertex constraints `(t ≤ w_v q_v)` by `beta_v≥0`.
Then `Σ_v beta_v = 1`, `alpha_v = w_v beta_v` for all `v`, and
`a0 ≥ alpha_u+alpha_v` on every edge (equality on the three matching edges
`01,23,45`, slack `t*/2` on `12,34`). All variables `λ,q≥0`, so the weighted sum
gives `t ≤ a0 = t*`. Therefore `phi(P6) = 1/t* = 2/w0 + 1/w2` **exactly**.

### 2.2 `C7`

`c4=19`, `c5=51` at every vertex, so `w_v=W=w2=19^3/51^(223/100)` for all `v`.
`phi(C7)=7/(2W)`:
```
         7                    2W
  phi = ---- = 3.278602262107158316806917805867536458675621880128... ,  t* = ---
        2W                     7
```
Primal: `b=t*·1`, uniform edge weights `λ_e=1/7` (sum 1, coverage `2/7=q=b/W`), STAB triples `3t*=6W/7<1` (uses `W<7/6`, exact below). Dual: `β_v=1/7`, `α_v=W/7`, `a0=2W/7`; `Σβ=1`, `α_v=Wβ_v`, every edge sum `α_u+α_v=2W/7=a0`; equivalently `7t ≤ W Σq ≤ 2W`. Hence `phi(C7)=7/(2W)` exactly.

### 2.3 `C4`

`c4=21`, `c5=61` at every vertex, `w4=21^3/61^(223/100)≈0.9668794995746329`.
`phi(C4)=2/w4=2.068510089292281096...`, `t*=w4/2=0.483439749787316...`.
Primal: `b=t*·1`; matching cliques `{0,1},{2,3}` each weight `1/2` (sum 1, coverage `1/2=q=b/w4`); STAB pairs `2t*=w4<1` (exact below). Dual: `β_v=1/4`, `α_v=w4/4`, `a0=w4/2`; `4t ≤ w4 Σq ≤ 2w4`. Exact.

### 2.4 `Kbar_2`

`c4=c5=1` so `w=1`. `QSTAB(Kbar_2)^o = STAB(Kbar_2)^o = {b≥0: b0+b1≤1}`.
Primal `b=(1/2,1/2)`, `t*=1/2`; dual `b0+b1≤1`, `b_v≥t` ⇒ `2t≤1` ⇒ `t≤1/2`.
Hence `phi(Kbar_2)=2` exactly. (`Kbar_3` similarly `phi=3`; `P3` by the same LP gives `2.436977360451807...`.)

## 3. Exact integer comparisons (no floating-point trust)

All weights are positive algebraic numbers with `w^100` rational. The decisive comparisons are verified with exact Python big integers:

1. **`phi(P6) > phi(C7)`**
   `2/w0 + 1/w2 > 7/(2w2)` ⇔ `4 w2 > 5 w0`
   ⇔ `(4·19^3)^100 · 21^223 > (5·9^3)^100 · 51^223`
   — **True** (lhs 739 digits, rhs 737 digits).
2. **`phi(C4) > 2`**
   `2/w4 > 2` ⇔ `w4 < 1` ⇔ `21^300 < 61^223`
   — **True** (397 vs 399 digits).
3. Supporting bounds for primal feasibility:
   - `1 < W < 7/6`: `19^300 > 51^223` and `19^300·6^100 < 51^223·7^100` — both True.
   - `phi(P6) > 3`: `w0 < 83/100` and `w2 < 107/100` (integer checks `9^300·100^100 < 21^223·83^100`, `19^300·100^100 < 51^223·107^100` — both True), hence
     `phi(P6) > 200/83 + 100/107 = 29700/8881 = 3.3442... > 3`.

## 4. Explicit co-homomorphism maps verified

For `H <= G` we need a homomorphism `\overline H -> \overline G`; script `is_hom` checks every edge of the complement maps to an edge of the target complement.

| Relation | Map `\overline H -> \overline G` | Hom checked | Required | Actual | Violation |
| :--- | :--- | :---: | :--- | :--- | :---: |
| `P6 <= C7` | `(0,0,2,2,4,4)` | yes | `phi(P6) <= phi(C7)` | `3.3737208639 > 3.2786022621` | **yes**, excess `0.0951186018` |
| `C4 <= Kbar_2` | `0→0, 2→1, 1→0, 3→1` i.e. `(0,0,1,1)` | yes | `phi(C4) <= phi(Kbar_2)` | `2.0685100893 > 2` | **yes**, excess `0.0685100893` |
| `P6 <= Kbar_3` | `(0,0,1,1,2,2)` | yes | `phi(P6) <= 3` | `3.3737208639 > 3` | yes, excess `0.3737208639` |
| `P3 <= Kbar_2` | `(0,0,1)` (`0→0,2→1,1→0`) | yes | `phi(P3) <= 2` | `2.4369773605 > 2` | yes, excess `0.4369773605` |

(The companion `P6 <= Kbar_3` and `P3 <= Kbar_2` entries are additional independent checks; the assigned two are the first two rows.)

## 5. Prior proof-level artifact (from before the redirect)

Before the redirect I produced an explicit counterexample to global tensor closure for the same frozen object on `C7 boxtimes C7`, stored under `runs/round2/po1_closedwalk_fcc/contrib/p2-w07/verify_counterexample.py` + `output_counterexample.json` (not modified after the redirect). Recap: with `W=19^3/51^(223/100)` and `a=5-4W, s=2W-2`, the vectors
`b=(a,s,s,s,s,s,a)` and `c=shift_3(b)=(s,s,a,a,s,s,s)` lie in `C(C7)`, while for the independent set
`S=[(0,6),(1,2),(1,4),(2,0),(3,3),(3,5),(4,1),(5,6),(6,1),(6,3)]` of `C7 boxtimes C7`,
`(b⊗c)(S)=a^2+4as+5s^2=4W^2-8W+5=1+4(W-1)^2 ≈ 1.01824015 > 1`.
Thus `b⊗c ∉ STAB(C7⊠C7)^o`, hence `b⊗c ∉ C(C7⊠C7)`; the `QSTAB^o`/`D_w` half is tensor-closed and satisfied.

## 6. Files and reproduction

- `script.py` — clean-room implementation: exact integer closed-walk counts, general corner LP (HiGHS), explicit primal/dual certificates for `P6,C7,C4,Kbar_2` (+`P3,Kbar_3`), exact integer 100th-power checks, co-hom map verification. Prints one JSON object.
- `output.json` — captured output of `script.py`.
- `README.md`, `submission.json`.

```bash
cd "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/contrib/p2-w07"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

No `__pycache__`, no commits, no Round-1 file modified. Runtime ~0.3 s.
