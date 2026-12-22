# c7-e-w1 (p102-w1) — Phase 102: B=n24new rank1 gap via exact F2 decomposition + exact Decimal gain/rate checks + corrected BnB setup

**Scope:** writes only under `runs/phase102/pod_e_entropy/members/c7-e-w1/`. Recurrence-only; **no Θ(C₇) or rate improvement claim**; corridor unchanged. Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
C++ only for search/BnB (binaries kept in `/tmp`, not here).

## 0. Bottom line

1. **Exact F2 reduction (rigorous algebra + 119-digit Decimal verification).**
   Let `r=(1,1,-1)`, `t*=(0,0,3,0,0,6,0)^T`, `D21={x∈{0,±1}^{21}:K21 x=0}`, `Xp={x∈{0,±1}^{21}:K21 x=t*}` (|D21|=7721, |Xp|=7517, zero + both signs). Then
   `D24 = {(0,x):x∈D21} ⊔ {(r,x):x∈Xp} ⊔ {(-r,x):x∈-Xp}`,
   `W24=span_F7(D24)=span((0,D21),(r,x0))`, `dim W24=14`, and every `ℓ∈W24*` is uniquely `(m,b)` with `m∈W21*=F7^13`, `b∈F7`:
   `ℓ(0,x)=m(x)` for `x∈D21`, `ℓ(r,x)=b+m(x-x0)` for `x∈Xp` (with `x-x0∈W21`).
   Writing `A0(m)=Z21^{-1}Σ_{x∈D21}u^{wt(x)}1[m(x)∈±1]` and `Ac(m,b)=Z21^{-1}Σ_{x∈Xp}u^{wt(x)}1[b+m(x-x0)∈±1]`, the exact identity
   `p_+(ℓ) = (A0(m) + 2u^3 Ac(m,b))/(1+2u^3)` holds, because the coset weight enumerator identity `Mc:=Σ_{x∈Xp}u^{wt(x)}=Z21` (and hence `Z24=Z21(1+2u^3)`) holds **exactly**; it was verified to `<1e-118` in 120-digit Decimal (`outputs/04_exact.json`), using `u^3-2u^2-u+1=0`, `u=1/(2cosπ/7)`, `p*=2u/(1+2u)`.
   Equivalently the problem dropped from 7^14 functionals on dim14 to `m∈F7^13` plus `b∈F7`; symmetry `(m,b)↔(-m,-b)` reduces to branches `b=0,1,2,3` (and `b=0` restricts `m` up to sign).
2. **Global P1≤p* for B=n24new: NOT RIGOROUSLY COMPLETED by w1; no counterexample.**
   Search evidence: unrestricted hill-climb/coordinate-ascent over the reduced `(t,b)` space (fresh seed 1020001) finds max `p_+=0.4984566348240828`, attained at `m=x10` (ambient `a=e0+e13`), `b=0`; margin `p*-p_+=0.0275909070`. Exhaustive/multi-start searches done: best `p_+` in n24new remains `0.4984566348240828`, far below `p*=0.5260475418008435153`.
   The corrected exhaustive branch-and-bound over the reduced space (fixed `dfs(0)` — see §4; parallel branches `b=0,1,2,3`) was launched but **did not finish within this member's window**; partial outputs are `outputs/05_bnb_b*.json` (empty means still running / no completion record; see §3). Therefore w1 does **not** claim a proof of global P1≤p* for n24new. (Phase102 PodV reports the same global P1 gap remains open; P1 facts are search-only.)
3. **Full-gain G21/G12 for B=n24new: rigorously closed in Phase102 by the audited fixed-dfs0 bad-symbol BnB (PodV w4/lead), independently corroborated by lead's raw-D certificate.** This member independently verifies the exact constants, the candidate distributions/gains, and the reduction; any proof of P1≤p* would immediately imply `G_A≤δ_A p*` for both outers. For the exact best search candidate `a=e0+e13`:
   `p0=..., p±1=0.498456634824082790495..., p±2=0.063286545200954406919..., p±3=0`,
   `G21=-0.004699871858088284393...`, `G12=-0.004275135361906951777...` (both strongly negative; exact Decimal outputs/04_exact.json).
   Exact `δ21 p*=0.000313175176067...`, `δ12 p*=0.001868465767856...`. PodV fixed-dfs0 bad-symbol complete BnB enumerates all leaves with non-negligible gain (thresholds `≈.0028349` n24/A21, etc.), all leaves have bad=0, min leaf full cost margins `+1.7380e-5` (n24/A21) and `+1.0369e-4` (n24/A12) above `δ_A p*` targets ⇒ **for every rank1 ℓ on W24*, G21(ℓ)<δ21 p* and G12(ℓ)<δ12 p***. This is the full-gain closure; no rank1 F2 gain/rate improvement or counterexample.
4. **Phase101 n21 global-P1 proof retracted.** w1 confirms the audit: Phase101 `bnb_bad.cpp` started `dfs(1,...)`, so `t[0]=0` was never branched and the claimed `complete=true` covered only the hyperplane `t0=0` (6/7 omitted). That n21 P1≤.52604748427 claim is **unsound/withdrawn**; Phase102 uses fixed `dfs(0)` in all our BnB scripts. (Phase101 n21 full-gain enumeration `3^13` including t0 is unaffected and valid.)

## 1. Files

- `scripts/01_prep.py` → `outputs/01_prep.json`, `outputs/affine_tables.npz`, `C0.bin/Cp.bin/q0.bin/qc.bin`: load authoritative Phase100 w2 D arrays; verify block split, RREF W21 basis, coordinate tables `C0=C0(m on D21)`, `Cp=Cp(m on x-x0 for Xp)`; Z21, Mc, β/α.
- `scripts/02_hill.cpp` → `outputs/02_hill.log`: fast multi-start coordinate ascent over `(t,b)` maximizing `p_+` and separately `A0+Ac`; demonstrates pointwise `A0+Ac≤1` is FALSE (max found `S=1.04619` at a non-extremal `t`), while max `p_+=0.498456634824` stays at the coordinate/b=0 candidate.
- `scripts/03_export_bnb.py` → `outputs/03_bnb_meta.json`, `outputs/bnb_input.txt`: export 11377 affine rows (D21 pairs + coset rows) in a greedy **max-newly-determined-mass** flag basis of `W21*` for reduced BnB. Cumulative determined mass profile `[.04365,.08131,.12542,.18283,.24852,.31766,.41070,.49302,.59782,.71492,.88232,1.02369,1.21415]`; pruning threshold `theta_b=(1-p*)(1+2u^3)-1/Z21=0.508285632081790533...`.
- `scripts/bnb3.cpp` → `/tmp/bnb3_102`: parallel fixed-`dfs(0)` BnB for fixed `b`, over projective `t` (b=0) or full `t` (b=1,2,3); runs per branch `outputs/05_bnb_b*.json`.
- `scripts/04_exact.py` → `outputs/04_exact.json`: 120-digit Decimal u root, Z21, Mc, Z24, exact p*, best candidate p0/p±1/p±2/p±3 and G21/G12; verifies `Mc=Z21`, `Z24=Z21(1+2u^3)`.
- `scripts/04_bnb_n21_corrected.cpp`: fixed-dfs0 copy of Phase101 n21 solver retained as audit artifact (its background rerun was killed to avoid duplicating w3/w5's corrected n21 runs).
- `submission.json`, `submission.md`, this `README.md`.

## 2. Exact structure verification (`outputs/01_prep.json`, `04_exact.json`)

- `|D21|=7721` (3860 pairs + zero), `|Xp|=7517`, `D24=22755`; `Z21=7.8321922181610704917...`, `Z24=10.5094734419566001830...`, `Mc=Z21`, `Z24=Z21(1+2u^3)`, both identities to 118+ digits.
- `C0` has rank 13; `Cp` differences `x-x0` all lie in W21 and span it with C0; `p_+=(A0+2u^3 Ac)/(1+2u^3)`, `β=1/(1+2u^3)=0.7452506789629332`, `α=0.2547493210370668`.
- Exact 120-digit constants in `04_exact.json`: `p*=0.5260475418008435153238273859896598040768669968576175172599...`, `theta_b=0.508285632081790533486...`.

## 3. Reduced branch-and-bound status (honest)

BnB over reduced `(t,b)` with `dfs(0)` (fixed) was launched for `b=0,1,2,3` in parallel; at this member finalize the branches had not completed (`outputs/05_bnb_b*.json` empty). No leaf/counterexample was found during any partial run; hill search finds no `p_+>p*`. Thus global P1≤p* for n24new remains **OPEN/search-only** in this member; we do NOT claim completion. (The earlier Phase101 n24 partial BnB was also affected by the `dfs(1)` bug and is not used.)

## 4. Full-gain closure (Phase102 team result) and exact candidate

PodV Phase102 `PHASE102_VERIFICATION.md` + w4 `bnb_badsymbol.cpp` (fixed `dfs(0)`) proves full-gain no-improvement for B=n24new for both outer A=n21,n12: complete BnB (1226 nodes, 21 leaves, all leaves bad=0, min full-cost margins above `δ_A p*`), independently rerun by lead and by lead's raw-D/RREF certificate. This member's exact Decimal recomputation confirms all constants and candidate gains:
`u=0.5549581320873711914...`, `p*=2u/(1+2u)`.
Best n24new candidate `a=e0+e13` (restriction `m=x10,b=0`): `p±1=0.498456634824082790495...`, `p±2=0.063286545200954406919...`, `p±3=0`, `G21=-0.004699871858088284...`, `G12=-0.004275135361906951...`.
Even under the (unproved here) global bound P1≤p*, `G21≤δ21 p*=0.000313175176...`, `G12≤δ12 p*=0.001868465767...`; actual PodV gain BnB strictly beats these thresholds for both outer A. Recurrence-only; no record/rate/Theta change.

## 5. Caveats

- w1 did not complete global P1≤p* for n24new; only exact reduction + heuristic search + corrected-BnB setup + exact gain/candidate verification. Team progress on full gain is via PodV/w4 fixed-dfs0 BnB.
- Phase101 n21 P1 BnB overclaim retracted; do not cite it.
- No New rate/counterexample; recurrence-only, not -ln α/capacity/Θ; corridor unchanged.
