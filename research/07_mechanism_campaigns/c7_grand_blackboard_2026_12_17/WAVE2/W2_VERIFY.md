# WAVE 2 INDEPENDENT VERIFICATION — C7 GRAND BLACKBOARD v2

**Seat:** W2-VERIFY (`w2-verify`) · **shared task:** task-28 · **tree:** tree-bba8c42c2ad1a828 · **wave:** 2 · **date:** 2026-12-17.
**Inputs read:** `WAVE1_REDTEAM.md` (full), `WAVE1_INTEGRATION.md` (§§1–10 and Appendix A), and the source card sections for every re-run: `WAVE1/W1_TCS.md` §2/§5/§7, `WAVE1/W1_IT.md` §5 (plus §3 W1-IT-02), `WAVE1/W1_WILD.md` §6.1, `WAVE1/W1_GEOM.md` §4/§5, `WAVE1/W1_REP.md` §5, `WAVE1/W1_CONIC.md` §2; archived inputs `research/07_mechanism_campaigns/c7_discovery_lab/checks/c1_exact_attempt_status.json`, `research/07_mechanism_campaigns/c7_discovery_lab/checks/rt2_code33_0.600.npy`; `research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md` §1 (K2 gap row).
**Write scope:** this file only (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE2/W2_VERIFY.md`); no other file written, no commit.
**Naming note:** the shared-task description says `W2-VERIFY.md`; the assignment prompt says `W2_VERIFY.md`. This file is `W2_VERIFY.md` per the prompt.
**Environment:** local macOS Python 3.15.0 + numpy 2.5.4; independent cross-check on `ssh wick` CPU host (Python 3.14.4, numpy 2.3.5; scipy 1.16.3 present but unused). No CUDA, no solver, no temporary files: scripts were piped through stdin (`python3 -B -W error - <<'PY' ... PY`).

## 0. Bottom line

1. **6/6 requested target groups PASS** on every quoted number. No numerical or sign discrepancy was found in the G2 candidate `m`, the W1-TCS exact rational constants / Pólya coefficient, the F3 parity-sector orbit counts, the W1-IT n=2/n=3 audit rows (and their entropy-slope numbers), the W1-WILD 28-code MMI witness, or the W1-GEOM Burnside/Z7 count rows. Local and `wick` CPU replays agree.
2. **F3 dispute: W1-REP-01's “not reproduced” flag is wrong; the red-team resolution stands independently.** The six F3 numbers are exact `D7 wr S2` orbit / ordered-pair-orbit counts on the degree-5 monomial parity sectors `|O|=1,3,5`. They sum to the full degree-5 orbit count 7,639, and the within-sector ordered-pair counts sum to 11,364,809,654 (not 21,008,955,902, which is the all-monomial ordered-pair count including cross-parity pairs). The attribution of these counts to `three_point_block_sdp.py` is also false (none of the six numbers occurs there).
3. **W1-TCS exact arithmetic PASS**, including the degree-8 coefficient `-445050014976/1534511 < 0`. Scope caveat (red-team R6 confirmed): the proof and this check cover the **Pólya cone** `(sum x)^r f(x)`, not a general Handelman cone. The all-r rounding argument itself is sound.
4. **Two minor wording ambiguities, neither a numeric failure.** (i) W1-IT-01's n=3 `c_j^2` component counts “>1e-4: 58, >1e-3: 48” reproduce exactly only if the thresholds apply to the **share** `c_j^2/V_h`; absolute thresholds give 51 and 32. (ii) W1-TCS-02's “min tangent LDL pivot” value is basis/ordering-specific (the recorded basis reproduces it exactly and all 19 pivots are positive, so positive definiteness is basis-independent).
5. **Not re-run here / remains as red-team stated:** W1-GEOM-03's LP-unboundedness and 33-code design-defect numbers (no inline script; R7), the W1-REP-01 20-block Wedderburn table (only its totals checked indirectly: 7,639 and 21,008,955,902), and the other red-team corrections R2–R5. No admission decision is made; nothing here moves the corridor.

## 1. Summary table

| # | target | source claim | check performed | verdict |
|---|---|---|---|---|
| 1 | G2 candidate `m` | W1-TCS §7, W1-CONIC-01, W1-GAME-01 | exact rational support solve, KKT, `C_ii`, `p^T C p`, K2 gap | **PASS** |
| 2 | W1-TCS exact rationals and Pólya coefficient | W1-TCS-01/02/03 §7 | exact Fraction replay: slack, pivots, rounding, `q`, coefficient, triangle counts | **PASS** (scope wording caveat) |
| 3 | F3 orbit counts | W1-REP-01 vs AMENDMENT_1 / W1-REDTEAM §2 | independent Burnside DP over all 392 `D7 wr S2` elements, three parity sectors | **PASS — red-team resolution confirmed** |
| 4 | W1-IT n=2 and n=3 audit rows | W1-IT §5, W1-IT-02 | independent numpy replay at S20 branch and 66-support 33-code vector; all `C_0..C_5`; entropy slopes | **PASS** (one wording ambiguity) |
| 5 | WILD MMI witness | W1-WILD §6.1 | direct independence check of 28 listed points, entropies, exact integer `N<D` | **PASS** |
| 6 | GEOM count rows | W1-GEOM §5 | independent Burnside over `B_n` on `I_n`, n=2,3,4; exhaustive Z7 scan | **PASS** |

## 2. G2 candidate `m` and W1-TCS exact rational constants — PASS

Command: Appendix A.1 (exact `Fraction` arithmetic throughout; read-only JSON for the S20 support). Recomputed from scratch: `W = I_7 + (3/5)A(C_7)`, `W_2 = W ⊗ W` (49×49), solve `W_{2,S20,S20} u = 1` exactly, `m=1/sum(u)`, `p^*_{S20}=u/sum(u)`.

| quantity | source value | recomputed value | verdict |
|---|---|---|---|
| candidate `m` | `143104/1534511` | `143104/1534511` = 0.09325707016762994856… (float 0.09325707016762995) | **PASS** |
| support / positivity | S20, 20 states | 20 indices; all `p_i>0`; min `p_i=0.002276783939639403`; sum = 1 | **PASS** |
| max on-support residual | 0 | exactly 0 | **PASS** |
| min off-support slack | `51358/7672555` | `51358/7672555` = 0.006693728490704856… | **PASS** |
| `C_{ii}` | `1391407/1534511` | `1391407/1534511` for all i; `p^T C p=0` exactly | **PASS** |
| min tangent LDL pivot | `1651237276/5361238125` | `1651237276/5361238125` = 0.30799551101826875…; all 19 pivots > 0 | **PASS** |
| rounding `alpha` | [(0,1),(5,1),(9,1),(18,1),(20,1),(22,1),(27,1),(31,1),(35,1),(40,1)] | identical, `sum alpha=10` | **PASS** |
| `q(alpha)=alpha^T C alpha - sum_i C_{ii}alpha_i` | `-55189734/7672555` | `-55189734/7672555` = -7.193136315086695… | **PASS** |
| `[x^alpha](sum x)^8 f` | `-445050014976/1534511` | identical; equals `8! q` since all `alpha_i in {0,1}` | **PASS** |
| `C_5^2` odd-cycle count | 100 triangles, value 25/3 | 100 triangles, all 25 vertex degrees 12, 100/12 = 25/3 | **PASS** |
| `C_7^2` odd-cycle count | 196 triangles, value 49/3 | 196 triangles, all 49 vertex degrees 12, 196/12 = 49/3 | **PASS** |
| K2 gap at s=.60 | 1.35e-4 | 0.09325707016762995 − 0.093122280 = 1.3479016763e-4 | **PASS** |

Notes.
- `p^*` is feasible, so `p^{*T} W_2 p^* = m` is an upper bound on `m_2(.60)`; the exact KKT leaf, tangent Hessian and slack are verified. This does **not** prove G2 (global optimality), which remains open.
- **Pólya scope (R6 confirmed).** The degree-8 witness and the all-r proof concern the Pólya cone `(sum_i x_i)^r f(x)` with nonnegative coefficients. The all-r step is sound: for any integer k making `alpha=kp^*` integral (k a multiple of the common denominator), `alpha^T C alpha - sum_i C_{ii}alpha_i = -k sum_i C_{ii}p_i^* < 0` at `r=k-2`; if one r were all-nonnegative, multiplying by `(sum x)^s` would make all R≥r all-nonnegative, contradicting these arbitrarily large R. This does not by itself exclude a general Handelman certificate. Recommend restricting the headline to “Pólya cone”.
- The printed min-pivot rational is for the stated ordered tangent basis `e_{S_i}-e_{S_{19}}`; the value is not basis-independent, but positivity of all 19 pivots (hence `H≻0`) is. This is a convention note, not an arithmetic error.
- The exact candidate is from the archived S20 vector in `c1_exact_attempt_status.json`; no other G2/LP claim was re-run.

## 3. F3 orbit counts — PASS; red-team resolution confirmed

Command: Appendix A.2. Independent Burnside over all 392 elements of `D7 wr S2` acting on the 49 degree-1 monomial variables `x_v`: for each group element I computed its cycle lengths on the 49 variables, then a DP over cycles counting fixed degree-5 monomials by the number of odd-exponent variables, and averaged fix and fix² over the group.

| parity sector |O| | sector size | `sum_g fix` | G-orbits | `sum_g fix^2 / |G|` (ordered pair orbits) | verdict |
|---|---:|---:|---:|---:|---:|---|
| 1 | 60,025 | 70,952 | **181** | **9,199,810** | PASS |
| 3 | 902,776 | 939,624 | **2,397** | **2,079,209,134** | PASS |
| 5 | 1,906,884 | 1,983,912 | **5,061** | **9,276,400,710** | PASS |

- Sector sizes recomputed from `C(49,k) C((5-k)/2+48,48)` (= 60,025 / 902,776 / 1,906,884); sum = `C(53,5)=2,869,685`. All `sum_g fix` are divisible by 392 (remainder 0).
- Total orbit count 70,952+939,624+1,983,912 = 2,994,488 = 392×**7,639**; so 181+2,397+5,061 = 7,639 = W1-REP-01's all-monomial `m_trivial`.
- Total ordered-pair orbit count from all degree-5 monomials = `21,008,955,902 = sum_lambda m_lambda^2`, reproducing W1-REP-01's total. The sum of the three **within-sector** ordered-pair counts is 11,364,809,654; the difference 9,644,146,248 is the cross-parity pair contribution (not a discrepancy; F3's three pair counts are block-internal).
- Therefore all six F3 numbers (`181/2397/5061` and `9,199,810/2,079,209,134/9,276,400,710`) are confirmed. W1-REP-01's “not reproduced” comparison (comparing whole-module/squarefree totals with parity-block counts) is an error; the W1-REDTEAM §2 correction stands. The claim that `three_point_block_sdp.py` contains these numbers is also false (grep found none of the six).
- Not re-run: the 20-integer Wedderburn multiplicity vectors (W1-REP-01 §5). Their totals are consistent with the above (7,639; 21,008,955,902; parity-5 squarefree 9,276,400,710 and 5,061).

## 4. W1-IT n=2 / n=3 audit rows — PASS (one wording ambiguity)

Command: Appendix A.3. I reconstructed the n=2 S20 candidate vector `p` from `W_2[S20,S20] x=1`, `p_{S20}=m x`, and loaded the archived 343-vector `rt2_code33_0.600.npy` for n=3 (66 nonzero entries, sum 1.0000000000000004). I recomputed `Q=q_{ij}=p_i p_j W_{ij}/m`, `a_{ij}` (number of adjacent coordinates), `E, Var, V_h, r, Var_q(r), Theta, C1, Phi, K_uu` and `C_m` from the definitions in W1-IT §5, independently of the author script's code layout.

| quantity | n=2 printed | n=2 recomputed | n=3 printed | n=3 recomputed |
|---|---:|---:|---:|---:|
| `m` | 0.0932570701676299 | 0.093257070167629935 | 0.0286046394945827 | 0.028604639494582744 |
| KKT residual | 1.39e-17 | 1.38778e-17 | 4.05e-11 | 4.05305e-11 |
| `E` | 0.299808754171 | 0.29980875417102604 | 0.433376297681 | 0.43337629768094693 |
| `V_h` | 0.0936715719975 | 0.093671571997475972 | 0.149796580816 | 0.14979658081557407 |
| `Var_q(r)` | 0.2265247568 | 0.22652475679969766 | 0.502283848477 | 0.5022838484765505 |
| `Theta` | 0.171004665314 | 0.17100466531444691 | 0.0971976202279 | 0.097197620227910397 |
| `C1` | 0.260627141366 | 0.26062714136628029 | 0.230685610836 | 0.23068561083554451 |
| `Phi` | 1.31266454128 | 1.3126645412814615 | 3.17979965307 | 3.1797996530724348 |
| `K_{uu}` | 0.0488603339716 | 0.048860333971559207 | 0.0830525854798 | 0.083052585479813729 |
| `1-K_{uu}/V_h` | 0.478387 | 0.47838674071920373 | 0.445564 | 0.44556421096108956 |

`C_0..C_5` at n=3 (printed → recomputed):
`C_0` 0.0971976202279 → 0.0971976202279104;
`C_1` 0.230685610899 → 0.230685610899431;
`C_2` 0.342119450941 → 0.342119450940589;
`C_3` 0.437745456688 → 0.437745456688021;
`C_4` 0.520652834696 → 0.520652834696035;
`C_5` 0.593075974019 → 0.593075974018636. All six positive. (For completeness, n=2 `C_0..C_5` = 0.171004665314447, 0.26062714136628, 0.33803376114901, 0.406847507413312, 0.468463698505121, 0.523852552394101 — also positive.)

Entropy-slope numbers of W1-IT-02 (recomputed from the same two minimisers, natural logs):

| quantity | n=2 printed | n=2 recomputed | n=3 printed | n=3 recomputed |
|---|---:|---:|---:|---:|
| `Lambda=E/n` | .149904377 | 0.14990437708551302 | .144458766 | 0.14445876589364898 |
| `Delta` | .181535178 | 0.18153517811535447 | .132092123 | 0.13209212295173009 |
| `F_s(Lambda)` | .449873984 | 0.4498739837339733 | .439313547 | 0.43931354650154941 |
| `D` | .268338806 | 0.26833880561861884 | .307221424 | 0.30722142354981929 |
| `Delta/F_s(Lambda)` | .403525 | 0.40352450837144377 | .300678 | 0.30067846530943299 |

Secondary checks: `C1/Theta=1.524094` (printed 1.524); CS margin `2V_h^2/((Var-E)K_{uu})=21.9825` at n=2 and 2.6698 at n=3 (printed 21.98, 2.670); effective rank `(sum w)^2/sum w^2=6.360` (n=2), 18.102 (n=3), top share .2216 (n=2), .1593 (n=3) — all match printed 6.36, 18.10, .222, .159. The n=3 `c` vector has 66 entries, one ~1e-15 and 65 nonzero.

**Minor wording discrepancy (not a numeric failure).** W1-IT line 58 reports n=3 `c_j^2` counts “(>1e-4: 58, >1e-3: 48)”. With absolute thresholds on `c_j^2` I get 51 and 32 (absolute `|c_j|` thresholds >1e-4 and >1e-3 give 65 and 65). Applying the thresholds to the **share** `w_j/V_h = c_j^2/V_h` gives exactly 58 and 48 (and the same convention accounts for “8” at n=2). So the quoted counts are share-normalized; the memo should say “share of total spectral weight”. This does not affect any audit-row number.

Wick cross-check: same script on `ssh wick` gave identical values (largest visible difference 4.3e-13 in n=3 `Phi` from BLAS ordering; all quoted digits match).

## 5. WILD 28-code MMI witness — PASS

Command: Appendix A.4. I used the 28 listed points from W1-WILD §6.1 (not the RNG path), verified them directly, and evaluated all entropies in nats under the uniform law.

- 28 distinct points; for every pair the maximum coordinate cyclic distance is ≥2 (minimum 2), so the set is independent in `C_7^{\boxtimes 3}`. (Minimum Hamming distance is 1; that is allowed in a strong product.)
- Entropies: H1=1.927862181968477, H2=1.7747867310443384, H3=1.3449037417325984; H12=3.0659645119836325, H13=2.7997245137920608, H23=2.6633286205860296; H123=3.332204510175204.
- **MMI = H1+H2+H3−H12−H13−H23+H123 = −0.14926048144110515** (exact match).
- Exact integer certificate: pair multiplicities 37×1, 13×2, 7×3; `N=prod pair count^{count}` has 60 bits, `D=prod single count^{count}` has 200 bits, **N<D is true**; `log(N/D)/28 = -3.481464991616309`. Identity `MMI = log 28 + log(N/D)/28` holds to 1.4e-14 (floating only). PASS.

## 6. W1-GEOM count rows — PASS

Command: Appendix A.2 (same script also runs the Z7 scan). Independent Burnside over `B_n` (signed coordinate permutations; order 8, 48, 384) on `I_n={0} ∪ {x: some coordinate cyclic distance from 0 is ≥2}`: averaged `fix(g)` for vertex orbits and `C(fix(g),2)+(fix(g^2)-fix(g))/2` for pair orbits.

| n | `|I_n|` | vertex orbits | pair orbits | verdict |
|---|---:|---:|---:|---|
| 2 | 41 | **8** | **119** | PASS |
| 3 | 317 | **17** | **1,261** | PASS |
| 4 | 2,321 | **31** | **9,514** | PASS |

Z7 small-doubling scan: all 127 nonempty subsets; 28 violate `|W−W|≥2|W|−1` (21 of size 5, 7 of size 6); the non-coset minimum `|W−W|/|W|=7/6` is attained by `W=(0,1,2,3,4,5)` with `|W−W|=7`. Exact match to all printed rows (41/8/119, 317/17/1261, 2321/31/9514; 28; 7/6). Not re-run: W1-GEOM-03's scipy LP and 33-code design defect (no inline script; red-team R7 stands).

## 7. Discrepancy / action list (bookkeeping only)

| id | status | description | source | suggested action |
|---|---|---|---|---|
| V1 | confirmation | F3 six counts reproduced on the three parity sectors; 181+2397+5061=7,639; total ordered pairs 21,008,955,902. W1-REP-01's “not reproduced” flag is wrong. | W1-REP-01, W1-REDTEAM §2 | apply red-team correction; drop provenance warning |
| V2 | scope wording | TCS-01 exact arithmetic is verified, but the theorem excludes the Pólya cone only, not general Handelman (R6). | W1-TCS §5 | headline “Pólya cone” |
| V3 | minor wording | W1-IT-01 n=3 `c_j^2` threshold counts (58,48) are share-normalized; absolute counts are (51,32). | W1-IT line 58 | say “share `c_j^2/V_h`” |
| V4 | convention note | “min tangent LDL pivot” is for the recorded ordered basis; value reproduced, all 19 pivots positive (PD basis-invariant). | W1-TCS §7 | optional basis note |
| V5 | unreproduced from memo | W1-GEOM-03 LP status-3 and 33-code defect 0.23447 have no inline code (R7). | W1-GEOM §4/§5 | keep as unreproduced until script supplied |

No other numeric discrepancy was found in the six requested target groups. The W1-REDTEAM corrections R2–R5 were read but not independently re-derived in this pass; no admission, no commit, no corridor change.

---

## Appendix A — exact commands / scripts

All commands were run from the repository root with:

    python3 -B -W error - <<'PY'
    ... script ...
    PY

The scripts below are complete standalone replays (read-only). The remote cross-check ran the same bodies on `ssh wick` via `ssh wick 'python3 -B -W error -' <<'PY' ... PY`; the IT script on wick embedded the 343-vector bytes as base64 (same `rt2_code33_0.600.npy`).

### A.1 G2 candidate m + W1-TCS exact rational replay

~~~python
import json, math, itertools
from fractions import Fraction as F
with open('research/07_mechanism_campaigns/c7_discovery_lab/checks/c1_exact_attempt_status.json') as fh:
    S20 = json.load(fh)['phase_structure_from_phase2_entropy_mechanism']['S20']
def wval(i,j,s):
    a1 = 1 if (i//7-j//7)%7 in (1,6) else 0
    a2 = 1 if (i%7-j%7)%7 in (1,6) else 0
    e1 = 1 if i//7==j//7 else 0; e2 = 1 if i%7==j%7 else 0
    return F(e1*e2) + s*F(e1*a2+a1*e2) + s*s*F(a1*a2)
def solve(A,b):
    n=len(A); M=[[A[i][j] for j in range(n)]+[b[i]] for i in range(n)]
    for c in range(n):
        p=next(r for r in range(c,n) if M[r][c]!=0)
        M[c],M[p]=M[p],M[c]
        q=M[c][c]; M[c]=[x/q for x in M[c]]
        for r in range(n):
            if r!=c and M[r][c]!=0:
                f=M[r][c]; M[r]=[x-f*y for x,y in zip(M[r],M[c])]
    return [M[i][n] for i in range(n)]
s=F(3,5); W=[[wval(i,j,s) for j in range(49)] for i in range(49)]
u=solve([[W[S20[i]][S20[j]] for j in range(20)] for i in range(20)],[F(1)]*20)
D=sum(u); m=1/D; p=[F(0)]*49
for idx,val in zip(S20,u): p[idx]=val/D
print('m =',m,'float',float(m),'expected?',m==F(143104,1534511))
gp=[sum(W[i][j]*p[j] for j in range(49)) for i in range(49)]
print('max on-support residual =',max(abs(gp[i]-m) for i in S20))
print('min off-support slack =',min(gp[i]-m for i in range(49) if i not in set(S20)))
H=[[W[S20[i]][S20[j]]-W[S20[i]][S20[19]]-W[S20[19]][S20[j]]+W[S20[19]][S20[19]] for j in range(19)] for i in range(19)]
piv=[]; A=[row[:] for row in H]
for k in range(19):
    d=A[k][k]; piv.append(d)
    for i in range(k+1,19):
        f=A[i][k]/d
        for j in range(k+1,19): A[i][j]-=f*A[k][j]
print('min LDL pivot =',min(piv),'all positive?',all(x>0 for x in piv))
vals=[10*x for x in p]; fl=[int(math.floor(v)) for v in vals]; rem=10-sum(fl)
order=sorted(range(49),key=lambda i: vals[i]-fl[i],reverse=True); alpha=fl[:]
for i in order[:rem]: alpha[i]+=1
print('alpha =',[(i,alpha[i]) for i in range(49) if alpha[i]])
C=[[W[i][j]-m for j in range(49)] for i in range(49)]
q=sum(F(alpha[i])*C[i][j]*F(alpha[j]) for i in range(49) for j in range(49))-sum(C[i][i]*F(alpha[i]) for i in range(49))
print('q alpha =',q,'coefficient =',F(math.factorial(8))*q)
import itertools
for k in [5,7]:
    V=list(itertools.product(range(k),repeat=2))
    def edge(i,j):
        u,v=V[i],V[j]
        return u!=v and all(((u[t]-v[t])%k in (0,1,k-1)) for t in range(2))
    tris=[(a,b,c) for a,b,c in itertools.combinations(range(k*k),3) if edge(a,b) and edge(a,c) and edge(b,c)]
    deg=[0]*(k*k)
    for t in tris:
        for v in t: deg[v]+=1
    print('k',k,'triangles',len(tris),'value',F(len(tris),12),'degrees',sorted(set(deg)))
~~~

### A.2 F3 parity Burnside + GEOM count rows

~~~python
import itertools, math
pts=[(x,y) for x in range(7) for y in range(7)]; idx={p:i for i,p in enumerate(pts)}
def perm_of(perm,si,b):
    arr=[0]*49
    for i,(x,y) in enumerate(pts):
        c=[x,y]; nx=(si[0]*c[perm[0]]+b[0])%7; ny=(si[1]*c[perm[1]]+b[1])%7
        arr[i]=idx[(nx,ny)]
    return arr
def cyc(arr):
    seen=[False]*49; L=[]
    for i in range(49):
        if not seen[i]:
            j=i; l=0
            while not seen[j]: seen[j]=True; j=arr[j]; l+=1
            L.append(l)
    return L
def fcalc(L):
    dp=[[0]*6 for _ in range(6)]; dp[0][0]=1
    for c in L:
        nd=[[0]*6 for _ in range(6)]
        for d in range(6):
            for k in range(6):
                v=dp[d][k]
                if not v: continue
                e=0
                while d+e*c<=5:
                    nk=k+(c if e%2 else 0)
                    if nk<=5: nd[d+e*c][nk]+=v
                    e+=1
        dp=nd
    return [dp[5][r] for r in (1,3,5)],sum(dp[5])
ss=[0,0,0]; sq=[0,0,0]; st=0; cnt=0
for pe in itertools.permutations(range(2)):
    for si in itertools.product((1,-1),repeat=2):
        for b in itertools.product(range(7),repeat=2):
            f,t=fcalc(cyc(perm_of(pe,si,b)))
            for r in range(3): ss[r]+=f[r]; sq[r]+=f[r]*f[r]
            st+=t; cnt+=1
print('F3 group order',cnt,'orbits',[x//392 for x in ss],'ordered pairs',[x//392 for x in sq],'total',st//392)
print('sectors',[math.comb(49,k)*math.comb((5-k)//2+48,48) for k in (1,3,5)])

def dist(a,b):
    d=abs(a-b)%7; return min(d,7-d)
def row(n):
    P=list(itertools.product(range(7),repeat=n)); I=[x for x in P if x==(0,)*n or any(dist(v,0)>=2 for v in x)]
    pos={v:i for i,v in enumerate(I)}; M=len(I); f=[]; f2=[]
    for pe in itertools.permutations(range(n)):
        for si in itertools.product((1,-1),repeat=n):
            g=[pos[tuple((si[i]*v[pe[i]])%7 for i in range(n))] for v in I]
            f.append(sum(g[i]==i for i in range(M))); f2.append(sum(g[g[i]]==i for i in range(M)))
    return M,sum(f)/len(f),sum(a*(a-1)//2+(b-a)//2 for a,b in zip(f,f2))/len(f)
print('GEOM rows',[(n,row(n)) for n in (2,3,4)])
v=0; best=(9,None)
for mask in range(1,128):
    Ws=[i for i in range(7) if mask>>i&1]; dd={(a-b)%7 for a in Ws for b in Ws}
    if len(Ws)!=7 and len(dd)<2*len(Ws)-1: v+=1
    if len(Ws) not in (1,7) and len(dd)/len(Ws)<best[0]: best=(len(dd)/len(Ws),tuple(Ws),len(dd),len(Ws))
print('Z7 violations',v,'best',best)
~~~

### A.3 W1-IT n=2 / n=3 audit rows

~~~python
import numpy as np, math
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=A[i,(i-1)%7]=1.0
def stats(p,s=0.60):
    N=len(p); n=int(round(np.log(N)/np.log(7)))
    W=np.array([[1.0]])
    for _ in range(n): W=np.kron(W,np.eye(7)+s*A)
    m=float(p@(W@p)); supp=p>1e-14; wp=W@p
    kkt=max(float(np.abs(wp[supp]-m).max()),float((m-wp[~supp]).max()) if (~supp).any() else 0.0)
    co=np.array([[(i//(7**(n-1-j)))%7 for j in range(n)] for i in range(N)])
    a=np.zeros((N,N))
    for i in range(N):
        for j in range(N): a[i,j]=sum(A[co[i,k],co[j,k]] for k in range(n))
    Q=np.outer(p,p)*W/m; E=float((Q*a).sum()); Var=float((Q*(a-E)**2).sum())
    h=np.zeros(N); h[supp]=(Q[supp,:]*a[supp,:]).sum(axis=1)/p[supp]
    Vh=float((p*(h-E)**2).sum()); r=a-np.add.outer(h,h)+E; Var_r=float((Q*r*r).sum())
    idx=np.where(supp)[0]
    Ks=np.sqrt(p[idx])[:,None]*W[np.ix_(idx,idx)]*np.sqrt(p[idx])[None,:]/m
    lam,V=np.linalg.eigh(Ks); c=V.T@((h[idx]-E)*np.sqrt(p[idx]))
    Kuu=float(np.sum(c*c*lam)); Theta=2*Vh-(Var-E); C1=2*Vh+E-Var_r
    Phi=2*float(np.sum(c*c/lam))-(Var-E)
    Cm=[Theta+2*sum(c[j]**2*sum((1-lam[j])**k for k in range(1,mm+1)) for j in range(len(lam))) for mm in range(6)]
    H=float(-np.sum(p[p>0]*np.log(p[p>0]))); Lam=E/n; Delta=(H+math.log(m))/n
    Fs=-Lam*math.log(Lam)-(1-Lam)*math.log(1-Lam)+Lam*math.log(2*s)
    return m,kkt,E,Vh,Var_r,Theta,C1,Phi,Kuu,1-Kuu/Vh,Cm,Lam,Delta,Fs,Fs-Delta,Delta/Fs
S20=[0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45]
W2=np.kron(np.eye(7)+0.6*A,np.eye(7)+0.6*A)
x=np.linalg.solve(W2[np.ix_(S20,S20)],np.ones(len(S20))); m2=1.0/x.sum()
p2=np.zeros(49); p2[S20]=m2*x
p3=np.load('research/07_mechanism_campaigns/c7_discovery_lab/checks/rt2_code33_0.600.npy')
for name,p in [('n=2',p2),('n=3',p3)]:
    d=stats(p)
    print(name, 'm,kkt,E,Vh,Var_r,Theta,C1,Phi,Kuu,1-Kuu/Vh =', ['%.15g'%v for v in d[:10]])
    print('  C_m', ['%.15g'%v for v in d[10]])
    print('  Lam Delta Fs D ratio', ['%.15g'%v for v in d[11:]])
~~~

### A.4 W1-WILD 28-code MMI witness

~~~python
import math
from collections import Counter
pts=[(0,2,5),(0,4,5),(0,5,2),(0,6,0),(0,6,5),(1,1,3),(1,2,0),(1,3,3),(1,4,0),
     (2,2,5),(2,4,5),(2,6,0),(2,6,3),(2,6,5),(3,1,0),(3,4,0),(3,4,3),(4,0,2),
     (4,2,2),(4,4,5),(4,6,5),(5,1,0),(5,1,5),(5,5,2),(5,6,0),(6,1,2),(6,3,3),(6,4,0)]
def d7(a,b):
    d=abs(a-b)%7; return min(d,7-d)
assert len(pts)==28==len(set(pts))
assert all(max(d7(x,y) for x,y in zip(a,b))>=2 for i,a in enumerate(pts) for b in pts[i+1:])
def H(js):
    c=Counter(tuple(pt[j] for j in js) for pt in pts)
    return math.log(28)-sum(v*math.log(v) for v in c.values())/28
H1,H2,H3=H([0]),H([1]),H([2]); H12,H13,H23=H([0,1]),H([0,2]),H([1,2]); H123=H([0,1,2])
MMI=H1+H2+H3-H12-H13-H23+H123
print('MMI %.17g'%MMI)
sing=Counter(); pairs=Counter()
for pt in pts:
    for j in range(3): sing[(j,pt[j])]+=1
    for a in range(3):
        for b in range(a+1,3): pairs[(a,b,pt[a],pt[b])]+=1
N=1
for v in pairs.values(): N*=v**v
D=1
for v in sing.values(): D*=v**v
print('N<D',N<D,'Nbits',N.bit_length(),'Dbits',D.bit_length())
print('log(N/D)/28 %.17g'%(math.log(N/D)/28))
~~~

*End of W2_VERIFY.md — w2-verify, task-28, tree tree-bba8c42c2ad1a828. No commit.*
