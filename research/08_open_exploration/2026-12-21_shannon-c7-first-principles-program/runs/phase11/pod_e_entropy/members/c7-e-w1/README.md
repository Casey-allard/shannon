# c7-e-w1 — Phase 11: Gibbs-coupling binary entropy bound

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 11 (`task-100`) |
| Target | Prove `M(p)=Σ_x p_x h_bin(p_x/m_n) ≥ n Lambda_n ln(1/s)+c n` (`c>0`) for all window global minimizers, or any weak gap |
| Status | **BINARY GIBBS TARGET REFUTED for every c>0** by exact uniform global minimizers at `s=u1` for all `n>=2` (n2 `M=-.086832`, n3 `M=-.590250`, n4 `M=-1.039214`, limit `c=-.309770`) and by product minimizers `H×H` `M=-.213078`, `H³` `M=-.671861`, `p1^4` `M=-.022907`. A cap-aware row bound `φ_s(r)` is proved but also fails for uniform `u1` at `n>=4` and at `H×H`. Original full `H(Y|X)` / `H-L` entropy gap is **not** refuted; remains unproved |
| Corridor | unchanged unconditional `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954`; **no unconditional finite-only Theta claim** |

Prior reports: [README_phase10.md](README_phase10.md),
[README_phase9.md](README_phase9.md), [README_phase8.md](README_phase8.md),
[README_phase7.md](README_phase7.md), [README_phase6.md](README_phase6.md),
[README_phase5.md](README_phase5.md), [README_phase4.md](README_phase4.md),
[README_phase2.md](README_phase2.md), [README_phase1.md](README_phase1.md),
[README_phase0.md](README_phase0.md). Natural logs. `W_s=I+sA(C7)`,
`m_n=min_p p^T W_s^{tensor n}p`, `q=p_xp_yW_{xy}/m`,
`K_xy=p_yW_xy/m`, `r_x=K_xx=p_x/m_n`, `a=#{adjacent coords}`,
`H=H(p)`, `L_n=-ln m_n`, `n Delta=H-L_n`, `Lambda=E_q[a]/n`,
`I_q=L_n-n Lambda ln(1/s)`, `h_bin(t)=-t ln t-(1-t)ln(1-t)`.
`u1=1/(2cos(pi/7))=.5549581320873712`, `vartheta=7/(1+2u1)=3.3176672073940954`.

---

## 0. Outcome in one screen

1. **Definition/motivation verified.** At a global minimizer, `K_xy=p_yW_xy/m`
   has row sums 1 on support and diagonal `r_x=p_x/m`. Merging all off-diagonal
   states in row `x` into one atom gives the binary law `(r_x,1-r_x)`; entropy
   increases under refinement:
   ```
   H(Y|X) = Σ_x p_x H(K_x,) >= Σ_x p_x h_bin(r_x).
   ```
   Also `H(Y|X)=H-I_q=H-L_n+n Lambda ln(1/s)`, so
   `H-L_n = H(Y|X)-n Lambda ln(1/s) = M(p) + Δ(p)`, where
   ```
   M(p)=Σ_x p_x h_bin(r_x)-n Lambda ln(1/s),
   Δ(p)=Σ_x p_x (1-r_x) H(w_x)>=0,
   ```
   and `w_x` is the conditional distribution on `y!=x` given `X=x`.
   Therefore `M(p)>=c n` would imply `H-L_n>=c n` and TRMI(`c/ln theta`), but
   `M` is only a lower bound; `Δ` can be large.
2. **TARGET REFUTED for every c>0 by known exact global minimizers.**
   - **Uniform global minimizers at `s=u1`, all n:** `p=1/7^n` is stationary
     and global at u1 (`m=theta^-n`), non-vertex for `n>=2`. Exact margins:
     `n=1 M=+.382019891`; `n=2 -.086832451` (`c=-.043416226`);
     `n=3 -.590250355` (`c=-.196750118`); `n=4 -1.039214211`
     (`c=-.259803553`); `n=5 -1.435940525`; `n=6 -1.796570127`;
     `n=7 -2.134953004`; `n=8 -2.460406511`. Here
     `r_x=(theta/7)^n ->0`, `h_bin(r_x)->0`, while
     `n Lambda ln(1/s)=n*.3097697262` grows linearly; hence
     `M_bin=h_bin((theta/7)^n)-n*.3097697262 -> -infinity`,
     `c=M/n -> -.3097697262`. So **every c>0 (and even c=0) fails for all n
     already at uniform global minimizers**.
   - **`H×H` (n=6, s=u1):** `p=uniform on H×H`, global at u1
     (`m=theta^-6`), `r_x=(theta³/49)^2=.5554` constant, `M_bin=-.21307754`,
     `c=M/n=-.03551292`.
   - **`H³` (n=9, u1):** `r=(theta³/49)^3=.4139`, `M_bin=-.67186065`,
     `c=-.07465118`.
   - **`p1^4` (n=4, u1):** product of four n=1 global minimizers, `M_bin=-.0229066`,
     `c=-.00572665`.
   - **`H⊗p1⊗p1` (n=5, u1):** `M_bin=-.118531`, `c=-.023706`.
   - **`H⊗p2` (n=5, u1):** `M_bin=-.044105`, `c=-.008821`.
   In fact for `H^m`, `r_x=(theta³/49)^m ->0`, `Σp h_bin(r_x)=h_bin(r_x)->0`,
   while `n Lambda ln(1/s)=m*3 Lambda_H ln(1/u1)=m*.45003705 ->∞`; thus
   `M(H^m)=h_bin(r1^m)-m*.45003705 -> -∞` and
   `c=M/(3m)->-Lambda_H ln(1/u1)=-.15001235`. **No uniform `c>0` can hold.**
   (All these products are exact global minimizers at `s=u1` because
   `m_n(u1)=theta^{-n}` and energies multiply; see §1.)
3. **Why the target fails while the original entropy gap survives.** The
   binary merging loses the off-diagonal row entropy `Δ`. At the n=3 hyperplane:
   `H(Y|X)=.74407168`, `Σp h_bin=.567491?`, `n Lambda ln=.45003705`,
   `H-L=.29403464`, `M=.11745586`, so `Δ=.17657882`. For `H×H`:
   `H(Y|X)=1.48814336`, `n Lambda ln=.90007409`, `H-L=.58806927`,
   `Σp h_bin=.687?`, `M=-.21307754`, so `Δ=.80114681` — the product row's
   off-diagonal entropy is large, and `Δ` grows faster than the linear gap.
   Thus `M<=0` at `H×H` is **not** a counterexample to `H-L>=c n`; it only
   says the binary merge lower bound is too weak for products.
4. **Known-candidate table** (main window rows all `M>0`):
   `u1 hyperplane H n3 M=.11745586 c=.03915195` (minimum positive `M` and `c`);
   `Hdef s=.6 .149966/.049989`; `S62 .247836/.082612`; `S65 .243936/.081312`;
   `p* .201101/.067034`; `n2 S20 .249466/.124733`; `p1 u1 .242940/.242940`;
   `p2 u1 .263733/.131867`; `p1⊗p2 .197735/.065912`;
   `p2⊗p2 (s=.6) .227417/.056854`; refined n1/n2/n3 rows `s=.56-.625` all
   positive; `H⊗p1 n4 .033585/.008396` and `p2⊗p2 (u1) .125409/.031352` are
   positive. `uniform n3 s=.6` is stationary non-global and has `M<0`
   (`-.524395`), irrelevant to global minimizers. The `h1(t)=-t ln t`
   alternative fails already at H (`M_h1=-.230908`) and many other points;
   binary `h_bin` is the intended `h`.
5. **Proof fragments/obstructions.** KKT `p_x=m r_x`, `r_x∈(0,1]`,
   `Σr_x=1/m`, atom cap/support bounds can bound `Σp h_bin(r_x)` only via
   `h_bin` concavity/tangent/quadratic bounds, but the counterexample `H^m`
   has `Σp h_bin(r_x)=h_bin(r1^m)->0` while the target RHS grows linearly, so
   **no lower bound on the binary term alone can prove the target**. To rescue
   a positive gap one must include `Δ` (off-diagonal row entropy) or prove
   `H(Y|X)>=n Lambda ln(1/s)+c n` directly (equivalent to original entropy gap).
   The exact original gap at `H^m` is `H-L=m*.294034635`, `c=.098011545>0`, so
   the entropy route is not refuted. No new all-n proof; no new counterexample
   to `H-L>=c n`.

---

## 1. Exact product minimization at `s=u1`

At `s=u1`, `m_n(u1)=theta^{-n}` (Phase 5/6 exact face). If `p1` is global at
`u1` for `n1` and `p2` global for `n2`, then `p=p1⊗p2` has
`p^T W_u1^{tensor(n1+n2)}p = m_{n1}m_{n2}=theta^{-(n1+n2)}`, so `p` is a
global minimizer. In particular:
- `p1` (n=1, support5) is global; `p1^m` global for all m;
- `H` (n=3 hyperplane, support49) is global; `H^m` global for all m;
- products `H⊗p1`, `H⊗p2`, `p2⊗p2`, etc. are global at u1.
For uniform `H^m`: `p_x=1/49^m`, `m=theta^{-3m}`,
`r_x=p_x/m=theta^{3m}/49^m=(theta^3/49)^m=:r1^m`, constant on support;
`Lambda_{3m}=Lambda_H=.2547493210` (since `E_q[a]` multiplies by m while n=3m);
`n Lambda ln(1/u1)=3m Lambda_H ln(1/u1)=m*.45003705`;
`Σp h_bin(r_x)=h_bin(r1^m)` (only one value). Hence
`M(H^m)=h_bin(r1^m)-m*.45003705`.
Values: m=1 `h_bin(r1)=.56749291`, `M=.11745586`;
m=2 `r1²=.5553987`, `h_bin=.687?`, `M=-.21307754`;
m=3 `r1³=.413?`, `M=-.67186065`.
As `m→∞`, `h_bin(r1^m)->0` and `M/m->-.45003705`, `c=M/(3m)->-.15001235`.
Thus the target fails for arbitrary n at exact global minimizers, not merely
outside the window.

---

## 2. Known-candidate margins

Artifacts: `outputs/gibbs_margin_table.json`,
`outputs/gibbs_product_margins.json`; scripts `gibbs_margin_table.py`,
`gibbs_product_margins.py`.

Definitions: `M_bin=Σ_x p_x h_bin(p_x/m)-n Lambda ln(1/s)`;
`c_bin=M_bin/n`; `M_h1=Σ_x p_x[-r_x ln r_x]-n Lambda ln(1/s)` (alternative;
not the intended binary bound). `r_x=p_x/m`.

| candidate | n | s | class | `M_bin` | `c_bin` | `M_h1` |
|---|---:|---:|---|---:|---:|---:|
| u1 hyperplane H | 3 | u1 | global | **+.11745586** | **+.03915195** | −.230908 |
| H deformation | 3 | .6 | KKT/SOSC non-global | +.149966 | +.049989 | −.211563 |
| S62 | 3 | .6 | local KKT | +.247836 | +.082612 | −.042060 |
| S65 | 3 | .6 | local KKT | +.243936 | +.081312 | −.045614 |
| p* candidate | 3 | .6 | global candidate | +.201101 | +.067034 | −.018661 |
| n2 S20 | 2 | .6 | global candidate | +.249466 | +.124733 | +.017400 |
| p1 u1 | 1 | u1 | global | +.242940 | +.242940 | +.026824 |
| p2 u1 | 2 | u1 | global | +.263733 | +.131867 | −.017538 |
| p1⊗p2 u1 | 3 | u1 | global | +.197735 | +.065912 | −.090280 |
| p2⊗p2 | 4 | .6 | product candidate | +.227417 | +.056854 | −.049349 |
| uniform n3 | 3 | .6 | stationary non-global | −.524395 | −.174798 | −.613754 |
| **H² (H×H)** | 6 | u1 | **global product** | **−.213078** | **−.035513** | −.573461 |
| **H³** | 9 | u1 | **global product** | **−.671861** | **−.074651** | −.984998 |
| **p1⁴** | 4 | u1 | **global product** | **−.022907** | **−.005727** | −.255500 |
| H⊗p1 | 4 | u1 | global product | +.033585 | +.008396 | −.297338 |
| **H⊗p1⊗p1** | 5 | u1 | **global product** | **−.118531** | **−.023706** | −.409224 |
| **H⊗p2** | 5 | u1 | **global product** | **−.044105** | **−.008821** | −.368953 |
| p2⊗p2 | 4 | u1 | global product | +.125409 | +.031352 | −.163630 |
| uniform u1 | 1 | u1 | global | +.382020 | +.382020 | +.330252 |
| **uniform u1** | 2 | u1 | **global** | **−.086832** | **−.043416** | −.181826 |
| **uniform u1** | 3 | u1 | **global** | **−.590250** | **−.196750** | −.774572 |
| **uniform u1** | 4 | u1 | **global** | **−1.039214** | **−.259804** | −1.368937 |

Refined datasets: all n1 rational grid rows `s=.56,.58,.6,.625` (and further),
all n2 candidate rows in window, all n3 grid rows `s=.56,.58,.60,.62,.625`
have `M_bin>0`; the smallest positive `M_bin`/`c_bin` among all 28+ rows is
the u1 hyperplane H `.11745586/.03915195`. Negative `M_bin` occurs exactly at
the global products `H²,H³,p1⁴,H⊗p1⊗p1,H⊗p2`, plus the non-global uniform
stationary point. The alternative `h1(t)=-t ln t` is negative at H, Hdef,
S62,S65,p*,p1⊗p2,p2⊗p2,etc., so it is not a valid substitute; the intended
`h` is binary entropy.

---

## 3. Proof fragments and obstructions for KKT/support bounds

Let `p_x=m r_x`, `r_x∈(0,1]`, `Σ_x p_x=1` gives `Σ_x r_x=1/m`, and
`Σ_x p_x r_x=Σ p_x²/m=q_x` (collision), `0≤r_x≤1`.
Row entropy:
```
H(Y|X)=Σ_x p_x H(K_x,·)
      =Σ_x p_x [ h_bin(r_x) + (1-r_x) H(w_x) ],
```
where `w_x(y)=K_xy/(1-r_x)` for `y!=x` (when `r_x<1`). Hence
`H(Y|X)>=Σp h_bin(r_x)`; equality iff each row's off-diagonal mass is
concentrated on one state. Binary merging loses `Δ=Σp(1-r_x)H(w_x)`.

- **KKT/support:** `r_x=p_x/m≤1`, and `Σ r_x=1/m`; atom-cap and support-size
  bounds constrain the multiset `{r_x}` only weakly. At `H^m`, all positive
  support states have `r_x=r1^m→0`, so `Σp h_bin(r_x)=h_bin(r1^m)->0`; the
  RHS `n Lambda ln(1/s)=m*.450037` grows linearly. Therefore any proof based
  only on lower bounds for `h_bin(r_x)` (quadratic `h_bin(t)≥2t(1-t)`, tangent,
  etc.) is impossible for all n; the binary term can be arbitrarily small
  relative to RHS. The same applies to bounds using only `q_x`.
- **What fails:** the row `K_x` for product minimizers has many off-diagonal
  states with substantial weights; `Δ` grows. At H³: `H(Y|X)=3*.74407168=
  2.23221505`, `n Lambda ln=1.35011114`, actual gap `H-L=.88210391`, binary
  `Σp h_bin=-.671861`, so `Δ=1.553965`; binary term alone cannot be positive.
- **Possible repair (unproved):** prove a lower bound on the full row entropy
  including off-diagonal weights,
  `Σ_x p_x(1-r_x) H(w_x)`, using KKT/coverage/structure; or directly prove
  `H(Y|X)>=n Lambda ln(1/s)+c n` (equivalent to original entropy gap
  `H>=L_n+c n`). Products show the off-diagonal term is essential; no uniform
  lower bound on it was proved. The exact original gap at H^m is
  `m*.294034635` (`c=.098011545`), so original entropy route is not refuted.
- **h1 alternative:** `h1=-t ln t` fails at H (`.21912951` vs RHS `.450037`),
  and at many other candidates; it cannot prove positive gap. Binary `h_bin`
  is the stronger (correct) merging bound but still insufficient at products.

---

## 3b. Cap-aware row-entropy bound `φ_s(r)` (new mechanism; also insufficient)

**Proved row bound.** For a row `K_x`, diagonal `K_xx=r_x`; any off-diagonal
atom has `K_xy=r_y W_xy` with `r_y=p_y/m<=1` (KKT atom cap) and `W_xy<=s`
(`y!=x` compatible means at least one coordinate adjacent, so `a>=1` and
`W=s^a<=s`). Thus each off-diagonal atom is `<=s`. For fixed `r`, the entropy
of a distribution with one atom `r` and all other atoms `<=s` is minimized by
concentrating off-diagonal mass `1-r` in one atom if `1-r<=s`, else one atom at
cap `s` and one remainder `1-r-s<=s`:
```
φ_s(r) = h_bin(r)                         if r >= 1-s,
       = -r ln r - s ln s -(1-r-s)ln(1-r-s)  if r < 1-s.
```
Hence `H(K_x)>=φ_s(r_x)>=h_bin(r_x)`, and `H(Y|X)>=Σp_x φ_s(r_x) := Φ(p)`.
This is a strictly stronger **proved** row bound than the binary merge.
Test `Ψ(p)=Φ(p)-n Lambda ln(1/s)` (`<=H-L`).

**It is still insufficient for a uniform positive gap.** Artifacts:
`outputs/phi_row_bound_table.json`, `scripts/phi_row_bound_table.py`.

| candidate | n | `Ψ` | `c=Ψ/n` | note |
|---|---:|---:|---:|---|
| u1 hyperplane H | 3 | +.117456 | +.039152 | r=.745>=1-s, φ=h_bin |
| Hdef s=.6 | 3 | +.149966 | +.049989 | |
| S62 | 3 | +.274159 | +.091386 | 25.8% rows r<1-s |
| S65 | 3 | +.277468 | +.092489 | 32.3% rows |
| p* | 3 | +.267864 | +.089288 | 56.3% rows |
| n2 S20 | 2 | +.285856 | +.142928 | 40% rows |
| p1⊗p2 u1 | 3 | +.334283 | +.111428 | |
| p2⊗p2 s=.6 | 4 | +.331774 | +.082944 | |
| p1^4 | 4 | +.290171 | +.072543 | repaired from M_bin negative |
| H⊗p1 | 4 | +.121326 | +.030332 | |
| H⊗p1⊗p1 | 5 | +.061524 | +.012305 | |
| H⊗p2 | 5 | +.053406 | +.010681 | |
| **H×H** | 6 | **−.213078** | **−.035513** | r=.5554>=1-s=.4450, so φ=h_bin; no improvement |
| uniform u1 n1 | 1 | +.382020 | +.382020 | |
| uniform u1 n2 | 2 | +.376014 | +.188007 | repaired from binary negative |
| uniform u1 n3 | 3 | +.002639 | +.000880 | tiny positive |
| **uniform u1 n4** | 4 | **−.394651** | **−.098663** | negative |
| **uniform u1 n5** | 5 | **−.768574** | **−.153715** | negative |
| **uniform u1 n6** | 6 | **−1.118733** | **−.186456** | negative |
| **uniform u1 n7** | 7 | **−1.452226** | **−.207461** | negative |
| **uniform u1 n8** | 8 | **−1.775378** | **−.221922** | negative |

For uniform `u1`, `r=(theta/7)^n→0`, so `φ_s(r)->-s ln s-(1-s)ln(1-s)=h_bin(s)=.687...`
which is bounded, while `n Lambda ln(1/s)=n*.3097697 ->∞`; hence `Ψ -> -∞`.
The cap-aware row bound repairs `p1^4` (now +.29017) and `H⊗p1⊗p1` (now
+.06152), but fails at `H×H` (`φ=h_bin` because `r=.5554>1-s=.4450`) and at
uniform `u1` for all `n>=4`. Therefore **no per-row cap `s` bound gives a
uniform positive gap either**; the actual row entropies are larger because
there are many off-diagonal atoms, and the full `H(Y|X)` remains positive at
these points (`H(Y|X)-nΛln(1/s)=H-L>0` for all known global minimizers). Full
`H(Y|X)` or original `H-L` gap is the only surviving route; no proof and no
counterexample to it was found.

## 4. Status / missing lemma

**Refuted target:** `M(p)=Σp h_bin(p_x/m)>=n Lambda ln(1/s)+c n` for all
window global minimizers and any `c>0` — false at `H×H`/`H³`/`p1⁴` global
products at u1; in fact `M(H^m)->-∞`, `c->-.15001235`. No positive `c` can be
proved from this bound.

**Still open (original route):**
- entropy gap `H(p)>=L_n+c n`, any `c>0` (equivalently `H(Y|X)>=n Lambda
  ln(1/s)+c n`); `H>=17/16L_n`; collision/H2 floor; PZ second-moment lemma.
- The `H^m` examples satisfy `H-L=m*.294034635>0`; no counterexample to the
  original entropy gap or TRMI(beta) was found.
- Conditional only: any positive linear gap gives TRMI(beta) and conditional
  `Theta<theta` via Phase-7 integration (`beta=1/16` at `c>=.07495387`).
  No unconditional finite-only Theta claim; EOH out of scope.

---

## 5. Reproduction

From `runs/phase11/pod_e_entropy/members/c7-e-w1`:
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py
```
New Phase-11 scripts:
- `gibbs_margin_table.py` -> `outputs/gibbs_margin_table.json`
- `gibbs_product_margins.py` -> `outputs/gibbs_product_margins.json`
Copied Phase-0..10 scripts/outputs remain; no pycache, network, installs, git;
writes only this member directory.

---

## 6. Handoff to lead

- **Key result (updated):** the proposed binary Gibbs-coupling lower bound is refuted already by the exact **uniform global minimizers at s=u1 for all n>=2** (n2 M=-.086832, n3 -.590250, n4 -1.039214, limit c=-.309770), as well as by H×H/H³/p1⁴. The cap-aware row bound φ_s(r) is proved and repairs p1⁴/p1⊗p1⊗p1 and uniform n2/n3, but still fails at H×H and uniform u1 n>=4 (Ψ=-.394651 at n4, -> -∞). Full H(Y|X)/H-L remains positive and unproved.
- **Old key result details:** the proposed binary Gibbs-coupling lower bound
  `M≥nΛln(1/s)+c n` is **false for every c>0** at exact global product
  minimizers at u1: H×H (n6) `M=-.213078,c=-.035513`; H³ (n9)
  `M=-.671861,c=-.074651`; p1⁴ (n4) `M=-.022907,c=-.005727`; H⊗p2 (n5)
  `M=-.044105`. Limit for H^m: `M/m->-.450037`, `c->-.150012`. The `h1`
  alternative fails at H (`M_h1=-.230908`).
- **Not refuted:** original entropy gap `H-L>=c n`; H^m has `H-L=m*.294035`
  positive linear. Failure is due to dropped off-diagonal row entropy `Δ`;
  at H×H `Δ=.801147`, H³ `Δ=1.553965`.
- **Missing lemma:** prove full `H(Y|X)>=nΛln(1/s)+c n` or include row
  off-diagonal entropy; binary `h_bin` alone cannot work for products.
  No new counterexample to original gap; all conditional Theta bounds remain
  conditional.
