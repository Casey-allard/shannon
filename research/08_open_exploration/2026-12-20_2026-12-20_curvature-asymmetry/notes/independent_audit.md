# Independent audit — executable claims, arithmetic, and required corrections

**Auditor:** `code-auditor` (team task `task-5`, tree `tree-45e64d36cfa7deb6`)
**Date:** 2026-12-20 (America/New_York)
**Write scope honoured:** this is the only workspace file written by this task.
**Inputs audited:** `notes/rank_homotopy_lead.md`, `checks/verify_rank_homotopy.py`, `results/rank_homotopy_results.json`; `notes/theory_combinatorial.md`, `checks/verify_combinatorial_candidates.py`, `results/combinatorial_candidates_results.json`; `notes/theory_audit.md`; `notes/literature.md`; and (added at the lead's request) `notes/theory_convex_corner.md`, `checks/verify_convex_corner_candidates.py`, `results/convex_corner_candidates_results.json`.

**Scope caveat.** This audit checks the executable claims, exact arithmetic, axiom bookkeeping, and internal consistency. I did not re-fetch the external arXiv pages; statements about those sources rely on the quotations in `notes/literature.md` and were only checked for consistent use in the campaign notes.

---

## 0. Bottom line

1. **All three gate scripts exit `0` under the required environment and reproduce their committed JSON byte-for-byte.** No numerical residual in the LP oracle changes any decisive conclusion; the decisive failures rest on exact rationals or on the exact LP certificates reproduced below.
2. **Every new candidate is correctly excluded from being a spectral point below $\vartheta(C_7)$.** None of the candidates is called a verified spectral point without all four Vrana axioms; the rank-homotopy candidate is rejected at Gate 1, the odd-hole and rectangle functionals fail spectral/multiplicativity requirements, and the two added convex-corner candidates fail P3/$\alpha$-validity or C2 respectively. **The audit confirms the campaign's bottom line: no candidate found here gives $\Theta(C_7)<\vartheta(C_7)$; the corridor is unchanged.**
3. **Two real mathematical overclaims were found in the pre-revision rank-homotopy material; the lead has since corrected them in the current revision, and this audit note tracks that revision.** (An earlier revision had script SHA `9cb27a…` and JSON SHA `c61ade…`; the current revision has script SHA `8fb1c8…`, note SHA `1b9615…`, JSON SHA `05d5d6…`, and was rerun with exit `0` and byte-identical JSON.)
   - The rank-homotopy closed forms $f_a(C_5)=10/(4+a)$, $f_a(C_7)=21/(6+a)$, $f_a(\overline{C_7})=14/(6+a)$ and the product formulas are **valid only for $0\le a\le1$**. For every $a\ge1$, $\mathcal C_a(H)=\mathrm{QSTAB}(H)$ exactly, and on vertex-transitive graphs $f_a(G)=\alpha(G)$. The final note/README state this piecewise behaviour and use it in the Gate-1 proof; **“Gate 1 fails for every $a>0$” is true**. The stale QSTAB sentence and thresholds present in the pre-revision files have since been corrected in the final revision (verified in §7).
   - The pre-revision claim that the graph-dependent theta controller “dies at $C_7^3$ with $f(C_7^3)=31.52<33=\alpha(C_7^3)$” was invalid because it extrapolated the $0\le a\le1$ formula to $a(C_7^3)=1.2037>1$. **The current revision replaces it with a valid contradiction at $C_7^3\boxtimes C_7^3=C_7^6$:** for $a\ge1$, $f_a(C_7^3)=\alpha(C_7^3)=33$ and $f_a(C_7^6)=\alpha(C_7^6)\ge1109>1089=33^2$, violating submultiplicativity. Both finite-power inputs are Lean-certified records in `RESULTS.md` (rows $d=3$ and $d=6$), and the revised script/JSON implement this and were rerun successfully. The old value $31.52$ is now correctly labelled only as the erroneous extrapolation.
4. **All corrections found by this audit were subsequently applied by the lead and re-verified in the final files** (see §7): the QSTAB equality and $0\le a\le1$ restriction are now stated consistently; thresholds are `0.3297487925` / `0.6353344148`; the odd-hole convention is harmonised to induced odd holes with the all-odd-cycle-subgraph equivalence noted; `C7prodC7b=49/6` is labelled as an analytically checked value; exact strong-product multiplicativity (S2) was added to the spectral-point definition; and the stale script comment was removed. Before those edits, the threshold values and the QSTAB phrase were wrong as noted in the pre-correction record; they are now fixed. None of these changes affects a headline verdict.
5. The correction that **$0.102996\ldots$ at $x=3.25884$ is a lower forced jump, not an upper bound**, is **PASS**: exact values and the range are reproduced below.
6. **No misuse of local vs externally verified literature was found in the audited claims.** The notes correctly label `H_f^F(C7)=7/2`, `H_f^F(barC7)=7/3`, the “every known spectral point has $x\ge\vartheta$” screen, and the Mergen implications as local/unverified where appropriate. The verified Vrana axioms (P1–P4) are quoted in the right direction (co-homomorphism monotonicity).

---

## 1. Environment and exact commands

```text
python3: /opt/homebrew/opt/python@3.15/bin/python3.15  (Python 3.15.0)
numpy 2.5.4, scipy 1.18.1
CUDA_VISIBLE_DEVICES=""
PYTHONDONTWRITEBYTECODE=1
python3 -B -W error
```

Working directory for every command:

```text
research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry
```

**A. Initial runs of the two assigned scripts, with `RESULTS` redirected to a throwaway `tempfile.mkdtemp()` directory** (so the audit itself did not write into the workspace result files):

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error - <<'PY'
import importlib.util, pathlib, tempfile, hashlib
for script, outname in [
    ("checks/verify_rank_homotopy.py", "rank_homotopy_results.json"),
    ("checks/verify_combinatorial_candidates.py", "combinatorial_candidates_results.json"),
]:
    p = pathlib.Path(script).resolve()
    spec = importlib.util.spec_from_file_location("audit_" + p.stem, p)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    m.RESULTS = pathlib.Path(tempfile.mkdtemp(prefix="audit_")) / "results"
    m.main()
    out = m.RESULTS / outname
    ref = pathlib.Path("results") / outname
    print(script, "REGENERATED_SHA256", hashlib.sha256(out.read_bytes()).hexdigest(),
          "BYTE_IDENTICAL", out.read_bytes() == ref.read_bytes())
PY
```

Both invocations exited `0`; both regenerated JSON files were **byte-identical** to the committed files (SHA-256 in §2).

**B. Final full rerun, as requested by the lead, through the campaign's own runner** (all three scripts):

```bash
cd "research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 bash checks/run_all.sh
echo "EXIT_STATUS=$?"
shasum -a 256 results/*.json > /tmp/audit_post_hashes.txt
```

Result: **`EXIT_STATUS=0`**. SHA-256 of every `results/*.json` was identical before and after `run_all.sh` (empty `diff`); the runner rewrote the JSON files with the same bytes.

**C. Post-revision rerun.** The lead revised `notes/rank_homotopy_lead.md`, `checks/verify_rank_homotopy.py`, `results/rank_homotopy_results.json` and `README.md` at 12:56–12:58 (fixing the $a\ge1$/QSTAB and theta-controller issues found during this audit). I reran the revised rank script with `RESULTS` redirected to a temporary directory: exit `0`, regenerated JSON **byte-identical** to the current `results/rank_homotopy_results.json` (SHA-256 `05d5d61a…`), and then ran `bash checks/run_all.sh` once more on the current three scripts: **`EXIT_STATUS=0`**, all three result JSON hashes unchanged before/after.

---

## 2. Hashes of the audited artefacts

**Final-revision hashes** (checked at the end of the audit; unchanged before/after the final `run_all.sh`):

```text
6ac15c9dcfc88b282315b6d777a52ef6808153ecf9761c112d30b81c436d8fb5  results/combinatorial_candidates_results.json
974dce804a36a3ae8b9921c8d6c782f63b7c0c645eec122f963a642b6ec056df  results/convex_corner_candidates_results.json
05d5d61a029ed2679794e9aba47cb614451fbf2dbde5d5d30272b7a53d0e3e2c  results/rank_homotopy_results.json
```

Scripts and notes read:

```text
9f74bbd2960837f4ef4e239186de313b9769f76aa1830990210202c5c2a09ec0  checks/verify_rank_homotopy.py
d59ddf74bc6f8aee12584351d0ad842698be3f52e9b5ecefc56bfd239f5fb1c7  checks/verify_combinatorial_candidates.py
5201e98dee04eadba68a9253fbcc797542450339c58f428cf23dfdd40e58679a  checks/verify_convex_corner_candidates.py
c1db34f68f1c010fdc8864e65b66cc3638eaabd6eece7e832dd906538bdf1eac  checks/run_all.sh
e0c3abfd06896f8000aac0897aac885d539641ed12fbf61270bd1da4dcb884e3  notes/rank_homotopy_lead.md
59ce319be93ad548d8fb8efc852b13b36fae7de68740b35b94e9215a6f643bde  notes/theory_combinatorial.md
ef21cc83e957f29427a434c77fa2315baee771c0a635c3f8a506f6f70d911824  notes/theory_audit.md
ff1bc2b3b4e3fe5af7d2ed8bf96cfddc4e68ba68cab798008cd18a28474ff9c3  notes/literature.md
```

`README.md` was edited concurrently by the lead during this audit; line references are to the final revision checked (SHA-256 `11da5f7b308ab75b8e693a39176c4557127d05fb30f78838e326664079c7a230`).

For provenance: the **pre-revision** rank files had `verify_rank_homotopy.py` SHA `9cb27a03…`, `rank_homotopy_lead.md` SHA `2f73cf32…`, `rank_homotopy_results.json` SHA `c61ade39…`; the issues found in that revision and their resolution are recorded in §4.1.4 and §7.

---

## 3. PASS/FAIL matrix

| # | Critical claim | Verdict | Evidence / correction |
|---|---|---|---|
| 1 | `verify_rank_homotopy.py` runs and asserts its decisive claims | **PASS** | exit 0; JSON byte-identical; representative/`C7_C7bar`/`small_enumeration` outputs reproduced below |
| 2 | (a) `25/(4+a) - (10/(4+a))^2 = 25a/(4+a)^2 > 0` for `a>0` | **PASS (for `0<a<=1` as actual values); restated for `a>=1`** | polynomial numerator `[0,25]`; exact checks at 5 values; for `a>=1` actual `f_a(C5)=2`, not `10/(4+a)` (see §4.1) |
| 3 | (b) `C7^2` and `C7 x barC7` product inequalities | **PASS for `0<a<=1`; conclusion PASS for all `a>0` after correction** | numerators `[0,1911,490]` and `[0,49]`; for `a>=1` use `f_a=alpha`: `10>9`, `7>6` |
| 4 | (c) odd-hole collapse values `25/4, 49/4, 49/6` | **PASS** | exact Fractions; comparisons `25/4>4`, `49/4>9`, `49/6>7`; uniform feasibility checked; see §4.2 for a convention correction |
| 5 | (d) rectangle values `5, 7, 14/3, 25, 49, 98/3` (also `196/9`) | **PASS** | independent maximal-rectangle LP + exact primal/dual certificates; residuals in §5 |
| 6 | (e) `0.10300` at `x=3.25884` is a forced **lower** jump, not an upper bound | **PASS** | 60-digit Decimal: `bar j_min=0.102996400565059`, upper `log2(7/6)=0.222392421336448`; see §4.4 |
| 7 | QSTAB statement at `a=1` (`rank_homotopy_lead.md` line 11, `README.md` §3.1) | **PASS (fixed in final revision)** | current files state $\mathcal C_1(H)=\operatorname{QSTAB}(H)$ and $\mathcal C_a(H)=\operatorname{QSTAB}(H)$ for every $a\ge1$; independently proved in §4.1. |
| 8 | Gate-1 failure for every `a>0` in the current revision (piecewise proof) | **PASS** | `0<a<=1`: exact formulas give `25/(4+a)>100/(4+a)^2`, `1911a+490a^2>0`, `49a>0`; `a>=1`: `C_a=QSTAB` gives `5>4`, `10>9`, `7>6`. (Pre-revision blanket formula was invalid at `a>1`; now fixed.) |
| 9 | Vertex-transitive closed form restricted to `0<=a<=1`, and `f_a=alpha` for `a>=1` (current `rank_homotopy_lead.md` §2, `README.md` §3.1) | **PASS** | independent enumeration at `a=2` gives `f(C5)=2`, `f(C7)=3`, `f(barC7)=2`, confirming the `a>=1` branch; derivation of the `0<=a<=1` branch checked |
| 10 | Current graph-dependent theta-repair refutation on `C7^3 x C7^3 = C7^6` | **PASS** | `a(C7^3)=1.2037>1`, `f=alpha(C7^3)=33`; `a(C7^6)=2.9462>1`, `f=alpha(C7^6)>=1109>1089=33^2`; both `alpha` inputs are Lean-certified records in `RESULTS.md` (`d=3`, `d=6`). (Pre-revision `31.52<33` death was invalid and has been replaced.) |
| 11 | Thresholds in `rank_homotopy_lead.md` and `README.md` | **PASS (fixed in final revision)** | `21/theta7-6=0.3297487925`, `14/theta_bar7-6=0.6353344148`, `10/sqrt5-4=0.4721359550`; final files carry `0.3297487925`, `0.6353344148`, `0.4721359550`. |
| 12 | Candidate A (`phi_OH`) pointwise validity, n=1 values, non-submultiplicativity, all-n collapse | **PASS (convention corrected in final revision)** | values `2,3,7/3`; products fail; all-n uniform/covers exact. Prose defines all odd cycles, script enumerates induced odd holes only; `barC7` justification invalid but value correct |
| 13 | Candidate B (`phi_rect`) validity/submultiplicativity/additivity, exact values, P4 counterexample, not spectral | **PASS** | proofs checked; values certified exactly; `P4` vs `2K1`: `3>2`; `S2` equality not proved and P4 fails |
| 14 | New Candidate I (reflection mixture) scalar values and P3/P6 failures | **PASS** | values match to double precision; `f(P6)=2.98786<3`, `f(Kbar2)=1.98618<2`, `F_t(Kbar2,u)=1-t != h(1/2)=1`; not spectral |
| 15 | New Candidate II (local saturation) radii/values and C2 witness | **PASS** | `c_loc=1/alpha`, values `2,3,2`; `S5` independent and mass `5/4>1`; not spectral |
| 16 | No candidate below `vartheta(C7)`; all four new candidate families are non-spectral | **PASS** | no counterexample found; B is valid but `phi_rect(C7)=7>>3.3177`; A, I, II violate axioms/validity; rank homotopy fails Gate 1 |

---

## 4. Detailed findings and required corrections

### 4.1 Rank-inequality corner homotopy (`rank_homotopy_lead.md`, `verify_rank_homotopy.py`)

#### 4.1.1 What is verified

For each $a\ge0$, $\mathcal C_a(H)$ is convex, compact (the singleton constraints give $x_v\le1$), down-closed, and $\operatorname{Aut}(H)$-invariant. Hence for vertex-transitive $H=\overline G$ the maximum-product argument gives
$$f_a(G)=2^{\max_P H_{\mathcal C_a(\overline G)}(P)}=\frac1{\mu_a(H)},\qquad \mu_a(H)=\min_{\varnothing\ne S\subseteq V(H)}\frac{\alpha_H(S)+a(\tau_f(H[S])-\alpha_H(S))}{|S|}.$$

The script's exact representative values at $a=2/5$ are correct. Independent exact enumeration of all subsets (using that every proper induced subgraph of $C_5,C_7,\overline{C_7}$ is perfect, so $\tau_f=\alpha$ there, and the full-graph values $\tau_f=5/2,7/2,7/3$) gave:

| $H$ | full-graph $\alpha,\tau_f$ | $V$-ratio at $a=2/5$ | min ratio (argmin) | $f_a(1/\text{min})$ |
|---|---:|---:|---:|---:|
| $C_5$ | $2,\ 5/2$ | $11/25$ | $11/25$ (V) | $25/11$ |
| $C_7$ | $3,\ 7/2$ | $16/35$ | $16/35$ (V) | $35/16$ |
| $\overline{C_7}$ | $2,\ 7/3$ | $32/105$ | $32/105$ (V) | $105/32$ |

Thus, with $G=C_5,C_7,\overline{C_7}$, $f_a(G)=10/(4+a),21/(6+a),14/(6+a)$ respectively at $a=2/5$; these match the script's `small_enumeration` and `representative` values. The `C5^2`, `C7^2`, `C7 x barC7` **$S=V$ lower bounds** are also valid:
$$f_a(C_5^2)\ge\frac{25}{4+a},\quad f_a(C_7^2)\ge\frac{490}{40+9a},\quad f_a(C_7\boxtimes\overline{C_7})\ge\frac{49}{6+a}.$$
At $a=2/5$ these are $125/22=5.681818\ldots$, $490/43.6=11.238532\ldots$, $49/6.4=7.65625$, matching the JSON.

For **$0\le a\le1$**, both ratios $\alpha_H(S)/|S|$ and $\tau_f(H[S])/|S|$ are minimised at $S=V(H)$: the first by fractional-chromatic monotonicity, the second because
$$\tau_f(H[S])=\chi_f(G[S])\ge\frac{|S|}{\alpha(G)}=\tau_f(H)\frac{|S|}{n}.$$
Since
$$\frac{\alpha_H(S)+a(\tau_f(H[S])-\alpha_H(S))}{|S|}=(1-a)\frac{\alpha_H(S)}{|S|}+a\frac{\tau_f(H[S])}{|S|}$$
and $1-a,a\ge0$, the minimum is at $S=V(H)$. Therefore for **all vertex-transitive $G$ and $0\le a\le1$**,
$$f_a(G)=\frac{n}{\omega(G)+a\left(\frac n{\alpha(G)}-\omega(G)\right)}.$$
This proves the closed forms/equalities for all tabled graphs for $0\le a\le1$, not only the $n\le7$ enumeration. The script only samples $a\le1$ (largest is $a=1$), so the script is consistent with this corrected range.

#### 4.1.2 Required correction: `a>=1` is QSTAB, not the rational formula

For every $a\ge1$ and every graph $H$:
- Every clique $K$ has $\alpha_H(K)=\tau_f(K)=1$, so the $S=K$ constraints of $\mathcal C_a(H)$ are $x(K)\le1$. Hence $\mathcal C_a(H)\subseteq\operatorname{QSTAB}(H)$.
- Conversely, for $x\in\operatorname{QSTAB}(H)$, its restriction to $H[S]$ lies in $\operatorname{QSTAB}(H[S])$, so $x(S)\le\tau_f(H[S])$ (LP duality: max clique-constrained mass = fractional clique-cover number). Since $\tau_f\ge\alpha$ and $a\ge1$,
  $$\alpha_H(S)+a(\tau_f(H[S])-\alpha_H(S))\ge\alpha_H(S)+(\tau_f(H[S])-\alpha_H(S))=\tau_f(H[S]),$$
  hence $x\in\mathcal C_a(H)$.

Thus $\boxed{\mathcal C_1(H)=\mathcal C_a(H)=\operatorname{QSTAB}(H)\ \text{for all }a\ge1}$, not a corner “containing” QSTAB. For $H=\overline G$ with $G$ vertex-transitive, the uniform radius of QSTAB is $1/\omega(\overline G)=1/\alpha(G)$, so
$$f_a(G)=\alpha(G)\qquad(a\ge1,\ G\text{ vertex-transitive}).$$
In particular at $a=1$ the formulas happen to agree with $\alpha$ for the three small graphs ($10/5=2$, $21/7=3$, $14/7=2$), but for $a>1$ they do not.

**Direct exact enumeration evidence** (independent of the script; all proper induced subgraphs perfect):

| $a$ | $H=C_5$: min, $V$-ratio, $1/\text{min}$ | $H=C_7$: min, $V$-ratio, $1/\text{min}$ | $H=\overline{C_7}$: min, $V$-ratio, $1/\text{min}$ |
|---:|---|---|---|
| $2/5$ | $11/25,\ 11/25,\ 25/11$ | $16/35,\ 16/35,\ 35/16$ | $32/105,\ 32/105,\ 105/32$ |
| $1$ | $1/2,\ 1/2,\ 2$ | $1/2,\ 1/2,\ 2$ | $1/3,\ 1/3,\ 3$ |
| $2$ | $1/2,\ 3/5,\ \mathbf{2}$ | $1/2,\ 4/7,\ \mathbf{2}$ | $1/3,\ 8/21,\ \mathbf{3}$ |

(The two min columns are `min ratio`, `V-ratio`, `1/min`; at $a=2$ the min is attained at an edge for $C_5,C_7$ and at a triangle for $\overline{C_7}$, never at $V$.) Thus:

| $G$ | formula at $a=2$ | actual $f_2(G)=1/\mu$ |
|---|---:|---:|
| $C_5$ | $10/6=5/3$ | $2$ |
| $C_7$ | $21/8$ | $3$ |
| $\overline{C_7}$ | $14/8=7/4$ | $2$ |

The pre-revision `rank_homotopy_lead.md` §2 and `README.md` §3.1 stated the closed formula without the $a\le1$ restriction; both have now been corrected to restrict it to **$0\le a\le1$** and to use $f_a=\alpha$ for $a\ge1$. This paragraph records the independent check behind that correction. (Equality also holds for the 25/49-vertex graphs for $0\le a\le1$ by the same argument.)

#### 4.1.3 Gate-1 identities (a)–(b) and the corrected “all $a>0$” statement

Exact integer-polynomial expansions (verified by independent coefficients and exact `Fraction` evaluation at $a=1/100,1/4,2/5,1/2,1$):

```text
25(4+a) - 100                = [0, 25]          => 25/(4+a) - 100/(4+a)^2 = 25a/(4+a)^2
490(6+a)^2 - 441(40+9a)      = [0, 1911, 490]    => diff = (1911a+490a^2)/((40+9a)(6+a)^2)
49(6+a) - 294                = [0, 49]          => diff = 49a/(6+a)^2
```

Sample values (all positive): at $a=2/5$ the three differences are $125/242$, $52675/111616$, $245/512$. **This is a PASS** for the algebra and for the main target interval $(0.3297,0.4721)\subset(0,1)$.

**But** for $a\ge1$ the left-hand formulas are not the actual $f_a$ values. The conclusion “Gate 1 fails for every $a>0$” nevertheless remains true, by the piecewise argument:
- $0<a\le1$: exact formulas give the three strict inequalities above;
- $a\ge1$: $f_a(G)=\alpha(G)$ for vertex-transitive $G$, hence
  $$f_a(C_5^2)=5>4=2^2,\qquad f_a(C_7^2)=10>9=3^2,\qquad f_a(C_7\boxtimes\overline{C_7})=7>6=f_a(C_7)f_a(\overline{C_7}).$$
  The last equality uses $f_a(C_7)=\alpha(C_7)=3$ and $f_a(\overline{C_7})=\alpha(\overline{C_7})=2$.

(At $a=1$ both pieces agree for these graphs.) The pre-revision proof in `rank_homotopy_lead.md` §3 and `README.md` §3.1 used the blanket formula for all $a>0$; it was not a valid demonstration for $a\ge9/4$ because the lower bound $25/(4+a)$ eventually falls below $4$ and is not the actual value. The current revision now splits the proof at $a=1$ exactly as above; this is the verified corrected argument.

Threshold numbers: corrected values are
$$a>21/\vartheta_7-6=0.329748792524\ldots,\qquad a\le10/\sqrt5-4=0.4721359550\ldots,\qquad a<14/\vartheta(\overline{C_7})-6=0.6353344148\ldots.$$
The pre-revision note's `0.3303` and `0.637` were rounding/typo errors; the final note and README now carry the corrected values (verified in §7).

#### 4.1.4 Graph-dependent theta repair: pre-revision flaw and post-correction verification

The pre-revision script/note claimed that the graph-dependent theta repair dies at $n=3$ with $a(C_7^3)=1.2037\ge1$ and $f(C_7^3)=31.52<33=\alpha(C_7^3)$. That computation was invalid: it extrapolated the $0\le a\le1$ formula $n/[\omega+a(n/\alpha-\omega)]$ to $a>1$. For $a\ge1$, $\mathcal C_a=\mathrm{QSTAB}$ gives $f_a(G)=\alpha(G)$ on vertex-transitive $G$, so $f(C_7^3)=\alpha(C_7^3)=33$ (and $f(C_7^4)=\alpha(C_7^4)\in[108,114]$, not $89.77$). The old script's `assert f_below_alpha` only tested arithmetic of the extrapolated expression.

**Post-correction verification (current revision, rerun exit 0, JSON byte-identical).** The lead has replaced the $n=3$ death by a valid submultiplicativity contradiction at $C_7^3\boxtimes C_7^3=C_7^6$:
- $n=1$: $a(C_7)=0.341365<1$, formula valid, $f=3.3115897<\vartheta_7$;
- $n=2$: $a(C_7^2)=0.742600<1$, formula valid, $f=10.4962357>\alpha(C_7^2)=10$;
- $n=3$: $a(C_7^3)=1.203705>1$, so $f(C_7^3)=\alpha(C_7^3)=33$ — this is the exact Lean-certified value `alpha_c7_pow3` / `alpha_c7_pow3_le` (`RESULTS.md` row $d=3$);
- $n=6$: $a(C_7^6)=2.94623745>1$, so $f(C_7^6)=\alpha(C_7^6)\ge1109$ — the Lean-certified lower record `alpha_c7_pow6_ge_1109` / `c7_pow6_lower` (`Pow6Lower.lean`, `RESULTS.md` row $d=6$).

Therefore
$$f(C_7^6)\ge1109>1089=33^2=f(C_7^3)^2,$$
violating $\boxtimes$-submultiplicativity for the candidate at $C_7^3\boxtimes C_7^3=C_7^6$. The two graphs are vertex-transitive and both $a$-values exceed $1$, so $f=\alpha$ is exact and the lower bound on $\alpha(C_7^6)$ suffices. The revised script/JSON implement $n\in\{1,2,3,6\}$ and the `failure` block `{f_C7pow3:33, f_C7pow3_squared:1089, f_C7pow6_lower:1109, submult_fails:true}`; I reran it and got exit `0`, byte-identical JSON `05d5d61a…`. **PASS.** The old number $31.52$ is now correctly retained only as a warning about the extrapolation, not as a value of $f$. (The earlier stale internal comment about “valid for every $a\ge0$” has since been cleaned; the final revision passes the full rerun below.)

---

### 4.2 Candidate A: odd-hole/clique LP (`theory_combinatorial.md` §4, `verify_combinatorial_candidates.py`)

**Verified.**
- Pointwise validity: every independent set meets every clique in ≤1 vertex and every odd cycle in ≤$(L-1)/2$ vertices, so $\alpha(G)\le\phi_{\mathrm{OH}}(G)$.
- $n=1$ values from the script/independent logic: $\phi_{\mathrm{OH}}(C_5)=2$, $\phi_{\mathrm{OH}}(C_7)=3$, $\phi_{\mathrm{OH}}(\overline{C_7})=7/3$. The first two are attained by the independent-set indicator and the whole odd cycle; for $\overline{C_7}$ the uniform vector $x\equiv1/3$ is feasible for the clique constraints ($\omega=3$) and for every odd cycle $L\ge3$ since $L/3\le(L-1)/2\iff L\ge3$; the fractional clique-cover dual gives the matching upper bound $7/3$.
- Non-submultiplicativity values: $\phi_{\mathrm{OH}}(C_5^2)=25/4>4=\phi_{\mathrm{OH}}(C_5)^2$, $\phi_{\mathrm{OH}}(C_7^2)=49/4>9$, and $\phi_{\mathrm{OH}}(C_7\boxtimes\overline{C_7})=49/6>7$. For the last one uniform $x\equiv1/6$ is feasible (clique number $6$, odd cycles $L/6\le(L-1)/2$ for $L\ge3$), and the fractional clique-cover upper bound is $n/\omega=49/6$.
- All-$n$ collapse: for $n\ge2$, the uniform $x\equiv2^{-n}$ on $C_7^n$ (resp. $C_5^n$) satisfies clique constraints (max clique $2^n$) and odd-cycle constraints $2L\le2^n(L-1)$ (true for $n\ge2$ since $2^n\ge4$ and $2L\le4(L-1)$ for $L\ge2$). The maximum-clique fractional cover ($7^n$ cliques of size $2^n$, weight $2^{-n}$ each) gives the matching upper bound $(7/2)^n$ (resp. $(5/2)^n$). For $\overline{C_7}^n$: $7^n$ maximum cliques of size $3^n$, weight $3^{-n}$, upper bound $(7/3)^n$; uniform $x\equiv3^{-n}$ satisfies clique constraints and $2L\le3^n(L-1)$ for all odd $L\ge3$, all $n\ge1$. Verified.
- Co-homomorphism monotonicity failure: $\overline{C_7}\le C_5$ (homomorphism $C_7\to C_5$ exists; the given closed walk maps $7$ edges to $C_5$ edges) but $\phi_{\mathrm{OH}}(\overline{C_7})=7/3>2$.

**Corrections found in the original revision (all applied in the final revision; verified):**
1. **Convention mismatch (fixed).** The original `theory_combinatorial.md` §4.1 defined $\mathcal O(G)$ as odd cycles of length $\ge5$, **not necessarily induced**, while the executable `phi_oh_small()` enumerated **induced odd holes only** (subsets $S$ for which the induced graph is a cycle). These are different LPs in general; on the three tested graphs the values coincide because for $C_5,C_7$ the only odd cycles are the whole graph, and for $\overline{C_7}$ the uniform $1/3$ point satisfies the all-odd-cycle constraints too. **Final revision:** the note now defines $\mathcal O(G)$ as induced odd holes (matching the script), states that allowing all odd-cycle subgraphs gives the same values on the tested graphs via the uniform feasible points, and the script docstring/README use the induced-hole convention. Verified by grep.
2. **$\overline{C_7}$ justification (resolved by the convention fix).** The original note's “no induced odd hole ... hence fractional clique cover $7/3$” was invalid when the prose included non-induced odd cycles: $\overline{C_7}$ contains a non-induced 5-cycle, e.g. $0-2-4-6-3-0$ (differences $\pm2,\pm3\pmod7$, non-edges of $C_7$; it has chords). Under the final induced-hole definition the absence of induced holes is the right statement, and the value $7/3$ is independently certified by the uniform feasible point plus the fractional clique-cover upper bound.
3. `A_formula["C7prodC7b"]=F(49,6)` is hard-coded, not computed by an LP; the value is nevertheless exactly derivable (uniform $1/6$ plus the fractional clique-cover dual). The final script comments now label these as analytic checks; `A_all_n_values` is an arithmetic check of the proved formulas, not an LP solve at $n=2$.

No claim of spectrality is made for A; it correctly fails the $C_5$ gate ($2<\sqrt5$), submultiplicativity and monotonicity.

---

### 4.3 Candidate B: full-support fractional biclique cover (`theory_combinatorial.md` §5)

**Verified proofs.**
- B1 validity: for an independent set $S$, each rectangle $A\times B$ of $\operatorname{supp}(I+A_G)$ has $A\cap B$ a clique of $G$, so $|S\cap A\cap B|\le1$; using the diagonal coverage constraints gives $|S|\le\sum_R w_R$.
- B2 submultiplicativity: $M_{G\boxtimes H}=(I+A_G)\otimes(I+A_H)$; products of all-1 rectangles cover $M_G\otimes M_H$ with weight product.
- B3: additivity on disjoint unions, $\phi(K_1)=1$, $\phi(\overline K_m)=m$ hold; no exact multiplicativity equality for products is proved (only $\le$), so $\phi_{\mathrm{rect}}$ is not a spectral point on this ground alone.
- P4 monotonicity counterexample: $P_4\le\overline K_2$ since $\overline{P_4}\cong P_4\to K_2=\overline{\overline K_2}$ is a proper 2-colouring homomorphism, but $\phi_{\mathrm{rect}}(P_4)=3>2=\phi_{\mathrm{rect}}(\overline K_2)$. Independent dual check: $y_{00}=y_{12}=y_{33}=1$ on the 7 maximal rectangles of $M_{P_4}$ has max load $1$, objective $3$; the three clique-block rectangles cover all ones. $2K_1$ has only the two singleton maximal rectangles, value $2$.

**Exact values reproduced independently.**

- C5: dual $y_{uv}=1/2$ on each of the 10 directed edges, 0 on diagonals; max dual load over all 15 maximal rectangles $=1$, objective $5$. Primal: the 5 row rectangles $\{u\}\times N[u]$ weight 1, value 5.
- C7: same construction on 14 directed edges; max load over 21 maximal rectangles $=1$, objective $7$; primal 7 row rectangles.
- $\overline{C_7}$: the note's dual support has 13 pairs, weights $1/3$ except $(4,0)$ of weight $2/3$; all pairs are ones of $M_{\overline{C_7}}$; max load over all 49 maximal rectangles $=1$ (exact Fractions), objective $14/3$. Primal: independent LP support has 14 rectangles, all weight exactly $1/3$, covering every one of the 35 support entries; each entry is covered by exactly 3 support rectangles (mass $=1$), total $14/3$.
- $C_5^2$: upper bound by B2 $5\cdot5=25$ (also the 25 row-star rectangles); lower bound by the Kronecker-product dual $y\otimes y$ (dual feasibility: for any all-1 rectangle product, load factors as (load on $C_5$ rect)$\cdot$(load on $C_5$ rect)$\le1$), objective $5\cdot5=25$. Hence $\phi_{\mathrm{rect}}(C_5^2)=25$.
- $C_7^2$: similarly $7\cdot7=49$.
- $C_7\boxtimes\overline{C_7}$: upper bound B2 $7\cdot(14/3)=98/3$; lower bound by product dual $\ge98/3$. Hence equality.
- $\overline{C_7}^2$: upper/lower $(14/3)^2=196/9$.

The JSON's LP residuals (float HiGHS) are all far below the script's `1e-7` assertions:

| graph | JSON float | exact | residual |
|---|---:|---:|---:|
| $C_5$ | 5.0 | 5 | 0 |
| $C_7$ | 7.0 | 7 | 0 |
| $\overline{C_7}$ | 4.666666666666668 | $14/3$ | $+1.3\times10^{-15}$ |
| $C_5^2$ | 24.999999999999993 | 25 | $-7.1\times10^{-15}$ |
| $C_7^2$ | 48.99999999999998 | 49 | $-2.0\times10^{-14}$ |
| $C_7\boxtimes\overline{C_7}$ | 32.66666666666546 | $98/3$ | $-1.2\times10^{-12}$ |
| $\overline{C_7}^2$ | 21.777777777777267 | $196/9$ | $-5.1\times10^{-13}$ |

**Required correction (definitional):** `theory_combinatorial.md` §1 lists the spectral axioms as validity + submultiplicativity, then “Vrana spectral point (stronger): add additivity, $K_1=1$, monotonicity”. This omits the essential **exact strong-product multiplicativity** $f(G\boxtimes H)=f(G)f(H)$ (Vrana S2). A submultiplicative, additive, normalised, monotone functional is not automatically a spectral point. This does not change the verdict on B (it is correctly not spectral, with monotonicity already failing), but the definition paragraph should be corrected, and the phrase in §5.2 “B3 (other spectral axioms)” should not suggest B satisfies enough of them beyond what is checked.

`README.md`/script verdicts agree: $\phi_{\mathrm{rect}}(C_7)=7>\vartheta(C_7)$, so it is not a useful upper bound below $\vartheta$, and it is not spectral.

---

### 4.4 (e) The `0.10300` direction correction (`theory_audit.md` §3.2, README §2.2)

The master map (`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` line 54) says the $\overline{C_7}$ jump is “$> +0.07719$ bits, **up to** $+0.10300$ at $3.25884$”. This is a directional error: the lower envelope is
$$\bar j(f)=\log_2\frac{f(\overline{C_7})}{2}\ge\log_2\frac{7}{2x}=\log_2\frac76-j(f),\qquad x=f(C_7),$$
using $f(C_7)f(\overline{C_7})\ge7$. Independent 60-digit Decimal computation:

```text
x=3.29:                  7/x=2.1276595745   j=0.133125083239   barj_min=log2(7/(2x))=0.089267338097087
x=3.25884:               7/x=2.1480035841   j=0.119396020771   barj_min=0.102996400565059
x=3.2588407547461085:    7/x=2.1480030866   j=0.119396354899   barj_min=0.102996066437473
upper (y<=7/3): log2(7/6)=0.22239242133644793
upper if f(C5)=sqrt5: log2(sqrt5/2)=0.16096404744368117
example x=3.29,y=7/3: barj=0.22239242133644793 > 0.1029964006
```

So at $x=3.25884$ the value $0.1029964\ldots$ is a **minimum forced jump**, and the allowed interval is
$$\bar j\in[0.1029964006\ldots,\ 0.2223924213\ldots],$$
or $[0.1029964006\ldots,0.1609640474\ldots]$ if $f(C_5)=\sqrt5$. At $x=3.29$, $y=7/3$ gives $\bar j=0.22239>0.103$, so “up to $+0.10300$” is definitely not an upper bound. **The correction is mathematically right.**

Related spot-checks (double precision, consistent with `theory_audit.md`): $\vartheta(C_7)=3.317667207394096$, $\vartheta(\overline{C_7})=2.1099162641747427$, product $7.000000000000002$, $\log_2\vartheta(C_7)=1.7301691779388877$, $\log_2\vartheta(\overline{C_7})=1.077185744118717$, $\log_2(7/6)=0.22239242133644802$; all match the quoted 10–16-digit values.

---

### 4.5 Added Candidate I — complement-reflection theta mixture (`theory_convex_corner.md` §2, `verify_convex_corner_candidates.py`)

Independently recomputed with standard-library `math`:

```text
theta7=3.317667207394096 theta7bar=2.1099162641747427 product=7.000000000000002
Delta=log2(theta7)-log2(theta7bar)=0.6529834338201708
tmax=(log2(theta7)-log2(3.2588407547461085))/Delta=0.03952676435871909
t=0.005: f(C7)=3.310167589743 f(C7bar)=2.114696555453 j=0.141941760049 jbar=0.080450661288
t=0.010: f(C7)=3.302684925047 f(C7bar)=2.119487677105 j=0.138676842880 jbar=0.083715578457
t=0.020: f(C7)=3.287770301321 f(C7bar)=2.129102509743 j=0.132147008541 jbar=0.090245412795
t=0.030: f(C7)=3.272923030674 f(C7bar)=2.138760959056 j=0.125617174203 jbar=0.096775247133
```

These match the JSON (`f_C7=3.302684925047452`, `f_C7bar=2.119487677105447`, `jump_C7=0.13867684287952992`, `jump_C7bar=0.08371557845691856`, `tmax=0.03952676435871909`) and the note table. $f_t(C_7)f_t(\overline{C_7})=7$; $f_t(C_5)=\sqrt5$; $f_t(P_6)=3^{1-t}2^t=2.987860673754<3$ at $t=0.01$; $f_t(\overline K_2)=2^{1-t}=1.986184990874<2$; $F_t(\overline K_2,u_2)=1-t=0.99\ne1=h(1/2)$. **PASS.**

The P3 failure at $\overline K_2=K_1\sqcup K_1$ and the perfect-$P_6$/$\alpha$ failure are exact, so the candidate is correctly **not spectral for any $t>0$**. The note is honest that it does not exhibit a direct P4 violation and that P4 is not needed. The $C_5$ calibration and scalar window claims hold; no issue found.

---

### 4.6 Added Candidate II — induced-perfect-subgraph saturation corner (`theory_convex_corner.md` §3)

Independent exact reasoning reproduces the script's radii without solving any LP: for a perfect induced $S$, $\mathrm{VP}(\overline{G[S]})$ is described by $x(I)\le1$ over independent sets $I$ of $G[S]$, so the largest $c$ with $c\mathbf1_S\in\mathrm{VP}(\overline{G[S]})$ is $1/\alpha(G[S])$. Hence for any graph $G$,
$$c_{\rm loc}(G)=\min_{\substack{\varnothing\ne S\subseteq V(G)\\G[S]\text{ perfect}}}\frac1{\alpha(G[S])}=\frac1{\alpha(G)},$$
because a maximum independent set of $G$ is perfect and every induced $\alpha(G[S])\le\alpha(G)$. Therefore for vertex-transitive $G$, $f_{\rm loc}(G)=1/c_{\rm loc}(G)=\alpha(G)$, giving
$$f_{\rm loc}(C_5)=2,\qquad f_{\rm loc}(C_7)=3,\qquad f_{\rm loc}(\overline{C_7})=2.$$
The JSON's `c_loc` values $0.5, 0.3333333333333333, 0.5$ and witness subsets $\{0,2\},\{0,2,4\},\{0,1\}$ are correct (each is an independent set of maximum size; verified).

C2 falsifier: $S_5=\{(0,0),(1,2),(2,4),(3,1),(4,3)\}$ = labels `[0,7,14,16,23]` in $C_5^2$ is independent (verified all 10 pairs), so an independent 5-set exists; $\alpha(C_5^2)=5$; a constant $1/4$ vector has mass $5/4>1$ on $S_5$, while membership in $C_{\rm loc}(C_5^2)$ would force mass $\le1$ (since $C_5^2[S_5]\cong\overline K_5$ is perfect and $\mathrm{VP}(K_5)$ is the simplex). Since $\frac12\mathbf1_5\in C_{\rm loc}(C_5)$ (verified from the same description), the tensor point $\frac14\mathbf1_{25}$ lies in $C_{\rm loc}(C_5)\otimes C_{\rm loc}(C_5)$ but not in $C_{\rm loc}(C_5^2)$. **PASS; not spectral.**

---

## 5. Captured decisive output (condensed)

### `bash checks/run_all.sh` — exit status `0`

`verify_rank_homotopy.py` (stdout; full JSON matches `results/rank_homotopy_results.json`):

```text
"representative": {"a": "2/5", "f_C5": 2.272727272727273, "f_C5sq_lower": 5.681818181818182,
  "f_C7": 3.28125, "f_C7_prod_C7bar_lower": 7.65625, "f_C7bar": 2.1875,
  "f_C7sq_lower": 11.238532110091743,
  "Gate2_C5_ge_sqrt5": true, "Gate3_C7_lt_theta": true, "Gate3_C7bar_gt_thetabar": true,
  "Gate3_product_ge_7": true, "submult_C5sq": false, "submult_C7_C7bar": false, "submult_C7sq": false}
"small_enumeration": min_at_V=true for H=C5 (ratio 11/25), C7 (16/35), barC7 (32/105)
"universal_C5sq_inequality": all six Fraction sample points true
"theta_controlled_repair": n=1,2 use the 0<=a<=1 formula; n=3 a=1.2037>1 f=33;
  n=6 a=2.9462>1 f>=1109; failure: f(C7^6)>=1109 > 1089=f(C7^3)^2 => submult_fails=true
VERDICT: constant-a homotopy REFUTED at Gate 1 for every a > 0.
The theta-controlled repair fails submultiplicativity on C7^3 x C7^3 (f(C7^6)>=1109 > 33^2).
```

`verify_combinatorial_candidates.py` (stdout):

```text
A_phi_OH_1: C5=2.0, C7=3.0, C7bar=2.3333333333333335
A_all_n_values: C5sq=25/4, C7sq=49/4, C7prodC7b=49/6
A_gates: Gate2_C5_ge_sqrt5=false, submult_C5sq=false, submult_C7sq=false, submult_C7prodC7b=false
B C5: 5.000000000 (15 maximal rectangles, 15 ones)
B C7: 7.000000000 (21 maximal rectangles, 21 ones)
B C7bar: 4.666666667 (49 maximal rectangles, 35 ones)
B C5sq: 25.000000000 (225 maximal rectangles, 225 ones)
B C7sq: 49.000000000 (441 maximal rectangles, 441 ones)
B C7prodC7b: 32.666666667 (1029 maximal rectangles, 735 ones)
B C7bar_sq: 21.777777778 (2401 maximal rectangles, 1225 ones)
B_gates: Gate2 true, Gate3_C7_lt_theta false (7 >> theta), submultiplicativity true
B_monotonicity_counterexample: phi_rect_P4=3.0, phi_rect_2K1=2.0
VERDICT A: fails Gate 2 and Gate 1; asymmetric only at n=1, collapses for n>=2.
VERDICT B: passes Gate 1-3 formal scales but f(C7)=7 >> theta; not spectral (monotonicity fails).
```

`verify_convex_corner_candidates.py` (stdout; full JSON matches `results/convex_corner_candidates_results.json`):

```text
candidate_I: t=0.01, tmax=0.03952676435871909, f_C5=2.23606797749979,
 f_C7=3.302684925047452, f_C7bar=2.119487677105447, f_P6=2.9878606737539686,
 f_Kbar2=1.9861849908740719, jump_C7=0.13867684287952992,
 jump_C7bar=0.08371557845691856,
 Gate2_C5=true, Gate3_C7_lt_theta=true, Gate3_C7bar_gt_thetabar=true,
 Gate3_product=true, Gate1_normalization_Kbar2=false, Gate1_validity_P6=false
candidate_II: c_loc C5=0.5, C7=0.3333333333333333, C7bar=0.5
candidate_II_C2_falsifier: independent_5_set=[[0,7,14,16,23]], mass_on_S=1.25>1
VERDICT I: scalar target passes; Gate 1 normalization/validity fails (Kbar2, P6).
VERDICT II: fails C5 calibration and C2 lower tensor inclusion on C5^2.
```

The final `run_all.sh` regenerated every result JSON byte-identically; SHA-256 before/after matched (§2).

---

## 6. Residuals / numerical caveats

- The two script outputs rely on HiGHS floating LP for non-integer values; all decisive inequalities (`25/(4+a)>...`, `490/(6+a)^2>...`, `49(6+a)>...`, odd-hole values, rectangle certificates) were rederived with exact `Fraction` arithmetic or exact dual/primal certificates. Float residuals are at most $1.2\times10^{-12}$ (see table in §4.3).
- The `phi_oh` $n=1$ value for $\overline{C_7}$ is `2.3333333333333335` (residual $4.4\times10^{-16}$ from $7/3$); all other A values exact floats.
- The third script's values are double-precision logs; the comparisons have large margins (`f_P6<3` by 0.01214, `f_Kbar2<2` by 0.01382), and P3 at $\overline K_2$ is exact ($1-t\ne1$ for $t>0$).
- `theta_controlled_repair`: $n=1,2$ use the valid $0\le a\le1$ closed form; $n=3,6$ are the exact $a\ge1$ branch $f=\alpha$ using the Lean-certified finite-power records $\alpha(C_7^3)=33$, $\alpha(C_7^6)\ge1109$ (see §4.1.4). The old $n=3,4$ extrapolations have been removed.

---

## 7. Post-correction verification addendum — all minor fixes verified

All items flagged in the pre-correction versions were fixed by the lead in the final revision. I re-read the final files and ran `bash checks/run_all.sh` once more on the final scripts: **exit `0`**, and all three result JSON hashes were unchanged before/after.

Verified in the final files:

1. **QSTAB equality / range restriction.** `rank_homotopy_lead.md` line 11 now says $\mathcal C_1(H)=\operatorname{QSTAB}(H)$ and $\mathcal C_a(H)=\operatorname{QSTAB}(H)$ for every $a\ge1$; §2/§3 restrict the closed formula to $0\le a\le1$ and use $f_a(G)=\alpha(G)$ for $a\ge1$. `README.md` §3.1 has the same corrected statements (line 144 now equality, not “containing”). The corrected piecewise Gate-1 proof is as verified in §4.1.3.
2. **Thresholds.** The final `rank_homotopy_lead.md` line 66 and `README.md` carry `21/vartheta7-6=0.3297487925...`, `14/vartheta(barC7)-6=0.6353344148...`, and `10/sqrt5-4=0.4721359550...`; the stale `0.3303`/`0.637` no longer appear.
3. **Theta-controlled repair.** Final note/README/script use: $n=1,2$ the valid $0\le a\le1$ formula; $n=3$ $a=1.2037>1$, $f=\alpha(C_7^3)=33$; $n=6$ $a=2.9462>1$, $f=\alpha(C_7^6)\ge1109>1089=33^2$. Both $\alpha$ values are Lean-certified records in `RESULTS.md` ($d=3$, $d=6$). The old $31.52<33$ statement is removed as a value and appears only as the explicitly labelled wrong extrapolation. The revised script/JSON contain the `failure` block; rerun exit `0`, byte-identical JSON.
4. **Spectral axiom list.** `theory_combinatorial.md` §1 now includes **exact strong-product multiplicativity** $\phi(G\boxtimes H)=\phi(G)\phi(H)$ in the definition of a Vrana spectral point, and explicitly notes that submultiplicativity + additivity + normalisation + monotonicity alone do not imply spectrality.
5. **Odd-hole convention.** `theory_combinatorial.md` §4.1 now defines $\mathcal O(G)$ as **induced** odd cycles (odd holes), matching the executable `phi_oh_small`; it notes that allowing all odd-cycle subgraphs gives the same values on the tested graphs because the displayed uniform feasible points satisfy the stronger constraints. `README.md` line 177 and the script docstring use the same convention. The $\overline{C_7}$ “no induced odd hole” argument is now valid under this definition; the value $7/3$ was in any case independently certified by uniform feasibility + fractional clique cover.
6. **`C7prodC7b=49/6`.** The final script comments label `A_formula` entries as analytically checked against the all-$n$ collapse theorem, not as LP output; the value is independently verified in §4.2.
7. **Script comment cleanup.** The stale “valid for every $a\ge0$” comment in `verify_rank_homotopy.py` is removed in the final revision; the remaining samples are all $a\le1$, matching the piecewise proof.

Final artefact hashes are in §2. No outstanding correction affects any PASS/FAIL verdict, the corridor, the odd-hole/rectangle values, the $0.103$ direction correction, or the conclusion that no candidate found here is a spectral point below $\vartheta(C_7)$.

**Task-5 conclusion:** all critical claims audited; the headline negative result is correct. The only mathematical errors found were the pre-revision $a>1$ extrapolation and the associated stale wording, both corrected and re-verified above. No candidate below $\vartheta(C_7)$ was found; no new spectral point is established.

---

## 8. Audit limitations

- I did not re-fetch external source texts; `notes/literature.md` quotations/URLs were treated as the verified-source ledger and only checked for consistent use. The audit can certify internal arithmetic and logic, not the external bibliographic claims beyond what those notes state.
- I did not re-run an independent SDP for the $\vartheta$ values or the entropy SDPs of `theory_audit.md`; the double/60-digit checks above confirm the quoted values and the $0.103$ direction, and the $\vartheta$-product identity is exact from the closed forms.
- I did not audit in detail the unexecuted mixture remarks in `theory_combinatorial.md` §4.3 (e.g. the $\beta\in(0.3647,0.5279)$ window) or the archive-search logs; they are not decisive to the verdict.
- The third script and `theory_convex_corner.md` were added while this audit was in progress (at 12:51, after the original task assignment). I audited them on the lead's later request; the audit of Candidate I/II is arithmetic/axiom-level and does not re-solve SDP convex-corner representations.
