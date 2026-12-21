# c7-v-w1 submission — exact calibration/verifier harness (Pod V)

**Worker:** c7-v-w1 (direct worker of c7-pod-v). **References:** tree
`tree-6be26c8968d658d3`, shared `task-51`. **Write scope:** only
`runs/phase0/pod_v_verify/c7-v-w1/` (self-contained; nothing written to
`harness/`, other pods, or protected paths; no git/installs/pycache).

**Status:** complete; selftest `ALL_EXACT_SELFTESTS_PASSED`; hashes verified
(`HASHES_AND_HYGIENE_OK`).

## Deliverables

* `shannon_calib/` — stdlib-only exact package: graphs, exact B&B,
  rational intervals, `Q(sqrt5)` / `Q(2cos(pi/7))` fields, exact PSD test,
  Sturm polynomial root certification, theta certificates, lawcheck.
* `certificates/theta_certificates.json` — exact field-encoded primal/dual/
  orthonormal certificates for C5, C7, G27, Schlafli.
* `scripts/` — `build_certificates.py`, `selftest.py`, `hash_manifest.py`,
  `check_hashes.py`, `run_all.sh` (all reproducible with the pinned
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`).
* `outputs/` — captured build/selftest logs, `selftest.json`, `hashes.json`,
  `check_hashes.txt`.
* `README.md` — exact facts, honest non-claims, full API and usage examples.

## Exact results

### C5
* $\alpha(C_5)=2$ (exact B&B + witness).
* $\vartheta(C_5)=\sqrt5$ **exactly** in $\mathbb{Q}(\sqrt5)$:
  * primal $X=\frac15 I+\frac{\sqrt5-1}{10}\overline A_{C_5}$,
    trace $1$, zero on edges, PSD, $\langle J,X\rangle=\sqrt5$;
  * dual $Y=\sqrt5 I+\frac{5-\sqrt5}{2}A_{C_5}-J\succeq0$;
  * orthonormal Gram $G=I+\frac{\sqrt5-1}{2}A_{C_5}\succeq0$, handle $c\propto\sum u_i$, bound $=\sqrt5$.
  All PSD/equality checks exact over $\mathbb{Q}(\sqrt5)$; PSD ranks 3/2/3.
* Rational bracket for $\sqrt5$ (256 bits, 50 digits):
  $2.2360679774997896964091736687312762354406183596115\ldots$

### C7
* $\alpha(C_7)=3$.
* $y=2\cos(\pi/7)$: minimal polynomial $y^3-y^2-2y+1$ (derived from
  $P_7(y)+2=y^7-7y^5+14y^3-7y+2=(y^3-y^2-2y+1)(y^4+y^3-4y^2-3y+2)$,
  exact factorisation; irreducible over $\mathbb{Q}$; unique root in $(1,2)$).
* $\vartheta(C_7)=\frac{7y}{2+y}=-1+6y-2y^2$ in $\mathbb{Q}(y)$;
  minimal polynomial $t^3+7t^2-49t+49$; unique root in $(3,4)$;
  Sturm root count 1; exact substitution identity
  $q(7y/(2+y))(2+y)^3=392(y^3-y^2-2y+1)$.
* 256-bit rational brackets from Sturm bisection, field enclosure, and
  interval evaluation of $7y/(2+y)$ all overlap:
  $3.3176672073940953927332082980723813714619310219967\ldots$
  (bracket width $\le 2^{-256}$, float width $\approx8.64\times10^{-78}$).
* Exact SDP primal/dual/orthonormal certificates in $\mathbb{Q}(y)$:
  primal circulant $X=\frac17 I+c_2A_2+c_3A_3$ (distance classes; exact
  $c_2,c_3\in\mathbb{Q}(y)$), dual $Y=tI+\frac{7}{2+y}A-J$, Gram
  $G=I+\frac1yA$; all exact PSD checks pass (ranks 3/4/5).
* $\vartheta(\overline{C_7})=\frac{7}{\vartheta(C_7)}=\frac{2+y}{y}
  =2.10991626417474238284438974201282096213\ldots<\sqrt5$ (exact brackets).
  W32.3 screen window uses these certified bounds.
* Corridor: imported lower $3.2588407547461085$ (prior C23 d=700 audit,
  not re-derived) $<$ certified upper bracket; gap $\ge0.058826452647986895$.

### G27 / Schläfli (corrects brief ambiguity)
* Repo convention: $G_{27}$ = 27-line intersection graph = $\mathrm{SRG}(27,10,1,5)$.
  Exact: $\alpha(G_{27})=6$ (witness $\{0,6,18,21,24,25\}$, 149 B&B nodes),
  $\omega=3$.
* Spectrum exact via $(A-10I)(A-I)(A+5I)=0$, $\operatorname{tr}A=0$,
  $\operatorname{tr}A^2=270$ → multiplicities $1,20,6$; exact
  $\operatorname{rank}_{\mathbb{Q}}(I-A)=7$ → Haemers bound
  $\Theta(G_{27})\le7$.
* $\vartheta(G_{27})=9$ **exactly** via rational primal/dual/orthonormal
  certificates ($X=\frac1{27}I+\frac1{54}\overline A$, $Y=9I+\frac95A-J$,
  $G=I+\frac15A$); PSD ranks 7/20/21.
* Therefore $6=\alpha(G_{27})\le\Theta(G_{27})\le7<9=\vartheta(G_{27})$.
* Complement Schläfli $=\mathrm{SRG}(27,16,10,8)$: $\alpha=3$, $\omega=6$,
  spectrum multiplicities $1,6,20$, $\vartheta=3$ exact rational → $\Theta=3$.
* Brief's "G27 theta=9/alpha=6" is right for G27; **no** $\alpha=3$ on G27
  (that is the Schläfli complement). The rational value $6$ is not
  $\vartheta(G_{27})$; $\vartheta(G_{27})=9$.

### Sanity / products
* $\alpha(C_5^{\boxtimes2})=5$ exactly; independent linear 5-code
  $\{(t,2t\bmod5)\}$ verified; diagonal $\{(t,t)\}$ is **not** independent.
  Exact Kronecker Gram tensor certifies $\vartheta(C_5^2)\le5$; with
  $\alpha=5$ gives $\vartheta(C_5^2)=5=\vartheta(C_5)^2$ and
  $\Theta(C_5)=\sqrt5$ exactly.
* Keyed-flat nonlinear code in $C_5^{\boxtimes4}$: size 25, zero conflicts
  (rate $\sqrt5$).
* $\alpha(C_7^{\boxtimes2})=10$ exactly (witness
  `[2,11,15,20,24,28,33,37,46,48]`, 1063 nodes; rate $\sqrt{10}\approx3.16228$).
  Exact Kronecker Gram tensor certifies $\vartheta(C_7^2)=\vartheta(C_7)^2$
  (upper bound exact; PSD rank 25).

## Harness API (summary)

* `graphs.library()`, `build_g27()`, `Graph` with `complement`, `relabel`,
  `strong_product`, `strong_power`, `tensor_product`, `or_product`,
  `verify_independent`, `verify_homomorphism_to`; `homomorphism_examples()`.
* `exact_search.max_independent_set(G)` / `max_clique(G)` (witness + stats).
* `fields.QRoot5`, `fields.QSeven`, `fields.is_psd_ordered`;
  `interval.Interval` with outward exact arithmetic and `True/False/None`
  comparison; `polynomial` Sturm/bisection root certification.
* `certificates.build_all_certificates()`, `verify_theta_certificate(cert)`,
  `verify_tensor_product_theta_certificate(cert, expected)`.
* `constants.sqrt5_fact`, `theta_c7_facts`, `g27_spectrum_facts`,
  `schlafli_facts`, `product_facts`, `core_graph_facts`, `rank_q`.
* `lawcheck.KnownTheta`, `lawcheck.LawChecker` with:
  `check_domain`, `check_normalization`, `check_homomorphism_monotonicity`,
  `check_edge_monotonicity`, `check_product_law`, `screen_upper_candidate`.
  Candidate values may be `Fraction/int/Interval/QRoot5/QSeven` (exact) or
  `float` (wrapped one-ulp, flagged approximate). Verdicts
  `PASS / FAIL / INCONCLUSIVE` with evidence; cached.
* `lawcheck.audit_claim(claim)` — finite-level-vs-all-n overclaim detector
  (schema and verdicts documented in README).

### Lawcheck self-test evidence
* $\vartheta$ (`KnownTheta`): domain PASS (exact, 52 checks), normalization
  PASS, strong-product submultiplicativity PASS (8 pairs), edge-monotonicity
  PASS, screen PASS (no violation; doesn't beat $\vartheta$).
* Homomorphism monotonicity is **not** a $\vartheta$ law: increasing FAILS at
  $C_7\to C_5$ (and $C_5\to K_3$, $C_6\to K_3$, $C_4\to K_2$); decreasing
  FAILS at $K_2\to C_5$. Documented in README; checker supports both
  directions configurable. $\omega$ is homomorphism-increasing and
  product-multiplicative (PASS).
* $\alpha$ passes normalization $F\ge\alpha$ but FAILS submultiplicativity at
  $C_5^2$ ($5>2^2$) and $C_7^2$ ($10>3^2$) — illustrates why $\alpha$ cannot
  be used as a multiplicative upper-bound functional.
* Synthetic bad candidate with $F(C_7)=3.30$, $F(\overline{C_7})=2.30$
  violates W32.3 window (flagged `VIOLATION`); candidate $F(C_7)=3.10$
  violates the certified lower corridor; non-relabel-invariant candidate
  caught `FAIL`; float-only candidate marked approximate and `INCONCLUSIVE`
  on relabelling.
* Overclaim detector: all 9 expected cases pass — finite upper overclaim
  flagged; finite lower with verified witness accepted only as finite lower
  bound ($10^{1/2}$ bracket); claiming the finite lower bound as the limit
  flagged; all-n upper accepted only with domain + normalization +
  submultiplicativity PASS; failed law rejected; finite-data-only all-n claim
  flagged overclaim; equality from finite data flagged.

## Reproduce

```bash
cd "<campaign_root>/runs/phase0/pod_v_verify/c7-v-w1"
bash scripts/run_all.sh
```

Expected final lines: build/selftest exit 0, `ALL_EXACT_SELFTESTS_PASSED`,
`HASHES_AND_HYGIENE_OK`. Exact SHA-256 of every script, certificate and
captured output is in `outputs/hashes.json` and mirrored in `submission.json`.
