# char7_d1 — Char-7 D1 at n=3 (Seat char7-probe, Step 21)

**Verdict (short):** no positive char-7 signal at n=3. Nothing was found that makes
`H_f^{F7}(C̄7^{*3})` larger than the char-0 value, and the only char-7-specific effect we
could see goes in the *rise* direction only inside the (non-optimal) Z7^n-circulant ansatz,
where the Fourier diagonalisation collapses because zeta7 = 1. That ansatz is already
strictly suboptimal at n=1,2 in every field, so it does not move `H_f`. This is a negative
at n=3 and weak evidence only (as the brief warned).

Tags: [Proved] = exact argument/identity, [Numerical] = computed this seat, [Idea], [Refuted].

## 0. Files
- `s1_circulant_chars.py` — random F7 circulant ranks at n=3 (first probe).
- `s3_f0m_check.py` — F7 setup: F0 = {f: f=0 on B\{0}}, F0∩m, f(0) functional.
- `s4_filtration.py` — **main** F7 filtration probe (n=1,2,3): dims and sampled ranks.
- `s5_circ_n2_exact.py` — exact Q(zeta7) solution of the char-0 n=2 7-support circulant.
- `s6_reduce_n2.py`, `s2_filtration.py` — superseded / buggy first attempts; kept for the record.
- `s8_controls.py`, `s9_controls2.py` — char-0 n=1 support enumeration; F11 controls.
- `s7_localsearch.py` — local-search attempt, killed (not used).
- `results.json` — all numbers in one place.

## 1. What is being compared (state read off the record)

Object: `H_f^F(C̄7^{*3})`, the fractional Haemers number (alpha <= H_f <= clique-cover).
`μ^F(C̄7) = lim_n H_f^F(C̄7^{*n})^{1/n}`; the window for a char-7 rise is
`μ^(7) ∈ (ϑ̄, 7/Θ] = (2.109916, 2.148003]`, so at n=3 the comparison value is
`ϑ̄³ = 9.39281...`.

- `H_f^C(C̄7^{*3}) ≥ 6853/734 = 9.33651` [Step 1, matrix-Fourier rank inversion; lower bound].
- A general product ('tube-peeling') bound gives `H_f^F(C̄7^{*3}) ≥ (7/6)·2³ = 28/3 = 9.3333` in **every** field [record; characteristic-free].
- An upper bound in **every** field: fractional clique cover / fractional chromatic of C7³:
  `H_f^F(C̄7^{*3}) ≤ χ̄_f(C̄7^{*3}) = |V|/ω(C̄7^{*3}) = 343/α(C7³) = 343/33 = 10.3939`,
  using `α(C7³)=33` (record table; verified as the quoted number only). This is a 0/1
  integral construction (orbit of a 33-code) and is characteristic-free.
- So the honest n=3 bracket is **`[9.33651, 10.3939]`**, with the `ϑ̄³=9.39281` comparison
  threshold inside it. (Seat Ω's text calls `[9.3365,9.3929]` the 'open gap'; 9.3929 is the
  threshold `ϑ̄³`, not a proved upper bound. I found no construction in the record below 10.3939.)
- n=1: `H_f^F(C̄7)=7/3` over every field and division ring (Thm 34-T2.2) -> equal.
- n=2: `minrk_F(C̄7^{*2})=5` every field (Step 16); `H_f^C ∈ [14/3, 4.9]` from the record.
  (n=2 not repeated, as instructed.)
- Seat Ω says 'integer minrank at n=3 is already >=10'. I could not find that number in the
  record: r6_spectrum (Step 19) states the known n=3 minrank bounds as **>=8 and <=15**
  ('at least 8, at most 15'). Treat '>=10' as unsourced. We did not recompute it.

## 2. The one field-dependent ansatz: Z7^n-circulant fittings

Take a translation-invariant fitting: `M_{xy} = f(x-y)` with `f: Z7^n -> F`,
`f(d)=0` for `d ∈ B\{0}`, `B={-1,0,1}^n`, and `f(0) != 0`. Then
`rank(M) = #nonzero Fourier coefficients` in char 0 (and in any field containing zeta7).

**In char 7 the Fourier transform degenerates**: zeta7 = 1, `x^7-1=(x-1)^7`, and the group
algebra `F7[Z7^n]` is local with maximal ideal `m=(y_1,...,y_n)`, `y_i = x_i-1`, `m^7=0`.
There `rank(M_f) = 7^n - dim Ann(f)`, and `f` is a unit (rank full) iff its augmentation
`sum_d f(d) != 0`.

### 2.1 Char-0 circulant minimum at n=1,2 (reproduced)
- n=1: exhaustive support enumeration: min support **3** (35 supports) -> rank 3.
- n=2: record min **7** (6094 supports; e.g. `S={(0,0),(0,1),(0,2),(1,0),(2,3),(5,5),(6,1)}`).
  We re-solved that support exactly over Q(zeta7): `g(0)=1`, `g=0` on `B\{0}`; rank 7.
- n=3: **not computed** (support search too large); unknown old value.

### 2.2 F7 filtration `m^k`: ranks (this seat, `s4_filtration.py`)
For `F0 = {f: f(d)=0 on B\{0}}` (dim 7^n - |B\{0}|):

| n | dim F0 | dim(F0∩m^k), k=0..6 | min sampled F7 rank by k |
|---|---|---|---|
| 1 | 5 | 5,4,3,2,1 | 5,4,4,3,3 |
| 2 | 41 | 41,40,38,35,31,26,20 | 42,42,30,30,24,20,15 |
| 3 | 317 | 317,316,313,307,297,282,261 | 343,294,258,231,200,168,139 |

(20 random elements per cell, normalized f(0)=1; min over the sample. For n=2 k=0 the
 sample min 42 is a non-fitting f with f(0)=0; valid samples there gave 49.)

Reading: pushing `f` deep into `m^k` (vanishing jet at the collapsed Fourier point) does
lower the F7 circulant rank a lot. What we found:
- n=1: F7 circulant min = 3, equal to the char-0 value 3.
- n=2: F7 finds a rank-**15** circulant fitting; char 0 min is **7**. So the char-7
  circulant min is (at least) 7 -> not a drop. A rank *rise* (rigidity) in this ansatz.
- n=3: best found 139 (char-0 unknown).

No proof that 15 / 139 are minimal (sampling only); a local search over the `m^6` subspace
was started and killed at the lead's wrap-up call (no result).

### 2.3 F11 controls
`F11` is a generic prime (F11 itself has no zeta7; `x^7-1` has two cubics over F11).
Random F11 circulant ranks on Z7^2: 49 (all 6); on Z7^3: 340 (2) and 343 (4) -- no drop,
i.e. F11 behaves like a generic/full field. We did not run the F11 filtration analogue.

### 2.4 The char-0 n=2 7-support solution is 7-adically non-integral [Proved/Numerical]
Solving the support exactly over Q(zeta7) gives `c_i = P_i(zeta)/7`, all 7 coefficients with
`v_pi(c_i) = -4` (pi = 1-zeta7): the char-0 optimum *does* need 1/7 denominators — an
explicit 'p-necessity' instance at n=2. Yet at n=2 a full char-7 object exists anyway
(general minrank 5 in every field, via a 5-colouring), so a 7-adic obstruction in the
optimal construction does **not** lift to a value rise. This is the cleanest negative
mechanism data point this seat found.

## 3. Is a rank rise at 7 plausible from structure?
- The char-7 special phenomenon (`zeta7=1`) is real but only attacks Fourier/circulant
  constructions. Those are non-optimal at n=1,2 (circulant 3=3 at n=1; 7 vs general 5 at
  n=2), so the observed 'F7 circulant rigidity' does not reach `H_f`.
- The known n=3 lower bound (tube 28/3) is a product/submultiplicativity argument on rank
  inequalities, so it is characteristic-free and 7 cannot raise it. The only known
  improvement over it (Step 1's 6853/734, from 'matrix-level inversion of the box operator
  B on Z_q^2', det B7=2) has **no committed proof text** (the Socratic Step 1 scripts are
  not on disk; only the WORKING_STATE numbers survive). Whether that improvement is
  7-sensitive is therefore undecided.
- Against a rise: n=1 H_f equal in every field; n=2 minrank equal in every field; the
  n=3 upper construction (fractional clique cover of a 33-code) is 0/1 integral and char-free;
  the n=3 lower bound is char-free. A char-7 rise would need `H_f^{F7}` above the char-0
  value, i.e. a bound above what a char-free object attains; no candidate exists.
- For a rise one would have to show that every char-0 near-optimal fitting needs a 7-adic
  denominator. The one explicit char-0 optimum we can solve (n=2 circulant) *does* have
  v_pi = -4 coefficients, but char 7 still has an equal (indeed better, non-circulant)
  object. So the p-necessity mechanism is present but has no tooth here.

Confidence: this is a **negative at n=3 of weak evidential value** (as pre-registered in
ATTACK_PLAN 3.2). It does not kill D1; it records that the cheapest probe found no signal.

## 4. Exact next test
1. Recover (re-prove) the Step 1 inequality `O_idem(C7^{*3}) <= 35966/979` (equivalently
   `H_f^C(C̄7^{*3}) >= 6853/734`) and check its 7-adic integrality: are the coefficients of
   the certificate 7-integral (v_pi >= 0)? If yes, the same lower bound holds over F7 and
   `H_f^{F7} >= 9.3365` -> no n=3 rise from this bound. If not, rerun the same inequality
   over F7 (the box operator B has det 2, invertible in char 7).
2. If that degenerates: search for a char-7 n=3 fractional fitting (b-fold, value <10.3939).
   Any such construction is a *drop*; for a *rise* one needs a char-7 lower bound > a char-0
   upper bound below 10.3939 -- and no such char-0 upper bound exists today.
3. Optional small check: finish the local search for the exact F7 n=2 circulant minimum
   (15 currently; is it 15 or lower?), and the F11 filtration analogue; neither can move H_f.

## 5. Calibration quartet as applicable
- G1 / C5 gate: unaffected: n=1,2 values equal in every field; no new functional.
- G27: minrank 7 all fields (record); not used by this probe.
- W32.3: unchanged; the char-7 probe never produced a new spectral point.
- All numbers here are exact integer/rational linear algebra except the char-0 support SVD
  search (tolerance 1e-9) and the random sampling columns (labelled sampled).
