# wave1/char7_probe — H22-026: char-7 7-integrality of the Step-1 O_idem(C7³) certificate (Round 4)

Continues Step 21 seat `char7_d1/` (`../../socratic_step21_breakthrough/char7_d1/README.md`).
See **ROUND4.md** for the full report. No commits.

```
H22-026-2  7-integrality of Step-1's O_idem(C7³) ≤ 35966/979 certificate     State: tested (unresolved)
Claim:  the Step-1 inequality O_idem(C7³) ≤ 35966/979 (⇔ H_f(C̄7^{*3}) ≥ 6853/734 = 9.33651)
        is a char-≠2 argument; if its LP/certificate weights are 7-integral then the same
        inequality holds over F7 -> H_f^{F7}(C̄7³) ≥ 9.33651 -> no n=3 char-7 rise (D1 closed at n=3).
Type: structural lemma / exact computation (certificate arithmetic).
Assumption broken: 'the only char-sensitive step of D1 is at char 2 (det B7=2)'; 7 is the
        ramified prime (ζ7=1) and had never been tested for the Step-1 bound.
Nearest prior: Socratic Steps 1-4 (git 8b9aea0, WORKING_STATE only) — matrix-Fourier rank
        inversion: O_idem(C7³) ≤ 35966/979; Step-3 inverse-box identity; Step 21 char7_d1
        (n=3 probe negative, circulant F7 filtration).
Why not sealed: no proof text or script of the Step-1 certificate survives anywhere in the record.
Path to Θ(C7): (i) 7-integral certificate => H_f^{F7}(C̄7³)≥9.33651 (still below ϑ̄³=9.39281);
        (ii) if also an all-n 7-adic bound of rate >2.1099 -> Ψ^{(7)}<ϑ -> Face-I point.
First test: recover the certificate; check its denominators. DONE: recovery fails.
Calibration: tube bound 28/3 is char-free (proved); C5 gate/n=1,2 H_f equal in every field;
        G27 minrank 7 all fields (record); W32.3 untouched (no spectral point produced).
Result / evidence: (a) certificate NOT recoverable (repo/git/transcripts/session stores all searched;
        8b9aea0 touched only WORKING_STATE.md); (b) recovered from git the char-≠2 inverse-box
        identity W_y=I−Σ_{Δ∈{0,−1}ⁿ}P_{y+Δ}, 2ⁿP_x=I−Σ_yσ(x−y)W_y and verified it exactly mod 7 and
        over Z on n=1,2,3 colouring families; (c) char-free proof of the tube bound 28/3;
        (d) explicit optimal H_f(C7)=7/2 rep and the 2×2-box reading (T=2×2 box sums; det B=4).
```

## Files
- `ROUND4.md` — the report.
- `r4_c7rep.py` — explicit optimal H_f(C7)=7/2 FracHaemersRep (band-Fourier, s=2,d=7), C_v algebra check.
- `r4_invbox_check.py` — inverse-box identity exact Z and mod 7 check on colouring families n=1,2,3.
- `results_r4.json` — numbers.
- old seat: `../../socratic_step21_breakthrough/char7_d1/` (covers `s1..s9` Step-21 probe).

## One-line result to lead
H22-026 UNRESOLVED: Step-1 certificate is not recoverable; but its tool (inverse-box identity) is
valid over F7 and the char-free floor 28/3 is now proved; the 36.75→36.73749 cut must be re-derived.