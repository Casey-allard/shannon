# r13 — Do real codes "rotate toward closure" along the rational face directions? (lead, 2026-12-16)

Prompted by the owner's picture: free "tangent" rotations of quantum digits, binarised by |·|. In exact terms:
- the free rotations are the excess optimal face of ϑ(C₇ⁿ) (Stage 26: frequencies with ≥ 2 nonzero coordinates and some ±3);
- its rational part is the frequencies with one coordinate in each distance class (Lemma C1, r8);
- binary codes are the |cos| ∈ {0, 1} case of the Lovász umbrella.

**Measurement** (`verify/v_r13_face_rotation.py`, exact FFT, all 1,016 orbit reps of the 33-codes of C₇³, weighted by orbit size). Share of each code's nonzero Fourier energy, against the uniform-frequency baseline:

| Class | Frequencies | Baseline | Codes | Min–max | Ratio |
|---|---|---|---|---|---|
| off face: no ±3 (R) | 124 | 0.3626 | 0.0677 | 0.056–0.086 | 0.19 |
| off face: single ±3 | 6 | 0.0175 | 0.0080 | 0.001–0.017 | 0.46 |
| face, irrational | 164 | 0.4795 | 0.7793 | 0.673–0.830 | 1.63 |
| face, rational (V^Gal) | 48 | 0.1404 | 0.1450 | 0.089–0.256 | 1.03 |

**Reading [NUMERICAL].**
- Optimal codes put 92.4% of their nonzero energy on the Lovász face, against 62% at random.
- That concentration is **entirely in the irrational face directions** (1.63×). The rational triple directions are used at exactly the chance rate on average (1.03×), with a wide spread between orbits (0.6× to 1.8×).
- So, at n = 3, maximum codes do **not** approach the optimal face preferentially along the directions a rational object could follow exactly. The owner's "rotation toward closure" hypothesis, in its rational-triple form, is not supported at n = 3.

**Consistency.** These are the same code spectra as r8 §7.7 (code-average class shares 0.7043 irrational face and 0.1311 rational there, normalised including the zero frequency). This table normalises over nonzero frequencies and adds the baseline.

**Open.** The orbits at the top of the rational share (up to 0.256, 1.8×) were not singled out. Whether the rational share grows with n can't be measured beyond n = 3 without complete code lists.
