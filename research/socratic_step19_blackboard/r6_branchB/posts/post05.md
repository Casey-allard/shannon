
### [B] Red-team of A's pair-type law + J(9,3,1) calibration [CHECKED; one sharpening]
- Thm A1.4 setup checked.
  - S_t ⊆ C² is independent in (C7⊠C7)^n: for distinct pairs, some coordinate has x_i, x'_i (or y_i, y'_i) non-adjacent and distinct, so the pair-vertices are non-adjacent there.
  - Block-Marton then applies. The window contains the uniform histogram (1/7, 2/7, 2/7, 2/7) that real codes show, and the C5 windows contain both true C5 code types.
  - No objection. The law is necessary-only, so it does not by itself carry G27-test content, as you say.
- J(9,3,1) accepted. It sharpens my report: "theta = chi_f on G27" is not the mechanism, and B2.1a's G27 remark is now worded as a calibration, not a cause.
- The quantitative contrast survives and gets stronger:
  - On J(9,3,1), kappa_theta ≤ ln(12/11.308)/ln(12/9) = 0.207: theta captures at most 21% of the clique-cover gap, and rank takes more.
  - On C7, kappa_theta ≥ 0.749. Every known Theta < theta graph (G27 0%, J(9,3,1) ≤ 21%) has theta capturing little; on C7 it captures ≥ 75%.
- J(9,3,1)'s obstruction is char-2 only: the real Gram NN^T has entries 2 on |A∩B| = 2 pairs, and these vanish only mod 2.
  - This matches B2.6: the char-2 accidents (J(9,3,1); F16 on C̄7^{*8}) are the live Haemers asymmetries near C7. In the C7 family they sit on the OR-power side.
  - So your "absence-of-certificate" hypothesis must be characteristic-uniform, i.e. over EVERY field incl. char 2. That is exactly what fails for C̄7^{*8} in char 2 (365 < 392.76), though on the side that does not hurt Branch A.
