# Move 107 Track 3 Execution Summary (`S3` Upper Adaptations & `S4` Heisenberg Towers)

- **Verifier:** `checks/check_track3_s3_heisenberg.py` (`PASS`, `-B -W error`, single-threaded Mac, zero `ortools`/`sympy`, `N <= 500` dense cap).
- **Part (3a) `S3` Upper Adaptations:**
  - Symmetry-broken `Cadical195` over $\mathbb{F}_7$ settles `C_7 K(2,1,0)` `UNSAT` (`8.89s`) and `K(1,2,0)` `P_diag == 0` `UNSAT` (`4.34s`); non-diagonal `Ref(Q) != Q` `CR_{0,2} <= 3` shows zero border-rank collapse over $\mathbb{R}/\mathbb{C}$ (`val_med_ratio >= 0.60`) and `0` $\mathbb{F}_7$ witnesses (`[OPEN]` formally).
  - Balanced $k=4$ `Lemma P2-1A.W` audited against `Thm CS41-Krein-All-k`; biorthogonal `(2,2)` frames blow up on $\overline{K_2}$ ($\cot^2(\theta/2)$ / $\cot(\theta/2)$), and Euclidean oblique frames fail $\overline{K_3}$ at $60^\circ$ (`2.871 < 3.0`) and $\overline{K_4}$ at $45^\circ$ (`2.000 < 4.0`) — **`refuted`**.
  - `CatZeroCone + ZY98 + Track M` autocorrelation hybrid collapses to `3.317667 = vartheta(C_7)` via `(r_Lov^{\otimes d}, h_iid)` (`CLARABEL`), while pointwise spectral root $\mathcal{F}^{-1}(\sqrt{\widehat{r_{\mathrm{Lov}}}})$ has negative entry `-0.0489` (`C_7`) / `-0.0544` (`C_5`).
  - `G0`-normalized `[P_u, P_v]` `ANTI` deformations (`eps_pair`, `eps_diag`, `eps_id`, `tr_bonus`) either collapse to $\vartheta(G)$ at `C_5 = sqrt(5)`, fail `G0`/`W32.3`, or fail `P_6 = 3.0` (`3.7336`) — **`refuted`** (leaving non-Connes-embeddable `MIP* = RE` `O_1^{vN}` `[OPEN]`).
- **Part (3b) `S4` Heisenberg / Degree-2,3 Cocycle Towers:**
  - New best known **`91v` IS in $Q_H^3$** (`4.4979^3`, beating Move 38's `84v`; lifts to `31,213` in $C_7^9$).
  - New **`1,029v` `S_unpin_K3` in $Q_H^8$** (`21 x K_{49}` via $K_3^6 \times Q_H^2$, `49` distinct 2-planes/component, `|S|/\alpha = 49 > 35`, `0/19,608` pinned-$h$ survivors).
  - `C_7^4` `108v` has unique `deg=4` vanishing hypersurface (`0` of `deg<=3`); `C_7^{4..6}` random/SA degree-2/3 cocycle searches match linear/product baselines (`98, 343, 1089`).
