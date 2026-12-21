# LEDGER (Phase 11) — Pod E, task-100

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `refuted`, `proved`, `conditional`, `unproved`, `lab`, `open`, `negative`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-11 results | Status |
| :--- | :--- | :--- | :--- |
| R1 | **Gibbs-coupling binary target** `M_bin=Σp h_bin(p_x/m_n)−nΛln(1/s)>=c n` | **REFUTED for every c>0 (already c=0) at exact UNIFORM global minimizers at s=u1, n>=2**: p=1/7^n∈P_n, W^{⊗n}p=θ^{-n}1, m=θ^{-n}, r=θ^n/7^n, Λ=2u1/(1+2u1)=.5260475418. M_bin: n1 +.382019891; n2 −.086832451(c−.043416226); n3 −.590250355(c−.196750118); n4 −1.039214211(c−.259803553); n5 −1.435940525; n6 −1.796570127; n7 −2.134953004; n8 −2.460406511; c→−.3097697262. Also exact global K^perp n4 −.40453350, n5 −.97400924; H×H n6 −.21307754; p1^4 n4 −.022906638. h1 fails H n3 −.23090754,p2 −.017538,p3 −.090280,S62 −.042060,p* −.018661. Binary h intended; both fail uniform global | **refuted every c>0** |
| R2 | **Vertex-restricted target** | Also FALSE: H face vertex T49 and H^{⊗m} global vertices give M_bin m1 n3 +.117456; m2 n6 −.2130775; m3 n9 −.671861; m4 n12 −1.182279; m5 n15 −1.711047 →−∞. So even vertices-only version fails | **refuted** |
| R3 | **Not refutation of true gap/TRMI** | Uniform H−L=n ln(7/θ), n3 2.239944784, grows .746648n; M_bin only weak binary lower bound on H(Y|X). No global counterexample to true entropy/collision/PZ floors or weak TRMI found; no weak-TRMI proof; no solution | **true floor open/unrefuted** |
| P1 | **Cap-aware row bound φ_s (w1,w3; lead)** | Each row K_x diag r, offdiag K_xy=r_yW_xy≤s (a≥1); s>1/2. Min entropy with diag r and other atoms≤s: φ_s(r)=h_bin(r) if r≥1−s else −rlnr−slns−(1−r−s)ln(1−r−s). PROVED H(Y|X)≥Σpφ_s(r)≥Σp h_bin(r). But insufficient: uniform u1 r→0 ⇒φ→h_bin(s)=.687 bounded while target linear n*.3097697. Ψ=Σφ−target: n1 +.382020,n2 +.376014,n3 +.002639,n4 −.394651,n5 −.768574,n6 −1.118733,n7 −1.452226,n8 −1.775378; H×H n6 −.213078. So Σφ≥target+cn FALSE on global minimizers too. Repairs p1^4 +.290171,H⊗p1² +.061524,H⊗p2 +.053406,uniform n2 +.376014,n3 +.002639; window candidates H .117456,H_s.6 .149966,S62 .274159,S65 .277468,p* .267864,n2S20 .285856,p1⊗p2 .334283,p2⊗p2 .331774 | **proved row bound; target still refuted** |
| E1 | **Exact slack** | M_bin=H−L−Δ with Δ=Σp(1−r_x)H(w_x)≥0; binary/cap merge drops offdiag row entropy. Actual H(Y|X)−Σp h_bin(r): H n3 .176579; uniform n2 1.580128; uniform n3 2.830194; H×H n6 .801146; p* .287269; S62 .171199. Uniform u1 H(Y|X)=n*1.056418, Σpφ bounded, H−L=n*.746648>0. H×H H−L=.588069,M=−.213078,Δ=.801147. A proof must use full row entropy H(K_x)/offdiag compatible-neighbor structure (multiplicity C(n,a)2^a, weights r_y s^a, KKT/coverage/support), not only diag r_x or cap s | **exact explanation/obstruction** |
| M1 | **Positive margins / sparse points** | M_bin positive: H n3 .11745586(c.039151954); Hdef .149966/.049989; S62 .247836/.082612; S65 .243936/.081312; p* .201101/.067034; n2S20 .249466/.124733; p1 .242940; p2 .263733; p1⊗p2 .197735; p2⊗p2 .227417; n4 p1⊗H .033585 c.008396 tightest positive. 36 rows 29 positive/7 nonpositive; min positive c .013957156 at p1²⊗p2 n4,u1; next p2⊗p2 .031352168; H .039151954; p1³ .046665622. Quadratic h_bin≥4ln2 t(1−t) verified; M_quad positive sparse H n3 .076345,n4 p1⊗H .009535, negative uniform/H×H −.215436. Not a uniform proof | **lab/positive margins** |
| A1 | **Audit (w5)** | Phase-11 PTC harness report 7 PASS (final count in w5 README/report); independently verified uniform refutation, φ_s failure, positive margins, true H−L positive/unrefuted | **audit** |

## Verdict

- **Stated Gibbs-coupling target is REFUTED for every c>0 at exact uniform global
  minimizers at u1 n≥2, and also on vertex family H^{⊗m} m≥2.** Cap-aware φ_s
  improves row entropy but still fails uniform n≥4 and H×H. Drop these as
  uniform targets.
- **True entropy gap H−L_n≥c n, weak TRMI(beta>0), collision/PZ/H floors remain
  open and unrefuted; no proof, no certified-global counterexample, no solution.**
  Need full off-diagonal row entropy H(K_x), not diagonal-only bounds.
- Corridor unchanged; all Theta statements conditional/unproved; EOH out of scope.
