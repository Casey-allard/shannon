# c7-e-w1 submission (Phase98, resumed p98r-w1)

**Verdict: no rate strictly below gamma21=.04507545880914502 (target .04507545880914533). Best result is an exact tie gamma_A=gamma21 for outer A=n42new built with active inner coordinate j=13; the closure n42new (inner a=e10) is strictly worse by +4.138e-7.**

- **n42new structured spectrum (exact Fourier pushforward, all 7^7 t_D):** R42(0)=1.8934998254350366 (matches closure to 1.8e-14), min=1.8929044891751308 at t_D=(0,0,3,0,0,6,0), t_C=0; delta42=delta21=.000595336259905821 exactly; p*_42=p*=.5260475418008436; gamma42=.04507587262521353 (+4.138e-7, worse).
- **n24new full structured spectrum:** R0=1.0992368116137647=min (delta=0), p*_24=.4968534945908337; gamma24=.0458015338172402 (worse).
- **n3,n6 full spectra:** no coset below R0.
- **Alternative inner functional (n42new):** a=e13 gives exact tie gamma=.04507545880914502: R0=1.8935179381200178, delta=.0006628072716263755, p*_A=p*, p_a=.46642920129523735, p_t=.5797618105524005, p_t-p_a=lambda21; identity p*=p_a/(1-p_t+p_a). Other coordinates j=10/9/12/8/4/15 strictly worse (+4.138e-7/+3.527e-7/+1.599e-6/+2.607e-6/+3.154e-6/+6.838e-7).
- **Exhaustive rank1 full objective** for sources n3,n6,n9,n12 (d_eff<=7) and outer n21/n12: best is always original coordinate; no non-coordinate functional improves. n21 source d_eff=13 relies on Phase97 SA.
- **Additive products** of n21/n12 tie gamma21 exactly; other outer factors excluded by required-drop thresholds vs achievable drop <=.004147.
- **Multi-column/rank>=2:** no new positive (Phase97 bounds/search).

Files: `resume_scripts/`, `resume_outputs/` (07_summary.json, 01,03,05,06 json/logs), `README.md`, `submission.json`, `submission.md`. No Theta claim; recurrence-only; corridor unchanged.
