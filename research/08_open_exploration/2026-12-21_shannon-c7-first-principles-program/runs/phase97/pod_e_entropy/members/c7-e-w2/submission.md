# c7-e-w2 Phase97 FINAL submission

**Status:** FINALIZED. Corridor unchanged; no Theta claim; EOH out of scope.

**Independent extension.** Fresh F2+additive Pareto DP (`lib97.py`/`01_dp_extend.py`)
validated against Phase96 w1: n<=300 best R matches bit-for-bit (max|dR|=0,
max|dpmax|=1.1e-16); exact Decimal replay matches all 84 w1 receipts to
<2.1e-116. Extended to N=9999 (3333 records; frontier=1 for n>=282). All 3233
lengths n=303..9999 are strict new DP records, each below the additive-only
Phase96 closure baseline (min delta 8.3297e-5 at n=321; min relative gain
3.63e-6 at n=573). Tolerance (1e-13 vs 0) changes no best R up to N=3000;
minimum second-best candidate gap beyond300 is 7.43e-5 >> float error.

**New exact records (prefix):**
- n303 R=13.671244121418216718163855128708935267... R2=8.78937021332202816007... rank101 |D|=97904786306851538124966686982168465583445368818694194959
- n306 R=13.809737481384316765120693294023291500... R2=8.98235951215136799450... rank102 |D|=319363685433583472702611626386700092294072331757431147561
- n309 R=13.939699480057851850435243140252454208... R2=9.07459453658358645003... rank103 |D|=1174964023237181024229995104693829263219672721634173997011
- n321 R=14.491318482563229757178203168082062839... rank107 (add(n9,n312))
- n600 R=27.061922371273043167637233075671391785... rank200 (F2[n21,k=13](n579))
- n3000 R=135.235186474329160161830650491969687998... rank1000 (chain len129)
- n9999 R=450.726958034636180248871408369617650204... rank3333 |D| digits1851
All 3233 exact R/R2/pmax/rank/D-size/op-chain values are in
`outputs/03_new_records_all.json`; detailed first/sample records and full
metric receipts in `outputs/03_exact_records.json`.

**Asymptotics.** Exact fixed point identical for A=n21 and A=n12:
`p*=0.5260475418008435153238273859896598040768669968576175172599...`
(active k*=13 / 10). H_A(p)=p for p>=p*, contraction slope
lambda21=0.113332609257163180893..., lambda12=0.137172119833950295169...
below. Exact rates: gamma21=0.0450754588091453278950621047272677...,
gamma12=0.0464349845434798700080441366510306...; all atom rates >
gamma21 (best atom n21 .04509037191276758...). Infimum `inf R(n)/n=gamma21`
not attained; finite best at n=9996: R/n=0.04507549210015911656..., gap
3.3291e-8. Residue constants L_r=lim(R(n)-gamma n): r0 .0003327769738, r3
.01744540199, r6 .02209620483, r9 .01338010225, r12 .01664708579, r15
.01138270803, r18 .00881004689. Exact pmax contraction ratio=lambda21 per +21
step. Optimal tower is eventually period-21: F2[n21,k=13] chains on every
residue (one F2[n12,k=10] at n=2847) and add(n9,n-9) for n=6 mod21.

**Alternate cosets / multi-column.** Full n21/n12 spectra have exactly two
cosets below R_A(0) (codes 17003/100989; 686/1715 = +-t*); all others lose at
least .055886 (n21) / .048547 (n12), so alternate c=+-2,+-3 cosets are strictly
worse. Rank-1 search on nested n24..300 finds no non-coordinate functional
beating the best coordinate (held-out samples); genuine two-coordinate
exhaustive scan n45,n72 loses >=1.59e-4 (n21) / >=9.5e-4 (n12). Hmax effective
space on nested records =0.646..0.749; rank>=2 bound delta*H-loss*(1-H) is
<-0.019 (n21) / <-0.021 (n12), far below coordinate gains and negative; direct
random rank2 trials give gains -0.40..-0.54. No multi-column/rank>=2 candidate
improves any nested source. (Nested Hmax/rank1 evidence is sample-heuristic;
alternate-coset exclusion is exact from full spectra.)
