# c7-e-w5 Phase97 FINAL — independent PTC audit **PASS** (69/69)

**Generated:** 2026-12-22T13:47:11Z. Pinned python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no Theta claim; EOH out of scope.

## Verdict: PASS

| Audit | Result |
|---|---|
| recurrence/Phase96 closure (01) | PASS 16/16; all 100 best R reproduced (max 8.9e-14); all 84 exact prefixes; exact Z(s) constancy n12/n21 all syndromes |
| extension N=10000 (02) | PASS 6/6; matches w1/w2 float rows 3333 (max dR 3.64e-12); 3233/3233 strict below both additive baselines; exact R/rank/D; all states R>=gamma·n, p<=p* |
| w1 poll (03) | PASS 10/10; extension, baselines, p*/rho, frontier (eps=1e-13), top roots near-ties explained |
| w1 recipes exact (04) | PASS 8/8; 3233 recipes lengths/rank/R/pmax; 462 residue-12 valid lower records; D/hitting checked |
| w2/w3 poll (05) | PASS 23/23; w2 float/asymptotics/exact valid; w3 01,02,03,04 PASS; 05 FAIL explained by D tie convention |
| exact Q(u) proof (06) | PASS 6/6; p*(n21)=p*(n12) exactly; lambda21/lambda12; n9 coord 4/5 exact tie |

## Key exact facts

- p* = `0.52604754180084351532382738598965980407686699685761751725992…` (same for A=n21,n12, proved exactly in Q(u)).
- lambda21 = 0.1133326092571631808933715542830648465948421588559…; lambda12 = 0.1371721198339502951693860670703722651816765443587….
- gamma21 = 0.0450754588091453278950621047272676807100671097336…; gamma12 = 0.0464349845434798700080441366510306147906549274857…; all atom rates > gamma21.
- 3233/3233 new strict records n=303..9999 below both additive baselines; min delta 8.3297358687e-5 at n321 (pod-lead's n303 claim corrected); max 0.0109816401355 at n9903.
- min R/n at n9996 = 0.045075492100159116564…; tail R(n)-R(n-21)=0.946584634992051885796… for all n>=303; rank=n/3 for every record.
- New record examples: n303 R=13.671244121418216718163855128708935267… rank101 D=97904786306851538124966686982168465583445368818694194959; n9999 R=450.726958034636180248871408369617650204… rank3333 (D 1849 digits).

## Minor corrections/findings

- w1 exact strings have ~115-120 accurate tail digits (120-digit tokens); strict-lower claims unaffected, independent Decimal230/270 values given.
- w2 exact records for 121 residue-12 lengths 306..2826 sit <=3.9e-16 above w1's valid lower recipe; none below w1.
- D is non-unique at pmax ties: n9 coords 4/5 exact tie → n30 D 355135 vs 355543; and at fixed-point saturation n>=6057. w3's 05 failure (w1_all_D) is this convention artifact, not a math error.
- w1 recipes are never worse than independent float-DP trees; for all 462 n=12 mod21 (306..9987) w1 recipe is lower by 3.45e-16..3.90e-16.

## Files

`README.md`, `submission.md`, `submission.json`, `scripts/01..07_*.py` + audit libs, `outputs/ptc_phase97_*.json` + logs.

**Conclusion:** Phase97 extension and fixed-point/asymptotic claims PASS independent audit; no lower candidate beyond the single-column F2+additive closure; corridor unchanged.
