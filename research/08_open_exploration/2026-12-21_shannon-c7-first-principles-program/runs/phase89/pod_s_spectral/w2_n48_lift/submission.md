# Phase 89 submission — NEW additive n48 record 2.186011801049 (n21⊕n18⊕n9Kopt)

**Worker:** c7-s-w2 (timeline solve-phase89).

## Verified record
Blockdiag K48 rows1–7 K21 padded27 zeros, rows8–13 K18 in cols21–38 padded zeros (cols0–20,39–47), rows14–16
K9opt padded39 zeros (exact rows in JSON). **rank16,
D=7721×2069×47=750,813,203, Z110.44903202719118.
Rphi=2.1860118010494647,R2=1.2673439294944202,RJ=.8749285470766146,
Rfull−.9588331092092888,Ea16.89823351797483,target9.950737822164012,
Cfull.00012441289655768355.** Improves old n48 2.1906430246775965 by
.0046312236281. (assignment expected2.18601180104486; our factors4.6e−12 float.)

## Factors own full MITM + full hitting0bad
n21 D7721 r7 hit823542: Rphi.9468978101682346,R2.6035790071970384,RJ
.41616886729194835,Rfull−.46817531913866617,Ea7.4952505068511135,target
4.4136727443008965,Cfull.019341592981391726,Z7.832192218161073.
n18 D2069 r6 hit117648: Rphi.8201487036631887,R2.5210083565050319,RJ
.37155022607157306,Rfull−.3661345472349442,Ea6.3598434241945165,target
3.745073971007466,Cfull.03408358381113028,Z5.836946568352741.
n9 Kopt D47 r3 hit342: K from Phase88 RESULTS new_records; own MITM Rphi
.41896528721804116,R2.142756565792...,Ea3.0431395869292004,target
1.7919911068556502,Cfull.18872433680952677,Z2.4159773526158603
(assignment .418965287216711;1.3e−12 float).

## Direct small-product validation
n18⊕n9 D97,243 direct Rphi1.2391139908852429,R2.6637649222933026 vs additive
1.2391139908812298 (diff4e−12). n21⊕n9 D362,887 direct Rphi
1.3658630973895125,R2.7463355730002048 vs additive1.3658630973862758
(diff3.2e−12). Equivalence n39⊕n9 and n30⊕n18 both2.1860118010494647,
D750,813,203,Z110.44903202719118.

## Hitting
Direct-sum theorem: factors fully hit0bad; any nonzero coefficient vector has
first nonzero block whose factor hits3/4; all7^16−1 nonzero/0bad. Full750M n48
enumeration not feasible; structural proof used. No D-slicing.

## Caveats
Metrics additive from factor evals/direct small products; n48 full enum not run;
all numeric double; no exact rational certificate; no global-min/all-n proof; no
finite-only Theta(C7) claim. Script total3.0s.

## Files
- `scripts/01_n48.py`
- `outputs/01_n48_lift.json`, `02_summary.json`, `run.log`
