# LEDGER (Phase 75) - Pod E, solve-phase75

| ID | Item | Results | Status |
| :--- | :--- | :--- | :--- |
| N24 | NEW n24 record | n21 D7633⊕line rank8,piv[0,1,2,3,4,5,13,21],bad0/5764800,D22899,Rphi1.1131703946955591,R2 .7010905112053276,RJ .5174854656298393,Rfull−.41289227904561443,H−L2.3522770829637265,Ea8.303733947128269,target4.889758409657669,Cfull .011368986302899823,Z10.509473441956604; beats old1.1169961080013862 by.003825713306(~.3425%). | w2 validated; Rphi/Rfull record only |
| T1 | tradeoffs/flags | R2 worse old+.008127364751,RJ+.0000442201082,Ea+.173498965328,target+.102167052820 worse; Rfull better; H−L/Z same float round; NOT Pareto all; no≤0/negativeR2. w2 37/41 checks;4 failed pure Decimal tolerance artifacts(residuals1e−27,Z−1.312e−27,Cfull4.587e−30,Rphi diff7.856e−72); structural/hitting/D/stats PASS. | flagged |
| A1 | audit | w2 outputs final_summary/checks/logs present docs pending; w3 baseline+theory outputs present docs pending; w5 audit log only in progress/docs pending; w1 NO output/docs. | partial docs |

Verdict: NEW n24 Rphi record1.1131703946955591(D22899,rank8,bad0/5764800) from n21 D7633⊕line; beats old1.1169961080013862 by.003825713306; R2/RJ/Ea/target regress => Rphi/Rfull record only not Pareto all; w2 four failed checks pure Decimal tolerance; w1 missing,w2/w3/w5 docs pending; finite product not global proof; no all-n proof/no unconditional Theta; corridor unchanged; EOH out of scope.
