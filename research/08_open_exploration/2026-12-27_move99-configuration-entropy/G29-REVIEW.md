# G29 · The single-group score can vanish

[Gemini's assignment](G29.md) supplied a valid counterexample to using the singleton redraw score alone. Here is a verification of its main construction. The [pair test](PAIR_ORIENTATION.md) still detects the prediction in any physical repetition with these tags observed outside the body.

Put $D=(0,0,1,v,v,1,0)/7$ and use $R$ from [TAGGED_GROUPS](TAGGED_GROUPS.md). Then $\Pi=R+D$ and $\delta=R-(1-u^2)D$. Hence in the expansion of $\Pi^{\otimes m}-\delta^{\otimes m}$ the measure with $D$ on $S$ and $R$ elsewhere has coefficient $1-(-(1-u^2))^{|S|}$. This is positive for nonempty $S$ and zero otherwise. Both factors preserve the ideal mark kernel. Sample this mixture, announce a uniform $J^*\in S$, and additionally announce each true zero independently with probability $t$. This is a kernel from the input by Bayes. The split of $R$ at zero preserves the mark kernel too. The announced position is always a true interior.

Given a report pattern with $K$ silences, $S$ is exchangeable among the silent sites and $J^*$ uniform on them. Conditional on any compatible $S$, the reporting sites are independent draws from $R$ conditioned to report, with zero probability $c=1/(1+2u)$ meaning the probability of the letter zero. Thus the additional announcements thin the reporting sites independently with probability $tc$, independently of $J^*$. On an original singleton, the fresh report has $K'=1+\mathrm{Bin}(m-1,2uv/(1+2u))$ silences. All announced zeros report on both draws. Consequently the mean log posterior ratio of the joint announcements is
$$
 \mathbb E\log K'+\mathbb E(K'-1)\log(1-tc).
$$
The term at $t=0$ is positive for $m>1$, and at $t=1$ the expression is negative for large $m$. Continuity gives a zero even with exact conditional thinning. This answers the single-group question. No other optional claims about the kernel are needed. The changed-position entropy calculation works independently of this score and of other information appended to the announcements.
