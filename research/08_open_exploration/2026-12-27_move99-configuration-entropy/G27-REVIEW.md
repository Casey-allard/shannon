# G27 · What averaging over classes can hide

[Gemini assignment](G27.md) via agy. The returned proposal used a subset $A$ of the Bernoulli-$u$ cube with mass approaching $\pi_3=(1-(1-u)^2)^2$. In class 1 it drew a report pattern conditioned on $A$ and implemented every bit deterministically by zeros or interiors. Class 2 used two variable positions. Class 3 was meant to supply most of the variance on redraw. Gemini explicitly identified conditioning on class 1 as a possible failure.

[The conditional walk](ACTIVE_WALK.md) resolves this point. For any one fixed position in a row,
$$
 \Pr(U_j=0\mid C=1)\ge 1-u/\Pr(A),
$$
bounded away from zero since $\pi_3>u$. In class 1 the redraw is the identity, so the singleton silence indicator attains ratio one. Repeating on independent rows with one distinct site each gives bounded loads and linear mass. The limit in (1) of ACTIVE_WALK is at most 0.976574. Thus this construction cannot model that constraint. We do not rely on the other claims about the random set or the unconditional norm.

**Consequence.** To challenge the conditional walk, randomize the evidence within class 1. [B86](HIDDEN_ENDPOINT.md) does this even when the decision itself has no error at any class 1 word.
