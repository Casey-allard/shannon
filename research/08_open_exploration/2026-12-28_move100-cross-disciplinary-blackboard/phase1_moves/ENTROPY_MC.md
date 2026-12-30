# Monte Carlo with a known answer for conflicts

[Sampler](../checks/entropy_mc.py) · [Conditional lines](LINE_CONES.md)

A low conditional entropy can come from losing input diversity. Test
both quantities and count actual rivals. Ordinary independent draws
would usually miss every conflict here. This replaces the assumption
that observed error rates can stand in for the support condition.

## Open chain

For letters modulo seven put $f(j)=1-a\cos(6\pi j/7)$. Multiply a
unary f at every site and $f(y-x)f(x+y-1)$ on every consecutive x,y.
Normalize the resulting product. At strength one a typical interior
site participates in five waves. Every occupied line has at least
two possible letters by the degree bound. At strength zero the law
is uniform. The control uses independent copies of Casey's ten torus
squares from the drawing, specified by lower-left corners.

Sample X by backward normalization of the chain, then add independent
fair bits to obtain Y. Average $-\log_2 p(X)$ and
$\log_2(\sum_{w:\ Y-w\in\{0,1\}^n}p(w)/p(X))$, dividing by n.
These estimate input entropy and conditional entropy given Y. Only
two hidden letters are possible per output, so a two-state forward
recursion evaluates the latter mass.

For independent X and X' the confusability probability E includes
identical draws. Use a separate forward calculation tracking whether
the paths ever differed, isolating real rivals without subtraction.
For the Monte Carlo estimate use the 21 allowed pair states. Restrict
the product of the transitions to those states, giving substochastic
matrices L. At each step sample a successor j proportional to
$L_{ij}h_j$ where h is survival through the next eight transitions or
the remaining suffix if shorter. Initialize similarly. Multiply the
normalizers divided by the chosen hints, counting dead ends as zero.
The likelihood ratios cancel on each surviving path, proving an
unbiased estimate of E before taking logs. A zero hint only excludes
paths incapable of surviving. Compare the general method of
[Whiteley and Lee](https://arxiv.org/abs/1210.0220). Here a full
backward calculation on pairs also yields a deterministic reference.
This small chain is a calibration case where direct transfer is cheaper.

## Reproduction

Run the script with Python 3 and no arguments. It enumerates all
four-letter cases first, checks direct counts against both transfer
directions and full-lookahead sampling, and compares the entropy
estimates to enumeration. The following uses 64 letters and 4096
trajectories per model with seed 236 plus the model index. Entropies
are in bits per use, with one estimated standard error.

| Model | H(X)/n | H(X given Y)/n | E, simulation | E, transfer | Distinct confusable pair, transfer |
|---|---:|---:|---:|---:|---:|
| Ten squares | 1.660964 | 0 | 1e−32 | 1e−32 | 0 |
| Uniform | 2.807355 | 1 | 2.81505e−24 | 2.81505e−24 | 2.81505e−24 |
| a=0.5 | 2.51698 ± .00173 | .73269 ± .00155 | 9.36576e−24 | 9.36577e−24 | 9.36577e−24 |
| a=1 | 1.52677 ± .00213 | .08116 ± .00091 | 3.71508e−17 | 3.70471e−17 | 3.70471e−17 |

Identical printed masses in the last two columns are rounding.
At strength one the estimated relative standard error was 0.44%.
Seed 8733 gave 3.70846e−17. With --look 0 the torus proposal lost
all samples, correctly reported as unavailable. With one-step
lookahead it forces full matching pairs on every two-site block.

The strong wave loses input entropy and has many more conflicts than
uniform. Its effective inverse root 1.806085 is below even the
independent three-letter construction. This rules out the tested
parameter setting as a useful 64-site witness. It says nothing
universal about degree five, other phases or limiting rates.
