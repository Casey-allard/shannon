"""Exhaust the one-center control. Probability checks are numerical."""
from itertools import product, combinations
from math import cos, pi, log, prod, sqrt

q = cos(pi/7)
u = .5/q
s = 1+2*u
p = [(1+2*u*cos(6*pi*j/7))/7 for j in range(7)]
w = [1/s, u/s, 0, 0, 0, 0, u/s]
z = (1, 1, -1, -1, 2, 2, -2, -2, 3, 3, -3, -3, 0, 0)
law = {}
for bits in product((0,1), repeat=4):
    mass = prod(1-u if b else u for b in bits)
    first, second = all(bits[:2]), all(bits[2:])
    head = tuple(2*b*j for b,j in zip(bits,z[:4]))
    middle = tuple(j+j//2*first for j in z[4:8])
    for tail in product((0,) if first or second else (-1,1), repeat=4):
        end = tuple(j+j//3*b for j,b in zip(z[8:12],tail))
        prob = prod(u*u if b==1 else (1-u*u if b==-1 else 1) for b in tail)
        x = head+middle+end+(0,0)
        assert x not in law
        law[x] = mass*prob


def check(x,y):
    assert abs(x-y) < 1e-11, (x,y)


assert len(law)==151
check(sum(law.values()),1)
for x,y in combinations(law,2):
    assert any((a-b)%7 in (2,3,4,5) for a,b in zip(x,y))

marginals = []
for i,j in enumerate(z):
    m = [sum(r for x,r in law.items() if x[i]%7==a) for a in range(7)]
    for a in range(7):
        check(m[a],7*p[a]*w[(j-a)%7])
    marginals.append(m)
check(-sum(r*log(r) for r in law.values()),14*(2*u/s)*log(1/u))
check(sum(2*m[j]*m[j-1] for m in marginals for j in range(7)),
      14*(2*u/s)*(2*(1-u)/s))

# Each sign vector determines at most one word. Check every positive
# conditional completion, including the two fair bits at pitch zero.
right = []
for j,m in zip(z,marginals):
    left, r = m[(j-1)%7],m[(j+1)%7]
    right.append(r/(left+r) if left+r else .5)
signs = set()
total = 0
for x,mass in law.items():
    choices = []
    for i,(a,b) in enumerate(zip(x,z)):
        if a!=b:
            choices.append([(a-b,1.)])
        else:
            choices.append([(j,r) for j,r in ((1,right[i]),(-1,1-right[i])) if r])
    for choice in product(*choices):
        sign = tuple(j for j,r in choice)
        assert sign not in signs
        signs.add(sign)
        p_sign = mass*prod(r for j,r in choice)
        total += p_sign
        check(p_sign,prod(r if j==1 else 1-r for j,r in zip(sign,right)))
check(total,1)
print(len(law),'words,',len(signs),'positive sign completions, all checks passed')


def covered(support):
    covered_sites = set()
    for center in range(7):
        window = {(center+k)%7 for k in (-1,0,1)}
        if window <= support:
            covered_sites |= window
    return covered_sites == support


# Exact line test for a phase sequence after translation h(0)=0.
count = 0
survivors = set()
for tail in product(range(7), repeat=6):
    phase = (0,)+tail
    if any(len({(a+k*j)%7 for j,a in enumerate(phase)})<7 for k in (-1,1)):
        continue
    count += 1
    if all(covered({j for j,a in enumerate(phase) if (x-a)%7 not in (1,6)})
           for x in range(7)):
        survivors.add(phase)
assert count == 19
assert survivors == {tuple(k*j%7 for j in range(7)) for k in (0,2,-2)}
print(count,'pass the permutation test, slopes 0, 2 and -2 alone pass support')

# Check the five-note Gram certificate in direct coordinates.
d = 1/sqrt(2)
gram_vectors = {0:(-d,-d), 2:(1,0), 5:(0,1), 4:(-d,d), 3:(d,-d)}
B = [s*sum(w[j]*w[(i-j)%7] for j in range(7)) for i in range(7)]
for i,vi in gram_vectors.items():
    for j,vj in gram_vectors.items():
        if (i-j)%7 not in (1,6):
            entry = B[i-j]+sqrt(2)*B[2]*sum(x*y for x,y in zip(vi,vj))
            check(entry,(B[0]+sqrt(2)*B[2])*(i==j))
print('five-note comparison checked')
