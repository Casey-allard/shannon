"""Exact square controls for the quiet-capacity and projected-partner theorems."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product


def rotate(row, shift):
    return ((row<<shift) | (row>>(7-shift))) & 127


def near(row):
    return row | rotate(row,1) | rotate(row,6)


def cube_guarded_square():
    # A quiet square at the two tested weights is exactly an ordinary square code
    # avoiding a single-axis distance-two difference (see VISIBLE_PARTNERS.md).
    rows=[s for s in range(128) if not s & (rotate(s,1) | rotate(s,2))]
    assert len(rows)==15
    @cache
    def finish(first, second, prev2, prev, left):
        if left==0:
            wrap_conflict=(prev2&first) | (prev&second) | (prev&near(first))
            return (-100,()) if wrap_conflict else (0,())
        best=(-100,())
        for s in rows:
            if s & (prev2 | near(prev)):
                continue
            size,suffix=finish(first,second,prev,s,left-1)
            best=max(best,(s.bit_count()+size,(s,)+suffix))
        return best

    best=(-100,())
    for first,second in product(rows,repeat=2):
        if second & near(first):
            continue
        size,tail=finish(first,second,first,second,5)
        best=max(best,(first.bit_count()+second.bit_count()+size,(first,second)+tail))
    assert best[0]==8
    return best[1]


def circular_distance(x,y):
    return min((x-y)%7,(y-x)%7)


def load_profile(y,code):
    count=Counter()
    for x in code:
        dist=[circular_distance(i,j) for i,j in zip(x,y,strict=True)]
        if max(dist)<=1:
            count[sum(dist)]+=1
    return tuple(count[k] for k in range(len(y)+1))


def main():
    a_upper=F(9,16)  # above the Lovasz value, below the positive root of a+a²=1
    assert 1-a_upper-2*a_upper**2+a_upper**3 < 0
    assert a_upper+a_upper**2<=1 and 2*a_upper**2<=1
    assert F(1,2)<a_upper and F(16,5)**3<33
    assert 7*F(10,3)**8<F(16,5)**10
    assert F(7)/(1+2*F(3,5))==F(35,11) and F(35,11)**3<33
    assert F(7)/(1+2*a_upper)==F(56,17)
    a_lower=F(11,20)
    assert 1-a_lower-2*a_lower**2+a_lower**3>0
    posterior_bound=F(35,16)*(1+2*a_upper**2)/(1+2*a_lower)**2
    assert F(81,100)-posterior_bound==F(59,806400)
    rows=cube_guarded_square()
    code=[(i,j) for i,row in enumerate(rows) for j in range(7) if row>>j&1]
    profiles=[load_profile(y,code) for y in product(range(7),repeat=2)]
    assert max(sum(n*a_upper**k for k,n in enumerate(p)) for p in profiles)==1
    slope=[(j,2*j%7) for j in range(7)]
    assert {load_profile(y,slope) for y in product(range(7),repeat=2)}=={
        (1,0,0),(0,1,0),(0,0,1),(0,1,1)}
    for axis in (0,1):
        raw=[u for u in range(7) if circular_distance(slope[0][1-axis],slope[u][1-axis])<=1]
        visible=[u for u in raw if all(circular_distance(x,y)<=2 for x,y in zip(slope[0],slope[u]))]
        assert set(raw)==({0,3,4} if axis==0 else {0,1,6})
        assert set(visible)==({0} if axis==0 else {0,1,6})
    print('Maximum quiet square size 8, physical row masks:',rows)
    print('Seven-word linear base: all Gram loads <=1; first- and second-axis partner projections checked.')
    print('Interior capacity Q(3/5)=35/11; rational test Q(9/16)=min(Theta,56/17).')
    print('Expected leading posterior mass at rate 16/5 is below (9/10)^n.')


if __name__=='__main__':
    main()
