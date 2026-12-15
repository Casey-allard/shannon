"""Z_m = sum_j C(m,j) a_j 322^(m-j) with a_j = best known lower bounds on alpha_w(Q^j)
(a_1=45, a_2=2089, a_3=94453 exact; a_j>=4 from products).  Z_m^(1/m) < 367.549380 for m<=15."""
import math
A = [1, 45, 2089, 94453]
for j in range(4, 400):
    A.append(max(A[i] * A[j - i] for i in range(1, j)))
def Z(m, n=322):
    return sum(math.comb(m, j) * A[j] * n ** (m - j) for j in range(m + 1))
