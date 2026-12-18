import numpy as np, cvxpy as cp
from graphs import cycle, strong
from th_face import th_problem, theta
A = strong(cycle(7), cycle(7))
th, xu = theta(A)
Y, x, cons = th_problem(A)
p = cp.Problem(cp.Maximize(x[0]), cons + [cp.sum(x) >= th - 1e-6])
p.solve(solver="CLARABEL")
xv = np.array(x.value).ravel()
print("theta", th, "theta(C7)^2", (7*np.cos(np.pi/7)/(1+np.cos(np.pi/7)))**2)
M = xv.reshape(7, 7)
np.set_printoptions(precision=4, suppress=True, linewidth=150)
print(M)
print("row sums", M.sum(1)); print("col sums", M.sum(0))
# minimal-support optimal point: iteratively reweighted l1 on face
w = np.ones(49)
for it in range(8):
    Y, x, cons = th_problem(A)
    p = cp.Problem(cp.Minimize(w @ x), cons + [cp.sum(x) >= th - 1e-7])
    p.solve(solver="CLARABEL")
    xv = np.array(x.value).ravel()
    w = 1.0 / (xv + 1e-3)
print("min-support point:"); print(xv.reshape(7, 7)); print("support size", int((xv > 1e-4).sum()))
