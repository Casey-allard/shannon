#!/usr/bin/env python3
"""Recompute the n=1 Delsarte LP optimum of C7 (support used in README Top B)."""
import math
from scipy.optimize import linprog

def main():
    # inner distribution a_0=1, a_1=0, a_2,a_3 >=0 (a_d = a_{-d}, so sum a_d = 1+2a2+2a3);
    # Fourier positivity: 1 + a2*2cos(4 pi k/7) + a3*2cos(6 pi k/7) >= 0 for k=1,2,3
    A = [[-2*math.cos(4*math.pi*k/7), -2*math.cos(6*math.pi*k/7)] for k in (1,2,3)]
    r = linprog([-2.0,-2.0], A_ub=A, b_ub=[1.0,1.0,1.0], bounds=[(0,None),(0,None)], method='highs')
    theta = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    opt = 1 - r.fun
    print('status', r.status, 'optimum', opt, 'theta', theta)
    print('a2,a3 =', r.x)
    print('Fourier values', [1 + r.x[0]*2*math.cos(4*math.pi*k/7) + r.x[1]*2*math.cos(6*math.pi*k/7) for k in (0,1,2,3)])
    assert abs(opt - theta) < 1e-9
    assert abs(1 + r.x[0]*2*math.cos(4*math.pi/7) + r.x[1]*2*math.cos(6*math.pi/7)) < 1e-9  # |fhat(1)|^2=0
    assert abs(1 + r.x[0]*2*math.cos(8*math.pi/7) + r.x[1]*2*math.cos(12*math.pi/7)) < 1e-9  # |fhat(2)|^2=0

if __name__ == '__main__':
    main()