import os, json, time
os.environ.setdefault('OMP_NUM_THREADS','8')
import numpy as np
from scipy.stats import norm
import cvxpy as cp

np.set_printoptions(precision=10, suppress=True)

def cycle_W(q, alpha):
    W = np.eye(q) * 1.0
    for x in range(q):
        W[x, (x+1)%q] += alpha
        W[x, (x-1)%q] += alpha
    return W

def dft_unitary(q):
    # U[x, xi] = exp(2 pi i xi x / q)/sqrt(q) ; columns are eigenvectors
    x = np.arange(q)[:,None]; xi = np.arange(q)[None,:]
    return np.exp(2j*np.pi*x*xi/q)/np.sqrt(q)

def eigen_split(q, alpha, n):
    W = cycle_W(q, alpha)
    w = np.linalg.eigvalsh(W)
    # order: mode k has eigenvalue 1+2 alpha cos(2 pi k/q); assign Fourier index k by direct evaluation
    lam = np.array([1 + 2*alpha*np.cos(2*np.pi*k/q) for k in range(q)])
    # For n=2, tensor eigenvalues
    # sign of negative modes: lam<0
    signs = np.sign(lam)
    negmodes = set(np.where(lam < -1e-14)[0].tolist())
    if n == 1:
        lams = lam
        w3 = np.array([1 if k in negmodes else 0 for k in range(q)])
    else:
        lams = np.kron(lam, lam)
        w3 = np.array([ (i in negmodes) + (j in negmodes) for i in range(q) for j in range(q)])
    return lam, lams, w3

def build_KL(q, alpha, n):
    lam, lams, w3 = eigen_split(q, alpha, n)
    m = q**n
    # unitary DFT on Z_q^n = kron of U_q (ordering consistent with kron indices)
    U = dft_unitary(q)
    if n == 1:
        Ufull = U
    else:
        Ufull = np.kron(U, U)
    lp = np.where(w3 % 2 == 0, np.maximum(lams, 0.0), 0.0)
    lm = np.where(w3 % 2 == 1, np.maximum(-lams, 0.0), 0.0)
    Kp = (Ufull * lp[None,:]) @ Ufull.conj().T
    Km = (Ufull * lm[None,:]) @ Ufull.conj().T
    Kp = np.real(Kp); Km = np.real(Km)
    return Kp, Km, lams, w3

def E_of_alpha(q, alpha, n):
    W = cycle_W(q, alpha)
    L = np.kron(W, W) if n==2 else W.copy()
    m = q**n
    p = cp.Variable(m, nonneg=True)
    prob = cp.Problem(cp.Minimize(cp.quad_form(p, cp.psd_wrap(L))), [cp.sum(p)==1])
    prob.solve(solver='CLARABEL', tol_gap_abs=1e-12, tol_feas=1e-12)
    return float(prob.value), p.value

if __name__ == '__main__':
    # sanity: eigenvalues and split
    for q in [5,7]:
        for alpha in [0.6, 0.8, 1.0]:
            for n in [1,2]:
                Kp, Km, lams, w3 = build_KL(q, alpha, n)
                W = cycle_W(q, alpha)
                L = np.kron(W,W) if n==2 else W
                err = np.max(np.abs(Kp - Km - L))
                print(f'q={q} alpha={alpha} n={n} rank K+={np.sum(np.linalg.eigvalsh(Kp)>1e-10)} rank K-={np.sum(np.linalg.eigvalsh(Km)>1e-10)} err={err:.2e} Kp00={Kp[0,0]:.6f} Km00={Km[0,0]:.6f}')

    # E values at alpha=1 and u1
    u1 = 1/(2*np.cos(np.pi/7))
    theta7 = 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
    print('u1', u1, 'theta', theta7)
    for q, alphas in [(7,[u1, 0.6,0.7,0.8,0.9,1.0]),(5,[0.5,0.6,0.7,0.8,0.9,1.0])]:
        for a in alphas:
            e1,_ = E_of_alpha(q, a, 1)
            e2,_ = E_of_alpha(q, a, 2)
            print(f'q={q} alpha={a:.6f} E1={e1:.9f} 1/E1={1/e1:.6f} E2={e2:.9f} 1/E2={1/e2:.6f} lograte={0.5*np.log(1/e2):.6f}')
