"""Family G_j for s_{1,j}: parts A (looped, a), B (looped, b), P = K_{j+1} (unlooped, c each), Q = K_{j+1} (unlooped, d each),
perfect matching P-Q, A~P, B~Q, e~B, e~P.  Antisymmetric spectrum: -(c+d) (mult j), 0 (mult j).
Quotient on (A,B,P,Q,e). Objective lambda_2(quot) - max(sigma_min(quot), -(c+d)).  Also verifies against the full
blown-up weighted matrix."""
import numpy as np, sys
from scipy.optimize import minimize

def quot(p, j):
    a, b, c, d, e = p
    return np.array([[a, 0, (j+1)*c, 0, 0],
                     [0, b, 0, (j+1)*d, e],
                     [a, 0, j*c, d, e],
                     [0, b, c, j*d, 0],
                     [0, b, (j+1)*c, 0, 0]], float)

def obj(p, j):
    ev = np.sort(np.linalg.eigvals(quot(p, j)).real)[::-1]
    c, d = p[2], p[3]
    # full spectrum: quotient eigs + j copies of -(c+d) + zeros
    full = np.sort(np.concatenate([ev, [-(c+d)]*j, [0]*(j+3)]))[::-1]
    return full[1] - full[::-1][j]

def full_matrix(p, j):
    a, b, c, d, e = p; k = 2*(j+1) + 3
    names = ['A', 'B'] + [f'P{i}' for i in range(j+1)] + [f'Q{i}' for i in range(j+1)] + ['e']
    w = np.array([a, b] + [c]*(j+1) + [d]*(j+1) + [e]); M = np.zeros((k, k), int)
    idx = {n: i for i, n in enumerate(names)}
    def ed(u, v): M[idx[u], idx[v]] = M[idx[v], idx[u]] = 1
    ed('A', 'A'); ed('B', 'B')
    for i in range(j+1):
        ed('A', f'P{i}'); ed('B', f'Q{i}'); ed('e', f'P{i}'); ed(f'P{i}', f'Q{i}')
        for l in range(i+1, j+1): ed(f'P{i}', f'P{l}'); ed(f'Q{i}', f'Q{l}')
    ed('e', 'B')
    return M, w

def fullval(p, j):
    M, w = full_matrix(p, j); s = np.sqrt(w); ev = np.sort(np.linalg.eigvalsh(M*np.outer(s, s)))[::-1]
    ev = np.sort(np.concatenate([ev, np.zeros(j+3)]))[::-1]; return ev[1] - ev[::-1][j]

def best(j, starts=60, rng=np.random.default_rng(0)):
    bestv, bp = -1, None
    def f(z):
        p = np.exp(z)/np.exp(z).sum(); a, b, c, d, e = p
        tot = a + b + (j+1)*(c+d) + e; p = np.array([a, b, c, d, e])/tot
        return -obj(p, j)
    for s in range(starts):
        z0 = rng.normal(0, 1, 5)
        r = minimize(f, z0, method='Nelder-Mead', options={'maxiter': 20000, 'xatol': 1e-12, 'fatol': 1e-15})
        if -r.fun > bestv:
            bestv = -r.fun; p = np.exp(r.x)/np.exp(r.x).sum(); a, b, c, d, e = p; tot = a+b+(j+1)*(c+d)+e; bp = p/tot
    return bestv, bp

if __name__ == "__main__":
    for j in range(1, int(sys.argv[1]) + 1):
        v, p = best(j)
        conj = (j+2)/(2*j+3); ub = 0.5*np.sqrt((j+2)/(j+1))
        print(f"j={j:2d} family {v:.9f} full-check {fullval(p, j):.9f} conj {conj:.9f} UB {ub:.9f} "
              f"excess {v-conj:+.3e}  (a,b,c,d,e)={np.round(p,5)}", flush=True)
