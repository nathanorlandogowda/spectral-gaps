"""Stronger search for s_{i,j}: local search over looped 0/1 matrices A (k <= K) with inner optimisation of part
weights x (gradient d lambda / d x_v = lambda * u_v^2 / x_v), vertex-split moves, restarts.
usage: python -I search2.py seed K minutes i j [init.json key]
Writes s2best_{i}{j}_seed.json whenever it improves."""
import sys, json, time, numpy as np
from scipy.optimize import minimize
seed, K, minutes, I, J = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed)

def spec(A, x):
    s = np.sqrt(np.maximum(x, 0)); ev, V = np.linalg.eigh(A * np.outer(s, s)); return ev, V

def val(A, x):
    ev = np.linalg.eigvalsh(A * np.outer(np.sqrt(np.maximum(x, 0)), np.sqrt(np.maximum(x, 0))))
    ev = np.concatenate([ev, np.zeros(I + J + 2)]); ev.sort(); return ev[::-1][I] - ev[J]

def opt_x(A, x, iters=300):
    """projected (sub)gradient ascent on the simplex in log coordinates, then Nelder-Mead polish."""
    k = len(x); z = np.log(np.maximum(x, 1e-9)); best = (val(A, x), x.copy()); step = 0.3
    for t in range(iters):
        x = np.exp(z - z.max()); x /= x.sum()
        ev, V = spec(A, x); k0 = len(ev)
        evp = np.concatenate([ev, np.zeros(I + J + 2)]); order = np.argsort(-evp)
        top = order[I]; bot = order[::-1][J]
        g = np.zeros(k)
        if top < k0: g += ev[top] * V[:, top] ** 2 / np.maximum(x, 1e-12)
        if bot < k0: g -= ev[bot] * V[:, bot] ** 2 / np.maximum(x, 1e-12)
        gz = x * (g - (x * g).sum())          # gradient wrt z (softmax)
        z = z + step * gz / (np.abs(gz).max() + 1e-12) * 0.2
        step *= 0.99
        f = val(A, x)
        if f > best[0]: best = (f, x.copy())
    return best

def polish(A, x):
    f = lambda z: -val(A, np.exp(z - z.max()) / np.exp(z - z.max()).sum())
    r = minimize(f, np.log(np.maximum(x, 1e-12)), method='Nelder-Mead',
                 options={'maxiter': 20000, 'xatol': 1e-11, 'fatol': 1e-14, 'adaptive': True})
    x = np.exp(r.x - r.x.max()); x /= x.sum(); return -r.fun, x

def rand_state():
    k = int(rng.integers(4, K + 1)); A = np.triu(rng.integers(0, 2, (k, k))); A = A + np.triu(A, 1).T
    return A, rng.dirichlet(np.ones(k))

def mutate(A, x):
    A = A.copy(); x = x.copy(); k = len(x); r = rng.random()
    if r < 0.55 or k >= K:
        for _ in range(int(rng.integers(1, 3))):
            a, b = rng.integers(0, k, 2); A[a, b] = A[b, a] = 1 - A[a, b]
    elif r < 0.85:                                      # split a vertex, perturb the copy's row
        v = int(rng.integers(0, k)); A = np.pad(A, ((0, 1), (0, 1))); A[k, :k] = A[v, :k]; A[:k, k] = A[:k, v]; A[k, k] = A[v, v]
        for _ in range(int(rng.integers(1, 3))):
            b = int(rng.integers(0, k + 1)); A[k, b] = A[b, k] = 1 - A[k, b]
        x = np.append(x, x[v] / 2); x[v] /= 2
    else:                                               # drop the lightest vertex
        if k > 4:
            v = int(np.argmin(x)); A = np.delete(np.delete(A, v, 0), v, 1); x = np.delete(x, v); x /= x.sum()
    return A, x

out = f"s2best_{I}{J}_{seed}.json"; gbest = -1; t0 = time.time()
init = None
if len(sys.argv) > 7:
    d = json.load(open(sys.argv[6]))[sys.argv[7]]; init = (np.array(d["A"], int), np.array(d["x"]))
while time.time() - t0 < minutes * 60:
    A, x = init if (init is not None and rng.random() < 0.5) else rand_state()
    f, x = opt_x(A, x)
    stall = 0
    while stall < 60 and time.time() - t0 < minutes * 60:
        A2, x2 = mutate(A, x); f2, x2 = opt_x(A2, x2, 150)
        if f2 > f + 1e-9:
            A, x, f = A2, x2, f2; stall = 0
        else: stall += 1
    if f > gbest - 0.002:
        fp, xp = polish(A, x)
        if fp > gbest:
            keep = xp > 1e-7; A = A[np.ix_(keep, keep)]; xp = xp[keep] / xp[keep].sum()
            gbest = fp; json.dump({"val": gbest, "A": A.tolist(), "x": xp.tolist()}, open(out, "w"))
            print(f"{time.time()-t0:7.0f}s ({I},{J}) k={len(xp)} best {gbest:.9f}", flush=True)
print("done", gbest)
