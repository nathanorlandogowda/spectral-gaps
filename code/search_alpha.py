"""[alpha mode: objective lambda_I(W) + lambda_J(1-W), I,J >= 1]
Stronger search for s_{i,j}: local search over looped 0/1 matrices A (k <= K) with inner optimisation of part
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
    s = np.sqrt(np.maximum(x, 0)); S = np.outer(s, s)
    e1 = np.sort(np.concatenate([np.linalg.eigvalsh(A * S), np.zeros(I + J + 2)]))[::-1]
    e2 = np.sort(np.concatenate([np.linalg.eigvalsh((1 - A) * S), np.zeros(I + J + 2)]))[::-1]
    return e1[I - 1] + e2[J - 1]

def opt_x(A, x, iters=300):
    k = len(x); z = np.log(np.maximum(x, 1e-9)); f = val(A, x); step = 0.5
    for t in range(iters):
        z2 = z + rng.normal(0, step, k); x2 = np.exp(z2 - z2.max()); x2 /= x2.sum(); f2 = val(A, x2)
        if f2 > f: z, f = z2, f2
        else: step *= 0.985
        if step < 1e-4: step = 0.05
    x = np.exp(z - z.max()); x /= x.sum(); return f, x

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

out = f"alpha_{I}{J}_{seed}.json"; gbest = -1; t0 = time.time()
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
