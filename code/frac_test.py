"""Does allowing fractional block densities (graphon values in [0,1]) beat the 0/1 optimum?
Projected supergradient ascent on (A in [0,1]^{k x k} symmetric, x in simplex), many random starts + from the 0/1 optimum,
with vertex splitting (k up to K). usage: python -I frac_test.py I J K seconds [init.json key]"""
import sys, json, time, numpy as np
I, J, K, secs = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
rng = np.random.default_rng(int(time.time()) % 100000)

def parts(A, x):
    s = np.sqrt(x); ev, V = np.linalg.eigh(A * np.outer(s, s))
    k = len(x); evp = np.concatenate([ev, np.zeros(I + J + 2)]); order = np.argsort(-evp, kind='stable')
    return ev, V, order[I], order[::-1][J], evp[order[I]] - evp[order[::-1][J]], s

def grads(A, x):
    ev, V, top, bot, f, s = parts(A, x); k = len(x)
    gA = np.zeros((k, k)); gx = np.zeros(k)
    for idx, sign in ((top, 1), (bot, -1)):
        if idx < k:
            v = V[:, idx] * s                      # D^1/2 v
            gA += sign * np.outer(v, v)
            gx += sign * ev[idx] * V[:, idx] ** 2 / np.maximum(x, 1e-12)
    return f, gA, gx

def ascend(A, x, iters=3000, lr=0.02):
    best = (parts(A, x)[4], A.copy(), x.copy())
    for t in range(iters):
        f, gA, gx = grads(A, x)
        A = np.clip(A + lr * gA / (np.abs(gA).max() + 1e-12), 0, 1); A = (A + A.T) / 2
        z = np.log(np.maximum(x, 1e-12)); gz = x * (gx - (x * gx).sum())
        z += lr * 5 * gz / (np.abs(gz).max() + 1e-12); x = np.exp(z - z.max()); x /= x.sum()
        lr *= 0.9995
        f = parts(A, x)[4]
        if f > best[0]: best = (f, A.copy(), x.copy())
    return best

t0 = time.time(); gbest = (-1, None, None)
init = None
if len(sys.argv) > 6:
    d = json.load(open(sys.argv[5])); d = d[sys.argv[6]] if sys.argv[6] != "-" else d
    init = (np.array(d["A"], float), np.array(d["x"]))
    f0 = parts(*init)[4]; print("init value", f0)
while time.time() - t0 < secs:
    if init is not None and rng.random() < 0.4:
        A, x = init[0].copy(), init[1].copy()
        A = np.clip(A + rng.normal(0, 0.05, A.shape), 0, 1); A = (A + A.T) / 2
    else:
        k = int(rng.integers(4, K + 1)); A = rng.random((k, k)); A = (A + A.T) / 2; x = rng.dirichlet(np.ones(k))
    f, A, x = ascend(A, x)
    if f > gbest[0]:
        gbest = (f, A, x); print(f"{time.time()-t0:6.0f}s best {f:.9f} k={len(x)} frac entries={(np.minimum(A,1-A)>1e-3).sum()}", flush=True)
        json.dump({"val": f, "A": A.tolist(), "x": x.tolist()}, open(f"frac_{I}{J}.json", "w"))
