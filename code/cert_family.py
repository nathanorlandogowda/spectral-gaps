import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from family import full_matrix
from cert_table import cert
K = json.load(open("kkt_G.json"))
res = {}
for j in [1, 2, 3, 4, 5, 6]:
    p = np.array([float(z) for z in K[str(j)]["p"]]); M, w = full_matrix(p, j)
    ok1, lb1, n1, c1 = cert(M, w, 1, j, "s")
    ok2, lb2, n2, c2 = cert(1 - M, w, j + 1, 0, "s")
    ok3, lb3, n3, c3 = cert(M, w, 2, j + 2, "a")
    print(f"j={j} KKT val {float(K[str(j)]['val']):.9f} | s_(1,{j}) >= {float(lb1):.9f} {ok1} | s_({j+1},0) >= {float(lb2):.9f} {ok2} | alpha_(2,{j+2}) >= {float(lb3):.9f} {ok3}", flush=True)
    res[j] = {"s1j": [str(lb1), ok1], "sj10": [str(lb2), ok2], "alpha2j2": [str(lb3), ok3]}
json.dump(res, open("family_certificates.json", "w"), indent=1)
