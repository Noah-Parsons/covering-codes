"""Independent check of the K(1,8,1) case list at M = 76 (level 2), sharing no code with
exact_dist.py except for the comparison at the end.

1. Coefficients from Hamming distance alone for levels 0, 1, 2 (as in verify_t1_leaves.py).
2. All level-0 and level-1 distributions by direct enumeration; all level-2 distributions by the
   C program src/verify_k181_lvl2.c (built to ./verify_k181_lvl2 if absent).
3. Orbits under the 48 symmetries, compared with exact_dist's leaves and with the cases in
   results/leaves_K181_M76_*.log.
Usage: python src/verify_k181.py [M]   (default 76)
"""
import glob, itertools, os, re, subprocess, sys
import numpy as np
SRC = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(SRC)
sys.path.insert(0, SRC)
B, M = 8, int(sys.argv[1]) if len(sys.argv) > 1 else 76
W = np.array(list(itertools.product(range(3), *[range(2)] * B)))
ball = (W[:, None, :] != W[None, :, :]).sum(2) <= 1
A = {}
for L in (0, 1, 2):
    cell = W[:, 0] * (1 << L)
    for i in range(L): cell = cell + W[:, 1 + i] * (1 << (L - 1 - i))
    nc = 3 << L; mat = np.zeros((nc, nc), dtype=int)
    for c in range(nc):
        per = ball[cell == c].sum(0)
        for d in range(nc):
            vals = set(per[cell == d].tolist()); assert len(vals) == 1, (L, c, d, vals)
            mat[c, d] = vals.pop()
    A[L] = mat; print(f"level {L} coefficients (row 0): {mat[0].tolist()}")
l0s = [np.array([x, y, M - x - y]) for x in range(M + 1) for y in range(M + 1 - x)]
l0s = [l for l in l0s if l.max() <= 256 and np.all(A[0] @ l >= 256)]
l1s = []
for l in l0s:
    for s in itertools.product(*[range(int(t) + 1) for t in l]):
        v = np.array([s[0], l[0] - s[0], s[1], l[1] - s[1], s[2], l[2] - s[2]])
        if v.max() <= 128 and np.all(A[1] @ v >= 128): l1s.append(v)
exe = os.path.join(ROOT, "verify_k181_lvl2")
if not os.path.exists(exe):
    subprocess.run(["gcc", "-O2", "-o", exe, os.path.join(SRC, "verify_k181_lvl2.c")], check=True)
inp = "".join(" ".join(map(str, v)) + "\n" for v in l1s)
out = subprocess.run([exe], input=inp, capture_output=True, text=True, check=True).stdout
raw = [tuple(map(int, line.split())) for line in out.splitlines()]
for w in raw:   # recheck level 2 with the matrix from step 1
    assert np.all(A[2] @ np.array(w) >= 64) and max(w) <= 64 and sum(w) == M
print(f"distributions: level 0 {len(l0s)}, level 1 {len(l1s)}, level 2 {len(raw)}")
def images(d):
    for pi in itertools.permutations(range(3)):
        for swap in (False, True):
            for f1 in (0, 1):
                for f2 in (0, 1):
                    o = [0] * 12
                    for a in range(3):
                        for b1 in (0, 1):
                            for b2 in (0, 1):
                                c1, c2 = (b2, b1) if swap else (b1, b2)
                                o[pi[a] * 4 + 2 * (c1 ^ f1) + (c2 ^ f2)] = d[a * 4 + 2 * b1 + b2]
                    yield tuple(o)
classes = {min(images(d)) for d in raw}
print(f"classes under the 48 symmetries: {len(classes)}")
logged = {}
for f in glob.glob(os.path.join(ROOT, "results", f"leaves_K181_M{M}_*.log")):
    for line in open(f):
        m = re.match(r"\s+(\d+): \((.*?)\) -> infeasible", line)
        if m: logged[int(m[1])] = tuple(int(x) for x in m[2].split(","))
cases = {min(images(d)) for d in logged.values()}
print(f"logged infeasible cases: {len(logged)} ({len(cases)} classes); "
      f"classes not logged: {len(classes - cases)}; logged cases not found: {len(cases - classes)}")
try:
    import exact_dist as E
    dists = E.level0(B, M)
    for m in range(2):
        G = E.group_perms(m + 1); seen = {}
        for d in dists:
            for c in E.children(d, m, B, M): seen.setdefault(E.canonical(c, G), c)
        dists = list(seen.values())
    leaves = {min(images(tuple(int(t) for t in d))) for d in dists}
    print(f"exact_dist leaves: {len(dists)} ({len(leaves)} classes); match: {leaves == classes}")
except ImportError as e:
    print("exact_dist not compared:", e)
