"""K(2,5,1) >= 34, case by case, with checkable proofs.

Following Noah Parsons's covering-codes repository (src/split_t2.py): split F_3^2 x F_2^5 into the
3x3 grid of blocks given by the ternary coordinates. Any 33-word covering code of radius 1 has a
block distribution that, up to the 72 symmetries of the grid, is one of 32 cases listed in
results/K251_M33_cplex.log. Each case is written here as a CNF formula (covering clauses plus an
exact count of codewords in each block) and passed to CaDiCaL, which writes an LRAT proof of
unsatisfiability; lrat-trim then checks every proof.

Symmetry used inside a case: translating all blocks by the same binary vector preserves the block
counts and the covering property, so one codeword of the first non-empty block can be fixed at
00000."""
import ast, itertools, re, subprocess, sys, time
from pysat.card import CardEnc, EncType
from pysat.formula import CNF

B = 5
CELLS = [(a, b) for a in range(3) for b in range(3)]
WORDS = [(a, b, x) for (a, b) in CELLS for x in range(1 << B)]
IDX = {w: i + 1 for i, w in enumerate(WORDS)}

def ball(w):
    a, b, x = w
    out = [w] + [(a, b, x ^ (1 << k)) for k in range(B)]
    out += [(a2, b, x) for a2 in range(3) if a2 != a] + [(a, b2, x) for b2 in range(3) if b2 != b]
    return out

def case_cnf(dist):
    cnf = CNF()
    for w in WORDS:
        cnf.append([IDX[u] for u in ball(w)])
    top = len(WORDS)
    for c, m in zip(CELLS, dist):
        lits = [IDX[(c[0], c[1], x)] for x in range(1 << B)]
        enc = CardEnc.equals(lits=lits, bound=m, top_id=top, encoding=EncType.totalizer)
        cnf.extend(enc.clauses); top = max(top, enc.nv)
    first = next(c for c, m in zip(CELLS, dist) if m > 0)
    cnf.append([IDX[(first[0], first[1], 0)]])
    return cnf

def read_cases(log):
    seen, out = set(), []
    for line in open(log):
        m = re.match(r"\s*\d+: (\([\d, ]+\)) ->", line)
        if m:
            d = ast.literal_eval(m.group(1))
            if d not in seen: seen.add(d); out.append(d)
    return out

if __name__ == "__main__":
    log, outdir = sys.argv[1], sys.argv[2]
    cases = read_cases(log)
    assert all(sum(d) == 33 for d in cases), "every case should total 33 words"
    start = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    print(f"{len(cases)} cases" + (f", resuming at case {start}" if start else ""))
    for i, d in enumerate(cases):
        if i < start: continue
        cnf = case_cnf(d); f = f"{outdir}/case{i:02d}.cnf"; p = f"{outdir}/case{i:02d}.lrat"
        cnf.to_file(f)
        t0 = time.time()
        r = subprocess.run(["cadical/build/cadical", "-q", "--lrat=true", "--binary=false", f, p], capture_output=True, text=True)
        t1 = time.time()
        import os, hashlib
        size = os.path.getsize(p) if os.path.exists(p) else 0
        c = subprocess.run(["lrat-trim/lrat-trim", "--no-binary", f, p], capture_output=True, text=True) if r.returncode == 20 else None
        t2 = time.time()
        ok = c is not None and c.returncode == 20 and "s VERIFIED" in (c.stdout + c.stderr)
        sha = hashlib.sha256(open(f, "rb").read()).hexdigest()[:16]
        print(f"case {i:2d} {d}: {'UNSAT' if r.returncode == 20 else 'SAT' if r.returncode == 10 else '?'} in {t1 - t0:.1f} s; "
              f"proof {size / 1e6:.0f} MB, check {'VERIFIED' if ok else 'FAILED' if c else 'not run'} in {t2 - t1:.1f} s; cnf sha256 {sha}", flush=True)
        if os.path.exists(p): os.remove(p)
