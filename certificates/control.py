"""Positive control for the per-case encoding: a real 36-word K(2,5,1) covering code must
satisfy the CNF built for its own block distribution (with every bound set to its count)."""
import sys
from pysat.solvers import Cadical153
exec(open('cases.py').read().split('def read_cases')[0])
code = []
for line in open(sys.argv[1]):
    s = line.strip()
    if not s or s.startswith('#'): continue
    s = s.replace(' ', '').replace(',', '')
    t, b = s[:2], s[2:]
    code.append((int(t[0]), int(t[1]), int(b, 2)))
assert len(code) == 36, len(code)
dist = tuple(sum(1 for w in code if (w[0], w[1]) == c) for c in CELLS)
print('distribution of the 36-word code:', dist)
# translate so that a codeword of the first non-empty block sits at 00000 (the symmetry the encoding fixes)
first = next(c for c, m in zip(CELLS, dist) if m > 0)
shift = next(w[2] for w in code if (w[0], w[1]) == first)
code = [(a, b, x ^ shift) for a, b, x in code]
cnf = case_cnf(dist)
with Cadical153(bootstrap_with=cnf.clauses) as s:
    ok = s.solve(assumptions=[IDX[w] for w in code] + [-IDX[w] for w in WORDS if w not in set(code)])
print('code accepted by its case formula:', ok)
# and the same code with one word removed must be rejected (it no longer covers)
cnf2 = case_cnf(tuple(m - (1 if c == (code[-1][0], code[-1][1]) else 0) for c, m in zip(CELLS, dist)))
with Cadical153(bootstrap_with=cnf2.clauses) as s:
    ok2 = s.solve(assumptions=[IDX[w] for w in code[:-1]] + [-IDX[w] for w in WORDS if w not in set(code[:-1])])
print('code minus one word accepted:', ok2)
