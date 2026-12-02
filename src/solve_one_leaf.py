"""Solve one explicit leaf distribution with exactly the model in src/leaves_t1.py.

Used as the positive control for K(1,8,1): the leaf of a known 84-word code
(7 codewords in each of the 12 level-2 cells) must come back feasible.
Usage: python src/solve_one_leaf.py B M solver tlim d0,d1,...,d11
"""
import os, runpy, sys
import numpy as np
SRC = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SRC)
import exact_dist as E

B, M, solver, tlim = sys.argv[1:5]
target = np.array([int(v) for v in sys.argv[5].split(",")], dtype=np.int64)
# Replace the leaf enumeration with the single given distribution; the model is unchanged.
E.level0 = lambda b, m: [target]
E.children = lambda d, m, b, M_: [d]
E.canonical = lambda c, G: tuple(int(v) for v in c)
E.group_perms = lambda m: None
sys.argv = ["leaves_t1.py", B, M, "--leaf", "2", "--solver", solver, "--tlim", tlim]
runpy.run_path(os.path.join(SRC, "leaves_t1.py"), run_name="__main__")
