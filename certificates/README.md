# Checked proofs for K(2,5,1) >= 34

The bound K(2,5,1) >= 34 says that no covering code of radius 1 with 33 words exists in
F_3^2 x F_2^5. (A 32-word code would extend to a 33-word one by adding any word, so ruling out
33 words also rules out 32.) The main argument in `paper/k251.tex` splits the problem into 32 block
distributions and shows each infeasible with Gurobi and CPLEX. Those solvers use floating-point
arithmetic, so their verdicts are strong evidence but not exact certificates.

This folder replaces the solver verdicts with **proofs that a separate program checks**:

1. Each of the 32 cases from `results/K251_M33_cplex.log` is written as a CNF formula
   (`cases.py`): one variable per word, a covering clause for every word's radius-1 ball, an exact
   codeword count in each of the 9 blocks (totalizer encoding from PySAT), and one codeword of the
   first non-empty block fixed at 00000. Fixing it is valid because translating every block by the
   same binary vector preserves both the block counts and the covering property.
2. CaDiCaL 3.0.1 decides each formula and writes an LRAT proof of unsatisfiability.
3. lrat-trim 0.2.0 checks every step of each proof independently of CaDiCaL.

## Result

All 32 cases are unsatisfiable, and **all 32 proofs were checked: 32 VERIFIED, 0 failed**
(`k251_m33_run.log`, 25 October 2026). Solving took 4.5 hours in total (1 minute to 74 minutes
per case). The proofs ranged from 0.3 GB to 6.2 GB (39 GB in all) and were deleted after checking;
the log records the SHA-256 of each CNF so the formulas can be regenerated and compared.

The log shows three runs because the job was stopped twice by a two-hour limit on background
work; it resumed at case 28 and then at case 31. No case was counted twice.

## Controls

- **Proof checker rejects a bad proof:** a deliberately corrupted LRAT proof was rejected by
  lrat-trim (exit code 1).
- **Encoding accepts a real code:** `control.py` takes a known 36-word K(2,5,1) code, builds the
  case formula for its own block distribution, and confirms the code satisfies it. The same code
  with one word removed is rejected.

## What this does and does not cover

The proofs certify that each of the 32 case formulas has no solution. That every 33-word code falls
into one of those 32 cases (up to the 72 symmetries of the 3x3 grid of blocks) is established
separately, by `src/verify_t2_distributions.py` and the brute-force enumeration described in the
main README. The CNF encoding itself is checked by the positive control above, not proved correct.

## Reproducing

```
pip install python-sat
# build CaDiCaL (github.com/arminbiere/cadical) and lrat-trim (github.com/arminbiere/lrat-trim)
python cases.py ../results/K251_M33_cplex.log <proof-directory> [start-case]
python control.py <36-word code file>
```

A case counts as verified only if CaDiCaL exits 20 (unsatisfiable) and lrat-trim exits 20 and
prints `s VERIFIED`. The scripts expect the `cadical` and `lrat-trim` builds in subfolders of the
working directory.
