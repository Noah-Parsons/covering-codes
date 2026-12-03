"""Pilot: the energy used to settle covering-code cases on a Raspberry Pi 5, read from its PMIC.

The Raspberry Pi 5's power-management chip reports the voltage and current of each of its
supply rails (`vcgencmd pmic_read_adc`). This script solves K(2,5,1) cases with HiGHS, one at a
time, while a separate process reads those rails at a fixed interval, and reports the energy
each case used. Its purpose is to find out whether the readings are steady and fine-grained
enough to measure energy per case at all, before any larger study is designed.

What it does:
  1. records the machine (board, CPU, governor, HiGHS version) and the throttling flags;
  2. measures the idle power for --idle seconds;
  3. solves the chosen cases (energy/cases_k251.json: the distributions of src/split_t2.py) with
     HiGHS through highspy, on one pinned core, one case per fresh solver instance;
  4. measures idle power again for --tail seconds;
  5. integrates power over each case and writes the results.

Power is the sum of V x I over every rail the PMIC reports both for. That is the power on the
board's own rails, after the PMIC's regulators: it leaves out the regulators' losses and anything
drawn directly from the 5 V input (USB devices, the fan), so it is lower than wall power. Each
result is given in total and above idle.

Usage (from the repository root, on the Pi 5):
  python energy/pmic_pilot.py                      # M = 33, cases 0-8, 0.5 s sampling
  python energy/pmic_pilot.py --M 33 --cases 0-10 --interval 0.25
  python energy/pmic_pilot.py --no-power           # anywhere: solves only, to test the setup
Results go to energy/results/<label>/.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import json
import multiprocessing as mp
import os
import platform
import re
import shutil
import socket
import subprocess
import sys
import time
from datetime import datetime

import numpy as np
from scipy.sparse import csc_matrix, lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
CELLS = [(a, b) for a in range(3) for b in range(3)]          # as in src/split_t2.py
RAIL = re.compile(r"^\s*(\S+)_(A|V)\s+(?:current|volt)\(\d+\)=([-+0-9.eE]+)[AV]\s*$")


# ---------------------------------------------------------------------------------------------
# PMIC sampling (runs in its own process)

def read_pmic():
    out = subprocess.run(["vcgencmd", "pmic_read_adc"], capture_output=True, text=True, check=True).stdout
    amps, volts = {}, {}
    for line in out.splitlines():
        m = RAIL.match(line)
        if m:
            (amps if m.group(2) == "A" else volts)[m.group(1)] = float(m.group(3))
    return {r: amps[r] * volts[r] for r in sorted(amps) if r in volts}


def read_int(path, default=-1):
    try:
        with open(path) as fh:
            return int(fh.read().strip())
    except OSError:
        return default


def sampler(path, interval, cpu, stop):
    if cpu is not None:
        os.sched_setaffinity(0, {cpu})
    rails = sorted(read_pmic())
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["t", "call_ms", "power_W", "temp_mC", "arm_kHz"] + [f"{r}_W" for r in rails])
        nxt = time.monotonic()
        while not stop.is_set():
            t0 = time.monotonic()
            p = read_pmic()
            t1 = time.monotonic()
            w.writerow([f"{(t0 + t1) / 2:.4f}", f"{(t1 - t0) * 1e3:.1f}", f"{sum(p.values()):.4f}",
                        read_int("/sys/class/thermal/thermal_zone0/temp"),
                        read_int("/sys/devices/system/cpu/cpu0/cpufreq/scaling_cur_freq")]
                       + [f"{p.get(r, float('nan')):.4f}" for r in rails])
            fh.flush()
            nxt += interval
            time.sleep(max(0.0, nxt - time.monotonic()))


# ---------------------------------------------------------------------------------------------
# The model: identical to src/recheck_t2_highs.py (minimise code size subject to covering every
# word and the fixed block counts), built once and solved by a fresh HiGHS instance per case.

def build(B):
    words = list(itertools.product(range(3), range(3), *[range(2)] * B))
    N = len(words)
    A = lil_matrix((N + 9, N))
    for i, w in enumerate(words):
        for j, u in enumerate(words):
            if sum(p != q for p, q in zip(w, u)) <= 1:
                A[i, j] = 1
    for j, w in enumerate(words):
        A[N + CELLS.index(w[:2]), j] = 1
    return N, csc_matrix(A)


def solve(highspy, N, A, d, tlim, threads):
    lp = highspy.HighsLp()
    lp.num_col_, lp.num_row_ = N, N + 9
    lp.col_cost_ = np.ones(N)
    lp.col_lower_, lp.col_upper_ = np.zeros(N), np.ones(N)
    lp.row_lower_ = np.concatenate([np.ones(N), np.array(d, dtype=float)])
    lp.row_upper_ = np.concatenate([np.full(N, highspy.kHighsInf), np.array(d, dtype=float)])
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = A.indptr, A.indices, A.data
    lp.integrality_ = [highspy.HighsVarType.kInteger] * N
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", threads)
    h.setOptionValue("time_limit", float(tlim))
    h.passModel(lp)
    h.run()
    st = h.getModelStatus()
    S = highspy.HighsModelStatus
    return {S.kInfeasible: "infeasible", S.kOptimal: "feasible", S.kTimeLimit: "timeout"}.get(st, str(st))


# ---------------------------------------------------------------------------------------------
# Analysis

def energy(ts, ps, a, b):
    """Integral of power over [a, b] (J), trapezoid on the samples with the ends interpolated."""
    inside = (ts > a) & (ts < b)
    t = np.concatenate([[a], ts[inside], [b]])
    p = np.concatenate([[np.interp(a, ts, ps)], ps[inside], [np.interp(b, ts, ps)]])
    trap = getattr(np, "trapezoid", None) or np.trapz       # NumPy 2 renamed trapz
    return float(trap(p, t)), int(inside.sum())


def parse_cases(spec, n):
    out = []
    for part in spec.split(","):
        if "-" in part:
            lo, hi = part.split("-")
            out += range(int(lo), int(hi) + 1)
        elif part:
            out.append(int(part))
    bad = [k for k in out if not 0 <= k < n]
    if bad:
        sys.exit(f"case numbers out of range 0..{n - 1}: {bad}")
    return out


def sh(cmd):
    try:
        return subprocess.run(cmd, capture_output=True, text=True, shell=True).stdout.strip()
    except OSError:
        return ""


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--M", type=int, default=33, choices=(32, 33), help="code size (K(2,5,1) cases)")
    ap.add_argument("--cases", default="0-8", help="case numbers, e.g. 0-8 or 0,5,9")
    ap.add_argument("--interval", type=float, default=0.5, help="seconds between PMIC readings")
    ap.add_argument("--idle", type=float, default=60.0, help="idle seconds before the first case")
    ap.add_argument("--tail", type=float, default=30.0, help="idle seconds after the last case")
    ap.add_argument("--gap", type=float, default=5.0, help="idle seconds between cases")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--tlim", type=float, default=1800.0)
    ap.add_argument("--solver-cpu", type=int, default=3, help="core the solver is pinned to")
    ap.add_argument("--sampler-cpu", type=int, default=0, help="core the PMIC reader is pinned to")
    ap.add_argument("--label", default=None)
    ap.add_argument("--no-power", action="store_true", help="solve only, without reading the PMIC")
    a = ap.parse_args()

    import highspy
    spec = json.load(open(os.path.join(HERE, "cases_k251.json")))
    dists = spec["cases"][str(a.M)]
    chosen = parse_cases(a.cases, len(dists))
    power = not a.no_power
    if power and not shutil.which("vcgencmd"):
        sys.exit("vcgencmd not found: run this on the Raspberry Pi 5, or pass --no-power to test")

    ncpu = os.cpu_count() or 1
    solver_cpu = min(a.solver_cpu, ncpu - 1)
    sampler_cpu = min(a.sampler_cpu, ncpu - 1)
    label = a.label or f"{socket.gethostname()}_{datetime.now().strftime('%Y%m%d-%H%M%S')}"
    out = os.path.join(HERE, "results", label)
    os.makedirs(out, exist_ok=True)

    h = highspy.Highs()
    machine = {
        "label": label, "date": datetime.now().astimezone().isoformat(timespec="seconds"),
        "host": socket.gethostname(), "uname": " ".join(platform.uname()),
        "board": sh("tr -d '\\0' < /sys/firmware/devicetree/base/model"),
        "cpu": sh("lscpu | grep -m1 'Model name' | sed 's/.*: *//'"),
        "governor": sh("cat /sys/devices/system/cpu/cpu*/cpufreq/scaling_governor | sort | uniq -c"),
        "python": sys.version.split()[0], "numpy": np.__version__,
        "highs": f"{h.version()} ({h.githash()})",
        "throttled_start": sh("vcgencmd get_throttled") if power else "",
        "settings": {k: v for k, v in vars(a).items()},
        "problem": f"K(2,5,1), M = {a.M}: cases {chosen} of {len(dists)}",
    }
    del h
    print(f"{machine['board'] or machine['cpu']}; HiGHS {machine['highs']}; results in {out}", flush=True)

    N, A = build(5)
    stop, proc = mp.Event(), None
    if power:
        proc = mp.Process(target=sampler, args=(os.path.join(out, "samples.csv"), a.interval, sampler_cpu, stop))
        proc.start()
    os.sched_setaffinity(0, {solver_cpu})

    rows = []
    t_idle0 = time.monotonic()
    print(f"idle baseline, {a.idle:.0f} s ...", flush=True)
    time.sleep(a.idle)
    t_idle1 = time.monotonic()
    for k in chosen:
        t0 = time.monotonic()
        status = solve(highspy, N, A, dists[k], a.tlim, a.threads)
        t1 = time.monotonic()
        rows.append({"case": k, "distribution": " ".join(map(str, dists[k])), "status": status,
                     "start": t0, "end": t1, "seconds": round(t1 - t0, 3)})
        print(f"  case {k:2d} {dists[k]} -> {status} ({t1 - t0:.1f} s)", flush=True)
        time.sleep(a.gap)
    t_tail0 = time.monotonic()
    print(f"idle tail, {a.tail:.0f} s ...", flush=True)
    time.sleep(a.tail)
    t_tail1 = time.monotonic()
    if power:
        stop.set()
        proc.join()
        machine["throttled_end"] = sh("vcgencmd get_throttled")

    summary = {"machine": machine}
    if power:
        S = np.genfromtxt(os.path.join(out, "samples.csv"), delimiter=",", names=True)
        ts, ps = S["t"], S["power_W"]
        skip = 5.0                                        # let the system settle after start-up
        idle_m = (ts >= t_idle0 + skip) & (ts <= t_idle1)
        tail_m = (ts >= t_tail0 + skip) & (ts <= t_tail1)
        p_idle = float(np.mean(ps[idle_m]))
        dt = np.diff(ts)
        summary["sampling"] = {
            "samples": int(len(ts)), "interval_mean_s": float(dt.mean()), "interval_max_s": float(dt.max()),
            "pmic_call_ms_mean": float(np.mean(S["call_ms"])), "pmic_call_ms_max": float(np.max(S["call_ms"])),
        }
        summary["idle"] = {
            "before_W_mean": p_idle, "before_W_sd": float(np.std(ps[idle_m])),
            "after_W_mean": float(np.mean(ps[tail_m])), "after_W_sd": float(np.std(ps[tail_m])),
        }
        for r in rows:
            e, n = energy(ts, ps, r["start"], r["end"])
            m = (ts >= r["start"]) & (ts <= r["end"])
            r.update({"samples": n, "energy_J": round(e, 3),
                      "energy_above_idle_J": round(e - p_idle * (r["end"] - r["start"]), 3),
                      "mean_W": round(e / (r["end"] - r["start"]), 4),
                      "sd_W": round(float(np.std(ps[m])), 4) if n > 1 else None,
                      "max_temp_C": round(float(np.max(S["temp_mC"][m])) / 1000, 1) if n else None,
                      "note": "" if n >= 4 else "too short for this sampling interval"})
        summary["totals"] = {
            "solve_seconds": round(sum(r["seconds"] for r in rows), 2),
            "energy_J": round(sum(r["energy_J"] for r in rows), 2),
            "energy_above_idle_J": round(sum(r["energy_above_idle_J"] for r in rows), 2),
        }
    summary["cases"] = [{k: v for k, v in r.items() if k not in ("start", "end")} for r in rows]

    with open(os.path.join(out, "cases.csv"), "w", newline="") as fh:
        keys = list(summary["cases"][0])
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(summary["cases"])
    with open(os.path.join(out, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
        fh.write("\n")

    print()
    if power:
        i = summary["idle"]
        s = summary["sampling"]
        print(f"idle power: {i['before_W_mean']:.3f} W (sd {i['before_W_sd']:.3f}) before, "
              f"{i['after_W_mean']:.3f} W (sd {i['after_W_sd']:.3f}) after")
        print(f"sampling: {s['samples']} readings, mean interval {s['interval_mean_s']:.3f} s "
              f"(max {s['interval_max_s']:.3f}); one PMIC read takes {s['pmic_call_ms_mean']:.1f} ms")
        print(f"\n{'case':>4} {'status':>10} {'seconds':>8} {'samples':>7} {'energy J':>9} "
              f"{'above idle J':>12} {'mean W':>7}")
        for r in rows:
            print(f"{r['case']:4d} {r['status']:>10} {r['seconds']:8.1f} {r['samples']:7d} {r['energy_J']:9.2f} "
                  f"{r['energy_above_idle_J']:12.2f} {r['mean_W']:7.3f}  {r['note']}")
        t = summary["totals"]
        print(f"\ntotal: {t['solve_seconds']} s, {t['energy_J']} J ({t['energy_above_idle_J']} J above idle)")
        print(f"throttling: {machine['throttled_start']} at the start, {machine['throttled_end']} at the end")
    print(f"\nwritten: {out}/summary.json, cases.csv" + (", samples.csv" if power else ""))


if __name__ == "__main__":
    main()
