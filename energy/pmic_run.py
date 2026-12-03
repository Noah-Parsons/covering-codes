"""Energy per settled case on a Raspberry Pi 5: the measurement run, after the pilot.

The pilot (pmic_pilot.py, 3 December 2026) showed that the PMIC readings are steady and
fine-grained enough, and found three things to fix, which this script does:

  1. Start-up cost. The first case of the pilot used twice the time and energy of the others.
     Here --warmup solves (of the first chosen case) run before the measurement and are not
     counted.
  2. Run-to-run variation. Each case is solved --repeats times, in an order shuffled with
     --seed, so the spread of time and energy for the same case can be measured and slow drift
     is not confounded with the case order.
  3. Baseline drift. Idle power rose by 0.075 W over the pilot. Here each run's idle power is
     measured in the --baseline seconds just before it (the end of the preceding gap), and its
     energy above idle uses that local value. The single baseline from the opening idle period
     is reported alongside for comparison.

The model, solver settings, pinning and power figure are those of pmic_pilot.py (it is imported
from there): HiGHS through highspy on one pinned core, a fresh solver per run, power = sum of
V x I over the PMIC's rails (board rails, not wall power).

Usage (from the repository root, on the Pi 5):
  python energy/pmic_run.py                    # M = 33, cases 0-8, 3 repeats
  python energy/pmic_run.py --repeats 5 --cases 0-15
  python energy/pmic_run.py --no-power         # anywhere: solves only, to test the setup
Results go to energy/results/<label>/: samples.csv, runs.csv (every run), cases.csv (per case,
over its repeats) and summary.json.
"""
from __future__ import annotations

import argparse
import csv
import json
import multiprocessing as mp
import os
import random
import shutil
import socket
import sys
import time
from datetime import datetime

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pmic_pilot import HERE, build, energy, parse_cases, sampler, sh, solve  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--M", type=int, default=33, choices=(32, 33), help="code size (K(2,5,1) cases)")
    ap.add_argument("--cases", default="0-8", help="case numbers, e.g. 0-8 or 0,5,9")
    ap.add_argument("--repeats", type=int, default=3, help="solves of each case")
    ap.add_argument("--warmup", type=int, default=1, help="uncounted solves before measuring")
    ap.add_argument("--seed", type=int, default=2026, help="seed for the run order")
    ap.add_argument("--interval", type=float, default=0.5, help="seconds between PMIC readings")
    ap.add_argument("--idle", type=float, default=60.0, help="idle seconds before the first run")
    ap.add_argument("--tail", type=float, default=30.0, help="idle seconds after the last run")
    ap.add_argument("--gap", type=float, default=8.0, help="idle seconds between runs")
    ap.add_argument("--baseline", type=float, default=5.0,
                    help="seconds at the end of each gap used as that run's idle power")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--tlim", type=float, default=1800.0)
    ap.add_argument("--solver-cpu", type=int, default=3, help="core the solver is pinned to")
    ap.add_argument("--sampler-cpu", type=int, default=0, help="core the PMIC reader is pinned to")
    ap.add_argument("--label", default=None)
    ap.add_argument("--no-power", action="store_true", help="solve only, without reading the PMIC")
    a = ap.parse_args()
    if a.baseline > a.gap - 1:
        sys.exit("--baseline must be at least 1 s shorter than --gap")

    import highspy
    spec = json.load(open(os.path.join(HERE, "cases_k251.json")))
    dists = spec["cases"][str(a.M)]
    chosen = parse_cases(a.cases, len(dists))
    order = [(k, rep) for rep in range(a.repeats) for k in chosen]
    random.Random(a.seed).shuffle(order)
    power = not a.no_power
    if power and not shutil.which("vcgencmd"):
        sys.exit("vcgencmd not found: run this on the Raspberry Pi 5, or pass --no-power to test")

    ncpu = os.cpu_count() or 1
    solver_cpu = min(a.solver_cpu, ncpu - 1)
    sampler_cpu = min(a.sampler_cpu, ncpu - 1)
    label = a.label or f"{socket.gethostname()}_run_{datetime.now().strftime('%Y%m%d-%H%M%S')}"
    out = os.path.join(HERE, "results", label)
    os.makedirs(out, exist_ok=True)

    h = highspy.Highs()
    machine = {
        "label": label, "script": "energy/pmic_run.py",
        "date": datetime.now().astimezone().isoformat(timespec="seconds"),
        "host": socket.gethostname(), "uname": " ".join(os.uname()),
        "board": sh("tr -d '\\0' < /sys/firmware/devicetree/base/model"),
        "cpu": sh("lscpu | grep -m1 'Model name' | sed 's/.*: *//'"),
        "governor": sh("cat /sys/devices/system/cpu/cpu*/cpufreq/scaling_governor | sort | uniq -c"),
        "python": sys.version.split()[0], "numpy": np.__version__,
        "highs": f"{h.version()} ({h.githash()})",
        "throttled_start": sh("vcgencmd get_throttled") if power else "",
        "settings": dict(vars(a)),
        "problem": f"K(2,5,1), M = {a.M}: cases {chosen} of {len(dists)}, {a.repeats} repeats each",
        "order": [f"{k}.{rep}" for k, rep in order],
    }
    del h
    n_runs = len(order)
    est = n_runs * (a.gap + 6) + a.idle + a.tail + 10 * a.warmup
    print(f"{machine['board'] or machine['cpu']}; HiGHS {machine['highs']}; results in {out}", flush=True)
    print(f"{len(chosen)} cases x {a.repeats} repeats = {n_runs} runs, shuffled (seed {a.seed}); "
          f"roughly {est / 60:.0f} minutes", flush=True)

    N, A = build(5)
    os.sched_setaffinity(0, {solver_cpu})
    for i in range(a.warmup):
        t0 = time.monotonic()
        st = solve(highspy, N, A, dists[chosen[0]], a.tlim, a.threads)
        print(f"  warm-up {i + 1}: case {chosen[0]} -> {st} ({time.monotonic() - t0:.1f} s, not counted)", flush=True)

    stop, proc = mp.Event(), None
    if power:
        proc = mp.Process(target=sampler, args=(os.path.join(out, "samples.csv"), a.interval, sampler_cpu, stop))
        proc.start()

    runs = []
    t_idle0 = time.monotonic()
    print(f"idle baseline, {a.idle:.0f} s ...", flush=True)
    time.sleep(a.idle)
    t_idle1 = time.monotonic()
    for j, (k, rep) in enumerate(order):
        t0 = time.monotonic()
        status = solve(highspy, N, A, dists[k], a.tlim, a.threads)
        t1 = time.monotonic()
        runs.append({"run": j, "case": k, "repeat": rep, "status": status,
                     "start": t0, "end": t1, "seconds": round(t1 - t0, 3)})
        print(f"  run {j + 1:2d}/{n_runs}: case {k:2d} (repeat {rep + 1}) -> {status} ({t1 - t0:.1f} s)", flush=True)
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
        skip = 5.0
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
        for r in runs:
            e, n = energy(ts, ps, r["start"], r["end"])
            bm = (ts >= r["start"] - a.baseline) & (ts < r["start"])
            p_loc = float(np.mean(ps[bm])) if bm.any() else float("nan")
            dur = r["end"] - r["start"]
            m = (ts >= r["start"]) & (ts <= r["end"])
            r.update({"samples": n, "baseline_samples": int(bm.sum()), "local_idle_W": round(p_loc, 4),
                      "energy_J": round(e, 3),
                      "above_local_idle_J": round(e - p_loc * dur, 3),
                      "above_start_idle_J": round(e - p_idle * dur, 3),
                      "mean_W": round(e / dur, 4),
                      "max_temp_C": round(float(np.max(S["temp_mC"][m])) / 1000, 1) if n else None,
                      "note": "" if n >= 4 else "too short for this sampling interval"})
        loc = np.array([r["local_idle_W"] for r in runs])
        summary["idle"]["local_W_first_quarter"] = float(np.nanmean(loc[: max(1, n_runs // 4)]))
        summary["idle"]["local_W_last_quarter"] = float(np.nanmean(loc[-max(1, n_runs // 4):]))

    per_case = []
    for k in chosen:
        rr = [r for r in runs if r["case"] == k]
        sec = np.array([r["seconds"] for r in rr])
        row = {"case": k, "distribution": " ".join(map(str, dists[k])), "status": "/".join(sorted({r["status"] for r in rr})),
               "repeats": len(rr), "seconds_mean": round(float(sec.mean()), 3),
               "seconds_sd": round(float(sec.std(ddof=1)), 3) if len(rr) > 1 else None}
        if power:
            ej = np.array([r["above_local_idle_J"] for r in rr])
            row.update({"above_idle_J_mean": round(float(ej.mean()), 3),
                        "above_idle_J_sd": round(float(ej.std(ddof=1)), 3) if len(rr) > 1 else None,
                        "above_idle_cv": round(float(ej.std(ddof=1) / ej.mean()), 3) if len(rr) > 1 and ej.mean() > 0 else None,
                        "energy_J_mean": round(float(np.mean([r["energy_J"] for r in rr])), 3)})
        per_case.append(row)
    if power:
        summary["totals"] = {
            "runs": n_runs, "solve_seconds": round(sum(r["seconds"] for r in runs), 2),
            "energy_J": round(sum(r["energy_J"] for r in runs), 2),
            "above_local_idle_J": round(sum(r["above_local_idle_J"] for r in runs), 2),
            "above_start_idle_J": round(sum(r["above_start_idle_J"] for r in runs), 2),
            "above_local_idle_J_per_run": round(sum(r["above_local_idle_J"] for r in runs) / n_runs, 3),
        }
    summary["cases"] = per_case
    summary["runs"] = [{k: v for k, v in r.items() if k not in ("start", "end")} for r in runs]

    for name, rows in (("runs.csv", summary["runs"]), ("cases.csv", per_case)):
        with open(os.path.join(out, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    with open(os.path.join(out, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
        fh.write("\n")

    print()
    if power:
        i, s, t = summary["idle"], summary["sampling"], summary["totals"]
        print(f"idle power: {i['before_W_mean']:.3f} W (sd {i['before_W_sd']:.3f}) at the start, "
              f"{i['after_W_mean']:.3f} W (sd {i['after_W_sd']:.3f}) at the end")
        print(f"local idle before each run: {i['local_W_first_quarter']:.3f} W over the first quarter of runs, "
              f"{i['local_W_last_quarter']:.3f} W over the last quarter")
        print(f"sampling: {s['samples']} readings, mean interval {s['interval_mean_s']:.3f} s "
              f"(max {s['interval_max_s']:.3f}); one PMIC read takes {s['pmic_call_ms_mean']:.1f} ms")
        print(f"\nper case, over {a.repeats} repeats (energy above the local idle):")
        print(f"{'case':>4} {'status':>10} {'seconds':>15} {'above idle J':>16} {'cv':>6}")
        for c in per_case:
            sd_s = f" ± {c['seconds_sd']:.2f}" if c["seconds_sd"] is not None else ""
            sd_e = f" ± {c['above_idle_J_sd']:.2f}" if c["above_idle_J_sd"] is not None else ""
            cv = f"{c['above_idle_cv']:.2f}" if c["above_idle_cv"] is not None else "-"
            print(f"{c['case']:4d} {c['status']:>10} {c['seconds_mean']:8.2f}{sd_s:>7} "
                  f"{c['above_idle_J_mean']:9.2f}{sd_e:>7} {cv:>6}")
        short = sum(1 for r in runs if r["note"])
        print(f"\ntotal: {t['runs']} runs, {t['solve_seconds']} s, {t['energy_J']} J; "
              f"{t['above_local_idle_J']} J above local idle ({t['above_start_idle_J']} J using the start idle only); "
              f"{t['above_local_idle_J_per_run']} J per run")
        if short:
            print(f"{short} runs had fewer than 4 readings (see runs.csv)")
        print(f"throttling: {machine['throttled_start']} at the start, {machine['throttled_end']} at the end")
    else:
        for c in per_case:
            print(f"case {c['case']:2d}: {c['status']}, {c['seconds_mean']:.2f} s mean over {c['repeats']}")
    print(f"\nwritten: {out}/summary.json, runs.csv, cases.csv" + (", samples.csv" if power else ""))


if __name__ == "__main__":
    main()
