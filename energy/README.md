# Energy per settled case

How much energy does it take to settle the cases behind a covering-code bound with
open-source solvers, and how does a low-power board compare with a laptop?

## Pilot (Raspberry Pi 5)

`pmic_pilot.py` solves K(2,5,1) cases (`cases_k251.json`, the distributions of
`src/split_t2.py`) with HiGHS while a second process reads the Raspberry Pi 5's
power-management chip (`vcgencmd pmic_read_adc`), and reports the energy each case used.
It is a pilot: its job is to show whether the readings are steady and fine-grained
enough to measure energy per case at all.

```
python3 -m venv ~/energy-venv
~/energy-venv/bin/pip install highspy numpy scipy
echo performance | sudo tee /sys/devices/system/cpu/cpu*/cpufreq/scaling_governor
~/energy-venv/bin/python energy/pmic_pilot.py
```

Defaults: K(2,5,1) at M = 33, cases 0-8, one reading every 0.5 s, 60 s of idle before
and 30 s after, HiGHS on one thread pinned to core 3, the reader pinned to core 0.
`--no-power` solves without reading the chip, to test the setup on any machine.

Results go to `energy/results/<host>_<date>/`: `samples.csv` (every reading, per rail),
`cases.csv` (time, energy, energy above idle, per case) and `summary.json`.

**What the power figure is.** The sum of V x I over every rail the chip reports both
for: the power on the board's own rails, after its regulators. It leaves out the
regulators' losses and anything drawn straight from the 5 V input (USB devices, the
fan), so it is lower than wall power. Energy is given in total and above idle.
