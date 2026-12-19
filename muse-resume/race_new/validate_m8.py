#!/usr/bin/env python3
"""Validate hint-ordered race driver on m=8 counts in /tmp (brief)."""
import os, shutil, sys, tempfile, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import race_driver
from race_driver import Driver, case_dict

base = tempfile.mkdtemp(prefix="race_m8_")
for n in ("enum_r2", "enum_u2"):
    shutil.copy(os.path.join(os.path.dirname(os.path.abspath(__file__)), n),
                os.path.join(base, n))
race_driver.A2_U_MIN = -5  # exercise both r and u at m=8
cases = [(8, 13, 0, 43, 73), (8, 14, 0, 46, 85),
         (8, 15, 1, 48, 98), (8, 16, 1, 51, 112)]
expect = [10, 227, 2792, 25338]
t0 = time.time()
d = Driver(base=base, cases=cases, workers=2, budget=60)
# skip legacy import (m=18) by running cases directly
for (m, S, req, lo, hi), exp in zip(cases, expect):
    d.run_case(m, S, req, lo, hi)
    sols, nodes = d.aggregate_case(m, S, req)
    print(f"m=8 S={S} req={req}: solutions={sols} expected={exp} "
          f"{'OK' if sols == exp else 'MISMATCH'} nodes={sum(nodes)}")
print(f"elapsed={time.time()-t0:.1f}s base={base}")
print("scores journals:", [f for f in os.listdir(base) if f.startswith("scores_")])
