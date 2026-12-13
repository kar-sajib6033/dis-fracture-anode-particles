#!/bin/sh
# Python 3.12, numpy, scipy, matplotlib, pillow. Total runtime ~25 min on one core.
set -e
python tables_job.py                 # Tables 3-4 (critical sizes) -> tables.json
python jobs.py A; python jobs.py B   # convergence/SOC/temperature/sensitivity; C-D grid
python jobs.py L128_20260601; python jobs.py L128_20260602   # Latin-hypercube blocks
python jobs.py Msi; python jobs.py Mgr                       # stress-to-strength maps
python analysis.py; python stats_run.py; python verify.py
mkdir -p figures; python figs_a.py; python figs_b.py
