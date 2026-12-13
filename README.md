# Saturation-bounded diffusion-induced stress and fracture regimes in graphite and silicon anode particles

Code, data and figures accompanying the manuscript submitted to *Acta Mechanica*.

Author: Sajib Kumar Kar, Md. Jaminur Rahman Khalid1 and Ridoy Chandra Sarker1
1[Department of Mechanical Engineering, Chittagong University of Engineering and Technology, Chattogram, 4349, Bangladesh].
*Corresponding author. E-mail: kar.sajib.cuet@gmail.com


## Contents
- `code/` – Python source and stored results (JSON).
  - `disfrac.py` diffusion, stress, Tresca and Griffith model with the saturation bound
  - `jobs_lib.py`, `jobs.py`, `tables_job.py`, `analysis.py`, `stats_run.py`, `verify.py` simulation, statistics and verification drivers
  - `figstyle.py`, `figs_a.py`, `figs_b.py` figure generation (Figs 1–8, Fig. S1)
  - `*.json` results already computed, so the figures can be regenerated without rerunning the simulations
  - `reproduce.sh` complete pipeline, about 25 min on one core
- `figures/` – final figures, each as vector PDF, 300 dpi PNG and 600 dpi TIFF. File-to-figure mapping: Fig02_convergence = Fig. 1, Fig01_model_saturation = Fig. 2, Fig03…Fig08 = Figs 3–8, FigS1 = supplementary figure.
- `manuscript/` – LaTeX source, Word manuscript, cover letter and supplementary information.
- `REVIEW_NOTES.md`, `HIGHLIGHTS.txt` – internal notes and highlights.

## Reproduce
Requires Python 3.12 with numpy, scipy, matplotlib and pillow.

    cd code
    sh reproduce.sh          # full pipeline
    # or only the figures, from the stored results:
    python figs_a.py --audit && python figs_b.py --audit

Figures are written to `code/figures/`.

## Licence (suggested; change as you prefer)
Code: MIT. Figures, text and data: CC BY 4.0.
