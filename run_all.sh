#!/usr/bin/env bash
# Reproduces every number and figure of the paper (about 40 min on one core).
set -e
mkdir -p results/figures
python3 src/canonical_results.py --out results --boot 2000      # b and its CI, Sigma, bed ratio, coronary exponent, species ratios
python3 src/metabolic_curvature.py --out results    # b under Kleiber, Rubner and curved metabolic laws
python3 src/species_boot.py --out results --boot 2000          # bootstrap of b over studies and over species
python3 src/feaver_rabbit.py --out results          # in vitro sensing laws; rabbit and mouse checks
python3 src/carotid_harmonics.py --out results      # young vs older carotid waveforms
python3 src/hr_prediction.py --out results          # heart-rate prediction
python3 src/revision_analysis.py --out results --boot 2000   # cross-validation, paired bootstrap, phi1, viscosity and radius-error sensitivity (tables S8-S14)
python3 src/make_figures.py                         # Figures 1-4 (PNG, PDF, 600-dpi TIFF)
python3 src/make_esm.py --out results                # supplementary figures S1-S2 and tables S2-S14
