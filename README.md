# Testing a size-dependent endothelial shear target across mammalian species (InFlow)

Code and data to reproduce every number, figure and supplementary table of the manuscript *Testing a size-dependent endothelial shear target across mammalian species* (Journal of the Royal Society Interface, revised version). The sensing rule is S = mean shear x [1 + w1 phi1 G(alpha)], with w1 = 2.9 from cultured endothelium and phi1 (first harmonic of flow over the mean) measured for each vessel class (`data/phi1_by_vessel.tsv`). These constants are set in one place, `src/sensing.py`.

## Revision R1

The scripts, input data and numerical tables match the InFlow_R1.zip archive in Respuesta_v2. Figure 1C uses direct tree predictions (RMS log₁₀ flow error 0.301). Its inset shows the same residuals. Table S8 uses vessel-specific predictions at fixed tree length (in-sample RMS log₁₀ Σ 0.276). In the fold without human carotid measurements, the calibration constant is fitted on the training set. Calibrated bootstrap intervals condition on the original reference.

The low-resistance sensitivity keeps the main carotid, aortic and limb inputs. The aortic mass exponent pools abdominal and supraceliac measurements. The small artery in the heart-rate analysis has radius 0.4 mm. The unverified A2_8 entry for ICS delete 1-2 is retained in the source data. We omit the higher-harmonic comparison from S5. The mean-only saturation parameters are poorly identified.

## Requirements

Python 3.10 or later. Tested with Python 3.12.3, numpy 2.4.4, scipy 1.17.1, pandas 3.0.2, matplotlib 3.10.8 and pillow 12.1.1.

```
pip install -r requirements.txt
```

## Run everything

From the repository root:

```
./run_all.sh
```

About 40 minutes on one core. Results are written to `results/` and figures to `results/figures/`. `revision_tables/` holds a copy of the tables and the log of the run reported in the revised manuscript.

## Run one analysis

| Command | Output | Used in the paper for |
|---|---|---|
| `python3 src/canonical_results.py --out results` | `canonical_results.tsv` | b and its 95% CI, variance removed by Σ, carotid/femoral ratio, coronary exponent, mouse and rabbit ratios |
| `python3 src/metabolic_curvature.py --out results` | `metabolic_curvature_b.tsv` | b under Kleiber, Rubner and curved metabolic laws; small vs large mammals |
| `python3 src/species_boot.py --out results` | `species_boot.tsv` | 95% CI of b by bootstrap over studies (51) and species (9) |
| `python3 src/feaver_rabbit.py --out results` | `feaver_sensing_laws.tsv`, `rabbit_mouse_check.tsv` | in vitro sensing laws (Fig. 3); rabbit and mouse aorta |
| `python3 src/carotid_harmonics.py --out results` | `carotid_harmonics.tsv` | young vs older carotid waveforms (Fig. 4A–C) |
| `python3 src/hr_prediction.py --out results` | `hr_prediction.tsv` | heart-rate prediction (Fig. 4D) |
| `python3 src/revision_analysis.py --out results --boot 2000` | `revision_R1_*.tsv`, `revision_harmonic_range.tsv` | leave-one-species-out and leave-one-study-out validation, comparison with an allometric regression and with Murray's law, mass exponents, paired bootstrap of the pulsatile term, sensitivity to phi1, viscosity and radius error, Σ by species, range of the first harmonic of shear (tables S8–S14) |
| `python3 src/make_figures.py` | `figures/rsif_fig1–4.png/.pdf/.tif` | Figures 1–4 (run the scripts above first) |
| `python3 src/make_esm.py --out results` | `figures/esm_figS1–S2`, `esm_tables.md` | supplementary figures S1–S2 and tables S2–S14 |

`systemic_allometry.py`, `sigma_exact_lib.py` and `sensing.py` are shared modules (arterial trees, exact Womersley factor, sensing constants and phi1 by vessel).

## Data tables (`data/`)

| File | Content | Source |
|---|---|---|
| `seymour2019_points.tsv` | 92 paired flow and radius measurements, 20 arteries, 9 species, with source study | Seymour, Hu & Snelling, J Exp Biol 222:jeb199554 (2019), Table S1 |
| `feaver2013_tableS1.tsv` | harmonic amplitudes and NF-κB activity of 20 shear waveforms | Feaver, Gelfand & Blackman, Nat Commun 4:1525 (2013), Supplementary Table S1 |
| `carotid_waveforms_feature_points.tsv` | feature-point timings and amplitudes of carotid and vertebral flow waveforms | Ford et al., Physiol Meas 26:477 (2005), Table 2; Hoi et al., Physiol Meas 31:291 (2010), Table 2 |
| `reneman2009_table3_human_beds.tsv` | mean and peak wall shear stress in four human arteries | Reneman, Vink & Hoeks, Artery Res 3:73 (2009), Table 3 |
| `phi1_by_vessel.tsv` | first harmonic of flow over the mean, by vessel class and species | Holdsworth et al., Physiol Meas 20:219 (1999); Ford et al. (2005); Greve et al., Am J Physiol 291:H1700 (2006), fig. 4, read from the curves; Les et al., Ann Biomed Eng 38:1288 (2010); Patel et al., J Appl Physiol 20:459 (1965); Klein et al., J Vasc Surg 38:1060 (2003) |
| `vessel_waveforms.tsv` | digitised flow waveforms used for phi1 (common carotid, supraceliac and infrarenal aorta, common femoral) | Holdsworth et al. (1999); Les et al. (2010); Klein et al. (2003) |
| `windberger2003_wbv.tsv` | whole-blood viscosity by species | Windberger et al., Exp Physiol 88:431 (2003) |
| `other_species_aorta.tsv` | mouse and rabbit aortic wall shear stress | Winter et al., J Cardiovasc Magn Reson (2019); Riemer et al., Ann Biomed Eng 48:1728 (2020) |

Values were transcribed from the published tables, or read from published curves where stated; cite the original sources when using them.

## Expected results

Key values produced by `./run_all.sh` (bootstrap seeds are fixed, so results are identical on every run):

| Quantity | File | Value |
|---|---|---|
| Maintenance exponent b (w₁ = 2.9, measured φ₁) | `canonical_results.tsv` | 0.74, 95% CI 0.640–0.805 (studies, conditional on calibration) |
| 95% CI of b, bootstrap over species | `species_boot.tsv` | 0.69–0.82 |
| rms log₁₀ Σ, in sample / leave-one-species-out / leave-one-study-out | `revision_R1_1_cross_validation.tsv` | 0.276 / 0.303 / 0.285 |
| Same, allometric regression of flow on radius | `revision_R1_1_cross_validation.tsv` | 0.292 / 0.301 / 0.307 |
| Same, Murray's law | `revision_R1_1_cross_validation.tsv` | 0.491 (0.510 leave-one-species-out) |
| Gain of the pulsatile term (paired bootstrap over studies) | `revision_R1_3_paired_bootstrap.tsv` | 0.016, 95% CI −0.036 to 0.077 |
| Variance of log wall shear stress removed by Σ | `canonical_results.tsv` | 59% |
| Carotid-to-femoral mean shear ratio | `canonical_results.tsv` | 2.02 (measured 2.2–4.3) |
| Coronary flow–diameter exponent | `canonical_results.tsv` | 2.59 |
| b under Kleiber, Rubner and curved metabolic laws | `metabolic_curvature_b.tsv` | 0.74 |
| b with species viscosity / in vivo viscosity law | `revision_R1_7_viscosity.tsv` | 0.76 / 0.775 |
| NF-κB fit, mean + w₁A₁ | `feaver_sensing_laws.tsv` | R² 0.878 (w₁ = 2.9) |
| Internal carotid first harmonic, young / older | `carotid_harmonics.tsv` | 0.25 / 0.43 of mean flow |
| Radius change for +20 bpm, infrarenal aorta | `hr_prediction.tsv` | +5.8% |

## License

The code is released under the MIT License (`LICENSE`). The data tables are transcribed from published articles and are not covered by that license.
