TABLE S2b
| Source | Artery | Group | Heart rate (bpm) | α₁ | A₁ of flow / mean | A₁ of wall shear / mean | Peak excursion / mean | c = A₁/Δτ | S/τ_mean (w₁ = 2.9) |
|---|---|---|---|---|---|---|---|---|---|
| Ford2005 | ICA | young | 68.0 | 3.16 | 0.253 | 0.29 | 1.173 | 0.247 | 1.842 |
| Ford2005 | VA | young | 68.0 | 2.33 | 0.295 | 0.31 | 1.148 | 0.27 | 1.899 |
| Hoi2010 | CCA | older | 65.0 | 4.37 | 0.577 | 0.802 | 2.744 | 0.292 | 3.326 |
| Hoi2010 | ICA | older | 65.0 | 3.04 | 0.431 | 0.486 | 1.178 | 0.413 | 2.409 |
| Hoi2010 | ECA | older | 65.0 | 2.65 | 0.775 | 0.836 | 2.909 | 0.287 | 3.423 |

TABLE S3, main row
| w | b | 95% CI (studies) | rms log₁₀ Σ | Variance removed (%) | Median Σ, low/high beds | Coronary exponent | Carotid/femoral | Mouse/human target | Rabbit/human target |
|---|---|---|---|---|---|---|---|---|---|
| 2.9 | 0.74 | 0.640-0.805 | 0.276 | 59.0 | 0.94 / 1.39 | 2.59 | 2.02 | 1.97 | 1.39 |

TABLE S4
| Cardiac-output law | b (all) | 95% CI | b (< 10 kg) | 95% CI  | b (≥ 10 kg) | 95% CI   |
|---|---|---|---|---|---|---|
| Kleiber 3/4 | 0.74 | 0.640-0.795 | 0.715 | 0.595-0.775 | 0.835 | 0.580-1.000 |
| Rubner 2/3 | 0.74 | 0.647-0.793 | 0.72 | 0.602-0.785 | 0.83 | 0.635-0.950 |
| curved 2/3 -> 3/4 (break 10 kg) | 0.74 | 0.645-0.798 | 0.72 | 0.600-0.780 | 0.835 | 0.632-0.950 |

TABLE S5
| Sensing law | R² | Parameters | AIC | Fitted values |
|---|---|---|---|---|
| Feaver regression (4 coefficients) | 0.876 | 4 | -41.36 | 3.66, 0.16, 0.63, 0.05 |
| mean only (A0) | 0.49 | 3 | -15.02 | [2.778, -3156.014, 36447.347] |
| linear: A0 + w A1 | 0.878 | 4 | -41.59 | [4.005, 1.465, -5.265, 2.865] |
| linear: A0 + w A1 + v A2-8 | 0.885 | 5 | -40.79 | [4.818, 1.562, 4.426, 3.328, 0.148] |
| rms of 0th and 1st: sqrt(A0^2 + A1^2/2) | 0.83 | 3 | -36.99 | [4.371, 1.676, 0.883] |
| peak shear (max of waveform) | 0.551 | 3 | -17.56 | [4.842, 1.724, 5.466] |

TABLE S6
| Vessel | φ₁ | Radius (mm) | d ln r / d ln HR | Radius change, +20 bpm (%) | Mean WSS change, +20 bpm (%) |
|---|---|---|---|---|---|
| infrarenal aorta | 1.874 | 7.84 | 0.225 | 5.8 | -15.6 |
| common carotid | 0.53 | 3.3 | 0.118 | 3.0 | -8.5 |
| femoral size | 1.09 | 3.52 | 0.156 | 4.0 | -11.1 |
| small artery 0.5 mm | 0.274 | 0.4 | 0.0 | 0.0 | -0.0 |

TABLE S7
| b | Species | Radius (mm) | Model mean WSS (Pa) | Target ratio vs human carotid |
|---|---|---|---|---|
| 0.7 | mouse | 0.62 | 4.48 | 2.18 |
| 0.7 | rabbit | 1.4 | 2.91 | 1.45 |
| 0.74 | mouse | 0.62 | 4.05 | 1.97 |
| 0.74 | rabbit | 1.4 | 2.77 | 1.39 |
| 0.75 | mouse | 0.62 | 3.95 | 1.92 |
| 0.75 | rabbit | 1.4 | 2.74 | 1.37 |

TABLE S2a (phi1 by vessel)
| vessel | phi1 | status | source | note |
|---|---|---|---|---|
| common carotid | 0.53 | measured | Holdsworth et al. 1999 Physiol Meas 20:219, fig. 11 (digitised curve; mean 6.04 vs 6.0 mL/s reported) | 17 young adults, Doppler; Gwilliam et al. 2009 J Cereb Blood Flow Metab 29:1975, fig. 3 Aii (MRI) gives 0.51 |
| internal carotid, vertebral and other low-resistance arteries | 0.274 | measured | Ford et al. 2005 Physiol Meas 26:477, table 2 (mean of ICA 0.253 and VA 0.295) | 17 young adults |
| supraceliac aorta | 1.277 | measured | Les et al. 2010 Cardiovasc Eng Technol 1:39, fig. 4 (tabulated, 24 frames) | 36 patients with small abdominal aortic aneurysm, 71 years; no healthy tabulated waveform found |
| abdominal aorta | 1.874 | measured | Greve et al. 2006 Am J Physiol Heart Circ Physiol 291:H1700, fig. 4C (read at the plotted points; mean 860 vs 856.5 mL/min reported) | 5 healthy humans, infrarenal, 56 bpm; used for human and for species without their own waveform |
| abdominal aorta, rat | 1.179 | measured | Greve et al. 2006, fig. 4B (mean 35.9 vs 35.7 mL/min reported) | 5 rats, infrarenal, 359 bpm |
| abdominal aorta, mouse | 1.001 | measured | Greve et al. 2006, fig. 4A (mean 2.83 vs 2.8 mL/min reported) | 5 mice, infrarenal, 504 bpm |
| limb arteries | 1.09 | measured | Patel et al. 1965 J Appl Physiol 20:459, table 3 (median of 10 control records, range 0.54-3.41) | femoral artery, 4 catheterised patients; Klein et al. 2003 J Vasc Surg 38:1060, fig. 1B gives 1.675 in one healthy subject |
| abdominal aorta, aneurysm patients | 2.042 | measured | Les et al. 2010, fig. 4 (tabulated) | not used in the fit; for comparison |
| limb arteries, Klein 2003 | 1.675 | measured | Klein et al. 2003 J Vasc Surg 38:1060, fig. 1B (digitised markers, 20 phases) | one healthy subject, common femoral artery; sensitivity |
| ascending aorta | 1.79 | measured | Patel et al. 1965, table 2 (three patients: 1.79, 1.63, 2.08) | not used: no ascending aortic measurement among the 92 |

TABLE S3 (alternative pulsatility inputs)
| configuration | b | CI95_by_study | rms_log_sigma | median_Sigma_common_carotid | median_Sigma_other_low_resistance | median_Sigma_limb | median_Sigma_aorta | carotid_over_femoral_mean_shear |
|---|---|---|---|---|---|---|---|---|
| Main: phi1 measured by vessel and species | 0.74 | 0.640-0.805 | 0.276 | 1.12 | 0.86 | 1.24 | 2.36 | 2.02 |
| Limb phi1 1.68 (one healthy subject, Klein 2003) | 0.73 | 0.615-0.795 | 0.294 | 1.11 | 0.85 | 1.74 | 2.28 | 2.93 |
| Human infrarenal phi1 (1.87) for the aorta of every species | 0.735 | 0.630-0.800 | 0.284 | 1.12 | 0.85 | 1.24 | 3.49 | 2.02 |
| One phi1 for all arteries (0.27) | 0.7 | 0.610-0.755 | 0.27 | 1.11 | 1.23 | 0.74 | 1.1 | 1.13 |
| First submission: 0.27 low resistance and carotid, 0.8 limb and aorta | 0.68 | 0.570-0.740 | 0.273 | 1.09 | 1.2 | 1.37 | 2.42 | 2.37 |
| Mean shear only (w1 = 0) | 0.655 | 0.535-0.710 | 0.292 | 1.2 | 1.27 | 0.8 | 0.87 | 1.06 |

TABLE S8
| model | fitted_parameters | rms_in_sample | rms_leave_one_species_out | rms_leave_one_study_out | factor_leave_one_species_out | rms_LOSO_alpha_gt3 | rms_LOSO_alpha_le3 |
|---|---|---|---|---|---|---|---|
| Murray's law (b = 1, mean shear; tau0 calibrated) | 0 | 0.491 | 0.51 | 0.491 | 3.24 | 0.534 | 0.498 |
| Target law, mean shear only (w1 = 0); b fitted, tau0 calibrated | 1 | 0.292 | 0.298 | 0.3 | 1.99 | 0.337 | 0.276 |
| Target law, mean shear only (w1 = 0); b and tau0 fitted | 2 | 0.292 | 0.299 | 0.305 | 1.99 | 0.338 | 0.277 |
| Target law, first harmonic (w1 = 2.9); b fitted, tau0 calibrated | 1 | 0.276 | 0.303 | 0.285 | 2.01 | 0.281 | 0.313 |
| Target law, first harmonic (w1 = 2.9); b and tau0 fitted | 2 | 0.274 | 0.3 | 0.285 | 1.99 | 0.276 | 0.311 |
| Allometric regression, log Q on log r | 2 | 0.292 | 0.301 | 0.307 | 2.0 | 0.339 | 0.279 |
| Quadratic regression, log Q on log r | 3 | 0.264 | 0.308 | 0.304 | 2.03 | 0.312 | 0.305 |
| Regression, log Q on log r and log M | 3 | 0.291 | 0.302 | 0.311 | 2.0 | 0.34 | 0.28 |

TABLE S9
| phi1 | tau0 | resampled | subset | rms_w1_0 | rms_w1_2p9 | difference | CI95_low | CI95_high | frac_resamples_diff_le_0 |
|---|---|---|---|---|---|---|---|---|---|
| phi1 by vessel and species (measured) | calibrated | study | all 92 | 0.292 | 0.276 | 0.016 | -0.036 | 0.077 | 0.318 |
| phi1 by vessel and species (measured) | calibrated | study | alpha > 2 (n = 55) | 0.285 | 0.251 | 0.034 | -0.045 | 0.127 | 0.252 |
| phi1 by vessel and species (measured) | calibrated | study | alpha > 3 (n = 31) | 0.312 | 0.23 | 0.082 | -0.049 | 0.22 | 0.141 |
| phi1 by vessel and species (measured) | calibrated | species | all 92 | 0.292 | 0.276 | 0.016 | -0.074 | 0.076 | 0.372 |
| phi1 by vessel and species (measured) | calibrated | species | alpha > 2 (n = 55) | 0.285 | 0.251 | 0.034 | -0.109 | 0.083 | 0.303 |
| phi1 by vessel and species (measured) | calibrated | species | alpha > 3 (n = 31) | 0.312 | 0.23 | 0.082 | -0.175 | 0.14 | 0.161 |
| phi1 by vessel and species (measured) | fitted | study | all 92 | 0.292 | 0.274 | 0.017 | -0.04 | 0.073 | 0.334 |
| phi1 by vessel and species (measured) | fitted | study | alpha > 2 (n = 55) | 0.285 | 0.256 | 0.029 | -0.048 | 0.107 | 0.265 |
| phi1 by vessel and species (measured) | fitted | study | alpha > 3 (n = 31) | 0.313 | 0.23 | 0.083 | -0.045 | 0.201 | 0.11 |
| phi1 by vessel and species (measured) | fitted | species | all 92 | 0.292 | 0.274 | 0.017 | -0.054 | 0.072 | 0.396 |
| phi1 by vessel and species (measured) | fitted | species | alpha > 2 (n = 55) | 0.285 | 0.256 | 0.029 | -0.075 | 0.082 | 0.348 |
| phi1 by vessel and species (measured) | fitted | species | alpha > 3 (n = 31) | 0.313 | 0.23 | 0.083 | -0.087 | 0.14 | 0.101 |
| one phi1 for all arteries (0.27) | calibrated | study | all 92 | 0.292 | 0.27 | 0.022 | 0.003 | 0.044 | 0.011 |
| one phi1 for all arteries (0.27) | calibrated | study | alpha > 2 (n = 55) | 0.285 | 0.265 | 0.02 | -0.01 | 0.054 | 0.169 |
| one phi1 for all arteries (0.27) | calibrated | study | alpha > 3 (n = 31) | 0.312 | 0.27 | 0.042 | -0.002 | 0.089 | 0.037 |
| one phi1 for all arteries (0.27) | calibrated | species | all 92 | 0.292 | 0.27 | 0.022 | -0.0 | 0.033 | 0.025 |
| one phi1 for all arteries (0.27) | calibrated | species | alpha > 2 (n = 55) | 0.285 | 0.265 | 0.02 | -0.018 | 0.034 | 0.252 |
| one phi1 for all arteries (0.27) | calibrated | species | alpha > 3 (n = 31) | 0.312 | 0.27 | 0.042 | -0.01 | 0.057 | 0.048 |
| one phi1 for all arteries (0.27) | fitted | study | all 92 | 0.292 | 0.27 | 0.022 | 0.002 | 0.043 | 0.013 |
| one phi1 for all arteries (0.27) | fitted | study | alpha > 2 (n = 55) | 0.285 | 0.265 | 0.021 | -0.005 | 0.049 | 0.079 |
| one phi1 for all arteries (0.27) | fitted | study | alpha > 3 (n = 31) | 0.313 | 0.27 | 0.043 | 0.001 | 0.079 | 0.019 |
| one phi1 for all arteries (0.27) | fitted | species | all 92 | 0.292 | 0.27 | 0.022 | -0.003 | 0.033 | 0.07 |
| one phi1 for all arteries (0.27) | fitted | species | alpha > 2 (n = 55) | 0.285 | 0.265 | 0.021 | -0.012 | 0.037 | 0.211 |
| one phi1 for all arteries (0.27) | fitted | species | alpha > 3 (n = 31) | 0.313 | 0.27 | 0.043 | -0.011 | 0.066 | 0.044 |

TABLE S10
| artery | n | n_species | data_WSS_exponent | data_WSS_exponent_CI95_by_study | data_radius_exponent | data_flow_exponent | model_WSS_exponent | model_radius_exponent | model_WSS_exponent_w1_0 | WBE_WSS_exponent | WBE_radius_exponent |
|---|---|---|---|---|---|---|---|---|---|---|---|
| abdominal aorta | 7 | 5 | -0.47 | -1.12 to -0.35 | 0.41 | 0.76 | -0.31 | 0.35 | -0.16 | -0.375 | 0.375 |
| common carotid | 31 | 6 | -0.14 | -0.22 to -0.08 | 0.31 | 0.8 | -0.16 | 0.3 | -0.16 | -0.375 | 0.375 |
| internal carotid | 7 | 1 |  |  |  |  | -0.13 | 0.29 | -0.16 | -0.375 | 0.375 |
| femoral | 7 | 5 | -0.49 | -0.85 to -0.29 | 0.43 | 0.8 | -0.17 | 0.31 | -0.16 | -0.375 | 0.375 |

TABLE S11
| phi1_aorta | phi1_limb | b | rms_log_sigma | median_Sigma_low | median_Sigma_limb | median_Sigma_aorta |
|---|---|---|---|---|---|---|
| 0.274 | 0.274 | 0.76 | 0.299 | 0.98 | 0.53 | 0.72 |
| 0.274 | 0.6 | 0.75 | 0.278 | 0.95 | 0.82 | 0.73 |
| 0.274 | 0.8 | 0.745 | 0.277 | 0.95 | 0.99 | 0.73 |
| 0.274 | 1.0 | 0.74 | 0.279 | 0.94 | 1.16 | 0.73 |
| 0.274 | 1.6 | 0.725 | 0.296 | 0.92 | 1.67 | 0.74 |
| 0.5 | 0.274 | 0.76 | 0.288 | 0.98 | 0.53 | 1.11 |
| 0.5 | 0.6 | 0.75 | 0.266 | 0.95 | 0.82 | 1.11 |
| 0.5 | 0.8 | 0.745 | 0.265 | 0.95 | 0.99 | 1.12 |
| 0.5 | 1.0 | 0.74 | 0.267 | 0.94 | 1.16 | 1.12 |
| 0.5 | 1.6 | 0.73 | 0.285 | 0.93 | 1.68 | 1.13 |
| 0.8 | 0.274 | 0.765 | 0.285 | 0.99 | 0.53 | 1.61 |
| 0.8 | 0.6 | 0.75 | 0.264 | 0.95 | 0.82 | 1.63 |
| 0.8 | 0.8 | 0.745 | 0.262 | 0.95 | 0.99 | 1.63 |
| 0.8 | 1.0 | 0.74 | 0.265 | 0.94 | 1.16 | 1.63 |
| 0.8 | 1.6 | 0.73 | 0.283 | 0.93 | 1.68 | 1.64 |
| 1.0 | 0.274 | 0.765 | 0.287 | 0.99 | 0.53 | 1.95 |
| 1.0 | 0.6 | 0.75 | 0.265 | 0.95 | 0.82 | 1.97 |
| 1.0 | 0.8 | 0.745 | 0.264 | 0.95 | 0.99 | 1.97 |
| 1.0 | 1.0 | 0.74 | 0.266 | 0.94 | 1.16 | 1.98 |
| 1.0 | 1.6 | 0.73 | 0.284 | 0.93 | 1.68 | 1.99 |
| 1.5 | 0.274 | 0.765 | 0.295 | 0.99 | 0.53 | 2.8 |
| 1.5 | 0.6 | 0.75 | 0.274 | 0.95 | 0.82 | 2.82 |
| 1.5 | 0.8 | 0.745 | 0.272 | 0.95 | 0.99 | 2.83 |
| 1.5 | 1.0 | 0.74 | 0.275 | 0.94 | 1.16 | 2.84 |
| 1.5 | 1.6 | 0.73 | 0.292 | 0.93 | 1.68 | 2.85 |
| 2.0 | 0.274 | 0.76 | 0.304 | 0.98 | 0.53 | 3.65 |
| 2.0 | 0.6 | 0.75 | 0.284 | 0.95 | 0.82 | 3.67 |
| 2.0 | 0.8 | 0.745 | 0.283 | 0.95 | 0.99 | 3.68 |
| 2.0 | 1.0 | 0.74 | 0.285 | 0.94 | 1.16 | 3.69 |
| 2.0 | 1.6 | 0.73 | 0.302 | 0.93 | 1.68 | 3.71 |

TABLE S12
| species | n | body_mass_kg | median_Sigma | median_mean_WSS_Pa |
|---|---|---|---|---|
| Mus musculus | 6 | 0.022 | 1.687 | 5.884 |
| Rattus norvegicus | 13 | 0.33 | 1.246 | 5.647 |
| Felis catus | 1 | 2.9 | 0.416 | 6.665 |
| Oryctolagus cuniculus | 11 | 3.5 | 0.944 | 2.259 |
| Macaca fascicularis | 2 | 5.8 | 2.286 | 1.519 |
| Canis familiaris | 5 | 24.0 | 1.562 | 1.957 |
| Homo sapiens | 43 | 58.0 | 0.851 | 1.474 |
| Equus caballus | 8 | 498.0 | 1.536 | 1.229 |
| Bos taurus | 3 | 508.0 | 1.121 | 1.622 |

TABLE S13
| viscosity | b | rms_log_sigma |
|---|---|---|
| constant 4 mPa s (main) | 0.74 | 0.276 |
| whole-blood viscosity measured in each species (Windberger et al. 2003, 94 s-1), relative to human | 0.76 | 0.277 |
| Pries et al. 1992, in vitro, by diameter | 0.785 | 0.289 |
| Pries & Secomb 2005, in vivo (asymptotic layer, D50 = 100 um), by diameter | 0.775 | 0.287 |
| species-specific, random, sd 10% (human fixed), 500 draws | 0.740 (2.5-97.5%: 0.720-0.760) |  |
| species-specific, random, sd 20% (human fixed), 500 draws | 0.740 (2.5-97.5%: 0.705-0.775) |  |

TABLE S14
| added_radius_error_sd_pct | mean_b | shift_in_b | b_2p5 | b_97p5 |
|---|---|---|---|---|
| 5.0 | 0.737 | -0.003 | 0.71 | 0.7676249999999999 |
| 10.0 | 0.729 | -0.011 | 0.67 | 0.78 |
| 20.0 | 0.713 | -0.027 | 0.617375 | 0.8076249999999999 |

