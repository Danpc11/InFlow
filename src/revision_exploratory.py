#!/usr/bin/env python3
"""Exploratory analyses of the limitation at high pulsatility and high heart rate (revision; not part of the main model).

(1) In vitro (Feaver et al. 2013, 20 waveforms): does a sublinear or saturating weight on the first harmonic describe
    NF-kB better than the linear law S = A0 + w1 A1?  Leave-one-out error and AICc are reported.
(2) Range: first-harmonic amplitude of wall shear in the 92 in vivo measurements against the range tested in vitro.
(3) In vivo, exploratory: (a) saturating harmonic term with the amplitude scale As scanned; (b) first-harmonic weight
    that falls with heart frequency, w1(f) = w1 sqrt(1 + (f_h/fc)^2) / sqrt(1 + (f/fc)^2), f_h = 70/60 Hz, fc scanned.
    As and fc are chosen on the cross-species data, so these fits are descriptive, not tests.

    python3 src/revision_exploratory.py --out results
"""
import argparse, os, sys, io, contextlib, runpy
import numpy as np, pandas as pd
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(); ap.add_argument("--out", default="results"); a, _ = ap.parse_known_args()
os.makedirs(a.out, exist_ok=True)
argv = sys.argv; sys.argv = ["revision_analysis.py", "--out", a.out, "--boot", "200", "--mc", "20"]
with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(os.path.join(HERE, "revision_analysis.py"), run_name="__main__")
sys.argv = argv
g = lambda k: ns[k]
BG, K, ALL, fit, rms, A_matrix, log_tau0_cal, G_tube, alpha = (g(k) for k in ("BG", "K", "ALL", "fit", "rms", "A_matrix", "log_tau0_cal", "G_tube", "alpha"))
ph_v, PHI_CCA, W1, MU, rS, QS, Mm, species, study, is_aorta, is_limb, is_cca, D = (g(k) for k in
    ("ph_v", "PHI_CCA", "W1", "MU", "rS", "QS", "Mm", "species", "study", "is_aorta", "is_limb", "is_cca", "D"))
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)

# ------------------------------------------------------------------ (1) in vitro
F = pd.read_csv(os.path.join(HERE, "..", "data", "feaver2013_tableS1.tsv"), sep="\t")
y = F.NFkB_obs.values; A0, A1 = F.A0.values, F.A1.values; n = len(y); sst = ((y - y.mean()) ** 2).sum()
LAWS = {"linear: A0 + w A1": (lambda q, a0, a1: a0 + abs(q[0]) * a1, [3.0]),
        "power: A0 + w A1^p": (lambda q, a0, a1: a0 + abs(q[0]) * a1 ** abs(q[1]), [3.0, 1.0]),
        "saturating: A0 + w As (1 - exp(-A1/As))": (lambda q, a0, a1: a0 + abs(q[0]) * abs(q[1]) * (1 - np.exp(-a1 / abs(q[1]))), [3.0, 5.0])}


def fit_law(fun, q0, idx):
    def res(p):
        return p[1] + (p[0] - p[1]) * np.exp(-fun(p[3:], A0[idx], A1[idx]) / abs(p[2])) - y[idx]
    best = None
    for s0 in (1, 3, 10):
        for sc in (1.0, 0.5, 2.0):
            r = least_squares(res, [3.8, 1.3, s0] + [v * sc for v in q0], max_nfev=4000)
            if best is None or r.cost < best.cost: best = r
    return best


rows = []
for nm, (fun, q0) in LAWS.items():
    r = fit_law(fun, q0, np.arange(n)); rss = 2 * r.cost; k = 3 + len(q0)
    loo = []
    for i in range(n):
        idx = np.delete(np.arange(n), i); ri = fit_law(fun, q0, idx); p = ri.x
        loo.append(p[1] + (p[0] - p[1]) * np.exp(-fun(p[3:], A0[i:i + 1], A1[i:i + 1])[0] / abs(p[2])) - y[i])
    rows.append(dict(law=nm, parameters=k, R2=round(1 - rss / sst, 3), AICc=round(n * np.log(rss / n) + 2 * k + 2 * k * (k + 1) / (n - k - 1), 2),
                     rms_leave_one_out=round(float(np.sqrt(np.mean(np.square(loo)))), 3), fitted=str(np.round(np.abs(r.x), 3).tolist())))
T1 = pd.DataFrame(rows); T1.to_csv(os.path.join(a.out, "revision_exploratory_in_vitro.tsv"), sep="\t", index=False)
print("(1) In vitro sensing laws, NF-kB in 20 waveforms (amplitudes in dyn/cm2; fitted = N0, Ninf, S*, w, extra)\n", T1.to_string(index=False))
print(f"    levels tested in vitro: A0 {sorted(set(A0))}; A1 {sorted(set(A1))} dyn/cm2")

# ------------------------------------------------------------------ (2) range in vivo against in vitro
hr = 70.0 * (Mm / 70.0) ** -0.25; Gd = G_tube(alpha(rS, hr)); tau = 4 * MU * QS / (np.pi * rS ** 3)       # Pa
t1 = 10 * tau * ph_v * Gd; t0 = 10 * tau                                                                   # dyn/cm2
terr = np.where(is_aorta, "aorta", np.where(is_limb, "limb", np.where(is_cca, "common carotid", "other low resistance")))
R = pd.DataFrame({"territory": terr, "species": species, "A0": t0, "A1": t1})
print(f"\n(2) First harmonic of wall shear in vivo (vessel-matched phi1), dyn/cm2: median {np.median(t1):.1f}, range {t1.min():.1f}-{t1.max():.0f}; "
      f"{(t1 > A1.max()).sum()} of {len(t1)} measurements exceed the largest amplitude tested in vitro ({A1.max()} dyn/cm2); "
      f"mean shear exceeds the largest in vitro mean ({A0.max()}) in {(t0 > A0.max()).sum()}")
T2 = R.groupby("territory").agg(n=("A1", "size"), median_mean_shear=("A0", "median"), median_first_harmonic=("A1", "median"), max_first_harmonic=("A1", "max")).round(1)
T2s = R.groupby("species").agg(n=("A1", "size"), median_mean_shear=("A0", "median"), median_first_harmonic=("A1", "median")).round(1)
T2.to_csv(os.path.join(a.out, "revision_exploratory_harmonic_range.tsv"), sep="\t"); print(T2.to_string()); print(T2s.to_string())

# ------------------------------------------------------------------ (3) in vivo, exploratory
Av, _ = A_matrix(W1, ph_v); Cv = log_tau0_cal(W1, phi_low=PHI_CCA)
hc = (species == "Homo sapiens") & is_cca; RC, QC = np.median(rS[hc]), np.median(QS[hc]); tauC = 4 * MU * QC / (np.pi * RC ** 3)
GC = G_tube(alpha(np.array([RC]), 70.0))[0]
lin = np.log10(tau * (1 + W1 * ph_v * Gd)); linC = np.log10(tauC * (1 + W1 * PHI_CCA * GC))


def evaluate(logS, logSC, label, extra):
    A = Av - lin[None, :] + logS[None, :]; Cc = Cv - linC + logSC
    i, lt = fit(A, K, ALL, Cc); e = A[i] - K[i] * lt
    return dict(law=label, **extra, b=BG[i], rms_log_sigma=round(rms(e), 3), median_Sigma_aorta=round(10 ** np.median(e[is_aorta]), 2),
                median_Sigma_limb=round(10 ** np.median(e[is_limb]), 2), median_Sigma_common_carotid=round(10 ** np.median(e[is_cca]), 2),
                median_Sigma_other=round(10 ** np.median(e[~(is_aorta | is_limb | is_cca)]), 2),
                Sigma_mouse_rat_aorta=str([round(float(10 ** v), 2) for v in e[is_aorta & np.isin(species, ["Mus musculus", "Rattus norvegicus"])]]))


rows = [evaluate(lin, linC, "linear (main model)", dict(parameter=""))]
rows.append(evaluate(np.log10(tau), np.log10(tauC), "mean shear only (w1 = 0)", dict(parameter="")))
x = tau * ph_v * Gd; xC = tauC * PHI_CCA * GC                                   # first harmonic, Pa
for As in (0.3, 0.5, 1.0, 2.0, 5.0):                                           # Pa
    h = lambda v: As * (1 - np.exp(-v / As))
    rows.append(evaluate(np.log10(tau + W1 * h(x)), np.log10(tauC + W1 * h(xC)), "saturating first harmonic", dict(parameter=f"As = {As} Pa")))
f = hr / 60.0; fh = 70.0 / 60.0
for fc in (1.0, 2.0, 3.0, 5.0, 10.0):                                          # Hz
    wf = W1 * np.sqrt(1 + (fh / fc) ** 2) / np.sqrt(1 + (f / fc) ** 2)
    rows.append(evaluate(np.log10(tau * (1 + wf * ph_v * Gd)), linC, "weight falling with heart frequency", dict(parameter=f"fc = {fc} Hz")))
T3 = pd.DataFrame(rows); T3.to_csv(os.path.join(a.out, "revision_exploratory_in_vivo.tsv"), sep="\t", index=False)
print("\n(3) In vivo, exploratory (vessel- and species-matched phi1; tau0 calibrated on the human common carotid)\n", T3.to_string(index=False))
print("heart frequency (Hz) by species:", {s.split()[0]: round(float(np.median(f[species == s])), 1) for s in np.unique(species)})
