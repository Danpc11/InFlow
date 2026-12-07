#!/usr/bin/env python3
"""Revision analyses requested by the referee (R1).

  R1.1  leave-one-species-out and leave-one-study-out cross-validation of the target law against allometric
        regressions of log Q on log r (tau0 and b re-estimated in every fold)
  R1.2  body-mass exponents of mean shear by artery: data, model, West-Brown-Enquist
  R1.3  paired cluster bootstrap (by study, by species) of rms log10 Sigma, w1 = 0 versus w1 = 2.9,
        over all measurements and over the large-alpha subset
  R1.4  sensitivity of b to the first harmonic of flow by territory (aorta separated from limb arteries)
  R1.5  species and territory medians of Sigma
  R1.7  sensitivity to blood viscosity
  R1.8  sensitivity of b to measurement error in radius

The tree of the main text is used in closed form. Generation g carries Q0/2^g over a length L0 2^(-g/3), so
l = L0 (Q/Q0)^(1/3), and the rest point S = tau* gives, at radius r,
    Q^(1-(b-1)/6) = pi tau0 r^(2+b) L0^((b-1)/2) Q0^(-(b-1)/6) / (4 mu [1 + w1 phi1 G(alpha)]).
This reproduces src/canonical_results.py (b = 0.675, rms log10 Sigma = 0.273) without interpolation.

    python3 src/revision_analysis.py --out results [--boot 2000]
"""
import argparse, os, sys
import numpy as np, pandas as pd
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sigma_exact_lib import G_tube

ap = argparse.ArgumentParser()
ap.add_argument("--out", default="results"); ap.add_argument("--boot", type=int, default=2000)
ap.add_argument("--mc", type=int, default=500)
a, _ = ap.parse_known_args()
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(a.out, exist_ok=True)

MU, RHO = 4e-3, 1060.0
Q_H, M_H, HR_H, L0_H = 88e-6, 70.0, 70.0, 0.30
W1, PHI_LOW, PHI_LIMB = 2.9, 0.274, 0.8      # PHI_LOW, PHI_LIMB: values of the first submission (comparison only)
CALPHI = PHI_LOW                               # phi1 at the calibration vessel (human common carotid); reset below
AORTA = {"abdominal aorta", "supraceliac aorta"}
LIMB = {"femoral", "superficial femoral", "brachial", "iliac", "interdigital", "lateral digital"}
LN10 = np.log(10)

D = pd.read_csv(os.path.join(HERE, "..", "data", "seymour2019_points.tsv"), sep="\t")
D["artery"] = D.artery.str.strip()
n = len(D)
Mm = D.M.values.astype(float); rS = D.r.values / 100; QS = D.Q.values * 1e-6
is_aorta = D.artery.isin(AORTA).values; is_limb = D.artery.isin(LIMB).values
high = is_aorta | is_limb                       # the "limb" territory of the submitted version includes the aorta
study = D.study.values; species = D.species.values
BG = np.round(np.arange(0.40, 1.0001, 0.005), 3)      # grid of b


def phis_of(phi_low=PHI_LOW, phi_limb=PHI_LIMB, phi_aorta=None):
    p = np.where(is_limb, phi_limb, phi_low)
    return np.where(is_aorta, phi_limb if phi_aorta is None else phi_aorta, p)


def alpha(r, hr, mu=MU):
    return r * np.sqrt(2 * np.pi * hr / 60 * RHO / mu)


def A_matrix(w, phis, phi_low=PHI_LOW, mu=MU, r=None, Q=None, bgrid=BG):
    """log10 Sigma of every measurement at tau0 = 1, for every b of the grid (rows). With tau0,
    log10 Sigma = A - kappa(b) log10 tau0, kappa = 1 / (1 - (b-1)/6)."""
    r = rS if r is None else r; Q = QS if Q is None else Q
    mu = np.broadcast_to(np.asarray(mu, float), r.shape)
    hr = HR_H * (Mm / M_H) ** -0.25
    G = G_tube(alpha(r, hr, mu))
    tau = 4 * mu * Q / (np.pi * r ** 3)
    Q0 = Q_H * (Mm / M_H) ** 0.75; L0 = L0_H * (Mm / M_H) ** (1 / 3)
    sf_low = 1 + w * phi_low * G
    A = np.empty((len(bgrid), len(r))); kap = np.empty(len(bgrid))
    for i, b in enumerate(bgrid):
        e = b - 1; k = 1 - e / 6
        lnQt = (np.log(np.pi) + (2 + b) * np.log(r) + e / 2 * np.log(L0) - e / 6 * np.log(Q0) - np.log(4 * mu * sf_low)) / k
        lnl = np.log(L0) + (lnQt - np.log(Q0)) / 3
        A[i] = np.log10(tau * (1 + w * phis * G)) - (e * np.log(r) + e / 2 * lnl) / LN10
        kap[i] = 1 / k
    return A, kap


def log_tau0_cal(w, idx=None, phi_low=None, r=None, Q=None, bgrid=BG):
    """log10 tau0 that places the median human common carotid (of the rows idx) at Sigma = 1."""
    r = rS if r is None else r; Q = QS if Q is None else Q; phi_low = CALPHI if phi_low is None else phi_low
    m = (species == "Homo sapiens") & (D.artery.values == "common carotid")
    if idx is not None:
        mm = np.zeros(n, bool); mm[idx] = True; m &= mm
    if not m.any():
        return None
    RC, QC = np.median(r[m]), np.median(Q[m])
    LC = L0_H * (QC / Q_H) ** (1 / 3)
    sf = 1 + w * phi_low * G_tube(alpha(np.array([RC]), HR_H))[0]
    e = bgrid - 1
    return np.log10(4 * MU * QC / (np.pi * RC ** 3) * sf) - (e * np.log10(RC) + e / 2 * np.log10(LC))


def fit(A, kap, idx, lt0=None):
    """Best b on rows idx. lt0 = calibrated log10 tau0 per b, or None to fit tau0 by least squares.
    Returns index of b, log10 tau0 at that b."""
    if lt0 is None:
        lt = A[:, idx].mean(1) / kap
    else:
        lt = lt0
    E = A[:, idx] - (kap * lt)[:, None]
    i = int((E ** 2).mean(1).argmin())
    return i, float(lt[i])


rms = lambda x: float(np.sqrt(np.mean(np.asarray(x) ** 2)))
ALL = np.arange(n)
out = {}

# ---------------------------------------------------------------- baseline (reproduces the submitted numbers)
PH_SUB = phis_of()                                   # first submission: 0.274 low resistance, 0.8 limb and aorta
# main configuration: phi1 measured by vessel and, for the infrarenal aorta, by species (data/phi1_by_vessel.tsv)
PV = pd.read_csv(os.path.join(HERE, "..", "data", "phi1_by_vessel.tsv"), sep="\t").set_index("vessel").phi1
artv = D.artery.values; is_cca = artv == "common carotid"
PH = np.full(n, float(PV.iloc[1]))
PH[is_cca] = PV["common carotid"]; PH[artv == "supraceliac aorta"] = PV["supraceliac aorta"]
PH[artv == "abdominal aorta"] = PV["abdominal aorta"]; PH[is_limb] = PV["limb arteries"]
for key_, sp_ in (("abdominal aorta, rat", "Rattus norvegicus"), ("abdominal aorta, mouse", "Mus musculus")):
    PH[(artv == "abdominal aorta") & (species == sp_)] = PV[key_]
PHI_CCA = float(PV["common carotid"]); CALPHI = PHI_CCA
A29, K = A_matrix(W1, PH); A0, _ = A_matrix(0.0, PH)
C29, C0 = log_tau0_cal(W1), log_tau0_cal(0.0)
i29, lt29 = fit(A29, K, ALL, C29); E29 = A29[i29] - K[i29] * lt29
i0, lt0_ = fit(A0, K, ALL, C0); E0 = A0[i0] - K[i0] * lt0_
iM = int(np.where(BG == 1.0)[0][0]); EM = A0[iM] - K[iM] * C0[iM]
hr = HR_H * (Mm / M_H) ** -0.25; ALPHA = alpha(rS, hr); big = ALPHA > 2; big3 = ALPHA > 3
print(f"baseline: b = {BG[i29]:.3f}, rms log10 Sigma = {rms(E29):.3f}; w1 = 0: b = {BG[i0]:.3f}, rms = {rms(E0):.3f}; "
      f"Murray: rms = {rms(EM):.3f}; n(alpha > 2) = {big.sum()}, n(alpha > 3) = {big3.sum()}")
i675 = int(np.where(BG == 0.675)[0][0])
print(f"at b = 0.675: rms = {rms(A29[i675] - K[i675] * C29[i675]):.3f} (canonical_results.py: 0.273)")

# ---------------------------------------------------------------- R1.1 cross-validation
x = np.log10(rS); y = np.log10(QS); lm = np.log10(Mm)


def ols_pred(X, tr, te):
    beta, *_ = np.linalg.lstsq(X[tr], y[tr], rcond=None)
    return y[te] - X[te] @ beta


X1 = np.c_[np.ones(n), x]; X2 = np.c_[np.ones(n), x, x ** 2]; X3 = np.c_[np.ones(n), x, lm]


def model_pred(A, w, tr, te, mode):
    if mode == "murray":
        c = log_tau0_cal(0.0, tr)
        if c is None:                                   # no human carotid in the training rows: fit tau0
            return A[iM, te] - A[iM, tr].mean()
        return A[iM, te] - K[iM] * c[iM]
    c = log_tau0_cal(w, tr) if mode == "cal" else None
    i, lt = fit(A, K, tr, c)
    return A[i, te] - K[i] * lt, BG[i]


MODELS = [("Murray's law (b = 1, mean shear; tau0 calibrated)", 0),
          ("Target law, mean shear only (w1 = 0); b fitted, tau0 calibrated", 1),
          ("Target law, mean shear only (w1 = 0); b and tau0 fitted", 2),
          ("Target law, first harmonic (w1 = 2.9); b fitted, tau0 calibrated", 1),
          ("Target law, first harmonic (w1 = 2.9); b and tau0 fitted", 2),
          ("Allometric regression, log Q on log r", 2),
          ("Quadratic regression, log Q on log r", 3),
          ("Regression, log Q on log r and log M", 3)]


def cv(groups):
    res = {m[0]: np.empty(n) for m in MODELS}; bfold = []
    for g in np.unique(groups):
        te = np.where(groups == g)[0]; tr = np.where(groups != g)[0]
        res[MODELS[0][0]][te] = model_pred(A0, 0.0, tr, te, "murray")
        res[MODELS[1][0]][te], _ = model_pred(A0, 0.0, tr, te, "cal")
        res[MODELS[2][0]][te], _ = model_pred(A0, 0.0, tr, te, "free")
        res[MODELS[3][0]][te], b1 = model_pred(A29, W1, tr, te, "cal")
        res[MODELS[4][0]][te], b2 = model_pred(A29, W1, tr, te, "free")
        res[MODELS[5][0]][te] = ols_pred(X1, tr, te)
        res[MODELS[6][0]][te] = ols_pred(X2, tr, te)
        res[MODELS[7][0]][te] = ols_pred(X3, tr, te)
        bfold.append((g, len(te), b1, b2))
    return res, pd.DataFrame(bfold, columns=["left_out", "n", "b_tau0_calibrated", "b_tau0_fitted"])


insample = {MODELS[0][0]: EM, MODELS[1][0]: E0, MODELS[3][0]: E29,
            MODELS[5][0]: ols_pred(X1, ALL, ALL), MODELS[6][0]: ols_pred(X2, ALL, ALL), MODELS[7][0]: ols_pred(X3, ALL, ALL)}
for nm, Am in ((MODELS[2][0], A0), (MODELS[4][0], A29)):
    i, lt = fit(Am, K, ALL, None); insample[nm] = Am[i] - K[i] * lt
    print(f"{nm}: b = {BG[i]:.3f}")
beta1, *_ = np.linalg.lstsq(X1, y, rcond=None)
print(f"allometric regression: log10 Q = {beta1[0]:.3f} + {beta1[1]:.3f} log10 r (SI units); 2 + b = {2 + BG[i29]:.3f}")
cv_sp, bf_sp = cv(species); cv_st, bf_st = cv(study)
rows = []
for nm, k in MODELS:
    rows.append(dict(model=nm, fitted_parameters=k, rms_in_sample=round(rms(insample[nm]), 3),
                     rms_leave_one_species_out=round(rms(cv_sp[nm]), 3), rms_leave_one_study_out=round(rms(cv_st[nm]), 3),
                     factor_leave_one_species_out=round(10 ** rms(cv_sp[nm]), 2),
                     rms_LOSO_alpha_gt3=round(rms(cv_sp[nm][big3]), 3), rms_LOSO_alpha_le3=round(rms(cv_sp[nm][~big3]), 3)))
T1 = pd.DataFrame(rows); T1.to_csv(os.path.join(a.out, "revision_R1_1_cross_validation.tsv"), sep="\t", index=False)
bf_sp.to_csv(os.path.join(a.out, "revision_R1_1_b_by_left_out_species.tsv"), sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print("\nR1.1 cross-validation (rms of log10 measured/predicted flow)\n", T1.to_string(index=False))
print("\nb with each species left out\n", bf_sp.to_string(index=False))
print(f"b with each study left out: tau0 calibrated {bf_st.b_tau0_calibrated.min():.3f}-{bf_st.b_tau0_calibrated.max():.3f}; "
      f"tau0 fitted {bf_st.b_tau0_fitted.min():.3f}-{bf_st.b_tau0_fitted.max():.3f}")
# per-species out-of-sample error
ps = pd.DataFrame({"species": species, "target_law": cv_sp[MODELS[3][0]], "allometric": cv_sp[MODELS[5][0]], "murray": cv_sp[MODELS[0][0]]})
PS = ps.groupby("species").agg(n=("target_law", "size"), rms_target_law=("target_law", rms), rms_allometric=("allometric", rms),
                               rms_murray=("murray", rms)).round(3)
PS.to_csv(os.path.join(a.out, "revision_R1_1_error_by_left_out_species.tsv"), sep="\t")
print("\nout-of-sample error by left-out species\n", PS.to_string())

# ---------------------------------------------------------------- R1.3 paired cluster bootstrap
rng = np.random.default_rng(23)
A29n, _ = A_matrix(W1, phis_of(phi_limb=PHI_LOW)); C29n = log_tau0_cal(W1, phi_low=PHI_LOW); A0n = A0      # one phi1 for all arteries: isolates G(alpha)


def paired(groups, Aw, Cw, free, refit=True):
    u = np.unique(groups); gi = [np.where(groups == k)[0] for k in u]
    d_all, d_big, d_big3 = [], [], []
    for _ in range(a.boot):
        idx = np.concatenate([gi[j] for j in rng.integers(0, len(u), len(u))])
        e = []
        for Am, Cm, ifix in ((A0, C0, i0), (Aw, Cw, i29)):
            if refit:
                i, lt = fit(Am, K, idx, None if free else Cm)
            else:
                i = ifix; lt = Am[i, idx].mean() / K[i] if free else Cm[i]
            e.append(Am[i, idx] - K[i] * lt)
        bb = big[idx]; b3 = big3[idx]
        d_all.append(rms(e[0]) - rms(e[1]))
        d_big.append(rms(e[0][bb]) - rms(e[1][bb]) if bb.any() else np.nan)
        d_big3.append(rms(e[0][b3]) - rms(e[1][b3]) if b3.any() else np.nan)
    return np.array(d_all), np.array(d_big), np.array(d_big3)


def point(Aw, Cw, free):
    e = []
    for Am, Cm in ((A0, C0), (Aw, Cw)):
        i, lt = fit(Am, K, ALL, None if free else Cm); e.append(Am[i] - K[i] * lt)
    return rms(e[0]), rms(e[1]), rms(e[0][big]), rms(e[1][big]), rms(e[0][big3]), rms(e[1][big3])


rows = []
for lab, Aw, Cw in (("phi1 by vessel and species (measured)", A29, C29), ("one phi1 for all arteries (0.27)", A29n, C29n)):
    for free in (False, True):
        p = point(Aw, Cw, free)
        for gname, groups in (("study", study), ("species", species)):
            da, db, d3 = paired(groups, Aw, Cw, free)
            for sub, d, p0, p1 in (("all 92", da, p[0], p[1]), (f"alpha > 2 (n = {big.sum()})", db, p[2], p[3]),
                                   (f"alpha > 3 (n = {big3.sum()})", d3, p[4], p[5])):
                d = d[~np.isnan(d)]
                rows.append(dict(phi1=lab, tau0="fitted" if free else "calibrated", resampled=gname, subset=sub,
                                 rms_w1_0=round(p0, 3), rms_w1_2p9=round(p1, 3), difference=round(p0 - p1, 3),
                                 CI95_low=round(float(np.percentile(d, 2.5)), 3), CI95_high=round(float(np.percentile(d, 97.5)), 3),
                                 frac_resamples_diff_le_0=round(float((d <= 0).mean()), 3)))
T3 = pd.DataFrame(rows); T3.to_csv(os.path.join(a.out, "revision_R1_3_paired_bootstrap.tsv"), sep="\t", index=False)
print("\nR1.3 paired cluster bootstrap, rms(w1 = 0) - rms(w1 = 2.9); b refitted for each law in every resample\n", T3.to_string(index=False))

# bootstrap CI of b on the fine grid, tau0 calibrated and tau0 fitted; paired comparison of out-of-sample errors
ifree = fit(A29, K, ALL, None)[0]
eT, eA = cv_st[MODELS[3][0]], cv_st[MODELS[5][0]]; eTs, eAs = cv_sp[MODELS[3][0]], cv_sp[MODELS[5][0]]
for gname, groups in (("study", study), ("species", species)):
    u = np.unique(groups); gi = [np.where(groups == k)[0] for k in u]; bs, bf, dc, dcs = [], [], [], []
    for _ in range(a.boot):
        idx = np.concatenate([gi[j] for j in rng.integers(0, len(u), len(u))])
        bs.append(BG[fit(A29, K, idx, C29)[0]]); bf.append(BG[fit(A29, K, idx, None)[0]])
        dc.append(rms(eA[idx]) - rms(eT[idx])); dcs.append(rms(eAs[idx]) - rms(eTs[idx]))
    print(f"b, 95% CI by {gname}: tau0 calibrated {BG[i29]:.3f} ({np.percentile(bs, 2.5):.3f}-{np.percentile(bs, 97.5):.3f}); "
          f"tau0 fitted {BG[ifree]:.3f} ({np.percentile(bf, 2.5):.3f}-{np.percentile(bf, 97.5):.3f}); fraction of resamples with b >= 1: "
          f"{np.mean(np.array(bs) >= 0.999):.3f} / {np.mean(np.array(bf) >= 0.999):.3f}")
    print(f"   out-of-sample rms, allometric regression minus target law (w1 = 2.9, tau0 calibrated), resampling {gname}: "
          f"leave-one-study-out {rms(eA) - rms(eT):+.3f} ({np.percentile(dc, 2.5):+.3f} to {np.percentile(dc, 97.5):+.3f}); "
          f"leave-one-species-out {rms(eAs) - rms(eTs):+.3f} ({np.percentile(dcs, 2.5):+.3f} to {np.percentile(dcs, 97.5):+.3f})")

# ---------------------------------------------------------------- R1.5 species and territory medians
S = pd.DataFrame({"species": species, "M": Mm, "artery": D.artery.values, "logS": E29, "logtau": np.log10(4 * MU * QS / (np.pi * rS ** 3)),
                  "territory": np.where(is_aorta, "aorta", np.where(is_limb, "limb", "low resistance"))})
T5 = S.groupby("species").agg(n=("logS", "size"), body_mass_kg=("M", "median"), median_Sigma=("logS", lambda v: 10 ** np.median(v)),
                              median_mean_WSS_Pa=("logtau", lambda v: 10 ** np.median(v))).sort_values("body_mass_kg").round(3)
T5.to_csv(os.path.join(a.out, "revision_R1_5_sigma_by_species.tsv"), sep="\t")
print("\nR1.5 Sigma by species\n", T5.to_string())
ms = T5.median_Sigma; mt = T5.median_mean_WSS_Pa
print(f"species medians: Sigma {ms.min():.2f}-{ms.max():.2f} ({ms.max() / ms.min():.1f}-fold); mean WSS {mt.min():.2f}-{mt.max():.2f} Pa "
      f"({mt.max() / mt.min():.1f}-fold); species with n >= 5: Sigma {ms[T5.n >= 5].min():.2f}-{ms[T5.n >= 5].max():.2f}")
print(f"sd log10 Sigma = {E29.std():.3f}; sd log10 WSS = {S.logtau.std(ddof=0):.3f}; variance removed = {100 * (1 - E29.var() / S.logtau.var(ddof=0)):.0f}%")
print("between-species share of variance: log WSS %.2f, log Sigma %.2f" % tuple(
    S.groupby("species")[c].transform("mean").var(ddof=0) / S[c].var(ddof=0) for c in ("logtau", "logS")))
big5 = T5.n >= 5
print(f"species with n >= 5: median WSS {mt[big5].min():.2f}-{mt[big5].max():.2f} Pa ({mt[big5].max() / mt[big5].min():.1f}-fold); "
      f"median Sigma {ms[big5].min():.2f}-{ms[big5].max():.2f} ({ms[big5].max() / ms[big5].min():.1f}-fold)")
u = np.unique(study); gi = [np.where(study == k)[0] for k in u]
for nm, v in (("log10 WSS", S.logtau.values), ("log10 Sigma", E29)):
    sl = [np.polyfit(lm[ix], v[ix], 1)[0] for ix in (np.concatenate([gi[j] for j in rng.integers(0, len(u), len(u))]) for _ in range(a.boot))]
    print(f"slope of {nm} on log10 M: {np.polyfit(lm, v, 1)[0]:+.3f} (95% CI by study {np.percentile(sl, 2.5):+.3f} to {np.percentile(sl, 97.5):+.3f})")
print(S.groupby("territory").logS.agg(n="size", median_Sigma=lambda v: 10 ** np.median(v)).round(2).to_string())

# ---------------------------------------------------------------- R1.4 sensitivity to phi1 by territory
rows = []
for pa in (0.274, 0.5, 0.8, 1.0, 1.5, 2.0):
    for pl in (0.274, 0.6, 0.8, 1.0, 1.6):
        phx = PH.copy(); phx[is_limb] = pl; phx[is_aorta] = pa; Ax, _ = A_matrix(W1, phx); i, lt = fit(Ax, K, ALL, C29); e = Ax[i] - K[i] * lt
        rows.append(dict(phi1_aorta=pa, phi1_limb=pl, b=BG[i], rms_log_sigma=round(rms(e), 3),
                         median_Sigma_low=round(10 ** np.median(e[~high]), 2), median_Sigma_limb=round(10 ** np.median(e[is_limb]), 2),
                         median_Sigma_aorta=round(10 ** np.median(e[is_aorta]), 2)))
T4 = pd.DataFrame(rows); T4.to_csv(os.path.join(a.out, "revision_R1_4_phi1_sensitivity.tsv"), sep="\t", index=False)
print(f"\nR1.4 sensitivity to phi1 (n: low {int((~high).sum())}, limb {int(is_limb.sum())}, aorta {int(is_aorta.sum())})\n", T4.to_string(index=False))
print(f"b over the grid: {T4.b.min():.3f}-{T4.b.max():.3f}")
rows = []
for pl_ in (0.15, 0.274, 0.4, 0.577, 0.8, 1.0):                  # phi1 used to build the trees (low-resistance territory)
    Ax, _ = A_matrix(W1, phis_of(phi_low=pl_), phi_low=pl_); cx = log_tau0_cal(W1, phi_low=pl_); i, lt = fit(Ax, K, ALL, cx)
    b = BG[i]; e = b - 1; k = 1 - e / 6
    rr = np.exp(np.linspace(np.log(0.75e-3), np.log(2e-3), 200)); sf = 1 + W1 * pl_ * G_tube(alpha(rr, 70.0))
    lnQ = ((2 + b) * np.log(rr) - np.log(sf)) / k
    rows.append(dict(phi1_low=pl_, b=b, rms_log_sigma=round(rms(Ax[i] - K[i] * lt), 3),
                     coronary_flow_diameter_exponent=round(float(np.polyfit(np.log(rr), lnQ, 1)[0]), 2)))
T4b = pd.DataFrame(rows); T4b.to_csv(os.path.join(a.out, "revision_R1_4_phi1_low_sensitivity.tsv"), sep="\t", index=False)
print("\nphi1 of the low-resistance territory (also used for coronary-sized vessels, r 0.75-2 mm)\n", T4b.to_string(index=False))

# ---------------------------------------------------------------- R1.2 body-mass exponents of mean shear
b = BG[i29]; tau0 = 10 ** lt29


def tree_r(M, frac, phi, w=W1, b=None, tau0=None):
    b = BG[i29] if b is None else b; tau0 = 10 ** lt29 if tau0 is None else tau0
    Q0 = Q_H * (M / M_H) ** 0.75; L0 = L0_H * (M / M_H) ** (1 / 3); h = HR_H * (M / M_H) ** -0.25
    Q = frac * Q0; l = L0 * frac ** (1 / 3)
    f = lambda lr: np.log(4 * MU * Q / (np.pi * np.exp(3 * lr)) * (1 + w * phi * G_tube(alpha(np.exp(lr), h))[0])) - \
        np.log(tau0 * np.exp(lr) ** (b - 1) * l ** ((b - 1) / 2))
    r = np.exp(brentq(f, np.log(1e-7), np.log(1.0)))
    return r, 4 * MU * Q / (np.pi * r ** 3)


Mg = np.exp(np.linspace(np.log(0.023), np.log(652), 40)); rows = []
for art, frac, phi, names in (("abdominal aorta", 0.30, float(PV["abdominal aorta"]), AORTA), ("common carotid", 0.082, PHI_CCA, {"common carotid"}),
                              ("internal carotid", 0.05, PHI_LOW, {"internal carotid"}), ("femoral", 0.041, float(PV["limb arteries"]), {"femoral"})):
    rt = np.array([tree_r(M, frac, phi) for M in Mg]); rt0 = np.array([tree_r(M, frac, phi, 0.0, BG[i0], 10 ** lt0_) for M in Mg])
    m = D.artery.isin(names).values; ok = m.sum() >= 4 and len(set(species[m])) >= 3
    sl = lambda yy: float(np.polyfit(np.log(Mm[m]), np.log(yy[m]), 1)[0]) if ok else np.nan
    ci = ""
    if ok:
        im = np.where(m)[0]; us_ = np.unique(study[im]); gs_ = [im[study[im] == k] for k in us_]; ss = []
        tw = 4 * MU * QS / (np.pi * rS ** 3)
        for _ in range(a.boot):
            ix = np.concatenate([gs_[j] for j in rng.integers(0, len(us_), len(us_))])
            if len(set(Mm[ix])) > 2: ss.append(np.polyfit(np.log(Mm[ix]), np.log(tw[ix]), 1)[0])
        ci = f"{np.percentile(ss, 2.5):+.2f} to {np.percentile(ss, 97.5):+.2f}"
    rows.append(dict(artery=art, n=int(m.sum()), n_species=len(set(species[m])),
                     data_WSS_exponent=round(sl(4 * MU * QS / (np.pi * rS ** 3)), 2), data_WSS_exponent_CI95_by_study=ci, data_radius_exponent=round(sl(rS), 2),
                     data_flow_exponent=round(sl(QS), 2),
                     model_WSS_exponent=round(float(np.polyfit(np.log(Mg), np.log(rt[:, 1]), 1)[0]), 2),
                     model_radius_exponent=round(float(np.polyfit(np.log(Mg), np.log(rt[:, 0]), 1)[0]), 2),
                     model_WSS_exponent_w1_0=round(float(np.polyfit(np.log(Mg), np.log(rt0[:, 1]), 1)[0]), 2),
                     WBE_WSS_exponent=-0.375, WBE_radius_exponent=0.375))
T2 = pd.DataFrame(rows); T2.to_csv(os.path.join(a.out, "revision_R1_2_mass_exponents.tsv"), sep="\t", index=False)
print("\nR1.2 body-mass exponents (flow fraction of the model tree is fixed across species, Q0 ~ M^0.75)\n", T2.to_string(index=False))
# within-species dependence on radius: species fixed effects
Xs = np.c_[pd.get_dummies(species).values.astype(float), x]; bs_, *_ = np.linalg.lstsq(Xs, y, rcond=None)
bq = BG[i0]
print(f"flow-radius exponent: pooled {beta1[1]:.2f}; within species (species fixed effects) {bs_[-1]:.2f}; target law with mean shear, "
      f"(2 + b)/(1 + (1 - b)/6): {(2 + bq) / (1 + (1 - bq) / 6):.2f} at b = {bq:.3f} and {(2 + b) / (1 + (1 - b) / 6):.2f} at b = {b:.3f}; "
      f"Murray 3; area-preserving (WBE large vessels) 2")
Xs2 = np.c_[pd.get_dummies(species).values.astype(float)]
for nm, e in (("target law", E29), ("allometric regression", insample[MODELS[5][0]])):
    print(f"   residual of {nm}: slope on log10 M = {np.polyfit(lm, e, 1)[0]:+.3f}")

# ---------------------------------------------------------------- R1.7 viscosity
def mu_rel_vitro(Dm):
    return 220 * np.exp(-1.3 * Dm) + 3.2 - 2.44 * np.exp(-0.06 * Dm ** 0.645)


def mu_rel_vivo(Dm):
    W = np.where(Dm > 2.4, 2.6 * (Dm - 2.4) / (Dm + 100.0 - 4.8), 0.0); Dp = np.maximum(Dm - 2 * W, 1.0)   # Pries & Secomb 2005, Eq. 8: Doff 2.4, D50 100, Wmax 2.6 um (Wpeak term omitted)
    return mu_rel_vitro(Dp) * (Dm / Dp) ** 4


rows = [dict(viscosity="constant 4 mPa s (main)", b=BG[i29], rms_log_sigma=round(rms(E29), 3))]
for nm, f in (("Pries et al. 1992, in vitro, by diameter", mu_rel_vitro), ("Pries & Secomb 2005, in vivo (asymptotic layer, D50 = 100 um), by diameter", mu_rel_vivo)):
    mu = MU * f(2e6 * rS) / f(2e4); Ax, _ = A_matrix(W1, PH, mu=mu); i, lt = fit(Ax, K, ALL, C29)
    rows.append(dict(viscosity=nm, b=BG[i], rms_log_sigma=round(rms(Ax[i] - K[i] * lt), 3)))
us = np.unique(species)
for sd in (0.10, 0.20):
    bs = []
    for _ in range(a.mc):
        f = dict(zip(us, np.exp(rng.normal(0, sd, len(us))))); f["Homo sapiens"] = 1.0
        mu = MU * np.array([f[s] for s in species]); Ax, _ = A_matrix(W1, PH, mu=mu); bs.append(BG[fit(Ax, K, ALL, C29)[0]])
    rows.append(dict(viscosity=f"species-specific, random, sd {int(100 * sd)}% (human fixed), {a.mc} draws",
                     b=f"{np.mean(bs):.3f} (2.5-97.5%: {np.percentile(bs, 2.5):.3f}-{np.percentile(bs, 97.5):.3f})", rms_log_sigma=""))
T7 = pd.DataFrame(rows); T7.to_csv(os.path.join(a.out, "revision_R1_7_viscosity.tsv"), sep="\t", index=False)
print("\nR1.7 viscosity\n", T7.to_string(index=False))
print(f"radius range {rS.min() * 1e6:.1f} um - {rS.max() * 1e3:.1f} mm; n with r < 150 um: {(rS < 150e-6).sum()}")

# ---------------------------------------------------------------- R1.8 radius error
rows = []
for sd in (0.05, 0.10, 0.20):
    bs = []
    for _ in range(a.mc):
        r2 = rS * np.exp(rng.normal(0, sd, n))
        Ax, _ = A_matrix(W1, PH, r=r2); cx = log_tau0_cal(W1, r=r2); bs.append(BG[fit(Ax, K, ALL, cx)[0]])
    rows.append(dict(added_radius_error_sd_pct=int(100 * sd), mean_b=round(float(np.mean(bs)), 3), shift_in_b=round(float(np.mean(bs)) - BG[i29], 3),
                     b_2p5=np.percentile(bs, 2.5), b_97p5=np.percentile(bs, 97.5)))
T8 = pd.DataFrame(rows); T8.to_csv(os.path.join(a.out, "revision_R1_8_radius_error.tsv"), sep="\t", index=False)
print("\nR1.8 radius error added to the measured radii (b re-estimated; baseline b = %.3f)\n" % BG[i29], T8.to_string(index=False))
print(f"sd of log10 r across the 92 measurements = {x.std():.2f} (a 10% error is {np.log10(1.1):.3f})")

# ---------------------------------------------------------------- R1.4 vessel-matched waveforms (data/phi1_by_vessel.tsv)
PV = pd.read_csv(os.path.join(HERE, "..", "data", "phi1_by_vessel.tsv"), sep="\t").set_index("vessel").phi1
art = D.artery.values
is_cca = art == "common carotid"
ph_v = np.full(n, float(PV.iloc[1]))
ph_v[is_cca] = PV["common carotid"]; ph_v[art == "supraceliac aorta"] = PV["supraceliac aorta"]
ph_v[art == "abdominal aorta"] = PV["abdominal aorta"]; ph_v[is_limb] = PV["limb arteries"]
PHI_CCA = float(PV["common carotid"])
for key_, sp_ in (("abdominal aorta, rat", "Rattus norvegicus"), ("abdominal aorta, mouse", "Mus musculus")):
    if key_ in PV.index: ph_v[(art == "abdominal aorta") & (species == sp_)] = PV[key_]
print("aortic measurements:", [(a_, s_.split()[0], round(float(p_), 2)) for a_, s_, p_ in zip(art[is_aorta], species[is_aorta], ph_v[is_aorta])])
Av, _ = A_matrix(W1, ph_v); Cv = log_tau0_cal(W1, phi_low=PHI_CCA)
iv, ltv = fit(Av, K, ALL, Cv); Ev = Av[iv] - K[iv] * ltv
ivf, ltvf = fit(Av, K, ALL, None); Evf = Av[ivf] - K[ivf] * ltvf
grp = np.where(is_aorta, "aorta", np.where(is_limb, "limb", np.where(is_cca, "common carotid", "other low resistance")))
print(f"\nR1.4 vessel-matched phi1: b = {BG[iv]:.3f} (tau0 calibrated), rms log10 Sigma = {rms(Ev):.3f}, variance removed = "
      f"{100 * (1 - Ev.var() / S.logtau.var(ddof=0)):.0f}%; tau0 fitted: b = {BG[ivf]:.3f}, rms = {rms(Evf):.3f}")
As_, _ = A_matrix(W1, PH_SUB); Cs_ = log_tau0_cal(W1, phi_low=PHI_LOW); is_, ls_ = fit(As_, K, ALL, Cs_); Es = As_[is_] - K[is_] * ls_
isf_, lsf_ = fit(As_, K, ALL, None); Esf = As_[isf_] - K[isf_] * lsf_
print(f"first submission: b = {BG[is_]:.3f}, rms = {rms(Es):.3f}")
rows = []
for lab_, E_, Efree in (("submitted (0.27 low resistance, 0.8 limb and aorta)", Es, Esf), ("vessel-matched", Ev, Evf)):
    for g in ("common carotid", "other low resistance", "limb", "aorta"):
        m = grp == g
        rows.append(dict(phi1=lab_, territory=g, n=int(m.sum()), median_Sigma_tau0_calibrated=round(10 ** np.median(E_[m]), 2),
                         median_Sigma_tau0_fitted=round(10 ** np.median(Efree[m]), 2), rms_log_sigma=round(rms(E_[m]), 3)))
T4c = pd.DataFrame(rows); T4c.to_csv(os.path.join(a.out, "revision_R1_4_vessel_matched.tsv"), sep="\t", index=False)
print(T4c.to_string(index=False))
for gname, groups in (("study", study), ("species", species)):
    u = np.unique(groups); gi = [np.where(groups == k)[0] for k in u]; bs, dA, d3 = [], [], []
    for _ in range(a.boot):
        idx = np.concatenate([gi[j] for j in rng.integers(0, len(u), len(u))])
        i1, l1 = fit(Av, K, idx, Cv); i0b, l0b = fit(A0, K, idx, C0)
        e1 = Av[i1, idx] - K[i1] * l1; e0 = A0[i0b, idx] - K[i0b] * l0b; b3 = big3[idx]
        bs.append(BG[i1]); dA.append(rms(e0) - rms(e1)); d3.append(rms(e0[b3]) - rms(e1[b3]) if b3.any() else np.nan)
    print(f"   by {gname}: b 95% CI {np.percentile(bs, 2.5):.3f}-{np.percentile(bs, 97.5):.3f}; rms(w1 = 0) - rms(w1 = 2.9): all "
          f"{rms(E0) - rms(Ev):+.3f} ({np.percentile(dA, 2.5):+.3f} to {np.percentile(dA, 97.5):+.3f}); alpha > 3 "
          f"{rms(E0[big3]) - rms(Ev[big3]):+.3f} ({np.nanpercentile(d3, 2.5):+.3f} to {np.nanpercentile(d3, 97.5):+.3f})")


def cv_model(Am, groups, cal_phi):
    out_ = np.empty(n)
    for g in np.unique(groups):
        te = np.where(groups == g)[0]; tr = np.where(groups != g)[0]
        c = log_tau0_cal(W1, tr, phi_low=cal_phi); i, lt = fit(Am, K, tr, c); out_[te] = Am[i, te] - K[i] * lt
    return out_


print(f"   out of sample: leave one species out {rms(cv_model(Av, species, PHI_CCA)):.3f}, leave one study out {rms(cv_model(Av, study, PHI_CCA)):.3f} "
      f"(allometric regression {rms(cv_sp[MODELS[5][0]]):.3f}, {rms(cv_st[MODELS[5][0]]):.3f})")
bv = BG[iv]; Sf = lambda r, phi: 1 + W1 * phi * G_tube(alpha(np.array([r]), 70.0))[0]
ratio = lambda b_, pc, pf: (0.0033 ** (b_ - 1)) / (0.0039 ** (b_ - 1)) * Sf(0.0039, pf) / Sf(0.0033, pc)
print(f"   predicted carotid-to-femoral ratio of mean shear: {ratio(bv, PHI_CCA, PV['limb arteries']):.2f} with the measured waveforms "
      f"(submitted: {ratio(BG[is_], PHI_LOW, PHI_LIMB):.2f}); measured 2.2-4.3 (ref. 6), 3.0 (Song et al. 2022)")
print(f"   sensed / mean shear at the human common carotid: {Sf(0.0033, PHI_CCA):.2f} (submitted {Sf(0.0033, PHI_LOW):.2f}); "
      f"common femoral {Sf(0.0039, PV['limb arteries']):.2f}; infrarenal aorta (r 6.5 mm) {Sf(0.0065, PV['abdominal aorta']):.2f}")

if "limb arteries, Klein 2003" in PV.index:
    ph_k = ph_v.copy(); ph_k[is_limb] = PV["limb arteries, Klein 2003"]; Ak, _ = A_matrix(W1, ph_k); ik, ltk = fit(Ak, K, ALL, Cv); Ek = Ak[ik] - K[ik] * ltk
    print(f"   sensitivity, limb phi1 = {PV['limb arteries, Klein 2003']} (Klein 2003): b = {BG[ik]:.3f}, rms = {rms(Ek):.3f}, median Sigma limb = "
          f"{10 ** np.median(Ek[is_limb]):.2f}; carotid-to-femoral ratio {ratio(BG[ik], PHI_CCA, PV['limb arteries, Klein 2003']):.2f}")
for g_ in ("aorta",):
    print("   Sigma of each aortic measurement:", [(s_.split()[0], round(float(10 ** e_), 2)) for s_, e_ in zip(species[is_aorta], Ev[is_aorta])])

# ---------------------------------------------------------------- alternative pulsatility inputs (ESM table S3)
def config_row(name, ph, w, cal_phi, phi_f):
    Ac, _ = A_matrix(w, ph); Cc = log_tau0_cal(w, phi_low=cal_phi); ic, lc = fit(Ac, K, ALL, Cc); Ec = Ac[ic] - K[ic] * lc
    rng_ = np.random.default_rng(11); us_ = np.unique(study); gi = [np.where(study == u)[0] for u in us_]; bs_ = []
    for _ in range(a.boot):
        idx = np.concatenate([gi[j] for j in rng_.integers(0, len(us_), len(us_))])
        bs_.append(BG[fit(Ac, K, idx, Cc)[0]])              # tau0 stays calibrated on the full-sample carotid, as in canonical_results.py
    low_ = ~is_cca & ~is_limb & ~is_aorta; med = lambda m: f"{10 ** np.median(Ec[m]):.2f}"
    Sw = lambda r, phi: 1 + w * phi * G_tube(alpha(np.array([r]), 70.0))[0]
    cf = (0.0033 / 0.0039) ** (BG[ic] - 1) * Sw(0.0039, phi_f) / Sw(0.0033, cal_phi)
    return dict(configuration=name, b=BG[ic], CI95_by_study=f"{np.percentile(bs_, 2.5):.3f}-{np.percentile(bs_, 97.5):.3f}", rms_log_sigma=round(rms(Ec), 3),
                median_Sigma_common_carotid=med(is_cca), median_Sigma_other_low_resistance=med(low_), median_Sigma_limb=med(is_limb),
                median_Sigma_aorta=med(is_aorta), carotid_over_femoral_mean_shear=round(float(cf), 2))


ph_kl = PH.copy(); ph_kl[is_limb] = PV["limb arteries, Klein 2003"]
ph_ha = PH.copy(); ph_ha[artv == "abdominal aorta"] = PV["abdominal aorta"]
CFG = [config_row("Main: phi1 measured by vessel and species", PH, W1, PHI_CCA, float(PV["limb arteries"])),
       config_row("Limb phi1 1.68 (one healthy subject, Klein 2003)", ph_kl, W1, PHI_CCA, float(PV["limb arteries, Klein 2003"])),
       config_row("Human infrarenal phi1 (1.87) for the aorta of every species", ph_ha, W1, PHI_CCA, float(PV["limb arteries"])),
       config_row("One phi1 for all arteries (0.27)", np.full(n, PHI_LOW), W1, PHI_LOW, PHI_LOW),
       config_row("First submission: 0.27 low resistance and carotid, 0.8 limb and aorta", PH_SUB, W1, PHI_LOW, PHI_LIMB),
       config_row("Mean shear only (w1 = 0)", PH, 0.0, PHI_CCA, float(PV["limb arteries"]))]
pd.DataFrame(CFG).to_csv(os.path.join(a.out, "revision_R1_4_configurations.tsv"), sep="\t", index=False)
print(pd.DataFrame(CFG).to_string(index=False))

# ---------------------------------------------------------------- R1.7 measured viscosity by species (Windberger et al. 2003)
WB = pd.read_csv(os.path.join(HERE, "..", "data", "windberger2003_wbv.tsv"), sep="\t").set_index("species").WBV_94s_mPa_s
mu_s = MU * np.array([WB[s] / WB["Homo sapiens"] for s in species])
for lab_, ph_, cal in (("submitted phi1", PH_SUB, PHI_LOW), ("vessel-matched phi1", ph_v, PHI_CCA)):
    Ax, _ = A_matrix(W1, ph_, mu=mu_s); cx = log_tau0_cal(W1, phi_low=cal); i, lt = fit(Ax, K, ALL, cx)
    print(f"R1.7 species viscosity from Windberger et al. 2003 (94 s-1, Hct 40%, relative to human), {lab_}: b = {BG[i]:.3f}, "
          f"rms log10 Sigma = {rms(Ax[i] - K[i] * lt):.3f}")
Ax, _ = A_matrix(W1, PH, mu=mu_s); i, lt = fit(Ax, K, ALL, C29)
T7 = pd.concat([T7.iloc[:1], pd.DataFrame([dict(viscosity="whole-blood viscosity measured in each species (Windberger et al. 2003, 94 s-1), relative to human",
                                                 b=BG[i], rms_log_sigma=round(rms(Ax[i] - K[i] * lt), 3))]), T7.iloc[1:]], ignore_index=True)
T7.to_csv(os.path.join(a.out, "revision_R1_7_viscosity.tsv"), sep="\t", index=False)
print("   viscosity relative to human:", {s.split()[0]: round(float(WB[s] / WB['Homo sapiens']), 2) for s in WB.index})

# ---------------------------------------------------------------- range of the first harmonic in vivo against the in vitro experiment
FV = pd.read_csv(os.path.join(HERE, "..", "data", "feaver2013_tableS1.tsv"), sep="\t")
hr_ = HR_H * (Mm / M_H) ** -0.25; t1 = 4 * MU * QS / (np.pi * rS ** 3) * PH * G_tube(alpha(rS, hr_))          # Pa
a1max = FV.A1.max() / 10                                                                                     # dyn/cm2 -> Pa
RG = pd.DataFrame({"species": species, "first_harmonic_Pa": t1}).groupby("species").first_harmonic_Pa.agg(n="size", median="median", max="max").round(2)
RG.to_csv(os.path.join(a.out, "revision_harmonic_range.tsv"), sep="\t")
print(f"\nFirst harmonic of wall shear in vivo: median {np.median(t1):.2f} Pa, range {t1.min():.2f}-{t1.max():.1f} Pa; {(t1 > a1max).sum()} of {n} "
      f"measurements exceed the largest amplitude tested in vitro ({a1max:.2f} Pa; Feaver et al. 2013)")
print(RG.to_string())
