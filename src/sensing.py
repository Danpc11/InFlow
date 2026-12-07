"""Sensing inputs shared by every script: the in vitro weight w1, the first harmonic of flow phi1 by vessel and
species (data/phi1_by_vessel.tsv, each value from a published waveform), and the fitted maintenance exponent b.

    W1         weight of the first harmonic of wall shear (Feaver et al. 2013; src/feaver_rabbit.py), applied in vivo unchanged
    B          maintenance exponent fitted to the 92 measurements (src/canonical_results.py)
    PHI_TREE   phi1 of low-resistance arteries, used to build the trees
    PHI_CAL    phi1 of the human common carotid artery, the calibration vessel
    PHI_LIMB   phi1 of limb arteries (femoral)
    phis_for(D) phi1 of every measurement of the cross-species table
"""
import os
import numpy as np, pandas as pd

W1, B = 2.9, 0.74
AORTA = {"abdominal aorta", "supraceliac aorta"}
LIMB = {"femoral", "superficial femoral", "brachial", "iliac", "interdigital", "lateral digital"}
PV = pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "phi1_by_vessel.tsv"), sep="\t").set_index("vessel").phi1
PHI_TREE = float(PV["internal carotid, vertebral and other low-resistance arteries"])
PHI_CAL = float(PV["common carotid"]); PHI_LIMB = float(PV["limb arteries"]); PHI_AORTA = float(PV["abdominal aorta"])


def phis_for(D):
    art = D.artery.str.strip().values; sp = D.species.values
    p = np.full(len(D), PHI_TREE)
    p[art == "common carotid"] = PHI_CAL; p[np.isin(art, list(LIMB))] = PHI_LIMB
    p[art == "supraceliac aorta"] = PV["supraceliac aorta"]; p[art == "abdominal aorta"] = PHI_AORTA
    for key, name in (("abdominal aorta, rat", "Rattus norvegicus"), ("abdominal aorta, mouse", "Mus musculus")):
        p[(art == "abdominal aorta") & (sp == name)] = PV[key]
    return p
