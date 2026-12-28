"""Pooled overall-survival estimates with METABRIC included (random effects, REML).

Usage: python 06_METABRIC_sensitivity.py <tables folder of scripts/original> <results folder of scripts/survival>
"""
import csv
import math
import sys

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import norm


def read(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f))


def pool(effects):
    b = np.array([e[0] for e in effects])
    v = np.array([e[1] for e in effects]) ** 2

    def nll(t):
        w = 1 / (v + t)
        m = (w * b).sum() / w.sum()
        return 0.5 * (np.log(v + t).sum() + np.log(w.sum()) + (w * (b - m) ** 2).sum())

    t = minimize_scalar(nll, bounds=(0, 2), method="bounded", options={"xatol": 1e-9}).x
    if len(effects) == 1 or nll(0) <= nll(t):
        t = 0
    w = 1 / (v + t)
    m, se = (w * b).sum() / w.sum(), w.sum() ** -0.5
    return math.exp(m), math.exp(m - 1.96 * se), math.exp(m + 1.96 * se), 2 * norm.sf(abs(m / se))


tables, results = sys.argv[1:3]
uni = {
    r["marker"]: r
    for r in read(f"{tables}/17a_TMEM220_multivariable_Cox_per_cohort.csv")
    if r["cohort"].startswith("METABRIC") and r["endpoint"] == "OS" and r["population"] == "All" and r["PAM50_in_model"] == "FALSE"
}
cohorts = read(f"{results}/B_OS_percohort.csv")
for label, marker in (("per SD", "Per SD higher TMEM220"), ("lowest quartile", "Lowest quartile vs rest")):
    b = math.log(float(uni[marker]["HR_uni"]))
    metabric = (b, abs(b) / norm.isf(float(uni[marker]["p_uni"]) / 2))  # standard error from the Wald P value
    main = [(float(r["b"]), float(r["se"])) for r in cohorts if r["set"] == label]
    for name, e in (("METABRIC", [metabric]), ("pooled, main analysis", main), ("pooled with METABRIC", main + [metabric])):
        print("OS, %s, %s: HR %.2f (%.2f-%.2f), P = %.2g" % ((label, name) + pool(e)))
