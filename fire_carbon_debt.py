"""
Carbon released by Indonesia's 2026 fires and the time needed to repay it.

Code for the Nature Climate Change Brief Communication
"Indonesia's 2026 peat fires left a centuries-long carbon debt".

Inputs
    data/burned_area_2026.csv   burned area (ha) by land-cover class, region and
                                soil (peat / mineral), 1 January to mid-November 2026

Outputs (written to results/)
    results.json                full results for Indonesia and each region
    summary.csv                 headline numbers (median and 5th-95th percentile)
    carbon_by_landcover.csv     data for Fig. 1
    debt_curves.csv             data for Fig. 2
    fig1_carbon_by_landcover.png, fig2_debt_curves.png

Approach (see Methods)
    Carbon released = vegetation carbon + peat soil carbon.
      Vegetation: dry matter consumed per land-cover class x 0.47 carbon fraction.
      Peat soil, three methods:
        A  bottom-up: burn depth x bulk density x carbon content
        B  Gaveau et al. 2014 (2013 Riau fires): 353 +/- 187 t DM/ha x 0.570
        C  Huijnen et al. 2016 (2015 fires): 420 +/- 126 t DM/ha x 0.549
           (includes surface vegetation, so vegetation on peat is not added)
    Carbon debt D(t) = sum_i A_i * max(0, L_i - r_i * (1 - p) * t)
      L_i  carbon lost per ha (incl. delayed tree mortality for forest classes)
      r_i  rate of carbon regain (vegetation regrowth; peat 0.3-0.8 t C/ha/yr)
      p    repeat-fire penalty (0 rewetted, 0.3 repeat fires)
      Drained scenario: peat carbon is never regained (oxidation not added).
    Uncertainty: 3,000 Monte Carlo draws per method, pooled (9,000), reported as
    median and 5th-95th percentiles. Low/central/high scenarios per method also run.

Units: area ha, carbon Mt C (1e6 t C), rates t C/ha/yr, time years after 2026.
Requires Python >= 3.9, numpy, matplotlib.  Run:  python peat_fire_carbon_debt.py
"""

import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "burned_area_2026.csv")
OUT = os.path.join(HERE, "results")

REGIONS = ["Kalimantan", "Sumatra", "Papua", "Sulawesi", "JBN", "Maluku"]
REGION_SETS = {
    "National": REGIONS,
    "Kalimantan": ["Kalimantan"],
    "Sumatra": ["Sumatra"],
    "Papua": ["Papua"],
    "Sulawesi": ["Sulawesi"],
    "Jawa-Bali-NT": ["JBN"],
    "Maluku": ["Maluku"],
}

# ---------------------------------------------------------------------------
# Parameters (Supplementary Table 1)
# Per land-cover class:
#   fuel  dry matter consumed, t DM/ha (low, central, high)    IPCC 2019 Vol. 4
#   mort  delayed tree mortality, t C/ha (low, central, high)  forest classes only
#   regr  carbon regain, t C/ha/yr (fast, central, slow)       IPCC 2019; Poorter 2016
#   gcls  class used for method B fuel parameters (Gaveau et al. 2014)
# ---------------------------------------------------------------------------
P = {
    "Undisturbed TMF":            ((50, 100, 160), (50, 103, 200), (3, 2.5, 2), "fo"),
    "Degraded TMF":               ((30, 50, 100), (25, 51.5, 100), (4, 3, 2), "fo"),
    "TMF regrowth":               ((20, 40, 80), (10, 25, 50), (4, 3, 2), "fo"),
    "Deforested to water":        ((2, 5, 10), None, (3, 1.5, 1), None),
    "Deforested to other":        ((5, 10, 20), None, (2, 1.5, 1), "nf"),
    "Recent deforested/degraded": ((20, 40, 80), None, (2, 1.5, 1), "nf"),
    "Water":                      ((2, 5, 10), None, (3, 1.5, 1), None),
    "Other land cover":           ((3, 5, 10), None, (3, 1.5, 1), None),
    "Oil palm":                   ((10, 20, 40), None, (3, 2.5, 2), "nf"),
    "Acacia/tree plantation":     ((20, 40, 80), None, (10, 7, 5), "ac"),
    "Seasonal crop":              ((5, 10, 20), None, (8, 5, 3), None),
    "Shrubland":                  ((5, 10, 20), None, (2, 1.5, 1), "nf"),
    "Grassland":                  ((3, 5, 10), None, (3, 1.5, 1), None),
}
SHRUB_PEAT = (8, 15, 30)  # shrubland on peat carries more fuel than on mineral soil

# Gaveau et al. 2014: fuel load (t DM/ha), its SE, combustion completeness, its SE
GPAR = {"nf": (55.9, 10.5, 0.90, 0.13),   # non-forest
        "ac": (56.0, 4.4, 0.90, 0.09),    # Acacia
        "fo": (205.6, 48.8, 0.38, 0.04)}  # forest

CF = 0.47                    # carbon fraction of vegetation dry matter
C_PEAT_B = 0.570             # carbon fraction of peat, method B (Gaveau et al. 2014)
C_PEAT_C = 0.549             # carbon fraction of peat, method C (Huijnen et al. 2016)
PEAT_RATE = (0.8, 0.5, 0.3)  # peat accumulation, t C/ha/yr (fast, central, slow); Dommain et al. 2011
REBURN_P = 0.3               # repeat-fire penalty on net recovery
PEAT_AREA_FACTOR = (0.85, 1.0, 1.15)  # peat-area mapping uncertainty
YEAR0 = 2026
SEED = 42


def peat_loss_scenario(m, j):
    """Peat carbon lost per ha (t C/ha) for method m and scenario j (0 low, 1 central, 2 high)."""
    if m == "A":  # burn depth (cm) x bulk density (g/cm3) x carbon content x 100
        return [10, 20, 35][j] * [0.15, 0.175, 0.20][j] * 0.55 * 100
    if m == "B":
        return [166, 353, 540][j] * C_PEAT_B
    return [294, 420, 546][j] * C_PEAT_C


def load_burned_area(path=DATA):
    """Return D[class][region] = (peat_ha, mineral_ha), keeping class order from the file."""
    D = {}
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            D.setdefault(row["land_cover"], {})[row["region"]] = (float(row["peat_ha"]), float(row["mineral_ha"]))
    return D


D = load_burned_area()


def fuel(k, soil):
    return SHRUB_PEAT if (k == "Shrubland" and soil == "peat") else P[k][0]


def areas(sel):
    """Total peat and mineral burned area (ha) for a list of regions."""
    pe = sum(D[k][r][0] for k in D for r in sel)
    mi = sum(D[k][r][1] for k in D for r in sel)
    return pe, mi


def veg_dm(m, k, soil, j):
    """Vegetation dry matter consumed, t DM/ha (deterministic scenario j)."""
    if m == "B" and P[k][3]:
        fl, fse, cc, cse = GPAR[P[k][3]]
        z = [-1, 0, 1][j]
        return max(fl + z * fse, 0) * min(max(cc + z * cse, 0), 1)
    return fuel(k, soil)[j]


# ---------------------------------------------------------------------------
# Deterministic scenarios (low / central / high) per method
# ---------------------------------------------------------------------------
def debt_curve(m, sel, j, p=0.0, rewet=True, t=np.arange(0, 5001, 1.0)):
    """Outstanding carbon debt D(t) in Mt C, plus vegetation and peat carbon released."""
    veg = 0.0
    D_t = np.zeros_like(t)
    for k in D:
        for soil, idx in (("peat", 0), ("min", 1)):
            a = sum(D[k][r][idx] for r in sel)
            if a == 0:
                continue
            L = veg_dm(m, k, soil, j) * CF
            countveg = not (m == "C" and soil == "peat")  # avoid double counting in method C
            if countveg:
                veg += a * L / 1e6
            Ld = (L if countveg else 0) + (P[k][1][j] if P[k][1] else 0)  # add delayed mortality
            D_t += np.maximum(Ld - P[k][2][j] * (1 - p) * t, 0) * a / 1e6
    pe, _ = areas(sel)
    pa = pe * PEAT_AREA_FACTOR[j]
    Lp = peat_loss_scenario(m, j)
    peatC = pa * Lp / 1e6
    D_t += (np.maximum(Lp - PEAT_RATE[j] * (1 - p) * t, 0) if rewet else Lp) * pa / 1e6
    return t, D_t, veg, peatC


def scenario(m, sel, j, p=0.0, rewet=True):
    t, D_t, veg, peatC = debt_curve(m, sel, j, p, rewet)
    D0 = D_t[0]

    def first_year(frac):
        hit = D_t <= D0 * frac
        return float(t[np.argmax(hit)]) if hit.any() else float("inf")

    return dict(veg=veg, peat=peatC, tot=veg + peatC, debt=D0,
                T50=first_year(0.5), T90=first_year(0.1),
                r2050=1 - D_t[2050 - YEAR0] / D0, r2100=1 - D_t[2100 - YEAR0] / D0)


# ---------------------------------------------------------------------------
# Monte Carlo (pooled across methods)
# ---------------------------------------------------------------------------
rng = np.random.default_rng(SEED)


def monte_carlo(m, sel, N=3000, tmax=2500):
    t = np.arange(0, tmax + 1, 1.0)
    comps, veg = [], np.zeros(N)
    for k in D:
        for soil, idx in (("peat", 0), ("min", 1)):
            a = sum(D[k][r][idx] for r in sel)
            if a == 0:
                continue
            if m == "B" and P[k][3]:
                fl, fse, cc, cse = GPAR[P[k][3]]
                dm = np.clip(rng.normal(fl, fse, N), 0, None) * np.clip(rng.normal(cc, cse, N), 0, 1)
            else:
                dm = rng.triangular(*fuel(k, soil), N)
            L = dm * CF
            countveg = not (m == "C" and soil == "peat")
            if countveg:
                veg += a * L / 1e6
            else:
                L = L * 0
            if P[k][1]:
                L = L + rng.triangular(*P[k][1], N)
            r = rng.triangular(P[k][2][2], P[k][2][1], P[k][2][0], N)
            comps.append((a, L, r))
    pe, _ = areas(sel)
    pa = pe * rng.uniform(0.85, 1.15, N)
    if m == "A":
        Lp = rng.triangular(10, 20, 35, N) * rng.uniform(0.15, 0.20, N) * rng.triangular(0.50, 0.55, 0.58, N) * 100
    elif m == "B":
        Lp = np.clip(rng.normal(353, 187, N), 0, None) * C_PEAT_B
    else:
        Lp = np.clip(rng.normal(420, 126, N), 0, None) * C_PEAT_C
    rp = rng.triangular(0.3, 0.5, 0.8, N)

    out = {k: np.empty(N) for k in ["T50", "T90", "TB50", "R2050", "Rd2050", "debt"]}
    i50 = 2050 - YEAR0
    for s in range(0, N, 1000):  # chunks to limit memory
        e = s + 1000
        Dt = np.zeros((e - s, len(t)))   # rewetted
        DB = np.zeros_like(Dt)           # rewetted, repeat fires
        Dd = np.zeros_like(Dt)           # peat left drained
        for a, L, r in comps:
            c = np.maximum(L[s:e, None] - r[s:e, None] * t, 0) * a / 1e6
            Dt += c
            Dd += c
            DB += np.maximum(L[s:e, None] - (1 - REBURN_P) * r[s:e, None] * t, 0) * a / 1e6
        pp = pa[s:e, None] / 1e6
        Dt += np.maximum(Lp[s:e, None] - rp[s:e, None] * t, 0) * pp
        DB += np.maximum(Lp[s:e, None] - (1 - REBURN_P) * rp[s:e, None] * t, 0) * pp
        Dd += Lp[s:e, None] * pp * np.ones_like(t)
        D0 = Dt[:, 0:1]
        out["T50"][s:e] = np.where((Dt <= 0.5 * D0).any(1), np.argmax(Dt <= 0.5 * D0, 1), np.inf)
        out["T90"][s:e] = np.where((Dt <= 0.1 * D0).any(1), np.argmax(Dt <= 0.1 * D0, 1), np.inf)
        out["TB50"][s:e] = np.where((DB <= 0.5 * D0).any(1), np.argmax(DB <= 0.5 * D0, 1), np.inf)
        out["R2050"][s:e] = 1 - Dt[:, i50] / D0[:, 0]
        out["Rd2050"][s:e] = 1 - Dd[:, i50] / D0[:, 0]
        out["debt"][s:e] = D0[:, 0]
    out["veg"] = veg
    out["peat"] = pa * Lp / 1e6
    out["tot"] = veg + out["peat"]
    return out


# ---------------------------------------------------------------------------
# Figure data
# ---------------------------------------------------------------------------
def carbon_by_landcover():
    """Central carbon released per class, mean of the three methods (Fig. 1)."""
    rows = []
    for k in D:
        pe = sum(D[k][r][0] for r in REGIONS)
        mi = sum(D[k][r][1] for r in REGIONS)
        veg, peat = [], []
        for m in "ABC":
            v = 0.0
            for soil, a in (("peat", pe), ("min", mi)):
                if a == 0 or (m == "C" and soil == "peat"):
                    continue
                v += a * veg_dm(m, k, soil, 1) * CF / 1e6
            veg.append(v)
            peat.append(pe * peat_loss_scenario(m, 1) / 1e6)
        rows.append(dict(land_cover=k, peat_ha=pe, mineral_ha=mi,
                         veg_MtC=float(np.mean(veg)), peat_MtC=float(np.mean(peat))))
    return sorted(rows, key=lambda r: -(r["veg_MtC"] + r["peat_MtC"]))


def debt_curves(tmax=800):
    """National debt curves, central parameters, mean of three methods (Fig. 2)."""
    curves = {}
    for name, kw in [("rewetted", {}), ("repeat_fires", {"p": REBURN_P}), ("drained", {"rewet": False})]:
        curves[name] = np.mean([debt_curve(m, REGIONS, 1, **kw)[1][: tmax + 1] for m in "ABC"], axis=0)
    return curves


def make_figures(lc_rows, curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    blue, grey = "#2a78d6", "#b4b2a9"
    labels = [r["land_cover"] for r in lc_rows][::-1]
    peat = [r["peat_MtC"] for r in lc_rows][::-1]
    veg = [r["veg_MtC"] for r in lc_rows][::-1]
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.barh(labels, peat, color=blue, label="Peat soil")
    ax.barh(labels, veg, left=peat, color=grey, label="Vegetation")
    ax.set_xlabel("Carbon released (Mt C)")
    ax.legend(frameon=False, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig1_carbon_by_landcover.png"), dpi=300)
    plt.close(fig)

    t = np.arange(len(curves["rewetted"])) + YEAR0
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(t, curves["rewetted"], color=blue, lw=2, label="Peat rewetted")
    ax.plot(t, curves["repeat_fires"], color=blue, lw=2, ls="--", alpha=0.6, label="Peat rewetted, repeat fires")
    ax.plot(t, curves["drained"], color=grey, lw=2, label="Peat left drained")
    ax.axhline(curves["rewetted"][0] / 2, color="0.5", ls=":", lw=1)
    ax.axvline(2050, color="0.5", ls=":", lw=1)
    ax.set_xlabel("Year")
    ax.set_ylabel("Carbon not yet recovered (Mt C)")
    ax.set_ylim(0, None)
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "fig2_debt_curves.png"), dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
def main():
    os.makedirs(OUT, exist_ok=True)
    res = {}
    for name, sel in REGION_SETS.items():
        pe, mi = areas(sel)
        row = {"area_ha": pe + mi, "peat_area_ha": pe}
        for m in "ABC":
            row[m] = [scenario(m, sel, j) for j in range(3)]
            row[m + "_repeat_fires"] = scenario(m, sel, 1, p=REBURN_P)
            row[m + "_drained"] = scenario(m, sel, 1, rewet=False)
        runs = [monte_carlo(m, sel) for m in "ABC"]
        pooled = {k: np.concatenate([o[k] for o in runs]) for k in runs[0]}
        row["MC"] = {k: np.percentile(v, [5, 50, 95]).tolist() for k, v in pooled.items()}
        row["MC"]["peat_share"] = float(np.median(pooled["peat"] / pooled["tot"]))
        res[name] = row
        mc = row["MC"]
        print(f"{name:13s} area {pe + mi:>10,.0f} ha  peat {pe:>9,.0f} ha  "
              f"C released {mc['tot'][1]:6.1f} ({mc['tot'][0]:.1f}-{mc['tot'][2]:.1f}) Mt C  "
              f"T50 {mc['T50'][1]:.0f} ({mc['T50'][0]:.0f}-{mc['T50'][2]:.0f}) yr")

    with open(os.path.join(OUT, "results.json"), "w") as f:
        json.dump(res, f, indent=1, default=float)

    with open(os.path.join(OUT, "summary.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["region", "metric", "p5", "median", "p95"])
        for name, row in res.items():
            mc = row["MC"]
            for key, lab, scale in [("tot", "carbon_released_MtC", 1), ("tot", "CO2_released_MtCO2", 44 / 12),
                                    ("debt", "carbon_debt_MtC", 1), ("T50", "T50_years", 1),
                                    ("T90", "T90_years", 1), ("TB50", "T50_repeat_fires_years", 1),
                                    ("R2050", "share_repaid_2050", 1), ("Rd2050", "share_repaid_2050_drained", 1)]:
                w.writerow([name, lab] + [round(v * scale, 3) for v in mc[key]])
            w.writerow([name, "peat_share_of_carbon", "", round(mc["peat_share"], 3), ""])

    lc_rows = carbon_by_landcover()
    with open(os.path.join(OUT, "carbon_by_landcover.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(lc_rows[0]))
        w.writeheader()
        w.writerows(lc_rows)

    curves = debt_curves()
    with open(os.path.join(OUT, "debt_curves.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["year"] + list(curves))
        for i in range(len(curves["rewetted"])):
            w.writerow([YEAR0 + i] + [round(curves[k][i], 2) for k in curves])

    make_figures(lc_rows, curves)
    print(f"Results written to {OUT}")


if __name__ == "__main__":
    main()
