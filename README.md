# Fire-Induced Carbon Debt

### Carbon Emissions and Long-Term Carbon Recovery Following Indonesia's 2026 Fires

## Overview

This repository provides a Python-based framework to quantify fire-related carbon emissions and long-term ecological carbon debt following Indonesia's 2026 fires.

The model integrates burned area, land-cover classes, peatland extent, and literature-based carbon parameters to estimate vegetation and peat carbon losses and assess long-term carbon recovery.

## Methodology

### 1. Carbon Emissions

Carbon emissions are estimated from two components:

- **Vegetation carbon:** Dry matter consumed by land-cover class, using a carbon fraction of 0.47.
- **Peat carbon:** Estimated using three approaches:

  - Method A: Bottom-up estimation using peat burn depth, bulk density, and carbon content.
  - Method B: Empirical estimates from Gaveau et al. (2014).
  - Method C: Empirical estimates from Huijnen et al. (2016), including surface vegetation to avoid double counting.

### 2. Ecological Carbon Debt

Carbon debt is estimated from initial carbon losses, including delayed tree mortality, minus subsequent ecosystem carbon recovery.

The model evaluates three scenarios:

- **Rewetted peatlands:** Peat carbon recovery is allowed.
- **Repeat fires:** Carbon recovery is reduced by a 30% penalty.
- **Drained peatlands:** Peat carbon losses are assumed not to be recovered.

### 3. Uncertainty Analysis

Monte Carlo simulations are performed using 3,000 iterations per peat carbon estimation method (9,000 pooled simulations). Results are reported as median and 5th–95th percentiles.

Carbon debt repayment is evaluated using T50 and T90, representing the time required to repay 50% and 90% of the initial carbon debt.

## Input Data

The model requires:

`data/burned_area_2026.csv`

Required columns:

| Variable | Description |
|---|---|
| `land_cover` | Land-cover class |
| `region` | Indonesian island group |
| `peat_ha` | Burned peatland area (ha) |
| `mineral_ha` | Burned mineral-soil area (ha) |

## Software Requirements

- Python ≥ 3.9
- NumPy
- Matplotlib

Install dependencies:

```bash
pip install numpy matplotlib
```

Run the model:

```bash
python peat_fire_carbon_debt.py
```

## Outputs

Results are saved in the `results/` directory:

| File | Description |
|---|---|
| `results.json` | National and regional model results |
| `summary.csv` | Carbon emissions and recovery statistics |
| `carbon_by_landcover.csv` | Carbon emissions by land-cover class |
| `debt_curves.csv` | Long-term carbon debt trajectories |
| `fig1_carbon_by_landcover.png` | Carbon emissions by land-cover class |
| `fig2_debt_curves.png` | Carbon debt under different recovery scenarios |

## References

- Dommain, R., Couwenberg, J., & Joosten, H. (2011). Development and carbon sequestration of tropical peat domes in Southeast Asia: Links to post-glacial sea-level changes and Holocene climate variability. *Quaternary Science Reviews, 30*(7–8), 999–1010. https://doi.org/10.1016/j.quascirev.2011.01.018

- Gaveau, D. L. A., et al. (2014). Major atmospheric emissions from peat fires in Southeast Asia during non-drought years: Evidence from the 2013 Sumatran fires. *Scientific Reports, 4*, 6112. https://doi.org/10.1038/srep06112

- Huijnen, V., et al. (2016). Fire carbon emissions over maritime Southeast Asia in 2015 largest since 1997. *Scientific Reports, 6*, 26886. https://doi.org/10.1038/srep26886

- IPCC. (2019). *2019 Refinement to the 2006 IPCC Guidelines for National Greenhouse Gas Inventories, Volume 4: Agriculture, Forestry and Other Land Use*. https://www.ipcc-nggip.iges.or.jp/public/2019rf/vol4.html

- Poorter, L., et al. (2016). Biomass resilience of Neotropical secondary forests. *Nature, 530*, 211–214. https://doi.org/10.1038/nature16512

## Reproducibility

Model parameters, assumptions, equations, and simulation procedures are documented in the Python script. Input data and relevant dataset references should be provided to support reproducibility.

