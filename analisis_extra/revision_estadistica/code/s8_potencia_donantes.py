"""Statistics review, project 03 - how much inference do 2-3 donors allow?
(1) smallest attainable two-sided p of exact donor-level tests (sign / sign-flip permutation) for k donors;
(2) 97.5% t quantiles for donor-level intervals (df = k-1);
(3) donors needed for 80% power (two-sided alpha .05, paired/one-sample t-test on donor-level depth-adjusted differences),
    for standardised effects d_z = mean/SD of donor-level differences; the SD is taken from Ayhan 2021 (5 subjects; s6),
    because the SD across 2 Siletti donors is not estimable in a useful way.
Output: outputs/s8_power.json"""
import json
from pathlib import Path

import numpy as np
from scipy import stats
from statsmodels.stats.power import TTestPower

O = Path(__file__).resolve().parents[1] / "outputs"
res = {"min_p_exact_two_sided": {k: 2 / 2 ** k for k in range(2, 9)}, "t975_df": {k: float(stats.t.ppf(0.975, k - 1)) for k in range(2, 9)}}
pw = TTestPower()
res["donors_for_80pct_power_by_dz"] = {dz: float(np.ceil(pw.solve_power(effect_size=dz, alpha=0.05, power=0.8))) for dz in (0.5, 0.8, 1.0, 1.5, 2.0, 3.0)}
import pandas as pd  # noqa: E402
t = pd.read_csv(O / "TableS_ayhan_donor_level.csv")
for (c, g), s in t.groupby(["contrast", "gene"]):
    dz = s.adj_RD.mean() / s.adj_RD.std(ddof=1)
    res.setdefault("ayhan_observed", {})[f"{c} | {g}"] = {"mean_adj_RD": float(s.adj_RD.mean()), "sd_adj_RD": float(s.adj_RD.std(ddof=1)), "dz": float(dz),
                                                         "donors_for_80pct_power": float(np.ceil(pw.solve_power(effect_size=abs(dz), alpha=0.05, power=0.8)))}
(O / "s8_power.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
print(json.dumps(res, indent=1, default=float))
