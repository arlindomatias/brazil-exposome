"""Summary statistics of an exposome layer, one row per variable x year (shared by the layer scripts).

Imported through sys.path from the layer scripts (directory of this file = snakemake.scriptdir).
"""
import numpy as np
import pandas as pd


def summarise(layer, meta, years):
    """Add n, missing, mean, sd, p5, median, p95, spearman_previous to `meta` (one row per variable x year).

    layer: DataFrame indexed by (mun, year), one column per variable. meta: DataFrame with columns variable, year.
    spearman_previous = Spearman correlation with the previous census year over the municipalities with both
    values (empty when either year has no values). Variables x years without values get n = 0 and empty stats.
    """
    stats = []
    for _, m in meta.iterrows():
        x = layer[m["variable"]].xs(m["year"], level="year").dropna()
        row = dict(n=len(x), missing=int(layer[m["variable"]].xs(m["year"], level="year").isna().sum()))
        if len(x):
            row.update(mean=x.mean(), sd=x.std(), p5=x.quantile(0.05), median=x.median(), p95=x.quantile(0.95))
        prev = [y for y in years if y < m["year"]]
        if prev and len(x):
            p = layer[m["variable"]].xs(prev[-1], level="year").dropna()
            both = x.index.intersection(p.index)
            if len(both) > 2:
                row["spearman_previous"] = x[both].rank().corr(p[both].rank())
        stats.append(row)
    cols = ["n", "missing", "mean", "sd", "p5", "median", "p95", "spearman_previous"]
    return pd.concat([meta.reset_index(drop=True), pd.DataFrame(stats).reindex(columns=cols)], axis=1)
