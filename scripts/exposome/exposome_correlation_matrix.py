"""Spearman correlation between all exposome variables, per census year (Snakemake script).

Input: results/exposome_long.tsv (mun, year, variable, value) and results/exposome_dictionary.tsv (variable order,
domain). For each census year: the variables with values in that year (time-invariant ones included in every year),
in dictionary order grouped by domain (domains in order of first appearance); Spearman correlation across
municipalities with pairwise-complete observations (at least config `exposome.correlation_min_n` municipalities,
otherwise empty). Spatial autocorrelation is ignored: no p values here.

Output results/exposome_correlation_matrix.tsv: year, var1, var2 (lower triangle, var1 after var2 in the order), rho,
n (municipalities with both values).
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
dic = pd.read_csv(sm.input.dictionary, sep="\t")
dom_order = list(dict.fromkeys(dic["domain"]))
dic["dom_rank"] = dic["domain"].map({d: k for k, d in enumerate(dom_order)})
order = dic.sort_values("dom_rank", kind="stable")["variable"].tolist()
long = pd.read_csv(sm.input.long, sep="\t", dtype={"mun": str})
min_n = int(sm.config["exposome"]["correlation_min_n"])
rows = []
for y in [int(v) for v in sm.params.years]:
    w = long[long["year"] == y].pivot(index="mun", columns="variable", values="value")
    vs = [v for v in order if v in w.columns and w[v].nunique() > 1]
    w = w[vs]
    r = w.corr(method="spearman", min_periods=min_n)           # pairwise complete, ranked per pair
    ok = w.notna().astype(int)
    n = ok.T @ ok
    for i in range(len(vs)):
        for j in range(i):
            rows.append(dict(year=y, var1=vs[i], var2=vs[j], rho=r.iloc[i, j], n=int(n.iloc[i, j])))
    print(f"{y}: {len(vs)} variables; |rho| > 0.7 in {(r.abs().where(np.tril(np.ones(r.shape, bool), -1)) > 0.7).sum().sum()} "
          f"pairs; empty {r.isna().sum().sum() // 2} pairs", file=sys.stderr)
out = pd.DataFrame(rows)
out.to_csv(sm.output[0], sep="\t", index=False, float_format="%.4f")
