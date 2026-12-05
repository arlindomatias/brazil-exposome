"""Deprivation layer of the municipal exposome: Brazilian Deprivation Index (IBP, CIDACS) (Snakemake script).

Source (config `ibp`): the CIDACS municipal IBP file (Census 2010), downloaded by hand into $DATA/<dataset>/: one row
per municipality (codmun6), score `score` (higher = more deprived; built from income below 1/2 minimum wage,
illiteracy and inadequate housing). Only the census year `year` (2010) has values.

Checks (logged): one row per municipality, codes inside the mesh; Spearman of the score with the `checks` variables
of the socioeconomic and IVS layers in 2010 (direction: positive with poverty, illiteracy and IVS, negative with
income).

Outputs results/layer_ibp.tsv (mun, year, ibp) and results/layer_ibp_variables.tsv.
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, sm.scriptdir)
from layer_summary import summarise  # noqa: E402

cfg = sm.config["ibp"]
years = [int(y) for y in sm.params.years]
year = int(cfg["year"])
muns = pd.Index(sorted(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"]), name="mun")

raw = pd.read_csv(sm.input.ibp, dtype={"codmun6": str})
if raw["codmun6"].duplicated().any():
    raise ValueError("repeated municipality codes in the IBP file")
extra = sorted(set(raw["codmun6"]) - set(muns))
if extra:
    raise ValueError(f"IBP codes outside the mesh: {extra[:5]}")
score = raw.set_index("codmun6")[cfg["score"]].astype(float)
print(f"IBP: {len(score)} municipalities, score median {score.median():.3f}, range {score.min():.3f} to "
      f"{score.max():.3f}; missing in the mesh: {len(muns) - len(score)}", file=sys.stderr)

layer = pd.DataFrame(index=pd.MultiIndex.from_product([muns, years], names=["mun", "year"]))
layer["ibp"] = float("nan")
layer.loc[pd.MultiIndex.from_product([score.index, [year]]), "ibp"] = score.to_numpy()

other = pd.concat([pd.read_csv(f, sep="\t", dtype={"mun": str}).set_index(["mun", "year"])
                   for f in (sm.input.socioeconomic, sm.input.ivs)], axis=1)
for var in cfg["checks"]:
    o = other[var].xs(year, level="year").reindex(score.index)
    ok = o.notna()
    print(f"Spearman IBP vs {var} ({year}): {score[ok].corr(o[ok], method='spearman'):+.3f} ({ok.sum()} municipalities)",
          file=sys.stderr)

meta = pd.DataFrame([dict(variable="ibp", domain="Social vulnerability",
                          label="Brazilian Deprivation Index (IBP) score (higher = more deprived)", year=y,
                          source=f"CIDACS/Fiocruz IBP, Census 2010 ({cfg['score']})" if y == year else "",
                          note="" if y == year else "IBP available for the 2010 census only")
                     for y in years])
meta = summarise(layer, meta, years)
layer.reset_index().to_csv(sm.output.layer, sep="\t", index=False, float_format="%.6g")
meta.to_csv(sm.output.variables, sep="\t", index=False, float_format="%.4g")
with pd.option_context("display.width", 200, "display.max_columns", 20):
    print(meta.drop(columns=["label", "source", "note", "domain"]).to_string(index=False), file=sys.stderr)
