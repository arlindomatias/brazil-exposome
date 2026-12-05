"""Stage E of the municipal exposome: long table and variable dictionary (Snakemake script).

Inputs: results/layer_<layer>.tsv (mun, year, one column per variable) and results/layer_<layer>_variables.tsv
(variable x year: domain, label, source, note, n, missing, mean, sd, p5, median, p95, spearman_previous) for the
layers in config `exposome.layers`, in that order.

Checks (fail): variable names unique across layers; the columns of each layer equal the variables of its dictionary;
municipalities belong to the IBGE mesh (data/municipality_coordinates.tsv); years are the census years (params
`years`); one row per mun x year; every variable has a unit (config `exposome.units`; `<v>_normal` takes the unit of
<v>); n in the dictionary equals the non-missing values of the layer.

Outputs:
- results/exposome_long.tsv: mun, year, variable, value (non-missing values only; sorted by variable order, year,
  municipality; time-invariant variables are repeated in every census year, as in the layers);
- results/exposome_dictionary.tsv: one row per variable: variable, layer, domain, label, unit, time_varying (no when
  the values are identical in every census year with data), years (census years with data), n_<year>, source and
  note (per census year when they differ, "2000, 2010: ...; 2022: ...");
- results/exposome_dictionary_years.tsv: the layer dictionaries stacked (variable x year statistics) + layer, unit.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
years = [int(y) for y in sm.params.years]
muns = set(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
unit_of = {v: u for u, vs in sm.config["exposome"]["units"].items() for v in vs}


def unit(v):
    if v in unit_of:
        return unit_of[v]
    if v.endswith("_normal") and v[: -len("_normal")] in unit_of:
        return unit_of[v[: -len("_normal")]]
    raise ValueError(f"no unit for {v} in config exposome.units")


def by_year(frame, column):
    """'text' when equal in all years, else '2000, 2010: a; 2022: b' (years with an empty value left out)."""
    f = frame[["year", column]].fillna("")
    f = f[f[column] != ""]
    if f.empty:
        return ""
    groups = f.groupby(column, sort=False)["year"].apply(lambda s: ", ".join(str(y) for y in sorted(s)))
    if len(groups) == 1:
        return groups.index[0]
    return "; ".join(f"{ys}: {text}" for text, ys in sorted(groups.items(), key=lambda kv: kv[1]))


longs, dict_rows, year_rows, seen = [], [], [], {}
for layer, lpath, vpath in zip(sm.params.layers, sm.input.layers, sm.input.variables):
    t = pd.read_csv(lpath, sep="\t", dtype={"mun": str})
    meta = pd.read_csv(vpath, sep="\t")
    names = list(dict.fromkeys(meta["variable"]))
    cols = [c for c in t.columns if c not in ("mun", "year")]
    if cols != names:
        raise ValueError(f"{layer}: layer columns and dictionary variables differ: {set(cols) ^ set(names)}")
    for v in names:
        if v in seen:
            raise ValueError(f"variable {v} in layers {seen[v]} and {layer}")
        seen[v] = layer
    if not set(t["mun"]) <= muns:
        raise ValueError(f"{layer}: municipalities outside the mesh {sorted(set(t['mun']) - muns)[:5]}")
    if not set(t["year"]) <= set(years):
        raise ValueError(f"{layer}: years {sorted(set(t['year']) - set(years))}")
    if t.duplicated(["mun", "year"]).any():
        raise ValueError(f"{layer}: duplicated mun x year rows")
    for v in names:
        m = meta[meta["variable"] == v].sort_values("year")
        n = t.groupby("year")[v].count()
        if not (m.set_index("year")["n"].reindex(n.index).fillna(0).astype(int) == n).all():
            raise ValueError(f"{layer}.{v}: n in the dictionary differs from the layer")
        w = t.pivot(index="mun", columns="year", values=v)
        present = [y for y in years if y in w.columns and w[y].notna().any()]
        same = all(np.allclose(w[present[0]], w[y], equal_nan=True) for y in present[1:]) if len(present) > 1 else None
        row = dict(variable=v, layer=layer, domain=by_year(m, "domain"), label=by_year(m, "label"), unit=unit(v),
                   time_varying={True: "no", False: "yes", None: "single year"}[same],
                   years=", ".join(map(str, present)))
        row.update({f"n_{y}": int(n.get(y, 0)) for y in years})
        row.update(source=by_year(m, "source"), note=by_year(m, "note"))
        dict_rows.append(row)
        longs.append(t[["mun", "year", v]].dropna().rename(columns={v: "value"}).assign(variable=v))
    year_rows.append(meta.assign(layer=layer, unit=meta["variable"].map(unit)))
    print(f"{layer}: {len(names)} variables, {len(t):,} rows", file=sys.stderr)

long = pd.concat(longs, ignore_index=True)[["mun", "year", "variable", "value"]]
order = {v: i for i, v in enumerate(seen)}
long = long.sort_values(["variable", "year", "mun"], key=lambda s: s.map(order) if s.name == "variable" else s,
                        kind="stable")
long.to_csv(sm.output.long, sep="\t", index=False, float_format="%.6g")
dictionary = pd.DataFrame(dict_rows)
dictionary.to_csv(sm.output.dictionary, sep="\t", index=False)
yrs = pd.concat(year_rows, ignore_index=True)
front = ["variable", "layer", "domain", "label", "unit", "year"]
yrs[front + [c for c in yrs.columns if c not in front]].to_csv(sm.output.years, sep="\t", index=False,
                                                               float_format="%.4g")
print(f"long table: {len(long):,} values, {long['variable'].nunique()} variables, {long['mun'].nunique()} "
      f"municipalities; per year {long.groupby('year').size().to_dict()}", file=sys.stderr)
print(dictionary.groupby(["layer", "time_varying"], sort=False).size().to_string(), file=sys.stderr)
