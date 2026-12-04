"""Monthly climate normals per region (Snakemake script).

Inputs: the INMET normal tables (.xlsx, one row per station: code, name, UF, January ... December, year;
missing months are "-"), data/uf_regions.tsv and data/population_uf_sex_age.tsv. The .xlsx is read with
the standard library (zip + XML), so no Excel package is needed.

Aggregation, per variable and month: mean of the stations of each state, then the mean of the states of
each area (Brazil and regions) **weighted by the state's population** (mean over the population years), so
the value describes the climate where people live. States without a station for that month are left out of
the mean and counted. Variables with `per_day: true` in the config (monthly totals, e.g. sunshine hours) are
divided by the mean number of days in the month (February 28.25) before averaging. Writes results/climate_normals_region_month.tsv and
results/climate_normals_stations.tsv (station values in long format).
"""
import re
import sys
import zipfile
import xml.etree.ElementTree as ET

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["climate"]["normals"]
# Mean days per month (February over leap years), for variables published as monthly totals
DAYS = [31, 28.25, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def read_xlsx(path):
    """First sheet of an .xlsx as a list of rows (strings), shared strings resolved."""
    z = zipfile.ZipFile(path)
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", NS):
            shared.append("".join(t.text or "" for t in si.iter(f"{{{NS['m']}}}t")))
    sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    rows = []
    for row in sheet.iter(f"{{{NS['m']}}}row"):
        vals = {}
        for c in row.findall("m:c", NS):
            col = re.match(r"[A-Z]+", c.get("r")).group()
            idx = 0
            for ch in col:
                idx = idx * 26 + ord(ch) - 64
            v = c.find("m:v", NS)
            is_ = c.find("m:is", NS)
            if v is not None:
                vals[idx - 1] = shared[int(v.text)] if c.get("t") == "s" else v.text
            elif is_ is not None:
                vals[idx - 1] = "".join(t.text or "" for t in is_.iter(f"{{{NS['m']}}}t"))
        rows.append([vals.get(i) for i in range(max(vals) + 1)] if vals else [])
    return rows


ufs = pd.read_csv(sm.input.ufs, sep="\t", dtype={"uf": str})
pop = pd.read_csv(sm.input.population, sep="\t", dtype={"uf": str})
w = pop.groupby(["year", "uf"])["population"].sum().groupby("uf").mean().rename("weight").reset_index()
w = w.merge(ufs[["uf", "abbreviation", "region"]], on="uf", validate="one_to_one")

stations, out = [], []
for var, path in zip(cfg["variables"], sm.input.normals):
    rows = read_xlsx(path)
    head = next(i for i, r in enumerate(rows) if r and str(r[0]).strip().startswith("C"))  # "Código"
    for r in rows[head + 1:]:
        if not r or r[0] is None or len(r) < 15:
            continue
        for mo in range(1, 13):
            v = r[2 + mo]
            v = None if v in (None, "-", "") else float(str(v).replace(",", "."))
            if v is not None and cfg["variables"][var].get("per_day"):
                v /= DAYS[mo - 1]
            stations.append(dict(variable=var, station=str(r[0]).strip(), name=str(r[1]).strip(),
                                 abbreviation=str(r[2]).strip(), month=mo, value=v))
st = pd.DataFrame(stations)
unknown = set(st["abbreviation"]) - set(w["abbreviation"])
if unknown:
    raise ValueError(f"Unknown states in the normals: {unknown}")
by_state = (st.dropna(subset=["value"]).groupby(["variable", "abbreviation", "month"])
            .agg(value=("value", "mean"), n_stations=("value", "size")).reset_index()
            .merge(w, on="abbreviation"))
for area, g in [("Brazil", by_state)] + list(by_state.groupby("region")):
    for (var, mo), h in g.groupby(["variable", "month"]):
        n_states = int((w["region"] == area).sum()) if area != "Brazil" else len(w)
        out.append(dict(area=area, variable=var, unit=cfg["variables"][var]["unit"], month=mo,
                        value=(h["value"] * h["weight"]).sum() / h["weight"].sum(),
                        n_stations=int(h["n_stations"].sum()), n_states=h["abbreviation"].nunique(),
                        n_states_total=n_states))
res = pd.DataFrame(out)
res.to_csv(sm.output.region, sep="\t", index=False, float_format="%.3f")
st.to_csv(sm.output.stations, sep="\t", index=False)
for var in cfg["variables"]:
    s = st[st["variable"] == var]
    miss = res[(res["variable"] == var) & (res["n_states"] < res["n_states_total"])]
    print(f"{var}: {s['station'].nunique()} stations, {s['value'].isna().sum()} missing station-months; "
          f"area-months with a state lacking data: {len(miss)}", file=sys.stderr)
