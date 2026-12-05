"""Adults assessed and adults with obesity per municipality from the SISVAN individual records (Snakemake script).

Input: one SISVAN zip per year (config `sisvan`; one CSV, ';', latin-1, one row per anthropometric assessment;
read in chunks, only the needed columns). Adults = DS_FASE_VIDA "ADULTO" (20-59 years). Pregnant women are dropped
(DS_IMC_PRE_GESTACIONAL or CO_ESTADO_NUTRI_IMC_SEMGEST filled). Several assessments of one person in the year: the
last one (DT_ACOMPANHAMENTO) is kept, as in the SISVAN public reports; the person is counted in the municipality of
that assessment. BMI = DS_IMC (decimal point or comma); assessments with BMI outside [`bmi_min`, `bmi_max`) are
dropped (implausible). Obesity = BMI >= 30 (agrees with the SISVAN classification CO_ESTADO_NUTRI_ADULTO, logged).
Municipality = CO_MUNICIPIO_IBGE (6 digits; codes outside the mesh logged and dropped).

The person identifier is a pseudonymised hash; it is used only in memory to keep one assessment per person and is
never written. Output data/municipality_sisvan.tsv: mun, year, adults_assessed, adults_obese.
"""
import sys
import zipfile

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["sisvan"]
mesh = set(pd.read_csv(sm.input.coordinates, sep="\t", dtype={"mun": str})["mun"])
cols = ["CO_PESSOA_SISVAN", "CO_MUNICIPIO_IBGE", "DS_FASE_VIDA", "DT_ACOMPANHAMENTO", "DS_IMC",
        "DS_IMC_PRE_GESTACIONAL", "CO_ESTADO_NUTRI_ADULTO", "CO_ESTADO_NUTRI_IMC_SEMGEST"]
out = []
for path, year in zip(sm.input.files, sm.params.years):
    z = zipfile.ZipFile(path)
    [name] = [n for n in z.namelist() if n.lower().endswith(".csv")]
    parts, n_rows, n_preg, n_bad, phases, agree = [], 0, 0, 0, {}, np.zeros((2, 2), dtype=np.int64)
    with z.open(name) as f:
        for ch in pd.read_csv(f, sep=";", usecols=cols, dtype=str, encoding="latin-1", chunksize=2_000_000):
            n_rows += len(ch)
            for k, v in ch["DS_FASE_VIDA"].value_counts().items():
                phases[k] = phases.get(k, 0) + int(v)
            a = ch[ch["DS_FASE_VIDA"] == "ADULTO"]
            preg = a["DS_IMC_PRE_GESTACIONAL"].notna() | a["CO_ESTADO_NUTRI_IMC_SEMGEST"].notna()
            n_preg += int(preg.sum())
            a = a[~preg]
            bmi = pd.to_numeric(a["DS_IMC"].str.replace(",", ".", regex=False), errors="coerce")
            ok = bmi.ge(float(cfg["bmi_min"])) & bmi.lt(float(cfg["bmi_max"]))
            n_bad += int((~ok).sum())
            a, bmi = a[ok], bmi[ok]
            cls = a["CO_ESTADO_NUTRI_ADULTO"].fillna("").str.startswith("Obesidade")
            agree += np.histogram2d((bmi >= 30).astype(int), cls.astype(int), bins=2)[0].astype(np.int64)
            parts.append(pd.DataFrame({
                "pid": a["CO_PESSOA_SISVAN"].str[:16].apply(int, base=16).astype(np.uint64),
                "mun": a["CO_MUNICIPIO_IBGE"].str[:6],
                "date": pd.to_datetime(a["DT_ACOMPANHAMENTO"], format="%d/%m/%Y", errors="coerce"),
                "obese": (bmi >= 30).to_numpy(dtype=np.int8)}))
    d = pd.concat(parts, ignore_index=True)
    n_ass = len(d)
    d = d.sort_values(["pid", "date"]).drop_duplicates("pid", keep="last")
    outside = ~d["mun"].isin(mesh)
    print(f"{year}: {n_rows:,} rows; phases {phases}; adults: {n_preg:,} pregnant dropped, {n_bad:,} implausible or "
          f"missing BMI dropped, {n_ass:,} assessments of {len(d):,} persons; BMI >= 30 vs SISVAN obesity class "
          f"[[no/no, no/yes], [yes/no, yes/yes]] {agree.tolist()}; outside the mesh {int(outside.sum()):,} persons "
          f"({sorted(d.loc[outside, 'mun'].unique())[:10]})", file=sys.stderr)
    g = d[~outside].groupby("mun").agg(adults_assessed=("obese", "size"), adults_obese=("obese", "sum"))
    out.append(g.reset_index().assign(year=int(year)))
    print(f"{year}: Brazil obesity {100 * g['adults_obese'].sum() / g['adults_assessed'].sum():.1f}% of "
          f"{g['adults_assessed'].sum():,} adults; {len(g)} municipalities", file=sys.stderr)
out = pd.concat(out)[["mun", "year", "adults_assessed", "adults_obese"]].sort_values(["mun", "year"])
out.to_csv(sm.output[0], sep="\t", index=False)
