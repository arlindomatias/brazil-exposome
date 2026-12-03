"""HTML report of the cancer mortality project (Snakemake script).

Reads results/ and plots/ and writes reports/report.html with the shared scripts/html_report.py.
Every number in the text is computed from the result tables.
"""
import os
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
sys.path.insert(0, os.path.join(sm.scriptdir, ".."))  # repository-level scripts/
from html_report import Report  # noqa: E402

cfg = sm.config
total = pd.read_csv(sm.input.total, sep="\t")
by_site = pd.read_csv(sm.input.by_site, sep="\t")
population = pd.read_csv(sm.input.population, sep="\t")
top_n = int(cfg["plots"]["top_sites"])

first, last = int(total["year"].min()), int(total["year"].max())
d_first = int(total.loc[total["year"] == first, "deaths"].iloc[0])
d_last = int(total.loc[total["year"] == last, "deaths"].iloc[0])
n_all = int(total["deaths"].sum())
change = total.set_index("year")["deaths"].diff()
falls = change[change < 0]

r = Report("Cancer mortality in Brazil",
           subtitle=f"DATASUS SIM, {first}–{last}", code_files=list(sm.input.code))

r.h2("Data")
r.md(f"""The input is the Brazilian Mortality Information System (SIM, DATASUS): one record per death
certificate. The analysis starts from a SQLite database (`$DATA/{cfg['input']['dataset']}/{cfg['input']['database']}`)
that keeps only the deaths whose **underlying cause** is a malignant neoplasm (ICD-10 **C00–C97**).
A death counts once, under the cancer that started the chain of events, even when the certificate lists
other causes. In situ, benign and uncertain-behaviour neoplasms (D00–D48) are not included.

The cancer **site** is the 3-character ICD-10 category of the underlying cause (e.g. C34, bronchus and
lung). Sites are not grouped: colon (C18), rectosigmoid junction (C19) and rectum (C20) are separate lines.""")
r.kpis([(f"{n_all:,}", f"cancer deaths, {first}–{last}"),
        (f"{last - first + 1}", "years"),
        (f"{by_site.loc[by_site['deaths'] > 0, 'code'].nunique()}", "ICD-10 sites")])

r.h2("Deaths per year")
pct = 100 * (d_last - d_first) / d_first
fall_txt = ("The yearly count never fell." if falls.empty else
            "The count fell in " + ", ".join(f"{y} ({v:+,.0f})" for y, v in falls.items()) + ".")
r.md(f"""Cancer deaths rose from **{d_first:,}** in {first} to **{d_last:,}** in {last}
({pct:+.0f}%). {fall_txt} These are counts, not rates: part of the rise comes from population growth
and ageing, and part from better registration of deaths and of their causes over time.""")

# Population: DATASUS POPSVS estimates, one consistent series from its first year on
p_first, p_last = int(population["year"].min()), int(population["year"].max())
pop = population.set_index("year")["population"]
dea = total.set_index("year")["deaths"]
pop_pct = 100 * (pop[p_last] - pop[p_first]) / pop[p_first]
dea_pct = 100 * (dea[p_last] - dea[p_first]) / dea[p_first]
crude = 1e5 * dea.loc[p_first:p_last] / pop
r.md(f"""The right axis shows the resident population (DATASUS POPSVS estimates, based on IBGE), available as
one consistent series from {p_first}; earlier years are left out on purpose rather than joined with an
estimate made by a different method. From {p_first} to {p_last} the population grew **{pop_pct:+.0f}%**
({pop[p_first] / 1e6:.1f} to {pop[p_last] / 1e6:.1f} million) while cancer deaths grew **{dea_pct:+.0f}%**:
the crude rate went from {crude[p_first]:.1f} to {crude[p_last]:.1f} deaths per 100,000 inhabitants.
The rest of the gap is mostly population ageing, which an age-standardised rate will separate.""")
r.figure(sm.input.plot_total, f"Cancer deaths per year (left axis, underlying cause C00–C97) and resident "
         f"population (right axis, {p_first}–{p_last}). Both axes start at zero.")
r.table(total.astype({"year": str}).rename(columns={"year": "Year", "deaths": "Deaths"}),
        "Cancer deaths per year.", digits=0, collapsed=True)

r.h2("Deaths per year by cancer site")
site_tot = (by_site.groupby(["code", "site"], as_index=False)["deaths"].sum()
            .sort_values("deaths", ascending=False))
site_tot["share"] = 100 * site_tot["deaths"] / n_all
wide = by_site.pivot_table(index="code", columns="year", values="deaths")
site_tot["first"] = site_tot["code"].map(wide[first])
site_tot["last"] = site_tot["code"].map(wide[last])
site_tot["change_pct"] = 100 * (site_tot["last"] - site_tot["first"]) / site_tot["first"].where(site_tot["first"] > 0)
top = site_tot.head(top_n)
lead = top.iloc[0]
r.md(f"""The figure shows the {top_n} sites with the most deaths over {first}–{last}; together they account
for **{top['share'].sum():.0f}%** of all cancer deaths. {lead['site']} ({lead['code']}) leads with
{int(lead['deaths']):,} deaths ({lead['share']:.1f}%). Each site keeps the same colour; the legend is
ordered by the {last} count. Table 2 lists every site.""")
r.figure(sm.input.plot_by_site, f"Cancer deaths per year for the {top_n} most frequent sites.")
cols = {"code": "ICD-10", "site": "Site", "deaths": f"Deaths {first}–{last}", "share": "Share (%)",
        "first": f"Deaths {first}", "last": f"Deaths {last}", "change_pct": f"Change {first}→{last} (%)"}
shown = site_tot.assign(share=site_tot["share"].map("{:.1f}".format), change_pct=site_tot["change_pct"].round())
r.table(shown[list(cols)].rename(columns=cols), "Cancer deaths by site over the whole period, sorted by total.",
        digits=3, collapsed=True)

r.h2("Deaths per month")
monthly = pd.read_csv(sm.input.monthly, sep="\t")
share = pd.read_csv(sm.input.share, sep="\t").set_index("month")
excluded = pd.read_csv(sm.input.excluded, sep="\t")
MONTHS = ["January", "February", "March", "April", "May", "June", "July", "August", "September",
          "October", "November", "December"]
n_excl = int(excluded["records_without_month"].sum())
excl_years = f"{excluded['year'].min()}–{excluded['year'].max()}" if n_excl else ""
peak = monthly.loc[monthly["deaths"].idxmax()]
low = monthly.loc[monthly["deaths"].idxmin()]
r.md(f"""The month comes from the date of death (`DTOBITO`). {len(monthly)} months are shown
({monthly['year'].min()}–{monthly['year'].max()}); {n_excl} records ({100 * n_excl / n_all:.3f}%)
{'from ' + excl_years + ' ' if n_excl else ''}have an incomplete date without a month and are left out.
Monthly deaths go from {int(low['deaths']):,} ({MONTHS[int(low['month']) - 1]} {int(low['year'])}) to
{int(peak['deaths']):,} ({MONTHS[int(peak['month']) - 1]} {int(peak['year'])}). Besides the long-term rise, the
line has a saw-tooth pattern within each year.""")
r.figure(sm.input.plot_month, "Cancer deaths per month (underlying cause C00–C97).")

# Seasonality: share of each year's deaths by month, raw and corrected for the number of days
days = monthly.apply(lambda x: pd.Period(year=int(x["year"]), month=int(x["month"]), freq="M").days_in_month, axis=1)
per_day = monthly.assign(per_day=monthly["deaths"] / days)
per_day["index"] = 100 * per_day["per_day"] / per_day.groupby("year")["per_day"].transform("mean")
day_index = per_day.groupby("month")["index"].mean()
hi, lo = share["mean_share_pct"].idxmax(), share["mean_share_pct"].idxmin()
hi_d, lo_d = day_index.idxmax(), day_index.idxmin()
y2020 = [MONTHS[m - 1] for m in share.index[share["max_year"] == 2020]]
r.md(f"""The radar chart shows each month's **share of its year's deaths** (equal share = 100/12 = 8.33%),
averaged over {monthly['year'].nunique()} years, with the range across years as a band. The radius starts at
zero, so the differences look as small as they are: the mean share goes from
{share.loc[lo, 'mean_share_pct']:.2f}% ({MONTHS[lo - 1]}) to {share.loc[hi, 'mean_share_pct']:.2f}%
({MONTHS[hi - 1]}).

Most of this pattern is the **calendar**: months have 28 to 31 days. Per day, the lowest month is
{MONTHS[lo_d - 1]} ({day_index[lo_d]:.1f}% of the yearly daily mean) and the highest is {MONTHS[hi_d - 1]}
({day_index[hi_d]:.1f}%), so the seasonal signal left after the day-count correction is about
{day_index.max() - day_index.min():.0f} percentage points.{(' ' + ', '.join(y2020) + ' reached their highest share in 2020, because the rest of that year had fewer deaths (the yearly total fell in 2020).') if y2020 else ''}""")
r.figure(sm.input.plot_radar, "Share of each year's cancer deaths by month: mean across years (line), "
         "range across years (band) and equal share (dashed).")
tab = share.reset_index()
tab["month"] = tab["month"].map(lambda m: MONTHS[m - 1])
tab["per_day_index"] = day_index.values
tab = tab.rename(columns={"month": "Month", "mean_share_pct": "Mean share (%)", "min_share_pct": "Min (%)",
                          "min_year": "Min year", "max_share_pct": "Max (%)", "max_year": "Max year",
                          "per_day_index": "Deaths per day (% of yearly mean)"})
tab[["Min year", "Max year"]] = tab[["Min year", "Max year"]].astype(str)
r.table(tab, "Share of each year's cancer deaths by month, across years, and the same corrected for the "
        "number of days in the month.", digits=4, collapsed=True)

r.h2("Cancer deaths by region")
reg = pd.read_csv(sm.input.region, sep="\t")
rf, rl = int(reg["year"].min()), int(reg["year"].max())
pct = reg.pivot(index="area", columns="year", values="pct_of_deaths")
rate = reg.dropna(subset=["rate_per_100k"]).pivot(index="area", columns="year", values="rate_per_100k")
qf, ql = int(rate.columns.min()), int(rate.columns.max())
regions = [a for a in pct.index if a != "Brazil"]
hi_p, lo_p = pct.loc[regions, rl].idxmax(), pct.loc[regions, rl].idxmin()
# The dip: the year with the largest fall in the Brazilian share against two years before
br = pct.loc["Brazil"].astype(float)
dip = int((br - br.shift(2)).idxmin())
pre = dip - 2
gap_first = pct.loc[regions, rf].max() - pct.loc[regions, rf].min()
gap_last = pct.loc[regions, rl].max() - pct.loc[regions, rl].min()
hi_r, lo_r = rate.loc[regions, ql].idxmax(), rate.loc[regions, ql].idxmin()
rb = rate.loc["Brazil"].astype(float)
rdip = int(rb.diff().idxmin())  # year of the largest one-year fall in the Brazilian rate
r.md(f"""Two measures, for Brazil and its five regions (region of residence of the deceased):

- **Share of all deaths caused by cancer**: cancer deaths ÷ deaths of all causes, {rf}–{rl}. It measures
  how much of the region's mortality is cancer, so it also moves when other causes rise or fall.
- **Cancer deaths per 100,000 inhabitants**: cancer deaths ÷ resident population, {qf}–{ql} (the
  population series starts in {qf}). It measures the risk in the population. It is a crude rate: regions
  with older populations have higher rates, which age standardisation will correct.

Deaths of all causes come from an aggregated table (year × month × state) counted once from the raw SIM
files (`DOBR<year>.dbc`, all causes), outside the workflow; its cancer counts match the cancer database
for every year and state.

In Brazil cancer caused **{pct.loc['Brazil', rf]:.1f}%** of all deaths in {rf} and **{pct.loc['Brazil', rl]:.1f}%**
in {rl}. The largest fall is in **{dip}** ({pct.loc['Brazil', dip]:.1f}%, against
{pct.loc['Brazil', pre]:.1f}% in {pre}): deaths of all causes rose from {int(reg.query("area == 'Brazil' and year == @pre")['deaths_all'].iloc[0]):,}
to {int(reg.query("area == 'Brazil' and year == @dip")['deaths_all'].iloc[0]):,} (COVID-19 years) while cancer deaths
barely changed, so the share fell. In {rl} the share ranges from {pct.loc[lo_p, rl]:.1f}% ({lo_p}) to
{pct.loc[hi_p, rl]:.1f}% ({hi_p}); the gap between regions narrowed from {gap_first:.1f} to
{gap_last:.1f} percentage points since {rf}.""")
r.figure(sm.input.plot_region_share, f"Share of all deaths caused by cancer (underlying cause C00–C97), "
         f"Brazil (black) and regions, {rf}–{rl}.")
r.md(f"""The crude cancer death rate in Brazil rose from {rate.loc['Brazil', qf]:.1f} to
{rate.loc['Brazil', ql]:.1f} per 100,000 between {qf} and {ql}. In {ql} it ranges from
{rate.loc[lo_r, ql]:.1f} ({lo_r}) to {rate.loc[hi_r, ql]:.1f} ({hi_r}). Unlike the share, the rate has only a
small dip, in {rdip} ({rb[rdip]:.1f}, against {rb[rdip - 1]:.1f} in {rdip - 1}), and is back above that level
by {int(rb[(rb.index > rdip) & (rb > rb[rdip - 1])].index.min())}: the risk of dying of cancer changed little; the
share fell because other deaths rose.""")
r.figure(sm.input.plot_region_rate, f"Cancer deaths per 100,000 inhabitants (crude rate), Brazil (black) and "
         f"regions, {qf}–{ql}.")
tab = reg[reg["year"].isin([rf, qf, ql])].copy()
tab["year"] = tab["year"].astype(str)
tab = tab.rename(columns={"year": "Year", "area": "Area", "deaths_cancer": "Cancer deaths",
                          "deaths_all": "Deaths, all causes", "pct_of_deaths": "Cancer share (%)",
                          "population": "Population", "rate_per_100k": "Per 100,000"})
r.table(tab, f"Cancer deaths, deaths of all causes and population by area ({rf}, {qf} and {ql}); every year "
        "is in `results/cancer_by_region_year.tsv`.", digits=4, collapsed=True)

r.appendix(
    outputs=[("results/deaths_by_year.tsv", "Cancer deaths per year"),
             ("results/deaths_by_year_site.tsv", "Cancer deaths per year and ICD-10 site (zeros included)"),
             ("results/population_by_year.tsv", "Resident population per year (DATASUS POPSVS)"),
             ("data/population_uf_sex_age.tsv", "Resident population per year, state, sex and single age (0-79, 80 = 80+)"),
             ("plots/deaths_by_year.png", "Figure 1"),
             ("plots/deaths_by_year_site.png", "Figure 2"),
             ("results/deaths_by_month.tsv", "Cancer deaths per month, with the share of the year's deaths"),
             ("results/monthly_share.tsv", "Mean, minimum and maximum share of each month across years"),
             ("results/deaths_by_month_excluded.tsv", "Records without a month (incomplete date), per year"),
             ("plots/deaths_by_month.png", "Figure 3"),
             ("plots/monthly_share_radar.png", "Figure 4"),
             ("results/cancer_by_region_year.tsv", "Per year and area (Brazil, regions): cancer deaths, deaths of all causes, cancer share, population, rate per 100,000"),
             ("plots/cancer_share_of_deaths.png", "Figure 5"),
             ("plots/cancer_rate_per_100k.png", "Figure 6"),
             ("data/uf_regions.tsv", "IBGE state codes, abbreviations, names and regions"),
             ("data/icd10_cancer_sites.tsv", "Short English names of the ICD-10 categories C00–C97")],
    env_files=list(sm.input.envs), config_files=[sm.input.config], session_file=sm.input.session)
r.write(sm.output[0])
