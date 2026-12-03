"""HTML report of the cancer mortality project (Snakemake script).

Reads results/ and plots/ and writes reports/report.html with the shared scripts/html_report.py.
Every number in the text is computed from the result tables.
"""
import os
import re
import sys

import numpy as np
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

r.h2("Cancer sites")
site_tot = (by_site.groupby(["code", "site"], as_index=False)["deaths"].sum()
            .sort_values("deaths", ascending=False))
site_tot["share"] = 100 * site_tot["deaths"] / n_all
wide = by_site.pivot_table(index="code", columns="year", values="deaths")
site_tot["first"] = site_tot["code"].map(wide[first])
site_tot["last"] = site_tot["code"].map(wide[last])
site_tot["change_pct"] = 100 * (site_tot["last"] - site_tot["first"]) / site_tot["first"].where(site_tot["first"] > 0)
top = site_tot.head(top_n)
lead = top.iloc[0]
site_asr = pd.read_csv(sm.input.asr, sep="\t")
site_asr = site_asr[(site_asr["area"] == "Brazil") & (site_asr["sex"] == "all") & site_asr["codes"].isin(top["code"])]
sa = site_asr.pivot(index="codes", columns="year", values="asr")
sf_, sl_ = int(sa.columns.min()), int(sa.columns.max())
sch = (100 * (sa[sl_] / sa[sf_] - 1)).sort_values()
short = dict(zip(site_asr["codes"], site_asr["site"].str.replace(r" \(.*\)$", "", regex=True).str.lower()))
fmt_ch = lambda codes: ", ".join(f"{short[c]} ({sch[c]:+.0f}%)" for c in codes)
r.md(f"""The {top_n} sites with the most deaths over {first}–{last} account for **{top['share'].sum():.0f}%** of all
cancer deaths; {lead['site']} ({lead['code']}) leads with {int(lead['deaths']):,} deaths ({lead['share']:.1f}%).
Table 2 lists the deaths of every site.

The figure shows these {top_n} sites as **age-standardised rates** ({sf_}–{sl_}, both sexes, Segi–Doll world
standard; the method is explained in *Age-standardised rates* below), so the lines show changes in risk and
not the growth and ageing of the population, which raised the counts of every site. All {top_n} rates use
the whole population, men and women, as denominator, including breast and prostate, so the lines are
comparable with each other; the sex-specific rates are in the joinpoint figures. Between {sf_} and {sl_} the
rate fell for {fmt_ch(sch.index[sch < 0])} and rose for {fmt_ch(sch.index[sch >= 0][::-1])}. Each site keeps
the same colour, in the order of its total deaths; the legend is ordered by the {sl_} rate.""")
r.figure(sm.input.plot_by_site, f"Age-standardised death rate per year ({sf_}–{sl_}, both sexes) of the {top_n} "
         f"sites with most deaths over {first}–{last}.")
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
series has a saw-tooth pattern within each year. The monthly series is drawn and decomposed into trend,
season and remainder in the section *Seasonality: STL decomposition*.""")

# Seasonality: share of each year's deaths by month, raw and corrected for the number of days
days = monthly.apply(lambda x: pd.Period(year=int(x["year"]), month=int(x["month"]), freq="M").days_in_month, axis=1)
per_day = monthly.assign(per_day=monthly["deaths"] / days)
per_day["index"] = 100 * per_day["per_day"] / per_day.groupby("year")["per_day"].transform("mean")
day_index = per_day.groupby("month")["index"].mean()
hi, lo = share["mean_share_pct"].idxmax(), share["mean_share_pct"].idxmin()
hi_d, lo_d = day_index.idxmax(), day_index.idxmin()
y2020 = [MONTHS[m - 1] for m in share.index[share["max_year"] == 2020]]
r.md(f"""A simple first look at seasonality is each month's **share of its year's deaths** (equal share =
100/12 = 8.33%), averaged over {monthly['year'].nunique()} years: the mean share goes from
{share.loc[lo, 'mean_share_pct']:.2f}% ({MONTHS[lo - 1]}) to {share.loc[hi, 'mean_share_pct']:.2f}%
({MONTHS[hi - 1]}).

Most of this pattern is the **calendar**: months have 28 to 31 days. Per day, the lowest month is
{MONTHS[lo_d - 1]} ({day_index[lo_d]:.1f}% of the yearly daily mean) and the highest is {MONTHS[hi_d - 1]}
({day_index[hi_d]:.1f}%), so the seasonal signal left after the day-count correction is about
{day_index.max() - day_index.min():.0f} percentage points. This simple index compares each month with the mean
of its own year, so the rise in deaths during the year pushes the early months down and the late months
up; the STL decomposition below removes the trend first and is the better estimate of the seasonal
pattern.{(' ' + ', '.join(y2020) + ' reached their highest share in 2020, because the rest of that year had fewer deaths (the yearly total fell in 2020).') if y2020 else ''}""")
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
r.md(f"""The crude cancer death rate in Brazil rose from {rate.loc['Brazil', qf]:.1f} to
{rate.loc['Brazil', ql]:.1f} per 100,000 between {qf} and {ql}. In {ql} it ranges from
{rate.loc[lo_r, ql]:.1f} ({lo_r}) to {rate.loc[hi_r, ql]:.1f} ({hi_r}). Unlike the share, the rate has only a
small dip, in {rdip} ({rb[rdip]:.1f}, against {rb[rdip - 1]:.1f} in {rdip - 1}), and is back above that level
by {int(rb[(rb.index > rdip) & (rb > rb[rdip - 1])].index.min())}: the risk of dying of cancer changed little; the
share fell because other deaths rose. The crude regional rates also reflect age structure (older
populations in the South and Southeast); the age-standardised rates by region are in the section
*Age-standardised rates*.""")
tab = reg[reg["year"].isin([rf, qf, ql])].copy()
tab["year"] = tab["year"].astype(str)
tab = tab.rename(columns={"year": "Year", "area": "Area", "deaths_cancer": "Cancer deaths",
                          "deaths_all": "Deaths, all causes", "pct_of_deaths": "Cancer share (%)",
                          "population": "Population", "rate_per_100k": "Per 100,000"})
r.table(tab, f"Cancer deaths, deaths of all causes and population by area ({rf}, {qf} and {ql}); every year "
        "is in `results/cancer_by_region_year.tsv`.", digits=4, collapsed=True)

# ---------------------------------------------------------------- age-standardised rates
asr = pd.read_csv(sm.input.asr, sep="\t")
asr_ex = pd.read_csv(sm.input.asr_excluded, sep="\t")
std = pd.read_csv(sm.input.standard, sep="\t")
ac = asr[asr["site"] == "All cancers"]
af, al = int(ac["year"].min()), int(ac["year"].max())
br_all = ac[(ac["area"] == "Brazil") & (ac["sex"] == "all")].set_index("year")
v = lambda sex, y, col="asr": float(ac.query("area == 'Brazil' and sex == @sex and year == @y")[col].iloc[0])
asr_peak = int(br_all["asr"].idxmax())
_m = ac[(ac["area"] == "Brazil") & (ac["sex"] == "male")].set_index("year")["asr"]
m_peak = (int(_m.idxmax()), float(_m.max()))
n_age = int(asr_ex.loc[asr_ex["reason"] == "unknown age", "deaths"].sum())
n_sex = int(asr_ex.loc[asr_ex["reason"].str.startswith("unknown sex"), "deaths"].sum())
reg_asr = ac[(ac["sex"] == "all") & (ac["area"] != "Brazil")].pivot(index="area", columns="year", values="asr")
ratio_f = reg_asr[af].max() / reg_asr[af].min()
ratio_l = reg_asr[al].max() / reg_asr[al].min()
r.h2("Age-standardised rates")
r.md(f"""The crude rate mixes two things: the risk of dying of cancer at a given age, and the age structure
of the population. Brazil is ageing fast, and cancer death rates rise steeply with age, so the crude rate
would rise even if the risk at every age stayed the same. **Direct age standardisation** removes the second
part: the age-specific rates of each year (5-year groups, {std['age_group'].iloc[0]} to {std['age_group'].iloc[-1]}) are
averaged with fixed weights, those of a standard population. The standard is the **Segi–Doll world
population**, the one used by INCA and GLOBOCAN, so the rates are comparable with theirs; its last group
(85+) is merged into 80+ because POPSVS stops at 80+. The 95% confidence interval assumes Poisson deaths.
Rates are computed for every year {af}–{al} × area (Brazil and regions) × sex × cancer site.
{n_age:,} deaths with unknown age (all years together) are left out of every rate, and {n_sex:,} with
unknown sex count only for both sexes (`results/asr_excluded.tsv`).

For both sexes the crude rate went from {br_all.loc[af, 'crude_rate']:.1f} to {br_all.loc[al, 'crude_rate']:.1f}
per 100,000 ({100 * (br_all.loc[al, 'crude_rate'] / br_all.loc[af, 'crude_rate'] - 1):+.0f}%), but the age-standardised
rate only from **{br_all.loc[af, 'asr']:.1f}** to **{br_all.loc[al, 'asr']:.1f}**
({100 * (br_all.loc[al, 'asr'] / br_all.loc[af, 'asr'] - 1):+.0f}%), with a maximum of {br_all['asr'].max():.1f} in
{asr_peak}. Almost all of the rise in cancer deaths is population growth and ageing. Men have higher rates
than women ({v('male', al):.1f} vs {v('female', al):.1f} in {al}). The male rate peaked at {m_peak[1]:.1f} in
{m_peak[0]} and in {al} is close to its {af} level ({v('male', af):.1f}); the female rate rose from
{v('female', af):.1f} to {v('female', al):.1f} ({100 * (v('female', al) / v('female', af) - 1):+.0f}%). Rates exclude
deaths with unknown age, so the crude rate here differs slightly from the one above.""")
r.figure(sm.input.plot_asr, f"Crude (dashed) and age-standardised (solid, with 95% CI band) cancer death rates, "
         f"Brazil, {af}–{al}, by sex.")
r.md(f"""Standardisation also changes the regional picture. Crude rates were higher in the South and
Southeast in part because their populations are older. After standardisation the gap is smaller and
shrinking: the highest regional rate was {ratio_f:.2f} times the lowest in {af} and {ratio_l:.2f} times in {al}.
The North ({reg_asr.loc['North', af]:.1f} → {reg_asr.loc['North', al]:.1f}) and Northeast
({reg_asr.loc['Northeast', af]:.1f} → {reg_asr.loc['Northeast', al]:.1f}) rose, while the South
({reg_asr.loc['South', af]:.1f} → {reg_asr.loc['South', al]:.1f}) and Southeast
({reg_asr.loc['Southeast', af]:.1f} → {reg_asr.loc['Southeast', al]:.1f}) fell. Part of the rise in the North
and Northeast is better registration: in the early 2000s more deaths there had no certificate or an
ill-defined cause, which hides cancer deaths.""")
r.figure(sm.input.plot_asr_region, f"Age-standardised cancer death rate, both sexes, Brazil (black) and regions, "
         f"{af}–{al}.")

# ---------------------------------------------------------------- municipality maps
mu = pd.read_csv(sm.input.asr_mun, sep="\t", dtype={"mun": str, "uf": str})
mex = pd.read_csv(sm.input.asr_mun_excluded, sep="\t")
ufr = pd.read_csv(sm.input.ufs, sep="\t", dtype=str)[["uf", "region"]]
mu = mu.merge(ufr, on="uf", how="left")
my0, my1 = int(mu["year"].min()), int(mu["year"].max())
g0, g1 = mu[mu["year"] == my0].set_index("mun"), mu[mu["year"] == my1].set_index("mun")
small = lambda g, k: int((g["deaths"] < k).sum())
big = g0["population"] >= 50000
rho_all = g0["asr"].corr(g1["asr"], method="spearman")
rho_big = g0.loc[big, "asr"].corr(g1.loc[big, "asr"], method="spearman")
med = mu.groupby(["year", "region"])["asr"].median().unstack(0)
med_eb = mu.groupby(["year", "region"])["asr_eb"].median().unstack(0)
zero = mu.assign(z=mu["deaths"] == 0).groupby(["year", "region"])["z"].mean().unstack(0) * 100
mex_t = mex.groupby("year")["deaths"].sum()
wq = lambda g, m: g.loc[m, "eb_weight"].median()
rng = lambda g, c: (g[c].quantile(0.05), g[c].quantile(0.95))
r.h3("By municipality")
r.md(f"""The same age-standardised rate (both sexes, all cancers) was computed for each of the {len(g0):,}
municipalities, by municipality of residence, for the oldest and the most recent year with complete data:
**{my0}** (the municipal population series starts in {my0}; it already uses today's {len(g0):,} municipalities)
and **{my1}**. Municipality codes are matched on their first 6 digits (deaths use 7 digits until 2005 and 6
after; the 7th is a check digit). {mex_t[my0]} deaths in {my0} and {mex_t[my1]} in {my1} have an unknown age or
municipality and are left out. Boundaries are the current IBGE municipal mesh (downloaded from the IBGE API).

**Read these maps with care: most municipalities are small.** In {my0}, {small(g0, 5):,} municipalities
({100 * small(g0, 5) / len(g0):.0f}%) had fewer than 5 cancer deaths and {small(g0, 1):,} had none; in {my1},
{small(g1, 5):,} ({100 * small(g1, 5) / len(g1):.0f}%) and {small(g1, 1):,}. With so few deaths one death more or less
moves the rate by tens of points, so much of the municipality-to-municipality variation is chance. The rank
correlation between the {my0} and {my1} rates of the same municipality is only {rho_all:.2f} over all municipalities,
and {rho_big:.2f} for the {int(big.sum())} with at least 50,000 inhabitants in {my0}: the larger the municipality, the
more the rate reflects a real, stable level.

**Empirical Bayes smoothing.** The maps therefore show a smoothed rate (Marshall's empirical Bayes
method, applied to the age-standardised rate). Each municipal rate is pulled towards the rate of its state,
the more so the smaller its population: smoothed = W × own rate + (1 − W) × state rate. The weight W compares
the real variation between the municipalities of the state (estimated from the data) with the chance
variation expected from the municipality's population size and age structure. Large cities keep almost their
own rate; very small municipalities get almost the state rate. Median W in {my1}: {wq(g1, g1['deaths'] >= 100):.2f} for
municipalities with 100 or more deaths and {wq(g1, g1['deaths'] < 5):.2f} for those with fewer than 5. The raw rates
stay in `results/asr_municipality.tsv` (columns `asr`, `asr_eb`, `eb_weight`). Smoothing narrows the range of
the rates (5th–95th percentile in {my1}: raw {rng(g1, 'asr')[0]:.0f}–{rng(g1, 'asr')[1]:.0f}, smoothed
{rng(g1, 'asr_eb')[0]:.0f}–{rng(g1, 'asr_eb')[1]:.0f}). Two side effects: state borders become more visible, because
small municipalities take their state's level; and in {my0} the weights are higher (median {wq(g0, g0['deaths'] < 5):.2f}
for municipalities with fewer than 5 deaths): the variation between municipalities within a state was larger
then, probably because death registration was uneven inside the poorer states, and the method keeps more
of a variation it judges to be real.

The broad pattern is clear. In {my0} the North and Northeast are pale, with many municipalities without a
single recorded cancer death ({zero.loc['North', my0]:.0f}% in the North and {zero.loc['Northeast', my0]:.0f}% in the
Northeast, against {zero.loc['South', my0]:.0f}% in the South); median smoothed municipal rate
{med_eb.loc['North', my0]:.0f} and {med_eb.loc['Northeast', my0]:.0f} against {med_eb.loc['South', my0]:.0f} in the South. In {my1}
the map is much more even (medians {med_eb.loc['North', my1]:.0f}, {med_eb.loc['Northeast', my1]:.0f} and
{med_eb.loc['South', my1]:.0f}). As discussed above, a large part of this change is better registration of deaths and
their causes in the North and Northeast, not only a change in risk. The South keeps the highest rates in both
years.""")
r.figure(sm.input.plot_asr_map, f"Age-standardised cancer death rate by municipality of residence, {my0} (left) and "
         f"{my1} (right), empirical Bayes smoothed towards the state rate; same colour classes in both maps.")

# ---------------------------------------------------------------- joinpoint
seg = pd.read_csv(sm.input.jp_segments, sep="\t")
aapc = pd.read_csv(sm.input.jp_aapc, sep="\t")
sel = pd.read_csv(sm.input.jp_selection, sep="\t")
jc = cfg["joinpoint"]
n_series = len(aapc)
covid = seg[(seg["start"] >= 2017) & (seg["end"] <= 2022) & (seg["apc_hi"] < 0)]
n_covid = covid[["site", "sex"]].drop_duplicates().shape[0]
lab = lambda r_: r_["site"] + ("" if r_["sex"] == "all" else f", {'men' if r_['sex'] == 'male' else 'women'}")
sig = aapc[(aapc["aapc_lo"] > 0) | (aapc["aapc_hi"] < 0)]
up = sig[sig["aapc"] > 0].sort_values("aapc", ascending=False)
down = sig[sig["aapc"] < 0].sort_values("aapc")
flat = aapc.drop(sig.index)
fmt = lambda d: "; ".join(f"{lab(x)} {x['aapc']:+.2f}%" for _, x in d.iterrows())
last_seg = seg.sort_values("segment").groupby(["site", "sex"]).tail(1)
recent_up = last_seg[last_seg["apc_lo"] > 0].sort_values("apc", ascending=False)
allc = seg[(seg["site"] == "All cancers") & (seg["sex"] == "all")]
r.h2("Trends: joinpoint regression")
r.md(f"""**Joinpoint regression** describes a trend as a few straight segments on the log scale, joined at
the years where the trend changes (the *joinpoints*). Each segment has an **annual percent change (APC)**,
and the **average annual percent change (AAPC)** summarises the whole period (the length-weighted mean of
the segment slopes). It is the standard method for cancer trends (NCI Joinpoint program, INCA).

Here it is fitted in Python to the yearly age-standardised rates of {jc['area']} ({af}–{al}, {n_series} series:
all cancers by sex, and {len(cfg['asr']['sites']) - 1} sites set in `config.yaml` by sex, sex-specific sites for one sex
only). Details: ln(ASR) is
fitted by weighted least squares (weight = 1 / variance of ln ASR); joinpoints sit on observed years, with at
least {jc['min_obs_end']} years between a joinpoint and either end and {jc['min_obs_between']} between two
joinpoints; for 0 to {jc['max_joinpoints']} joinpoints every placement is tried (grid search) and the number
is chosen by the **BIC**. Confidence intervals are conditional on the joinpoint years, as in the NCI program.
The NCI program chooses the number of joinpoints by a permutation test by default, so its results can differ
a little.

For all cancers (both sexes) the selected model has {len(allc) - 1} joinpoints: """ +
     "; ".join(f"{int(x.start)}–{int(x.end)} APC {x.apc:+.2f}% (95% CI {x.apc_lo:+.2f} to {x.apc_hi:+.2f})"
               for x in allc.itertuples()) + f""".
The rate rose until the late 2000s and was flat for a decade. The short falling segment around 2019–2021
appears in **{n_covid} of the {n_series}** series: during the COVID-19 pandemic some deaths of people with
cancer were certified as COVID-19, and fewer cancers were diagnosed. With yearly data the model can only
describe this break as a joinpoint pair; it is a disruption, not a change in the long-term trend (see the
sensitivity analysis below). The counterfactual analysis of the pandemic years (planned) will quantify it.""")
r.figure(sm.input.plot_jp_trends, "Observed age-standardised rates (points) and fitted joinpoint models (lines; "
         "ticks mark joinpoints), Brazil, by site and sex. Each panel has its own y scale.")
r.md(f"""Over {af}–{al}, rates **rose** for {fmt(up)}; they **fell** for {fmt(down)}; the AAPC is not
different from zero (95% CI includes 0) for {"; ".join(lab(x) for _, x in flat.iterrows()) or "none"}.

The contrasts are consistent with known patterns (these data do not test the causes): lung cancer falls in men and rises in women (the tobacco epidemic
started and ended later in women); stomach and oesophagus fall in both sexes (better food conservation, less
*H. pylori*, less tobacco and alcohol); colon, pancreas and breast rise (westernised diet, obesity, less
physical activity). In the last segment the steepest increases are """ +
     ", ".join(f"{lab(x)} {x['apc']:+.1f}%/year ({int(x['start'])}–{int(x['end'])})" for _, x in recent_up.head(4).iterrows()) +
     """; part of these may be a return to the pre-pandemic level after the 2020–2021 dip, so they need a
few more years of data before they can be read as a new trend.""")
r.figure(sm.input.plot_jp_aapc, f"Average annual percent change (AAPC) {af}–{al} of the age-standardised rates, "
         "with 95% CI, Brazil.")
t = seg.copy()
t["Series"] = t.apply(lab, axis=1)
t["Years"] = t["start"].astype(str) + "–" + t["end"].astype(str)
t["APC (95% CI)"] = t.apply(lambda x: f"{x['apc']:+.2f} ({x['apc_lo']:+.2f} to {x['apc_hi']:+.2f})", axis=1)
t["p"] = t["p_value"].map(lambda x: "<0.001" if x < 0.001 else f"{x:.3f}")
r.table(t[["Series", "segment", "Years", "APC (95% CI)", "p"]].rename(columns={"segment": "Segment"}),
        "Joinpoint segments: annual percent change per segment (`results/joinpoint_segments.tsv`). The number of "
        "joinpoints chosen for every series and the BIC of each candidate are in "
        "`results/joinpoint_model_selection.tsv`.", collapsed=True)

sens = pd.read_csv(sm.input.jp_sensitivity, sep="\t")
win = sens["window"].iloc[0].replace("-", "–")
wide = sens.pivot_table(index=["site", "sex"], columns="scenario", values="aapc_window")
same_sign = int((np.sign(wide).nunique(axis=1) == 1).sum())
dev = wide.drop(columns="main").sub(wide["main"], axis=0).abs()
worst = dev.max(axis=1).idxmax()
full = sens.pivot_table(index=["site", "sex"], columns="scenario", values="aapc_own_period")
dfull = (full["covid_excluded"] - full["main"]).abs()
nj = sens.pivot_table(index=["site", "sex"], columns="scenario", values="n_joinpoints")
ac1 = sens.groupby("scenario")["resid_lag1_autocorr"].median()
same_jp = int((sens.assign(joinpoints=sens["joinpoints"].fillna("none").astype(str))
               .pivot(index=["site", "sex"], columns="scenario", values="joinpoints").nunique(axis=1) == 1).sum())
sc_cfg = jc["sensitivity"]["scenarios"]
r.h3("Sensitivity of the joinpoint results")
r.md(f"""With {al - af + 1} yearly points ({af}–{al}), the choice of joinpoints is uncertain. Every series was refitted in three
other ways (`config.yaml`, `joinpoint.sensitivity`): **fitted to the pre-COVID years only** (to
{sc_cfg['pre_covid']['last_year']}), **COVID years left out** ({", ".join(map(str, sc_cfg['covid_excluded']['exclude_years']))}
dropped, the line runs through the gap), and **at most {sc_cfg['main_max2']['max_joinpoints']} joinpoints**.
The AAPC is compared over the same window, {win}, which every scenario covers.

- **Joinpoint years are not robust**: the four scenarios give the same joinpoints for only {same_jp} of
  {len(nj)} series. Without the pandemic years the models need fewer joinpoints (median
  {nj['pre_covid'].median():.0f} in the pre-COVID fit vs {nj['main'].median():.0f} in the main model): most of the extra
  joinpoints of the main model describe the 2020–2021 dip. Individual joinpoint years should not be
  over-interpreted.
- **The AAPC is robust**: over {win} it has the same sign in all four scenarios for **{same_sign} of
  {len(wide)}** series, and differs from the main model by at most {dev.values.max():.2f} percentage points
  ({worst[0]}, {dict(all="both sexes", male="men", female="women")[worst[1]]}); the median difference is {np.nanmedian(dev.values):.2f}. The conclusions about which
  cancers rise and which fall do not depend on the model choice.
- **The pandemic does not bias the AAPC of {af}–{al}**: leaving out {", ".join(map(str, sc_cfg['covid_excluded']['exclude_years']))}
  changes it by at most {dfull.max():.2f} points (median {dfull.median():.2f}); the dip is followed by a recovery.
- **Residual autocorrelation**: the lag-1 autocorrelation of the standardised residuals has a median of
  {ac1['main']:+.2f} in the main model, {ac1['covid_excluded']:+.2f} without the COVID years and
  {ac1['main_max2']:+.2f} with at most {sc_cfg['main_max2']['max_joinpoints']} joinpoints. Negative values suggest that
  the main model follows some year-to-year noise (slight over-fitting), positive values that two joinpoints
  are too few to follow the series. With {al - af + 1} points per series these estimates are imprecise
  (standard error about {1 / np.sqrt(al - af + 1):.1f}). There is no sign of the positive autocorrelation that
  would make the confidence intervals too narrow.""")
r.figure(sm.input.plot_jp_sensitivity, f"AAPC {win} (95% CI) of each series under the main model and the three "
         "sensitivity scenarios.")

# ---------------------------------------------------------------- STL decomposition
stl = pd.read_csv(sm.input.stl, sep="\t")
sbm = pd.read_csv(sm.input.stl_by_month, sep="\t").set_index(["series", "month"])
ssum = pd.read_csv(sm.input.stl_summary, sep="\t").set_index("series")
sc = cfg["stl"]
MON = ["January", "February", "March", "April", "May", "June", "July", "August", "September", "October",
       "November", "December"]
cnt, pdy = sbm.loc["deaths", "seasonal_pct_mean"], sbm.loc["deaths_per_day", "seasonal_pct_mean"]
sf, sl = int(stl["year"].min()), int(stl["year"].max())
d = stl[stl["series"] == "deaths"]
tr = d.set_index(["year", "month"])["trend"]
low = d[d["robust_weight"] < 0.5]
feb_leap = low[(low["month"] == 2) & (low["year"] % 4 == 0) & (low["remainder_pct"] > 0)]
covid = low[(low["year"].between(2020, 2022)) & (low["remainder_pct"] < 0)]
high_p = pdy[pdy > 0].index
alld = sbm.loc["all_deaths_per_day", "seasonal_pct_mean"]
r.h2("Seasonality: STL decomposition")
r.md(f"""**STL** (Seasonal-Trend decomposition using Loess) splits the monthly series into a smooth
**trend**, a **seasonal** pattern that repeats every {sc['period']} months (and may change slowly over the
years), and a **remainder**. It is fitted to the logarithm of the counts, so the decomposition is
multiplicative: the seasonal and remainder components are read as percentages of the trend, and the
seasonal swing can grow with the number of deaths. Settings (`config.yaml`): seasonal window
{sc['seasonal_window']} years, trend window {sc['trend_window']} months, robust fitting
{'on' if sc['robust'] else 'off'} (outlying months get a low weight and do not distort trend and season).

Part of any monthly pattern in counts is only the **calendar**: February has 28 or 29 days, other months
30 or 31 (up to {100 * (31 / 28 - 1):.0f}% more). The same decomposition is therefore also fitted to
**deaths per day** (count ÷ days in the month), which removes that effect.

The trend rises from {tr.iloc[0]:,.0f} deaths per month in {sf} to {tr.iloc[-1]:,.0f} in {sl}, with
a flat stretch in 2020–2021. It dominates the series (strength of trend
{ssum.loc['deaths', 'strength_trend']:.3f} on a 0–1 scale). The seasonal component of the counts spans
{ssum.loc['deaths', 'seasonal_range_pct']:.1f} percentage points, from {cnt.min():+.1f}% in {MON[cnt.idxmin() - 1]}
to {cnt.max():+.1f}% in {MON[cnt.idxmax() - 1]}; the remainder has a standard deviation of
{ssum.loc['deaths', 'remainder_sd_pct']:.1f}%. The robust fit down-weights {len(low)} of {len(d)} months: the
largest are the pandemic months ({len(covid)} months in 2020–2022 below the expected level, down to
{covid['remainder_pct'].min():.1f}% in {int(covid.loc[covid['remainder_pct'].idxmin(), 'year'])}-{int(covid.loc[covid['remainder_pct'].idxmin(), 'month']):02d})
and **{len(feb_leap)} leap-year Februaries** ({", ".join(str(int(y)) for y in feb_leap['year'])}; one extra day
= +3.6%), another calendar effect.""")
r.figure(sm.input.plot_stl, f"STL decomposition of monthly cancer deaths, Brazil, {sf}–{sl}: data and trend "
         "(top), seasonal component (middle) and remainder (bottom), as % of the trend; red points = months "
         "down-weighted by the robust fit.")
r.md(f"""Without the calendar the seasonal pattern is much smaller and simpler: over all years, the seasonal
component of deaths per day spans
{ssum.loc['deaths_per_day', 'seasonal_range_pct']:.1f} points instead of
{ssum.loc['deaths', 'seasonal_range_pct']:.1f} (strength of seasonality {ssum.loc['deaths_per_day', 'strength_seasonal']:.2f}
instead of {ssum.loc['deaths', 'strength_seasonal']:.2f}). Per day, deaths are above the trend from
{MON[high_p.min() - 1]} to {MON[high_p.max() - 1]} (peak {MON[pdy.idxmax() - 1]}, {pdy.max():+.1f}%) and below it
in the rest of the year (lowest {MON[pdy.idxmin() - 1]}, {pdy.min():+.1f}%): a single wave, higher in the
Brazilian autumn and winter. This is a common pattern for deaths of people with chronic disease (respiratory
infections and other cold-season causes precipitate the death of frail patients) and is a hypothesis here,
not something these data test. The wave is small, about {pdy.max() - pdy.min():.0f}% from the mean peak to the mean trough,
and the pattern was stable: the mean effect of each month in the first and last decade of the series
differs by at most {(sbm.loc['deaths_per_day', 'seasonal_pct_first_decade'] - sbm.loc['deaths_per_day', 'seasonal_pct_last_decade']).abs().max():.1f}
points. Brazil spans very different climates, so the national wave may average out stronger regional ones.

As a reference, the same decomposition was fitted to **deaths of all causes per day** (same SIM files,
records without a month left out). The figure compares the two series per day only: the count per month
is not shown because most of its pattern is month length (see above). Deaths of all causes have a much
stronger winter wave: on average from {alld.min():+.1f}% in {MON[alld.idxmin() - 1]} to {alld.max():+.1f}% in
{MON[alld.idxmax() - 1]} ({alld.max() - alld.min():.1f} points, against {pdy.max() - pdy.min():.1f} for cancer;
strength of seasonality {ssum.loc['all_deaths_per_day', 'strength_seasonal']:.2f}). Cancer deaths peak earlier
({MON[pdy.idxmax() - 1]}) and with about {(alld.max() - alld.min()) / (pdy.max() - pdy.min()):.0f} times
less amplitude. So cancer deaths follow the general winter excess only weakly: most of the seasonal
mortality in Brazil comes from other causes (most likely respiratory and cardiovascular, which these
data do not separate). The all-cause remainder is
also much noisier (SD {ssum.loc['all_deaths_per_day', 'remainder_sd_pct']:.1f}% vs
{ssum.loc['deaths_per_day', 'remainder_sd_pct']:.1f}%), with the largest departure in
{ssum.loc['all_deaths_per_day', 'largest_remainder_month']} ({ssum.loc['all_deaths_per_day', 'largest_remainder_pct']:+.0f}%,
the COVID-19 peak).""")
r.figure(sm.input.plot_stl_month, f"Seasonal effect of each month (STL seasonal component, mean over {sf}–{sl}, "
         "band = range across years) for cancer deaths per day and deaths of all causes per day.")

lbt = pd.read_csv(sm.input.stl_ljungbox, sep="\t")
acft = pd.read_csv(sm.input.stl_acf, sep="\t")
lbd = lbt[lbt["series"] == "deaths_per_day"].set_index(["period", "lags"])
ad = acft[acft["series"] == "deaths_per_day"]
per_all, per_pre = list(dict.fromkeys(ad["period"]))
a_all = ad[ad["period"] == per_all].set_index("lag")
a_pre = ad[ad["period"] == per_pre].set_index("lag")
out_pre = a_pre[a_pre["acf"].abs() > a_pre["bound"]].index.tolist()
fp = lambda x: "<0.001" if x < 0.001 else f"{x:.2f}"
r.md(f"""**Residual diagnostics.** If the decomposition has captured the structure of the series, the
remainder should be white noise: no correlation between a month and the months before it. The
autocorrelation (ACF) and partial autocorrelation (PACF) of the remainder of deaths per day, and the
Ljung–Box test (null hypothesis: no autocorrelation up to the given lag), check this.

- **{per_pre.replace('-', '–')}** ({int(a_pre['n_months'].iloc[0])} months): lag-1 autocorrelation {a_pre.loc[1, 'acf']:+.2f}
  (95% white-noise limits ±{a_pre['bound'].iloc[0]:.2f}); Ljung–Box p = {fp(lbd.loc[(per_pre, 12), 'p_value'])} at 12 lags
  and {fp(lbd.loc[(per_pre, 24), 'p_value'])} at 24. The remainder is compatible with white noise: no hidden
  cycle, leftover seasonality or month-to-month dependence. {"Only lag " + ", ".join(map(str, out_pre)) + " falls outside the limits (" + f"{a_pre.loc[out_pre[0], 'acf']:+.2f}" + "), a negative correlation at a multiple of the period that is typical of the seasonal smoothing of STL itself." if out_pre else ""}
- **{per_all.replace('-', '–')}** ({int(a_all['n_months'].iloc[0])} months): lag-1 autocorrelation rises to
  **{a_all.loc[1, 'acf']:+.2f}** and Ljung–Box p = {fp(lbd.loc[(per_all, 12), 'p_value'])}. The pandemic months fall
  below the expected level **in a row**, so their remainders are correlated: COVID-19 was a sustained shock,
  not isolated noisy months. This supports treating 2020–2022 as an intervention in the counterfactual
  analysis rather than as noise.""")
r.figure(sm.input.plot_stl_acf, "Autocorrelation (top) and partial autocorrelation (bottom) of the STL remainder "
         "of deaths per day, for the whole series and before 2020; grey band = 95% limits for white noise.")
tt = sbm.reset_index()
tt["series"] = tt["series"].map({"deaths": "Cancer deaths per month", "deaths_per_day": "Cancer deaths per day",
                                 "all_deaths_per_day": "Deaths of all causes per day"})
tt["month"] = tt["month"].map(lambda m_: MON[m_ - 1])
r.table(tt.rename(columns={"series": "Series", "month": "Month", "seasonal_pct_mean": "Mean (%)",
                           "seasonal_pct_min": "Min (%)", "seasonal_pct_max": "Max (%)",
                           "seasonal_pct_first_decade": f"{sf}–{sf + 9} (%)",
                           "seasonal_pct_last_decade": f"{sl - 9}–{sl} (%)"}),
        "Seasonal effect per month (`results/stl_seasonal_by_month.tsv`); every month's components are in "
        "`results/stl_monthly.tsv`.", digits=2, collapsed=True)

r.h3("By region, with climate")
sr = pd.read_csv(sm.input.season_region, sep="\t")
srs = pd.read_csv(sm.input.season_region_summary, sep="\t").set_index("area")
cl = pd.read_csv(sm.input.climate, sep="\t")
cst = pd.read_csv(sm.input.climate_stations, sep="\t").dropna(subset=["value"])
ufs_all = set(pd.read_csv(sm.input.ufs, sep="\t")["abbreviation"])
ccfg = cfg["climate"]["normals"]["variables"]
nst = {v: cst[cst["variable"] == v]["station"].nunique() for v in ccfg}
nost = {v: sorted(ufs_all - set(cst[cst["variable"] == v]["abbreviation"])) for v in ccfg}
REG = ["North", "Northeast", "Southeast", "South", "Center-West"]
corr = {}
for a_ in ["Brazil"] + REG:
    x = sr[sr["area"] == a_].set_index("month")["seasonal_pct_mean"]
    corr[a_] = {v: x.corr(cl[(cl["area"] == a_) & (cl["variable"] == v)].set_index("month")["value"]) for v in ccfg}
tclim = cl[cl["variable"] == "temperature"].groupby("area")["value"].agg(lambda v: v.max() - v.min())
early = [a_ for a_ in REG if srs.loc[a_, "peak_month"] <= 4]
_pm = sorted({int(m_) for m_ in srs.loc[early, "peak_month"]})
pk_early = MON[_pm[0] - 1] if len(_pm) == 1 else f"{MON[_pm[0] - 1]}–{MON[_pm[-1] - 1]}"
r.md(f"""The same STL (deaths per day, same settings) was fitted to the cancer deaths of each region of
residence (deaths per state and month from the all-causes table; {sum(srs.loc[REG, 'deaths']):,} deaths with a
valid month). Climate comes from the **INMET climatological normals 1991–2020** (mean temperature and
relative humidity per station and month; {nst['temperature']} stations for temperature, {nst['humidity']} for
humidity): stations were averaged per state and states averaged per region **weighted by population**, so
the curve describes the climate where people live rather than the area of the region. States without a
station: {", ".join(nost['temperature']) or "none"} (temperature), {", ".join(nost['humidity']) or "none"} (humidity);
they are left out of their region's mean. Normals are long-term means, so this compares the *average*
seasonal shape of deaths with the *average* climate, not year-to-year weather.

The seasonal wave of cancer deaths is similar in size everywhere ({srs.loc[REG, 'mean_range_pct'].min():.1f}–{srs.loc[REG, 'mean_range_pct'].max():.1f}
points from peak to trough) but **not in timing**:

- **South**: peak in {MON[int(srs.loc['South', 'peak_month']) - 1]}–July ({srs.loc['South', 'peak_pct']:+.1f}%), the
  coldest months; the South has the largest temperature cycle ({tclim['South']:.1f} °C between the warmest and
  coldest month).
- **Southeast**: peak in {MON[int(srs.loc['Southeast', 'peak_month']) - 1]}, as for Brazil, with a moderate
  temperature cycle ({tclim['Southeast']:.1f} °C).
- **{", ".join(early)}**: peak earlier, in {pk_early}.
  In the North and Northeast temperature barely changes over the year ({tclim['North']:.1f} and
  {tclim['Northeast']:.1f} °C), so cold cannot drive their wave; their peak falls in the rainy season
  (in the North, the most humid months). In the
  Center-West, whose dry season (lowest humidity in August–September) is the strongest of the
  regions, the wave is the weakest (strength of seasonality {srs.loc['Center-West', 'strength_seasonal']:.2f},
  against {srs.loc['South', 'strength_seasonal']:.2f} in the South).
- Everywhere the lowest months are at the end of the year (trough in
  {", ".join(sorted({MON[int(m_) - 1] for m_ in srs.loc[REG, 'trough_month']}, key=MON.index))}).

Across the 12 monthly means, the seasonal effect of deaths goes with **humidity** in every region
(correlation {min(corr[a_]['humidity'] for a_ in REG):+.2f} to {max(corr[a_]['humidity'] for a_ in REG):+.2f}), more
consistently than with temperature ({min(corr[a_]['temperature'] for a_ in REG):+.2f} to
{max(corr[a_]['temperature'] for a_ in REG):+.2f}; close to zero in the Northeast and Center-West). This does not mean
that humidity itself matters: in each region the humid months are also the months of a given season,
and anything else seasonal (infections, holidays, health-service activity) moves with them.

So the national peak in {MON[int(srs.loc['Brazil', 'peak_month']) - 1]} averages two different patterns: a cold-season
peak in the South and Southeast and an earlier, rainy-season peak in the North, Northeast and Center-West.
The same split is known for respiratory infections in Brazil (influenza and RSV peak in the
rainy season in the North and Northeast and in winter in the South), a plausible link because
infections often precipitate the death of frail cancer patients; these data do not test it. Correlations
over 12 monthly means are descriptive only (strongly autocorrelated curves, no inference).""")
r.figure(sm.input.plot_season_climate, f"Top: STL seasonal effect of cancer deaths per day (mean over "
         f"{int(srs['first_year'].min())}–{int(srs['last_year'].max())}), Brazil and regions. Middle and bottom: mean "
         "temperature and relative humidity per month (INMET normals 1991–2020; station means per state, states "
         "weighted by population). Values in `results/stl_seasonal_by_region.tsv` and "
         "`results/climate_normals_region_month.tsv`.")
ct = pd.DataFrame({a_: {"Peak": MON[int(srs.loc[a_, 'peak_month']) - 1], "Trough": MON[int(srs.loc[a_, 'trough_month']) - 1],
                        "Range (points)": round(srs.loc[a_, 'mean_range_pct'], 1),
                        "Strength of seasonality": round(srs.loc[a_, 'strength_seasonal'], 2),
                        "r with temperature": round(corr[a_]['temperature'], 2),
                        "r with humidity": round(corr[a_]['humidity'], 2)} for a_ in ["Brazil"] + REG}).T
r.table(ct.reset_index().rename(columns={"index": "Area"}),
        "Seasonal wave of cancer deaths per day by area, and its correlation (Pearson, 12 monthly means) with "
        "the climate normals (`results/stl_region_summary.tsv`).", digits=2)

r.h3("By immediate cause of death")
ics = pd.read_csv(sm.input.ic_summary, sep="\t").set_index("group")
icg = [g for g in ics.index if g not in ("All cancer deaths",)]
icf, icl = int(ics["first_year"].iloc[0]), int(ics["last_year"].iloc[0])
icfg = cfg["immediate_cause"]["groups"]
short = {g: re.sub(r" \(.*\)$", "", g) for g in icg}


def icd(g):
    x = ics.loc[g]
    return (f"peak {MON[int(x['peak_month']) - 1]} {x['peak_pct']:+.1f}%, trough "
            f"{MON[int(x['trough_month']) - 1]} {x['trough_pct']:+.1f}%")


big = ics.loc[icg].sort_values("mean_range_pct", ascending=False)
resp, seps, card, canc = (next(g for g in icg if g.startswith(k)) for k in ("Pneumonia", "Sepsis", "Cardiovascular", "Cancer itself"))
r.md(f"""Every death in this analysis has cancer as the underlying cause, but the death certificate also
records the **immediate cause**: the condition that directly led to death (first code of line A,
`LINHAA`). Line A is poorly filled before {icf}, so this view covers {icf}–{icl}; {int(ics['blank_line_a'].iloc[0]):,}
deaths with an empty line A are left out. The codes were grouped as set in `config.yaml`; each group was
decomposed like the national series (STL of deaths per day).

The seasonal wave differs strongly by immediate cause:

- **{short[resp]}** ({ics.loc[resp, 'share_pct']:.1f}% of deaths) has the largest wave, {ics.loc[resp, 'mean_range_pct']:.1f}
  points ({icd(resp)}), the winter pattern of respiratory infections; **{short[card]}**
  ({ics.loc[card, 'share_pct']:.1f}%) follows the same shape ({icd(card)}). These are the causes that drive the
  winter peak of deaths of all causes.
- **{short[seps]}** ({ics.loc[seps, 'share_pct']:.1f}%) peaks much earlier ({icd(seps)}), in late summer and autumn,
  and is lowest in winter, as known for bacterial bloodstream infections, which are more frequent in hot
  months. It pulls the cancer curve towards March–May.
- **{short[canc]}** as the immediate cause ({ics.loc[canc, 'share_pct']:.1f}%), i.e. death from the progression
  of the tumour, is almost flat ({ics.loc[canc, 'mean_range_pct']:.1f} points).
- Respiratory failure, shock and ill-defined causes have intermediate waves that peak in March–May.

So the seasonality of cancer deaths is mostly the seasonality of the **complications** that end the
lives of cancer patients: small groups with strong but opposite waves (respiratory and cardiovascular in
winter, sepsis in late summer) on top of a large, almost non-seasonal core. This explains both why the
cancer wave is smaller than the all-cause one and why its peak comes earlier.

Certification changed over the period: the share of deaths with an ill-defined immediate cause fell from
{ics.loc['Other ill-defined (R00–R99)', 'share_first_year_pct']:.0f}% in {icf} to {ics.loc['Other ill-defined (R00–R99)', 'share_last_year_pct']:.0f}%
in {icl}, while sepsis rose from {ics.loc[seps, 'share_first_year_pct']:.0f}% to {ics.loc[seps, 'share_last_year_pct']:.0f}%.
Shares therefore compare badly across years; the seasonal effects are relative to each group's own
trend and are less affected.""")
r.figure(sm.input.plot_immediate_cause, f"Seasonal effect of cancer deaths per day by immediate cause of death "
         f"(STL, mean over {icf}–{icl}; band = range across years; dashed grey = all cancer deaths). Monthly counts "
         "in `results/immediate_cause_by_month.tsv`, seasonal effects in `results/immediate_cause_seasonal.tsv`.")
ict = ics.reset_index()
ict["Peak"] = ict["peak_month"].map(lambda m_: MON[int(m_) - 1])
ict["Trough"] = ict["trough_month"].map(lambda m_: MON[int(m_) - 1])
r.table(ict[["group", "deaths", "share_pct", "share_first_year_pct", "share_last_year_pct", "Peak", "Trough",
             "mean_range_pct", "strength_seasonal"]].rename(columns={
    "group": "Immediate cause", "deaths": "Deaths", "share_pct": "Share (%)",
    "share_first_year_pct": f"Share {icf} (%)", "share_last_year_pct": f"Share {icl} (%)",
    "mean_range_pct": "Range (points)", "strength_seasonal": "Strength of seasonality"}),
    f"Cancer deaths by immediate cause, {icf}–{icl} (`results/immediate_cause_summary.tsv`).", digits=2)

# ---------------------------------------------------------------------------------------------------------
r.h2("Age at death and age-specific trends")
aad = pd.read_csv(sm.input.age_at_death, sep="\t")
ab = pd.read_csv(sm.input.age_table, sep="\t")
ex_age = pd.read_csv(sm.input.age_excluded, sep="\t").groupby("reason")["deaths"].sum()
pop_sa = pd.read_csv(sm.input.population_age, sep="\t")
aa = aad[(aad["site"] == "All cancers")].set_index(["sex", "year"])
a0, a1 = int(aad["year"].min()), int(aad["year"].max())
py0, py1 = cfg["age"]["pyramid_years"]


sh70 = {y: 100 * ab[(ab["year"] == y) & (ab["age_start"] >= 70)]["deaths"].sum() / ab[ab["year"] == y]["deaths"].sum()
        for y in (py0, py1)}
sh50 = {y: 100 * ab[(ab["year"] == y) & (ab["age_start"] < 50)]["deaths"].sum() / ab[ab["year"] == y]["deaths"].sum()
        for y in (py0, py1)}
pop70 = {y: 100 * pop_sa[(pop_sa["year"] == y) & (pop_sa["age"] >= 70)]["population"].sum()
         / pop_sa[pop_sa["year"] == y]["population"].sum() for y in (py0, py1)}
r.md(f"""Age at death comes from the SIM field `IDADE` (unit + value; deaths under one year count as age 0).
Age is unknown for only **{int(ex_age.get('unknown age', 0)):,}** deaths
({100 * ex_age.get('unknown age', 0) / n_all:.2f}%) and sex for {int(ex_age.get('unknown sex', 0)):,}; both
are left out of this section. Four views are shown: the age at death over time, the age–sex distribution
of deaths, the trends of the age-specific rates, and an age-period-cohort model.""")

r.h3("Age at death")
m = aa["mean_age"]
r.md(f"""The mean age at death from cancer rose from **{m[('all', a0)]:.1f}** years in {a0} to
**{m[('all', a1)]:.1f}** in {a1} (median {aa.loc[('all', a0), 'median_age']:.0f} → {aa.loc[('all', a1), 'median_age']:.0f};
men {m[('male', a0)]:.1f} → {m[('male', a1)]:.1f}, women {m[('female', a0)]:.1f} → {m[('female', a1)]:.1f}). The
rise is steady and found for every site. It mostly reflects the **ageing of the population**, not a change
in the disease: the share of Brazilians aged 70 or more went from {pop70[py0]:.1f}% to {pop70[py1]:.1f}%
between {py0} and {py1}. Breast cancer kills the youngest (mean {aad[(aad['site'] == 'Breast (C50)') & (aad['year'] == a1)]['mean_age'].iloc[0]:.1f}
years in {a1}) and prostate cancer the oldest ({aad[(aad['site'] == 'Prostate (C61)') & (aad['year'] == a1)]['mean_age'].iloc[0]:.1f}).""")
r.figure(sm.input.plot_age_at_death, f"Mean age at death from cancer per year, {a0}–{a1}: all cancers (black) and "
         "the eight sites with most deaths (same colours as Figure 2). Values in `results/age_at_death.tsv` "
         "(also median and quartiles).")

r.h3("Age and sex distribution of deaths")
r.md(f"""The pyramid compares the **number** of cancer deaths by age and sex in {py0} and {py1}. Deaths at
70 or older were {sh70[py0]:.0f}% of all cancer deaths in {py0} and **{sh70[py1]:.0f}%** in {py1}; deaths
before 50 fell from {sh50[py0]:.0f}% to {sh50[py1]:.0f}%. In the youngest groups (under 20) the counts fell,
because there are fewer children and adolescents. Women die of cancer younger than men (more deaths in
the 30s–50s, from breast and cervix cancers), men outnumber women from the 60s to the late 80s. Counts mix risk and
population size; the rates follow.""")
r.figure(sm.input.plot_pyramid, f"Cancer deaths by 5-year age group and sex, {py0} (black outline) and {py1} "
         "(bars). Counts per year, sex, age group and ICD-10 site in `data/deaths_year_sex_age_site.tsv`.")

r.h3("Age-specific rates")
ar = pd.read_csv(sm.input.age_rates, sep="\t")
atr = pd.read_csv(sm.input.age_trends, sep="\t")
ra = ar[(ar["site"] == "All cancers") & (ar["sex"] == "all")]
rf_, rl_ = int(ra["year"].min()), int(ra["year"].max())
rr_ = ra.pivot(index="age_group", columns="year", values="rate")
ta = atr[(atr["site"] == "All cancers") & (atr["sex"] == "all")].set_index("age_group")
SEXW = {"all": "both sexes", "male": "men", "female": "women"}


def cell(site, sex, ag):
    x = atr[(atr["site"] == site) & (atr["sex"] == sex) & (atr["age_group"] == ag)].iloc[0]
    return f"{x['apc']:+.1f}%/yr (95% CI {x['apc_lo']:+.1f} to {x['apc_hi']:+.1f})"


sig = atr.dropna(subset=["apc"])
young = sig[(sig["age_group"] == "20–39") & (sig["apc_lo"] > 0)]
r.md(f"""Age-specific rates (deaths per 100,000 people of that age, {rf_}–{rl_}, groups set in `config.yaml`)
remove both population growth and ageing. For all cancers they changed little: the
annual percent change (APC, quasi-Poisson regression of yearly deaths on calendar year with the log
population as offset) is between {ta['apc'].min():+.1f}% and {ta['apc'].max():+.1f}% per year in every
age group. The 80+ rate rose most ({rr_.loc['80+', rf_]:.0f} → {rr_.loc['80+', rl_]:.0f} per 100,000), but
part of that is the open age group itself getting older (more people over 90 inside "80+").

The heatmap shows where the risk changes, by site and age:

- **Colon** rises in every adult age group, for both sexes, including the young: 20–39 years
  {cell('Colon (C18)', 'male', '20–39')} in men and {cell('Colon (C18)', 'female', '20–39')} in women. The
  increase of colorectal cancer in young adults described in high-income countries is also seen here,
  but at about the same pace as in older adults.
- **Cervix uteri** goes in opposite directions: it falls at 50–79 years, but rises in women aged 20–39
  ({cell('Cervix uteri (C53)', 'female', '20–39')}; {ar[(ar['site'] == 'Cervix uteri (C53)') & (ar['age_group'] == '20–39') & (ar['year'] == rf_)]['rate'].iloc[0]:.1f}
  → {ar[(ar['site'] == 'Cervix uteri (C53)') & (ar['age_group'] == '20–39') & (ar['year'] == rl_)]['rate'].iloc[0]:.1f} per 100,000).
- **Lung**: in men it falls most at 40–59 years, i.e. in the generations that smoked less; in women it
  falls at 40–49 and rises from 60 on ({cell('Lung (C34)', 'female', '80+')} at 80+), the late arrival
  of the female smoking epidemic.
- **Stomach** and **oesophagus** fall at almost every age; **pancreas** rises at every age.

In total, {len(young)} of {int((sig['age_group'] == '20–39').sum())} series have a significant rise at 20–39 years
({', '.join(young['site'].str.replace(r' \\(C..\\)', '', regex=True) + ' ' + young['sex'].map(SEXW))}).
Rates at young ages rest on few deaths per year, and part of a rise can be better diagnosis and
certification; they are a signal to follow, not a measure of incidence.""")
r.figure(sm.input.plot_age_rates, f"Age-specific cancer death rates, all cancers, both sexes, {rf_}–{rl_} "
         "(log scale). All series in `results/age_specific_rates.tsv`.")
r.figure(sm.input.plot_age_trends, f"Annual percent change {rf_}–{rl_} of the age-specific death rate, per site, "
         "sex and age group (quasi-Poisson regression on year). Bold: 95% CI excludes 0. Estimates and CIs in "
         "`results/age_specific_trends.tsv`.")

r.h3("Age-period-cohort model")
apc_s = pd.read_csv(sm.input.apc_summary, sep="\t").set_index("series")
apc_l = pd.read_csv(sm.input.apc_local, sep="\t")
apc_c = pd.read_csv(sm.input.apc_cohort, sep="\t")
acfg = cfg["apc"]
ns = len(apc_s)
n_coh = int((apc_s["p_cohort_curvature"] < 0.05).sum())


def coh(series, c):
    x = apc_c[(apc_c["series"] == series) & (apc_c["cohort"] == c)].iloc[0]
    return f"{x['rr']:.2f} [{x['lo']:.2f}–{x['hi']:.2f}]"


ref_c = int(apc_c.loc[apc_c["reference"], "cohort"].iloc[0])
cmin, cmax = int(apc_c["cohort"].min()), int(apc_c["cohort"].max())
lm = apc_l[apc_l["series"] == "Lung (C34), men"].set_index("age_group")["local_drift"]
lw_peak = int(apc_c[apc_c["series"] == "Lung (C34), women"].set_index("cohort")["rr"].idxmax())
r.md(f"""A death rate can change with **age** (biology), **period** (calendar year: diagnosis, treatment,
coding, COVID-19) and **birth cohort** (exposures that a generation carries through life, such as
smoking or infections). The age-period-cohort (APC) model separates them. The data form a Lexis table:
{len(range(acfg['age_min'], acfg['age_max'] + 1, 5))} five-year age groups ({apc_s['ages'].iloc[0]}) × five five-year periods
({apc_s['periods'].iloc[0]}), so {int(apc_s['n_cohorts'].iloc[0])} overlapping birth cohorts ({cmin}–{cmax}, labelled by the
central year of birth); the model is Poisson with the log population as offset and over-dispersion
(quasi-Poisson scale {apc_s['scale'].min():.1f}–{apc_s['scale'].max():.1f}).

Because cohort = period − age, the three **linear** trends cannot be separated: only their sum and the
curvatures (departures from a straight line) are identifiable. The estimable quantities are reported,
as in the NCI APC Web Tool (Rosenberg et al. 2014):

- **net drift**: the overall annual percent change of the rate within the age range;
- **local drifts**: the annual percent change within each age group;
- **cohort rate ratios**: the risk of each birth cohort relative to the {ref_c} cohort, adjusted for age
  and period (curvature plus net drift).

Cohort effects beyond the drift are significant (F test, APC vs age-period model, p < 0.05) in
**{n_coh} of {ns}** series. The main findings:

- **Lung, men** (net drift {apc_s.loc['Lung (C34), men', 'net_drift']:+.2f}%/yr): the risk falls cohort by
  cohort since those born around 1930 (RR {coh('Lung (C34), men', 1930)} relative to {ref_c}; 95% CI in brackets), and the
  cohorts born from 1975 have half the risk ({coh('Lung (C34), men', 1980)} for 1980). Local drifts are
  most negative at {lm.idxmin()} years ({lm.min():+.1f}%/yr): the decline moves up the age range with
  the generations that started smoking less (Brazil's tobacco control since the late 1980s).
- **Lung, women** (net drift {apc_s.loc['Lung (C34), women', 'net_drift']:+.2f}%/yr): the cohort risk
  **rose** up to the cohorts born around {lw_peak} and fell after (RR {coh('Lung (C34), women', 1930)} for
  1930, {coh('Lung (C34), women', 1980)} for 1980), the signature of a smoking epidemic that started and
  peaked a generation later than in men. That is why the female rate still rises at older ages.
- **Colon, both sexes** (net drift {apc_s.loc['Colon (C18), both sexes', 'net_drift']:+.2f}%/yr): the risk rises
  almost linearly across all cohorts, from {coh('Colon (C18), both sexes', cmin)} for {cmin} to
  {coh('Colon (C18), both sexes', cmax)} for {cmax}: each generation carries more risk (diet, obesity,
  inactivity), with no sign of levelling off.
- **Cervix uteri** (net drift {apc_s.loc['Cervix uteri (C53), women', 'net_drift']:+.2f}%/yr): the risk fell
  from the cohorts born in the 1930s to those born in the 1960s–70s (consistent with Pap smear screening), but **rises
  again** in women born from 1975 (RR {coh('Cervix uteri (C53), women', cmax)} for {cmax}). The most recent
  cohorts are seen only in the youngest age groups (the 1990 cohort only at 30–34 years), so this is a signal
  worth following, consistent with the rise of the 20–39 rate above (HPV vaccination started in 2014 and
  does not reach these cohorts yet).
- **All cancers**: in men the cohorts born after {ref_c} have a clearly lower risk (largely lung and
  stomach); in women the risk is flat for the older cohorts and rises for those born after 1975.

The youngest cohorts are estimated from one or two age groups only and have wide intervals; the APC
model also assumes that the effects add on the log scale.""")
r.figure(sm.input.plot_apc_cohort, f"Birth cohort rate ratios (relative to the {ref_c} cohort, black point; log scale; "
         f"95% CI band) from age-period-cohort models, ages {apc_s['ages'].iloc[0]}, periods {apc_s['periods'].iloc[0]}. "
         "Values in `results/apc_cohort_rr.tsv`; period rate ratios in `results/apc_period_rr.tsv`.")
r.figure(sm.input.plot_apc_local, "Local drifts: annual percent change of the death rate within each age group "
         "(95% CI); dashed line: net drift. Values in `results/apc_local_drifts.tsv`.")
t = apc_s.reset_index()
t["Net drift (%/yr, 95% CI)"] = t.apply(lambda x: f"{x['net_drift']:+.2f} ({x['net_drift_lo']:+.2f} to {x['net_drift_hi']:+.2f})", axis=1)
t["Deaths"] = t["deaths"].map("{:,}".format)
t["Scale"] = t["scale"].round(2)
t["p cohort"] = t["p_cohort_curvature"].map(lambda p: "<0.001" if p < 0.001 else f"{p:.3f}")
t["p period"] = t["p_period_curvature"].map(lambda p: "<0.001" if p < 0.001 else f"{p:.3f}")
r.table(t[["series", "Deaths", "Net drift (%/yr, 95% CI)", "Scale", "p cohort", "p period"]].rename(
    columns={"series": "Series"}),
    "Age-period-cohort models: net drift, over-dispersion scale and F tests of the cohort and period "
    "curvatures (`results/apc_summary.tsv`).")

r.h2("Cancer cases treated in the SUS: Painel-Oncologia")
pq = pd.read_csv(sm.input.painel_qc, sep="\t")
pm = pd.read_csv(sm.input.painel_month, sep="\t")
pa = pd.read_csv(sm.input.painel_asr, sep="\t")
pt = pd.read_csv(sm.input.painel_delay, sep="\t")
ps_ = pd.read_csv(sm.input.painel_stage, sep="\t")
pf, pl = cfg["painel"]["first_year"], cfg["painel"]["last_year"]
pper = f"{pf}–{pl}"
mal = pq[pq["category"] == "malignant"].set_index("year")["records"]
yr_files = (int(pq["year"].min()), int(pq["year"].max()))
mm = pm[pm["category"] == "malignant"].groupby(["year", "month"])["cases"].sum()
covid_apr = 100 * (mm.loc[(2020, 4)] / mm.loc[(2019, 4)] - 1)
covid_year = 100 * (mal.loc[2020] / mal.loc[2019] - 1)
pa_p = pa[pa["period"] == pper]
br_ = pa_p[pa_p["area"] == "Brazil"].set_index("site")
ratio = br_["mortality_case_ratio"].sort_values()
over1 = [s_ for s_ in ratio.index if ratio[s_] > 1]
allr = pa_p[pa_p["site"] == "All cancers"].set_index("area")["mortality_case_ratio"]
reg_r = allr.drop("Brazil")
n_top = int((pa_p[pa_p["area"] != "Brazil"].sort_values("mortality_case_ratio").groupby("site").tail(1)["area"]
             == reg_r.idxmax()).sum())
d_all = pt[(pt["site"] == "All cancers")].set_index(["area", "period"])
db = d_all.loc[("Brazil", pper)]
d_reg = d_all.xs(pper, level="period").drop("Brazil")["pct_within_60"]
d_site = pt[(pt["period"] == pper) & (pt["area"] == "Brazil")].set_index("site")["pct_within_60"].drop("All cancers")
d_years = d_all.xs("Brazil", level="area").drop(pper)["pct_within_60"]
st_br = ps_[ps_["area"] == "Brazil"].set_index("site")
st_all = st_br.loc["All cancers"]


def site_short(x):
    return x.split(" (")[0].lower()


r.md(f"""The SIM counts deaths. To look at **cases**, the project uses the DATASUS **Painel-Oncologia**
(files `POBR{yr_files[0]}`–`POBR{yr_files[1]}` in `$DATA/{cfg['painel']['dataset']}/`), built to monitor
Law 12.732/2012 (treatment must start within 60 days of the pathology report). One record is one **case**:
a national health card (CNS) plus an ICD-10 code, diagnosed by a pathology exam and/or treated (surgery,
chemotherapy, radiotherapy) **in the SUS**, with the dates of diagnosis and of first treatment, the
stage recorded at chemotherapy or radiotherapy, age, sex and municipality of residence. Only counts leave
`$DATA`: the files are read, aggregated by year, region, sex, age group and site, and discarded.

This is **not population incidence**, for three reasons:

- **SUS only.** People diagnosed and treated privately are missing, while the SIM counts every death.
  The share of private care is largest in the Southeast and South.
- **Recording changed.** Until May 2018 the Painel recorded pathology only for breast and cervix (SISCAN);
  other cancers entered only when a treatment carried a diagnosis. Malignant cases went from
  {mal.loc[2017]:,} in 2017 to {mal.loc[2019]:,} in 2019, a jump that is recording, not disease.
- **Recent years are incomplete.** Treatments are linked to diagnoses months later, and the files are
  revised every month. The analysis keeps **{pper}**: complete recording and complete follow-up.

Within those limits the Painel shows the COVID-19 shock directly: malignant diagnoses in April 2020 were
{abs(covid_apr):.0f}% below April 2019, and the whole of 2020 was {abs(covid_year):.0f}% below 2019.""")
r.figure(sm.input.plot_painel_month, f"SUS cancer cases per month by date of diagnosis, Brazil, by category "
         f"(Painel-Oncologia, {yr_files[0]}–{yr_files[1] - 1}; the last file year is partial and not shown). "
         "Shaded: the analysis period. The fall after 2023 is the reporting lag, not fewer cancers.")

r.h3("Deaths relative to SUS cases")
r.md(f"""For each site the case rate is age-standardised exactly like the death rate (Segi–Doll standard,
same population). The **ratio of the death ASR to the case ASR** over {pper} then compares the two
sources. In a population registry this mortality-to-incidence ratio approximates 1 − survival; here it
also measures **how many people who die of a cancer never appear as a SUS case**.

- For **{", ".join(site_short(x) for x in over1)}**, there are *more deaths than SUS cases*
  (ratio up to {ratio.max():.1f} for {site_short(ratio.idxmax())}). These cancers kill fast and are often
  diagnosed by imaging or at death, without pathology or oncological treatment, so they never reach the
  Painel.
- For **{", ".join(site_short(x) for x in ratio.index[:3])}**, the ratio is about
  {ratio.iloc[0]:.2f}–{ratio.iloc[2]:.2f}: cancers with good survival and pathology-based screening.
- For all cancers the ratio is {allr['Brazil']:.2f} in Brazil, {reg_r.max():.2f} in the {reg_r.idxmax()} and
  {reg_r.min():.2f} in the {reg_r.idxmin()}. The {reg_r.idxmax()} has the highest ratio for {n_top} of the
  {len(ratio)} sites: more deaths per recorded case, consistent with later diagnosis and fewer people
  reaching treatment. Private care cannot explain it, since it would push the ratio up in the Southeast
  and South instead.""")
r.figure(sm.input.plot_painel_ratio, f"Death ASR (SIM) divided by SUS case ASR (Painel-Oncologia), mean of "
         f"{pper}, per site: Brazil (black bar, value) and regions (dots), log scale. All cancers: cases are "
         "C00–C97 except C44 (non-melanoma skin).")

r.h3("Time to first treatment and stage")
r.md(f"""Of the {int(db['cases']):,} malignant cases diagnosed in {pper}, **{db['pct_no_treatment']:.0f}%** have
no SUS treatment recorded (treated elsewhere, not treated, died first, or a record that was not linked).
Among those treated, **{db['pct_within_60']:.0f}%** started within the 60 days set by law
({db['pct_within_30']:.0f}% within 30) and {db['pct_over_180']:.0f}% waited more than 180 days. The share
did not improve over the period ({d_years.iloc[0]:.0f}% in {pf}, {d_years.iloc[-1]:.0f}% in {pl}). By region
it went from {d_reg.min():.0f}% in the {d_reg.idxmin()} to {d_reg.max():.0f}% in the {d_reg.idxmax()}.

By site, the fast cancers are treated soonest ({site_short(d_site.idxmax())} {d_site.max():.0f}%) and
**{site_short(d_site.idxmin())}** ({d_site.min():.0f}%) and breast ({d_site['Breast (C50)']:.0f}%) the
slowest. For prostate part of the wait is deliberate (active surveillance of low-risk tumours); for
breast it is a delay that the law was meant to prevent.

At the first chemotherapy or radiotherapy, **{st_all['pct_stage_III_IV']:.0f}%** of staged cases are
stage III–IV. This is not the stage distribution of all cases: surgery, the usual first treatment of
early cancers, carries no stage and is left out, so late stages are over-represented.""")
r.figure(sm.input.plot_painel_delay, f"Left: share of treated malignant cases that started treatment within 60 "
         f"days of the pathology report, per year of diagnosis and region. Right: time from diagnosis to first "
         f"treatment per site, Brazil, {pper}.")
r.figure(sm.input.plot_painel_stage, f"Stage recorded at the first chemotherapy or radiotherapy, Brazil, "
         f"{pper} (sites with at least 500 staged cases).")
tab = pa_p[pa_p["area"] == "Brazil"][["site", "cases", "deaths", "case_asr", "death_asr", "mortality_case_ratio"]]
tab = tab.merge(pt[(pt["period"] == pper) & (pt["area"] == "Brazil")][["site", "pct_no_treatment", "pct_within_60"]],
                on="site").merge(st_br[["pct_stage_III_IV"]].reset_index(), on="site", how="left")
r.table(tab.rename(columns={"site": "Site", "cases": "SUS cases", "deaths": "Deaths", "case_asr": "Case ASR",
                            "death_asr": "Death ASR", "mortality_case_ratio": "Deaths / cases",
                            "pct_no_treatment": "No treatment (%)", "pct_within_60": "Treated ≤ 60 days (%)",
                            "pct_stage_III_IV": "Stage III–IV (%)"}),
        f"SUS cases (Painel-Oncologia) and deaths (SIM), Brazil, {pper}: totals, mean age-standardised rates "
        "per 100,000, their ratio, treatment and stage (`results/painel_asr.tsv`, "
        "`results/painel_time_to_treatment_summary.tsv`, `results/painel_stage.tsv`).", digits=2)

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
             ("results/cancer_by_region_year.tsv", "Per year and area (Brazil, regions): cancer deaths, deaths of all causes, cancer share, population, rate per 100,000"),
             ("data/uf_regions.tsv", "IBGE state codes, abbreviations, names and regions"),
             ("data/icd10_cancer_sites.tsv", "Short English names of the ICD-10 categories C00–C97"),
             ("results/asr_by_year.tsv", "Crude and age-standardised rates (95% CI) per site, area, sex and year"),
             ("results/asr_excluded.tsv", "Deaths left out of the rates (unknown age) or kept only for both sexes (unknown sex)"),
             ("data/standard_population_segi.tsv", "Segi–Doll world standard population, 80+ merged"),
             ("plots/asr_vs_crude.png", "Figure 3"),
             ("plots/asr_by_region.png", "Figure 4"),
             ("results/asr_municipality.tsv", "Raw and empirical Bayes smoothed age-standardised rate, shrinkage weight, deaths and population per municipality and map year"),
             ("results/asr_municipality_excluded.tsv", "Deaths left out of the municipal rates (unknown age or municipality)"),
             ("plots/asr_municipality_map.png", "Figure 5"),
             ("results/joinpoint_segments.tsv", "Joinpoint segments: years, APC with 95% CI, p-value"),
             ("results/joinpoint_aapc.tsv", "AAPC with 95% CI, number and years of joinpoints, per series"),
             ("results/joinpoint_fitted.tsv", "Observed and fitted rate per series and year"),
             ("results/joinpoint_model_selection.tsv", "Best fit and BIC for each number of joinpoints"),
             ("plots/joinpoint_trends.png", "Figure 6"),
             ("plots/joinpoint_aapc.png", "Figure 7"),
             ("results/stl_monthly.tsv", "STL components per month (cancer deaths, cancer deaths per day, deaths of all causes per day): trend, seasonal and remainder (%), robust weight"),
             ("results/stl_seasonal_by_month.tsv", "Seasonal effect per calendar month: mean, range, first and last decade"),
             ("results/stl_summary.tsv", "Strength of trend and seasonality, remainder SD, down-weighted months"),
             ("plots/stl_decomposition.png", "Figure 9"),
             ("plots/stl_seasonal_by_month.png", "Figure 10"),
             ("results/stl_residual_acf.tsv", "ACF and PACF of the STL remainder per lag, series and period"),
             ("results/stl_ljungbox.tsv", "Ljung-Box tests of the STL remainder"),
             ("plots/stl_residual_acf.png", "Figure 11"),
             ("results/stl_seasonal_by_region.tsv", "STL seasonal effect of cancer deaths per day per area and month (mean, min, max)"),
             ("results/stl_region_summary.tsv", "Seasonal peak, trough, range and strength per area"),
             ("results/climate_normals_region_month.tsv", "INMET normals 1991-2020: mean temperature and relative humidity per area and month (population-weighted)"),
             ("results/climate_normals_stations.tsv", "INMET normals per station and month (long format)"),
             ("plots/season_climate_by_region.png", "Figure 12"),
             ("results/immediate_cause_by_month.tsv", "Cancer deaths per year, month and immediate-cause group (line A)"),
             ("results/immediate_cause_seasonal.tsv", "STL seasonal effect per immediate-cause group and month (mean, min, max)"),
             ("results/immediate_cause_summary.tsv", "Deaths, share, peak, trough, range and strength of seasonality per immediate-cause group"),
             ("plots/immediate_cause_seasonal.png", "Figure 13"),
             ("results/joinpoint_sensitivity.tsv", "Joinpoint results per series under each sensitivity scenario"),
             ("plots/joinpoint_sensitivity.png", "Figure 8"),
             ("data/deaths_year_sex_age_site.tsv", "Cancer deaths per year, sex, 5-year age group (90 = 90+) and ICD-10 site"),
             ("results/age_at_death.tsv", "Mean, median and quartiles of the age at death per site, sex and year"),
             ("results/deaths_by_age_excluded.tsv", "Deaths with unknown age or sex, per year"),
             ("plots/age_at_death.png", "Figure 14"),
             ("plots/death_pyramid.png", "Figure 15"),
             ("results/age_specific_rates.tsv", "Deaths, population and rate per site, sex, age group and year"),
             ("results/age_specific_trends.tsv", "Annual percent change (95% CI) of the age-specific rates"),
             ("plots/age_specific_rates.png", "Figure 16"),
             ("plots/age_specific_trends.png", "Figure 17"),
             ("results/apc_summary.tsv", "Age-period-cohort models: net drift, deviance, scale, curvature tests"),
             ("results/apc_local_drifts.tsv", "Local drifts per age group (95% CI)"),
             ("results/apc_cohort_rr.tsv", "Cohort rate ratios (95% CI)"),
             ("results/apc_period_rr.tsv", "Period rate ratios (95% CI)"),
             ("plots/apc_cohort_rr.png", "Figure 18"),
             ("plots/apc_local_drifts.png", "Figure 19"),
             ("data/painel_cases.tsv", "Painel-Oncologia: SUS cancer cases per year of diagnosis, region, sex, 5-year age group (80 = 80+) and ICD-10 C code"),
             ("data/painel_cases_month.tsv", "Painel-Oncologia: cases per year, month, region and category"),
             ("results/painel_qc.tsv", "Painel-Oncologia records per year and category, with unknown age or sex and no treatment"),
             ("results/painel_first_treatment.tsv", "Malignant cases per year, region, site, first treatment and stage"),
             ("results/painel_time_to_treatment.tsv", "Malignant cases per year, region, site and time to first treatment"),
             ("plots/painel_cases_by_month.png", "Figure 20"),
             ("results/painel_asr.tsv", "SUS case ASR, death ASR and their ratio per site, area and year (and the period mean)"),
             ("plots/painel_mortality_case_ratio.png", "Figure 21"),
             ("results/painel_time_to_treatment_summary.tsv", "Share untreated, treated within 30/60 days and after 180 days per year, area and site"),
             ("results/painel_stage.tsv", "Stage at first chemotherapy or radiotherapy per site and area"),
             ("plots/painel_time_to_treatment.png", "Figure 22"),
             ("plots/painel_stage.png", "Figure 23")],
    env_files=list(sm.input.envs), config_files=[sm.input.config], session_file=sm.input.session)
r.write(sm.output[0])
