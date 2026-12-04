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

r.h2("Cancer deaths by region")
reg = pd.read_csv(sm.input.region, sep="\t")
rf, rl = int(reg["year"].min()), int(reg["year"].max())
pct = reg.pivot(index="area", columns="year", values="pct_of_deaths")
regions = [a for a in pct.index if a != "Brazil"]
hi_p, lo_p = pct.loc[regions, rl].idxmax(), pct.loc[regions, rl].idxmin()
# The dip: the year with the largest fall in the Brazilian share against two years before
br = pct.loc["Brazil"].astype(float)
dip = int((br - br.shift(2)).idxmin())
pre = dip - 2
gap_first = pct.loc[regions, rf].max() - pct.loc[regions, rf].min()
gap_last = pct.loc[regions, rl].max() - pct.loc[regions, rl].min()
r.md(f"""For Brazil and its five regions (region of residence of the deceased), the **share of all deaths
caused by cancer** is cancer deaths ÷ deaths of all causes, {rf}–{rl}. It measures how much of the region's
mortality is cancer, so it also moves when other causes rise or fall. The risk in the population (deaths
per 100,000 inhabitants) is shown by region in the section *Age-standardised rates*: crude regional rates
would mix risk with age structure (older populations in the South and Southeast).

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
_asr_br = pd.read_csv(sm.input.asr, sep="\t").query("site == 'All cancers' and area == 'Brazil' and sex == 'all'").set_index("year")["asr"]
r.md(f"""The fall of the share in {dip} does not mean that the risk of dying of cancer fell as much: between {pre}
and {dip} the share fell by {100 * (1 - br[dip] / br[pre]):.0f}%, the age-standardised cancer death rate by
{100 * (1 - _asr_br[dip] / _asr_br[pre]):.0f}% ({_asr_br[pre]:.1f} to {_asr_br[dip]:.1f} per 100,000; section *Age-standardised
rates*). Most of the fall of the share comes from the rise of other deaths.""")
tab = reg[reg["year"].isin([rf, pre, dip, rl])].copy()
tab["year"] = tab["year"].astype(str)
tab = tab.rename(columns={"year": "Year", "area": "Area", "deaths_cancer": "Cancer deaths",
                          "deaths_all": "Deaths, all causes", "pct_of_deaths": "Cancer share (%)"})
r.table(tab, f"Cancer deaths, deaths of all causes and cancer share by area ({rf}, {pre}, {dip} and {rl}); every "
        "year is in `results/cancer_by_region_year.tsv`.", digits=4, collapsed=True)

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

**The maps show the raw rates**, so small municipalities look patchy and those without any cancer death
in the year are grey. As a reference, a smoothed rate was also computed (Marshall's empirical Bayes
method, applied to the age-standardised rate; not mapped). Each municipal rate is pulled towards the rate of its state,
the more so the smaller its population: smoothed = W × own rate + (1 − W) × state rate. The weight W compares
the real variation between the municipalities of the state (estimated from the data) with the chance
variation expected from the municipality's population size and age structure. Large cities keep almost their
own rate; very small municipalities get almost the state rate. Median W in {my1}: {wq(g1, g1['deaths'] >= 100):.2f} for
municipalities with 100 or more deaths and {wq(g1, g1['deaths'] < 5):.2f} for those with fewer than 5. Both rates
are in `results/asr_municipality.tsv` (columns `asr`, `asr_eb`, `eb_weight`). Smoothing narrows the range of
the rates (5th–95th percentile in {my1}: raw {rng(g1, 'asr')[0]:.0f}–{rng(g1, 'asr')[1]:.0f}, smoothed
{rng(g1, 'asr_eb')[0]:.0f}–{rng(g1, 'asr_eb')[1]:.0f}). Smoothing has two side effects: state borders
become visible, because small municipalities take their state's level; and in {my0} the weights are higher (median {wq(g0, g0['deaths'] < 5):.2f}
for municipalities with fewer than 5 deaths): the variation between municipalities within a state was larger
then, probably because death registration was uneven inside the poorer states, and the method keeps more
of a variation it judges to be real.

The broad pattern is clear. In {my0} the North and Northeast are pale, with many municipalities without a
single recorded cancer death ({zero.loc['North', my0]:.0f}% in the North and {zero.loc['Northeast', my0]:.0f}% in the
Northeast, against {zero.loc['South', my0]:.0f}% in the South); median raw municipal rate
{med.loc['North', my0]:.0f} and {med.loc['Northeast', my0]:.0f} against {med.loc['South', my0]:.0f} in the South. In {my1}
the map is much more even (medians {med.loc['North', my1]:.0f}, {med.loc['Northeast', my1]:.0f} and
{med.loc['South', my1]:.0f}; {zero.loc['North', my1]:.0f}% and {zero.loc['Northeast', my1]:.0f}% of municipalities without a cancer death). As discussed above, a large part of this change is better registration of deaths and
their causes in the North and Northeast, not only a change in risk. The South keeps the highest rates in both
years.""")
r.figure(sm.input.plot_asr_map, f"Age-standardised cancer death rate by municipality of residence, {my0} (left) and "
         f"{my1} (right), raw rates (not smoothed); grey = no cancer death in the year; same colour classes in both maps.")

# ---------------------------------------------------------------- income
icfg = cfg["income"]
ipairs = {int(k): int(v) for k, v in icfg["pairs"].items()}
iy0, iy1 = list(ipairs)
ig = pd.read_csv(sm.input.income_groups, sep="\t")
isum = pd.read_csv(sm.input.income_summary, sep="\t").set_index(["year", "area"])
itab = pd.read_csv(sm.input.income_table, sep="\t")
K = int(icfg["groups"])
gb = ig[ig["area"] == "Brazil"].set_index(["year", "group"])
rr = lambda y, a: isum.loc[(y, a)]
rrs = lambda y, a: f"{rr(y, a)['rate_ratio_top_bottom']:.2f} (95% CI {rr(y, a)['rr_lo']:.2f}–{rr(y, a)['rr_hi']:.2f})"
regions_ = [a for a in ig["area"].drop_duplicates() if a != "Brazil"]
reg_rr = lambda y: ", ".join(f"{a} {rr(y, a)['rate_ratio_top_bottom']:.2f}" for a in regions_)
mid = gb.loc[iy1].loc[2:K, "asr"]
no_inc = int(isum.loc[(iy0, "Brazil"), "municipalities_without_income"])
r.h3("By municipality and income")
r.md(f"""Each municipal rate was then crossed with the **mean monthly household income per capita** of the
municipality. The IBGE publishes it for census years only, and the SIDRA has no municipal value for the 2000
census, so two sources are used: for {iy0}, the *Atlas do Desenvolvimento Humano* (PNUD/IPEA/FJP, computed from
the census {ipairs[iy0]} microdata, R$ at 2010 prices; Ipeadata series `ADH_RDPC`); for {ipairs[iy1]}, the **Census
{ipairs[iy1]}** (IBGE SIDRA table 10295, preliminary sample results released in October 2025, nominal R$), the
closest census to the last map year. {no_inc} municipalities created after 2000 have no {ipairs[iy0]} income and are left
out of {iy0} (they had no deaths of their own in that year). The two sources differ in units and details,
so income levels are never compared between years: municipalities are ranked within each year and cut into
**five population-weighted groups** (fifths), each holding about a fifth of the population. The rate of each
fifth is standardised by pooling: deaths and population of all its municipalities are summed by age group
before the direct method, so small municipalities add their few deaths instead of their noisy rates.

**In {iy0} the cancer death rate rose steeply with income**: {gb.loc[(iy0, 1), 'asr']:.1f} per 100,000 in the poorest
fifth of municipalities and {gb.loc[(iy0, K), 'asr']:.1f} in the richest, a rate ratio of {rrs(iy0, 'Brazil')}.
**In {iy1} the gradient had almost gone**: {gb.loc[(iy1, 1), 'asr']:.1f} in the poorest fifth, {mid.min():.0f}–{mid.max():.0f} in the
other four, rate ratio {rrs(iy1, 'Brazil')}. Within each region (fifths computed inside the region), the
ratio in {iy0} was largest where registration was weakest (richest / poorest: {reg_rr(iy0)}); in {iy1}:
{reg_rr(iy1)}. The rank correlation between municipal income and the raw municipal rate fell from
{rr(iy0, 'Brazil')['spearman_asr']:.2f} to {rr(iy1, 'Brazil')['spearman_asr']:.2f} (municipalities with at least 50,000 inhabitants:
{rr(iy0, 'Brazil')['spearman_asr_50k']:.2f} to {rr(iy1, 'Brazil')['spearman_asr_50k']:.2f}). The smoothed rates are not used for the
correlation: they borrow the state rate, and states differ in income, so their correlation is inflated.

**How to read this.** This is an ecological comparison of municipalities, not of people: it says that poorer
places recorded fewer cancer deaths, not that poorer people die less of cancer. The steep gradient of {iy0}
matches the registration pattern seen above: in poor municipalities many deaths were not registered, were
certified without a doctor, or were given an ill-defined cause, so cancer deaths went missing. As
registration improved, mostly in the North and Northeast, the gradient flattened; in the South and Southeast,
where registration was already good, it is now close to 1. The small remaining gradient in the North and
Northeast may still be partly registration and access to diagnosis (a cancer that is never diagnosed is not
written on the certificate), and partly real differences in risk factors such as smoking and urban
lifestyles; these data cannot separate the two. Age is not a factor: the rates are age-standardised.
Income values per municipality are in `data/income_municipality.tsv`; rates by group in
`results/asr_by_income_group.tsv`.""")
r.figure(sm.input.plot_income_map, f"Municipalities by population-weighted fifth of mean household income per capita, "
         f"{ipairs[iy0]} (left, Atlas do Desenvolvimento Humano) and {ipairs[iy1]} (right, Census {ipairs[iy1]}, preliminary).")
r.figure(sm.input.plot_asr_income, f"Left: age-standardised cancer death rate of each income fifth of municipalities, "
         f"Brazil, deaths of {iy0} (income {ipairs[iy0]}) and {iy1} (income {ipairs[iy1]}). Right: rate ratio of the richest to "
         "the poorest fifth, Brazil and within each region (fifths computed inside the region), with 95% CI.")

lec = cfg["life_expectancy"]
les = pd.read_csv(sm.input.life_summary, sep="\t").set_index("year")
ly0, ly1 = [int(y) for y in lec["years"]]
lb = [float(b) for b in lec["breaks"]]


def _below(y, b):
    """Municipalities with life expectancy below break b in year y (from the class counts)."""
    cols = [c for c in les.columns if c.startswith("n_")]
    keep = [c for c in cols if c == f"n_< {lb[0]:g}" or (("–" in c) and float(c[2:].split("–")[1]) <= b)]
    return int(les.loc[y, keep].sum())


r.h3("Life expectancy by municipality")
r.md(f"""For context, the map below shows **life expectancy at birth** per municipality. Municipal values exist only
for census years, estimated by the *Atlas do Desenvolvimento Humano* (PNUD/IPEA/FJP; Ipeadata series
`{lec['series']}`) with indirect demographic methods; the Atlas has not yet published a municipal update from the
Census 2022 (IBGE life tables for 2022 cover Brazil and the states only). The comparison is therefore
**{ly0} vs {ly1}**, the latest municipal values, with the same method and the same fixed classes in both maps.

Brazil went from {les.loc[ly0, 'brazil']:.1f} to {les.loc[ly1, 'brazil']:.1f} years (+{les.loc[ly1, 'brazil'] - les.loc[ly0, 'brazil']:.1f}),
and the municipal median from {les.loc[ly0, 'median']:.1f} to {les.loc[ly1, 'median']:.1f}. The gap closed: the 5th–95th
percentile range of municipalities shrank from {les.loc[ly0, 'p95'] - les.loc[ly0, 'p5']:.1f} to
{les.loc[ly1, 'p95'] - les.loc[ly1, 'p5']:.1f} years, and the municipalities below {lb[2]:g} years fell from
{_below(ly0, lb[2]):,} to {_below(ly1, lb[2]):,} (of {int(les.loc[ly1, 'municipalities']):,}). The lowest values are in the
Northeast and the North, the highest in the South, Southeast and Center-West; states ranged from
{les.loc[ly0, 'states_min']:.1f} to {les.loc[ly0, 'states_max']:.1f} in {ly0} and {les.loc[ly1, 'states_min']:.1f} to
{les.loc[ly1, 'states_max']:.1f} in {ly1}. Longer lives mean more people reach the ages at which cancer is common,
which is part of why cancer deaths rise; the age-standardised rates in this report remove that effect. Like the
income map, this is a description of places, not an explanation of the cancer rates.""")
r.figure(sm.input.plot_life_map, f"Life expectancy at birth by municipality, census {ly0} (left) and {ly1} (right), "
         "Atlas do Desenvolvimento Humano; fixed classes, grey = municipality created after the census. Values in "
         "`data/life_expectancy_municipality.tsv`.")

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
pdy = sbm.loc["deaths_per_day", "seasonal_pct_mean"]
sf, sl = int(stl["year"].min()), int(stl["year"].max())
d = stl[stl["series"] == "deaths_per_day"]
tr = d.set_index(["year", "month"])["trend"]
low = d[d["robust_weight"] < 0.5]
covid = low[(low["year"].between(2020, 2022)) & (low["remainder_pct"] < 0)]
other_low = low.drop(covid.index)
high_p = pdy[pdy > 0].index
alld = sbm.loc["all_deaths_per_day", "seasonal_pct_mean"]
r.h2("Seasonality: STL decomposition")
r.md(f"""**STL** (Seasonal-Trend decomposition using Loess) splits a monthly series into a smooth
**trend**, a **seasonal** pattern that repeats every {sc['period']} months (and may change slowly over the
years), and a **remainder**. It is fitted to the logarithm of the series, so the decomposition is
multiplicative: the seasonal and remainder components are read as percentages of the trend, and the
seasonal swing can grow with the number of deaths. Settings (`config.yaml`): seasonal window
{sc['seasonal_window']} years, trend window {sc['trend_window']} months, robust fitting
{'on' if sc['robust'] else 'off'} (outlying months get a low weight and do not distort trend and season).

The series is **cancer deaths per day**: the monthly count divided by the days in the month. Counts per
month would mix in the **calendar** (February has 28 or 29 days, other months 30 or 31, up to
{100 * (31 / 28 - 1):.0f}% more days), which would look like seasonality.

The trend rises from {tr.iloc[0]:,.0f} deaths per day in {sf} to {tr.iloc[-1]:,.0f} in {sl}, with a flat
stretch in 2020–2021. It dominates the series (strength of trend
{ssum.loc['deaths_per_day', 'strength_trend']:.3f} on a 0–1 scale). The remainder has a standard deviation of
{ssum.loc['deaths_per_day', 'remainder_sd_pct']:.1f}%. The robust fit down-weights {len(low)} of {len(d)} months:
{len(covid)} are pandemic months in 2020–2022 below the expected level (down to
{covid['remainder_pct'].min():.1f}% in {int(covid.loc[covid['remainder_pct'].idxmin(), 'year'])}-{int(covid.loc[covid['remainder_pct'].idxmin(), 'month']):02d}){
f"; the other {len(other_low)} are isolated months scattered over the period, mostly within ±3% of the expected "
f"level (largest {other_low['remainder_pct'].abs().max():.1f}%), with no calendar pattern" if len(other_low) else ""}.""")
r.figure(sm.input.plot_stl, f"STL decomposition of cancer deaths per day, Brazil, {sf}–{sl}: data and trend "
         "(top), seasonal component (middle) and remainder (bottom), as % of the trend; red points = months "
         "down-weighted by the robust fit.")
r.md(f"""The seasonal pattern is small and simple: over all years, the seasonal component spans
{ssum.loc['deaths_per_day', 'seasonal_range_pct']:.1f} percentage points (strength of seasonality
{ssum.loc['deaths_per_day', 'strength_seasonal']:.2f}). Deaths are above the trend from
{MON[high_p.min() - 1]} to {MON[high_p.max() - 1]} (peak {MON[pdy.idxmax() - 1]}, {pdy.max():+.1f}%) and below it
in the rest of the year (lowest {MON[pdy.idxmin() - 1]}, {pdy.min():+.1f}%): a single wave, higher in the
Brazilian autumn and winter. This is a common pattern for deaths of people with chronic disease (respiratory
infections and other cold-season causes precipitate the death of frail patients) and is a hypothesis here,
not something these data test. The wave is small, about {pdy.max() - pdy.min():.0f}% from the mean peak to the mean trough,
and the pattern was stable: the mean effect of each month in the first and last decade of the series
differs by at most {(sbm.loc['deaths_per_day', 'seasonal_pct_first_decade'] - sbm.loc['deaths_per_day', 'seasonal_pct_last_decade']).abs().max():.1f}
points. Brazil spans very different climates, so the national wave may average out stronger regional ones.

As a reference, the same decomposition was fitted to **deaths of all causes per day** (same SIM files,
records without a month left out). Deaths of all causes have a much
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
r.figure(sm.input.plot_stl_month, f"Seasonal effect of each month (STL seasonal component, mean over the years, "
         f"band = range across years) for cancer-related deaths per day (underlying cause cancer, {sf}–{sl}), deaths "
         f"with cancer itself as the immediate cause per day ({cfg['immediate_cause']['first_year']}–{sl}; see *By immediate "
         f"cause of death*) and deaths of all causes per day ({sf}–{sl}).")

lbd = pd.read_csv(sm.input.stl_ljungbox, sep="\t").query("series == 'deaths_per_day'").set_index(["period", "lags"])
per_pre = [p_ for p_ in lbd.index.get_level_values(0).unique() if not p_.endswith(str(sl))][0]
fp = lambda x: "<0.001" if x < 0.001 else f"{x:.2f}"
r.md(f"""Before 2020 the remainder of cancer deaths per day is compatible with white noise (Ljung–Box test of
no autocorrelation, {per_pre.replace('-', '–')}: p = {fp(lbd.loc[(per_pre, 12), 'p_value'])} at 12 lags and
{fp(lbd.loc[(per_pre, 24), 'p_value'])} at 24; `results/stl_ljungbox.tsv`): trend and season capture the structure of
the series, and what is left is month-to-month chance.""")
tt = sbm.reset_index()
tt["series"] = tt["series"].map({"deaths_per_day": "Cancer deaths per day",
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
valid month). Climate comes from the **INMET climatological normals 1991–2020** (mean temperature,
relative humidity, total sunshine hours and accumulated rainfall per station and month; {nst['temperature']}
stations for temperature, {nst['humidity']} for humidity, {nst['sunshine']} for sunshine, {nst['rainfall']} for rainfall).
Sunshine and rainfall are published as monthly totals and are shown **per day** (total ÷ days in the month),
so that month length does not shape them. Stations were averaged per state and states averaged per region **weighted by population**, so
the curve describes the climate where people live rather than the area of the region. States without a
station: {", ".join(nost['temperature']) or "none"} (temperature), {", ".join(nost['humidity']) or "none"} (humidity),
{", ".join(nost['sunshine']) or "none"} (sunshine), {", ".join(nost['rainfall']) or "none"} (rainfall);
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
{max(corr[a_]['temperature'] for a_ in REG):+.2f}; close to zero in the Northeast and Center-West). **Sunshine** adds
no separate signal: deaths are higher in the months with fewer hours of sun in the North, Northeast and
South (r {corr['North']['sunshine']:+.2f}, {corr['Northeast']['sunshine']:+.2f}, {corr['South']['sunshine']:+.2f}), but the reason differs:
cloudy rainy-season months in the North and Northeast, short winter days in the South. In the Southeast and
Center-West, where the sunniest months are the dry winter, the correlation is weak and positive
({corr['Southeast']['sunshine']:+.2f}, {corr['Center-West']['sunshine']:+.2f}). Sunshine therefore mirrors humidity or season and
cannot be told apart from them. **Rainfall** supports the rainy-season reading where it applies: the death
wave follows the rain closely in the North and Northeast (r {corr['North']['rainfall']:+.2f} and
{corr['Northeast']['rainfall']:+.2f}), while in the South, where rain is spread over the year and the peak is in winter,
the correlation is negative ({corr['South']['rainfall']:+.2f}); in the Southeast and Center-West, whose rains fall in the
summer, it is close to zero or negative ({corr['Southeast']['rainfall']:+.2f}, {corr['Center-West']['rainfall']:+.2f}). None of this
means that humidity, sunshine or rain itself matters: in each region
these months are also the months of a given season, and anything else seasonal (infections, holidays,
health-service activity) moves with them.

So the national peak in {MON[int(srs.loc['Brazil', 'peak_month']) - 1]} averages two different patterns: a cold-season
peak in the South and Southeast and an earlier, rainy-season peak in the North, Northeast and Center-West.
The same split is known for respiratory infections in Brazil (influenza and RSV peak in the
rainy season in the North and Northeast and in winter in the South), a plausible link because
infections often precipitate the death of frail cancer patients; these data do not test it. Correlations
over 12 monthly means are descriptive only (strongly autocorrelated curves, no inference).""")
r.figure(sm.input.plot_season_climate, f"STL seasonal effect of cancer deaths per day (mean over "
         f"{int(srs['first_year'].min())}–{int(srs['last_year'].max())}), Brazil and regions (left). Right: mean "
         "temperature, relative humidity, sunshine hours per day and rainfall per day for each month (INMET normals 1991–2020; station means per state, states "
         "weighted by population). Values in `results/stl_seasonal_by_region.tsv` and "
         "`results/climate_normals_region_month.tsv`.")
ct = pd.DataFrame({a_: {"Peak": MON[int(srs.loc[a_, 'peak_month']) - 1], "Trough": MON[int(srs.loc[a_, 'trough_month']) - 1],
                        "Range (points)": round(srs.loc[a_, 'mean_range_pct'], 1),
                        "Strength of seasonality": round(srs.loc[a_, 'strength_seasonal'], 2),
                        "r with temperature": round(corr[a_]['temperature'], 2),
                        "r with humidity": round(corr[a_]['humidity'], 2),
                        "r with sunshine": round(corr[a_]['sunshine'], 2),
                        "r with rainfall": round(corr[a_]['rainfall'], 2)} for a_ in ["Brazil"] + REG}).T
r.table(ct.reset_index().rename(columns={"index": "Area"}),
        "Seasonal wave of cancer deaths per day by area, and its correlation (Pearson, 12 monthly means) with "
        "the climate normals (`results/stl_region_summary.tsv`).", digits=2)

cms = pd.read_csv(sm.input.climate_mun_summary, sep="\t").set_index("variable")
cqc = pd.read_csv(sm.input.climate_qc, sep="\t", dtype={"station": str})
cst = pd.read_csv(sm.input.climate_stations_recent, sep="\t", dtype={"station": str})
scfg = cfg["climate"]["stations"]
cyr = f"{min(scfg['years'])}–{max(scfg['years'])}"
cx = cqc[cqc["excluded"]]


def _rng(var, unit=""):
    x = cms.loc[var]
    return f"{x['municipal_min']:.1f} to {x['municipal_max']:.1f}{unit} (Brazil {x['brazil']:.1f}{unit})"


r.md(f"""The normals above are per weather station and come without station coordinates, so they cannot be mapped
by municipality. For a **municipal map** the recent records of INMET's **automatic stations** were used instead
(hourly data, {cst['station'].nunique()} stations with a valid value for at least one variable; mean of
{cyr}, the last complete years). Automatic stations do not record sunshine hours, so the third variable is
**global solar radiation** (energy reaching the ground, MJ/m² per day), a direct measure of how much sun a
place gets. Quality rules: a day needs most of its hourly records (all 24 for rainfall), a month at least
{scfg['quality']['min_days_month']} valid days, a year all 12 months, and a station at least
{scfg['quality']['min_years']} valid years; {", ".join(f"{int(cms.loc[v, 'stations'])} stations for {scfg['variables'][v]['label'].lower()}" for v in cms.index)}
remain. Radiation varies smoothly in space, so a station far from the value of its neighbours points to a faulty
sensor: {len(cx)} radiation stations more than {scfg['qc']['max_z']} robust standard deviations away were excluded
(`results/climate_stations_qc.tsv`). The station values were then interpolated to each municipality's centroid
(inverse-distance weighting of the {scfg['idw']['neighbours']} nearest stations). Half of the municipalities have
a station within {cms['nearest_station_km_median'].min():.0f}–{cms['nearest_station_km_median'].max():.0f} km, but in the
Amazon the nearest one can be up to {cms['nearest_station_km_max'].max():.0f} km away, so the map is smooth there by
construction. Mountain stations are not corrected for altitude and leave local spots.

Municipal values: mean temperature {_rng('temperature', ' °C')}, relative humidity {_rng('humidity', '%')}, solar
radiation {_rng('radiation')} MJ/m² per day and rainfall {_rng('rainfall')} mm per day (Brazil = mean of municipalities
weighted by population). The colour scale is centred on Brazil: white = Brazil, blue = below, red = above, each
side scaled to its most extreme municipality. The maps show the contrasts behind the regional curves: a hot,
humid and rainy but cloudy North; a dry, sunny semi-arid interior of the Northeast; a cool, cloudy South. Three
years are a short period (2023–2024 included a strong El Niño and an Amazon drought), so the values describe
recent conditions, not long-term normals.""")
r.figure(sm.input.plot_climate_map, f"Climate by municipality, mean of {cyr}: mean temperature, relative humidity, "
         "global solar radiation and rainfall per day (INMET automatic stations interpolated to the municipality "
         "centroids; dots = stations). Diverging scale centred on Brazil's population-weighted mean. Values in "
         "`results/climate_municipality.tsv`.")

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

sk = pd.read_csv(sm.input.sankey_table, sep="\t")
skx = pd.read_csv(sm.input.sankey_excluded, sep="\t").set_index("reason")["deaths"]
sk_tot = sk["deaths"].sum()
by_site = sk.pivot_table(index="site", columns="immediate_cause", values="deaths", aggfunc="sum", fill_value=0)
by_site = 100 * by_site.div(by_site.sum(axis=1), axis=0)
by_sex = sk.pivot_table(index="sex", columns="immediate_cause", values="deaths", aggfunc="sum", fill_value=0)
by_sex = 100 * by_sex.div(by_sex.sum(axis=1), axis=0)
sex_gap = (by_sex.loc["male"] - by_sex.loc["female"]).abs().max()
_g = lambda prefix: [c for c in by_site.columns if c.startswith(prefix)][0]
c_self, c_resp, c_seps, c_oth = _g("Cancer itself"), _g("Respiratory failure"), _g("Sepsis"), _g("Other causes")
named = by_site.drop("Other sites")
top_resp, top_seps, top_oth = named[c_resp].idxmax(), named[c_seps].idxmax(), named[c_oth].idxmax()
low_self, high_self = named[c_self].idxmin(), named[c_self].idxmax()
r.md(f"""The Sankey diagram below follows the {sk_tot:,} deaths of {icf}–{icl} with known sex and a filled line A
({int(skx.sum()):,} left out) from **sex** to the **cancer site** (underlying cause; the
{int(cfg['plots']['top_sites'])} sites with most deaths, coloured as in the site figure) and to the **immediate cause**. The
mix of immediate causes is almost the same for men and women (no group differs by more than {sex_gap:.1f} points),
so the differences come from the site:

- **{top_resp}**: respiratory failure is the immediate cause of {named.loc[top_resp, c_resp]:.0f}% of the deaths (all
  cancers: {100 * sk.loc[sk['immediate_cause'] == c_resp, 'deaths'].sum() / sk_tot:.0f}%), as expected for a tumour of the lung
  itself.
- **{top_seps}**: sepsis in {named.loc[top_seps, c_seps]:.0f}% (all cancers:
  {100 * sk.loc[sk['immediate_cause'] == c_seps, 'deaths'].sum() / sk_tot:.0f}%), consistent with bowel perforation, peritonitis
  and infections after surgery.
- **{top_oth}**: the largest share of "other causes" ({named.loc[top_oth, c_oth]:.0f}%), mainly liver failure (K72)
  and gastrointestinal bleeding (K92), which fall outside the groups.
- Cancer itself is written on line A for {named[c_self].min():.0f}% ({low_self}) to {named[c_self].max():.0f}% ({high_self})
  of the deaths of each site.

The immediate cause is how the death certificate was filled, not a clinical record: the same terminal event can
be written as respiratory failure, shock or an ill-defined cause depending on the certifier.""")
r.figure(sm.input.plot_sankey, f"Cancer deaths by sex, cancer site (underlying cause) and immediate cause of death "
         f"(first code of line A), Brazil, {icf}–{icl}. Ribbon width = deaths; colour = cancer site. Counts in "
         "`results/sex_site_immediate_cause.tsv`.")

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
sig = sig[sig["sex"] != "all"]  # men and women only, so that no death is counted twice
young = sig[(sig["age_group"] == "20–39") & (sig["apc_lo"] > 0)]
young_names = young["site"].str.replace(r" \(C\d\d\)$", "", regex=True) + " (" + young["sex"].map(SEXW) + ")"
r.md(f"""Age-specific rates (deaths per 100,000 people of that age, {rf_}–{rl_}, groups set in `config.yaml`)
remove both population growth and ageing. For all cancers they changed little: the
annual percent change (APC, quasi-Poisson regression of yearly deaths on calendar year with the log
population as offset) is between {ta['apc'].min():+.1f}% and {ta['apc'].max():+.1f}% per year in every
age group. The 80+ rate rose most ({rr_.loc['80+', rf_]:.0f} → {rr_.loc['80+', rl_]:.0f} per 100,000), but
part of that is the open age group itself getting older (more people over 90 inside "80+").

The heatmaps (one for both sexes, one for men, one for women, with the same colour scale) show where the
risk changes, by site and age:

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

In total, {len(young)} of the {int((sig['age_group'] == '20–39').sum())} series of men and women have a significant rise at 20–39 years
({', '.join(young_names)}).
Rates at young ages rest on few deaths per year, and part of a rise can be better diagnosis and
certification; they are a signal to follow, not a measure of incidence.""")
r.figure(sm.input.plot_age_rates, f"Age-specific cancer death rates, all cancers, both sexes, {rf_}–{rl_} "
         "(log scale). All series in `results/age_specific_rates.tsv`.")
_cap = (f"(quasi-Poisson regression on year), {rf_}–{rl_}. Colour: white = 0, blue down to the largest fall, red up to "
        f"the largest rise, the same scale in the three heatmaps; grey: fewer than {cfg['age']['min_deaths']} deaths, no "
        "estimate. Bold: 95% CI excludes 0. Estimates and CIs in `results/age_specific_trends.tsv`.")
r.figure(sm.input.plot_age_trends_all, "Annual percent change of the age-specific death rate, both sexes, per site and "
         "age group (sites of both sexes) " + _cap)
r.figure(sm.input.plot_age_trends_male, "Annual percent change of the age-specific death rate, men, per site and age "
         "group " + _cap)
r.figure(sm.input.plot_age_trends_female, "Annual percent change of the age-specific death rate, women, per site and "
         "age group " + _cap)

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
- **Colon** (net drift {apc_s.loc['Colon (C18), men', 'net_drift']:+.2f}%/yr in men,
  {apc_s.loc['Colon (C18), women', 'net_drift']:+.2f}%/yr in women): the risk rises almost linearly across all
  cohorts, from {coh('Colon (C18), men', cmin)} for {cmin} to {coh('Colon (C18), men', cmax)} for {cmax} in men
  and from {coh('Colon (C18), women', cmin)} to {coh('Colon (C18), women', cmax)} in women: each generation
  carries more risk (diet, obesity, inactivity), with no sign of levelling off.
- **Cervix uteri** (net drift {apc_s.loc['Cervix uteri (C53), women', 'net_drift']:+.2f}%/yr): the risk fell
  from the cohorts born in the 1930s to those born in the 1960s–70s (consistent with Pap smear screening), but **rises
  again** in women born from 1975 (RR {coh('Cervix uteri (C53), women', cmax)} for {cmax}). The most recent
  cohorts are seen only in the youngest age groups (the 1990 cohort only at 30–34 years), so this is a signal
  worth following, consistent with the rise of the 20–39 rate above (HPV vaccination started in 2014 and
  does not reach these cohorts yet).
- **Other sites**: **breast** and **pancreas** rise across cohorts like colon (breast {coh('Breast (C50), women', cmin)} for
  {cmin} to {coh('Breast (C50), women', cmax)} for {cmax}; pancreas in women {coh('Pancreas (C25), women', cmin)} to
  {coh('Pancreas (C25), women', cmax)}), while **stomach** and **oesophagus** fall (stomach in men
  {coh('Stomach (C16), men', cmin)} for {cmin}; oesophagus in women {coh('Oesophagus (C15), women', cmin)}), the
  long decline of these cancers with better food preservation, less salt and less smoking and alcohol.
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
r.figure(sm.input.plot_painel_month_malignant, f"SUS malignant cancer cases per day by month of "
         f"diagnosis (monthly cases ÷ days in the month), Brazil (Painel-Oncologia, {yr_files[0]}–{yr_files[1] - 1}; the last "
         "file year is partial and not shown). Shaded: the analysis period. The fall after 2023 is the reporting lag, "
         "not fewer cancers.")

pst_all = pd.read_csv(sm.input.painel_stl_summary, sep="\t").set_index("period")
pstm_all = pd.read_csv(sm.input.painel_stl, sep="\t")
stl_periods = [f"{a}-{b}" for a, b in cfg["painel"]["stl"]["periods"]]
pkey, prev = f"{pf}-{pl}", [k for k in stl_periods if k != f"{pf}-{pl}"][0]
pst, pstm = pst_all.loc[pkey], pstm_all[pstm_all["period"] == pkey].reset_index(drop=True)
stl_png = dict(zip(stl_periods, sm.input.plot_painel_stl))
pseas = pstm.groupby("month")["seasonal_pct"].mean()
plow = pstm[pstm["robust_weight"] < 0.5]
pcov = plow[plow["year"].between(2020, 2021) & (plow["remainder_pct"] < 0)]
p19 = plow[(plow["year"] == pf) & (plow["month"] <= 3)]
pc = cfg["painel"]["stl"]
_mm = lambda k: MON[int(k) - 1]
wshare_m = (pstm["working_days"] / pstm["days"]).groupby(pstm["month"]).mean() * 100
_and = lambda xs: ", ".join(xs[:-1]) + " and " + xs[-1] if len(xs) > 1 else "".join(xs)
r.md(f"""**Seasonality of diagnoses.** The malignant series over {pper} was decomposed with STL like the death
series (log of cases per day, robust fit, same trend window). Five years cannot show a seasonal pattern that
changes, so the seasonal component is held constant across years (a robust mean of each calendar month;
`painel.stl` in `config.yaml`). The trend stays between {pstm['trend'].min():,.0f} and {pstm.loc[:pstm['trend'].idxmin(), 'trend'].max():,.0f} cases per day until
{int(pstm.loc[pstm['trend'].idxmin(), 'year'])}-{int(pstm.loc[pstm['trend'].idxmin(), 'month']):02d} (its lowest point, after the COVID-19
fall) and then rises to {pst['trend_last']:,.0f} at the end of {pl} ({100 * (pst['trend_last'] / pstm['trend'].min() - 1):+.0f}% from
the low). The robust fit down-weights
{int(pst['n_downweighted'])} of {int(pst['n_months'])} months: {len(pcov)} COVID-19 months of 2020–2021 below the trend (lowest
{pst['largest_remainder_pct']:.0f}% in {pst['largest_remainder_month']}), {len(p19)} months of early {pf} still at the level before
the recording change of May 2018, and a few isolated months.

The monthly pattern is **large for a count of diagnoses** ({pst['seasonal_range_pct']:.0f} points between the highest
and lowest month): above the trend in {_and([_mm(k) for k in pseas[pseas > 5].index])}, below in
{_and([_mm(k) for k in pseas[pseas < -5].index])} (lowest {_mm(pst['trough_month'])}, {pst['trough_pct']:+.1f}%; highest
{_mm(pst['peak_month'])}, {pst['peak_pct']:+.1f}%). Part of it is the **working calendar**, not disease: diagnoses are made by
pathology services on working days; April (Easter, Tiradentes) has the lowest share of working days
({wshare_m[4]:.1f}% of its days on average) and August, with no holiday, the highest ({wshare_m[8]:.1f}%); December
loses less on paper ({wshare_m[12]:.1f}%) but services slow down over Christmas and New Year. Across the
{int(pst['working_day_months'])} months kept by the robust fit, the detrended series goes with the share of working days
(correlation {pst['working_day_corr']:.2f}; about {pst['working_day_elasticity']:.1f}% more cases per 1% more working days, i.e. less
than proportional). Dividing by working days instead of calendar days was tried and over-corrects: the months
with the most holidays then lie above the trend. The calendar does not explain everything either: February,
whose share of working days ({wshare_m[2]:.1f}%, Carnival) is almost as low as April's, sits at the trend
({pseas[2]:+.1f}%), and March and May look like a catch-up after the Carnival and Easter months (exams postponed
rather than lost). Deaths, in contrast, do not depend on office hours, which is why the death series needed
only the correction for days in the month. The strength of seasonality is low ({pst['strength_seasonal']:.2f}) because the
remainder is dominated by the COVID-19 months.""")
r.figure(stl_png[pkey], code=["painel_stl_decomposition"], caption=f"STL decomposition of SUS malignant cancer cases per day, Brazil, {pper}: data and "
         "trend (top), seasonal component held constant across years (middle) and remainder (bottom), as % of the "
         "trend; red points = months down-weighted by the robust fit. Values in `results/painel_stl_monthly.tsv`.")

qa = pst_all.loc[prev]
qm = pstm_all[pstm_all["period"] == prev]
qseas = qm.groupby("month")["seasonal_pct"].mean()
qlow = qm[qm["robust_weight"] < 0.5]
q0, q1 = prev.split("-")
r.md(f"""**The period before the recording change ({q0}–{q1}).** The same decomposition was fitted to the five complete
years before May 2018. The series is different: pathology was recorded only for breast and cervix, and other
cancers entered only when a treatment record carried the diagnosis, so it is mostly **cases reaching treatment**
in the SUS ({qa['trend_first']:,.0f} to {qa['trend_last']:,.0f} cases per day along the trend, about half of the later level).
The trend is flat until 2016 and then rises. The robust fit down-weights {int(qa['n_downweighted'])} months, all isolated
(largest {qa['largest_remainder_pct']:+.0f}% in {qa['largest_remainder_month']}, a Carnival month; January {q0}, the first month of the
files, is {qm.loc[(qm['year'] == int(q0)) & (qm['month'] == 1), 'remainder_pct'].iloc[0]:+.0f}%). The seasonal pattern spans
{qa['seasonal_range_pct']:.0f} points (against {pst['seasonal_range_pct']:.0f} in {pper}) and has the same skeleton: the lowest month is
{_mm(qa['trough_month'])} ({qa['trough_pct']:+.1f}%), March ({qseas[3]:+.1f}%) and August ({qseas[8]:+.1f}%) are high, and the detrended
series again goes with the share of working days (correlation {qa['working_day_corr']:.2f}, elasticity {qa['working_day_elasticity']:.1f}).
The main difference is April and May: {qseas[4]:+.1f}% and {qseas[5]:+.1f}% before 2018, against {pseas[4]:+.1f}% and
{pseas[5]:+.1f}% after. That the shape survives a change of recording, of the cancers covered and of the source of the
date (treatment rather than pathology) supports reading it as the calendar of the services (end-of-year slowdown,
Carnival and catch-up in March, a full August), not as a seasonality of cancer.""")
r.figure(stl_png[prev], code=["painel_stl_decomposition"], caption=f"STL decomposition of SUS malignant cancer cases per "
         f"day, Brazil, {q0}–{q1}, before the May 2018 recording change (same settings as the previous figure).")
cmp_ = pd.DataFrame({"Month": MON, f"{q0}–{q1} (%)": [f"{v:+.1f}" for v in qseas.values],
                     f"{pf}–{pl} (%)": [f"{v:+.1f}" for v in pseas.values]})
r.table(cmp_, f"Seasonal effect of SUS malignant cases per day by calendar month (% of the trend), before and after "
        "the recording change (`results/painel_stl_monthly.tsv`).", digits=1)
r.figure(sm.input.plot_painel_month_other, "SUS cases per month by date of diagnosis for the categories outside "
         "the malignant definition: non-melanoma skin and thyroid, uncertain behaviour and in situ (per month; same "
         "shading as the malignant-cases figure; own y scale).")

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

# ---------------------------------------------------------------------------------------------------------
r.h2("Municipal exposome")
exv = pd.read_csv(sm.input.exposome_variables, sep="\t")
exc = pd.read_csv(sm.input.exposome_correlation, sep="\t").set_index("variable")
exm = pd.read_csv(sm.input.exposome_matrix, sep="\t", dtype={"mun": str})
exc_cfg = cfg["exposome"]
lab = dict(zip(exv["variable"], exv["label"]))
n_var, n_dom = len(exv), exv["domain"].nunique()
n_mun = len(exm)
complete = int(exm[exv["variable"]].notna().all(axis=1).sum())
_up = np.triu(np.ones(exc.shape, bool), 1)
pairs = exc.where(_up).stack()
strong = pairs[pairs.abs() >= 0.7]
same_dom = sum(exv.set_index("variable").loc[a_, "domain"] == exv.set_index("variable").loc[b_, "domain"]
               for a_, b_ in strong.index)
inc = exc["income_per_capita"].drop("income_per_capita")
hosp = exc["hospital_deaths"].drop("hospital_deaths")
unsp = exc["unspecified_site"].drop("unspecified_site")
skewed = exv.loc[exv["skewness"].abs() > 2, "label"].tolist()
cy0, cy1 = exc_cfg["certificate_years"]
r.md(f"""The analyses above follow one exposure at a time. The **exposome** view asks which *combination* of
exposures goes with cancer mortality. As a first step, a **municipal exposome matrix** gathers {n_var} variables in
{n_dom} domains for the {n_mun:,} municipalities (`results/exposome_matrix.tsv`; both census years in
`data/exposome_long.tsv`):

- **Socioeconomic, urbanisation, housing and occupation**: Atlas do Desenvolvimento Humano (census
  {exc_cfg['matrix_year']}; also {', '.join(str(y) for y in exc_cfg['years'] if y != exc_cfg['matrix_year'])} in the long table).
  The matrix uses {exc_cfg['matrix_year']}, about two decades before the recent deaths, because cancer reflects
  exposures of years to decades earlier. Population density = POPSVS population / area of the IBGE mesh.
- **Climate**: the recent INMET station means interpolated to each municipality (section on climate above).
- **Care and registration**: from the cancer death certificates of {cy0}–{cy1}, the share of deaths in hospital
  (access to care) and the share with an unspecified site, C76–C80 (diagnostic quality). They are not exposures
  but must enter any model as adjustment: the income gradient of 2000 was mostly registration.

{complete:,} municipalities have every variable ({n_mun - complete} created after the census have no Atlas
values). Strongly skewed variables (|skewness| > 2: {', '.join(skewed)}) will need a log or rank
transformation in models.""")
ext = pd.read_csv(sm.input.exposome_tests, sep="\t")
exw = pd.read_csv(sm.input.exposome_correlation_within, sep="\t").set_index("variable")
ex_alpha = exc_cfg["alpha"]
ex_min_r = exc_cfg["mark_min_abs_r"]
tn, tw = ext[ext["scope"] == "national"], ext[ext["scope"] == "within_state"]
pair_r = lambda t_, a_, b_: t_[((t_["var1"] == a_) & (t_["var2"] == b_)) | ((t_["var1"] == b_) & (t_["var2"] == a_))].iloc[0]
ip = pair_r(tn, "income_per_capita", "poverty")
star_note = (f"* |r| > {ex_min_r} and Benjamini–Hochberg q < {ex_alpha} with Dutilleul's test (effective sample size "
             "for spatial autocorrelation)")
r.figure(sm.input.plot_exposome, f"Spearman correlation between the {n_var} exposome variables across municipalities, "
         f"grouped by domain; {star_note}. Tables in `results/exposome_correlation.tsv` and "
         "`results/exposome_correlation_tests.tsv`.")
r.md(f"""The exposures are strongly intertwined. {len(strong)} of {len(pairs)} pairs have |r| ≥ 0.7, {same_dom} of
them inside one domain; the strongest is {lab[strong.abs().idxmax()[0]].split(' (')[0].lower()} with
{lab[strong.abs().idxmax()[1]].split(' (')[0].lower()} (r = {strong[strong.abs().idxmax()]:.2f}). Income per capita
is correlated with most variables (|r| ≥ 0.5 with {int((inc.abs() >= 0.5).sum())} of {len(inc)}), including the
climate: temperature r = {inc['temperature']:.2f}, because the poorer North and Northeast are also the warmer
regions. The share of cancer deaths in hospital follows income (r = {hosp['income_per_capita']:.2f}), so access to
care is confounded with socioeconomic level, while the unspecified-site share is almost unrelated to everything
(max |r| = {unsp.abs().max():.2f}). This collinearity is the reason the exposome literature uses mixture models
(penalised regression, weighted quantile sums, BKMR) or dimension reduction rather than one regression per
exposure: a single exposure tested alone mostly picks up the socioeconomic gradient.

**Significance and spatial autocorrelation.** An ordinary test treats the {int(tn['n'].iloc[0]):,} municipalities as
independent, but neighbouring municipalities are alike, so its P values are far too small. **Dutilleul's modified
t test** replaces n by an *effective sample size* computed from the spatial autocorrelation of both variables
(Moran's I in {exc_cfg['correlation']['distance_classes']} distance classes). Nationally the variables follow
large regional gradients, and the effective size is tiny: median {tn['n_eff'].median():.0f} (range
{tn['n_eff'].min():.0f}–{tn['n_eff'].max():.0f}) instead of {int(tn['n'].iloc[0]):,}. Only {int(tn['significant'].sum())}
of {len(tn)} pairs have q < {ex_alpha}, and the figure marks {int(tn['marked'].sum())} (|r| > {ex_min_r} as well). Even
income with poverty (r = {ip['rho']:.2f}) is not marked: with an effective size of {ip['n_eff']:.0f}, a shared
north–south gradient could produce it alone. The national correlations describe how the exposures are arranged on
the map, and most of that arrangement is the contrast between regions.""")
r.figure(sm.input.plot_exposome_within, f"Correlation between the {n_var} exposome variables within states (ranks minus "
         f"the state's mean rank), grouped by domain; same colour scale as the previous figure; {star_note}. Table "
         "in `results/exposome_correlation_within_state.tsv`.")
_iu = np.triu(np.ones(exw.shape, bool), 1)
wpairs = exw.where(_iu).stack()
it_n, it_w = exc.loc["income_per_capita", "temperature"], exw.loc["income_per_capita", "temperature"]
hi_n, hi_w = exc.loc["hospital_deaths", "income_per_capita"], exw.loc["hospital_deaths", "income_per_capita"]
ua_n, ua_w = exc.loc["urban_population", "agriculture_work"], exw.loc["urban_population", "agriculture_work"]
r.md(f"""**Within states.** Removing each state's mean rank keeps only the differences between municipalities of the
same state, as in the state fixed effects of the association study below. The correlations shrink: pairs with
|r| > {ex_min_r} fall from {int((pairs.abs() > ex_min_r).sum())} to {int((wpairs.abs() > ex_min_r).sum())}, and the median |r|
from {pairs.abs().median():.2f} to {wpairs.abs().median():.2f}. What disappears is the regional contrast: income with
temperature goes from {it_n:.2f} to {it_w:.2f}, and the share of deaths in hospital with income from {hi_n:.2f} to
{hi_w:.2f}. What stays are relations that hold inside any state, such as urban population with agricultural work
({ua_n:.2f} → {ua_w:.2f}). The remaining spatial autocorrelation is much weaker (median effective size
{tw['n_eff'].median():.0f}), so {int(tw['significant'].sum())} of {len(tw)} pairs have q < {ex_alpha} and every pair with
|r| > {ex_min_r} is marked ({int(tw['marked'].sum())}).""")
desc = exv[["domain", "label", "source", "municipalities", "median", "p5", "p95", "skewness"]].rename(columns={
    "domain": "Domain", "label": "Variable", "source": "Source", "municipalities": "Municipalities",
    "median": "Median", "p5": "P5", "p95": "P95", "skewness": "Skewness"})
r.table(desc, "Municipal exposome variables: source, coverage and distribution across municipalities "
        "(`results/exposome_variables.tsv`).", digits=3)

r.h3("Exposome-wide association study by cancer site")
ew = pd.read_csv(sm.input.exwas, sep="\t")
ewm = pd.read_csv(sm.input.exwas_moran, sep="\t")
ewo = pd.read_csv(sm.input.exwas_observed, sep="\t")
ecfg = cfg["exwas"]
ey0, ey1 = ecfg["years"]
ex_alpha = exc_cfg["alpha"]
ew_n = int(ew["n"].iloc[0])
ew_sites = list(cfg["asr"]["sites"])
ew_tot = int(ewo.loc[ewo["site"] == ew_sites[0], "observed"].sum())
n_tests = len(ew)
n_sig = int((ew["q_bh"] < ex_alpha).sum())
ew_min = float(ecfg["mark_min_rr"])
ew["marked"] = (ew["q_bh"] < ex_alpha) & (np.log(ew["rr"]).abs() >= np.log(ew_min) - 1e-12)
ew_med = float(np.exp(np.log(ew["rr"]).abs().median()))
mk = ew[ew["marked"]]
g = lambda site, e: ew[(ew["site"] == site) & (ew["exposure"] == e)].iloc[0]
site_of = lambda code: [k for k in ew_sites if code in k][0]
colon, oes, cerv, stom = site_of("C18"), site_of("C15"), site_of("C53"), site_of("C16")
fmt_rr = lambda row: f"{row['rr']:.2f} (95% CI {row['rr_lo']:.2f}–{row['rr_hi']:.2f})"
short = lambda e_: lab[e_].split(" (")[0].lower()
inc_max = ew[ew["exposure"] == "income_per_capita"].sort_values("rr").iloc[-1]
ses_mk = mk[mk["exposure"].isin(["poverty", "illiteracy"])]
ses_sites = list(dict.fromkeys(ses_mk["site"]))
other_mk = mk[~mk["exposure"].isin(["poverty", "illiteracy"])]
clim_vars = exv.loc[exv["domain"] == "Climate", "variable"].tolist()
none_sites = [s_ for s_ in ew_sites if not (mk["site"] == s_).any()]
if mk["exposure"].isin(clim_vars).any() or (mk["site"].isin([oes, stom])).any():
    raise ValueError("report text assumes no climate, oesophagus or stomach association of weak size")
lexp = ", ".join(ecfg["log_variables"]).replace("_", " ")
r.md(f"""The exposome matrix is next related to cancer mortality, **one exposure at a time for each cancer site**
(an exposome-wide association study, ExWAS). For each of the {len(ew_sites)} sites and {ew_n:,} municipalities with
every variable, the observed deaths of {ey0}–{ey1} ({ew_tot:,} cancer deaths in all) are modelled with a **negative
binomial regression** whose offset is the number of deaths **expected** from the national age- and sex-specific rates
(indirect standardisation), so the exponentiated coefficient is a ratio of standardised mortality ratios. Each
exposure is standardised (z-score, after log(1 + x) for the skewed {lexp}), so the **rate ratio (RR) is per 1 SD**.
Every model is **adjusted** for the two death-certificate indicators (share of deaths in hospital, share with
unspecified site) and for **state fixed effects**, so each exposure is compared between municipalities of the same
state; this removes most differences of registration, region and climate zone between states.

Standard errors are cluster-robust by state and P values are corrected with Benjamini–Hochberg over the
{n_tests} tests. The usual tool for spatial data (a Poisson model with BYM2 spatial random effects in R-INLA) is not
available from conda; state fixed effects with clustered errors are the substitute. They do not remove all spatial
structure: Moran's I of the residuals of the model without exposure (k = {ecfg['moran_k']} nearest neighbours) is
{ewm['moran_i'].min():.2f}–{ewm['moran_i'].max():.2f}, above zero, so neighbouring municipalities remain alike and the
confidence intervals are probably too narrow.

{n_sig} of {n_tests} associations have q < {ex_alpha}, but with about {ew_n:,} municipalities small effects pass the
test, and most effects are small (median {ew_med:.2f}, in either direction). The figure therefore marks only
associations of at least a weak size on the usual epidemiological scale (Monson: RR 1.0–1.2 none, 1.2–1.5 weak,
1.5–3.0 moderate, > 3 strong; inverse for RR < 1), **RR ≥ {ew_min:g} or ≤ {1 / ew_min:.2f}**, with q < {ex_alpha}:
{len(mk)} of {n_tests}, none moderate.""")
r.figure(sm.input.plot_exwas, f"Rate ratio of cancer mortality per 1 SD of each exposure, by cancer site, municipalities "
         f"{ey0}–{ey1}, adjusted for state and death-certificate indicators; * RR ≥ {ew_min:g} or ≤ {1 / ew_min:.2f} and "
         f"Benjamini–Hochberg q < {ex_alpha}. Table in `results/exwas.tsv`.")
r.md(f"""Read by effect size:

- **Income itself has no effect of weak size** within states: no site has an income RR ≥ {ew_min:g} (largest:
  {inc_max['site']}, {fmt_rr(inc_max)}).
- **Lower mortality in poorer and less literate municipalities** for {', '.join(ses_sites)}
  (RR {ses_mk['rr'].min():.2f}–{ses_mk['rr'].max():.2f}): these cancers are more frequent with urban diets, obesity,
  smoking history and fewer children, and, where there are fewer doctors, a cancer death is more often recorded as
  an ill-defined cause. The two explanations cannot be separated here.
- **Other effects of weak size**: {'; '.join(f"{s_} × {short(e_)} {rr_:.2f}" for s_, e_, rr_ in other_mk[['site', 'exposure', 'rr']].itertuples(index=False))}.
  Cervix uteri is the only site where a deprivation measure raises mortality (crowded homes: HPV, lack of
  screening).
- **No effect of weak size** for {', '.join(none_sites)}. Oesophagus has the most inverse income association
  ({fmt_rr(g(oes, 'income_per_capita'))}), stomach its largest with temperature
  ({fmt_rr(g(stom, 'temperature'))}), both below the threshold; their known regional contrasts (oesophagus high in
  the South, hot mate drinking) lie between states and are absorbed by the state effects.
- **Climate**: no effect of weak size within states.

These are ecological associations between municipalities, with exposures measured in {exc_cfg['matrix_year']}
(climate and certificates recent): they describe where deaths are higher, not why for an individual. The next step
is to fit the exposures jointly (mixture models), since one exposure alone mostly stands for the whole
socioeconomic profile.""")
ewt = (ew.assign(RR=lambda x: x.apply(lambda r_: f"{r_['rr']:.2f} ({r_['rr_lo']:.2f}–{r_['rr_hi']:.2f})" +
                                      ("*" if r_["marked"] else ""), axis=1))
       .pivot(index="label", columns="site", values="RR"))
ewt = ewt.reindex(index=[l_ for l_ in exv["label"] if l_ in ewt.index], columns=ew_sites).reset_index()
r.table(ewt.rename(columns={"label": "Exposure"}),
        f"Adjusted rate ratio per 1 SD (95% CI), by exposure and site, {ey0}–{ey1}; * RR ≥ {ew_min:g} or ≤ "
        f"{1 / ew_min:.2f} and q < {ex_alpha} (`results/exwas.tsv`).", collapsed=True)

r.h3("Mixture model: quantile g-computation")
mq = pd.read_csv(sm.input.mixture, sep="\t").set_index("site").loc[ew_sites]
mw = pd.read_csv(sm.input.mixture_weights, sep="\t")
mcfg = cfg["mixture"]
mq_q = int(mq["quantiles"].iloc[0])
mix_vars = mw["exposure"].unique().tolist()
weak = lambda rr_: abs(np.log(rr_)) >= np.log(ew_min) - 1e-12
excl1 = (mq["rr_quantile_lo"] > 1) | (mq["rr_quantile_hi"] < 1)
down = mq[excl1 & (mq["rr_quantile"] < 1)].sort_values("rr_quantile")
up = mq[excl1 & (mq["rr_quantile"] > 1)].sort_values("rr_quantile", ascending=False)
null = mq[~excl1]
fq = lambda r_: (f"{r_['rr_quantile']:.2f} ({r_['rr_quantile_lo']:.2f}–{r_['rr_quantile_hi']:.2f}; Q1→Q{mq_q} "
                 f"{r_['rr_full']:.2f})")
def top_w(site, direction, k=2):
    t_ = mw[(mw["site"] == site) & (mw["direction"] == direction)].nlargest(k, "weight")
    return ", ".join(f"{'less ' if rv_ else ''}{lab[e_].split(' (')[0].lower()} {w_:.2f}"   # reversed = less of it
                     for e_, w_, rv_ in t_[["exposure", "weight", "reversed"]].itertuples(index=False))
r.md(f"""The ExWAS tests one exposure at a time, but the exposures move together: a municipality with low income also
has low education, little formal work and poor sanitation. A **mixture model** estimates their **joint effect**.
Here, **quantile g-computation** (Keil et al. 2020; the non-bootstrap form of the R package *qgcomp*, implemented
in Python): the {len(mix_vars)} socioeconomic, urbanisation, housing and occupation exposures are cut into {mq_q}
national quantiles and **oriented so that a higher quantile always means more deprivation** (income, education,
formal work, urbanisation, density, garbage collection and manufacturing are reversed). One negative binomial model
per site includes all of them together, with the same outcome, offset, certificate indicators and state fixed
effects as the ExWAS, plus the four climate variables as covariates (climate has no "deprived" direction). The joint
effect ψ is the sum of the {len(mix_vars)} coefficients: **the rate ratio when every exposure moves one quantile
towards deprivation at once**; Q1→Q{mq_q} is the contrast between a municipality in the least and one in the most
deprived quantile of every exposure. Standard errors are cluster-robust by state.

- **Lower mortality with more deprivation** (95% CI below 1) for {len(down)} sites:
  {'; '.join(f"{s_} {fq(r_)}" for s_, r_ in down.iterrows())}. Of weak size or more (RR ≤ {1 / ew_min:.2f}):
  {', '.join(s_ for s_, r_ in down.iterrows() if weak(r_['rr_quantile'])) or 'none'}.
- **Higher mortality with more deprivation** for {', '.join(up.index)}:
  {'; '.join(f"{s_} {fq(r_)}" for s_, r_ in up.iterrows())}.
- **No joint effect** (CI includes 1): {', '.join(null.index) or 'none'}.

The **weights** show which exposures carry each direction of the joint effect (they describe the fitted model and
are unstable when exposures are strongly correlated, so read them as indicative). For colon cancer the negative
part comes mostly from {top_w(colon, 'negative')}; for oesophagus the positive part from {top_w(oes, 'positive')};
for cervix uteri from {top_w(cerv, 'positive')}. Taken together, the mixture confirms the ExWAS: within states,
more deprived municipalities record **fewer** deaths from the cancers of urban, westernised life (colon, breast,
pancreas, lung) and **more** from those linked to poverty, tobacco and alcohol, and infection (oesophagus, cervix).
The joint effects are larger than any single exposure because they move the whole profile at once.""")
r.figure(sm.input.plot_mixture, f"Quantile g-computation of {len(mix_vars)} deprivation-oriented exposures, by cancer "
         f"site, municipalities {ey0}–{ey1}: rate ratio per quantile of the whole mixture (left; dashed = weak-effect "
         f"limits {1 / ew_min:.2f} and {ew_min:g}) and the weights of the exposures (right). Tables in "
         "`results/mixture_qgcomp.tsv` and `results/mixture_weights.tsv`.")
mqt = mq.reset_index()[["site", "rr_quantile", "rr_quantile_lo", "rr_quantile_hi", "rr_full", "rr_full_lo",
                        "rr_full_hi", "q_bh", "psi_pos", "psi_neg"]]
r.table(mqt.rename(columns={"site": "Site", "rr_quantile": "RR per quantile", "rr_quantile_lo": "Lower 95%",
                            "rr_quantile_hi": "Upper 95%", "rr_full": f"RR Q1→Q{mq_q}", "rr_full_lo": "Lower 95% ",
                            "rr_full_hi": "Upper 95% ", "q_bh": "q (BH)", "psi_pos": "ψ positive part",
                            "psi_neg": "ψ negative part"}),
        f"Quantile g-computation: joint effect of the deprivation mixture per site, {ey0}–{ey1} "
        "(`results/mixture_qgcomp.tsv`).", digits=3)

r.appendix(
    outputs=[("results/deaths_by_year.tsv", "Cancer deaths per year"),
             ("results/deaths_by_year_site.tsv", "Cancer deaths per year and ICD-10 site (zeros included)"),
             ("results/population_by_year.tsv", "Resident population per year (DATASUS POPSVS)"),
             ("data/population_uf_sex_age.tsv", "Resident population per year, state, sex and single age (0-79, 80 = 80+)"),
             ("plots/deaths_by_year.png", "Figure 1"),
             ("plots/deaths_by_year_site.png", "Figure 2"),
             ("results/deaths_by_month.tsv", "Cancer deaths per month"),
             ("results/deaths_by_month_excluded.tsv", "Records without a month (incomplete date), per year"),
             ("results/cancer_by_region_year.tsv", "Per year and area (Brazil, regions): cancer deaths, deaths of all causes, cancer share"),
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
             ("data/income_municipality.tsv", "Mean (and 2022 median) household income per capita per municipality and census year"),
             ("data/municipality_deaths_pop_age.tsv", "Cancer deaths and population per municipality and 5-year age group, map years"),
             ("results/asr_income_municipality.tsv", "Municipal rate, income and national income fifth"),
             ("results/asr_by_income_group.tsv", "Age-standardised rate per income fifth, Brazil and regions"),
             ("results/asr_income_summary.tsv", "Rate ratio richest / poorest fifth and rank correlations, Brazil and regions"),
             ("plots/income_municipality_map.png", "Figure 6"),
             ("plots/asr_by_income.png", "Figure 7"),
             ("data/life_expectancy_municipality.tsv", "Life expectancy at birth per municipality, census years (Atlas DH)"),
             ("results/life_expectancy_summary.tsv", "Life expectancy: Brazil, state range, municipal distribution and municipalities per class, per year"),
             ("plots/life_expectancy_municipality_map.png", "Figure 8"),
             ("results/joinpoint_segments.tsv", "Joinpoint segments: years, APC with 95% CI, p-value"),
             ("results/joinpoint_aapc.tsv", "AAPC with 95% CI, number and years of joinpoints, per series"),
             ("results/joinpoint_fitted.tsv", "Observed and fitted rate per series and year"),
             ("results/joinpoint_model_selection.tsv", "Best fit and BIC for each number of joinpoints"),
             ("plots/joinpoint_trends.png", "Figure 9"),
             ("plots/joinpoint_aapc.png", "Figure 10"),
             ("results/stl_monthly.tsv", "STL components per month (cancer deaths per day, deaths of all causes per day): trend, seasonal and remainder (%), robust weight"),
             ("results/stl_seasonal_by_month.tsv", "Seasonal effect per calendar month: mean, range, first and last decade"),
             ("results/stl_summary.tsv", "Strength of trend and seasonality, remainder SD, down-weighted months"),
             ("plots/stl_decomposition.png", "Figure 12"),
             ("plots/stl_seasonal_by_month.png", "Figure 13"),
             ("results/stl_ljungbox.tsv", "Ljung-Box tests of the STL remainder"),
             ("results/stl_seasonal_by_region.tsv", "STL seasonal effect of cancer deaths per day per area and month (mean, min, max)"),
             ("results/stl_region_summary.tsv", "Seasonal peak, trough, range and strength per area"),
             ("results/climate_normals_region_month.tsv", "INMET normals 1991-2020: mean temperature, relative humidity, sunshine and rainfall per day per area and month (population-weighted)"),
             ("results/climate_normals_stations.tsv", "INMET normals per station and month (long format)"),
             ("plots/season_climate_by_region.png", "Figure 14"),
             ("results/climate_stations_recent.tsv", "INMET automatic stations: coordinates and mean annual value per variable over the recent years"),
             ("results/climate_stations_qc.tsv", "Station value vs neighbours (leave-one-out IDW), robust z and exclusion"),
             ("results/climate_municipality.tsv", "Recent climate per municipality (IDW to the centroid) and distance to the nearest station"),
             ("results/climate_municipality_summary.tsv", "Stations used and excluded, Brazil mean, municipal range per climate variable"),
             ("data/municipality_coordinates.tsv", "Municipality centroids (latitude, longitude) from the IBGE mesh"),
             ("plots/climate_map_by_municipality.png", "Figure 15"),
             ("results/immediate_cause_by_month.tsv", "Cancer deaths per year, month and immediate-cause group (line A)"),
             ("results/immediate_cause_seasonal.tsv", "STL seasonal effect per immediate-cause group and month (mean, min, max)"),
             ("results/immediate_cause_summary.tsv", "Deaths, share, peak, trough, range and strength of seasonality per immediate-cause group"),
             ("plots/immediate_cause_seasonal.png", "Figure 16"),
             ("results/sex_site_immediate_cause.tsv", "Cancer deaths by sex, cancer site (top sites + other) and immediate-cause group"),
             ("results/sex_site_immediate_cause_excluded.tsv", "Deaths left out of the Sankey diagram (unknown sex, blank line A)"),
             ("plots/sankey_sex_site_cause.png", "Figure 17"),
             ("results/joinpoint_sensitivity.tsv", "Joinpoint results per series under each sensitivity scenario"),
             ("plots/joinpoint_sensitivity.png", "Figure 11"),
             ("data/deaths_year_sex_age_site.tsv", "Cancer deaths per year, sex, 5-year age group (90 = 90+) and ICD-10 site"),
             ("results/age_at_death.tsv", "Mean, median and quartiles of the age at death per site, sex and year"),
             ("results/deaths_by_age_excluded.tsv", "Deaths with unknown age or sex, per year"),
             ("plots/age_at_death.png", "Figure 18"),
             ("plots/death_pyramid.png", "Figure 19"),
             ("results/age_specific_rates.tsv", "Deaths, population and rate per site, sex, age group and year"),
             ("results/age_specific_trends.tsv", "Annual percent change (95% CI) of the age-specific rates"),
             ("plots/age_specific_rates.png", "Figure 20"),
             ("plots/age_specific_trends_both_sexes.png", "Figure 21"),
             ("plots/age_specific_trends_men.png", "Figure 22"),
             ("plots/age_specific_trends_women.png", "Figure 23"),
             ("results/apc_summary.tsv", "Age-period-cohort models: net drift, deviance, scale, curvature tests"),
             ("results/apc_local_drifts.tsv", "Local drifts per age group (95% CI)"),
             ("results/apc_cohort_rr.tsv", "Cohort rate ratios (95% CI)"),
             ("results/apc_period_rr.tsv", "Period rate ratios (95% CI)"),
             ("plots/apc_cohort_rr.png", "Figure 24"),
             ("plots/apc_local_drifts.png", "Figure 25"),
             ("data/painel_cases.tsv", "Painel-Oncologia: SUS cancer cases per year of diagnosis, region, sex, 5-year age group (80 = 80+) and ICD-10 C code"),
             ("data/painel_cases_month.tsv", "Painel-Oncologia: cases per year, month, region and category"),
             ("results/painel_qc.tsv", "Painel-Oncologia records per year and category, with unknown age or sex and no treatment"),
             ("results/painel_first_treatment.tsv", "Malignant cases per year, region, site, first treatment and stage"),
             ("results/painel_time_to_treatment.tsv", "Malignant cases per year, region, site and time to first treatment"),
             ("plots/painel_cases_by_month_malignant.png", "Figure 26"),
             ("results/painel_stl_monthly.tsv", "STL components of SUS malignant cases per day per period, with days and working days per month"),
             ("results/painel_stl_summary.tsv", "STL summary of SUS malignant cases per day per period: trend, seasonal peak and trough, working-day correlation"),
             ("plots/painel_stl_decomposition_2019_2023.png", "Figure 27"),
             ("plots/painel_stl_decomposition_2013_2017.png", "Figure 28"),
             ("plots/painel_cases_by_month_other.png", "Figure 29"),
             ("results/painel_asr.tsv", "SUS case ASR, death ASR and their ratio per site, area and year (and the period mean)"),
             ("plots/painel_mortality_case_ratio.png", "Figure 30"),
             ("results/painel_time_to_treatment_summary.tsv", "Share untreated, treated within 30/60 days and after 180 days per year, area and site"),
             ("results/painel_stage.tsv", "Stage at first chemotherapy or radiotherapy per site and area"),
             ("plots/painel_time_to_treatment.png", "Figure 31"),
             ("plots/painel_stage.png", "Figure 32"),
             ("data/municipality_certificate_indicators.tsv", "Per municipality: cancer deaths, % in hospital, % unspecified site (death certificates)"),
             ("data/exposome_long.tsv", "Municipal exposome, long format (municipality, census year, variable, value)"),
             ("results/exposome_matrix.tsv", "Municipal exposome matrix: one row per municipality, one column per variable"),
             ("results/exposome_variables.tsv", "Exposome variables: domain, source, coverage and distribution"),
             ("results/exposome_correlation.tsv", "Spearman correlation between exposome variables"),
             ("results/exposome_correlation_within_state.tsv", "Correlation between exposome variables within states (ranks minus the state mean rank)"),
             ("results/exposome_correlation_tests.tsv", "Exposome correlations, national and within states: rho, n, effective n (Dutilleul), p, Benjamini-Hochberg q, marked"),
             ("plots/exposome_correlation.png", "Figure 33"),
             ("plots/exposome_correlation_within_state.png", "Figure 34"),
             ("data/municipality_site_observed_expected.tsv", "Observed and expected (age-sex standardised) cancer deaths per municipality and site, ExWAS period"),
             ("results/exwas_excluded.tsv", "Deaths left out of the ExWAS (unknown age or sex, unknown municipality)"),
             ("results/exwas.tsv", "ExWAS: adjusted rate ratio per SD, 95% CI, P and Benjamini-Hochberg q per site and exposure"),
             ("results/exwas_moran.tsv", "ExWAS: Moran's I of the residuals of the model without exposure, per site"),
             ("plots/exwas_heatmap.png", "Figure 35"),
             ("results/mixture_qgcomp.tsv", "Quantile g-computation: joint effect (psi, RR per quantile and Q1 to Q4, CI, q) per site"),
             ("results/mixture_weights.tsv", "Quantile g-computation: coefficient, direction and weight of each exposure per site"),
             ("plots/mixture_qgcomp.png", "Figure 36")],
    env_files=list(sm.input.envs), config_files=[sm.input.config], session_file=sm.input.session)
r.write(sm.output[0])
