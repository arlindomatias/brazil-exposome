"""Shared exposome architecture between cancer sites (Snakemake script).

Analysis 4 of Patel, Ioannidis & Manrai (Nat Med 2026), adapted: do cancer sites share their exposure
associations? Each site has a profile of log rate ratios per 1 SD for the exposures of the ExWAS, from two models
already fitted: negative binomial with state fixed effects (results/exwas.tsv, model `adjusted`) and BYM2
(results/exwas_bym2.tsv). No new model is fitted: this summarises the ExWAS.

- Similarity of two sites = Pearson correlation of their log RR profiles (Spearman also given). 95% intervals by a
  parametric bootstrap: each log RR drawn from a normal with the SE implied by its 95% interval
  (config `site_similarity.bootstrap` draws, seed). The draws are independent across sites, which ignores that
  the estimates share municipalities (and that "All cancers" contains the other sites), so the intervals cover
  estimation noise only.
- Clustering: average linkage on 1 - r, per model; clusters cut at config `site_similarity.k`; "All cancers" is
  excluded from the clustering (it is a weighted mix of the other sites) but kept in the similarity table.
  Bootstrap co-clustering = share of draws in which two sites fall in the same cluster.
- Agreement between models: correlation of the two models' similarity values over the site pairs.
- Shared exposures: per exposure, number of sites whose interval excludes 1 above / below 1, and number of sites
  with |log RR| >= log(exwas.mark_min_rr) and interval excluding 1 (marked), per model.

Outputs: results/exwas_site_similarity.tsv (model, site_a, site_b, pearson, pearson_lo, pearson_hi, spearman,
co_cluster), results/exwas_site_clusters.tsv (model, site, order, cluster), results/exwas_shared_exposures.tsv.
"""
import sys

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.stats import spearmanr

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["site_similarity"]
rng = np.random.default_rng(int(cfg["seed"]))
k = int(cfg["k"])
min_rr = float(sm.config["exwas"]["mark_min_rr"])
sites = list(sm.config["asr"]["sites"])
total = cfg["total_site"]

nb = pd.read_csv(sm.input.nb, sep="\t")
nb = nb[nb["model"] == "adjusted"]
bym = pd.read_csv(sm.input.bym2, sep="\t")
bym = bym[~bym["exposure"].str.startswith(".")]
var = pd.read_csv(sm.input.variables, sep="\t")
exposures = [v for v in var["variable"] if v in set(bym["exposure"]) and v in set(nb["exposure"])]
models = {"Negative binomial + state": nb, "BYM2": bym}


def matrices(d):
    b = np.log(d.pivot(index="site", columns="exposure", values="rr").reindex(index=sites, columns=exposures))
    lo = np.log(d.pivot(index="site", columns="exposure", values="rr_lo").reindex(index=sites, columns=exposures))
    hi = np.log(d.pivot(index="site", columns="exposure", values="rr_hi").reindex(index=sites, columns=exposures))
    assert not b.isna().any().any(), "missing site x exposure estimates"
    return b, (hi - lo) / (2 * 1.959964), lo, hi


def cluster(B, names):
    r = np.corrcoef(B)
    d = squareform(1 - r, checks=False)
    Z = linkage(d, method="average")
    return Z, fcluster(Z, k, criterion="maxclust"), [names[i] for i in leaves_list(Z)]


sim_rows, clu_rows, shared_rows = [], [], []
pairs = [(a, b) for i, a in enumerate(sites) for b in sites[i + 1:]]
clustered = [s for s in sites if s != total]
ci = {s: i for i, s in enumerate(sites)}
for model, d in models.items():
    b, se, lo, hi = matrices(d)
    B = b.to_numpy()
    R = np.corrcoef(B)
    sub = [ci[s] for s in clustered]
    Z, labels, order = cluster(B[sub], clustered)
    for pos, s in enumerate(order):
        clu_rows.append(dict(model=model, site=s, order=pos + 1, cluster=int(labels[clustered.index(s)])))
    draws = int(cfg["bootstrap"])
    boot_r = np.empty((draws, len(sites), len(sites)))
    same = np.zeros((len(clustered), len(clustered)))
    for t in range(draws):
        Bt = B + rng.standard_normal(B.shape) * se.to_numpy()
        boot_r[t] = np.corrcoef(Bt)
        lab = cluster(Bt[sub], clustered)[1]
        same += lab[:, None] == lab[None, :]
    same /= draws
    for a, c in pairs:
        i, j = ci[a], ci[c]
        both = a in clustered and c in clustered
        sim_rows.append(dict(model=model, site_a=a, site_b=c, pearson=R[i, j],
                             pearson_lo=np.quantile(boot_r[:, i, j], 0.025),
                             pearson_hi=np.quantile(boot_r[:, i, j], 0.975),
                             spearman=spearmanr(B[i], B[j]).statistic,
                             co_cluster=same[clustered.index(a), clustered.index(c)] if both else np.nan))
    sig_pos = (lo > 0).sum()
    sig_neg = (hi < 0).sum()
    marked = ((lo > 0) | (hi < 0)) & (b.abs() >= np.log(min_rr) - 1e-12)
    for e in exposures:
        shared_rows.append(dict(model=model, exposure=e, domain=dict(zip(var["variable"], var["domain"]))[e],
                                sites_above_1=int(sig_pos[e]), sites_below_1=int(sig_neg[e]),
                                sites_marked=int(marked[e].sum()),
                                median_rr=float(np.exp(np.median(b[e].drop(total, errors="ignore"))))))
    print(f"{model}: clusters (k={k}) " + "; ".join(
        f"{c}: " + ", ".join(s for s in order if labels[clustered.index(s)] == c) for c in sorted(set(labels))),
        file=sys.stderr)

sim = pd.DataFrame(sim_rows)
sim.to_csv(sm.output.similarity, sep="\t", index=False, float_format="%.4g")
pd.DataFrame(clu_rows).to_csv(sm.output.clusters, sep="\t", index=False)
pd.DataFrame(shared_rows).to_csv(sm.output.shared, sep="\t", index=False, float_format="%.4g")
w = sim.pivot_table(index=["site_a", "site_b"], columns="model", values="pearson")
print(f"agreement between models over {len(w)} pairs: r = {np.corrcoef(w.iloc[:, 0], w.iloc[:, 1])[0, 1]:.3f}",
      file=sys.stderr)
