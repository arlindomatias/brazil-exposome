"""Collect the per-site BYM2 ExWAS tables (data/bym2/*.tsv) into results/exwas_bym2.tsv (Snakemake script).

Adds label and domain, `marked` (95% credible interval excludes 1 and RR >= exwas.mark_min_rr or <= 1 / it, the
ExWAS effect-size rule) and the non-spatial ExWAS estimate (results/exwas.tsv, NB2 + state fixed effects) as
rr_nb, rr_nb_lo, rr_nb_hi, marked_nb. Null-model rows (exposure ".null") keep sigma, phi, DIC and WAIC.
"""
import sys

import numpy as np
import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
d = pd.concat([pd.read_csv(f, sep="\t") for f in sm.input.sites], ignore_index=True)
var = pd.read_csv(sm.input.variables, sep="\t").set_index("variable")
d["label"] = d["exposure"].map(var["label"])
d["domain"] = d["exposure"].map(var["domain"])
m = float(sm.config["exwas"]["mark_min_rr"])
d["marked"] = ((d["rr_lo"] > 1) | (d["rr_hi"] < 1)) & (np.abs(np.log(d["rr"])) >= np.log(m))
nb = pd.read_csv(sm.input.exwas, sep="\t").rename(columns={"rr": "rr_nb", "rr_lo": "rr_nb_lo", "rr_hi": "rr_nb_hi"})
alpha = float(sm.config["exposome"]["alpha"])
nb["marked_nb"] = (nb["q_bh"] < alpha) & (np.abs(np.log(nb["rr_nb"])) >= np.log(m))
d = d.merge(nb[["site", "exposure", "rr_nb", "rr_nb_lo", "rr_nb_hi", "marked_nb"]], on=["site", "exposure"], how="left")
d.to_csv(sm.output[0], sep="\t", index=False, float_format="%.5g")
e = d[d["exposure"] != ".null"]
print(f"{len(e)} models; CrI excludes 1: {((e.rr_lo > 1) | (e.rr_hi < 1)).sum()}; marked {e.marked.sum()} "
      f"(non-spatial ExWAS marked {e.marked_nb.sum()}); median |log RR| BYM2 {np.abs(np.log(e.rr)).median():.3f} vs "
      f"NB {np.abs(np.log(e.rr_nb)).median():.3f}; CrI width ratio median "
      f"{(np.log(e.rr_hi / e.rr_lo) / np.log(e.rr_nb_hi / e.rr_nb_lo)).median():.2f}", file=sys.stderr)
print(d[d["exposure"] == ".null"][["site", "sigma", "phi"]].to_string(index=False), file=sys.stderr)
