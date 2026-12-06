"""Table of the outcome definitions with their category (Snakemake script).

One row per outcome of config `outcomes.definitions`: label, category (one of `outcomes.categories`, checked),
category description, source (SIM underlying cause or any mention), codes, and whether the outcome is also analysed as
SUS admissions (SIH main diagnosis: every definition with `codes`).
Output results/<group>/outcome_definitions.tsv.
"""
import sys

import pandas as pd

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["outcomes"]
cats = cfg["categories"]
rows = []
for name, o in cfg["definitions"].items():
    c = o.get("category")
    if c not in cats:
        raise ValueError(f"{name}: category {c!r} not in outcomes.categories {list(cats)}")
    any_mention = o.get("source") == "any_mention"
    codes = (", ".join(o["any"]) + "; excluding deaths with " + ", ".join(o.get("exclude_any", [])) if any_mention
             else ", ".join(o["codes"]))
    rows.append(dict(outcome=name, label=o["label"], category=c, category_description=cats[c],
                     deaths_source="any mention" if any_mention else "underlying cause", codes=codes,
                     admissions="yes" if "codes" in o else "no"))
t = pd.DataFrame(rows)
t.to_csv(sm.output[0], sep="\t", index=False)
for c, g in t.groupby("category"):
    print(f"{c}: {', '.join(g['outcome'])}", file=sys.stderr)
