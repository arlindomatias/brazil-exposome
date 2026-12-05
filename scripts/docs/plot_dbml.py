"""Draw a DBML data model as an entity-relationship diagram (Snakemake script).

Reads a DBML file (the subset used in docs/database.dbml: Table blocks with `name type [settings]` columns and a
`Note: '...'`, TableGroup lines, `Ref: a.col > b.col` / `-` / `<` lines, composite refs `a.(x, y)`), checks every
table against its source and draws the diagram in the style of dbdiagram.io (blue header, column name and type,
key markers, orthogonal connectors with crow's feet on the "many" side).

Check: the table Note starts with `file: <path>` (TSV, path relative to the project or under $DATA) or
`sqlite: <path>` (table of the same name, read-only); the listed columns must equal the file header / SQLite
schema, in the same order. The rule fails otherwise, so the diagram cannot drift from the data.

Layout: one column of the figure per TableGroup, in file order, tables stacked. Tables with more than
config `schema.max_rows` columns show their key and relation columns plus the first others, then "… n more".
"""
import os
import re
import sqlite3
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Rectangle  # noqa: E402

sm = snakemake  # noqa: F821
sys.stderr = open(sm.log[0], "w")
cfg = sm.config["schema"]
text = open(sm.input.dbml, encoding="utf-8").read()
text_nc = re.sub(r"//[^\n]*", "", text)

# ---------------------------------------------------------------- parse
tables, order = {}, []
for m in re.finditer(r"^Table\s+(\w+)[^{]*\{(.*?)^\}", text_nc, re.S | re.M):
    name, body = m.group(1), m.group(2)
    body = re.sub(r"Indexes\s*\{.*?\}", "", body, flags=re.S)
    note = re.search(r"Note:\s*'([^']*)'", body)
    cols = []
    for line in body.splitlines():
        line = line.strip()
        if not line or line.startswith("Note"):
            continue
        c = re.match(r"(\w+)\s+(\w+)\s*(\[(.*)\])?", line)
        if c:
            settings = c.group(4) or ""
            cols.append(dict(name=c.group(1), type=c.group(2), pk=bool(re.search(r"\bpk\b", settings))))
    tables[name] = dict(cols=cols, note=note.group(1) if note else "")
    order.append(name)
groups = [(g, names.split()) for g, names in re.findall(r"^TableGroup\s+(\w+)\s*\{([^}]*)\}", text_nc, re.M)]
refs = []
for a, op, b in re.findall(r"^Ref:\s*(\w+\.(?:\([^)]*\)|\w+))\s*([<>-])\s*(\w+\.(?:\([^)]*\)|\w+))", text_nc, re.M):
    def split(s):
        t, c = s.split(".", 1)
        return t.strip(), [x.strip() for x in c.strip("() ").split(",")]
    (ta, ca), (tb, cb) = split(a), split(b)
    if op == "<":
        (ta, ca), (tb, cb), op = (tb, cb), (ta, ca), ">"
    refs.append(dict(src=ta, src_cols=ca, dst=tb, dst_cols=cb, many=(op == ">")))

# ---------------------------------------------------------------- check against the data
errors = []
for name, t in tables.items():
    kind, _, path = t["note"].partition(":")
    path = path.split(";")[0].strip().replace("$DATA", os.environ.get("DATA", "$DATA"))
    listed = [c["name"] for c in t["cols"]]
    if kind == "file":
        with open(path, encoding="utf-8") as fh:
            header = fh.readline().rstrip("\n").split("\t")
    elif kind == "sqlite":
        con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        header = [r[1] for r in con.execute(f"PRAGMA table_info({name})")]
        con.close()
    else:
        errors.append(f"{name}: Note must start with 'file:' or 'sqlite:'")
        continue
    if header != listed:
        errors.append(f"{name}: DBML columns {listed} != source {header}")
for r in refs:
    for t, cs in [(r["src"], r["src_cols"]), (r["dst"], r["dst_cols"])]:
        if t not in tables or not set(cs) <= {c["name"] for c in tables[t]["cols"]}:
            errors.append(f"reference to unknown table/column {t}.{cs}")
grouped = [n for _, ns in groups for n in ns]
if sorted(grouped) != sorted(order):
    errors.append(f"every table must be in exactly one TableGroup: {sorted(set(order) ^ set(grouped))}")
if errors:
    print("\n".join(errors), file=sys.stderr)
    raise SystemExit("DBML does not match the data; see the log")
print(f"{len(tables)} tables and {len(refs)} relations checked against their sources", file=sys.stderr)

# ---------------------------------------------------------------- layout (units: inches)
ROW, HEAD, W, GAPX, GAPY, MARGIN = 0.27, 0.34, float(cfg["table_width"]), float(cfg["gap_x"]), 0.45, 0.5
max_rows = int(cfg["max_rows"])
ref_cols = {}
for r in refs:
    ref_cols.setdefault(r["src"], set()).update(r["src_cols"])
    ref_cols.setdefault(r["dst"], set()).update(r["dst_cols"])
shown = {}
for name, t in tables.items():
    cols = t["cols"]
    if len(cols) <= max_rows:
        shown[name] = (cols, 0)
        continue
    keep = [c for c in cols if c["pk"] or c["name"] in ref_cols.get(name, set())]
    for c in cols:
        if len(keep) >= max_rows - 1:
            break
        if c not in keep:
            keep.append(c)
    keep = [c for c in cols if c in keep]                 # source order
    shown[name] = (keep, len(cols) - len(keep))

box = {}
heights = []
for gi, (g, names) in enumerate(groups):
    y = 0.0
    for n in names:
        cols, more = shown[n]
        h = HEAD + ROW * (len(cols) + (1 if more else 0))
        box[n] = dict(x=MARGIN + gi * (W + GAPX), y=y, h=h, col=gi)
        y += h + GAPY
    heights.append(y)
n_long = sum(1 for r in refs if abs(box[r["src"]]["col"] - box[r["dst"]]["col"]) > 1)
CORR0, CORRSTEP = 0.75, 0.075           # corridor band between the title and the group labels
TOP = CORR0 + n_long * CORRSTEP + 0.55
fig_w = 2 * MARGIN + len(groups) * W + (len(groups) - 1) * GAPX
fig_h = max(heights) + TOP + MARGIN
fig = plt.figure(figsize=(fig_w, fig_h))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, fig_w)
ax.set_ylim(fig_h, 0)
ax.axis("off")
fig.patch.set_facecolor(cfg["background"])
for n in box:
    box[n]["y"] += TOP

HEADER, BODY, EDGE, TEXT, TYPE, LINE = (cfg["header"], "#f4f4f4", "#dcdcdc", "#1f1f1f", "#6f6f6f", "#a9a9a9")


def row_y(n, col):
    cols, _ = shown[n]
    names = [c["name"] for c in cols]
    b = box[n]
    if col in names:
        return b["y"] + HEAD + ROW * (names.index(col) + 0.5)
    return b["y"] + HEAD / 2


# ---------------------------------------------------------------- connectors (drawn first, under the tables)
gap_slots = {}


def foot(x, y, side, many):
    """Crow's foot (many) or bar (one) at the end touching a table; side = -1 left edge, +1 right edge."""
    d = 0.14 * side
    if many:
        for dy in (-0.07, 0, 0.07):
            ax.plot([x + d, x], [y, y + dy], color=LINE, linewidth=1, zorder=1)
    else:
        ax.plot([x + d * 0.6, x + d * 0.6], [y - 0.07, y + 0.07], color=LINE, linewidth=1, zorder=1)


def channel(gap):
    """Next free vertical channel (x) in the gap to the right of figure column `gap`."""
    k = gap_slots.setdefault(gap, 0)
    gap_slots[gap] += 1
    left = MARGIN + gap * (W + GAPX) + W
    return left + 0.25 + (k % 10) * (GAPX - 0.5) / 10


corridor = 0
for r in refs:
    a, b = box[r["src"]], box[r["dst"]]
    ya, yb = row_y(r["src"], r["src_cols"][0]), row_y(r["dst"], r["dst_cols"][0])
    if a["col"] == b["col"]:                       # same column: loop on the right side
        xa = a["x"] + W
        xm = channel(a["col"])
        sa = sb = 1
        pts = [(xa, ya), (xm, ya), (xm, yb), (xa, yb)]
    else:
        right = a["col"] < b["col"]
        xs = a["x"] + W if right else a["x"]
        xe = b["x"] if right else b["x"] + W
        sa, sb = (1, -1) if right else (-1, 1)
        if abs(a["col"] - b["col"]) == 1:          # neighbouring columns: one channel in the shared gap
            xm = channel(min(a["col"], b["col"]))
            pts = [(xs, ya), (xm, ya), (xm, yb), (xe, yb)]
        else:                                      # far columns: up to a corridor above the tables and across
            x1 = channel(a["col"] if right else a["col"] - 1)
            x2 = channel(b["col"] - 1 if right else b["col"])
            yc = CORR0 + corridor * CORRSTEP
            corridor += 1
            pts = [(xs, ya), (x1, ya), (x1, yc), (x2, yc), (x2, yb), (xe, yb)]
    xs_, ys_ = zip(*pts)
    ax.plot(xs_, ys_, color=LINE, linewidth=1, zorder=1, solid_joinstyle="round")
    foot(pts[0][0], ya, sa, r["many"])
    foot(pts[-1][0], yb, sb, False)

# ---------------------------------------------------------------- tables
for n, b in box.items():
    cols, more = shown[n]
    x, y, h = b["x"], b["y"], b["h"]
    ax.add_patch(FancyBboxPatch((x + 0.03, y + 0.04), W, h, boxstyle="round,pad=0,rounding_size=0.04",
                                facecolor="#00000012", edgecolor="none", zorder=2))
    ax.add_patch(Rectangle((x, y), W, h, facecolor=BODY, edgecolor=EDGE, linewidth=0.8, zorder=3))
    ax.add_patch(Rectangle((x, y), W, HEAD, facecolor=HEADER, edgecolor=HEADER, zorder=4))
    ax.text(x + 0.12, y + HEAD / 2, n, color="white", fontsize=9.5, fontweight="bold", va="center", zorder=5)
    fk = ref_cols.get(n, set())
    for i, c in enumerate(cols):
        yy = y + HEAD + ROW * (i + 0.5)
        if i:
            ax.plot([x, x + W], [yy - ROW / 2] * 2, color="#e6e6e6", linewidth=0.6, zorder=4)
        marks = ("PK " if c["pk"] else "") + ("FK" if c["name"] in fk and not c["pk"] else "")
        ax.text(x + 0.12, yy, c["name"], fontsize=8.5, color=TEXT, va="center", zorder=5,
                fontweight="bold" if c["pk"] else "normal")
        if marks:
            ax.text(x + W * 0.64, yy, marks.strip(), fontsize=6.5, color="#2f6fa6", va="center", ha="right",
                    zorder=5, fontweight="bold")
        ax.text(x + W - 0.12, yy, c["type"], fontsize=8, color=TYPE, va="center", ha="right", zorder=5,
                family="DejaVu Sans Mono")
    if more:
        yy = y + HEAD + ROW * (len(cols) + 0.5)
        ax.text(x + 0.12, yy, f"… {more} more columns", fontsize=8, color=TYPE, style="italic", va="center", zorder=5)
for gi, (g, names) in enumerate(groups):
    x = MARGIN + gi * (W + GAPX)
    ax.text(x, TOP - 0.22, g.replace("_", " ").upper(), fontsize=8.5, color=TYPE, fontweight="bold", va="bottom")
title = re.search(r"Project\s+(\w+)", text)
ax.text(MARGIN, 0.38, f"{title.group(1) if title else 'Data model'}: tables and relations", fontsize=14,
        fontweight="bold", color=TEXT, va="center")
ax.text(fig_w - MARGIN, 0.38, "PK = key column · FK = joins another table · crow's foot = many side",
        fontsize=8.5, color=TYPE, va="center", ha="right")
fig.savefig(sm.output[0], dpi=int(cfg["dpi"]), facecolor=fig.get_facecolor())
