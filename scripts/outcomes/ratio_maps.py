"""Shared quintile maps of empirical-Bayes ratios (observed / expected), rows = periods, columns = indicators.

Used by the SIH admission and SINASC birth figures (scripts/hospital/plot_admissions.py,
scripts/births/plot_birth_outcomes.py); the SIM death maps keep their own copy (scripts/outcomes/plot_outcomes.py).
ratio_map_figure() draws one figure: quintile classes of `ratio_eb` computed separately for each map (ColorBrewer Blues,
cut points under each map), grey panel when the cut points tie (no variation left after smoothing), a note per map
(count line + O/E by region, not smoothed) and returns the class table (period, key, mun, ratio_eb, quintile).
"""
import textwrap

import numpy as np
import pandas as pd

import grid_classes as gc
import outline
import plot_style as ps

K = 5
CLASS_COLOURS = ["#eff3ff", "#bdd7e7", "#6baed6", "#3182bd", "#08519c"]   # ColorBrewer Blues, 5 steps
ABBR = {"North": "N", "Northeast": "NE", "Center-West": "CW", "Southeast": "SE", "South": "S"}


def ratio_map_figure(plt, table, key, keys, periods, mesh, regions, titles, subtitles, notes, title, caption,
                     legend_title, path):
    """table: period, <key>, mun, observed, expected, ratio_eb; mesh = (codes, shapes, state_lines);
    titles / subtitles: dict key -> text; notes: function (period, key) -> first note line."""
    codes, shapes, state_lines = mesh
    border = None
    rows = []
    pw, ph, left, top, bottom = 4.2, 4.5, 0.55, 2.3, 1.0
    fig = plt.figure(figsize=(left + pw * len(keys) + 0.2, top + ph * len(periods) + bottom))
    W, H = fig.get_size_inches()
    for i, per in enumerate(periods):
        y = bottom + (len(periods) - 1 - i) * ph
        fig.text(0.25 / W, (y + ph / 2) / H, per, rotation=90, ha="center", va="center", fontsize=12,
                 fontweight="bold", color=ps.TEXT)
        for j, name in enumerate(keys):
            ax = fig.add_axes([(left + j * pw) / W, (y + 0.55) / H, pw / W, (ph - 0.75) / H])
            t = table[(table[key] == name) & (table["period"] == per)].set_index("mun")
            v = t["ratio_eb"].dropna()
            try:
                q = gc.cut_points([v], K, False)
                cls = pd.Series(np.clip(np.searchsorted(q, v, side="left"), 1, K) - 1, index=v.index)
            except ValueError:   # tied cut points: no between-municipality variation left after smoothing
                q, cls = None, pd.Series(np.nan, index=v.index)
            polys, colours = [], []
            for code, rs in zip(codes, shapes):
                c = cls.get(code, np.nan)
                polys += rs
                colours += [ps.HEATMAP_NA if pd.isna(c) else CLASS_COLOURS[int(c)]] * len(rs)
            border = outline.draw(ax, polys, colours, state_lines, border)
            ax.autoscale_view()
            ax.set_aspect(1 / np.cos(np.radians(15)))
            ax.axis("off")
            rows.append(pd.DataFrame({"period": per, key: name, "mun": cls.index, "ratio_eb": v.values,
                                      "quintile": cls.values + 1}))
            if q is None:
                ax.text(0.5, 0.5, "No between-municipality variation\nafter smoothing (too few cases)",
                        transform=ax.transAxes, ha="center", va="center", fontsize=9, color=ps.TEXT)
            reg = t.assign(region=t.index.str[:2].map(regions)).groupby("region")[["observed", "expected"]].sum()
            reg = (reg["observed"] / reg["expected"]).reindex(list(ABBR))
            ax.text(0.0, -0.02, notes(per, name)
                    + ("\nCut points " + " / ".join(gc.number(x) for x in q[1:-1]) if q is not None else "\nNo classes")
                    + "\nO/E " + " · ".join(f"{ABBR[r]} {x:.2f}" for r, x in reg.items()),
                    transform=ax.transAxes, fontsize=7.5, color=ps.TEXT2, va="top", linespacing=1.4)
            if i == 0:
                ax.set_title(textwrap.fill(titles[name], 34), fontsize=11, fontweight="bold", color=ps.TEXT,
                             loc="left", pad=30)
                ax.text(0, 1.0, textwrap.fill(subtitles.get(name, ""), 60), transform=ax.transAxes, fontsize=7.5,
                        color=ps.TEXT2, va="bottom", linespacing=1.3)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in CLASS_COLOURS]
    fig.legend(handles, [f"Q{i + 1}" + (" (lowest 20%)" if i == 0 else " (highest 20%)" if i == K - 1 else "")
                         for i in range(K)],
               loc="lower center", bbox_to_anchor=(0.5, 0.25 / H), ncol=K, frameon=False, fontsize=9.5,
               title=legend_title, title_fontsize=9.5)
    fig.text(0.012, 1 - 0.2 / H, title, fontsize=14, fontweight="bold", color=ps.TEXT, va="top")
    fig.text(0.012, 1 - 0.55 / H, textwrap.fill(caption, int(W * 15)), fontsize=8.5, color=ps.TEXT2, va="top",
             linespacing=1.4)
    fig.savefig(path, dpi=ps.DPI)
    plt.close(fig)
    return pd.concat(rows)


def trend_figure(plt, table, key, keys, titles, ylabel, title, caption, path, ncol=4, log=False, marks=()):
    """Yearly lines, Brazil (black, thick) and regions (REGION_COLOURS); table: year, area, <key>, value."""
    from matplotlib.ticker import MaxNLocator
    nr = -(-len(keys) // ncol)
    fig, axes = plt.subplots(nr, ncol, figsize=(3.8 * ncol, 3.1 * nr + 1.3), squeeze=False, sharex=True)
    for ax in axes.flat[len(keys):]:
        ax.set_visible(False)
    areas = {"Brazil": ps.TEXT} | ps.REGION_COLOURS
    for ax, name in zip(axes.flat, keys):
        t = table[table[key] == name]
        for area, colour in areas.items():
            u = t[t["area"] == area].sort_values("year")
            ax.plot(u["year"], u["value"], color=colour, linewidth=2.2 if area == "Brazil" else 1.3,
                    zorder=3 + (area == "Brazil"))
        for x in marks:
            ax.axvline(x, color=ps.REFERENCE, linewidth=0.8, linestyle=":", zorder=1)
        if log:
            from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
            ax.set_yscale("log")
            ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
            ax.yaxis.set_minor_formatter(NullFormatter())
        else:
            ax.set_ylim(0, None)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
        ax.tick_params(length=0, labelsize=8)
        ax.set_title(textwrap.fill(titles[name], 34), fontsize=9.5, color=ps.TEXT, loc="left")
    for ax in axes[:, 0]:
        ax.set_ylabel(ylabel, fontsize=8.5)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=c, linewidth=2.2 if a == "Brazil" else 1.3, label=a) for a, c in areas.items()]
    H = fig.get_size_inches()[1]
    fig.legend(handles=handles, loc="upper left", ncol=len(handles), frameon=False, fontsize=9,
               bbox_to_anchor=(0.005, 1 - 0.6 / H))
    fig.suptitle(title, x=0.01, y=1 - 0.05 / H, ha="left", fontsize=13, fontweight="bold", color=ps.TEXT)
    fig.text(0.01, 1 - 0.45 / H, caption, fontsize=9, color=ps.TEXT2)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.95 / H))
    fig.savefig(path, dpi=ps.DPI)
    plt.close(fig)
