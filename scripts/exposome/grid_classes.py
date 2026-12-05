"""Discrete classes of a map column (shared by plot_grid_map.py and maps_data_excel.py).

A column of config `maps.grids.<grid>.variables` with `quantiles: k` is drawn as k quantile classes instead of a
continuous scale. Cut points are computed once over the values of every row of the grid (all census years pooled), so
a colour means the same range in every row. With `zero_class: true`, exact zeros form a class of their own and the
quantiles are computed over the positive values only (otherwise a large share of zeros makes the lower classes
collapse onto 0). Classes are closed on the right: (lower, upper]; with a zero class the first quantile class is
labelled from "> 0".
"""
import numpy as np
import pandas as pd

NAMES = {4: "Q", 5: "Q", 10: "D"}


def cut_points(values, k, zero_class):
    """k + 1 cut points of the pooled values (positive values only when zero_class)."""
    v = pd.concat(values).dropna()
    if zero_class:
        v = v[v > 0]
    q = np.quantile(v, np.linspace(0, 1, k + 1))
    if len(np.unique(q)) < k + 1:
        raise ValueError(f"tied quantile cut points {q}: use fewer classes or zero_class")
    return q


def number(x):
    if abs(x) >= 100:
        return f"{x:,.0f}"
    if abs(x) >= 10:
        return f"{x:.1f}"
    if abs(x) >= 0.1 or x == 0:
        return f"{x:.2f}"
    return f"{x:.{1 - int(np.floor(np.log10(abs(x))))}f}"   # small cut points: 2 significant digits, no exponent


def labels(q, zero_class, zero_label="0"):
    """Class labels in order (zero class first)."""
    p = NAMES.get(len(q) - 1, "Q")
    out = [zero_label] if zero_class else []
    low = ["> 0" if zero_class and i == 0 else number(q[i]) for i in range(len(q) - 1)]   # zero class: Q1 starts above 0
    return out + [f"{p}{i + 1} {low[i]}–{number(q[i + 1])}" for i in range(len(q) - 1)]


def classify(v, q, zero_class, zero_label="0"):
    """Class label of each value (NaN stays NaN)."""
    names = labels(q, zero_class, zero_label)
    out = pd.Series(np.nan, index=v.index, dtype=object)
    pos = v.notna() & ((v > 0) if zero_class else True)
    idx = np.clip(np.searchsorted(q, v[pos], side="left"), 1, len(q) - 1)   # (q[i-1], q[i]] → class i
    out[pos] = [names[i - 1 + (1 if zero_class else 0)] for i in idx]
    if zero_class:
        out[v.notna() & (v == 0)] = names[0]
    if (v.dropna() < 0).any():
        raise ValueError("negative values cannot be classified")
    return out
