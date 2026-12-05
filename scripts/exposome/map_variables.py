"""Variables drawn on the municipal maps, in map order (shared by the map correlation and PCA scripts).

Every column of config `maps.grids` (a variable, or the share columns of a `predominant` column) plus config
`maps.correlation.extra` (mean altitude of the altitude map), grouped by map set in config order, with the group labels
and short labels of config `maps.correlation`.
"""


def map_variables(config):
    """Return (order, group_of, short): variables in map order, their group label, their short label."""
    mcfg = config["maps"]
    ccfg = mcfg["correlation"]
    groups = {name: list(vs) for name, vs in ccfg.get("extra", {}).items()}
    for gname, g in mcfg["grids"].items():
        vs = []
        for c in g["variables"]:
            if isinstance(c, str):
                vs.append(c)
            elif "predominant" in c:
                vs += list(c["predominant"])
            elif c.get("source") != "population":
                vs.append(c["variable"])
        groups[ccfg["group_labels"].get(gname, gname)] = vs
    order, group_of = [], {}
    for gl, vs in groups.items():
        for v in vs:
            if v not in group_of:
                order.append(v)
                group_of[v] = gl
    short = ccfg["short_labels"]
    missing = [v for v in order if v not in short]
    if missing:
        raise ValueError(f"no short label in maps.correlation.short_labels: {missing}")
    return order, group_of, short
