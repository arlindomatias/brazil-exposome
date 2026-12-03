"""Python and package versions of the environment that runs the mortality scripts (Snakemake script)."""
import platform
import sqlite3
import sys
from importlib.metadata import version

sm = snakemake  # noqa: F821
packages = ["pandas", "numpy", "matplotlib", "markdown"]
lines = [f"Python {platform.python_version()} ({sys.executable})",
         f"Platform: {platform.platform()}",
         f"SQLite {sqlite3.sqlite_version}", ""]
lines += [f"{p} {version(p)}" for p in packages]
with open(sm.output[0], "w") as f:
    f.write("\n".join(lines) + "\n")
