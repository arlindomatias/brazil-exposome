"""Python and package versions of the environment that runs the mortality scripts (Snakemake script)."""
import os
import platform
import sqlite3
import sys
from importlib.metadata import version

sm = snakemake  # noqa: F821
executable = sys.executable.replace(os.path.expanduser("~"), "~")  # no personal paths in published files
packages = ["pandas", "numpy", "matplotlib", "markdown"]
lines = [f"Python {platform.python_version()} ({executable})",
         f"Platform: {platform.platform()}",
         f"SQLite {sqlite3.sqlite_version}", ""]
lines += [f"{p} {version(p)}" for p in packages]
with open(sm.output[0], "w") as f:
    f.write("\n".join(lines) + "\n")
