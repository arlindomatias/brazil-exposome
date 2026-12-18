"""Python and package versions of the environment that builds the report (Snakemake script).

The exact versions of every environment of the workflow are in envs/<name>.linux-64.pin.txt (listed in the report
appendix); this file records the interpreter and the packages of the `report` environment as run.
"""
import os
import platform
import sys
from importlib.metadata import version

sm = snakemake  # noqa: F821
executable = sys.executable.replace(os.path.expanduser("~"), "~")  # no personal paths in published files
packages = ["pandas", "numpy", "matplotlib", "pillow", "markdown"]
lines = [f"Python {platform.python_version()} ({executable})",
         f"Platform: {platform.platform()}", ""]
lines += [f"{p} {version(p)}" for p in packages]
with open(sm.output[0], "w") as f:
    f.write("\n".join(lines) + "\n")
