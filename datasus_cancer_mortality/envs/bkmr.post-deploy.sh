#!/usr/bin/env bash
# Installs the CRAN package bkmr (not on conda-forge) at a fixed version into the bkmr conda env; all its
# dependencies are already in the env (envs/bkmr.yaml), so nothing else is downloaded or upgraded.
set -euo pipefail
Rscript -e 'remotes::install_version("bkmr", version = "0.2.2", repos = "https://cloud.r-project.org",
                                     dependencies = FALSE, upgrade = "never", quiet = TRUE)'
Rscript -e 'stopifnot(packageVersion("bkmr") == "0.2.2")'
