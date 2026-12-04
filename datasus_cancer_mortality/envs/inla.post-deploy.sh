#!/usr/bin/env bash
# Installs R-INLA (not on conda-forge) at a fixed version from the INLA stable repository into the inla conda env;
# its dependencies are already in the env (envs/inla.yaml), so nothing else is downloaded or upgraded.
set -euo pipefail
Rscript -e 'options(timeout = 3600); install.packages("https://inla.r-inla-download.org/R/stable/src/contrib/INLA_26.08.07.tar.gz",
                             repos = NULL, type = "source", dependencies = FALSE, quiet = TRUE)'
Rscript -e 'stopifnot(packageVersion("INLA") == "26.8.7"); library(INLA)'
