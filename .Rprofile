# factorverse project profile.
#
# Ignore personal compiler flags (~/.R/Makevars) for anything compiled from
# this project, so the package (and any package renv builds from source) is
# compiled with R's defaults plus src/Makevars only. See RUNNING.md.
if (.Platform$OS.type == "unix") Sys.setenv(R_MAKEVARS_USER = "/dev/null")

source("renv/activate.R")
