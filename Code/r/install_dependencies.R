#!/usr/bin/env Rscript
# Check by default; install missing packages only with the explicit --install flag.
args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% c('--check', '--install'))) stop('Use --check or --install')
packages <- c('lme4', 'glmmTMB', 'emmeans', 'jsonlite', 'digest')
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) && '--install' %in% args) {
    install.packages(missing, repos = 'https://cloud.r-project.org')
    missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
}
versions <- vapply(packages, function(p) if (p %in% missing) 'MISSING' else as.character(packageVersion(p)), character(1))
print(data.frame(Package = packages, Version = unname(versions)), row.names = FALSE)
if (length(missing)) stop('Missing R packages: ', paste(missing, collapse = ', '))
if (getRversion() < '4.2.0') stop('R >= 4.2 is required')
