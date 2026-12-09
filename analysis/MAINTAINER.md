# Rebuilding the README

Run these commands from the repository root, with DISCO and the example
dependencies installed. After changing the package source, reinstall it before
rebuilding the examples:

```sh
R CMD INSTALL .
```

The workflow loads the installed package through `library(DISCO)`. Updating the
repository alone does not update that installation. A short output-format check
now stops an incompatible installation before downloads or permutations begin.

Rerun both analyses and refresh their saved outputs with this command.

```sh
Rscript analysis/rebuild_readme.R
```

Run this separate command to refresh the README figures and render `README.md`
from the saved results. You can run it on its own whenever the results are ready.

```sh
Rscript analysis/render_readme.R
```

Both examples write to their fixed `results/` directories. IBD input files in
`results/inputs/` are preserved. IBD figures, sample counts, pathway counts,
and significance percentages in the README come from the current saved results.
By default, the diabetes analysis reruns its 1,000 permutations for each fit.
Set `DISCO_RECOMPUTE=false` to reuse matching DISCO fits with complete outputs.

The user-facing README explains how to run the examples; these maintainer
commands are kept here.

After rendering, refresh the documentation website if needed:

```r
pkgdown::build_site(preview = FALSE)
```

The `Build and publish documentation` GitHub Actions workflow builds the site
on pull requests and saves a downloadable `documentation-site` artifact.
Pushes to `main` also publish the site to GitHub Pages after the build succeeds.
A manual workflow run publishes only when run from `main`.

For the initial setup, select **Settings > Pages > Build and deployment >
Source > GitHub Actions** in the GitHub repository. The site address is
<https://farnazfouladi.github.io/DISCO/>.
