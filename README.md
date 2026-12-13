# taxodist app <img src="https://img.shields.io/badge/shiny-app-blue?logo=r&logoColor=white" align="right" height="28"/>

[![Launch App](https://img.shields.io/badge/Launch%20App-shinyapps.io-4CAF50?style=flat&logo=r&logoColor=white)](https://3w6g1b-rodrigo-villa.shinyapps.io/taxodist_app/)
[![taxodist on CRAN](https://img.shields.io/cran/v/taxodist?label=taxodist&color=2D5016)](https://cran.r-project.org/web/packages/taxodist/index.html)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/taxodist)](https://cran.r-project.org/web/packages/taxodist/index.html)
[![License: GPL-3](https://img.shields.io/badge/license-GPL--3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.html)
[![R](https://img.shields.io/badge/built%20with-R-276DC3?logo=r&logoColor=white)](https://www.r-project.org/)

A multilingual Shiny web application for computing taxonomic distances and exploring taxonomic hierarchies, powered by the [taxodist](https://cran.r-project.org/web/packages/taxodist/index.html) R package (version 1.2.0 or later) with lineages from [The Taxonomicon](https://taxonomicon.taxonomy.nl/), the [Open Tree Taxonomy](https://tree.opentreeoflife.org/about/taxonomy-version), the [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy), the GBIF Backbone, the Catalogue of Life, WoRMS, ITIS, iNaturalist, the Paleobiology Database, and several other taxonomic sources. The app offers the sources of the installed taxodist (`taxodist::taxo_sources()`).

Available in English, Portuguese, Spanish, French, and German.

---

## Live App

**[https://3w6g1b-rodrigo-villa.shinyapps.io/taxodist_app/](https://3w6g1b-rodrigo-villa.shinyapps.io/taxodist_app/)**

---

## Features

The app exposes the main functions of the `taxodist` package through twelve
tools, grouped in the navbar (styled like the [website](https://taxodist.github.io)):

- **Distances** menu: Pairwise Distance, Distance Matrix, Between Groups, Closest Relative
- **Communities** menu: Distinctness, Community analyses
- **Compare sources**
- **Names and lineages** menu: Lineage Explorer, Search Database, Coverage Check, Filter by Clade
- **Bundles**

On phones and tablets the navbar folds into a menu button; the language
selector and the light/dark switch sit at its right end (inside the folded
menu on small screens). The first visit follows the system's light or dark
preference; a choice made with the switch is remembered in the browser, and
`?theme=dark` or `?theme=light` forces one. Each tool shows a short hint until
its first result.

| Tool | Description |
|-----|-------------|
| **Pairwise Distance** | Compute the taxonomic distance between any two taxa, with full lineage comparison, MRCA highlighted, and the rank of every node |
| **Distance Matrix** | Build a pairwise distance matrix from pasted names or a CSV file, audit how every name was resolved, inspect the table, and explore the classification tree (named clades at every split) and PCoA |
| **Between Groups** | Compute only the distances from one group of taxa to another (e.g. community members to reference taxa) |
| **Closest Relative** | Given a query taxon and a set of candidates, rank them by taxonomic proximity |
| **Distinctness** | Taxonomic diversity and distinctness indices of Warwick & Clarke (Δ, Δ\*, Δ+, Λ+) for one sample or a samples × taxa CSV, tested against random draws from a master list, with a funnel plot |
| **Community analyses** | Taxonomic dissimilarity between samples (Γ+ or Θ+ of Clarke, Somerfield & Chapman 2006) as a table and a heatmap, and standardized effect sizes of each sample (NRI from MPD, NTI from MNTD; Webb et al. 2002) under a species-pool or independent-swap null model, optionally weighted by abundance, with a seed for reproducibility. Upload or paste a samples × taxa CSV, or load the built-in example (genera of `taxobase`, with its precomputed distances, so it works offline). Results download as CSV and PNG |
| **Compare sources** | Resolve the same names in two or three sources and see how deep each lineage is in each one and how well their distance matrices agree (Spearman correlation and Mantel permutation test), with downloadable tables and the citation of every source |
| **Lineage Explorer** | Retrieve the full lineage of any taxon with node ranks, check clade membership, and click (or press Enter on) any node to explore that clade |
| **Search Database** | Search The Taxonomicon for candidate records and numeric identifiers; select a row to open its lineage (this tab always uses The Taxonomicon) |
| **Coverage Check** | Verify which taxa in a list are present in the selected source (taxa that could not be checked because the server was unreachable are reported separately) |
| **Filter by Clade** | Filter a list of taxa, retaining only those belonging to a given clade |
| **Bundles** | Open a `taxodist` analysis bundle (JSON) to reproduce an analysis without contacting the server, and compare two bundles to see which lineages and distances changed |

Settings shared by every tool sit below the navbar: the **distance metric**
(reciprocal, path length, Wu–Palmer, or ranked; its formula is shown next to
it), the **taxonomic source** (The Taxonomicon, the default; the Open Tree
Taxonomy; or the NCBI Taxonomy), an optional clade that restricts name
resolution (`within`, which settles most homonyms across kingdoms; clade names
differ between sources, e.g. `Animalia` in The Taxonomicon and `Metazoa` in the
others), the status of the selected source's server, and the citation that
source requires. Identifiers of the Open Tree and NCBI taxonomies carry a
prefix (`ott:770309`, `ncbi:9606`). Distances are only comparable within one
source: every query records its source, resolutions from different sources
are cached separately and never mixed, and every result names its source
(with the Open Tree Taxonomy version), as does the analysis bundle. When the
selected source is unreachable, a notice in the settings bar explains that
names already in the app's cache still work and offers one-click buttons to
switch to another source.

Every batch tab shows a **name resolution** table: each name is resolved,
ambiguous (several entries; another one can be chosen from a list), not found,
or not retrieved (server unreachable), together with the source, the
retrieval date, and the citation. The matrix, tree, and analysis bundle all
reuse that single resolution.

Results can be downloaded (matrices and tables as CSV, plots as PNG, the
classification tree as Newick, and a portable `taxodist` analysis bundle as
JSON). Pairwise comparisons, lineages, and matrices can be shared with a link
that reopens the same query with the same settings, for example
`?tab=pairwise&a=Tyrannosaurus&b=Velociraptor&metric=path`,
`?tab=lineage&taxon=Homo`, or `?tab=matrix&taxa=Homo,Canis,Quercus&source=ott`.

To keep the shared server responsive, the web app limits batch sizes (50
taxa in a matrix, 30 in group comparisons, 50 candidates, 100 taxa for
coverage, clade filters, and distinctness, 50 names in a source comparison,
and 30 samples and 100 taxa, pool included, in community analyses). Effect
sizes use at most 999 random communities (99 for the slower independent swap,
with 200 to 500 swaps each).

The matrix and coverage tabs accept comma- or semicolon-separated CSV files.
Recognized column names include `taxon`, `taxa`, `species`, `name`, and
`scientific_name`; in a headerless file, the first column is used. The app also
offers a downloadable template; [`example_taxa.csv`](example_taxa.csv) can be
used as a quick upload test.

---

## The `taxodist` package

This app is a graphical front-end for the [`taxodist`](https://cran.r-project.org/web/packages/taxodist/index.html) R package. To use `taxodist` directly in R:

```r
install.packages("taxodist")
library(taxodist)

# Pairwise distance
taxo_distance("Tyrannosaurus", "Velociraptor")

# Distance matrix
distance_matrix(c("Homo", "Canis", "Quercus", "Drosophila"))

# Full lineage
get_lineage("Homo sapiens")

# Check clade membership
is_member("Tyrannosaurus", "Theropoda")
```

CRAN page: [https://cran.r-project.org/web/packages/taxodist/index.html](https://cran.r-project.org/web/packages/taxodist/index.html)

---

## How taxonomic distance is computed

The distance between two taxa A and B is defined as:

$$
d(A,B) =
\begin{cases}
0, & A = B, \\
\dfrac{1}{\text{depth}(\text{MRCA}(A,B))}, & A \ne B.
\end{cases}
$$

where MRCA is the Most Recent Common Ancestor of A and B in The Taxonomicon hierarchy, and depth is its position from the root. Taxa that share a more recent (deeper) ancestor receive a smaller distance value. Zero is reserved for identical hierarchy nodes; distinct ancestor-descendant pairs therefore have positive distance.

This reciprocal distance is the default. The metric selector also offers the
path length $d_A + d_B - 2h$, the Wu–Palmer dissimilarity
$1 - 2h/(d_A + d_B)$, and the ranked distance (half the path length counted
on the standard Linnaean ranks only; the step weights of Clarke & Warwick,
used by default in the Distinctness tab).

These values describe depth in a taxonomic classification. They are not
evolutionary time, genetic distance, or phylogenetic branch lengths. Likewise,
the dendrogram and PCoA are representations of the supplied hierarchy-distance
matrix, not independently inferred phylogenies.

---

## Dependencies

| Package | Role |
|---------|------|
| [`taxodist`](https://cran.r-project.org/web/packages/taxodist/index.html) (>= 1.2.0) | Taxonomic distances, lineages from The Taxonomicon, the Open Tree Taxonomy and the NCBI Taxonomy, source comparison, and community analyses |
| [`curl`](https://cran.r-project.org/package=curl) | Availability checks of the taxonomic sources |
|[`shiny`](https://shiny.posit.co/) | Web application framework |
| [`shiny.i18n`](https://cran.r-project.org/package=shiny.i18n) | Internationalization / Multilingual support |
| [`bslib`](https://rstudio.github.io/bslib/) | Bootstrap 5 theming |
| [`ggplot2`](https://ggplot2.tidyverse.org/) | Dendrogram & Ordination plotting |
| [`ggrepel`](https://cran.r-project.org/package=ggrepel) | Text label repulsion for PCoA plots |
| [`DT`](https://rstudio.github.io/DT/) | Interactive distance matrix table |

---

## Deployment

The app ships with caches for the example taxa (their lineages with ranks,
and their name resolutions in each of the three sources) so that the examples
work instantly, even when a server is down. Before every deployment, rebuild
them with the same `taxodist` version that will be installed on the server
(1.2.0 or later):

```r
setwd("taxodist-app")
source("build_cache.R")   # writes lineage-cache.rds, resolution-cache.rds and lineage-cache.dcf
rsconnect::deployApp()
```

`build_cache.R` needs The Taxonomicon: when it is unreachable, it stops
without touching the existing caches. Names that the Open Tree or NCBI
taxonomies could not return are simply left uncached.
`lineage-cache.dcf` records the `taxodist` version used (and the Open Tree
Taxonomy version) and must be deployed with the caches; no `.rscignore` is
used, so `rsconnect` uploads all three files. The app ignores the caches when
that version differs from the installed one, so data parsed by an older
version is never served. `build_cache.R` also warns when a name of the
example pool has become ambiguous. The community example of the Community
analyses tab needs no cache: it uses the distances stored in `taxobase`.

---

## Citation

If you use `taxodist` or this app in your research, please cite the package:

```r
citation("taxodist")
```

---

## Author

Feedback and contributions are welcome. Feel free to [open an issue](https://github.com/rodrigosqrt3/taxodist/issues) or a pull request.
