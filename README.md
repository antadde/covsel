[![R CMD check](https://github.com/antadde/covsel/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/antadde/covsel/actions/workflows/R-CMD-check.yaml)
[![DOI](https://img.shields.io/badge/DOI-10.1016/j.ecoinf.2023.102080-blue.svg)](https://doi.org/10.1016/j.ecoinf.2023.102080)
<!-- badges: end -->

# covsel

The *covsel* R package provides an automated covariate selection procedure
for species distribution modelling. It combines two complementary steps:
(Step A) collinearity filtering and (Step B) model-specific embedded
covariate selection.

Three embedded selection techniques are available: generalized linear
models with elastic-net regularization (GLM-EN), generalized additive
models with null-space penalization (GAM-NP), and guided regularized
random forests (RF-GR).

The procedure is described in the companion paper by Adde et al. (2023)
(<https://doi.org/10.1016/j.ecoinf.2023.102080>).

### Installation

You can install *covsel* from GitHub using the *remotes* package:

``` r
# --- Stable release ---
remotes::install_github("antadde/covsel", ref = "v1.1.2", upgrade=FALSE)

# --- Development version ---
remotes::install_github("antadde/covsel", upgrade=FALSE)
```

### Package functionalities

The *covsel* package provides three functions. See the R help pages for
details on inputs, arguments and examples.

| Function | Description |
|---|---|
| `covsel.filteralgo()` | Collinearity filtering of a candidate covariate set (Step A) |
| `covsel.filter()` | Collinearity filtering across covariate groups (Step A) |
| `covsel.embed()` | Model-specific embedded covariate selection (Step B) |

See [NEWS.md](NEWS.md) for changes in version 1.1.2.

# Example

### Introduction

This example illustrates the two-step selection procedure for modelling
the habitat suitability of the alpine marmot (*Marmota marmota*) in
Switzerland. We start with 75 candidate covariates from eight categories
(bioclimatic, land use and cover, edaphic, hydrologic, human population,
transportation, vegetation, and topographic). Our aim is to reduce the
dimensionality of the covariate set and select up to 12 covariates for
the final model.

The console outputs below were verified on Linux with covsel 1.1.2
and R 4.5.0. They illustrate the workflow; numerical rankings may vary
with the R environment and dependency versions.

``` r
library(covsel)
```

### Load data

The packaged dataset `data_covsel` is a list of three objects:

- `data_covsel$pa`: a numeric vector indicating presences (1) and
  background observations (0).
- `data_covsel$env_vars`: a data frame containing environmental covariate
  values extracted at these locations.
- `data_covsel$catvar`: a two-column data frame containing the variable
  (`variable`) and category (`category`) labels for each covariate, in the
  same order as the columns of `env_vars`.

These metadata allow collinearity filtering to be applied first within
variable groups, then within categories, and finally across all remaining
covariates.

``` r
table(data_covsel$pa) # 3,609 presences and 10,000 background observations
#> 
#>     0     1 
#> 10000  3609 
dim(data_covsel$env_vars) # 75 candidate environmental covariates extracted at pa locations
#> [1] 13609    75
```

### Covariate selection

The selection procedure is made of two main steps: (Step A)
“Collinearity filtering”, and (Step B) “Model-specific embedded covariate selection”.

#### Step A: Collinearity filtering

In Step A, the dimensionality of the candidate covariate set is reduced by
removing less informative covariates among collinear pairs. When multiple
candidates are supplied, non-forced covariates with fewer than ten
distinct values are screened out. Covariates are ranked according to
the smaller of the two polynomial-term p-values in univariate binomial
GLMs with second-degree polynomials.

The correlation matrix is then reduced iteratively in ranking order.
Covariate pairs are considered collinear when their absolute Pearson
correlation exceeds the threshold specified by `corcut` (default: 0.7).
Correlations equal to the threshold remain eligible. The optional
`weights` argument supplies observation weights to the GLMs, not to the
correlation calculation. The `force` argument specifies covariates to
retain during filtering; forced covariates may remain correlated with
one another.

To promote the diversity of selected covariates, collinearity filtering can be applied at up to three levels:

1. Variable level (e.g. forest cover calculated within 100-m, 500-m and
   1-km radii).
2. Category level (e.g. bioclimatic, edaphic or hydrologic covariates).
3. Overall level (across all remaining covariates).

Filtering at the variable and category levels is optional, whereas overall filtering is always performed. At the variable level, a fixed correlation threshold of zero is used to favour the selection of a single representative per variable group. Multiple covariates may nevertheless be retained if their pairwise correlations are exactly zero or if multiple covariates are forced.

In this example, we first apply filtering directly to the whole
candidate set, then apply hierarchical filtering.

##### Direct filtering

Use `covsel.filteralgo()` to filter the whole candidate covariate set
with the default threshold of 0.7. See `help(covsel.filteralgo)` for
details on weights and forced covariates.

``` r
covdata<-data_covsel$env_vars
pa<-data_covsel$pa
dim(covdata) # 75 candidates before collinearity filtering
#> [1] 13609    75
covdata_filter<-covsel.filteralgo(covdata=covdata,
                                  pa=pa,
                                  corcut=0.7) # default value
dim(covdata_filter) # much less after
#> [1] 13609    45
```

##### Hierarchical filtering

Use `covsel.filter()` for hierarchical filtering. Supply the optional
`variables` and `categories` character vectors in the same order as the
columns of `covdata`. When both are supplied, covariates belonging to the
same variable group should share the same category. The category of the
first member of each group is carried forward for each retained
covariate.

``` r
covdata<-data_covsel$env_vars
pa<-data_covsel$pa
dim(covdata) # 75 candidates before collinearity filtering
#> [1] 13609    75
covdata_filter<-covsel.filter(covdata=covdata,
                              pa=pa,
                              corcut=0.7, # default value
                              variables=data_covsel$catvar$variable,
                              categories=data_covsel$catvar$category)
dim(covdata_filter) # much less after
#> [1] 13609    37
```

#### Step B: Model-specific embedded covariate selection

In Step B, covariates retained after collinearity filtering are used to
fit models with embedded covariate selection techniques through the
`covsel.embed()` function.

Three algorithms are available: GLM with elastic-net regularization
(GLM-EN), GAM with null-space penalization (GAM-NP), and guided
regularized random forests (RF-GR). They can be used together (default)
or individually through the `algorithms` argument.

For each algorithm, retained covariates are ranked according to their
model-specific importance: the largest absolute regularized regression
coefficient among retained polynomial terms for GLM, the chi-square
statistic for GAM, and the Mean Decrease Gini index for RF.

The final ranking is based on the sum of algorithm-specific ranks,
giving priority to covariates retained by all algorithms that contribute
to the ranking, followed by the remaining covariates.

The top `ncov` covariates are retained, subject to `maxncov` and the number
of available ranked covariates. By default, `ncov` is the ceiling of the
base-2 logarithm of the number of presences, and `maxncov` is set to 12.
The optional `force` argument can be used to request inclusion of named
covariates within the selected set. If none of the algorithms retains
any covariate, the function returns `NULL` before that final forced
selection.

See `help(covsel.embed)` for details on algorithm-specific weighting,
forcing, GAM fitting threads, the returned rankings and RNG state
restoration.

To illustrate Step B using a fixed input, we use the prefiltered
`data_covfilter` dataset distributed with the package. This is not the
`covdata_filter` object generated by the preceding example.

``` r
covdata<-data_covfilter
pa<-data_covsel$pa
dim(covdata) # 37 candidates before embedded covariate selection
#> [1] 13609    37
covdata_embed<-covsel.embed(covdata=covdata,
                            pa=pa,
                            algorithms=c('glm','gam','rf'), # default value
                            ncov=ceiling(log2(length(which(pa==1)))), # default value
                            maxncov=12, # default value
                            nthreads=detectCores()/2,  # default value
                            seed=12345)  # default value
```

The output below shows the top 12 covariates retained for
modelling the habitat suitability of the alpine marmot in Switzerland.
The selected data frame and the ranking table use the original covariate
names.

``` r
dim(covdata_embed$covdata) # data.frame with the top 12 retained for the final modelling set
#> [1] 13609    12
print(covdata_embed$ranks_2) # ranking table
#>                                             covariate rank.f
#> 1                     ch_bioclim_chclim25_pixel_bio11      1
#> 9              ch_transport_tlm3d_pixel_dist2road_all      2
#> 6    ch_lulc_geostat2_present_pixel_2013_2018_cl1_100      3
#> 3                      ch_bioclim_chclim25_pixel_bio4      4
#> 8                 ch_topo_alti3d2016_pixel_slope_mean      5
#> 7  ch_lulc_geostat65_present_pixel_2013_2018_cl46_100      6
#> 5                     ch_edaphic_eivdescombes_pixel_w      7
#> 2                     ch_bioclim_chclim25_pixel_bio15      8
#> 4                     ch_edaphic_eivdescombes_pixel_f      9
#> 71   ch_lulc_geostat2_present_pixel_2013_2018_cl2_100     10
#> 14 ch_lulc_geostat65_present_pixel_2013_2018_cl37_100     11
#> 16 ch_lulc_geostat65_present_pixel_2013_2018_cl42_100     12
```

# Contributing

If you encounter a problem or have a suggestion for improving *covsel*,
please open an issue in the repository. For bug reports, include a
minimal reproducible example and the package and R versions when possible.
Pull requests are also welcome. Thanks!

# Citation

To cite *covsel* or acknowledge its use, cite the package as follows:

Adde et al. 2023. Too many candidates:
embedded covariate selection procedure for species distribution
modelling with the covsel R package. Ecological Informatics. <https://doi.org/10.1016/j.ecoinf.2023.102080>.

For reproducibility, please also report the version of covsel used in your analysis.

# Contact

antoine.adde@eawag.ch

# Acknowledgments

*covsel* development has been conducted within the ECOSPAT lab (<https://www.unil.ch/ecospat/en/home.html>)

We gratefully acknowledge financial support through the Action Plan of
the Swiss Biodiversity Strategy by the Federal Office for the
Environment (FOEN) for financing the Valpar.ch and SwissCatchment
projects.

The Swiss Species Information Center InfoSpecies (www.infospecies.ch)
supplied Swiss-level species occurrence data and expertise on species’
ecology, and we acknowledge their support regarding the database.

This research was enabled in part by the support provided by the
Scientific Computing and Research Unit of Lausanne University
(<https://www.unil.ch/ci/dcsr>).
