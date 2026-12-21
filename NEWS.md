# corridoR (development version)

* New `extrapolation()` reports, for each pair of a forecast, the share of
  the model's features that fall outside the range of the data the model was
  fit to, how far the furthest one lies outside it, and which feature that
  is. A forecast for such a pair rests on extrapolation, so map the result or
  set those pairs apart before interpreting a forecast. Models record the
  range of their data from this version on; refit earlier ones to use it.

* `fit_connectivity()` and `select_bandwidth()` gain `block = "site"`, which
  cross-validates by site: each fold leaves a share of the sites out of
  training, with every pair that involves them, and predicts those pairs.
  This estimates accuracy for sites not yet sampled. The default,
  `block = "pair"`, is unchanged and suits forecasts for the sampled sites.
  Give both functions the same value: a bandwidth chosen with folds that
  split sites, judged by folds that hold sites out, makes the model look
  worse than it is.

* `least_cost_paths()` with a `dem` no longer fails when two sites fall in
  the same grid cell, or when too few cells along a path have elevation: the
  path's length is then zero, or its planar length.

# corridoR 0.2.0

* The package description no longer starts with "Tools for", and file
  formats are no longer quoted (CRAN request).

* The example data no longer raise warnings with older GDAL and PROJ
  libraries: the sites are stored as GeoPackage 1.2, and the example
  coordinate system names its datum (WGS84) explicitly. Coordinates and
  values are unchanged.

* New `rank_resistance()` compares candidate resistance surfaces by how well
  least cost distance through each explains genetic distance (mixed models
  with source and destination as random effects), with straight-line distance
  as a baseline. The tutorial uses it in step 2.

* `fit_connectivity()` and `select_bandwidth()` now keep both directions of a
  pair (A to B and B to A) in the same cross-validation fold. Before, a pair
  could be predicted from its own reverse, which inflated cross-validated R2
  and could favor overfit settings.

# corridoR 0.1.0

* First release: genotype readers (STRUCTURE, GENEPOP, VCF, GenAlEx, FSTAT,
  PLINK, adegenet and vcfR objects), pairwise FST and directional GST, least
  cost paths and corridors, weighted environmental extraction, per-group
  bandwidth selection, Cubist models of connectivity, and maps of projected
  change in magnitude and net direction. Includes a simulated example
  landscape.
