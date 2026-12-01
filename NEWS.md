# rENM.model 0.2.0.9000

# rENM.model 0.2.0
* `create_ensemble_model()`, `create_range_map()` and `plot_suitability()`
  gained a `project_dir` argument, and `create_timeseries()` now passes its
  own down to all three. Each previously resolved the project itself with
  `rENM_project_dir()`. That is wrong inside a parallel worker: a PSOCK
  worker is a fresh R process that reads `.Renviron` at startup, which
  overwrites any `RENM_PROJECT_DIR` the parent set with `Sys.setenv()`.
  `create_timeseries(project_dir = )` was therefore honoured for its own
  paths and its log but not for the fitting, so a run against a second
  project read its occurrences from the first and failed with "Occurrences
  file not found" naming a directory the caller never asked for.
  `create_range_map()` was worse, because it writes as well as reads: it
  put nine years of range maps into a `runs/<CODE>/` tree in the wrong
  project. Found by running the pipeline against a sandbox copy of the
  published v0.1.0 example dataset, which is exactly the case the argument
  exists for. `NULL` keeps the previous behaviour, so no existing caller
  changes. The argument is now true for the step that does the work.

* `create_ensemble_model()` now draws 10 background points per usable
  presence in each bin (new argument `bg_ratio`, default `10`) instead of a
  fixed 2,500. Predicted suitability rises with the presence-to-background
  ratio, so with a fixed count a bin with fewer records predicted lower
  suitability, and the growth of eBird records between 1980 and 2020
  appeared as a suitability trend. 2,500 matched the intended 1:10 only for
  a bin at the 250-record cap. In seed-42 runs on Gray Vireo, whose bins
  grow from 76 to 250 records, mean suitability rose from 0.060 to 0.104
  with the fixed count and stayed level at 1:10; the share of the extent
  with a positive trend fell from 86 to 33 percent. Capping every bin at the
  smallest bin's count gave 32 percent. Species whose bins all reach the
  cap are unaffected. `create_timeseries()` passes `bg_ratio` through, and
  `bg_ratio = NULL` restores the fixed `bg`.
* `create_ensemble_model()` now masks every bin's predictors to land
  before drawing background points. Sixteen MERRA-2 land-surface variables
  are NA over open water, with one footprint in every year; the MERRAclim-2
  variables are defined everywhere. A bin whose screened set included a
  land-only variable was therefore fitted and predicted on land, while a bin
  without one drew background from open water and predicted onto it. The
  modeled domain changed from bin to bin with variable selection. A trend
  needs three bins with data, so open water entered a trend surface only
  when enough bins lacked a land-only variable: in four of five seeded CASP
  runs it did, adding 494,673 km2 of water fitted to three or four of nine
  bins, and `valid_area_km2` moved between 5,069,328 and 5,564,001 km2 with
  the seed. Where fewer bins covered water, the trend was clean but those
  bins' centroids, range maps and velocities still included it: four of the
  twelve pilot species (BETH, CASP, GRRO, PIJA) predicted onto water in one
  or two bins. The mask is the NA footprint of `evland`, read from the
  run's staged variables. `screen_by_convergence2()` needs no change: it
  samples background only where every candidate has a value, which already
  excludes water. On CASP 1980 the masked prediction correlates 0.98 with
  the unmasked one over land.

* Fixed `create_timeseries()` seeding its worker RNG streams from the wall
  clock (`as.integer(Sys.time())`), which made every run different by
  construction and defeated any seed set upstream. `create_timeseries()` and
  `create_ensemble_model()` both gain a `seed` argument; when supplied, the
  streams are seeded from it and each year is seeded with `seed + year`
  immediately before `sdmData()` and `sdm()`. The per-year seeding is what
  provides the guarantee, because years are dispatched with
  `parLapplyLB()` and a year therefore cannot rely on landing on any
  particular worker. The year offset keeps each bin distinct; seeding every
  bin identically would draw the same background points throughout the time
  series, altering the statistics rather than merely pinning them. Passing
  `seed = NULL` (the default) preserves the previous clock-seeded behavior.
* Fixed `screen_by_convergence2()` selecting different variables on repeated
  runs given the same seed. `clusterSetRNGStream()` makes each worker's RNG
  stream reproducible, but `%dopar%` does not guarantee which worker runs
  which task, so a given variable pairing could draw from a different stream
  between runs. Permutation importance is sampled inside the workers, so this
  changed the importance scores, the variable ranking, and ultimately which
  predictors entered the model — two seeded Pinyon Jay runs selected `bio8`
  versus `lai` for 1980, and differed in every other year as well. The loop
  now registers `doRNG`, which ties the stream to the iteration rather than
  the worker, making results independent of task scheduling and of `ncores`.
  Adds `doRNG` to Imports. `screen_by_convergence1()` shares the pattern but
  is not reached by the pipeline and is unchanged; it would also need its
  MaxEnt `randomseed=true` argument addressed, since that randomization lives
  in Java and is outside R's control.

# rENM.model 0.1.0

* Initial release.
* Added `stage_occurrences()` to copy occurrence CSVs into TimeSeries bins.
* Added `stage_all_variables()` to copy predictor rasters into TimeSeries bins.
* Added `screen_by_convergence1()` for convergence-based variable screening via
  dismo MaxEnt (requires Java).
* Added `screen_by_convergence2()` for convergence-based variable screening via
  native R maxnet (no Java dependency).
* Added `reduce_covariance()` to remove collinear predictors via adaptive VIF
  screening.
* Added `stage_screened_variables()` to copy ranked predictors into TimeSeries
  bins.
* Added `create_ensemble_model()` to fit an ensemble ENM for a single species
  and time bin.
* Added `create_timeseries()` to run `create_ensemble_model()` across all time
  bins in parallel.
* Added `create_range_map()` to produce a binary presence-absence range map.
* Added `plot_suitability()` to plot a continuous climatic suitability raster.
* Added `save_suitability_plot()` to save a suitability ggplot to disk.
* Added `rank_variable_importance()` to parse and rank variable importance from
  an SDM report.
* Applied compatibility patch in `create_ensemble_model()` to fix an
  `"invalid 'scipen'"` error triggered by R 4.6.0's tightened option validation.
  The bug originates in `raster::writeValues()`, which saves `scipen` as a named
  list instead of a scalar; the patch replaces the broken `options("scipen")`
  save with `getOption("scipen")` so the restore call is valid under R 4.6.0.
