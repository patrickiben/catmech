# CRAN policy: a function sets the seed only when its caller passes one. With seed = NULL it uses the
# session's random-number stream as it stands; with a number it sets that seed for the call and restores
# the caller's stream on exit (use_seed() in R/impute.R).

test_that("no function sets a fixed seed or defaults to one", {
  ns <- asNamespace("catmech")
  fixed <- character()
  defaults <- character()
  for (name in ls(ns, all.names = TRUE)) {
    f <- get(name, envir = ns)
    if (!is.function(f) || is.primitive(f)) next
    if (grepl("set\\.seed\\(\\s*-?[0-9]", paste(deparse(body(f)), collapse = "\n"))) fixed <- c(fixed, name)
    # A seed argument may have no default (internal kernels that receive one) or default NULL.
    fm <- formals(f)
    if ("seed" %in% names(fm) && !is.null(fm$seed) && !(is.symbol(fm$seed) && !nzchar(as.character(fm$seed))))
      defaults <- c(defaults, name)
  }
  expect_identical(fixed, character())
  expect_identical(defaults, character())
})

seed_fixture <- function() {
  d <- simulate_catmech_lab(n = 80, seed = 3)
  d$reference <- ifelse(seq_len(nrow(d)) %% 3 == 0, d$lab_true, NA_real_)
  d
}

test_that("seed = NULL follows set.seed() and advances the stream; a seed restores it", {
  d <- seed_fixture()
  runs <- list(
    simulate = function(seed) simulate_catmech_lab(n = 40, seed = seed),
    model = function(seed) catmech_model(d, "lab_value", c("age", "outcome"), flag = "outlier_flag",
                                          m = 2, seed = seed)$completed,
    pmm = function(seed) catmech_pmm(d, "lab_value", c("age", "outcome"), flag = "outlier_flag",
                                      m = 2, seed = seed)$completed,
    reference = function(seed) catmech_reference(d, "lab_value", "reference", c("age", "outcome"),
                                                 m = 2, seed = seed)$completed,
    linear = function(seed) suppressWarnings(catmech_reference(d, "lab_value", "reference",
      c("age", "outcome"), use_recorded = TRUE, m = 2, seed = seed))$completed,
    power = function(seed) catmech_audit_power(N = 500, n_sim = 200, seed = seed)
  )
  for (name in names(runs)) {
    run <- runs[[name]]
    set.seed(11); a <- run(NULL)
    set.seed(11); b <- run(NULL)
    expect_identical(a, b, info = name)
    set.seed(11); before <- .Random.seed
    run(NULL)
    expect_false(identical(.Random.seed, before), info = name)
    set.seed(11); before <- .Random.seed
    first <- run(5L)
    expect_identical(.Random.seed, before, info = name)
    set.seed(99)
    expect_identical(run(5L), first, info = name)
  }
})

test_that("manifests record the seed given, or NA without one", {
  d <- seed_fixture()
  fit <- catmech_reference(d, "lab_value", "reference", c("age", "outcome"), m = 2)
  expect_identical(fit$manifest$seed, NA_integer_)
  fit <- catmech_reference(d, "lab_value", "reference", c("age", "outcome"), m = 2, seed = 7)
  expect_identical(fit$manifest$seed, 7L)
  expect_error(catmech_reference(d, "lab_value", "reference", c("age", "outcome"), m = 2, seed = -1),
               "seed must be an integer")
  expect_error(catmech_reference(d, "lab_value", "reference", c("age", "outcome"), m = 2, seed = 1.5),
               "seed must be an integer")
})

test_that("the recording audit's simulated Fisher p-value follows the same rules", {
  skip_on_cran()
  # Large enough that the exact test runs out of workspace and the p-value is simulated.
  counts <- matrix(c(rep(30, 12), rep(30, 12) + 0:11), ncol = 2)
  expect_error(stats::fisher.test(counts, workspace = 2e7))
  set.seed(4); a <- catmech_contamination_exact_test(counts)
  set.seed(4); b <- catmech_contamination_exact_test(counts)
  expect_identical(a, b)
  expect_true(a > 0 && a <= 1)
  set.seed(4); before <- .Random.seed
  p <- catmech_contamination_exact_test(counts, seed = 8)
  expect_identical(.Random.seed, before)
  set.seed(12)
  expect_identical(catmech_contamination_exact_test(counts, seed = 8), p)
})
