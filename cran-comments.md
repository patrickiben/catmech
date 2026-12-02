## Resubmission

This is a resubmission, as version 1.0.2. The review of 1.0.1 asked us not to set a seed
to a specific number within a function (R/contamination.R). In this version:

* The fallback for Fisher's exact test in R/contamination.R no longer sets a fixed seed.
  It uses the user's seed when one is given, and the session's random-number stream
  otherwise.
* Every function with a `seed` argument now defaults to `seed = NULL` and calls
  `set.seed()` only when the user supplies a seed, as the CRAN Cookbook recommends. With
  `NULL`, the function uses the session's random-number stream.
* A test checks that no function in the package calls `set.seed()` with a number or has a
  fixed default seed.

## Test environments

* macOS 27 (aarch64-apple-darwin23, Apple Silicon), R 4.6.0 (local, 1.0.2)
* macOS 15 (aarch64-apple-darwin23), R 4.6.2 (GitHub Actions)
* Ubuntu 26.04 (x86_64-pc-linux-gnu), R-devel (2026-11-30 r91009), R 4.6.2 and
  R 4.5.3 (GitHub Actions)
* Windows Server 2025 (x86_64-w64-mingw32), R-devel (2026-11-17 r90926 ucrt) and
  R 4.6.2 ucrt (GitHub Actions)
* Windows Server 2022 (x86_64-w64-mingw32), R-devel (2026-11-17 r90926 ucrt)
  (win-builder)

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* Possibly misspelled words in DESCRIPTION: Neyman is the surname of a cited
  author, and misspecification and unvalidated are spelled correctly.

## Notes for the reviewer

* Check time: the slowest tests skip on CRAN with `testthat::skip_on_cran()`;
  GitHub Actions runs the full suite.
* Seeds: no function sets a seed unless the user passes one. When the user passes
  a seed, the function restores the user's random-number state on exit. The
  experimental cluster samplers draw a seed for each chain from the session's
  random-number stream and restore that stream after each chain.
* Global environment: the package writes to the global environment only for
  `.Random.seed`: to restore the user's state after a user-supplied seed, and inside
  the cluster samplers, which resume a chain from its saved state and then restore the
  user's state. The one `<<-`, in `R/audit-plan.R`, assigns to a local variable of the
  enclosing function.
* Parallel work: the experimental joint cluster sampler starts at most two
  worker processes at a time.

## Reverse dependencies

This is a new submission, so there are no reverse dependencies.
