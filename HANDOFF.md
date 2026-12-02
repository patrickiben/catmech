# catmech v1.0.1 — Chat Handoff & Project Context Packet

> Superseded on 2026-12-02 by 1.0.2, which makes every `seed` argument
> default to `NULL` after CRAN’s review of the 1.0.1 submission. See
> `NEWS.md`.

**Date:** November 6, 2026  
**Repository Path:** your local clone of this repository  
**Git Remote:** `https://github.com/patrickiben/catmech.git` (branch:
`main`; run `git log -1` for the current commit)  
**Package Version:** `1.0.1` (review fixes of 2026-11-07; 1.0.0
described below where noted)  
**Maintainer:** Patrick Iben (`patrickiben@gmail.com`, ORCID:
`0009-0005-2443-7973`)  
**License:** MIT

------------------------------------------------------------------------

## 1. Executive Summary & Purpose

`catmech` is an R package for auditable multiple imputation, prospective
audit planning, measurement error modeling, and downstream regression
pooling. It addresses situations where observational cohorts, electronic
health record (EHR) registries, or clinical trial data contain
continuous measurements subject to recording errors, unit slips, or
transcription errors, and where a gold-standard reference measurement
has been audited on a subset of records.

Instead of either discarding un-audited records (inflating standard
errors) or naively trusting recorded numbers (introducing severe
attenuation bias), `catmech` provides: 1. **Prospective Two-Phase Audit
Sample Size Planning**
([`catmech_audit_power()`](https://patrickiben.github.io/catmech/reference/catmech_audit_power.md),
[`catmech_audit_plan()`](https://patrickiben.github.io/catmech/reference/catmech_audit_plan.md)).
2. **Reference-Calibrated Imputation & Mixture Modeling**
([`catmech_reference()`](https://patrickiben.github.io/catmech/reference/catmech_reference.md),
[`catmech_contamination()`](https://patrickiben.github.io/catmech/reference/catmech_contamination.md),
[`catmech_model()`](https://patrickiben.github.io/catmech/reference/catmech_model.md),
[`catmech_pmm()`](https://patrickiben.github.io/catmech/reference/catmech_pmm.md)).
3. **Multi-Endpoint Downstream Regression Pooling**
([`catmech_pool_lm()`](https://patrickiben.github.io/catmech/reference/catmech_pool_lm.md),
[`catmech_pool_glm()`](https://patrickiben.github.io/catmech/reference/catmech_pool_glm.md),
[`catmech_pool_coxph()`](https://patrickiben.github.io/catmech/reference/catmech_pool_coxph.md))
with Rubin combining rules, Barnard–Rubin finite-sample degrees of
freedom, and cluster-robust sandwich covariance (CV3 jackknife for
linear models, Huber–White–Liang–Zeger for GLMs, Lin–Wei for Cox PH). 4.
**Side-by-Side Audit Strategy Comparison**
([`catmech_compare_strategies()`](https://patrickiben.github.io/catmech/reference/catmech_compare_strategies.md))
evaluating validation subsamples, naive analysis, linear MI, and mixture
models with comparative forest plots. 5. **Native Base R
Visualizations**: Forest plots for all pooled models
([`plot.catmech_pooled_glm()`](https://patrickiben.github.io/catmech/reference/plot.catmech_pooled_glm.md),
[`plot.catmech_pooled_coxph()`](https://patrickiben.github.io/catmech/reference/plot.catmech_pooled_coxph.md),
[`plot.catmech_pooled_lm()`](https://patrickiben.github.io/catmech/reference/plot.catmech_pooled_lm.md)),
strategy comparisons, PIT calibration histograms
([`plot.catmech_holdout_check()`](https://patrickiben.github.io/catmech/reference/plot.catmech_holdout_check.md)),
recording discrepancy audits, and power curves. 6. **Tidyverse / `broom`
Generics**:
[`tidy()`](https://patrickiben.github.io/catmech/reference/tidy.md) and
[`glance()`](https://patrickiben.github.io/catmech/reference/glance.md)
S3 methods for all pooled regression models. 7. **Audit Trail &
Provenance Records**
([`catmech_audit_trail()`](https://patrickiben.github.io/catmech/reference/catmech_audit_trail.md)):
SHA-256 hashes of the input data and completions (serialized R data
frames) and of the specification’s canonical JSON text, in Markdown,
JSON, and standalone HTML formats. They can support documentation, but
do not make the record tamper-evident or establish FDA 21 CFR Part 11 or
ICH E9 compliance.

------------------------------------------------------------------------

## 2. Current Status & Verification Health

**Review of 2026-11-07:** three confirmed bugs and several overclaims
were fixed in 1.0.1 (see `NEWS.md` and
`validation/REVIEW_FIXES_2026-11-07.md`):
[`catmech_compare_strategies()`](https://patrickiben.github.io/catmech/reference/catmech_compare_strategies.md)
dropped the outcome from imputation, the GLM and Cox examples left the
outcome out of the imputation model, and the clustered GLM variance was
scaled by the estimated dispersion (too wide above 1, too narrow below
1, as in most Gamma fits).
[`catmech_audit_power()`](https://patrickiben.github.io/catmech/reference/catmech_audit_power.md)
is now labeled unvalidated. The package has not been submitted to CRAN
and has had no outside peer review or clinical validation. The status
lines below describe 1.0.0 before that review.

- **Git History**: Clean tree on `main`, pushed to GitHub.
- **GitHub Actions CI**: **100% GREEN (`✓`)** on all workflows:
  - `R-CMD-check`: Passed on macOS (arm64), Ubuntu (Linux), and Windows
    Server (`✓`).
  - `pkgdown`: Passed and pushed the `gh-pages` branch (`✓`). GitHub
    Pages is not enabled for the repository, so the site is not served
    yet.
- **Test Suite**: **1,754 unit tests** passing with **0 failures, 0
  warnings, 0 skips**
  ([`testthat::test_local()`](https://testthat.r-lib.org/reference/test_package.html)).
- **R CMD check**: Passes `R CMD check --as-cran catmech_1.0.0.tar.gz`
  with **0 errors, 0 warnings** (3 notes: new submission, plus local
  HTML Tidy and .DS_Store environment notes). CRAN incoming checks with
  remote URL/DOI and file-URI checks enabled report only the
  new-submission note.
- **Fact Check**: `python3 docs/case-study/fact_check.py` validates all
  **118 empirical claims** across frozen benchmark tables with 100%
  agreement, 0 broken links, and 1-page PDF constraint compliance.
- **Paper & Manuscript Verification**:
  `python3 paper/verify_paper_numbers.py` validates **411 synthetic,
  real-data, clustered, and code/script surface claims** across
  `paper/manuscript.Rmd`, `paper/manuscript.tex`, and `paper/paper.md`
  (plus negative control).
- **Pre-Submission Validation Harness**: Full 24-gate audit + 5-agent
  Lean Reader Wave (`G5` Persona A & B, `G12`, `G13`, `G18`) recorded in
  `paper/VALIDATION_LEDGER_2026-11-06.md` (`check_gate_basis.py` stamped
  `FRESH 7, STALE 0, NO-BASIS 0`; `check_prose_style_v2.py` `ALL GREEN`;
  `check_citations.py` `21 OK | 4 REVIEW | 0 FLAG, 0 uncited` (REVIEW
  items hand-checked); `scrub_ai_artifacts.py` `0 hits`;
  `check_spelling_us.py` `0 hits`; `pdflatex` 15 pages,
  `errors=0 undefined=0 overfull=0`).
- **App Validation Harness**: Interactive browser learning pages
  (`docs/learn/index.html` and `docs/learn/simulator.html`) verified
  across gates `A0`–`A10` via `web_gate.py --local` and stamped
  **`OWNER-APPROVED: True`** against page hashes `d94e13a7b66c865e` and
  `80cafcd68fec48c7`.
- **Multimodal R-Package Educational Companion (`education/`)**:
  Schema-v2 `MULTIMODAL` (`DOCUMENT`, `ONE_PAGER`, `INTERACTIVE`)
  educational companion passing `g14_companion_gate.py` (`PASS`, exit 0;
  30 passage units `C01`–`C30` covering 100% of `paper/manuscript.Rmd`
  lines `1..350`, 12 lessons `S1`–`S12`, 12 transfer items `T01`–`T12`,
  FK grade `6.29`), `check_companion_lock.py`
  (`PASS: 2 fresh, 0 stale, 0 missing`),
  `Rscript education/run_companion_labs.R` (`16/16` live R labs &
  refusal checks),
  `Rscript education/interactive_tutor.R --non-interactive` (`12/12`
  interactive R console tutor prompts), and
  `python3 education/verify_educational_companion.py` (`exit 0`).
- **Artifact Verification**: `python3 tools/verify-artifacts.py` passes
  all 10 simulation benchmark studies, oracle checks, and learning
  pages.
- **Documentation**: Fast, self-contained `@examples` for all 26
  exported functions, all lines formatted \< 85 characters. Built-in
  vignette (`vignettes/catmech-clinical-audit.Rmd`) builds cleanly.

### 2.1 Peer Review Refinements (v1.0.0 Release Candidate)

- **README Streamlining**: Consolidated redundancy in
  `## Package overview`, wrapped technical validation history
  (`Mixed recording patterns within sites`,
  `Marginal coefficients with contextual site effects`,
  `Earlier moment-model evidence`, `Legacy API`) in collapsible
  `<details>` blocks to prevent user scroll fatigue, and added an exact
  S3 diagnostic console output block for
  [`catmech_recording_audit()`](https://patrickiben.github.io/catmech/reference/catmech_recording_audit.md).
- **Academic Manuscript Discussion & Typesetting**: In both
  `paper/manuscript.Rmd` and `paper/paper.md`, explicitly framed the
  simulation-to-practice divergence (synthetic gross errors favoring
  mixture models vs. real-world subtle discrepancies favoring linear MI)
  as a key methodological insight that justifies the decision framework
  and empirical strategy comparison. Verified all 10 PDF pages visually
  (`paper/manuscript.pdf`) to ensure crisp LaTeX author headers,
  properly formatted itemized/enumerated lists, exact S3
  [`print.catmech_pooled_coxph()`](https://patrickiben.github.io/catmech/reference/print.catmech_pooled_coxph.md)
  output, and clean institutional BibTeX citations (`fda2003part11`,
  `ich1998e9`).
- **Multi-Endpoint Clinical Elevation**: Prominently featured
  `catmech_pool_coxph` (Lin–Wei sandwich standard errors, event-based
  Barnard–Rubin degrees of freedom $`\nu_{com} = d - p`$) and
  `catmech_pool_glm` (Huber–White–Liang–Zeger sandwich standard errors)
  in Section 3 and Table 1 alongside linear models.
- **CI / GitHub Actions Fix**: Resolved `pkgdown` deployment collision
  with existing `docs/` directory by configuring `_site/` target in
  `_pkgdown.yml` and `.github/workflows/pkgdown.yaml`. Both `pkgdown`
  and `R-CMD-check` pass with 100% green checkmarks (`✓`) across macOS,
  Ubuntu, and Windows.

------------------------------------------------------------------------

## 3. Key Architecture & File Map

    catmech/
    ├── DESCRIPTION               # Package metadata: version 1.0.1, email, ORCID, URLs, deps
    ├── NAMESPACE                 # Exports: 26 functions/generics, S3 methods, Rcpp dynlib
    ├── .Rbuildignore             # Ignores docs, validation, tools, pkgdown, paper, etc.
    ├── cran-comments.md          # CRAN submission cover comments
    ├── inst/
    │   └── CITATION              # Formal package bibentry citation
    ├── R/
    │   ├── analysis.R            # Downstream pooling (LM, GLM, Cox), tidy(), glance(), forest plots
    │   ├── audit-plan.R          # Empirical pilot-based audit sample size planning
    │   ├── audit-power.R         # Rough, unvalidated audit-size planning aid and plot() method
    │   ├── audit-trail.R         # SHA-256 provenance reports (Markdown, JSON, HTML)
    │   ├── contamination.R       # Bayesian contamination mixture model & recording audit
    │   ├── marginal-analysis.R   # Joint marginal population regression summaries
    │   ├── marginal-sampler.R    # Blocked Gibbs MCMC engine for joint marginal models
    │   ├── model.R               # Gaussian imputation model with category likelihoods
    │   ├── strategy-compare.R    # 4-way strategy comparison & comparative forest plot
    │   └── zzz.R                 # Imports, registration, and package hooks
    ├── src/
    │   ├── init.cpp              # R_registerRoutines & registration table
    │   ├── marginal.cpp          # Fast C++17 Gibbs sampler (RcppArmadillo)
    │   ├── Makevars / Makevars.win # C++17 flags & Armadillo includes
    ├── man/                      # 54 documented .Rd files (all examples wrapped < 85 chars)
    ├── vignettes/
    │   └── catmech-clinical-audit.Rmd # Comprehensive clinical audit vignette
    ├── docs/
    │   ├── case-study/           # CASE_STUDY.md, catmech-case-study.html, .pdf, fact_check.py
    │   ├── ASSESSMENT.md         # Release assessment & production readiness log
    │   └── ...                   # Method docs & interactive learning guides
    ├── validation/
    │   ├── VALIDATION.md         # Complete validation history
    │   ├── v1.0.0-VALIDATION.md  # Formal v1.0.0 release validation record
    │   └── ...                   # Frozen benchmark CSVs and synthesis reports
    ├── paper/
    │   ├── paper.md              # JOSS submission manuscript
    │   ├── paper.bib             # CrossRef-verified bibliography (25 entries, 0 flags)
    │   ├── manuscript.Rmd        # Academic LaTeX/PDF/HTML manuscript (JSS/SMMR)
    │   ├── manuscript.pdf        # Rendered academic PDF (15 pages, 0 overfull boxes)
    │   ├── manuscript.html       # Rendered academic HTML
    │   ├── manuscript.tex        # Rendered LaTeX source
    │   ├── verify_paper_numbers.py # Automated G2/G17/G19/G22 verifier (411 checks)
    │   └── VALIDATION_LEDGER_2026-11-06.md # 24-gate Pre-Submission Validation Harness ledger
    ├── education/                # Multimodal G14 R-Package Educational Companion
    │   ├── COMPANION.md / .pdf   # 30-unit source-locked companion (24 pages)
    │   ├── STUDY_GUIDE.md / .pdf # 12-lesson concise study guide (8 pages)
    │   ├── ONE_PAGER.md / .pdf   # 1-page clinical audit decision & boundary card
    │   ├── companion_lab.html    # Interactive HTML5 Companion Studio & 12-item Practice Lab
    │   ├── run_companion_labs.R  # 16 executable R package labs & 4 refusal/warning labs
    │   ├── interactive_tutor.R   # Interactive R console tutor (`catmech_tutor()`)
    │   ├── g14_companion_manifest.json # Schema-v2 MULTIMODAL G14 manifest
    │   └── verify_educational_companion.py # End-to-end Educational Companion verifier
    ├── _pkgdown.yml              # Pkgdown documentation website configuration
    └── .github/workflows/
        └── pkgdown.yaml          # GitHub Actions workflow for automated pkgdown build

------------------------------------------------------------------------

## 4. Summary of Recent Improvements (v1.0.0 Milestones)

1.  **Forest Plots & Generics**: Added
    [`plot.catmech_pooled_glm()`](https://patrickiben.github.io/catmech/reference/plot.catmech_pooled_glm.md),
    [`plot.catmech_pooled_coxph()`](https://patrickiben.github.io/catmech/reference/plot.catmech_pooled_coxph.md),
    [`plot.catmech_pooled_lm()`](https://patrickiben.github.io/catmech/reference/plot.catmech_pooled_lm.md),
    [`plot.catmech_strategy_comparison()`](https://patrickiben.github.io/catmech/reference/plot.catmech_strategy_comparison.md),
    [`tidy()`](https://patrickiben.github.io/catmech/reference/tidy.md),
    and
    [`glance()`](https://patrickiben.github.io/catmech/reference/glance.md).
2.  **CRAN Conformance**: Fixed maintainer email to
    `patrickiben@gmail.com`, added `@examples` to all 26 exports, added
    `cran-comments.md`, `inst/CITATION`, and updated `.Rbuildignore`.
3.  **Critical Bug Fix in
    [`catmech_audit_power()`](https://patrickiben.github.io/catmech/reference/catmech_audit_power.md)**:
    Corrected schema mismatch when supplied real
    [`catmech_audit_plan()`](https://patrickiben.github.io/catmech/reference/catmech_audit_plan.md)
    objects (`plan$k$approach` and `plan$pilot$records[1L]`), adjusted
    plot margins.
4.  **Robustness in
    [`catmech_compare_strategies()`](https://patrickiben.github.io/catmech/reference/catmech_compare_strategies.md)**:
    Supported single-predictor formulas (`outcome ~ value`), allowed
    un-audited missing values in naive analysis, and gracefully handled
    refusal edge cases.
5.  **Provenance & Diagnostics in
    [`catmech_audit_trail()`](https://patrickiben.github.io/catmech/reference/catmech_audit_trail.md)**:
    Corrected fallback version to `"1.0.0"`, linked MCMC iteration
    lookups from manifest/spec, formatted non-MCMC engines as
    `"Not Applicable"`.
6.  **Academic Manuscript Alignment**: Updated `paper/paper.md` and
    `paper/manuscript.Rmd` to use actual exported function names, author
    email, and 1,754 test assertions.

------------------------------------------------------------------------

## 5. Verification Commands

Run these from the repository root:

``` bash
# 1. Unit Tests
Rscript -e "testthat::test_local()"

# 2. Fact Check (118 claims against frozen benchmarks)
python3 docs/case-study/fact_check.py

# 3. Artifact Verification (all 10 historical studies)
python3 tools/verify-artifacts.py

# 4. CRAN Build & Check (macOS Apple Silicon with Homebrew gfortran)
printf "FLIBS = -L/opt/homebrew/lib/gcc/current -lgfortran -lquadmath\n" > /tmp/catmech_makevars
export R_MAKEVARS_USER=/tmp/catmech_makevars
_R_CHECK_CRAN_INCOMING_REMOTE_=false _R_CHECK_SYSTEM_CLOCK_=0 R CMD build .
_R_CHECK_CRAN_INCOMING_REMOTE_=false _R_CHECK_SYSTEM_CLOCK_=0 R CMD check --as-cran catmech_1.0.1.tar.gz
rm -rf catmech.Rcheck catmech_1.0.1.tar.gz /tmp/catmech_makevars

# 5. Render Academic Manuscript
Rscript -e "rmarkdown::render('paper/manuscript.Rmd', output_format = 'all', quiet = TRUE)"
```

------------------------------------------------------------------------

## 6. Suggested Next Steps

1.  **CRAN Submission**:
    - Run win-builder (R-devel) on 1.0.1 and update `cran-comments.md`,
      then submit `catmech_1.0.1.tar.gz` to the CRAN submission web
      form: `https://cran.r-project.org/submit.html` or via
      `devtools::submit_cran()`.
2.  **GitHub Release**:
    - Create a release tag `v1.0.1` on
      `https://github.com/patrickiben/catmech`.
3.  **Deploy Pkgdown Site**:
    - Enable GitHub Pages in repository settings pointing to `gh-pages`
      branch, or run
      [`pkgdown::build_site()`](https://pkgdown.r-lib.org/reference/build_site.html).
4.  **Journal Submission**:
    - Submit `paper/paper.md` to Journal of Open Source Software (JOSS)
      or submit `paper/manuscript.pdf` to a biostatistics journal.

------------------------------------------------------------------------

## 7. Ready-to-Paste Prompt for Starting a New Chat

Copy and paste the block below into the first prompt of your new chat:

``` markdown
I am continuing work on the `catmech` R package (version 1.0.1).

Repository path: my local clone of `patrickiben/catmech`
Git Remote: `https://github.com/patrickiben/catmech.git` (branch `main`)
Maintainer: Patrick Iben (`patrickiben@gmail.com`, ORCID: `0009-0005-2443-7973`)

The package is implemented and documented as release 1.0.1, which fixes three bugs a review of 1.0.0 found on 2026-11-07 (see `NEWS.md`); it has had no outside peer review:
- At 1.0.0, all 1,754 test expectations passed; after the review fixes, 1,812 pass with 0 failures and 0 warnings (`testthat::test_local()`).
- `R CMD check --as-cran` passes with 0 errors and 0 warnings.
- `python3 docs/case-study/fact_check.py` validates all 118 claims against frozen benchmarks (100% match, 0 broken links, 1-page PDF compliance).
- `python3 tools/verify-artifacts.py` passes all 10 historical benchmark studies.
- Full details, architecture, file map, and recent improvements are documented in `HANDOFF.md` at the repository root.

Please review `HANDOFF.md` and let me know how you can help me proceed with next steps (such as CRAN submission, GitHub release tagging, pkgdown site deployment, or paper submission).
```
