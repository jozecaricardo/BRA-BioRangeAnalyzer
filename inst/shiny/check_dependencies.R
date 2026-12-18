# ===========================================================================
# Dependency check and automatic installation for BioRangeAnalyzer
# ===========================================================================
# Sourced by global.R BEFORE any library() call, so that a missing package is
# installed instead of crashing the app with "there is no package called ...".
#
# Automatic installation can be turned off:
#   - in R:       options(bra.auto_install = FALSE)   (before starting the app)
#   - in a shell: BRA_NO_AUTOINSTALL=1 Rscript ...
# The app then stops with the list of missing packages and the command to
# install them.
#
# BioGeoBEARS (GitHub only) is NOT installed automatically; see global.R.
# ===========================================================================

# Required packages (base packages such as stats or parallel are not listed).
# Keep in sync with DESCRIPTION (Imports) and install_dependencies.R.
bra_required_packages <- function() {
  c(
    # Shiny and UI
    "shiny", "shinydashboard", "shinyjs", "shinyWidgets", "shinythemes",
    # Data manipulation
    "dplyr", "tidyr",
    # Visualisation
    "ggplot2", "plotly", "leaflet", "RColorBrewer", "viridis", "ggiraph",
    # Data tables
    "DT",
    # Phylogenetics
    "ape", "phangorn", "TreeSearch", "phytools",
    # Spatial analysis
    "sp", "sf", "raster", "terra", "geosphere",
    # Used in the range / MST / PAE-PCE steps
    "fossil", "dismo", "letsR", "spdep", "vegan",
    # GBIF / Darwin Core import and cleaning (Step 1)
    "rgbif", "CoordinateCleaner"
  )
}

# TRUE/FALSE for each package (system.file() is faster than installed.packages())
bra_pkg_installed <- function(pkgs) {
  nzchar(vapply(pkgs, function(p) system.file(package = p), character(1)))
}

bra_missing_packages <- function(pkgs = bra_required_packages()) {
  pkgs[!bra_pkg_installed(pkgs)]
}

# CRAN repository: the user's own option if it is valid, otherwise the
# cloud mirror (the default "@CRAN@" value is not a real URL).
bra_cran_repo <- function() {
  repos <- getOption("repos")
  cran <- if (is.null(repos)) NA_character_ else unname(repos["CRAN"])
  if (length(cran) != 1 || is.na(cran) || !nzchar(cran) || identical(cran, "@CRAN@")) {
    repos <- c(CRAN = "https://cloud.r-project.org")
  }
  repos
}

bra_auto_install_enabled <- function() {
  if (nzchar(Sys.getenv("BRA_NO_AUTOINSTALL"))) {
    return(FALSE)
  }
  isTRUE(getOption("bra.auto_install", TRUE))
}

# Install packages one by one so that one failure does not stop the others.
# Returns list(installed = <character>, failed = <character>, messages = <character>)
# Library used for installs: the first writable .libPaths() entry, otherwise
# the user library (R_LIBS_USER), created if needed (the system library is
# often not writable for a normal user).
bra_install_lib <- function() {
  libs <- .libPaths()
  writable <- libs[file.access(libs, 2) == 0]
  if (length(writable) > 0) {
    return(writable[1])
  }
  user_lib <- Sys.getenv("R_LIBS_USER")
  if (nzchar(user_lib)) {
    dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
    if (dir.exists(user_lib)) {
      .libPaths(c(user_lib, .libPaths()))
      return(user_lib)
    }
  }
  NULL
}

bra_install_packages <- function(pkgs, repos = bra_cran_repo()) {
  installed <- character(0)
  failed <- character(0)
  messages <- character(0)
  lib <- bra_install_lib()
  if (is.null(lib)) {
    message("[BRA] No writable R library found; using the default library.")
  }
  for (pkg in pkgs) {
    message(sprintf("[BRA] Installing '%s' (this can take a few minutes) ...", pkg))
    msg <- tryCatch({
      utils::install.packages(pkg, lib = lib, repos = repos, dependencies = TRUE, quiet = FALSE)
      NULL
    }, error = function(e) conditionMessage(e), warning = function(w) conditionMessage(w))
    if (bra_pkg_installed(pkg)) {
      installed <- c(installed, pkg)
      message(sprintf("[BRA] '%s' installed.", pkg))
    } else {
      failed <- c(failed, pkg)
      messages <- c(messages, sprintf("%s: %s", pkg,
                                      if (is.null(msg)) "installation failed (see console)" else msg))
      message(sprintf("[BRA] Could not install '%s'.", pkg))
    }
  }
  list(installed = installed, failed = failed, messages = messages)
}

# Check all required packages and install the missing ones when allowed.
# Result: list(ok, missing_before, installed_now, failed, missing_after,
#              auto, skipped, messages)
bra_ensure_dependencies <- function(pkgs = bra_required_packages(),
                                    auto = bra_auto_install_enabled(),
                                    repos = bra_cran_repo()) {
  missing <- bra_missing_packages(pkgs)
  res <- list(ok = TRUE, missing_before = missing, installed_now = character(0),
              failed = character(0), missing_after = character(0),
              auto = auto, skipped = FALSE, messages = character(0))
  if (length(missing) == 0) {
    return(res)
  }
  message("[BRA] Missing R packages: ", paste(missing, collapse = ", "))
  if (!auto) {
    res$skipped <- TRUE
    res$ok <- FALSE
    res$missing_after <- missing
    return(res)
  }
  inst <- bra_install_packages(missing, repos = repos)
  res$installed_now <- inst$installed
  res$failed <- inst$failed
  res$messages <- inst$messages
  res$missing_after <- bra_missing_packages(pkgs)
  res$ok <- length(res$missing_after) == 0
  res
}

# Human-readable install command for the missing packages
bra_install_hint <- function(pkgs) {
  sprintf('install.packages(c(%s), repos = "https://cloud.r-project.org")',
          paste(sprintf('"%s"', pkgs), collapse = ", "))
}

# --- Backwards compatibility with the previous API -------------------------
# check_and_install_dependencies() only checks (it never installed anything);
# install_missing_dependencies() is kept as a wrapper around the installer.
check_and_install_dependencies <- function() {
  missing <- bra_missing_packages()
  if (length(missing) == 0) {
    return(list(all_installed = TRUE, missing_packages = NULL,
                message = "All dependencies are installed."))
  }
  list(all_installed = FALSE, missing_packages = missing,
       message = paste("Missing packages:", paste(missing, collapse = ", ")))
}

install_missing_dependencies <- function(packages, repos = bra_cran_repo()) {
  if (length(packages) == 0) {
    return(TRUE)
  }
  res <- bra_install_packages(packages, repos = repos)
  length(res$failed) == 0
}
