# Darwin Core / GBIF occurrence import helpers (app-only; sourced by global.R).
#
# Flow: read a GBIF download (.zip with occurrence.txt, or a Darwin Core
# CSV/TXT/TSV) -> optional cleaning steps -> table with spp, long, lat and
# extra columns, ready for the normal Step 1 flow.
# The cleaning steps follow the practice PRATICA1_2 (biogeografiaAULAS):
#   1) sentence case for taxon names            5) basisOfRecord filter
#   2) GBIF backbone name validation            6) minimum year
#   3) spelling suggestions                     7) taxon rank filter
#   4) records without coordinates              8) marine (invert land/sea)
# All functions are plain R; names start with gbif_ to avoid clashes.

# Default lists taken from the practice (typo "LIVING_SPECIMEN MACHINE_OBSERVATION" fixed)
GBIF_BASIS_DEFAULT <- c("HUMAN_OBSERVATION", "OBSERVATION", "PRESERVED_SPECIMEN",
                        "MATERIAL_SAMPLE", "LIVING_SPECIMEN", "MACHINE_OBSERVATION")
GBIF_RANK_DEFAULT <- "SPECIES"
GBIF_CC_TESTS_DEFAULT <- c("equal", "zeros", "validity", "seas")
GBIF_CC_TESTS_OPTIONAL <- c("gbif", "institutions", "capitals", "centroids", "outliers")
GBIF_EXTRA_DEFAULT <- c("genus", "family", "order", "countryCode", "basisOfRecord", "year", "gbifID")
GBIF_MAX_MAP_POINTS <- 20000

# Sentence case: first letter upper, all the rest lower ("homo SAPIENS" -> "Homo sapiens")
gbif_sentence_case <- function(x) {
  x <- trimws(as.character(x))
  out <- paste0(toupper(substring(x, 1, 1)), tolower(substring(x, 2)))
  out[is.na(x) | !nzchar(x)] <- NA_character_
  out
}

# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------

gbif_detect_delimiter <- function(path) {
  line <- tryCatch(readLines(path, n = 2, warn = FALSE), error = function(e) character(0))
  if (length(line) == 0) {
    return("\t")
  }
  head <- line[1]
  n_tab <- lengths(regmatches(head, gregexpr("\t", head, fixed = TRUE)))
  n_comma <- lengths(regmatches(head, gregexpr(",", head, fixed = TRUE)))
  n_semi <- lengths(regmatches(head, gregexpr(";", head, fixed = TRUE)))
  if (n_tab >= n_comma && n_tab >= n_semi) "\t" else if (n_comma >= n_semi) "," else ";"
}

gbif_read_table <- function(path) {
  sep <- gbif_detect_delimiter(path)
  # Only comma-separated files may use quotes around fields (GBIF .txt uses tabs)
  df <- utils::read.delim(path, header = TRUE, sep = sep, stringsAsFactors = FALSE,
                          quote = if (sep == ",") "\"" else "",
                          comment.char = "", check.names = FALSE,
                          colClasses = "character", fill = TRUE, na.strings = c("", "NA"),
                          encoding = "UTF-8")
  names(df) <- trimws(names(df))
  # Numeric columns that the cleaning steps need
  for (col in c("decimalLatitude", "decimalLongitude", "year", "individualCount",
                "coordinateUncertaintyInMeters")) {
    if (col %in% names(df)) {
      df[[col]] <- suppressWarnings(as.numeric(trimws(df[[col]])))
    }
  }
  df
}

# Returns list(data, info): info holds file name, rows, delimiter, citation, doi
gbif_read_occurrences <- function(path, name = NULL) {
  if (is.null(name)) name <- basename(path)
  ext <- tolower(tools::file_ext(name))
  info <- list(file = name, citation = NULL, doi = NULL, zip = FALSE)

  if (ext == "zip") {
    info$zip <- TRUE
    members <- tryCatch(utils::unzip(path, list = TRUE), error = function(e) NULL)
    if (is.null(members) || nrow(members) == 0) {
      stop("The ZIP file is empty or cannot be read.")
    }
    files <- members$Name[grepl("\\.(txt|csv)$", members$Name, ignore.case = TRUE)]
    occ <- files[grepl("occurrence", files, ignore.case = TRUE)]
    if (length(occ) == 0) {
      occ <- files[!grepl("verbatim|multimedia|citation|rightsholder", files, ignore.case = TRUE)]
    }
    if (length(occ) == 0) {
      stop("No occurrence.txt / occurrence.csv found inside the ZIP. ",
           "Is this a GBIF download?")
    }
    zip_path <- path
    out_dir <- tempfile("gbif_dl_")
    dir.create(out_dir)
    utils::unzip(zip_path, files = occ[1], exdir = out_dir, junkpaths = TRUE)
    path <- file.path(out_dir, basename(occ[1]))

    # Citation and DOI (optional; shown for reproducibility)
    if ("citation.txt" %in% members$Name) {
      utils::unzip(zip_path, files = "citation.txt", exdir = out_dir, junkpaths = TRUE)
      cit_path <- file.path(out_dir, "citation.txt")
      if (file.exists(cit_path)) {
        info$citation <- paste(trimws(readLines(cit_path, warn = FALSE)), collapse = "\n")
      }
    }
    if ("meta.xml" %in% members$Name) {
      utils::unzip(zip_path, files = "meta.xml", exdir = out_dir, junkpaths = TRUE)
      meta_path <- file.path(out_dir, "meta.xml")
      if (file.exists(meta_path)) {
        meta <- paste(readLines(meta_path, warn = FALSE), collapse = " ")
        doi <- regmatches(meta, regexpr("10\\.[0-9]{4,9}/[^<\" ]+", meta))
        if (length(doi) == 1) info$doi <- doi
      }
    }
  } else if (!ext %in% c("csv", "txt", "tsv", "tab", "dat")) {
    stop("Unsupported file type '", ext, "'. Use a GBIF .zip download or a Darwin Core CSV/TXT.")
  }

  data <- gbif_read_table(path)
  if (nrow(data) == 0 || ncol(data) < 2) {
    stop("The file has no data rows or cannot be parsed as a table with a header.")
  }
  info$rows <- nrow(data)
  info$cols <- ncol(data)
  list(data = data, info = info)
}

# Darwin Core column names used by the cleaning steps (first match wins)
gbif_detect_columns <- function(nm) {
  find <- function(cands) {
    hit <- cands[tolower(cands) %in% tolower(nm)]
    if (length(hit) == 0) NULL else hit[1]
  }
  list(
    species = find(c("species", "scientificName", "acceptedScientificName")),
    lon = find(c("decimalLongitude", "decimal_longitude", "longitude", "long")),
    lat = find(c("decimalLatitude", "decimal_latitude", "latitude", "lat")),
    genus = find("genus"),
    family = find("family"),
    order = find("order"),
    rank = find("taxonRank"),
    basis = find("basisOfRecord"),
    year = find("year"),
    country = find("countryCode")
  )
}

gbif_require_columns <- function(cols) {
  need <- list(species = "species", lon = "decimalLongitude", lat = "decimalLatitude")
  miss <- names(need)[vapply(names(need), function(k) is.null(cols[[k]]), logical(1))]
  if (length(miss) > 0) {
    stop("This file does not look like a GBIF / Darwin Core download. Missing column(s): ",
         paste(miss, collapse = ", "),
         " (expected 'species', 'decimalLongitude' and 'decimalLatitude').")
  }
  invisible(TRUE)
}

# Choices for the basisOfRecord / taxonRank check boxes
gbif_value_choices <- function(data, col, default = NULL) {
  if (is.null(col) || !col %in% names(data)) return(list(values = NULL, selected = NULL))
  vals <- sort(unique(as.character(data[[col]])))
  vals <- vals[!is.na(vals) & nzchar(vals)]
  has_na <- any(is.na(data[[col]]) | !nzchar(as.character(data[[col]])))
  values <- vals
  selected <- if (is.null(default)) vals else intersect(default, vals)
  if (has_na) {
    values <- c(values, "__NA__")
    selected <- c(selected, "__NA__")
  }
  list(values = values, selected = selected, has_na = has_na)
}

# ---------------------------------------------------------------------------
# 1) Taxon names
# ---------------------------------------------------------------------------

# Issues in a name: non-alphabetic characters, wrong number of words
gbif_name_format_issue <- function(name, kind = c("species", "genus")) {
  kind <- match.arg(kind)
  if (is.na(name) || !nzchar(name)) return("missing name")
  if (grepl("[^a-zA-Z ]", name)) return("non-alphabetic characters")
  words <- lengths(strsplit(name, " +"))
  expected <- if (kind == "genus") 1L else 2L
  if (words != expected) {
    return(sprintf("%d word(s) instead of %d", words, expected))
  }
  NA_character_
}

gbif_clean_taxon_names <- function(data, col, do_case = TRUE, remove_irregular = TRUE,
                                   genus_col = NULL) {
  issues <- data.frame(name = character(0), n_records = integer(0),
                       issue = character(0), stringsAsFactors = FALSE)
  if (do_case) {
    data[[col]] <- gbif_sentence_case(data[[col]])
    if (!is.null(genus_col) && genus_col %in% names(data)) {
      data[[genus_col]] <- gbif_sentence_case(data[[genus_col]])
    }
  }
  irr <- vapply(data[[col]], gbif_name_format_issue, character(1), kind = "species")
  if (any(!is.na(irr))) {
    ok_rows <- !is.na(irr)
    if (any(ok_rows)) {
      bad_names <- as.character(data[[col]][ok_rows])
      bad_names[is.na(bad_names)] <- "<missing>"
      tab <- table(bad_names, irr[ok_rows])
      issues <- data.frame(name = rep(rownames(tab), times = ncol(tab)),
                           issue = rep(colnames(tab), each = nrow(tab)),
                           n_records = as.integer(as.vector(tab)),
                           stringsAsFactors = FALSE)
      issues <- issues[issues$n_records > 0, , drop = FALSE]
    }
    if (nrow(issues) > 0) {
      issues <- issues[order(-issues$n_records, issues$name), , drop = FALSE]
      rownames(issues) <- NULL
    }
  }
  irregular_rows <- if (remove_irregular) which(!is.na(irr)) else integer(0)
  list(data = data, issues = issues, irregular_rows = irregular_rows)
}

# ---------------------------------------------------------------------------
# 2) GBIF backbone validation (online; needs rgbif)
# ---------------------------------------------------------------------------

# Returns list(table = one row per unique name, error = message or NULL)
gbif_backbone_match <- function(names, chunk = 500) {
  uniq <- unique(names[!is.na(names) & nzchar(names)])
  if (length(uniq) == 0) return(list(table = NULL, error = NULL))
  if (!requireNamespace("rgbif", quietly = TRUE)) {
    return(list(table = NULL, error = "Package 'rgbif' is not installed."))
  }
  res <- list()
  for (i in seq(1, length(uniq), by = chunk)) {
    part <- uniq[i:min(i + chunk - 1, length(uniq))]
    ans <- tryCatch(
      rgbif::name_backbone_checklist(part, verbose = TRUE),
      error = function(e) e
    )
    if (inherits(ans, "error")) {
      return(list(table = NULL, error = conditionMessage(ans)))
    }
    ans <- as.data.frame(ans)  # tibble -> plain data.frame
    if ("is_alternative" %in% names(ans)) {
      ans <- ans[!ans$is_alternative %in% TRUE, , drop = FALSE]
    }
    res[[length(res) + 1]] <- ans
  }
  tab <- do.call(rbind, res)
  rownames(tab) <- NULL
  keep_cols <- intersect(c("verbatim_name", "usageKey", "scientificName", "canonicalName",
                           "rank", "status", "confidence", "matchType", "acceptedUsageKey",
                           "acceptedScientificName", "species", "genus", "family", "order"),
                         names(tab))
  tab <- tab[, keep_cols, drop = FALSE]
  tab <- tab[!duplicated(tab$verbatim_name), , drop = FALSE]
  rownames(tab) <- NULL
  list(table = tab, error = NULL)
}

# Canonical binomial without authorship ("Uncia uncia (Schreber, 1775)" -> "Uncia uncia")
gbif_canonical_name <- function(x) {
  x <- sub("\\s*\\([^)]*\\)\\s*$", "", as.character(x))
  x <- sub("\\s+[A-Z][a-z.]+(\\s+[A-Z][a-z.]+)?\\s*$", "", x)  # drop author "Stal, 1860" / "Banks, 1907"
  trimws(x)
}

# Names not found in the GBIF backbone
gbif_invalid_names <- function(names, backbone) {
  if (is.null(backbone)) return(data.frame(name = character(0), n_records = integer(0)))
  nm <- unique(names[!is.na(names) & nzchar(names)])
  mt <- backbone$matchType[match(nm, backbone$verbatim_name)]
  bad <- nm[is.na(mt) | mt == "NONE"]
  if (length(bad) == 0) return(data.frame(name = character(0), n_records = integer(0)))
  cnt <- table(names)[bad]
  out <- data.frame(name = bad, n_records = as.integer(cnt), stringsAsFactors = FALSE)
  out[order(-out$n_records, out$name), , drop = FALSE]
}

# Replace synonyms by the accepted name (backbone verbose output)
gbif_replace_synonyms <- function(data, col, backbone) {
  if (is.null(backbone)) return(list(data = data, replaced = data.frame(name = character(0),
                                                                        n_records = integer(0))))
  syn <- backbone[backbone$status %in% "SYNONYM" &
                    !is.na(backbone$canonicalName) & nzchar(backbone$canonicalName), , drop = FALSE]
  if (nrow(syn) == 0) return(list(data = data, replaced = data.frame(name = character(0),
                                                                     n_records = integer(0))))
  idx <- match(data[[col]], syn$verbatim_name)
  hit <- which(!is.na(idx))
  if (length(hit) == 0) return(list(data = data, replaced = data.frame(name = character(0),
                                                                      n_records = integer(0))))
  if (!"species_original" %in% names(data)) data$species_original <- data[[col]]
  data[[col]][hit] <- syn$canonicalName[idx[hit]]
  cnt <- table(syn$verbatim_name[idx[hit]])
  replaced <- data.frame(name = names(cnt), new_name = syn$canonicalName[match(names(cnt), syn$verbatim_name)],
                         n_records = as.integer(cnt), stringsAsFactors = FALSE)
  rownames(replaced) <- NULL
  list(data = data, replaced = replaced)
}

# ---------------------------------------------------------------------------
# 3) Spelling suggestions (edit distance inside the same genus)
# ---------------------------------------------------------------------------

gbif_spelling_issues <- function(data, col, max_dist = 2, backbone = NULL) {
  names_all <- data[[col]]
  nm <- unique(names_all[!is.na(names_all) & nzchar(names_all)])
  if (length(nm) < 2) return(NULL)
  genus <- sub("\\s.*$", "", nm)
  cnt <- table(names_all)[nm]
  valid <- if (!is.null(backbone)) {
    !is.na(backbone$matchType[match(nm, backbone$verbatim_name)]) &
      backbone$matchType[match(nm, backbone$verbatim_name)] %in% c("EXACT", "VARIANT")
  } else rep(FALSE, length(nm))
  out <- list()
  for (g in unique(genus)) {
    idx <- which(genus == g)
    if (length(idx) < 2) next
    d <- utils::adist(nm[idx], nm[idx], ignore.case = TRUE)
    for (a in idx) {
      cand <- idx[idx != a]
      dd <- d[match(a, idx), match(cand, idx)]
      dd[dd == 0 | dd > max_dist] <- NA
      if (all(is.na(dd))) next
      cand <- cand[!is.na(dd)]
      # Prefer a backbone-valid name, then the most frequent one
      ord <- order(!valid[cand], -as.integer(cnt[cand]))
      cand <- cand[ord]
      out[[length(out) + 1]] <- data.frame(
        name = nm[a], n_records = as.integer(cnt[a]),
        suggestion = nm[cand[1]], suggestion_n = as.integer(cnt[cand[1]]),
        distance = as.integer(utils::adist(nm[a], nm[cand[1]], ignore.case = TRUE)),
        suggestion_in_backbone = isTRUE(valid[cand[1]]),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(out) == 0) return(NULL)
  res <- do.call(rbind, out)
  res[order(res$name), , drop = FALSE]
}

gbif_apply_spelling <- function(data, col, spelling) {
  if (is.null(spelling) || nrow(spelling) == 0) return(list(data = data, n = 0L))
  idx <- match(data[[col]], spelling$name)
  hit <- which(!is.na(idx))
  if (length(hit) == 0) return(list(data = data, n = 0L))
  if (!"species_original" %in% names(data)) data$species_original <- data[[col]]
  data[[col]][hit] <- spelling$suggestion[idx[hit]]
  list(data = data, n = length(hit))
}

# ---------------------------------------------------------------------------
# 4-7) Row filters. Each *_keep() returns a logical vector over the input rows.
# ---------------------------------------------------------------------------

gbif_coord_keep <- function(data, lon, lat) {
  x <- data[[lon]]
  y <- data[[lat]]
  !is.na(x) & !is.na(y) & is.finite(x) & is.finite(y) &
    x >= -180 & x <= 180 & y >= -90 & y <= 90
}

gbif_basis_keep <- function(data, col, keep_values, keep_na = TRUE) {
  if (is.null(col) || !col %in% names(data)) return(rep(TRUE, nrow(data)))
  v <- as.character(data[[col]])
  is_na <- is.na(v) | !nzchar(v)
  (v %in% keep_values | (is_na & keep_na))
}

# Keeps records with year > min_year (like the practice: year > 1945)
gbif_year_keep <- function(data, col, min_year, keep_na = FALSE) {
  if (is.null(col) || !col %in% names(data)) return(rep(TRUE, nrow(data)))
  y <- suppressWarnings(as.numeric(data[[col]]))
  (!is.na(y) & y > min_year) | (is.na(y) & keep_na)
}

gbif_rank_keep <- function(data, col, ranks, keep_na = TRUE) {
  if (is.null(col) || !col %in% names(data)) return(rep(TRUE, nrow(data)))
  v <- as.character(data[[col]])
  (v %in% ranks) | ((is.na(v) | !nzchar(v)) & keep_na)
}

# ---------------------------------------------------------------------------
# 8) CoordinateCleaner
# ---------------------------------------------------------------------------

# Returns list(keep, flags, error). With marine = TRUE the sea test is inverted
# (ocean records pass, land/island records fail) and .summary is recomputed.
gbif_coordinatecleaner <- function(data, lon, lat, spp, tests, marine = FALSE,
                                   verbose = FALSE) {
  if (!requireNamespace("CoordinateCleaner", quietly = TRUE)) {
    return(list(keep = NULL, flags = NULL, error = "Package 'CoordinateCleaner' is not installed."))
  }
  if (nrow(data) == 0) return(list(keep = logical(0), flags = NULL, error = NULL))
  x <- data.frame(
    species = as.character(data[[spp]]),
    lon = as.numeric(data[[lon]]),
    lat = as.numeric(data[[lat]]),
    stringsAsFactors = FALSE
  )
  fl <- tryCatch(
    CoordinateCleaner::clean_coordinates(x, lon = "lon", lat = "lat", species = "species",
                                         tests = tests, verbose = verbose),
    error = function(e) e
  )
  if (inherits(fl, "error")) {
    return(list(keep = NULL, flags = NULL, error = conditionMessage(fl)))
  }
  test_cols <- setdiff(grep("^\\.", names(fl), value = TRUE), ".summary")
  ok <- rep(TRUE, nrow(fl))
  for (col in test_cols) {
    if (col == ".sea") {
      ok <- ok & (if (marine) !fl$.sea else fl$.sea)
    } else {
      ok <- ok & fl[[col]]
    }
  }
  list(keep = ok, flags = fl, error = NULL)
}

# ---------------------------------------------------------------------------
# Conversion to the app table
# ---------------------------------------------------------------------------

gbif_to_app <- function(data, cols, extra_cols = character(0)) {
  out <- data.frame(spp = as.character(data[[cols$species]]),
                    long = as.numeric(data[[cols$lon]]),
                    lat = as.numeric(data[[cols$lat]]),
                    stringsAsFactors = FALSE)
  extra_cols <- setdiff(extra_cols, c(cols$species, cols$lon, cols$lat))
  extra_cols <- extra_cols[extra_cols %in% names(data)]
  if (length(extra_cols) > 0) {
    extra <- data[, extra_cols, drop = FALSE]
    names(extra) <- tolower(names(extra))
    out <- cbind(out, extra)
  }
  out
}

# ---------------------------------------------------------------------------
# Orchestrator
# ---------------------------------------------------------------------------

# opts: list(
#   name_case, remove_irregular, genus_col,
#   check_backbone, replace_synonyms, remove_unmatched,
#   check_spelling, apply_spelling, max_dist,
#   remove_no_coords,
#   filter_basis, basis_keep, basis_keep_na,
#   filter_year, min_year, year_keep_na,
#   filter_rank, ranks, rank_keep_na,
#   cc_tests, marine,
#   extra_cols)
# progress: optional function(i, n, detail) called after each step
gbif_run_cleaning <- function(data, cols, opts, progress = NULL) {
  n_steps <- 8
  st <- new.env(parent = emptyenv())
  st$log_rows <- list()
  st$keep <- rep(TRUE, nrow(data))
  st$reason <- rep(NA_character_, nrow(data))
  st$step_i <- 0
  st$n0 <- nrow(data)

  tick <- function(detail) {
    st$step_i <- st$step_i + 1
    if (is.function(progress)) progress(st$step_i, n_steps, detail)
  }
  add_log <- function(label) {
    st$log_rows[[length(st$log_rows) + 1]] <- data.frame(
      step = label, removed = 0L, remaining = sum(st$keep), stringsAsFactors = FALSE)
  }
  kept_idx <- function() which(st$keep)
  current <- function() data[st$keep, , drop = FALSE]
  set_keep <- function(newk, label) {
    idx <- kept_idx()
    if (length(idx) != length(newk)) {
      stop("Internal length mismatch while applying step: ", label)
    }
    before <- sum(st$keep)
    st$reason[idx[!newk]] <- label
    st$keep[idx] <- newk
    st$log_rows[[length(st$log_rows) + 1]] <- data.frame(
      step = label, removed = before - sum(st$keep), remaining = sum(st$keep),
      stringsAsFactors = FALSE)
  }

  out <- list(log = NULL, issues = NULL, spelling = NULL, invalid = NULL,
              synonyms = NULL, replaced_spelling = 0L, backbone = NULL,
              backbone_error = NULL, cc_flags = NULL, n_initial = st$n0)

  # 7) Taxon rank (first, so that supra-specific names are not flagged as "irregular")
  if (isTRUE(opts$filter_rank) && !is.null(cols$rank)) {
    d <- current()
    set_keep(gbif_rank_keep(d, cols$rank, opts$ranks, isTRUE(opts$rank_keep_na)),
             "7. Taxon rank filter")
  } else {
    add_log("7. Taxon rank filter")
  }
  tick("Taxon rank")

  # 1) Sentence case + irregular names
  if (isTRUE(opts$name_case) || isTRUE(opts$remove_irregular)) {
    d <- current()
    cn <- gbif_clean_taxon_names(d, cols$species, isTRUE(opts$name_case),
                                 isTRUE(opts$remove_irregular), cols$genus)
    out$issues <- cn$issues
    idx <- kept_idx()
    data[[cols$species]][idx] <- cn$data[[cols$species]]
    if (!is.null(cols$genus) && cols$genus %in% names(data)) {
      data[[cols$genus]][idx] <- cn$data[[cols$genus]]
    }
    bad <- rep(FALSE, length(idx))
    bad[cn$irregular_rows] <- TRUE
    set_keep(!bad, "1. Taxon name format")
  } else {
    add_log("1. Taxon name format")
  }
  tick("Taxon names")

  # 2) Backbone validation and synonyms
  need_backbone <- isTRUE(opts$check_backbone) || isTRUE(opts$replace_synonyms) || isTRUE(opts$check_spelling)
  if (need_backbone) {
    bb <- gbif_backbone_match(data[[cols$species]][st$keep])
    out$backbone <- bb$table
    out$backbone_error <- bb$error
  }
  if (isTRUE(opts$check_backbone) || isTRUE(opts$remove_unmatched)) {
    if (!is.null(out$backbone_error)) {
      add_log(paste0("2. GBIF backbone check skipped (", out$backbone_error, ")"))
    } else {
      out$invalid <- gbif_invalid_names(data[[cols$species]][st$keep], out$backbone)
      if (isTRUE(opts$remove_unmatched) && nrow(out$invalid) > 0) {
        d <- current()
        set_keep(!(as.character(d[[cols$species]]) %in% out$invalid$name),
                 "2. Name not in GBIF backbone")
      } else {
        add_log(paste0("2. GBIF backbone: ", nrow(out$invalid), " name(s) not found"))
      }
    }
  } else {
    add_log("2. GBIF backbone check")
  }
  tick("GBIF backbone")

  if (isTRUE(opts$replace_synonyms)) {
    d <- current()
    rs <- gbif_replace_synonyms(d, cols$species, out$backbone)
    out$synonyms <- rs$replaced
    idx <- kept_idx()
    data[[cols$species]][idx] <- rs$data[[cols$species]]
    if ("species_original" %in% names(rs$data)) {
      if (!"species_original" %in% names(data)) data$species_original <- NA_character_
      data$species_original[idx] <- rs$data$species_original
    }
    add_log(paste0("2b. Synonyms replaced: ", sum(rs$replaced$n_records)))
  } else {
    add_log("2b. Synonyms replaced")
  }

  # 3) Spelling suggestions
  if (isTRUE(opts$check_spelling)) {
    d <- current()
    sp <- gbif_spelling_issues(d, cols$species, opts$max_dist %||% 2, out$backbone)
    out$spelling <- sp
    if (isTRUE(opts$apply_spelling) && !is.null(sp) && nrow(sp) > 0) {
      as <- gbif_apply_spelling(d, cols$species, sp)
      out$replaced_spelling <- as$n
      idx <- kept_idx()
      data[[cols$species]][idx] <- as$data[[cols$species]]
      if ("species_original" %in% names(as$data)) {
        if (!"species_original" %in% names(data)) data$species_original <- NA_character_
        changed <- !is.na(as$data$species_original)
        data$species_original[idx[changed]] <- as$data$species_original[changed]
      }
    }
    add_log(paste0("3. Spelling check: ", if (is.null(sp)) 0 else nrow(sp),
                   " name(s) with a suggestion; ",
                   if (isTRUE(opts$apply_spelling)) out$replaced_spelling else 0,
                   " record(s) changed"))
  } else {
    add_log("3. Spelling check")
  }
  tick("Spelling")

  # 4) Records without coordinates
  if (isTRUE(opts$remove_no_coords)) {
    set_keep(gbif_coord_keep(current(), cols$lon, cols$lat), "4. No coordinates")
  } else {
    add_log("4. No coordinates")
  }
  tick("Coordinates")

  # 5) basisOfRecord
  if (isTRUE(opts$filter_basis) && !is.null(cols$basis)) {
    set_keep(gbif_basis_keep(current(), cols$basis, opts$basis_keep, isTRUE(opts$basis_keep_na)),
             "5. Unsuitable basisOfRecord")
  } else {
    add_log("5. Unsuitable basisOfRecord")
  }
  tick("basisOfRecord")

  # 6) Minimum year
  if (isTRUE(opts$filter_year) && !is.null(cols$year)) {
    set_keep(gbif_year_keep(current(), cols$year, opts$min_year, isTRUE(opts$year_keep_na)),
             sprintf("6. Year not after %s", opts$min_year))
  } else {
    add_log("6. Minimum year")
  }
  tick("Year")

  # 8) CoordinateCleaner
  cc_tests <- intersect(opts$cc_tests, c("equal", "zeros", "validity", "seas", GBIF_CC_TESTS_OPTIONAL))
  if (length(cc_tests) > 0) {
    d <- current()
    cc <- gbif_coordinatecleaner(d, cols$lon, cols$lat, cols$species, cc_tests,
                                 isTRUE(opts$marine), verbose = FALSE)
    if (!is.null(cc$error)) {
      add_log(paste0("8. CoordinateCleaner skipped (", cc$error, ")"))
    } else {
      out$cc_flags <- cc$flags
      label <- paste0("8. CoordinateCleaner (", paste(cc_tests, collapse = "/"),
                      if (isTRUE(opts$marine)) ", marine" else "", ")")
      set_keep(cc$keep, label)
    }
  } else {
    add_log("8. CoordinateCleaner")
  }
  tick("CoordinateCleaner")

  out$log <- do.call(rbind, st$log_rows)
  out$data <- data[st$keep, , drop = FALSE]
  out$removed <- data[!st$keep, , drop = FALSE]
  out$removed$removal_step <- st$reason[!st$keep]
  out$app_data <- gbif_to_app(out$data, cols, opts$extra_cols %||% character(0))
  out$n_final <- nrow(out$app_data)
  out
}
