# NDM/VNDM .xyd writer (syntax of VNDM-NDM, June 2025 release)
#
# NOTE: this file is duplicated in inst/shiny/all_functions.R (the Shiny app
# sources that copy so the functions are available in any run mode).
# Keep both copies in sync.
#
# Functions: build_ndm_xyd() (main writer), build_ndm_groups(),
# parse_ndm_custom_groups(), ndm_map_lines_from_sf() and small helpers.

# ---------------------------------------------------------------------------
# NDM/VNDM .xyd writer (syntax of VNDM-NDM, June 2025 release)
#
# File layout (order matters):
#   [header commands] spp n / xydata / sp i [ name ] / "x,y" pairs /
#   groups ( { ... } [name] lines, ended by ";") / map ( "line x,y x,y ..." lines)
#
# Notes on the VNDM parser (vndm.c):
#   - default reading of a coordinate pair is "latitude,longitude"; the command
#     "longlat" switches to longitude first;
#   - default y sign expects positive = south (y is read as -latitude) for both
#     data and map lines; we write latitude as is (south negative) and never use
#     "ynegative" (with it VNDM draws points and outline upside down);
#   - "gridy" is the NORTH edge of the grid (top row on screen); the user gives
#     the southern origin (south-west corner), so the north edge is written;
#   - pairs must be comma-separated unless "nocommas" is given;
#   - species are numbered from 0; group members are species numbers;
#   - the number declared in "spp n" must be at least the number of species plus
#     the number of groups defined;
#   - at most N - 2 groups for N species; each group needs at least 2 species;
#   - at most 300 map lines and 5000 points per line.
# ---------------------------------------------------------------------------

ndm_num <- function(x, digits = 6) {
  formatC(as.numeric(x), format = "f", digits = digits)
}

# Remove characters that would break the [ name ] and { ... } [ name ] syntax
ndm_clean_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[][{};,]", "", x)
  x <- gsub("[[:space:]]+", "_", trimws(x))
  x <- substr(x, 1, 40)
  x[!nzchar(x)] <- "unnamed"
  x
}

# Latitude of the northern grid edge: the user gives the south-west origin
# (lower-left corner), VNDM needs the top (north) edge in "gridy". The number of
# rows is derived from the data (or from grid$y_max, if given).
ndm_grid_north_y <- function(grid, lats) {
  if (is.null(grid) || !identical(grid$mode, "origin")) {
    return(NULL)
  }
  vals <- suppressWarnings(as.numeric(c(grid$y0, grid$cell_y)))
  if (length(vals) != 2 || any(!is.finite(vals)) || vals[2] <= 0) {
    return(NULL)  # invalid input: ndm_grid_lines() reports the error
  }
  lats <- lats[is.finite(lats)]
  # grid$y_max (optional): northern edge of the grid when the grid covers more
  # than the points (e.g. the Step 5 grid, which spans the study area outline)
  top <- suppressWarnings(as.numeric(grid$y_max))
  if (length(top) != 1 || !is.finite(top) || top < vals[1]) {
    if (length(lats) == 0) {
      return(NULL)
    }
    top <- max(lats)
  }
  n_rows <- max(1, ceiling((top - vals[1]) / vals[2] - 1e-9))
  vals[1] + n_rows * vals[2]
}
# Header lines for the grid definition.
# grid: list(mode = "default" | "origin" | "rows_cols", x0, y0, cell_x, cell_y, rows, cols)
# y0 is the southern origin; north_y (if given) is written as the "gridy" origin.
ndm_grid_lines <- function(grid, north_y = NULL) {
  mode <- if (is.null(grid) || is.null(grid$mode)) "default" else grid$mode
  if (identical(mode, "default")) {
    return(character(0))
  }
  if (identical(mode, "origin")) {
    vals <- c(grid$x0, grid$y0, grid$cell_x, grid$cell_y)
    if (length(vals) != 4 || any(!is.finite(vals))) {
      stop("Grid origin and cell size must be finite numbers")
    }
    if (grid$cell_x <= 0 || grid$cell_y <= 0) {
      stop("Grid cell width and height must be positive")
    }
    return(c(
      sprintf("gridx %s %s", ndm_num(grid$x0), ndm_num(grid$cell_x)),
      sprintf("gridy %s %s", ndm_num(if (is.null(north_y)) grid$y0 else north_y),
              ndm_num(grid$cell_y))
    ))
  }
  if (identical(mode, "rows_cols")) {
    nr <- suppressWarnings(as.integer(grid$rows))
    nc <- suppressWarnings(as.integer(grid$cols))
    if (is.na(nr) || is.na(nc) || nr < 2 || nc < 2) {
      stop("Number of rows and columns must be integers of at least 2")
    }
    return(c(sprintf("rows %d", nr), sprintf("cols %d", nc)))
  }
  stop("Unknown grid mode: ", mode)
}

# Groups block: groups = data.frame(name, members = list of 0-based species numbers)
ndm_group_lines <- function(groups) {
  if (is.null(groups) || nrow(groups) == 0) {
    return(character(0))
  }
  lines <- vapply(seq_len(nrow(groups)), function(i) {
    idx <- sort(unique(as.integer(groups$members[[i]])))
    paste0("{ ", paste(idx, collapse = " "), " } [", ndm_clean_name(groups$name[i]), "]")
  }, character(1))
  c("groups", lines, ";")
}

# Map block: map_rings = list of lon/lat matrices
ndm_map_lines <- function(map_rings) {
  if (is.null(map_rings) || length(map_rings) == 0) {
    return(character(0))
  }
  lines <- character(0)
  for (m in map_rings) {
    m <- as.matrix(m)
    if (ncol(m) < 2) next
    ok <- is.finite(m[, 1]) & is.finite(m[, 2])
    m <- m[ok, 1:2, drop = FALSE]
    if (nrow(m) < 2) next
    lines <- c(lines, paste0(
      "line ",
      paste(sprintf("%s,%s", ndm_num(m[, 1]), ndm_num(m[, 2])), collapse = " ")
    ))
  }
  if (length(lines) == 0) {
    return(character(0))
  }
  # No "ynegative" here (nor in the header): vndm.c reads data with ysign = -1
  # and map lines with ysignmap = -1 (default), i.e. both as -latitude (south
  # positive, as the screen). "ynegative" sets them to 1 and the whole map is
  # drawn upside down.
  c("map", lines)
}

# Build the complete .xyd file as a character vector
build_ndm_xyd <- function(data,
                          spp_col = "spp", long_col = "long", lat_col = "lat",
                          grid = list(mode = "default"),
                          fill = c(0, 0), assume = c(0, 0),
                          groups = NULL, map_rings = NULL,
                          digits = 6) {
  if (is.null(data) || nrow(data) == 0) {
    stop("No occurrence data to export")
  }
  if (!all(c(spp_col, long_col, lat_col) %in% names(data))) {
    stop("Occurrence data must contain the columns spp, long and lat")
  }
  occ <- data.frame(
    spp = as.character(data[[spp_col]]),
    long = suppressWarnings(as.numeric(data[[long_col]])),
    lat = suppressWarnings(as.numeric(data[[lat_col]])),
    stringsAsFactors = FALSE
  )
  occ <- occ[is.finite(occ$long) & is.finite(occ$lat) & nzchar(occ$spp), , drop = FALSE]
  if (nrow(occ) == 0) {
    stop("No valid coordinates to export")
  }
  if (any(abs(occ$long) > 180) || any(abs(occ$lat) > 90)) {
    warning("Some coordinates are outside [-180, 180] (longitude) or [-90, 90] (latitude)")
  }

  spp_names <- sort(unique(occ$spp))
  n_terms <- length(spp_names)
  n_groups <- if (is.null(groups)) 0L else nrow(groups)
  max_groups <- max(0L, n_terms - 2L)
  if (n_groups > max_groups) {
    stop(sprintf(
      "Too many groups: %d defined, but at most %d (N - 2) are allowed for %d species",
      n_groups, max_groups, n_terms
    ))
  }
  if (n_groups > 0) {
    sizes <- vapply(groups$members, function(m) length(unique(m)), integer(1))
    if (any(sizes < 2)) {
      stop("Every group must contain at least 2 species")
    }
    allm <- unlist(groups$members, use.names = FALSE)
    if (any(allm < 0 | allm > n_terms - 1L)) {
      stop("Group members are outside the range of species numbers")
    }
  }

  fill <- as.numeric(fill)
  assume <- as.numeric(assume)
  header <- c("automatrix")
  if (any(fill != 0)) {
    header <- c(header, sprintf("fill %s %s", ndm_num(fill[1], 2), ndm_num(fill[2], 2)))
  }
  if (any(assume != 0)) {
    header <- c(header, sprintf("assume %s %s", ndm_num(assume[1], 2), ndm_num(assume[2], 2)))
  }
  # "gridy" is the north edge (VNDM multiplies the value by the default y sign
  # -1, which turns the northern latitude into the top row)
  north_y <- ndm_grid_north_y(grid, occ$lat)
  header <- c(
    header,
    "longlat",    # first number of each pair = longitude
    ndm_grid_lines(grid, north_y = north_y),
    sprintf("spp %d", n_terms + n_groups),
    "xydata"
  )

  max_records <- 1000L
  body <- character(0)
  n_records <- 0L
  for (i in seq_along(spp_names)) {
    pts <- unique(occ[occ$spp == spp_names[i], c("long", "lat"), drop = FALSE])
    if (nrow(pts) > max_records) {
      warning(sprintf(
        "Species %s has more than %d records; only the first %d were exported",
        spp_names[i], max_records, max_records
      ))
      pts <- pts[seq_len(max_records), , drop = FALSE]
    }
    n_records <- n_records + nrow(pts)
    body <- c(
      body,
      sprintf("sp %d [ %s ]", i - 1L, ndm_clean_name(spp_names[i])),
      sprintf("%s,%s", ndm_num(pts$long, digits), ndm_num(pts$lat, digits))
    )
  }

  out <- c(header, body, ndm_group_lines(groups), ndm_map_lines(map_rings))
  attr(out, "n_species") <- n_terms
  attr(out, "n_records") <- n_records
  attr(out, "n_groups") <- n_groups
  attr(out, "species") <- spp_names
  attr(out, "grid_north") <- north_y
  out
}

# Parse user-written custom groups, one per line:
#   alpha: A, B, C
#   beta; D; E
# `species` is the vector of species names in the data. Species that are not
# found are reported and skipped; groups with fewer than 2 species are skipped.
parse_ndm_custom_groups <- function(text, species) {
  species <- as.character(species)
  res <- list(groups = NULL, messages = character(0))
  if (is.null(text) || !nzchar(trimws(text))) {
    stop("Write at least one group as 'name: species 1, species 2, ...'")
  }
  lines <- trimws(strsplit(text, "\n")[[1]])
  lines <- lines[nzchar(lines) & !grepl("^#", lines)]
  msgs <- character(0)
  gname <- character(0)
  gmem <- list()
  for (ln in lines) {
    parts <- strsplit(ln, ":", fixed = TRUE)[[1]]
    if (length(parts) < 2) {
      msgs <- c(msgs, sprintf("Line '%s' has no ':' separator and was ignored", ln))
      next
    }
    gname_i <- trimws(parts[1])
    mem_str <- trimws(paste(parts[-1], collapse = ":"))
    mem <- unlist(strsplit(mem_str, "[,;]"))
    mem <- trimws(mem)
    mem <- mem[nzchar(mem)]
    if (!nzchar(gname_i) || length(mem) == 0) {
      msgs <- c(msgs, sprintf("Line '%s' has no group name or no species and was ignored", ln))
      next
    }
    # Match names ignoring spaces vs underscores (data names may contain spaces)
    key_mem <- gsub("[[:space:]]+", "_", mem)
    key_sp <- gsub("[[:space:]]+", "_", species)
    unknown <- mem[!key_mem %in% key_sp]
    if (length(unknown) > 0) {
      msgs <- c(msgs, sprintf("Group '%s': %d species not found in the data and were skipped (%s)",
                              gname_i, length(unknown), paste(utils::head(unknown, 5), collapse = ", ")))
    }
    mem <- unique(species[key_sp %in% key_mem])
    if (length(mem) < 2) {
      msgs <- c(msgs, sprintf("Group '%s' has fewer than 2 species in the data and was skipped", gname_i))
      next
    }
    gname <- c(gname, gname_i)
    gmem[[length(gmem) + 1L]] <- sort(unique(mem))
  }
  if (length(gmem) > 0) {
    groups <- data.frame(name = gname, stringsAsFactors = FALSE)
    groups$members <- gmem
    res$groups <- groups
  } else {
    res$messages <- c(msgs, "No valid group found in the custom group text")
    return(res)
  }
  res$messages <- msgs
  res
}

# Build the groups data.frame used by build_ndm_xyd().
# species: character vector in the order written to the file (sorted)
# mode: "none", "column" (supra-specific taxon in an extra column of the
# occurrence file), "prefix" (part of the species name before `sep`),
# "nodes" (selected internal nodes of the tree), "all_nodes" (every internal
# node except the root)
build_ndm_groups <- function(species, mode = "none", extra = NULL, column = NULL,
                             sep = "_", tree = NULL, nodes = NULL, text = NULL) {
  species <- as.character(species)
  n <- length(species)
  res <- list(groups = NULL, messages = character(0))
  if (is.null(mode) || !nzchar(mode) || identical(mode, "none")) {
    return(res)
  }
  max_groups <- max(0L, n - 2L)
  msgs <- character(0)
  gname <- character(0)
  gmem <- list()
  add_group <- function(name, mem) {
    gname <<- c(gname, as.character(name))
    gmem[[length(gmem) + 1L]] <<- as.integer(sort(unique(mem)) - 1L)
  }

  if (identical(mode, "custom")) {
    parsed <- parse_ndm_custom_groups(text, species)
    msgs <- c(msgs, parsed$messages)
    if (nrow(parsed$groups) > 0) {
      for (i in seq_len(nrow(parsed$groups))) {
        add_group(parsed$groups$name[i], match(parsed$groups$members[[i]], species))
      }
    }
  } else if (mode %in% c("column", "prefix")) {
    if (identical(mode, "column")) {
      if (is.null(extra) || is.null(column) || !nzchar(column) || !column %in% names(extra)) {
        stop("Select a column with the supra-specific taxon names")
      }
      spp_key <- as.character(extra$spp)
      vals <- as.character(extra[[column]])
      key <- vapply(species, function(s) {
        v <- vals[spp_key == s & !is.na(vals) & nzchar(vals)]
        if (length(v) == 0) NA_character_ else v[1]
      }, character(1), USE.NAMES = FALSE)
      if (all(is.na(key))) {
        stop("The selected column has no values for the species in the data")
      }
      if (any(is.na(key))) {
        msgs <- c(msgs, sprintf(
          "%d species have no value in column '%s' and are not part of any group",
          sum(is.na(key)), column
        ))
      }
    } else {
      sep <- if (is.null(sep) || !nzchar(sep)) "_" else sep
      key <- vapply(strsplit(species, sep, fixed = TRUE), function(p) {
        if (length(p) > 1) p[1] else NA_character_
      }, character(1), USE.NAMES = FALSE)
      key[!is.na(key) & key == species] <- NA_character_
      if (all(is.na(key))) {
        stop(sprintf("No species name contains the separator '%s'", sep))
      }
    }
    for (lev in unique(key[!is.na(key)])) {
      mem <- which(key == lev)
      if (length(mem) < 2) {
        msgs <- c(msgs, sprintf("Group '%s' has a single species and was skipped (VNDM needs at least 2)", lev))
        next
      }
      add_group(lev, mem)
    }
  } else if (mode %in% c("nodes", "all_nodes")) {
    if (is.null(tree) || !inherits(tree, "phylo")) {
      stop("Load a phylogenetic tree to define groups from its nodes")
    }
    n_tip <- length(tree$tip.label)
    root_node <- n_tip + 1L
    if (identical(mode, "all_nodes")) {
      ids <- if (tree$Nnode > 1) (root_node + 1L):(n_tip + tree$Nnode) else integer(0)
    } else {
      ids <- suppressWarnings(as.integer(nodes))
      ids <- ids[!is.na(ids)]
    }
    if (length(ids) == 0) {
      stop("Select at least one internal node")
    }
    if (any(ids == root_node)) {
      msgs <- c(msgs, "The root node contains all species and was skipped (not a valid VNDM group)")
      ids <- setdiff(ids, root_node)
    }
    if (length(ids) == 0) {
      stop("No valid internal node selected (the root cannot be used)")
    }
    tip_names <- unique(c(tree$tip.label, gsub(" ", "_", tree$tip.label)))
    for (id in ids) {
      clade <- tryCatch(ape::extract.clade(tree, node = id), error = function(e) NULL)
      if (is.null(clade)) {
        msgs <- c(msgs, sprintf("Node %d could not be extracted and was skipped", id))
        next
      }
      tips <- unique(c(clade$tip.label, gsub(" ", "_", clade$tip.label)))
      mem <- which(species %in% tips)
      if (length(mem) < 2) {
        msgs <- c(msgs, sprintf("Node %d has fewer than 2 species in the data and was skipped", id))
        next
      }
      nm <- NA_character_
      if (id > n_tip && !is.null(tree$node.label) && length(tree$node.label) >= id - n_tip) {
        nm <- tree$node.label[id - n_tip]
      }
      if (is.na(nm) || !nzchar(nm) || grepl("^[0-9.]+$", nm)) {
        nm <- paste0("node_", id)
      }
      add_group(nm, mem)
    }
  } else {
    stop("Unknown group mode: ", mode)
  }

  if (length(gmem) == 0) {
    res$messages <- c(msgs, "No group could be built from the chosen definition")
    return(res)
  }
  keys <- vapply(gmem, paste, character(1), collapse = ",")
  keep <- !duplicated(keys)
  gname <- gname[keep]
  gmem <- gmem[keep]

  while (length(gmem) > max_groups) {
    sizes <- vapply(gmem, length, integer(1))
    drop_i <- which.max(sizes)
    msgs <- c(msgs, sprintf(
      "Dropped group '%s' (%d species) to respect the VNDM limit of %d groups (N - 2)",
      gname[drop_i], sizes[drop_i], max_groups
    ))
    gname <- gname[-drop_i]
    gmem <- gmem[-drop_i]
  }
  ord <- order(vapply(gmem, min, integer(1)))
  groups <- data.frame(name = gname[ord], stringsAsFactors = FALSE)
  groups$members <- gmem[ord]
  res$groups <- groups
  res$messages <- msgs
  res
}

# Extract closed lon/lat rings from a study area (sf, sfc, SpatVector or
# Spatial object) to draw as VNDM map lines. Works with invalid geometries:
# the rings are taken as they are, simplified with the Douglas-Peucker
# algorithm (in degrees, planar) and limited to the VNDM limits (300 lines,
# 5000 points per line).
ndm_map_lines_from_sf <- function(sf_obj, tol = 0.01, max_lines = 300L, max_points = 5000L) {
  if (is.null(sf_obj)) {
    stop("No study area shapefile available to draw map lines")
  }
  if (inherits(sf_obj, "SpatVector") || inherits(sf_obj, "Spatial")) {
    sf_obj <- sf::st_as_sf(sf_obj)
  }
  if (inherits(sf_obj, "sf")) {
    geom <- sf::st_geometry(sf_obj)
  } else if (inherits(sf_obj, "sfc")) {
    geom <- sf_obj
  } else {
    stop("The study area is not an sf object")
  }
  if (is.na(sf::st_crs(geom))) {
    stop("The study area has no CRS; assign EPSG:4326 (longitude/latitude) first")
  }
  geom <- tryCatch(
    sf::st_transform(geom, 4326),
    error = function(e) stop("The study area could not be transformed to longitude/latitude: ", conditionMessage(e))
  )

  rings <- list()
  collect <- function(sfg) {
    if (inherits(sfg, "XY") || is.matrix(sfg)) {
      rings[[length(rings) + 1L]] <<- as.matrix(sfg)
      return(invisible(NULL))
    }
    if (is.list(sfg)) {
      for (x in sfg) collect(x)
    }
    invisible(NULL)
  }
  for (i in seq_along(geom)) collect(geom[[i]])
  if (length(rings) == 0) {
    stop("No map lines could be extracted from the study area")
  }
  msgs <- character(0)

  # Limit the number of lines first (cheap: only bounding boxes are used)
  if (length(rings) > max_lines) {
    area <- vapply(rings, function(m) {
      abs(max(m[, 1]) - min(m[, 1])) * abs(max(m[, 2]) - min(m[, 2]))
    }, numeric(1))
    keep <- sort(order(area, decreasing = TRUE)[seq_len(max_lines)])
    rings <- rings[keep]
    msgs <- c(msgs, sprintf(
      "The study area has more than %d rings; only the %d largest were written (VNDM limit)",
      max_lines, max_lines
    ))
  }

  n_simplified <- 0L
  n_thinned <- 0L
  rings <- lapply(rings, function(m) {
    ok <- is.finite(m[, 1]) & is.finite(m[, 2])
    m <- m[ok, 1:2, drop = FALSE]
    if (nrow(m) < 2) return(NULL)
    n_before <- nrow(m)
    m <- ndm_simplify_ring(m, tol = tol, max_points = max_points - 1L)
    if (nrow(m) < n_before) n_simplified <<- n_simplified + 1L
    if (nrow(m) >= max_points) n_thinned <<- n_thinned + 1L
    # A VNDM line ends when the first point is repeated (closed ring)
    if (!all(m[1, ] == m[nrow(m), ])) m <- rbind(m, m[1, ])
    m
  })
  rings <- rings[!vapply(rings, is.null, logical(1))]
  if (length(rings) == 0) {
    stop("No map lines could be extracted from the study area")
  }
  if (n_simplified > 0) {
    msgs <- c(msgs, sprintf("%d map line(s) were simplified (tolerance %.4g degrees)", n_simplified, tol))
  }
  if (n_thinned > 0) {
    msgs <- c(msgs, sprintf("%d map line(s) were thinned to %d points (VNDM limit)", n_thinned, max_points))
  }
  attr(rings, "messages") <- msgs
  rings
}

# Simplify a closed ring (matrix of lon/lat): coarse thinning, then
# Douglas-Peucker, then a hard cap of points. Never fails.
ndm_simplify_ring <- function(pts, tol = 0.01, max_points = 4999L) {
  pts <- as.matrix(pts)[, 1:2, drop = FALSE]
  n <- nrow(pts)
  if (n < 3) {
    return(pts)
  }
  # Coarse thinning bounds the work of the recursive step on very large rings
  k <- max(1L, floor(n / 20000L))
  if (k > 1L) {
    idx <- unique(c(seq(1L, n, by = k), n))
    pts <- pts[idx, , drop = FALSE]
  }
  if (!is.null(tol) && is.finite(tol) && tol > 0 && nrow(pts) > 2) {
    pts <- ndm_dp(pts, tol)
  }
  if (nrow(pts) > max_points) {
    idx <- unique(round(seq(1, nrow(pts), length.out = max_points)))
    pts <- pts[idx, , drop = FALSE]
  }
  pts
}

# Iterative Douglas-Peucker simplification (distance in degrees)
ndm_dp <- function(pts, tol) {
  n <- nrow(pts)
  keep <- logical(n)
  keep[1] <- keep[n] <- TRUE
  stack <- list(c(1L, n))
  while (length(stack) > 0) {
    s <- stack[[length(stack)]]
    stack[[length(stack)]] <- NULL
    i <- s[1]
    j <- s[2]
    if (j - i < 2) next
    a <- pts[i, ]
    b <- pts[j, ]
    seg <- b - a
    len <- sqrt(sum(seg^2))
    inner <- pts[(i + 1):(j - 1), , drop = FALSE]
    if (len == 0) {
      d <- sqrt(rowSums((inner - matrix(a, nrow = nrow(inner), ncol = 2, byrow = TRUE))^2))
    } else {
      v <- inner - matrix(a, nrow = nrow(inner), ncol = 2, byrow = TRUE)
      d <- abs(v[, 1] * seg[2] - v[, 2] * seg[1]) / len
    }
    m <- which.max(d)
    if (d[m] > tol) {
      k <- i + m
      keep[k] <- TRUE
      stack[[length(stack) + 1L]] <- c(i, k)
      stack[[length(stack) + 1L]] <- c(k, j)
    }
  }
  pts[keep, , drop = FALSE]
}

# Convert the user-facing `groups` argument of toNDM() into the data.frame
# (name, members = list of 0-based species numbers) used by build_ndm_xyd().
# Accepted: NULL, a named list of species names, a data frame with a `name`
# column and a `species` (or `members`) column, or a text with one group per
# line ("alpha: A, B, C").
ndm_groups_from_input <- function(groups, species) {
  species <- as.character(species)
  if (is.null(groups)) {
    return(NULL)
  }
  if (is.character(groups) && length(groups) > 0 && !nzchar(paste(trimws(groups), collapse = ""))) {
    return(NULL)
  }
  key_sp <- gsub("[[:space:]]+", "_", species)
  to_idx <- function(x) {
    x <- trimws(as.character(x))
    x <- x[nzchar(x)]
    key <- gsub("[[:space:]]+", "_", x)
    unknown <- x[!key %in% key_sp]
    if (length(unknown) > 0) {
      warning(sprintf(
        "%d species not found in the data were skipped: %s",
        length(unknown), paste(utils::head(unknown, 5), collapse = ", ")
      ), call. = FALSE)
    }
    unique(match(key[key %in% key_sp], key_sp) - 1L)
  }
  split_members <- function(x) {
    if (is.list(x) && !is.data.frame(x)) {
      return(as.character(unlist(x)))
    }
    if (is.character(x) && length(x) == 1) {
      return(trimws(unlist(strsplit(x, "[,;]"))))
    }
    as.character(x)
  }
  gname <- character(0)
  gmem <- list()

  if (is.character(groups) && any(grepl(":", groups, fixed = TRUE))) {
    parsed <- parse_ndm_custom_groups(paste(groups, collapse = "\n"), species)
    for (msg in parsed$messages) message("  - ", msg)
    if (nrow(parsed$groups) == 0) {
      return(NULL)
    }
    gname <- parsed$groups$name
    gmem <- lapply(parsed$groups$members, function(m) match(m, species) - 1L)
  } else if (is.list(groups) && !is.data.frame(groups)) {
    if (is.null(names(groups)) || any(!nzchar(names(groups)))) {
      stop("Error: 'groups' list must be named (name = species vector).")
    }
    gname <- names(groups)
    gmem <- lapply(groups, function(x) to_idx(split_members(x)))
  } else if (is.data.frame(groups)) {
    nm <- if ("name" %in% names(groups)) as.character(groups$name) else rownames(groups)
    mem_col <- intersect(c("species", "members", "taxa"), names(groups))
    if (length(mem_col) == 0) {
      stop("Error: 'groups' data frame must have a 'species' (or 'members') column.")
    }
    gname <- nm
    gmem <- lapply(groups[[mem_col[1]]], function(x) to_idx(split_members(x)))
  } else {
    stop("Error: 'groups' must be NULL, a named list, a data frame or a character string 'name: species, ...'.")
  }

  keep <- vapply(gmem, length, integer(1)) >= 2
  if (any(!keep)) {
    warning(sprintf(
      "%d group(s) with fewer than 2 species in the data were skipped (VNDM needs at least 2).",
      sum(!keep)
    ), call. = FALSE)
  }
  gname <- gname[keep]
  gmem <- gmem[keep]
  if (length(gmem) == 0) {
    return(NULL)
  }
  max_g <- max(0L, length(species) - 2L)
  if (length(gmem) > max_g) {
    stop(sprintf(
      "Error: too many groups: %d defined, but at most %d (N - 2) are allowed for %d species.",
      length(gmem), max_g, length(species)
    ))
  }
  out <- data.frame(name = gname, stringsAsFactors = FALSE)
  out$members <- gmem
  out
}
