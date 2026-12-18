function(input, output, session) {
  # Dependency status from global.R: inform the user when packages were installed
  # automatically at startup (or when some could not be installed).
  session$onFlushed(function() {
    st <- get0(".bra_dep_status", envir = globalenv(), inherits = FALSE)
    if (is.null(st) || (length(st$installed_now) == 0 && length(st$failed) == 0)) {
      return(invisible(NULL))
    }
    if (length(st$installed_now) > 0) {
      shiny::showNotification(
        paste0("Missing R packages installed automatically: ",
               paste(st$installed_now, collapse = ", "),
               ". Restart the app to use them if something does not work."),
        type = "message", duration = 15
      )
    }
    if (length(st$failed) > 0) {
      shiny::showNotification(
        paste0("Could not install: ", paste(st$failed, collapse = ", "),
               ". See the R console and install them manually (see README_INSTALL.md)."),
        type = "error", duration = NULL
      )
    }
  }, once = TRUE)

  # Render dynamic extrapolation method info
  output$extrap_method_info_ui <- renderUI({
    if (input$extrap_method == "occurrence_only") {
      return(
        div(
          style = "background-color: #fff3cd; padding: 15px; border-radius: 4px; margin-bottom: 20px; border-left: 4px solid #ffc107;",
          h5("📊 New: Occurrence Points Distribution Visualization"),
          p("After running this extrapolation, a new tab will appear in Step 7 showing:", style = "font-weight: bold; margin-bottom: 10px;"),
          div(
            style = "margin-left: 15px; font-size: 13px;",
            p("🔵 ", strong("Occurrence points:"), " Raw occurrence data points colored by taxon"),
            p("🟦 ", strong("Grid cells:"), " Predicted presence areas based on irregular polygon overlay (cells touching areas where taxa occur)"),
            p("🎯 ", strong("Interactive controls:"), " Toggle points/grids on/off, adjust transparency, and select individual taxa to focus on specific species")
          ),
          p("This visualization helps you understand how your occurrence data is being converted into spatial predictions.", style = "font-size: 12px; font-style: italic; margin-top: 10px;")
        )
      )
    }
    return(NULL)
  })

  # Reactive storage for data
  data_store <- reactiveValues(
    occurrence = NULL,
    tree = NULL,
    tree_ultrametric = NULL,
    pres_abs = NULL,
    pres_abs_regular = NULL,
    pres_abs_irregular = NULL,
    pres_abs_occurrence_only = NULL,
    pres_abs_occurrence_only_grid_res = NULL,
    pres_abs_mpc = NULL,
    pres_abs_mpc_grid_res = NULL,
    pres_abs_buff = NULL,
    pres_abs_buff_grid_res = NULL,
    pres_abs_mst = NULL,
    pres_abs_mst_grid_res = NULL,
    bgb_matrix = NULL,
    bgb_shapefile = NULL,
    bgb_mapping = NULL,
    geometry = NULL,
    extrap_method = NULL,
    loaded_shapefiles = list(),
    loaded_rasters = list(),
    shapefile_info = list(),
    species_colors = list(),
    distance_matrix = NULL,
    dispersal_matrix = NULL,
    extinction_matrix = NULL,
    dispersal_multipliers = NULL,
    env_distance_matrix = NULL,
    areas_allowed_matrix = NULL,
    areas_adjacency_matrix = NULL,
    time_periods = NULL,
    mst_pres_abs = NULL,
    mst_context = NULL,
    irregular_bins_richness = NULL,
    irregular_bins_species_table = NULL,
    irregular_bins_id_column = NULL,
    irregular_bins_bin_id_mapping = NULL,
    irregular_bins_method = NULL,
    matrix_is_irregular_aggregated = FALSE,
    visual_layers_method = NULL,
    problematic_taxa = NULL,
    singleton_taxa = NULL,
    doubleton_taxa = NULL,
    duplicate_rows = NULL,
    duplicate_taxa = NULL,
    secondary_study_areas = list(),
    regular_grid_all_sf = NULL,
    regular_grid_presence_sf = NULL,
    regular_grid_presence_points_sf = NULL,
    regular_grid_presence_extrap_sf = NULL,
    regular_grid_presence_points_by_taxon = list(),
    regular_grid_presence_extrap_by_taxon = list(),
    regular_grid_presence_extrap_label = NULL,
    regular_grid_presence_by_taxon = list(),
    irregular_polygon_grids_by_taxon = list(),
    regular_grid_res = NULL,
    extrap_log = character(0),
    last_extrap_started_at = NULL,
    last_extrap_taxa = character(0),
    occurrence_raw = NULL,
    study_area_shapefile_original = NULL,
    study_area_shapefile_cropped = NULL,
    study_area_crop_info = NULL,
    analysis_occurrence = NULL,
    analysis_tree = NULL
  )

  `%||%` <- function(x, y) if (is.null(x)) y else x

  reset_extrap_log <- function(header = NULL) {
    if (is.null(header)) {
      data_store$extrap_log <- character(0)
    } else {
      data_store$extrap_log <- as.character(header)
    }
  }

  append_extrap_log <- function(...) {
    parts <- unlist(list(...), use.names = FALSE)
    parts <- as.character(parts)
    parts <- parts[nzchar(parts)]
    if (length(parts) == 0) {
      return(invisible(NULL))
    }
    data_store$extrap_log <- c(data_store$extrap_log, parts)
    invisible(NULL)
  }

  capture_analysis_output <- function(expr) {
    collected <- character(0)
    result <- withCallingHandlers(
      {
        tmp <- NULL
        text_out <- capture.output(tmp <- force(expr), type = "output")
        if (length(text_out) > 0) {
          collected <- c(collected, text_out)
        }
        tmp
      },
      message = function(m) {
        collected <<- c(collected, paste0("[message] ", conditionMessage(m)))
        invokeRestart("muffleMessage")
      },
      warning = function(w) {
        collected <<- c(collected, paste0("[warning] ", conditionMessage(w)))
        invokeRestart("muffleWarning")
      }
    )

    list(result = result, log = collected)
  }

  extract_clade_subset <- function(occ_data, tree, node_id = NULL) {
    if (is.null(tree)) {
      stop("Clade filter requires a loaded phylogenetic tree.")
    }
    if (is.null(node_id) || !nzchar(as.character(node_id))) {
      stop("Please select an internal node for clade filtering.")
    }

    node_num <- suppressWarnings(as.integer(node_id))
    if (is.na(node_num)) {
      stop("Invalid clade node ID.")
    }

    n_tips <- ape::Ntip(tree)
    n_nodes <- tree$Nnode
    valid_internal <- (n_tips + 1):(n_tips + n_nodes)
    if (!(node_num %in% valid_internal)) {
      stop("Selected node is not a valid internal node in the loaded tree.")
    }

    clade_tree <- ape::extract.clade(tree, node = node_num)
    clade_tips <- clade_tree$tip.label
    occ_subset <- occ_data[occ_data$spp %in% clade_tips, , drop = FALSE]
    if (nrow(occ_subset) == 0) {
      stop("No occurrence records match the selected clade tips.")
    }

    list(
      occurrence = occ_subset,
      tree = clade_tree,
      tips = clade_tips,
      node = node_num
    )
  }

  show_tree_node_labels <- reactiveVal(FALSE)
  
  # Sync checkbox with reactive value
  observeEvent(input$show_node_labels, {
    show_tree_node_labels(isTRUE(input$show_node_labels))
  })

  safe_valid_sf <- function(sf_obj, context_label = "geometry") {
    n_before <- nrow(sf_obj)
    sf_obj <- tryCatch(sf::st_make_valid(sf_obj), error = function(e) {
      if (requireNamespace("lwgeom", quietly = TRUE)) {
        tryCatch(lwgeom::st_make_valid(sf_obj), error = function(e2) sf_obj)
      } else {
        sf_obj
      }
    })
    valid_idx <- tryCatch(sf::st_is_valid(sf_obj, NA_on_exception = TRUE), error = function(e) rep(FALSE, nrow(sf_obj)))
    invalid_idx <- is.na(valid_idx) | !valid_idx

    if (any(invalid_idx)) {
      geom_types <- as.character(sf::st_geometry_type(sf_obj, by_geometry = TRUE))
      bufferable <- geom_types %in% c("POLYGON", "MULTIPOLYGON", "GEOMETRYCOLLECTION", "GEOMETRY")
      repair_idx <- which(invalid_idx & bufferable)
      if (length(repair_idx) > 0) {
        repaired <- tryCatch(sf::st_buffer(sf_obj[repair_idx, , drop = FALSE], dist = 0), error = function(e) NULL)
        if (!is.null(repaired)) {
          sf_obj[repair_idx, ] <- repaired
        }
      }
      valid_idx <- tryCatch(sf::st_is_valid(sf_obj, NA_on_exception = TRUE), error = function(e) rep(FALSE, nrow(sf_obj)))
      invalid_idx <- is.na(valid_idx) | !valid_idx
    }

    if (length(valid_idx) == nrow(sf_obj) && any(valid_idx %in% FALSE | is.na(valid_idx))) {
      sf_obj <- sf_obj[valid_idx %in% TRUE, , drop = FALSE]
    }

    if (nrow(sf_obj) > 0) {
      empty_idx <- tryCatch(sf::st_is_empty(sf_obj), error = function(e) rep(FALSE, nrow(sf_obj)))
      if (length(empty_idx) == nrow(sf_obj) && any(empty_idx)) {
        sf_obj <- sf_obj[!empty_idx, , drop = FALSE]
      }
    }
    n_after <- nrow(sf_obj)
    if (n_after < n_before) {
      message(sprintf("%s cleanup removed %d invalid/empty feature(s).", context_label, n_before - n_after))
    }
    sf_obj
  }

  normalize_to_wgs84_sf <- function(obj) {
    sf_obj <- sf::st_as_sf(obj)
    sf_obj <- safe_valid_sf(sf_obj, context_label = "normalize_to_wgs84_sf")
    if (nrow(sf_obj) == 0) {
      return(sf_obj)
    }
    crs_obj <- sf::st_crs(sf_obj)
    if (is.na(crs_obj)) {
      sf::st_crs(sf_obj) <- 4326
      return(sf_obj)
    }
    if (!isTRUE(sf::st_is_longlat(sf_obj)) || !isTRUE(crs_obj$epsg == 4326)) {
      sf_obj <- sf::st_transform(sf_obj, 4326)
    }
    sf_obj
  }

  build_bbox_grid_shape <- function(shape_file, pad_degrees = 0) {
    shp_sf <- normalize_to_wgs84_sf(shape_file)
    bb <- sf::st_bbox(shp_sf)
    if (pad_degrees > 0) {
      bb["xmin"] <- bb["xmin"] - pad_degrees
      bb["xmax"] <- bb["xmax"] + pad_degrees
      bb["ymin"] <- bb["ymin"] - pad_degrees
      bb["ymax"] <- bb["ymax"] + pad_degrees
    }
    bb_poly <- sf::st_as_sfc(bb)
    bb_sf <- sf::st_sf(id = "bbox_grid", geometry = bb_poly, crs = 4326)
    terra::vect(bb_sf)
  }

  safe_grid_resolution_tag <- function(grid_res) {
    tag <- gsub("[^0-9A-Za-z]+", "_", format(grid_res, scientific = FALSE, trim = TRUE))
    if (!nzchar(tag)) tag <- "grid"
    tag
  }

  build_regular_grid_sf <- function(shape_file, grid_res) {
    if (is.null(shape_file) || !is.finite(grid_res) || grid_res <= 0) {
      stop("Grid resolution must be > 0 to build regular grid layers.")
    }

    study_sf <- safe_valid_sf(normalize_to_wgs84_sf(shape_file))
    if (nrow(study_sf) == 0) {
      stop("Study area has no valid geometry for regular grid generation.")
    }

    bb <- sf::st_bbox(study_sf)
    grid_r <- raster::raster(
      xmn = bb["xmin"],
      xmx = bb["xmax"],
      ymn = bb["ymin"],
      ymx = bb["ymax"],
      resolution = c(grid_res, grid_res),
      crs = sp::CRS("+proj=longlat +datum=WGS84")
    )

    grid_sf <- sf::st_as_sf(raster::rasterToPolygons(grid_r))
    grid_sf$grid_id <- seq_len(nrow(grid_sf))
    grid_sf <- grid_sf[, c("grid_id", "geometry")]
    normalize_to_wgs84_sf(grid_sf)
  }

  align_regular_matrix_to_grid <- function(pres_abs, grid_sf) {
    if (is.null(pres_abs) || !is.matrix(pres_abs)) {
      stop("Regular-grid matrix is missing or invalid.")
    }
    if (is.null(grid_sf) || nrow(grid_sf) == 0) {
      stop("Regular grid polygons are missing.")
    }

    mat <- pres_abs
    if ("ROOT" %in% rownames(mat)) {
      mat <- mat[rownames(mat) != "ROOT", , drop = FALSE]
    }

    full_ids <- as.integer(grid_sf$grid_id)
    if (nrow(mat) == 0) {
      full_mat <- matrix(0, nrow = length(full_ids), ncol = ncol(pres_abs), dimnames = list(as.character(full_ids), colnames(pres_abs)))
      return(rbind(full_mat, ROOT = rep(0, ncol(full_mat))))
    }

    row_ids <- suppressWarnings(as.integer(rownames(mat)))
    if (all(is.na(row_ids)) && nrow(mat) == length(full_ids)) {
      row_ids <- full_ids
    }

    full_mat <- matrix(0, nrow = length(full_ids), ncol = ncol(mat), dimnames = list(as.character(full_ids), colnames(mat)))
    valid <- !is.na(row_ids) & as.character(row_ids) %in% rownames(full_mat)
    if (any(valid)) {
      full_mat[as.character(row_ids[valid]), ] <- mat[valid, , drop = FALSE]
    }

    full_mat[is.na(full_mat)] <- 0
    full_mat <- ifelse(full_mat > 0, 1, 0)
    full_mat <- as.matrix(full_mat)
    colnames(full_mat) <- colnames(mat)
    rownames(full_mat) <- as.character(full_ids)

    rbind(full_mat, ROOT = rep(0, ncol(full_mat)))
  }

  write_regular_grid_layers <- function(method, grid_sf, regular_matrix, grid_res, per_taxon_grids = NULL) {
    if (is.null(grid_sf) || nrow(grid_sf) == 0 || is.null(regular_matrix) || !is.matrix(regular_matrix)) {
      return(invisible(NULL))
    }

    method_dir <- c(
      occurrence_only = "out_grid",
      buffer = "out_grid",
      convex_hull = "out_grid",
      mst = "out_grid"
    )
    out_subdir <- unname(method_dir[method])
    if (is.na(out_subdir) || !nzchar(out_subdir)) {
      return(invisible(NULL))
    }

    out_dir <- file.path(getwd(), out_subdir)
    if (!dir.exists(out_dir)) {
      dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    }

    delete_shapefile_set <- function(shp_path) {
      base <- tools::file_path_sans_ext(shp_path)
      exts <- c(".shp", ".shx", ".dbf", ".prj", ".cpg", ".qix")
      files <- paste0(base, exts)
      existing <- files[file.exists(files)]
      if (length(existing) > 0) {
        invisible(file.remove(existing))
      }
    }

    safe_write_shp <- function(obj, shp_path, label) {
      delete_shapefile_set(shp_path)
      tryCatch({
        sf::st_write(obj, shp_path, driver = "ESRI Shapefile", quiet = TRUE)
        append_extrap_log(paste0("Wrote regular grid layer (", label, "): ", basename(shp_path)))
        TRUE
      }, error = function(e) {
        append_extrap_log(paste0("[error] Could not write regular grid layer (", label, "): ", e$message))
        FALSE
      })
    }

    res_tag <- safe_grid_resolution_tag(grid_res)
    all_grid_path <- file.path(out_dir, paste0("GRIDS_allcells_", method, "_q", res_tag, ".shp"))
    safe_write_shp(grid_sf, all_grid_path, "all cells")

    mat <- regular_matrix
    if ("ROOT" %in% rownames(mat)) {
      mat <- mat[rownames(mat) != "ROOT", , drop = FALSE]
    }
    if (nrow(mat) == 0) {
      return(invisible(NULL))
    }

    occupied_ids <- suppressWarnings(as.integer(rownames(mat)))
    occupied_ids <- occupied_ids[rowSums(mat, na.rm = TRUE) > 0]
    occupied_ids <- unique(occupied_ids[!is.na(occupied_ids)])
    if (length(occupied_ids) == 0) {
      return(invisible(NULL))
    }

    occupied_grid <- grid_sf[grid_sf$grid_id %in% occupied_ids, c("grid_id", "geometry")]
    if (nrow(occupied_grid) == 0) {
      return(invisible(NULL))
    }
    occupied_path <- file.path(out_dir, paste0("GRIDS_presence_", method, "_q", res_tag, ".shp"))
    safe_write_shp(occupied_grid, occupied_path, "presence")


    # Write per-taxon shapefiles if provided
    if (!is.null(per_taxon_grids) && is.list(per_taxon_grids) && length(per_taxon_grids) > 0) {
      for (taxon_name in names(per_taxon_grids)) {
        taxon_grid <- per_taxon_grids[[taxon_name]]
        if (!is.null(taxon_grid) && nrow(taxon_grid) > 0) {
          # Sanitize taxon name for filename
          safe_name <- gsub("[^a-zA-Z0-9_.-]", "_", taxon_name)
          taxon_path <- file.path(out_dir, paste0("GRIDS_taxon_", safe_name, "_", method, "_q", res_tag, ".shp"))
          safe_write_shp(taxon_grid, taxon_path, paste0("taxon: ", taxon_name))
        }
      }
    }
    invisible(NULL)
  }

  layer_species_name <- function(layer_info, layer_key) {
    if (!is.null(layer_info) && !is.null(layer_info$species_id) && !is.na(layer_info$species_id)) {
      return(as.character(layer_info$species_id))
    }
    basename(layer_key)
  }

  is_helper_points_layer <- function(base_name) {
    base_name <- as.character(base_name)
    grepl("^(MST_)?pointshape_", base_name, ignore.case = TRUE) ||
      grepl("^(MST_)?pointsshape_", base_name, ignore.case = TRUE) ||
      grepl("^(MST_)?points_.*onlyinternal$", base_name, ignore.case = TRUE)
  }

  is_mst_internal_helper_layer <- function(base_name, species_name = "") {
    base_name <- as.character(base_name)
    species_name <- as.character(species_name)
    grepl("mintreeall_onlyinternal", base_name, ignore.case = TRUE) ||
      grepl("mintreeall_onlyinternal", species_name, ignore.case = TRUE)
  }

  is_mst_onlyterminal_points_layer <- function(base_name, species_name = "") {
    base_name <- as.character(base_name)
    species_name <- as.character(species_name)
    grepl("points_mintreeall_onlyterminal", base_name, ignore.case = TRUE) ||
      grepl("points_mintreeall_onlyterminal", species_name, ignore.case = TRUE)
  }

  mst_grid_from_presence_raster <- function(loaded_rasters) {
    if (is.null(loaded_rasters) || length(loaded_rasters) == 0) {
      return(NULL)
    }

    rk <- names(loaded_rasters)
    target_idx <- grep("presence_mst_mintreeall_ancterminal", rk, ignore.case = TRUE)
    if (length(target_idx) == 0) {
      return(NULL)
    }

    raster_file <- loaded_rasters[[target_idx[1]]]
    if (is.null(raster_file) || !file.exists(raster_file)) {
      return(NULL)
    }

    rr <- terra::rast(raster_file)
    grid_vect <- terra::as.polygons(rr, na.rm = TRUE, dissolve = FALSE)
    if (is.null(grid_vect) || nrow(grid_vect) == 0) {
      return(NULL)
    }

    grid_sf <- sf::st_as_sf(grid_vect)
    normalize_to_wgs84_sf(grid_sf)
  }

  ensure_mst_node_intersection_outputs <- function(shape_file, grid_res) {
    if (is.null(shape_file) || !is.finite(grid_res) || grid_res <= 0) {
      return(FALSE)
    }

    out_dir <- file.path(getwd(), "out_MST")
    if (!dir.exists(out_dir)) {
      return(FALSE)
    }

    preferred_mst <- file.path(out_dir, "mst_ancterminal_mintreeall.shp")
    shp_files <- if (file.exists(preferred_mst)) {
      preferred_mst
    } else {
      list.files(out_dir, pattern = "^mst_.*\\.shp$", full.names = TRUE)
    }
    if (length(shp_files) == 0) {
      return(FALSE)
    }

    base_names <- tools::file_path_sans_ext(basename(shp_files))
    keep <- !grepl("mintreeall_onlyinternal", base_names, ignore.case = TRUE)
    shp_files <- shp_files[keep]
    base_names <- base_names[keep]
    if (length(shp_files) == 0) {
      return(FALSE)
    }

    ranked <- order(!grepl("ancterminal", base_names, ignore.case = TRUE), -as.numeric(file.info(shp_files)$mtime))
    mst_file <- shp_files[ranked[1]]

    mst_sf <- suppressWarnings(sf::st_read(mst_file, quiet = TRUE))
    mst_sf <- normalize_to_wgs84_sf(mst_sf)
    if (nrow(mst_sf) == 0) {
      return(FALSE)
    }

    gtypes <- as.character(sf::st_geometry_type(mst_sf, by_geometry = TRUE))
    line_idx <- !is.na(gtypes) & gtypes %in% c("LINESTRING", "MULTILINESTRING")
    coll_idx <- !is.na(gtypes) & gtypes %in% c("GEOMETRYCOLLECTION", "GEOMETRY")

    line_parts <- list()
    if (any(line_idx)) {
      line_parts[[length(line_parts) + 1]] <- mst_sf[line_idx, , drop = FALSE]
    }
    if (any(coll_idx)) {
      coll_lines <- suppressWarnings(sf::st_collection_extract(mst_sf[coll_idx, , drop = FALSE], "LINESTRING"))
      if (!is.null(coll_lines) && nrow(coll_lines) > 0) {
        line_parts[[length(line_parts) + 1]] <- coll_lines
      }
    }
    if (length(line_parts) == 0) {
      return(FALSE)
    }

    mst_lines <- do.call(rbind, line_parts)
    mst_lines <- safe_valid_sf(mst_lines, context_label = "mst_lines")
    if (nrow(mst_lines) == 0) {
      return(FALSE)
    }

    study_sf <- normalize_to_wgs84_sf(shape_file)
    bb <- sf::st_bbox(study_sf)
    xmin <- floor(as.numeric(bb["xmin"]) / grid_res) * grid_res
    xmax <- ceiling(as.numeric(bb["xmax"]) / grid_res) * grid_res
    ymin <- floor(as.numeric(bb["ymin"]) / grid_res) * grid_res
    ymax <- ceiling(as.numeric(bb["ymax"]) / grid_res) * grid_res

    grid_geom <- sf::st_make_grid(
      sf::st_as_sfc(sf::st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax), crs = sf::st_crs(study_sf))),
      cellsize = c(grid_res, grid_res),
      square = TRUE
    )
    if (length(grid_geom) == 0) {
      return(FALSE)
    }

    grid_sf <- sf::st_sf(cell_id = seq_along(grid_geom), geometry = grid_geom, crs = sf::st_crs(study_sf))
    line_union <- sf::st_union(sf::st_geometry(mst_lines))
    hit_idx <- lengths(sf::st_intersects(grid_sf, line_union)) > 0
    hit_grid <- grid_sf[hit_idx, , drop = FALSE]

    mst_target <- file.path(out_dir, "mst_ancterminal_mintreeall.shp")
    suppressWarnings(sf::st_write(mst_lines, mst_target, delete_layer = TRUE, quiet = TRUE))

    if (nrow(hit_grid) > 0) {
      grid_target <- file.path(out_dir, "GRIDS_mintreeall_ancterminal.shp")
      suppressWarnings(sf::st_write(hit_grid, grid_target, delete_layer = TRUE, quiet = TRUE))

      r_template <- terra::rast(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, resolution = grid_res, crs = "EPSG:4326")
      hit_vect <- terra::vect(hit_grid)
      r_presence <- terra::rasterize(hit_vect, r_template, field = 1, background = NA)
      terra::writeRaster(r_presence, file.path(out_dir, "presence_mst_mintreeall_ancterminal.tif"), overwrite = TRUE)
    }

    TRUE
  }

  filter_visual_outputs <- function(output_files) {
    if (!is.null(output_files$shapefiles) && length(output_files$shapefiles) > 0) {
      keep_shp <- vapply(names(output_files$shapefiles), function(nm) {
        base_name <- tools::file_path_sans_ext(basename(nm))
        !is_helper_points_layer(base_name) && !is_mst_internal_helper_layer(base_name)
      }, logical(1))
      output_files$shapefiles <- output_files$shapefiles[keep_shp]
    }

    if (!is.null(output_files$shapefile_info) && length(output_files$shapefile_info) > 0) {
      kept_keys <- unique(c(names(output_files$shapefiles), names(output_files$rasters)))
      output_files$shapefile_info <- output_files$shapefile_info[intersect(names(output_files$shapefile_info), kept_keys)]
    }

    output_files
  }

  ensure_species_palette <- function(extra_species = character(0)) {
    species_from_occ <- if (!is.null(data_store$occurrence) && nrow(data_store$occurrence) > 0) {
      unique(as.character(data_store$occurrence$spp))
    } else {
      character(0)
    }

    species_from_layers <- character(0)
    if (!is.null(data_store$loaded_shapefiles) && length(data_store$loaded_shapefiles) > 0) {
      species_from_layers <- unique(vapply(seq_along(data_store$loaded_shapefiles), function(i) {
        layer_key <- names(data_store$loaded_shapefiles)[i]
        layer_info <- data_store$shapefile_info[[layer_key]]
        layer_species_name(layer_info, layer_key)
      }, character(1)))
    }

    species_list <- unique(c(species_from_occ, species_from_layers, as.character(extra_species)))
    species_list <- species_list[!is.na(species_list) & nzchar(species_list)]
    if (length(species_list) == 0) {
      return(invisible(NULL))
    }

    current_colors <- data_store$species_colors
    if (is.null(current_colors) || length(current_colors) == 0) {
      current_colors <- setNames(rep(NA_character_, length(species_list)), species_list)
    }

    missing_names <- setdiff(species_list, names(current_colors))
    if (length(missing_names) > 0) {
      current_colors <- c(current_colors, setNames(rep(NA_character_, length(missing_names)), missing_names))
    }

    palette_slice <- current_colors[species_list]
    na_idx <- is.na(palette_slice)
    if (any(na_idx)) {
      palette_slice[na_idx] <- grDevices::hcl.colors(sum(na_idx), "Dark 3")
      current_colors[species_list] <- palette_slice
    }

    data_store$species_colors <- current_colors
    invisible(NULL)
  }

  get_species_color_map <- function(species_values) {
    species_values <- unique(as.character(species_values))
    species_values <- species_values[!is.na(species_values) & nzchar(species_values)]
    if (length(species_values) == 0) {
      return(setNames(character(0), character(0)))
    }

    base_colors <- data_store$species_colors[species_values]
    missing_idx <- is.na(base_colors) | !nzchar(base_colors)
    if (any(missing_idx)) {
      fallback <- grDevices::hcl.colors(sum(missing_idx), "Dark 3")
      base_colors[missing_idx] <- fallback
    }
    setNames(as.character(base_colors), species_values)
  }

  clear_visual_output_files <- function(method = NULL) {
    method_dir_map <- c(
      buffer = "out_buffers",
      convex_hull = "out_MCP",
      mst = "out_MST",
      occurrence_only = "out_irregular_bins",
      irregular_bins = "out_irregular_bins"
    )

    target_dirs <- if (is.null(method)) {
      unique(c(unname(method_dir_map), "out_grid"))
    } else {
      dir_name <- unname(method_dir_map[method])
      if (is.na(dir_name) || !nzchar(dir_name)) {
        character(0)
      } else {
        unique(c(dir_name, "out_grid"))
      }
    }

    removed <- character(0)
    for (dir_name in target_dirs) {
      dir_path <- file.path(getwd(), dir_name)
      if (!dir.exists(dir_path)) next
      files <- list.files(
        dir_path,
        pattern = "\\.(shp|shx|dbf|prj|cpg|qix|tif|asc|grd)$",
        full.names = TRUE,
        ignore.case = TRUE
      )
      if (length(files) == 0) next
      keep <- basename(files) %in% c(".gitkeep")
      files <- files[!keep]
      if (length(files) == 0) next
      ok <- file.remove(files)
      removed <- c(removed, files[ok])
    }

    removed
  }

  startup_removed_files <- clear_visual_output_files(method = NULL)
  if (length(startup_removed_files) > 0) {
    message("Startup cleanup removed ", length(startup_removed_files), " old visual output files.")
  }

  make_area_code <- function(idx) {
    if (!is.finite(idx) || idx < 1) return(NA_character_)
    idx <- as.integer(idx)
    out <- ""
    while (idx > 0) {
      r <- (idx - 1) %% 26
      out <- paste0(LETTERS[r + 1], out)
      idx <- (idx - 1) %/% 26
    }
    out
  }

  abbreviate_area_labels <- function(labels, label_lookup = NULL) {
    labels <- as.character(labels)
    keep_root <- labels == "ROOT"
    original_non_root <- unique(labels[!keep_root])
    original_non_root <- original_non_root[!is.na(original_non_root) & nzchar(original_non_root)]

    if (length(original_non_root) == 0) {
      return(list(labels = labels, mapping = data.frame(original = character(0), code = character(0), stringsAsFactors = FALSE)))
    }

    codes <- vapply(seq_along(original_non_root), make_area_code, character(1))
    code_map <- setNames(codes, original_non_root)
    new_labels <- labels
    idx_non_root <- which(!keep_root)
    mapped <- unname(code_map[new_labels[idx_non_root]])
    mapped[is.na(mapped)] <- new_labels[idx_non_root][is.na(mapped)]
    new_labels[idx_non_root] <- mapped

    mapping_df <- data.frame(original = original_non_root, code = codes, stringsAsFactors = FALSE)
    if (!is.null(label_lookup) && length(label_lookup) > 0) {
      friendly <- unname(label_lookup[mapping_df$original])
      mapping_df$label <- ifelse(is.na(friendly) | !nzchar(friendly), mapping_df$original, friendly)
      mapping_df <- mapping_df[, c("code", "original", "label")]
    } else {
      mapping_df <- mapping_df[, c("code", "original")]
    }

    list(
      labels = new_labels,
      mapping = mapping_df
    )
  }

  get_area_label_lookup <- function() {
    bm <- data_store$irregular_bins_bin_id_mapping
    if (is.null(bm) || !is.data.frame(bm) || nrow(bm) == 0) {
      return(setNames(character(0), character(0)))
    }

    cn <- names(bm)
    id_col <- cn[grep("number|id", cn, ignore.case = TRUE)][1]
    name_col <- cn[grep("name|label|bin", cn, ignore.case = TRUE)][1]
    if (is.na(id_col) || is.na(name_col) || !nzchar(id_col) || !nzchar(name_col)) {
      return(setNames(character(0), character(0)))
    }

    ids <- as.character(bm[[id_col]])
    labs <- as.character(bm[[name_col]])
    ok <- !is.na(ids) & nzchar(ids) & !is.na(labs) & nzchar(labs)
    setNames(labs[ok], ids[ok])
  }

  get_pae_pce_function <- function() {
    resolve_from_file <- function(path) {
      if (!file.exists(path)) return(NULL)
      temp_env <- new.env(parent = globalenv())
      tryCatch(sys.source(path, envir = temp_env, chdir = TRUE), error = function(e) NULL)
      get0("pae_pce", envir = temp_env, mode = "function", inherits = FALSE)
    }

    candidate_paths <- unique(c(
      file.path("..", "..", "R", "pae_pce.R"),
      file.path("..", "R", "pae_pce.R"),
      file.path(getwd(), "R", "pae_pce.R"),
      file.path(getwd(), "biogeoshiny", "R", "pae_pce.R"),
      file.path(getwd(), "biogeoshiny_improved_0.1.0", "biogeoshiny", "R", "pae_pce.R")
    ))

    for (candidate in candidate_paths) {
      candidate_fun <- resolve_from_file(candidate)
      if (is.function(candidate_fun)) {
        return(candidate_fun)
      }
    }

    pae_fun <- get0("pae_pce", mode = "function", inherits = TRUE)
    if (is.function(pae_fun)) {
      return(pae_fun)
    }

    stop("PAE-PCE function could not be resolved in the current runtime.")
  }
  
  # ============================================================================
  # BIOGEOBEARS MATRIX PREPARATION
  # ============================================================================
  
  # Monitor shapefile from Step 1 for BioGeoBEARS
  observe({
    if (!is.null(data_store$study_area_shapefile)) {
      # Convert SpatVector to sf for BioGeoBEARS (other analyses use SpatVector)
      if (inherits(data_store$study_area_shapefile, "SpatVector")) {
        data_store$bgb_shapefile <- sf::st_as_sf(data_store$study_area_shapefile)
      } else {
        data_store$bgb_shapefile <- data_store$study_area_shapefile
      }
      
      shapefile_columns <- names(as.data.frame(data_store$study_area_shapefile))
      shapefile_columns <- shapefile_columns[shapefile_columns != "geom"]
      
      shiny::updateSelectInput(session, "bgb_polygon_id_column",
                              choices = c("(Auto-detect)" = "", shapefile_columns))
      
      output$bgb_shapefile_status_from_step1 <- renderText({
        paste0(
          "<div style='display: flex; align-items: flex-start; gap: 12px;'>",
          "<div style='width: 40px; height: 40px; background-color: #28a745; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-size: 24px; font-weight: bold; flex-shrink: 0;'>OK</div>",
          "<div>",
          "<strong style='color: #28a745; font-size: 16px;'>Shapefile from Step 1 loaded!</strong><br/>",
          "<small style='color: #666;'>Ready to use for BioGeoBEARS matrix preparation</small>",
          "</div>",
          "</div>"
        )
      })
      
      output$bgb_shapefile_loaded <- reactive({ TRUE })
      outputOptions(output, "bgb_shapefile_loaded", suspendWhenHidden = FALSE)
    } else {
      output$bgb_shapefile_status_from_step1 <- renderText({
        paste0(
          "<div style='display: flex; align-items: flex-start; gap: 12px;'>",
          "<div style='width: 40px; height: 40px; background-color: #dc3545; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-size: 24px; font-weight: bold; flex-shrink: 0;'>!</div>",
          "<div>",
          "<strong style='color: #dc3545; font-size: 16px;'>No shapefile loaded</strong><br/>",
          "<small style='color: #666;'>Please load a shapefile in Step 1 first</small>",
          "</div>",
          "</div>"
        )
      })
      
      output$bgb_shapefile_loaded <- reactive({ FALSE })
      outputOptions(output, "bgb_shapefile_loaded", suspendWhenHidden = FALSE)
    }
  })
  
  # Generate BioGeoBEARS Matrix
  observeEvent(input$generate_bgb_matrix, {
    req(data_store$occurrence, data_store$bgb_shapefile)
    
    # Show progress
    withProgress(message = 'Generating BioGeoBEARS Matrix...', value = 0, {
      tryCatch({
        output_dir <- file.path(getwd(), "out_biogeobears_matrix")
        if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
        
        incProgress(0.1, detail = "Preparing data...")
        
        # Get parameters
        occ_data <- data_store$occurrence
        shape <- data_store$bgb_shapefile
        id_col <- input$bgb_polygon_id_column
        if (id_col == "") id_col <- names(as.data.frame(shape))[1]
        
        method <- input$bgb_extrap_method
        
        incProgress(0.3, detail = paste("Running", method, "extrapolation..."))
        
        # Run appropriate method
        if (method == "mst") {
          result <- calcRange_mst_biogeobears(occ_data, shape, id_col, output_dir = output_dir)
        } else if (method == "convexhull") {
          result <- calcRange_convexhull_biogeobears(occ_data, shape, id_col, output_dir = output_dir)
        } else if (method == "buffer") {
          result <- calcRange_buffer_biogeobears(occ_data, shape, id_col, buffer_width_km = input$bgb_buffer_width, output_dir = output_dir)
        }
        
        incProgress(0.8, detail = "Finalizing matrix...")
        
        # Store results
        data_store$bgb_matrix <- result$matrix
        
        # Try to load mapping if it exists
        mapping_file <- file.path(output_dir, "area_code_mapping.csv")
        if (file.exists(mapping_file)) {
          data_store$bgb_mapping <- read.csv(mapping_file)

        # Update area-code mapping snapshot for display
        bgb_area_code_mapping_snapshot(list(
          mapping = data_store$bgb_mapping,
          format = toupper(method),
          timestamp = Sys.time()
        ))
        }
        
        # Update UI
        output$bgb_matrix_status <- renderText({
          paste0("Success! Matrix generated.\n",
                 "Species: ", result$n_species, "\n",
                 "Areas: ", result$n_ranges, "\n",
                 "Total presences: ", sum(result$matrix))
        })
        
        output$bgb_matrix_preview <- renderPrint({
          head(result$matrix)
        })
        
        output$bgb_matrix_generated <- reactive({ TRUE })
        outputOptions(output, "bgb_matrix_generated", suspendWhenHidden = FALSE)
        
        # Automatically select "Use matrix generated in this app" in BioGeoBEARS Setup
        shiny::updateRadioButtons(session, "bgb_geog_source", selected = "current")
        
        incProgress(1, detail = "Done!")
        
      }, error = function(e) {
        output$bgb_matrix_status <- renderText({
          paste("Error:", e$message)
        })
      })
    })
  })
  
  # Download handlers for BioGeoBEARS Matrix
  output$download_bgb_matrix_data <- downloadHandler(
    filename = function() { "pres_abs_biogeobears.data" },
    content = function(file) {
      req(data_store$bgb_matrix)
      # We need to recreate the .data format text
      mat <- data_store$bgb_matrix
      n_species <- ncol(mat)
      n_ranges <- nrow(mat)
      range_codes <- rownames(mat)
      species_names <- colnames(mat)
      
      texto <- character()
      header <- paste(n_species, n_ranges, paste0('(', paste(range_codes, collapse = ' '), ')'), sep = ' ')
      texto <- c(texto, header)
      
      for (j in 1:n_species) {
        presence_string <- paste(mat[, j], collapse = '')
        sp_name <- gsub(" ", "_", species_names[j])
        texto <- c(texto, paste(sp_name, presence_string))
      }
      
      writeLines(texto, con = file)
    }
  )
  
  output$download_bgb_matrix_csv <- downloadHandler(
    filename = function() { "pres_abs_biogeobears.csv" },
    content = function(file) {
      req(data_store$bgb_matrix)
      write.csv(data_store$bgb_matrix, file)
    }
  )
  
  output$download_bgb_mapping <- downloadHandler(
    filename = function() { "area_code_mapping.csv" },
    content = function(file) {
      req(data_store$bgb_mapping)
      write.csv(data_store$bgb_mapping, file, row.names = FALSE)
    }
  )

  # ===== DATA INPUT TAB =====
  
  # Function to standardize and validate occurrence data
  standardize_occurrence_data <- function(data) {
    # Convert all column names to lowercase
    names(data) <- tolower(names(data))
    
    # Check for required columns (case-insensitive)
    required_cols <- c("spp", "long", "lat")
    available_cols <- tolower(names(data))
    
    if (!all(required_cols %in% available_cols)) {
      missing <- setdiff(required_cols, available_cols)
      stop(paste("Missing columns:", paste(missing, collapse=", ")))
    }
    
    # Select and reorder columns
    data <- data[, required_cols]
    
    # Ensure correct data types
    data$spp <- as.character(data$spp)
    data$long <- as.numeric(data$long)
    data$lat <- as.numeric(data$lat)
    
    # Remove rows with NA values
    data <- na.omit(data)
    
    if (nrow(data) == 0) {
      stop("No valid data rows after removing NAs")
    }
    
    return(data)
  }

  # Store a new occurrence dataset (CSV load or GBIF cleaning) and reset everything
  # that depends on the previous dataset. extra: data.frame(spp, <extra columns>) or NULL
  register_occurrence <- function(data, extra = NULL) {
    data_store$occurrence <- data
    # Keep an untouched copy so Step 3 statistics can show the raw data
    data_store$occurrence_raw <- data
    # Keep the extra columns (e.g. genus or supra-specific taxon) for NDM groups
    data_store$ndm_extra <- if (!is.null(extra) && ncol(extra) > 1) extra else NULL
    data_store$analysis_occurrence <- NULL
    data_store$analysis_tree <- NULL
    data_store$problematic_taxa <- NULL
    data_store$singleton_taxa <- NULL
    data_store$doubleton_taxa <- NULL
    data_store$duplicate_rows <- NULL
    data_store$duplicate_taxa <- NULL
    data_store$singleton_result <- NULL
    data_store$pres_abs <- NULL
    data_store$pres_abs_regular <- NULL
    data_store$pres_abs_irregular <- NULL
    data_store$mst_pres_abs <- NULL
    data_store$mst_context <- NULL
    data_store$loaded_shapefiles <- list()
    data_store$loaded_rasters <- list()
    data_store$shapefile_info <- list()
    data_store$regular_grid_all_sf <- NULL
    data_store$regular_grid_presence_sf <- NULL
    data_store$regular_grid_presence_points_sf <- NULL
    data_store$regular_grid_presence_extrap_sf <- NULL
    data_store$regular_grid_presence_points_by_taxon <- list()
    data_store$regular_grid_presence_extrap_by_taxon <- list()
    data_store$regular_grid_presence_extrap_label <- NULL
    data_store$regular_grid_presence_by_taxon <- list()
    data_store$irregular_polygon_grids_by_taxon <- list()
    data_store$regular_grid_res <- NULL
    data_store$last_extrap_started_at <- NULL
    data_store$last_extrap_taxa <- character(0)
    data_store$extrap_log <- character(0)

    if (!is.null(data_store$tree)) {
      data_store$tree <- NULL
      show_tree_node_labels(FALSE)
      updateCheckboxInput(session, "use_clade_filter", value = FALSE)
      updateSelectizeInput(session, "clade_node_id", choices = character(0), selected = character(0))
      output$tree_load_status <- renderPrint({
        cat("Previous tree was cleared to avoid mismatch with the newly loaded occurrence dataset.\n")
        cat("Please reload the phylogenetic tree if you need tree-based analysis.\n")
      })
    }
  }
  
  read_occurrence_table <- function(file_info) {
    if (is.null(file_info)) {
      stop("No file selected")
    }

    ext <- tolower(tools::file_ext(file_info$name %||% ""))
    path <- file_info$datapath

    read_attempts <- list()
    if (ext == "csv") {
      read_attempts <- list(
        function() utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
        function() utils::read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE),
        function() utils::read.table(path, header = TRUE, sep = "", stringsAsFactors = FALSE, check.names = FALSE)
      )
    } else {
      read_attempts <- list(
        function() utils::read.table(path, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE),
        function() utils::read.table(path, header = TRUE, sep = "", stringsAsFactors = FALSE, check.names = FALSE),
        function() utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
      )
    }

    last_err <- NULL
    for (reader in read_attempts) {
      out <- tryCatch(reader(), error = function(e) {
        last_err <<- e
        NULL
      })
      if (!is.null(out) && ncol(out) >= 3) {
        return(out)
      }
    }

    if (!is.null(last_err)) {
      stop(last_err$message)
    }
    stop("Could not read occurrence table. Please provide a valid CSV/TXT with header.")
  }
  
  observeEvent(input$load_occurrence, {
    tryCatch({
      if (is.null(input$occurrence_file)) {
        output$data_status <- renderPrint({
          cat("Please select a CSV/TXT file\n")
        })
      } else {
        raw_occurrence <- read_occurrence_table(input$occurrence_file)

        # Standardize and validate the data
        data <- standardize_occurrence_data(raw_occurrence)
        # Extra columns (e.g. genus) for NDM groups
        raw_names <- tolower(names(raw_occurrence))
        extra_cols <- setdiff(unique(raw_names), c("spp", "long", "lat"))
        occ_extra <- NULL
        if (length(extra_cols) > 0 && "spp" %in% raw_names) {
          names(raw_occurrence) <- raw_names
          occ_extra <- raw_occurrence[, c("spp", extra_cols), drop = FALSE]
          occ_extra$spp <- as.character(occ_extra$spp)
        }
        register_occurrence(data, occ_extra)
        output$data_status <- renderText({
          paste0(
            "<div style='display: flex; align-items: center; gap: 12px;'>",
            "<div style='width: 40px; height: 40px; background-color: #28a745; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-size: 24px; font-weight: bold;'>✓</div>",
            "<div>",
            "<strong style='color: #28a745; font-size: 16px;'>Occurrence data loaded successfully!</strong><br/>",
            "<small style='color: #666;'>Rows: ", nrow(data_store$occurrence), " | Species: ", length(unique(data_store$occurrence$spp)), "</small>",
            "</div>",
            "</div>"
          )
        })
      }
    }, error = function(e) {
      output$data_status <- renderText({
        paste0(
          "<div style='display: flex; align-items: center; gap: 12px;'>",
          "<div style='width: 40px; height: 40px; background-color: #dc3545; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-size: 24px; font-weight: bold;'>✗</div>",
          "<div>",
          "<strong style='color: #dc3545; font-size: 16px;'>Error loading data:</strong><br/>",
          "<small style='color: #666;'>", e$message, "</small>",
          "</div>",
          "</div>"
        )
      })
    })
  })
  
  # ===== GBIF / Darwin Core import (Step 1) =====
  gbif_state <- reactiveValues(raw = NULL, info = NULL, cols = NULL, result = NULL, read_error = NULL, clean_error = NULL)

  gbif_html_box <- function(color, title, detail = "") {
    shiny::HTML(paste0(
      "<div style='display: flex; align-items: center; gap: 12px;'>",
      "<div style='width: 40px; height: 40px; background-color: ", color, "; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-size: 24px; font-weight: bold;'>", if (identical(color, "#28a745")) "✓" else "✗", "</div>",
      "<div><strong style='color: ", color, "; font-size: 16px;'>", title, "</strong>",
      if (nzchar(detail)) paste0("<br/><small style='color: #666;'>", detail, "</small>") else "",
      "</div></div>"
    ))
  }

  gbif_value_label <- function(v) ifelse(v == "__NA__", "(missing)", v)

  observeEvent(input$gbif_read, {
    gbif_state$raw <- NULL
    gbif_state$read_error <- NULL
    gbif_state$clean_error <- NULL
    gbif_state$info <- NULL
    gbif_state$cols <- NULL
    gbif_state$result <- NULL
    tryCatch({
      fi <- input$gbif_file
      if (is.null(fi)) {
        stop("Please choose a GBIF download (.zip) or a Darwin Core CSV/TXT file.")
      }
      rd <- NULL
      # (the value of withProgress is not guaranteed in all Shiny versions, so assign inside)
      withProgress(message = "Reading occurrence file", value = 0, {
        incProgress(0.3, detail = "Reading file")
        rd <- gbif_read_occurrences(fi$datapath, fi$name)
      })
      cols <- gbif_detect_columns(names(rd$data))
      gbif_require_columns(cols)
      gbif_state$raw <- rd$data
      gbif_state$info <- rd$info
      gbif_state$cols <- cols

      basis <- gbif_value_choices(rd$data, cols$basis, GBIF_BASIS_DEFAULT)
      output$gbif_basis_choices_ui <- renderUI({
        if (is.null(basis$values)) {
          return(p(em("No basisOfRecord column in this file.")))
        }
        checkboxGroupInput("gbif_basis_keep", "Keep these basisOfRecord values:",
                           choices = setNames(basis$values, gbif_value_label(basis$values)),
                           selected = basis$selected)
      })
      ranks <- gbif_value_choices(rd$data, cols$rank, GBIF_RANK_DEFAULT)
      output$gbif_rank_choices_ui <- renderUI({
        if (is.null(ranks$values)) {
          return(p(em("No taxonRank column in this file.")))
        }
        checkboxGroupInput("gbif_ranks", "Keep these taxonRank values:",
                           choices = setNames(ranks$values, gbif_value_label(ranks$values)),
                           selected = ranks$selected)
      })
      cand_cols <- setdiff(names(rd$data), c(cols$species, cols$lon, cols$lat))
      default_extra <- intersect(c("genus", "family", "order", "countryCode", "basisOfRecord",
                                   "year", "gbifID", "taxonRank", "scientificName"), cand_cols)
      output$gbif_extra_cols_ui <- renderUI({
        checkboxGroupInput("gbif_extra_cols",
                           "Extra columns to keep in the cleaned CSV (spp, long and lat are always kept):",
                           choices = cand_cols, selected = default_extra, inline = TRUE)
      })
      n_species <- length(unique(rd$data[[cols$species]][!is.na(rd$data[[cols$species]])]))
      doi_txt <- if (!is.null(rd$info$doi)) {
        paste0("<br/><small><strong>GBIF DOI:</strong> ", htmltools::htmlEscape(rd$info$doi), "</small>")
      } else ""
      cit_txt <- if (!is.null(rd$info$citation)) {
        paste0("<br/><small><strong>Citation:</strong> ", htmltools::htmlEscape(gsub("\\s+", " ", rd$info$citation)), "</small>")
      } else ""
      output$gbif_file_info <- renderUI({
        HTML(paste0(
          gbif_html_box("#28a745", "File read successfully",
                        paste0("File: ", htmltools::htmlEscape(rd$info$file),
                               " | Rows: ", format(nrow(rd$data), big.mark = ","),
                               " | Columns: ", ncol(rd$data),
                               " | Species names: ", n_species)),
          doi_txt, cit_txt))
      })
      output$gbif_apply_status <- renderUI(HTML(""))
    }, error = function(e) {
      gbif_state$read_error <- conditionMessage(e)
      output$gbif_file_info <- renderUI({
        HTML(gbif_html_box("#dc3545", "Error reading the file", htmltools::htmlEscape(conditionMessage(e))))
      })
    })
  })

  observeEvent(input$gbif_apply, {
    gbif_state$clean_error <- NULL
    gbif_state$result <- NULL
    if (is.null(gbif_state$raw)) {
      output$gbif_apply_status <- renderUI(HTML(gbif_html_box("#dc3545", "Read a GBIF file first.")))
      return()
    }
    opts <- list(
      name_case = isTRUE(input$gbif_name_case),
      remove_irregular = isTRUE(input$gbif_remove_irregular),
      genus_col = gbif_state$cols$genus,
      check_backbone = isTRUE(input$gbif_check_backbone),
      replace_synonyms = isTRUE(input$gbif_replace_synonyms),
      remove_unmatched = isTRUE(input$gbif_remove_unmatched),
      check_spelling = isTRUE(input$gbif_check_spelling),
      apply_spelling = isTRUE(input$gbif_apply_spelling),
      max_dist = as.integer(input$gbif_max_dist %||% 2),
      remove_no_coords = isTRUE(input$gbif_remove_no_coords),
      filter_basis = isTRUE(input$gbif_filter_basis),
      basis_keep = setdiff(input$gbif_basis_keep %||% character(0), "__NA__"),
      basis_keep_na = isTRUE(input$gbif_keep_na_basis),
      filter_year = isTRUE(input$gbif_filter_year),
      min_year = as.numeric(input$gbif_min_year %||% 1945),
      year_keep_na = isTRUE(input$gbif_year_keep_na),
      filter_rank = isTRUE(input$gbif_filter_rank),
      ranks = setdiff(input$gbif_ranks %||% character(0), "__NA__"),
      rank_keep_na = isTRUE(input$gbif_rank_keep_na),
      cc_tests = input$gbif_cc_tests %||% character(0),
      marine = isTRUE(input$gbif_marine),
      extra_cols = input$gbif_extra_cols %||% character(0)
    )
    if (isTRUE(opts$filter_basis) && !is.null(gbif_state$cols$basis) &&
        length(opts$basis_keep) == 0 && !opts$basis_keep_na) {
      output$gbif_apply_status <- renderUI(HTML(gbif_html_box("#dc3545", "Select at least one basisOfRecord value to keep.")))
      return()
    }
    res <- NULL
    res <- tryCatch({
      withProgress(message = "Cleaning occurrence data", value = 0, {
        res <- gbif_run_cleaning(gbif_state$raw, gbif_state$cols, opts,
                                 progress = function(i, n, detail) incProgress(1 / n, detail = detail))
      })
      res
    }, error = function(e) e)
    if (inherits(res, "error")) {
      gbif_state$clean_error <- conditionMessage(res)
      output$gbif_apply_status <- renderUI(HTML(gbif_html_box(
        "#dc3545", "Error while cleaning", htmltools::htmlEscape(conditionMessage(res)))))
      return()
    }
    gbif_state$result <- res
    n_spp <- length(unique(res$app_data$spp[!is.na(res$app_data$spp)]))
    output$gbif_apply_status <- renderUI({
      HTML(gbif_html_box("#28a745", "Cleaning finished",
                         paste0("Records: ", format(res$n_initial, big.mark = ","), " -> ",
                                format(res$n_final, big.mark = ","), " | Species names: ", n_spp,
                                " | Click 'Use these data' to continue.")))
    })
    output$gbif_summary <- renderUI({
      HTML(paste0(
        "<p><strong>Records kept:</strong> ", format(res$n_final, big.mark = ","),
        " of ", format(res$n_initial, big.mark = ","),
        " (", round(100 * res$n_final / max(1, res$n_initial), 1), "%) | <strong>Species names:</strong> ", n_spp,
        if (!is.null(res$backbone_error)) {
          paste0("<br/><span style='color:#dc3545'>GBIF backbone check skipped: ",
                 htmltools::htmlEscape(res$backbone_error), "</span>")
        } else "",
        "</p><p>Red points were removed; green points were kept (samples of up to 20,000 points).</p>"))
    })
    output$gbif_log <- renderDT({
      DT::datatable(res$log, rownames = FALSE, options = list(pageLength = 12, dom = "t", ordering = FALSE))
    })
    output$gbif_issues_irregular <- renderDT({
      if (is.null(res$issues) || nrow(res$issues) == 0) {
        DT::datatable(data.frame(name = "(none)", issue = "", n_records = integer(0)),
                      rownames = FALSE, options = list(dom = "t", ordering = FALSE))
      } else {
        DT::datatable(res$issues, rownames = FALSE, options = list(pageLength = 10, dom = "tp"))
      }
    })
    output$gbif_issues_invalid <- renderDT({
      inv <- res$invalid
      if (is.null(inv) || nrow(inv) == 0) {
        DT::datatable(data.frame(name = character(0), n_records = integer(0)),
                      rownames = FALSE, options = list(dom = "t", ordering = FALSE))
      } else {
        DT::datatable(inv, rownames = FALSE, options = list(pageLength = 10, dom = "tp"))
      }
    })
    output$gbif_spelling <- renderDT({
      sp <- res$spelling
      if (is.null(sp) || nrow(sp) == 0) {
        DT::datatable(data.frame(name = character(0), suggestion = character(0)),
                      rownames = FALSE, options = list(dom = "t", ordering = FALSE))
      } else {
        DT::datatable(sp, rownames = FALSE, options = list(pageLength = 10, dom = "tp"))
      }
    })
    output$gbif_synonyms <- renderDT({
      syn <- res$synonyms
      if (is.null(syn) || nrow(syn) == 0) {
        DT::datatable(data.frame(name = character(0), new_name = character(0), n_records = integer(0)),
                      rownames = FALSE, options = list(dom = "t", ordering = FALSE))
      } else {
        DT::datatable(syn, rownames = FALSE, options = list(pageLength = 10, dom = "tp"))
      }
    })
  })

  output$gbif_map <- renderLeaflet({
    res <- gbif_state$result
    if (is.null(res)) {
      return(leaflet() %>% addProviderTiles(providers$CartoDB.Positron))
    }
    lon_col <- gbif_state$cols$lon
    lat_col <- gbif_state$cols$lat
    sample_xy <- function(df) {
      df <- df[!is.na(df$long) & !is.na(df$lat) & df$long >= -180 & df$long <= 180 &
                 df$lat >= -90 & df$lat <= 90, , drop = FALSE]
      if (nrow(df) > GBIF_MAX_MAP_POINTS) df <- df[sample.int(nrow(df), GBIF_MAX_MAP_POINTS), , drop = FALSE]
      df
    }
    keep_df <- sample_xy(data.frame(long = res$data[[lon_col]], lat = res$data[[lat_col]]))
    rem_df <- sample_xy(data.frame(long = res$removed[[lon_col]], lat = res$removed[[lat_col]],
                                   reason = res$removed$removal_step))
    m <- leaflet() %>% addProviderTiles(providers$CartoDB.Positron)
    if (nrow(rem_df) > 0) {
      m <- m %>% addCircleMarkers(data = rem_df, lng = ~long, lat = ~lat, radius = 3,
                                  color = "#dc3545", stroke = FALSE, fillOpacity = 0.45,
                                  group = "Removed", popup = ~reason)
    }
    m <- m %>% addCircleMarkers(data = keep_df, lng = ~long, lat = ~lat, radius = 2,
                                color = "#28a745", stroke = FALSE, fillOpacity = 0.6,
                                group = "Kept") %>%
      addLayersControl(overlayGroups = c("Kept", "Removed"),
                       options = layersControlOptions(collapsed = FALSE))
    m
  })

  observeEvent(input$gbif_use, {
    res <- gbif_state$result
    if (is.null(res)) {
      output$gbif_use_status <- renderUI(HTML(gbif_html_box("#dc3545", "Run 'Apply cleaning' first.")))
      return()
    }
    app <- res$app_data
    ok_rows <- !is.na(app$spp) & !is.na(app$long) & !is.na(app$lat)
    data <- data.frame(spp = as.character(app$spp[ok_rows]),
                       long = as.numeric(app$long[ok_rows]),
                       lat = as.numeric(app$lat[ok_rows]),
                       stringsAsFactors = FALSE)
    extra <- NULL
    if (ncol(app) > 3) {
      extra <- app[ok_rows, c("spp", setdiff(names(app), c("spp", "long", "lat"))), drop = FALSE]
      extra$spp <- as.character(extra$spp)
    }
    if (nrow(data) == 0) {
      output$gbif_use_status <- renderUI(HTML(gbif_html_box("#dc3545", "No records left to load.")))
      return()
    }
    register_occurrence(data, extra)
    output$gbif_use_status <- renderUI({
      HTML(gbif_html_box("#28a745", "Occurrence data loaded successfully!",
                         paste0("Rows: ", nrow(data_store$occurrence), " | Species: ",
                                length(unique(data_store$occurrence$spp)))))
    })
    showNotification("Occurrence data loaded from the GBIF cleaning", type = "message")
  })

  output$gbif_download_clean <- downloadHandler(
    filename = function() { "gbif_cleaned.csv" },
    content = function(file) {
      req(gbif_state$result)
      write.csv(gbif_state$result$app_data, file, row.names = FALSE, na = "")
    }
  )

  observeEvent(input$load_tree, {
    tryCatch({
      if (is.null(input$tree_file)) {
        output$tree_load_status <- renderPrint({
          cat("Please select a tree file\n")
        })
      } else {
        # Try to read the tree file with different formats
        tree <- NULL
        file_path <- input$tree_file$datapath
        file_ext <- tolower(tools::file_ext(input$tree_file$name))
        
        # Try different reading methods
        if (file_ext %in% c("tre", "nwk", "newick", "txt")) {
          # Try as Newick format
          tryCatch({
            tree <- ape::read.tree(file_path)
          }, error = function(e) {
            NULL
          })
        } else if (file_ext %in% c("nex", "nexus")) {
          # Try as Nexus format
          tryCatch({
            tree <- ape::read.nexus(file_path)
          }, error = function(e) {
            NULL
          })
        }
        
        # If still NULL, try read.tree as fallback
        if (is.null(tree)) {
          tree <- ape::read.tree(file_path)
        }
        
        if (inherits(tree, "multiPhylo")) {
          if (length(tree) == 0) {
            stop("The uploaded tree file has no trees.")
          }
          tree <- tree[[1]]
        }

        data_store$tree <- tree
        shiny::updateCheckboxInput(session, "show_node_labels", value = FALSE)

        output$tree_load_status <- renderText({
          paste0(
            "<div style='display: flex; align-items: center; gap: 12px;'>",
            "<div style='width: 40px; height: 40px; background-color: #28a745; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-size: 24px; font-weight: bold;'>✓</div>",
            "<div>",
            "<strong style='color: #28a745; font-size: 16px;'>Tree loaded successfully!</strong><br/>",
            "<small style='color: #666;'>Tips: ", length(tree$tip.label), " | Branch lengths: ", !is.null(tree$edge.length), "</small>",
            "</div>",
            "</div>"
          )
        })
      }
    }, error = function(e) {
      output$tree_load_status <- renderText({
        paste0(
          "<div style='display: flex; align-items: center; gap: 12px;'>",
          "<div style='width: 40px; height: 40px; background-color: #dc3545; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-size: 24px; font-weight: bold;'>✗</div>",
          "<div>",
          "<strong style='color: #dc3545; font-size: 16px;'>Error loading tree:</strong><br/>",
          "<small style='color: #666;'>", e$message, "</small>",
          "</div>",
          "</div>"
        )
      })
    })
  })
  
  # ===== TREE VALIDATION TAB =====
  
  observeEvent(input$validate_tree, {
    if (is.null(data_store$tree)) {
      output$tree_validation_output <- renderPrint({
        cat("Error: Please load a tree first\n")
      })
    } else {
      tree <- data_store$tree
      output$tree_validation_output <- renderPrint({
        n_tips <- ape::Ntip(tree)
        n_nodes <- tree$Nnode %||% 0
        cat("✓ Tree inspection:\n")
        cat("Number of tips:", length(tree$tip.label), "\n")
        cat("Number of internal nodes:", n_nodes, "\n")
        if (n_nodes > 0) {
          cat("Internal node IDs:", (n_tips + 1), "to", (n_tips + n_nodes), "\n")
        }
        cat("Has branch lengths:", !is.null(tree$edge.length), "\n")
        if (!is.null(tree$edge.length)) {
          cat("Branch length range:", min(tree$edge.length), "-", max(tree$edge.length), "\n")
        } else {
          cat("Observation: branch lengths are missing (this does not block visualization).\n")
        }
        
        # Check for polytomies
        cat("\n")
        is_binary <- ape::is.binary(tree)
        if (is_binary) {
          cat("✓ Tree is fully bifurcating (no polytomies)\n")
        } else {
          cat("⚠ Tree contains polytomies (nodes with >2 descendants)\n")
          # Count polytomies
          node_degrees <- table(tree$edge[, 1])
          polytomy_nodes <- which(node_degrees > 2)
          cat("Number of polytomous nodes:", length(polytomy_nodes), "\n")
          if (length(polytomy_nodes) > 0 && length(polytomy_nodes) <= 10) {
            cat("Polytomous node IDs:", paste(names(polytomy_nodes), collapse = ", "), "\n")
          }
        }
      })
    }
  })
  
  # Update search_taxon selectInput with tree tips
  observe({
    if (!is.null(data_store$tree)) {
      taxa <- data_store$tree$tip.label
      shiny::updateSelectizeInput(session, "search_taxon", choices = taxa, server = TRUE)
    }
  })
  
  # Handle taxon search
  observeEvent(input$search_taxon_btn, {
    if (is.null(data_store$tree) || is.null(input$search_taxon) || input$search_taxon == "") {
      output$taxon_search_result <- renderPrint({
        cat("Please select a taxon first.\n")
      })
      return()
    }
    
    tree <- data_store$tree
    taxon <- input$search_taxon
    
    # Find taxon in tree
    tip_index <- which(tree$tip.label == taxon)
    if (length(tip_index) == 0) {
      output$taxon_search_result <- renderPrint({
        cat("Taxon not found in tree.\n")
      })
      return()
    }
    
    # Find the parent node
    n_tips <- ape::Ntip(tree)
    tip_node <- tip_index
    
    # Find parent edges
    parent_edges <- tree$edge[tree$edge[, 2] == tip_node, , drop = FALSE]
    if (nrow(parent_edges) == 0) {
      output$taxon_search_result <- renderPrint({
        cat("Error finding parent node.\n")
      })
      return()
    }
    
    parent_node <- parent_edges[1, 1]
    
    # Count descendants of this node
    descendants <- tree$edge[tree$edge[, 1] == parent_node, 2]
    n_descendants <- length(descendants)
    
    output$taxon_search_result <- renderPrint({
      cat("Taxon:", taxon, "\n")
      cat("Most recent common ancestor node ID:", parent_node, "\n")
      cat("Number of terminal taxa in this clade:", n_descendants, "\n")
      cat("\nThis clade contains", taxon, "and its closest relatives.\n")
    })
  })
  
  # Update search_taxon_processed selectInput with tree tips
  observe({
    if (!is.null(data_store$tree)) {
      taxa <- data_store$tree$tip.label
      shiny::updateSelectizeInput(session, "search_taxon_processed", choices = taxa, server = TRUE)
    }
  })
  
  # Handle taxon search for processed tree
  observeEvent(input$search_taxon_btn_processed, {
    if (is.null(data_store$tree) || is.null(input$search_taxon_processed) || input$search_taxon_processed == "") {
      output$taxon_search_result_processed <- renderPrint({
        cat("Please select a taxon first.\n")
      })
      return()
    }
    
    tree <- data_store$tree
    taxon <- input$search_taxon_processed
    
    # Find taxon in tree
    tip_index <- which(tree$tip.label == taxon)
    if (length(tip_index) == 0) {
      output$taxon_search_result_processed <- renderPrint({
        cat("Taxon not found in tree.\n")
      })
      return()
    }
    
    # Find the parent node
    n_tips <- ape::Ntip(tree)
    tip_node <- tip_index
    
    # Find parent edges
    parent_edges <- tree$edge[tree$edge[, 2] == tip_node, , drop = FALSE]
    if (nrow(parent_edges) == 0) {
      output$taxon_search_result_processed <- renderPrint({
        cat("Error finding parent node.\n")
      })
      return()
    }
    
    parent_node <- parent_edges[1, 1]
    
    # Count descendants of this node
    descendants <- tree$edge[tree$edge[, 1] == parent_node, 2]
    n_descendants <- length(descendants)
    
    output$taxon_search_result_processed <- renderPrint({
      cat("Taxon:", taxon, "\n")
      cat("Most recent common ancestor node ID:", parent_node, "\n")
      cat("Number of terminal taxa in this clade:", n_descendants, "\n")
      cat("\nThis clade contains", taxon, "and its closest relatives.\n")
    })
  })
  
  
  output$tree_plot_processed <- ggiraph::renderGirafe({
    if (is.null(data_store$tree)) {
      p <- ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5, label = "No tree loaded", size = 6) +
        ggplot2::theme_void()
      return(ggiraph::girafe(ggobj = p, options = list(
        ggiraph::opts_hover(css = "opacity:0.7;"),
        ggiraph::opts_sizing(rescale = TRUE, width = 1)
      )))
    }
    
    tree <- data_store$tree
    n_tips <- ape::Ntip(tree)
    n_nodes <- tree$Nnode %||% 0
    show_labels <- isTRUE(input$show_node_labels_processed)
    
    node_size <- if (n_tips > 200) 2 else if (n_tips > 100) 2.5 else 3
    text_size <- if (n_tips > 200) 2.5 else if (n_tips > 100) 3 else 3.5
    
    p <- ggtree::ggtree(tree, layout = "rectangular", size = 0.5, color = "#1f1f1f") +
      ggplot2::ggtitle("Processed Phylogenetic Tree (Interactive)") +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
        axis.text = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(10, 10, 10, 10)
      )
    
    if (show_labels && n_nodes > 0) {
      internal_nodes <- (n_tips + 1):(n_tips + n_nodes)
      
      p <- p +
        ggiraph::geom_point_interactive(
          ggplot2::aes(
            x = x, y = y,
            tooltip = paste("Node ID:", node, "\nClick to see terminal taxa"),
            data_id = node
          ),
          data = function(d) d[d$node %in% internal_nodes, ],
          size = node_size,
          color = "#a61c1c",
          fill = "#a61c1c",
          shape = 21,
          stroke = 1.5,
          hover_nearest = TRUE
        ) +
        ggiraph::geom_text_interactive(
          ggplot2::aes(
            x = x, y = y,
            label = node,
            tooltip = paste("Node ID:", node, "\nClick to see terminal taxa"),
            data_id = node
          ),
          data = function(d) d[d$node %in% internal_nodes, ],
          size = text_size * 0.7,
          color = "white",
          fontface = "bold",
          hjust = 0.5,
          vjust = 0.5
        )
    }
    
    ggiraph::girafe(
      ggobj = p,
      options = list(
        ggiraph::opts_hover(css = "opacity:0.8; stroke-width:2px;"),
        ggiraph::opts_selection(type = "single", css = "stroke-width:3px;"),
        ggiraph::opts_zoom(min = 0.5, max = 5),
        ggiraph::opts_toolbar(position = "topright"),
        ggiraph::opts_sizing(rescale = TRUE, width = 1)
      )
    )
  })
  
  # Handle node selection for processed tree to show terminal taxa
  observeEvent(input$tree_plot_processed_selected, {
    if (is.null(data_store$tree) || is.null(input$tree_plot_processed_selected) || length(input$tree_plot_processed_selected) == 0) return()
    
    tree <- data_store$tree
    clicked_node <- as.numeric(input$tree_plot_processed_selected[1])
    
    if (is.na(clicked_node)) return()
    
    tryCatch({
      # Get descendants of the clicked node
      descendants <- ape::extract.clade(tree, clicked_node)
      terminal_taxa <- descendants$tip.label
      
      # Create output for modal
      output$node_taxa_list_processed <- renderPrint({
        cat("Node ID:", clicked_node, "\n")
        cat("Number of terminal taxa:", length(terminal_taxa), "\n\n")
        cat("Terminal taxa:\n")
        cat(paste("-", terminal_taxa, collapse = "\n"), "\n")
      })
      
      # Show modal
      shiny::showModal(shiny::modalDialog(
        title = paste("Terminal Taxa in Node", clicked_node),
        div(
          verbatimTextOutput("node_taxa_list_processed"),
          style = "max-height: 500px; overflow-y: auto; font-size: 12px;"
        ),
        easyClose = TRUE,
        footer = shiny::modalButton("Close")
      ))
    }, error = function(e) {
      shiny::showModal(shiny::modalDialog(
        title = "Error",
        paste("Could not extract clade:", e$message),
        easyClose = TRUE,
        footer = shiny::modalButton("Close")
      ))
    })
  })
  
  output$tree_plot <- ggiraph::renderGirafe({
    if (is.null(data_store$tree)) {
      p <- ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5, label = "No tree loaded", size = 6) +
        ggplot2::theme_void()
      return(ggiraph::girafe(ggobj = p, options = list(
        ggiraph::opts_hover(css = "opacity:0.7;"),
        ggiraph::opts_sizing(rescale = TRUE, width = 1)
      )))
    }
    
    tree <- data_store$tree
    n_tips <- ape::Ntip(tree)
    n_nodes <- tree$Nnode %||% 0
    show_labels <- isTRUE(input$show_node_labels)
    
    node_size <- if (n_tips > 200) 2 else if (n_tips > 100) 2.5 else 3
    text_size <- if (n_tips > 200) 2.5 else if (n_tips > 100) 3 else 3.5
    
    p <- ggtree::ggtree(tree, layout = "rectangular", size = 0.5, color = "#1f1f1f") +
      ggplot2::ggtitle("Phylogenetic Tree (Interactive)") +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, size = 14, face = "bold"),
        axis.text = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        plot.margin = ggplot2::margin(10, 10, 10, 10)
      )
    
    if (show_labels && n_nodes > 0) {
      internal_nodes <- (n_tips + 1):(n_tips + n_nodes)
      
      p <- p +
        ggiraph::geom_point_interactive(
          ggplot2::aes(
            x = x, y = y,
            tooltip = paste("Node ID:", node, "\nClick to see terminal taxa"),
            data_id = node
          ),
          data = function(d) d[d$node %in% internal_nodes, ],
          size = node_size,
          color = "#a61c1c",
          fill = "#a61c1c",
          shape = 21,
          stroke = 1.5,
          hover_nearest = TRUE
        ) +
        ggiraph::geom_text_interactive(
          ggplot2::aes(
            x = x, y = y,
            label = node,
            tooltip = paste("Node ID:", node, "\nClick to see terminal taxa"),
            data_id = node
          ),
          data = function(d) d[d$node %in% internal_nodes, ],
          size = text_size * 0.7,
          color = "white",
          fontface = "bold",
          hjust = 0.5,
          vjust = 0.5
        )
    }
    
    ggiraph::girafe(
      ggobj = p,
      options = list(
        ggiraph::opts_hover(css = "opacity:0.8; stroke-width:2px;"),
        ggiraph::opts_selection(type = "single", css = "stroke-width:3px;"),
        ggiraph::opts_zoom(min = 0.5, max = 5),
        ggiraph::opts_toolbar(position = "topright"),
        ggiraph::opts_sizing(rescale = TRUE, width = 1)
      )
    )
  })
  
  # Handle node selection to show terminal taxa
  observeEvent(input$tree_plot_selected, {
    if (is.null(data_store$tree) || is.null(input$tree_plot_selected) || length(input$tree_plot_selected) == 0) return()
    
    tree <- data_store$tree
    clicked_node <- as.numeric(input$tree_plot_selected[1])
    
    if (is.na(clicked_node)) return()
    
    tryCatch({
      # Get descendants of the clicked node
      descendants <- ape::extract.clade(tree, clicked_node)
      terminal_taxa <- descendants$tip.label
      
      # Create output for modal
      output$node_taxa_list <- renderPrint({
        cat("Node ID:", clicked_node, "\n")
        cat("Number of terminal taxa:", length(terminal_taxa), "\n\n")
        cat("Terminal taxa:\n")
        cat(paste("-", terminal_taxa, collapse = "\n"), "\n")
      })
      
      # Show modal
      shiny::showModal(shiny::modalDialog(
        title = paste("Terminal Taxa in Node", clicked_node),
        div(
          verbatimTextOutput("node_taxa_list"),
          style = "max-height: 500px; overflow-y: auto; font-size: 12px;"
        ),
        easyClose = TRUE,
        footer = shiny::modalButton("Close")
      ))
    }, error = function(e) {
      shiny::showModal(shiny::modalDialog(
        title = "Error",
        paste("Could not extract clade:", e$message),
        easyClose = TRUE,
        footer = shiny::modalButton("Close")
      ))
    })
  })
  
  # Handle clade node selection to show terminal taxa
  observeEvent(input$clade_tree_plot_selected, {
    if (is.null(data_store$tree) || is.null(input$clade_node_id) || input$clade_node_id == "") return()
    if (is.null(input$clade_tree_plot_selected) || length(input$clade_tree_plot_selected) == 0) return()
    
    tree <- data_store$tree
    clade_root <- as.numeric(input$clade_node_id)
    clicked_node_in_clade <- as.numeric(input$clade_tree_plot_selected[1])
    
    if (is.na(clicked_node_in_clade)) return()
    
    tryCatch({
      # Extract the clade first
      clade_tree <- ape::extract.clade(tree, clade_root)
      clade_n_tips <- ape::Ntip(clade_tree)
      
      # Map the clicked node back to the original tree numbering
      # The clade_tree has its own numbering, but we need to show the original tree node numbers
      if (clicked_node_in_clade <= clade_n_tips) {
        # It's a tip - show just that tip
        terminal_taxa <- clade_tree$tip.label[clicked_node_in_clade]
        node_label <- paste("Tip:", terminal_taxa)
        original_node_id <- "(terminal taxon)"
      } else {
        # It's an internal node in the clade - get its descendants
        descendants <- ape::extract.clade(clade_tree, clicked_node_in_clade)
        terminal_taxa <- descendants$tip.label
        # For internal nodes, we keep the clade's node ID since it's what the user sees
        original_node_id <- clicked_node_in_clade
        node_label <- paste("Node ID:", original_node_id)
      }
      
      # Create output for modal
      output$clade_node_taxa_list <- renderPrint({
        cat(node_label, "\n")
        cat("Number of terminal taxa:", length(terminal_taxa), "\n\n")
        cat("Terminal taxa:\n")
        cat(paste("-", terminal_taxa, collapse = "\n"), "\n")
      })
      
      # Show modal
      shiny::showModal(shiny::modalDialog(
        title = paste("Terminal Taxa in Node", original_node_id),
        div(
          verbatimTextOutput("clade_node_taxa_list"),
          style = "max-height: 500px; overflow-y: auto; font-size: 12px;"
        ),
        easyClose = TRUE,
        footer = shiny::modalButton("Close")
      ))
    }, error = function(e) {
      shiny::showModal(shiny::modalDialog(
        title = "Error",
        paste("Could not extract clade:", e$message),
        easyClose = TRUE,
        footer = shiny::modalButton("Close")
      ))
    })
  })
  
  # Render clade tree when a clade node is selected (with reactive dependency on checkbox)
  output$clade_tree_plot <- ggiraph::renderGirafe({
    # Trigger reactivity when checkbox changes
    input$show_clade_node_labels
    
    if (is.null(data_store$tree) || is.null(input$clade_node_id) || input$clade_node_id == "") {
      p <- ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Select a node to preview", size = 5) +
        ggplot2::theme_void()
      return(ggiraph::girafe(ggobj = p, options = list(
        ggiraph::opts_sizing(rescale = TRUE, width = 1)
      )))
    }
    
    tree <- data_store$tree
    clade_node <- as.numeric(input$clade_node_id)
    
    tryCatch({
      # Extract the clade
      clade_tree <- ape::extract.clade(tree, clade_node)
      
      # Ensure the tree has tip labels
      if (is.null(clade_tree$tip.label)) {
        clade_tree$tip.label <- paste0("Tip_", 1:ape::Ntip(clade_tree))
      }
      
      # Build ggtree plot for the clade with tip labels
      clade_n_tips <- ape::Ntip(clade_tree)
      clade_n_nodes <- clade_tree$Nnode %||% 0
      show_clade_labels <- isTRUE(input$show_clade_node_labels)
      
      clade_node_size <- if (clade_n_tips > 200) 2 else if (clade_n_tips > 100) 2.5 else 3
      clade_text_size <- if (clade_n_tips > 200) 2.5 else if (clade_n_tips > 100) 3 else 3.5
      
      p <- ggtree::ggtree(clade_tree, layout = "rectangular", size = 0.5, color = "#1f1f1f") +
        ggtree::geom_tiplab(size = 1.8, hjust = -0.05, color = "#333333") +
        ggplot2::ggtitle(paste("Clade rooted at Node", clade_node)) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
          plot.title = ggplot2::element_text(hjust = 0.5, size = 12, face = "bold"),
          axis.text = ggplot2::element_blank(),
          axis.ticks = ggplot2::element_blank(),
          panel.grid = ggplot2::element_blank(),
          plot.margin = ggplot2::margin(10, 80, 10, 10)
        )
      
      # Add internal node labels if checkbox is checked
      if (show_clade_labels && clade_n_nodes > 0) {
        clade_internal_nodes <- (clade_n_tips + 1):(clade_n_tips + clade_n_nodes)
        
        # Create a mapping from clade node numbers to original tree node numbers
        # This is done by matching tips and working backwards
        clade_tip_names <- clade_tree$tip.label
        original_tip_indices <- match(clade_tip_names, tree$tip.label)
        
        p <- p +
          ggiraph::geom_point_interactive(
            ggplot2::aes(
              x = x, y = y,
              tooltip = paste("Node ID:", node, "\nClick to see terminal taxa"),
              data_id = node
            ),
            data = function(d) d[d$node %in% clade_internal_nodes, ],
            size = clade_node_size,
            color = "#a61c1c",
            fill = "#a61c1c",
            shape = 21,
            stroke = 1.5,
            hover_nearest = TRUE
          ) +
          ggiraph::geom_text_interactive(
            ggplot2::aes(
              x = x, y = y,
              label = node,
              tooltip = paste("Node ID:", node, "\nClick to see terminal taxa"),
              data_id = node
            ),
            data = function(d) d[d$node %in% clade_internal_nodes, ],
            size = clade_text_size * 0.7,
            color = "white",
            fontface = "bold",
            hjust = 0.5,
            vjust = 0.5
          )
      }
      
      # Extend x-axis to accommodate tip labels
      tryCatch({
        x_range <- ggplot2::ggplot_build(p)$layout$panel_scales_x[[1]]$range$range
        p <- p + ggplot2::xlim(x_range[1], x_range[2] * 1.5)
      }, error = function(e) {
        # If xlim fails, just continue without it
        NULL
      })
      
      # Create interactive girafe
      ggiraph::girafe(
        ggobj = p,
        options = list(
          ggiraph::opts_hover(css = "opacity:0.8;"),
          ggiraph::opts_selection(type = "single", css = "stroke-width:3px;"),
          ggiraph::opts_zoom(min = 0.5, max = 5),
          ggiraph::opts_toolbar(position = "topright"),
          ggiraph::opts_sizing(rescale = TRUE, width = 1)
        )
      )
    }, error = function(e) {
      p <- ggplot2::ggplot() +
        ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Error extracting clade", size = 5, color = "red") +
        ggplot2::theme_void()
      ggiraph::girafe(ggobj = p, options = list(
        ggiraph::opts_sizing(rescale = TRUE, width = 1)
      ))
    })
  })
  
  # ===== DATA PREPROCESSING TAB =====
  # ===== CROP STUDY AREA TO OCCURRENCE EXTENT =====
  # Keeps only the study-area features that intersect the occurrence points,
  # clipped to a window around them. The margin is user-defined because
  # extrapolation methods (buffer, convex hull, MST) expand ranges beyond the
  # records, so the cropped layer must cover that expansion.
  crop_points_table <- reactive({
    source_choice <- input$crop_points_source %||% "current"
    pts <- if (identical(source_choice, "raw")) data_store$occurrence_raw else data_store$occurrence
    if (is.null(pts) || nrow(pts) == 0) {
      return(NULL)
    }
    if (!all(c("long", "lat") %in% names(pts))) {
      return(NULL)
    }
    pts <- pts[is.finite(pts$long) & is.finite(pts$lat), c("long", "lat"), drop = FALSE]
    if (nrow(pts) == 0) {
      return(NULL)
    }
    pts
  })

  build_crop_window_sv <- function(points_df, method = "bbox", margin = 2) {
    margin <- suppressWarnings(as.numeric(margin))
    if (!is.finite(margin) || margin < 0) {
      margin <- 0
    }
    pts_sf <- sf::st_as_sf(points_df, coords = c("long", "lat"), crs = 4326)
    old_s2 <- sf::sf_use_s2()
    on.exit(sf::sf_use_s2(old_s2), add = TRUE)
    sf::sf_use_s2(FALSE)
    if (identical(method, "hull")) {
      # Planar operations: the margin is measured in decimal degrees
      win_sfc <- suppressWarnings(sf::st_convex_hull(sf::st_union(pts_sf)))
      if (margin > 0) {
        win_sfc <- suppressWarnings(sf::st_buffer(win_sfc, dist = margin))
      }
    } else {
      bb <- sf::st_bbox(pts_sf)
      bb["xmin"] <- max(bb["xmin"] - margin, -180)
      bb["xmax"] <- min(bb["xmax"] + margin, 180)
      bb["ymin"] <- max(bb["ymin"] - margin, -90)
      bb["ymax"] <- min(bb["ymax"] + margin, 90)
      win_sfc <- sf::st_as_sfc(bb, crs = 4326)
    }
    terra::vect(sf::st_sf(id = "crop_window", geometry = sf::st_sfc(win_sfc, crs = 4326)))
  }

  validated_study_subset <- function(study, extent_obj = NULL) {
    # Returns a copy of the study area with valid geometries. Invalid polygons
    # (common in hand-made shapefiles) make terra abort with errors such as
    # "TopologyException: side location conflict", so they are repaired first.
    study_sv <- if (inherits(study, "SpatVector")) study else terra::vect(study)
    if (!is.null(extent_obj)) {
      # Cropping to an extent only filters features, it does not touch the topology
      study_sv <- tryCatch(terra::crop(study_sv, extent_obj), error = function(e) study_sv)
    }
    if (nrow(study_sv) == 0) {
      return(study_sv)
    }
    valid_flags <- tryCatch(terra::is.valid(study_sv), error = function(e) rep(TRUE, nrow(study_sv)))
    if (all(valid_flags %in% TRUE)) {
      return(study_sv)
    }
    fixed <- tryCatch(terra::makeValid(study_sv), error = function(e) NULL)
    if (!is.null(fixed) && nrow(fixed) > 0) {
      return(fixed)
    }
    old_s2 <- sf::sf_use_s2()
    on.exit(sf::sf_use_s2(old_s2), add = TRUE)
    sf::sf_use_s2(FALSE)
    fixed_sf <- tryCatch(sf::st_make_valid(sf::st_as_sf(study_sv)), error = function(e) NULL)
    if (!is.null(fixed_sf) && nrow(fixed_sf) > 0) {
      return(terra::vect(fixed_sf))
    }
    study_sv
  }

  crop_study_area_features <- function(study, window_sv) {
    study_sv <- if (inherits(study, "SpatVector")) study else terra::vect(study)
    # 1) Fast, topology-free subset: cropping to an extent only filters features.
    #    Clipping with terra::crop(study, window_polygon) aborts R on invalid
    #    geometries, so the subset is clipped with sf instead (step 2).
    subset_sv <- tryCatch(terra::crop(study_sv, terra::ext(window_sv)), error = function(e) study_sv)
    if (nrow(subset_sv) == 0) {
      return(subset_sv)
    }
    old_s2 <- sf::sf_use_s2()
    on.exit(sf::sf_use_s2(old_s2), add = TRUE)
    sf::sf_use_s2(FALSE)
    subset_sf <- tryCatch(sf::st_as_sf(subset_sv), error = function(e) NULL)
    window_sf <- tryCatch(sf::st_as_sf(window_sv), error = function(e) NULL)
    if (is.null(subset_sf) || is.null(window_sf)) {
      return(subset_sv)
    }
    # 2) Repair invalid geometries before clipping (sf errors are catchable)
    subset_sf <- tryCatch(sf::st_make_valid(subset_sf), error = function(e) subset_sf)
    clipped_sf <- tryCatch(
      suppressWarnings(sf::st_intersection(subset_sf, window_sf)),
      error = function(e) NULL
    )
    if (is.null(clipped_sf) || nrow(clipped_sf) == 0) {
      return(subset_sv)
    }
    empty_geom <- tryCatch(sf::st_is_empty(clipped_sf), error = function(e) rep(FALSE, nrow(clipped_sf)))
    clipped_sf <- clipped_sf[!empty_geom, , drop = FALSE]
    geom_types <- as.character(sf::st_geometry_type(clipped_sf, by_geometry = TRUE))
    clipped_sf <- clipped_sf[geom_types %in% c("POLYGON", "MULTIPOLYGON", "GEOMETRYCOLLECTION"), , drop = FALSE]
    if (nrow(clipped_sf) == 0) {
      return(subset_sv)
    }
    clipped_sf <- tryCatch(
      suppressWarnings(sf::st_collection_extract(clipped_sf, "POLYGON", warn = FALSE)),
      error = function(e) clipped_sf
    )
    terra::vect(clipped_sf)
  }

  crop_preview <- reactive({
    # Always crop from the original layer so repeated crops do not degrade it
    study <- data_store$study_area_shapefile_original %||% data_store$study_area_shapefile
    pts <- crop_points_table()
    if (is.null(study)) {
      return(list(ready = FALSE, message = "Load a study area shapefile in Step 1 to use this tool."))
    }
    if (is.null(pts)) {
      return(list(ready = FALSE, message = "No occurrence points available for the selected source."))
    }
    window_sv <- build_crop_window_sv(pts, input$crop_method %||% "bbox", input$crop_pad_degrees %||% 2)
    cropped <- crop_study_area_features(study, window_sv)
    list(
      ready = TRUE,
      study = study,
      points = pts,
      window = window_sv,
      cropped = cropped,
      n_total = nrow(study),
      n_kept = nrow(cropped)
    )
  })

  output$crop_summary <- renderPrint({
    info <- crop_preview()
    if (!isTRUE(info$ready)) {
      cat(info$message, "\n")
      return()
    }
    margin <- suppressWarnings(as.numeric(input$crop_pad_degrees %||% 2))
    method_label <- if (identical(input$crop_method, "hull")) "convex hull of points" else "bounding box of points"
    cat("Study area features:", info$n_total, "\n")
    cat("Features kept after cropping:", info$n_kept, "\n")
    cat("Features removed:", info$n_total - info$n_kept, "\n")
    cat("Crop window:", method_label, "with", margin, "degree margin\n")
    cat("Shapefile currently in use:",
        if (is.null(data_store$study_area_crop_info)) "original (not cropped)" else data_store$study_area_crop_info$label,
        "\n")
  })

  output$crop_preview_plot <- renderPlot({
    info <- crop_preview()
    if (!isTRUE(info$ready)) {
      graphics::plot.new()
      graphics::text(0.5, 0.5, info$message, col = "#666666")
      return()
    }
    graphics::par(mar = c(3, 3, 2, 1))
    terra::plot(info$study, col = "#e9edf2", border = "#b7c0cc", axes = TRUE)
    graphics::points(info$points$long, info$points$lat, pch = 19, cex = 0.5,
                     col = grDevices::adjustcolor("#c0392b", alpha.f = 0.7))
    terra::plot(info$window, add = TRUE, border = "#2c5aa0", lwd = 2)
    graphics::title(main = "Grey = study area, red = points, blue = crop window", cex.main = 0.9)
  })

  reset_layers_from_study_area <- function() {
    # Layers and matrices derived from the previous study area are no longer valid
    data_store$bgb_shapefile <- NULL
    data_store$regular_grid_all_sf <- NULL
    data_store$regular_grid_presence_sf <- NULL
    data_store$regular_grid_presence_points_sf <- NULL
    data_store$regular_grid_presence_extrap_sf <- NULL
    data_store$regular_grid_res <- NULL
    invisible(NULL)
  }

  observeEvent(input$crop_study_area, {
    info <- crop_preview()
    if (!isTRUE(info$ready)) {
      output$crop_status <- renderUI(HTML(paste0("<div class='upload-status-error'>", info$message, "</div>")))
      return()
    }
    if (info$n_kept == 0) {
      output$crop_status <- renderUI(HTML(
        "<div class='upload-status-error'>No study area feature intersects the crop window. Increase the margin or check the point coordinates.</div>"
      ))
      return()
    }
    data_store$study_area_shapefile_cropped <- info$cropped
    data_store$study_area_shapefile <- info$cropped
    data_store$study_area_crop_info <- list(
      n_total = info$n_total,
      n_kept = info$n_kept,
      method = input$crop_method %||% "bbox",
      margin = suppressWarnings(as.numeric(input$crop_pad_degrees %||% 2)),
      label = paste0("cropped (", info$n_kept, " of ", info$n_total, " features)")
    )
    reset_layers_from_study_area()
    output$crop_status <- renderUI(HTML(paste0(
      "<div class='upload-status-success'>Cropped shapefile in use: ",
      info$n_kept, " of ", info$n_total, " features kept.</div>"
    )))
  })

  observeEvent(input$restore_study_area, {
    if (is.null(data_store$study_area_shapefile_original)) {
      output$crop_status <- renderUI(HTML(
        "<div class='upload-status-error'>No original shapefile to restore. Load it again in Step 1.</div>"
      ))
      return()
    }
    data_store$study_area_shapefile <- data_store$study_area_shapefile_original
    data_store$study_area_shapefile_cropped <- NULL
    data_store$study_area_crop_info <- NULL
    reset_layers_from_study_area()
    output$crop_status <- renderUI(HTML(
      "<div class='upload-status-info'>Original study area shapefile restored.</div>"
    ))
  })

  output$download_cropped_shapefile <- downloadHandler(
    filename = function() {
      paste0("study_area_cropped_", format(Sys.time(), "%Y%m%d_%H%M"), ".zip")
    },
    content = function(file) {
      info <- crop_preview()
      if (!isTRUE(info$ready) || info$n_kept == 0) {
        stop("No cropped shapefile available. Check the study area and the occurrence points.")
      }
      out_dir <- file.path(tempdir(), paste0("crop_export_", format(Sys.time(), "%s")))
      dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
      shp_path <- file.path(out_dir, "study_area_cropped.shp")
      terra::writeVector(info$cropped, shp_path, overwrite = TRUE)
      parts <- list.files(out_dir, pattern = "^study_area_cropped\\.(shp|shx|dbf|prj|cpg)$", full.names = FALSE)
      zip_path <- file.path(out_dir, "study_area_cropped.zip")
      old_wd <- getwd()
      on.exit(setwd(old_wd), add = TRUE)
      setwd(out_dir)
      invisible(capture.output(utils::zip(zipfile = zip_path, files = parts, flags = "-j")))
      if (!file.exists(zip_path)) {
        stop("Could not create the zip file. Check that the 'zip' command is available.")
      }
      file.copy(zip_path, file, overwrite = TRUE)
    }
  )


  output$problematic_recommendation <- renderPrint({
    method <- input$extrap_method %||% "buffer"
    if (identical(method, "buffer") || identical(method, "occurrence_only")) {
      cat("Method guidance:\n")
      cat("- Buffer/Occurrence-only can use singletons and doubletons.\n")
      cat("- If you want to keep all taxa, run detection but skip removal.\n")
    } else if (identical(method, "mst")) {
      cat("Method guidance:\n")
      cat("- MST requires >= 2 points per taxon.\n")
      cat("- Recommended strategy: remove only singletons.\n")
    } else if (identical(method, "convex_hull")) {
      cat("Method guidance:\n")
      cat("- Convex hull needs >= 3 points per taxon.\n")
      cat("- Recommended strategy: remove singletons + doubletons.\n")
    }
  })
  
  # Filter points outside shapefile
  observeEvent(input$filter_points_by_shapefile, {
    tryCatch({
      if (is.null(data_store$occurrence)) {
        output$shapefile_filter_output <- renderPrint({
          cat("Error: Please load occurrence data first\n")
        })
        return(invisible(NULL))
      }
      
      if (is.null(data_store$study_area_shapefile)) {
        output$shapefile_filter_output <- renderPrint({
          cat("Error: Please load a study area shapefile first\n")
        })
        return(invisible(NULL))
      }
      
      # Convert occurrence data to spatial vector
      occ_spatial <- terra::vect(
        data_store$occurrence,
        geom = c("long", "lat"),
        crs = terra::crs(data_store$study_area_shapefile)
      )
      
      # Count points before filtering
      n_before <- nrow(data_store$occurrence)
      
      # Filter points inside shapefile
      points_inside <- tryCatch(
        terra::intersect(occ_spatial, data_store$study_area_shapefile),
        error = function(e) {
          # Invalid polygons can break terra's topology operations; retry on a
          # repaired copy of the study area limited to the points' extent.
          study_valid <- validated_study_subset(
            data_store$study_area_shapefile,
            extent_obj = terra::ext(occ_spatial)
          )
          terra::intersect(occ_spatial, study_valid)
        }
      )
      
      # Convert back to data frame
      if (nrow(points_inside) > 0) {
        occ_filtered <- as.data.frame(points_inside)
        
        # Extract coordinates from geometry if needed
        if (!all(c("spp", "long", "lat") %in% names(occ_filtered))) {
          # Extract coordinates from geometry
          coords <- terra::crds(points_inside)
          occ_filtered$long <- coords[, 1]
          occ_filtered$lat <- coords[, 2]
        }
        
        # Keep only the required columns
        cols_to_keep <- c("spp", "long", "lat")
        occ_filtered <- occ_filtered[, cols_to_keep, drop = FALSE]
        
        # Update data store
        data_store$occurrence <- occ_filtered
        n_after <- nrow(occ_filtered)
        n_removed <- n_before - n_after
        
        output$shapefile_filter_output <- renderPrint({
          cat("✓ Points filtered successfully!\n")
          cat("Points before:", n_before, "\n")
          cat("Points after:", n_after, "\n")
          cat("Points removed:", n_removed, "\n\n")
          cat("Species summary after filtering:\n")
          species_counts <- table(occ_filtered$spp)
          cat("Total species:", length(species_counts), "\n")
          cat("Points per species (min-max):", min(species_counts), "-", max(species_counts), "\n")
        })
      } else {
        output$shapefile_filter_output <- renderPrint({
          cat("Error: No points found inside the shapefile!\n")
          cat("Check if your shapefile and occurrence data use the same coordinate system.\n")
        })
      }
    }, error = function(e) {
      output$shapefile_filter_output <- renderPrint({
        cat("Error filtering points:\n", e$message, "\n")
      })
    })
  })
  
  observeEvent(input$detect_problems, {
    if (is.null(data_store$occurrence)) {
      output$problem_detection_output <- renderPrint({
        cat("Error: Please load occurrence data first\n")
      })
    } else {
      tryCatch({
        occ_data <- data_store$occurrence
        species_counts <- table(occ_data$spp)
        singletons <- names(species_counts[species_counts == 1])
        doubletons <- names(species_counts[species_counts == 2])
        # Check for duplicates - handle column names safely
        cols_to_check <- c("spp", "long", "lat")
        cols_available <- intersect(cols_to_check, names(occ_data))
        if (length(cols_available) > 0) {
          dup_idx <- duplicated(occ_data[, cols_available, drop = FALSE])
          duplicate_taxa <- sort(unique(occ_data$spp[dup_idx]))
          duplicate_n <- sum(dup_idx)
        } else {
          dup_idx <- rep(FALSE, nrow(occ_data))
          duplicate_taxa <- character(0)
          duplicate_n <- 0
        }
        
        output$problem_detection_output <- renderPrint({
          cat("=== Potentially Problematic Taxa Detection ===\n\n")
          if (length(singletons) > 0) {
            cat("Singletons (1 point):\n")
            for (sp in singletons) cat("  -", sp, "\n")
            cat("\n")
          }
          if (length(doubletons) > 0) {
            cat("Doubletons (2 points):\n")
            for (sp in doubletons) cat("  -", sp, "\n")
            cat("\n")
          }
          cat("Duplicate occurrence records (same spp + long + lat):", duplicate_n, "points\n")
          if (duplicate_n > 0) {
            cat("Affected taxa:\n")
            for (sp in duplicate_taxa) cat("  -", sp, "\n")
            cat("\n")
          } else {
            cat("\n")
          }

          if (!is.null(data_store$tree)) {
            taxa_data <- unique(as.character(occ_data$spp))
            taxa_tree <- data_store$tree$tip.label
            taxa_data_only <- setdiff(taxa_data, taxa_tree)
            taxa_tree_only <- setdiff(taxa_tree, taxa_data)

            if (length(taxa_data_only) > 0) {
              cat("Taxa in data but not in tree:", length(taxa_data_only), "\n")
            }
            if (length(taxa_tree_only) > 0) {
              cat("Taxa in tree but not in data:", length(taxa_tree_only), "\n")
            }
            if (length(taxa_data_only) > 0 || length(taxa_tree_only) > 0) {
              cat("These mismatches will be harmonized when removing taxa.\n\n")
            }
          }

          problematic_union <- unique(c(singletons, doubletons, duplicate_taxa))
          if (length(singletons) == 0 && length(doubletons) == 0 && duplicate_n == 0) {
            cat("✓ No problematic taxa detected!\n")
          } else {
            cat("Total problematic taxa:", length(problematic_union), "\n")
          }
        })
        data_store$singleton_taxa <- singletons
        data_store$doubleton_taxa <- doubletons
        data_store$problematic_taxa <- unique(c(singletons, doubletons))
        data_store$duplicate_rows <- dup_idx
        data_store$duplicate_taxa <- duplicate_taxa
      }, error = function(e) {
        output$problem_detection_output <- renderPrint({
          cat("Error:\n", e$message, "\n")
        })
      })
    }
  })
  
  observeEvent(input$remove_problems, {
    if (is.null(data_store$occurrence)) {
      output$removal_output <- renderPrint({
        cat("Error: Please load occurrence data first\n")
      })
    } else {
      tryCatch({
        occ_data <- data_store$occurrence
        tree <- data_store$tree
        removal_mode <- input$problematic_removal_mode %||% "singletons_doubletons"
        singletons <- data_store$singleton_taxa %||% character(0)
        doubletons <- data_store$doubleton_taxa %||% character(0)

        problematic <- switch(
          removal_mode,
          singletons_only = singletons,
          doubletons_only = doubletons,
          singletons_doubletons = unique(c(singletons, doubletons)),
          unique(c(singletons, doubletons))
        )

        original_count <- nrow(occ_data)
        occ_data_clean <- if (length(problematic) > 0) {
          occ_data[!(occ_data$spp %in% problematic), , drop = FALSE]
        } else {
          occ_data
        }
        removed_problematic_rows <- original_count - nrow(occ_data_clean)

        tree_tips_removed_problematic <- character(0)
        tree_tips_removed_tree_only <- character(0)
        taxa_data_only <- character(0)

        if (!is.null(tree) && nrow(occ_data_clean) > 0) {
          tree_clean <- tree

          tree_tips_removed_problematic <- intersect(problematic, tree_clean$tip.label)
          if (length(tree_tips_removed_problematic) > 0) {
            if (length(tree_tips_removed_problematic) >= length(tree_clean$tip.label)) {
              tree_clean <- NULL
            } else {
              tree_clean <- ape::drop.tip(tree_clean, tree_tips_removed_problematic)
            }
          }

          if (!is.null(tree_clean)) {
            taxa_data <- unique(as.character(occ_data_clean$spp))
            taxa_tree <- tree_clean$tip.label

            taxa_data_only <- setdiff(taxa_data, taxa_tree)
            if (length(taxa_data_only) > 0) {
              occ_data_clean <- occ_data_clean[!(occ_data_clean$spp %in% taxa_data_only), , drop = FALSE]
            }

            taxa_tree_only <- setdiff(tree_clean$tip.label, unique(as.character(occ_data_clean$spp)))
            tree_tips_removed_tree_only <- taxa_tree_only
            if (length(taxa_tree_only) > 0) {
              if (length(taxa_tree_only) >= length(tree_clean$tip.label)) {
                tree_clean <- NULL
              } else {
                tree_clean <- ape::drop.tip(tree_clean, taxa_tree_only)
              }
            }
          }

          if (nrow(occ_data_clean) == 0) {
            stop("All occurrences were removed after harmonizing data and tree. Choose a less restrictive option.")
          }
        } else {
          if (!is.null(tree)) {
            tree_tips_removed_problematic <- intersect(problematic, tree$tip.label)
            if (length(tree_tips_removed_problematic) > 0 && length(tree_tips_removed_problematic) < length(tree$tip.label)) {
              tree_clean <- ape::drop.tip(tree, tree_tips_removed_problematic)
            } else if (length(tree_tips_removed_problematic) >= length(tree$tip.label)) {
              tree_clean <- NULL
            } else {
              tree_clean <- tree
            }
          } else {
            tree_clean <- NULL
          }

          if (nrow(occ_data_clean) == 0) {
            stop("All occurrences were removed by the selected strategy. Choose a less restrictive option.")
          }
        }

        data_store$occurrence <- occ_data_clean
        data_store$tree <- tree_clean
        data_store$singleton_result <- NULL
        data_store$problematic_taxa <- NULL
        data_store$singleton_taxa <- NULL
        data_store$doubleton_taxa <- NULL
        data_store$duplicate_rows <- NULL
        data_store$duplicate_taxa <- NULL
        data_store$pres_abs <- NULL
        data_store$pres_abs_regular <- NULL
        data_store$pres_abs_irregular <- NULL
        data_store$mst_pres_abs <- NULL
        data_store$mst_context <- NULL

        output$removal_output <- renderPrint({
          cat("=== Removal Complete ===\n\n")
          cat("Selection:", removal_mode, "\n")
          cat("Removed taxa by selection:", if (length(problematic) == 0) "none" else paste(problematic, collapse = ", "), "\n")
          cat("Rows removed by selection:", removed_problematic_rows, "\n")
          cat("Data-only taxa removed during harmonization:", length(taxa_data_only), "\n")
          cat("Tree-only taxa removed during harmonization:", length(tree_tips_removed_tree_only), "\n")
          cat("Remaining rows:", nrow(occ_data_clean), "\n")
          if (!is.null(tree)) {
            cat("Tree tips removed by selection:", length(tree_tips_removed_problematic), "\n")
            cat("Tree tips remaining:", if (is.null(tree_clean)) 0 else length(tree_clean$tip.label), "\n")
          }
        })

        output$cleaned_data_summary <- renderPrint({
          cat("Cleaned Data Summary:\n")
          cat("Total occurrences:", nrow(occ_data_clean), "\n")
          cat("Total species:", length(unique(occ_data_clean$spp)), "\n")
          cat("Species list:", paste(unique(occ_data_clean$spp), collapse = ", "), "\n")
        })

        output$updated_tree_plot <- renderPlot({
          tree_display <- data_store$tree
          if (is.null(tree_display)) {
            plot(1, type = "n", main = "No tree available")
          } else {
            plot(tree_display, main = "Updated Phylogenetic Tree")
          }
        })
      }, error = function(e) {
        output$removal_output <- renderPrint({
          cat("Error:\n", e$message, "\n")
        })
      })
    }
  })

  observeEvent(input$remove_duplicates, {
    if (is.null(data_store$occurrence)) {
      output$duplicates_output <- renderPrint({
        cat("Error: Please load occurrence data first\n")
      })
    } else {
      tryCatch({
        occ_data <- data_store$occurrence
        
        # Check for duplicates - must have spp, long, lat columns
        if (!all(c("spp", "long", "lat") %in% names(occ_data))) {
          stop("Occurrence data must include columns spp, long and lat.")
        }
        
        # Convert to data frame and check for duplicates across ALL columns
        occ_data <- as.data.frame(occ_data)
        dup_idx <- duplicated(occ_data)
        duplicate_n <- sum(dup_idx)

        if (duplicate_n == 0) {
          output$duplicates_output <- renderPrint({
            cat("=== Duplicate Removal ===\n\n")
            cat("✓ No duplicate occurrence records were found.\n")
          })
          return()
        }

        duplicate_taxa <- sort(unique(occ_data$spp[dup_idx]))
        occ_clean <- occ_data[!dup_idx, , drop = FALSE]

        data_store$occurrence <- occ_clean
        data_store$problematic_taxa <- NULL
        data_store$singleton_taxa <- NULL
        data_store$doubleton_taxa <- NULL
        data_store$duplicate_rows <- NULL
        data_store$duplicate_taxa <- NULL
        data_store$singleton_result <- NULL

        # downstream results become stale after changing occurrence matrix
        data_store$pres_abs <- NULL
        data_store$pres_abs_regular <- NULL
        data_store$pres_abs_irregular <- NULL
        data_store$mst_pres_abs <- NULL
        data_store$mst_context <- NULL

        output$duplicates_output <- renderPrint({
          cat("=== Duplicate Removal Complete ===\n\n")
          cat("Removed duplicate occurrence records:", duplicate_n, "\n")
          cat("Affected taxa:", paste(duplicate_taxa, collapse = ", "), "\n")
          cat("Remaining occurrences:", nrow(occ_clean), "\n")
        })

        output$cleaned_data_summary <- renderPrint({
          cat("Cleaned Data Summary:\n")
          cat("Total occurrences:", nrow(occ_clean), "\n")
          cat("Total species:", length(unique(occ_clean$spp)), "\n")
          cat("Species list:", paste(unique(occ_clean$spp), collapse = ", "), "\n")
        })
      }, error = function(e) {
        output$duplicates_output <- renderPrint({
          cat("Error:\n", e$message, "\n")
        })
      })
    }
  })

  observeEvent(input$harmonize_tree_data, {
    if (is.null(data_store$occurrence)) {
      output$harmonization_output <- renderPrint({
        cat("Error: Please load occurrence data first\n")
      })
    } else if (is.null(data_store$tree)) {
      output$harmonization_output <- renderPrint({
        cat("No tree loaded. Nothing to harmonize on tree side.\n")
      })
    } else {
      tryCatch({
        occ_data <- data_store$occurrence
        tree <- data_store$tree
        
        # Get unique species from occurrence data
        taxa_in_data <- unique(occ_data$spp)
        taxa_in_tree <- tree$tip.label
        
        # Find mismatches
        taxa_tree_only <- setdiff(taxa_in_tree, taxa_in_data)
        taxa_data_only <- setdiff(taxa_in_data, taxa_in_tree)
        
        # Remove tree-only taxa from tree
        tree_clean <- tree
        if (length(taxa_tree_only) > 0) {
          if (length(taxa_tree_only) >= length(tree$tip.label)) {
            tree_clean <- NULL
          } else {
            tree_clean <- ape::drop.tip(tree, taxa_tree_only)
          }
        }
        
        # Remove data-only taxa from occurrence data
        if (is.null(tree_clean)) {
          occ_data_clean <- occ_data[0, , drop = FALSE]
        } else {
          occ_data_clean <- occ_data[occ_data$spp %in% tree_clean$tip.label, , drop = FALSE]
        }
        
        if (nrow(occ_data_clean) == 0) {
          stop("No overlapping taxa between occurrence data and tree. Harmonization would remove all occurrence rows.")
        }

        data_store$occurrence <- occ_data_clean
        data_store$tree <- tree_clean
        data_store$singleton_result <- NULL
        data_store$problematic_taxa <- NULL
        data_store$singleton_taxa <- NULL
        data_store$doubleton_taxa <- NULL
        data_store$duplicate_rows <- NULL
        data_store$duplicate_taxa <- NULL
        data_store$pres_abs <- NULL
        data_store$pres_abs_regular <- NULL
        data_store$pres_abs_irregular <- NULL
        data_store$mst_pres_abs <- NULL
        data_store$mst_context <- NULL
        
        # Verify harmonization with setdiff
        final_check <- if (!is.null(tree_clean)) {
          tree_not_data <- setdiff(tree_clean$tip.label, unique(occ_data_clean$spp))
          data_not_tree <- setdiff(unique(occ_data_clean$spp), tree_clean$tip.label)
          list(tree_not_data = tree_not_data, data_not_tree = data_not_tree)
        } else {
          "OK"
        }

        output$harmonization_output <- renderPrint({
          cat("=== Tree/Data Harmonization Complete ===\n\n")
          cat("Data-only taxa removed:", length(taxa_data_only), "\n")
          cat("Tree-only taxa removed:", length(taxa_tree_only), "\n")
          cat("Remaining occurrence rows:", nrow(occ_data_clean), "\n")
          cat("Remaining occurrence taxa:", length(unique(occ_data_clean$spp)), "\n")
          cat("Remaining tree tips:", if (is.null(tree_clean)) 0 else length(tree_clean$tip.label), "\n")
          cat("\n")
          if (identical(final_check, "OK")) {
            cat("✓ Verification: Tree and data are perfectly synchronized!\n")
          } else if (is.list(final_check)) {
            if (length(final_check$tree_not_data) == 0 && length(final_check$data_not_tree) == 0) {
              cat("✓ Verification: Tree and data are perfectly synchronized!\n")
            } else {
              cat("⚠ Verification result:\n")
              if (length(final_check$tree_not_data) > 0) {
                cat("  Tree taxa not in data:", paste(final_check$tree_not_data, collapse = ", "), "\n")
              }
              if (length(final_check$data_not_tree) > 0) {
                cat("  Data taxa not in tree:", paste(final_check$data_not_tree, collapse = ", "), "\n")
              }
            }
          }
        })

        output$cleaned_data_summary <- renderPrint({
          cat("Cleaned Data Summary:\n")
          cat("Total occurrences:", nrow(occ_data_clean), "\n")
          cat("Total species:", length(unique(occ_data_clean$spp)), "\n")
          cat("Species list:", paste(unique(occ_data_clean$spp), collapse = ", "), "\n")
        })

        output$updated_tree_plot <- renderPlot({
          tree_display <- data_store$tree
          if (is.null(tree_display)) {
            plot(1, type = "n", main = "No tree available")
          } else {
            plot(tree_display, main = "Updated Phylogenetic Tree")
          }
        })
      }, error = function(e) {
        output$harmonization_output <- renderPrint({
          cat("Error:\n", e$message, "\n")
        })
      })
    }
  })
  
  output$cleaned_data_summary <- renderPrint({
    cat("Load and process data to see summary\n")
  })

  output$duplicates_output <- renderPrint({
    cat("Detect problematic taxa first, then click 'Remove Duplicates' if needed.\n")
  })

  output$harmonization_output <- renderPrint({
    cat("Click 'Harmonize Tree <-> Data' to reconcile taxa between occurrence data and tree.\n")
  })
  
  output$updated_tree_plot <- renderPlot({
    plot(1, type = "n", main = "No tree loaded")
  })

  output$download_pruned_tree <- downloadHandler(
    filename = function() {
      tr <- data_store$tree
      stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
      if (is.null(tr)) {
        return(paste0("pruned_tree_unavailable_", stamp, ".txt"))
      }
      paste0("pruned_tree_", stamp, ".newick")
    },
    content = function(file) {
      tr <- data_store$tree
      if (is.null(tr)) {
        writeLines(
          c(
            "No pruned tree is currently available.",
            "Load a tree and run a pruning step in Data Preprocessing before downloading."
          ),
          con = file
        )
        return(invisible(NULL))
      }

      if (inherits(tr, "multiPhylo")) {
        if (length(tr) == 0) {
          writeLines("Tree object is empty.", con = file)
          return(invisible(NULL))
        }
        tr <- tr[[1]]
      }

      ape::write.tree(tr, file = file)
    }
  )
  

  # ===== RANGE EXTRAPOLATION TAB =====
  
  # Function to load shapefile from multiple files
  load_shapefile_from_files <- function(file_df) {
    tryCatch({
      # Find the .shp file (case-insensitive)
      shp_idx <- grep("\\.shp$", file_df$name, ignore.case = TRUE)
      if (length(shp_idx) == 0) {
        stop("No .shp file found. Please upload the .shp file.")
      }
      
      # Get base name from the .shp file (remove extension)
      shp_basename <- file_df$name[shp_idx[1]]
      shp_name <- sub("\\.[^.]*$", "", shp_basename)  # Remove any extension
      
      # Create a unique temporary directory for this shapefile
      temp_dir <- file.path(tempdir(), paste0("shp_", format(Sys.time(), "%s")))
      dir.create(temp_dir, showWarnings = FALSE)
      
      # Copy all related files to temp directory with same base name
      # Map of required extensions
      required_exts <- c(".shp", ".shx", ".dbf")
      optional_exts <- c(".prj", ".cpg")
      all_exts <- c(required_exts, optional_exts)
      
      files_copied <- list()
      for (i in seq_len(nrow(file_df))) {
        # Get extension (case-insensitive)
        file_name <- file_df$name[i]
        file_ext <- tolower(sub("^.*\\.", ".", file_name))
        
        # Check if this is a shapefile component
        if (file_ext %in% all_exts) {
          # Copy with lowercase extension
          new_name <- paste0(shp_name, file_ext)
          src_path <- file_df$datapath[i]
          dst_path <- file.path(temp_dir, new_name)
          
          if (file.copy(src_path, dst_path, overwrite = TRUE)) {
            files_copied[[file_ext]] <- TRUE
          }
        }
      }
      
      # Check if all required files were copied
      missing <- setdiff(required_exts, names(files_copied))
      if (length(missing) > 0) {
        stop(paste("Missing required files:", paste(missing, collapse = ", ")))
      }
      
      # Load the shapefile
      shp_path <- file.path(temp_dir, paste0(shp_name, ".shp"))
      
      if (!file.exists(shp_path)) {
        stop(paste("Shapefile not found at:", shp_path))
      }
      
      # Try loading with terra first
      if (requireNamespace("terra", quietly = TRUE)) {
        shape <- terra::vect(shp_path)
        return(shape)
      } else if (requireNamespace("sf", quietly = TRUE)) {
        shape <- sf::st_read(shp_path, quiet = TRUE)
        return(shape)
      } else if (requireNamespace("raster", quietly = TRUE)) {
        shape <- raster::shapefile(shp_path)
        return(shape)
      } else {
        stop("No spatial package available (terra, sf, or raster)")
      }
    }, error = function(e) {
      stop(paste("Error loading shapefile:", e$message))
    })
  }

  available_id_columns_from_upload <- function(file_df) {
    shp <- load_shapefile_from_files(file_df)
    shp_sf <- normalize_to_wgs84_sf(shp)
    cols <- setdiff(names(shp_sf), "geometry")
    if (length(cols) == 0) return(character(0))
    cols[sapply(cols, function(cc) sum(!is.na(shp_sf[[cc]])) > 0)]
  }

  observeEvent(input$irregular_bins_shapefile, {
    if (is.null(input$irregular_bins_shapefile) || nrow(input$irregular_bins_shapefile) == 0) {
      updateSelectInput(session, "irregular_bin_id_column", choices = c("(Auto-detect)" = ""), selected = "")
      return()
    }
    cols <- tryCatch(available_id_columns_from_upload(input$irregular_bins_shapefile), error = function(e) character(0))
    choices <- c("(Auto-detect)" = "", stats::setNames(cols, cols))
    updateSelectInput(session, "irregular_bin_id_column", choices = choices, selected = "")
  })

  observeEvent(input$irregular_richness_shapefile, {
    if (is.null(input$irregular_richness_shapefile) || nrow(input$irregular_richness_shapefile) == 0) {
      updateSelectInput(session, "irregular_richness_id_column", choices = c("(Auto-detect)" = ""), selected = "")
      return()
    }
    cols <- tryCatch(available_id_columns_from_upload(input$irregular_richness_shapefile), error = function(e) character(0))
    choices <- c("(Auto-detect)" = "", stats::setNames(cols, cols))
    updateSelectInput(session, "irregular_richness_id_column", choices = choices, selected = "")
  })

  observeEvent(input$points_irregular_bins_shapefile, {
    if (is.null(input$points_irregular_bins_shapefile) || nrow(input$points_irregular_bins_shapefile) == 0) {
      updateSelectInput(session, "points_irregular_bin_id_column", choices = c("(Auto-detect)" = ""), selected = "")
      return()
    }
    cols <- tryCatch(available_id_columns_from_upload(input$points_irregular_bins_shapefile), error = function(e) character(0))
    choices <- c("(Auto-detect)" = "", stats::setNames(cols, cols))
    updateSelectInput(session, "points_irregular_bin_id_column", choices = choices, selected = "")
  })

  compute_irregular_richness_from_layers <- function(loaded_shapefiles,
                                                     shapefile_info,
                                                     bins_shape,
                                                     bin_id_column = NULL,
                                                     occ_data = NULL) {
    if (is.null(loaded_shapefiles) || length(loaded_shapefiles) == 0) {
      stop("No extrapolated layers available for irregular-polygon richness.")
    }

    bins_sf <- safe_valid_sf(normalize_to_wgs84_sf(bins_shape))
    if (nrow(bins_sf) == 0) {
      stop("No valid geometries found in irregular polygons shapefile.")
    }

    detect_bin_col <- function(sf_obj, candidate) {
      if (!is.null(candidate) && nzchar(candidate) && candidate %in% names(sf_obj)) {
        return(candidate)
      }
      cols <- setdiff(names(sf_obj), "geometry")
      if (length(cols) == 0) {
        stop("No attribute columns found in irregular polygons shapefile.")
      }
      nn <- vapply(cols, function(cc) sum(!is.na(sf_obj[[cc]])), numeric(1))
      uniq <- vapply(cols, function(cc) length(unique(as.character(sf_obj[[cc]]))), numeric(1))
      score <- nn + uniq
      cols[which.max(score)]
    }

    bin_col <- detect_bin_col(bins_sf, bin_id_column)
    bins_sf[[bin_col]] <- as.character(bins_sf[[bin_col]])

    species_layers <- list()

    for (i in seq_along(loaded_shapefiles)) {
      layer_key <- names(loaded_shapefiles)[i]
      layer_info <- if (!is.null(shapefile_info)) shapefile_info[[layer_key]] else NULL
      species_name <- layer_species_name(layer_info, layer_key)
      if (!nzchar(species_name)) {
        next
      }

      shp_sf <- tryCatch(normalize_to_wgs84_sf(loaded_shapefiles[[i]]), error = function(e) NULL)
      if (is.null(shp_sf) || nrow(shp_sf) == 0) {
        next
      }

      shp_sf <- safe_valid_sf(shp_sf)
      if (nrow(shp_sf) == 0) {
        next
      }

      shp_sf <- sf::st_transform(shp_sf, sf::st_crs(bins_sf))
      shp_sf$species_id <- species_name
      species_layers[[length(species_layers) + 1]] <- shp_sf[, c("species_id", "geometry")]
    }

    if (length(species_layers) == 0) {
      stop("No valid extrapolated geometries were available for irregular-polygon intersection.")
    }

    species_sf <- do.call(rbind, species_layers)
    # Also include occurrence points if available
    if (!is.null(occ_data) && nrow(occ_data) > 0 && all(c("spp", "long", "lat") %in% names(occ_data))) {
      occ_points <- sf::st_as_sf(
        occ_data,
        coords = c("long", "lat"),
        crs = sf::st_crs(bins_sf)
      )
      occ_points$species_id <- as.character(occ_points$spp)
      occ_sf <- occ_points[, c("species_id", "geometry")]
      species_sf <- rbind(species_sf, occ_sf)
    }

    # Spatial intersection assignment analogous to st_join(pot_sf, morrone_sf)
    bins_joined <- sf::st_join(
      bins_sf[, c(bin_col, "geometry")],
      species_sf[, c("species_id", "geometry")],
      join = sf::st_intersects,
      left = TRUE
    )

    # Count occurrences separately (only from occ_data, not from extrapolated ranges)
    n_occ_per_bin <- if (!is.null(occ_data) && nrow(occ_data) > 0) {
      occ_points <- sf::st_as_sf(
        occ_data,
        coords = c("long", "lat"),
        crs = sf::st_crs(bins_sf)
      )
      occ_joined <- sf::st_join(
        bins_sf[, c(bin_col, "geometry")],
        occ_points[, c("geometry")],
        join = sf::st_intersects,
        left = TRUE
      )
      occ_joined %>%
        sf::st_drop_geometry() %>%
        dplyr::group_by(.data[[bin_col]]) %>%
        dplyr::summarise(n_occurrences = dplyr::n(), .groups = "drop")
    } else {
      data.frame(bin_id = unique(as.character(bins_sf[[bin_col]])), n_occurrences = 0L)
      names(data.frame(bin_id = unique(as.character(bins_sf[[bin_col]])), n_occurrences = 0L))[1] <- bin_col
    }
    
    species_per_bin <- bins_joined %>%
      sf::st_drop_geometry() %>%
      dplyr::filter(!is.na(species_id)) %>%
      dplyr::group_by(.data[[bin_col]]) %>%
      dplyr::summarise(
        n_species = dplyr::n_distinct(species_id),
        species_list = paste(sort(unique(species_id)), collapse = ", "),
        .groups = "drop"
      ) %>%
      dplyr::left_join(n_occ_per_bin, by = bin_col)

    names(species_per_bin)[1] <- "bin_id"
    species_per_bin$species_list[species_per_bin$species_list == ""] <- NA_character_

    bins_with_richness <- bins_sf %>%
      dplyr::left_join(species_per_bin, by = setNames("bin_id", bin_col)) %>%
      dplyr::mutate(
        n_species = ifelse(is.na(n_species), 0L, as.integer(n_species)),
        n_occurrences = ifelse(is.na(n_occurrences), 0L, as.integer(n_occurrences)),
        species_list = ifelse(is.na(species_list), "", species_list)
      )

    bin_id_mapping <- data.frame(
      bin_name = unique(as.character(bins_sf[[bin_col]])),
      stringsAsFactors = FALSE
    )
    bin_id_mapping$bin_number <- seq_len(nrow(bin_id_mapping))

    list(
      bins_richness = bins_with_richness,
      species_per_bin = species_per_bin,
      bin_id_mapping = bin_id_mapping,
      bin_id_column = bin_col
    )
  }

  # ============================================================================
  # Compute richness by extrapolation-polygon intersection (no grids)
  # This function recalculates the extrapolation geometry per species and
  # intersects it with the irregular polygons to determine presence.
  # Logic: if the extrapolation geometry (MST lines, convex hull, or buffer)
  # intersects a polygon, that species is present in that polygon.
  # Points are also intersected as fallback.
  # ============================================================================
  compute_richness_by_extrapolation_intersection <- function(occ_data,
                                                             bins_shape,
                                                             bin_id_column,
                                                             method = "convex_hull",
                                                             buffer_width_km = 50) {
    if (is.null(occ_data) || nrow(occ_data) == 0) {
      stop("No occurrence data available for richness calculation.")
    }
    if (!all(c("spp", "long", "lat") %in% names(occ_data))) {
      stop("Occurrence data must contain columns: spp, long, lat.")
    }

    # Prepare occurrence data
    dat <- data.frame(
      species = as.character(occ_data$spp),
      long = as.numeric(occ_data$long),
      lat = as.numeric(occ_data$lat),
      stringsAsFactors = FALSE
    )
    dat <- dat[stats::complete.cases(dat), , drop = FALSE]
    if (nrow(dat) == 0) stop("No valid occurrence points after filtering NAs.")

    occurrences_sf <- sf::st_as_sf(dat, coords = c("long", "lat"), crs = 4326)

    # Prepare bins
    bins_sf <- safe_valid_sf(normalize_to_wgs84_sf(bins_shape))
    if (nrow(bins_sf) == 0) stop("No valid geometries in irregular polygons shapefile.")

    # Detect bin ID column
    if (is.null(bin_id_column) || !nzchar(bin_id_column) || !(bin_id_column %in% names(bins_sf))) {
      cols <- setdiff(names(bins_sf), "geometry")
      if (length(cols) == 0) stop("No attribute columns in irregular polygons shapefile.")
      bin_id_column <- cols[1]
    }

    occurrences_transformed <- sf::st_transform(occurrences_sf, sf::st_crs(bins_sf))
    all_species <- sort(unique(dat$species))
    all_bins <- sort(unique(as.character(bins_sf[[bin_id_column]])))
    message(sprintf("[Richness] bins_sf has %d features, %d unique bin IDs. Occurrences: %d points, %d species. Method: %s",
                    nrow(bins_sf), length(all_bins), nrow(occurrences_transformed), length(all_species), method))

    # Initialise presence-absence matrix (rows = polygons, cols = species)
    pres_abs_matrix <- matrix(0,
      nrow = length(all_bins),
      ncol = length(all_species),
      dimnames = list(all_bins, all_species)
    )

    for (sp in all_species) {
      sp_occ <- occurrences_transformed[occurrences_transformed$species == sp, ]
      n_points <- nrow(sp_occ)

      extrapolation_sf <- NULL

      if (method == "mst" && n_points >= 2) {
        # Build MST lines
        sp_coords <- sf::st_coordinates(sp_occ)
        distances <- geosphere::distm(sp_coords, fun = geosphere::distHaversine)
        distances_km <- distances / 1000
        mst_result <- tryCatch(fossil::dino.mst(distances_km), error = function(e) NULL)
        if (!is.null(mst_result) && is.matrix(mst_result)) {
          mst_edges <- which(mst_result > 0, arr.ind = TRUE)
          if (!is.matrix(mst_edges)) mst_edges <- matrix(mst_edges, nrow = 1)
          mst_edges <- mst_edges[mst_edges[, 1] < mst_edges[, 2], , drop = FALSE]
          if (nrow(mst_edges) > 0) {
            mst_lines <- lapply(seq_len(nrow(mst_edges)), function(i) {
              sf::st_linestring(matrix(c(sp_coords[mst_edges[i, 1], ],
                                         sp_coords[mst_edges[i, 2], ]),
                                       nrow = 2, byrow = TRUE))
            })
            mst_geom <- sf::st_multilinestring(mst_lines)
            extrapolation_sf <- sf::st_sf(
              species = sp,
              geometry = sf::st_sfc(mst_geom, crs = sf::st_crs(bins_sf))
            )
          }
        }

      } else if (method == "convex_hull" && n_points >= 3) {
        # Build convex hull polygon
        hull_geom <- sf::st_convex_hull(sf::st_union(sp_occ))
        extrapolation_sf <- sf::st_sf(
          species = sp,
          geometry = sf::st_sfc(hull_geom, crs = sf::st_crs(bins_sf))
        )

      } else if (method == "buffer" && n_points >= 1) {
        # Build buffer polygon
        is_geographic <- sf::st_is_longlat(bins_sf)
        if (is_geographic) {
          sp_occ_proj <- sf::st_transform(sp_occ, 3857)
          buffer_geom <- sf::st_buffer(sf::st_union(sp_occ_proj), dist = buffer_width_km * 1000)
          buffer_sf <- sf::st_sf(species = sp, geometry = sf::st_sfc(buffer_geom, crs = 3857))
          extrapolation_sf <- sf::st_transform(buffer_sf, sf::st_crs(bins_sf))
        } else {
          buffer_geom <- sf::st_buffer(sf::st_union(sp_occ), dist = buffer_width_km * 1000)
          extrapolation_sf <- sf::st_sf(
            species = sp,
            geometry = sf::st_sfc(buffer_geom, crs = sf::st_crs(bins_sf))
          )
        }
      }

      # Intersect extrapolation geometry with bins (using st_join like the working rotina)
      bins_with_extrap <- character(0)
      if (!is.null(extrapolation_sf)) {
        extrap_join <- sf::st_join(bins_sf, extrapolation_sf, join = sf::st_intersects)
        bins_with_extrap <- unique(extrap_join[[bin_id_column]][!is.na(extrap_join$species)])
      }

      # Intersect occurrence points with bins (using st_join)
      point_join <- sf::st_join(bins_sf, sp_occ, join = sf::st_intersects)
      bins_with_points <- unique(point_join[[bin_id_column]][!is.na(point_join$species)])

      # Combine: presence = extrapolation OR points
      bins_with_presence <- sort(unique(c(bins_with_extrap, bins_with_points)))
      bins_with_presence <- bins_with_presence[!is.na(bins_with_presence)]

      for (bin_name in bins_with_presence) {
        if (bin_name %in% rownames(pres_abs_matrix)) {
          pres_abs_matrix[bin_name, sp] <- 1
        }
      }
    }

    # Clean matrix: remove empty rows and columns
    pres_abs_clean <- pres_abs_matrix[!is.na(rownames(pres_abs_matrix)), , drop = FALSE]
    pres_abs_clean <- pres_abs_clean[rowSums(pres_abs_clean) > 0, , drop = FALSE]
    col_sums <- colSums(pres_abs_clean)
    pres_abs_clean <- pres_abs_clean[, col_sums > 0, drop = FALSE]

    # Calculate richness per bin
    richness_per_bin <- data.frame(
      bin_id = rownames(pres_abs_clean),
      n_species = as.integer(rowSums(pres_abs_clean)),
      species_list = apply(pres_abs_clean, 1, function(row) {
        paste(sort(names(row)[row == 1]), collapse = ", ")
      }),
      stringsAsFactors = FALSE
    )

    # Create bins_richness sf object for Leaflet
    bins_sf[[bin_id_column]] <- as.character(bins_sf[[bin_id_column]])
    # Rename richness_per_bin$bin_id to match the bin_id_column name for a clean join
    richness_for_join <- richness_per_bin
    names(richness_for_join)[names(richness_for_join) == "bin_id"] <- bin_id_column
    bins_with_richness <- tryCatch({
      merged <- dplyr::left_join(bins_sf, richness_for_join, by = bin_id_column)
      merged$n_species <- ifelse(is.na(merged$n_species), 0L, as.integer(merged$n_species))
      merged$species_list <- ifelse(is.na(merged$species_list), "", merged$species_list)
      merged
    }, error = function(e) {
      # Fallback: add richness columns manually via match
      idx <- match(bins_sf[[bin_id_column]], richness_per_bin$bin_id)
      bins_sf$n_species <- ifelse(is.na(idx), 0L, richness_per_bin$n_species[idx])
      bins_sf$species_list <- ifelse(is.na(idx), "", richness_per_bin$species_list[idx])
      bins_sf
    })

    # Species per bin summary
    species_per_bin <- richness_per_bin[richness_per_bin$n_species > 0, , drop = FALSE]

    # Bin ID mapping
    bin_id_mapping <- data.frame(
      bin_name = all_bins,
      bin_number = seq_along(all_bins),
      stringsAsFactors = FALSE
    )

    list(
      bins_richness = bins_with_richness,
      species_per_bin = species_per_bin,
      bin_id_mapping = bin_id_mapping,
      bin_id_column = bin_id_column,
      pres_abs_matrix = pres_abs_clean
    )
  }

  build_points_presence_absence <- function(occ_data, shape_file, grid_res) {
    if (is.null(occ_data) || nrow(occ_data) == 0) {
      stop("No occurrence points available to build point-based matrix.")
    }

    if (!all(c("spp", "long", "lat") %in% names(occ_data))) {
      stop("Occurrence data must contain columns: spp, long, lat.")
    }

    study_sf <- safe_valid_sf(normalize_to_wgs84_sf(shape_file))
    if (nrow(study_sf) == 0) {
      stop("Study area has no valid geometry for point-based matrix generation.")
    }

    occ_df <- data.frame(
      spp = as.character(occ_data$spp),
      long = as.numeric(occ_data$long),
      lat = as.numeric(occ_data$lat),
      stringsAsFactors = FALSE
    )
    occ_df <- occ_df[stats::complete.cases(occ_df), , drop = FALSE]
    if (nrow(occ_df) == 0) {
      stop("No valid occurrence points remained after filtering NAs.")
    }

    occ_sf <- sf::st_as_sf(occ_df, coords = c("long", "lat"), crs = 4326)
    occ_sf <- sf::st_transform(occ_sf, sf::st_crs(study_sf))

    within_idx <- sf::st_intersects(occ_sf, sf::st_geometry(study_sf), sparse = TRUE)
    keep_occ <- lengths(within_idx) > 0
    occ_sf <- occ_sf[keep_occ, , drop = FALSE]
    if (nrow(occ_sf) == 0) {
      stop("No occurrence points fall inside the study area shapefile.")
    }

    grid_sf <- build_regular_grid_sf(shape_file = shape_file, grid_res = grid_res)

    grid_hits <- sf::st_intersects(occ_sf, sf::st_geometry(grid_sf), sparse = TRUE)
    point_grid <- vapply(grid_hits, function(ids) if (length(ids) > 0) ids[1] else NA_integer_, integer(1))

    point_df <- data.frame(
      spp = as.character(occ_sf$spp),
      grid_id = point_grid,
      stringsAsFactors = FALSE
    )
    point_df <- point_df[!is.na(point_df$grid_id), , drop = FALSE]

    if (nrow(point_df) == 0) {
      stop("Could not assign occurrence points to grid cells.")
    }

    all_species <- sort(unique(point_df$spp))
    all_bins <- sort(unique(grid_sf$grid_id))

    pres_abs <- matrix(
      0,
      nrow = length(all_bins),
      ncol = length(all_species),
      dimnames = list(as.character(all_bins), all_species)
    )

    for (i in seq_len(nrow(point_df))) {
      pres_abs[as.character(point_df$grid_id[i]), point_df$spp[i]] <- 1
    }

    occupied_grid <- grid_sf[grid_sf$grid_id %in% unique(point_df$grid_id), c("grid_id", "geometry")]

    pres_abs <- rbind(pres_abs, ROOT = rep(0, ncol(pres_abs)))
    list(
      pres_abs = pres_abs,
      geometry = occupied_grid
    )
  }

  build_occurrence_irregular_matrix <- function(occ_data, bins_shape, bin_col, mode = c("direct", "grid_overlay"), grid_res = NULL) {
    mode <- match.arg(mode)

    bins_sf <- safe_valid_sf(normalize_to_wgs84_sf(bins_shape))
    if (!(bin_col %in% names(bins_sf))) {
      stop("Invalid irregular polygon ID column for occurrence workflow.")
    }

    occ_df <- data.frame(
      spp = as.character(occ_data$spp),
      long = as.numeric(occ_data$long),
      lat = as.numeric(occ_data$lat),
      stringsAsFactors = FALSE
    )
    occ_df <- occ_df[stats::complete.cases(occ_df), , drop = FALSE]
    if (nrow(occ_df) == 0) stop("No valid occurrence points remained after filtering NAs.")

    occ_sf <- sf::st_as_sf(occ_df, coords = c("long", "lat"), crs = 4326)
    occ_sf <- sf::st_transform(occ_sf, sf::st_crs(bins_sf))

    all_bins <- sort(unique(as.character(bins_sf[[bin_col]])))
    all_species <- sort(unique(occ_df$spp))

    if (mode == "direct") {
      occ_bins <- sf::st_join(occ_sf, bins_sf[, c(bin_col, "geometry")], join = sf::st_intersects, left = FALSE)
      if (nrow(occ_bins) == 0) stop("No occurrence points intersect the uploaded irregular polygons.")

      pairs <- unique(data.frame(
        bin_id = as.character(occ_bins[[bin_col]]),
        spp = as.character(occ_bins$spp),
        stringsAsFactors = FALSE
      ))

      bin_summary <- occ_bins %>%
        sf::st_drop_geometry() %>%
        dplyr::group_by(.data[[bin_col]]) %>%
        dplyr::summarise(
          n_species = dplyr::n_distinct(spp),
          n_occurrences = dplyr::n(),
          species_list = paste(sort(unique(spp)), collapse = ", "),
          .groups = "drop"
        )
    } else {
      if (is.null(grid_res) || !is.finite(grid_res) || grid_res <= 0) {
        stop("Grid resolution must be > 0 for irregular polygons + regular grid workflow.")
      }

      bb <- sf::st_bbox(bins_sf)
      grid_r <- raster::raster(
        xmn = bb["xmin"],
        xmx = bb["xmax"],
        ymn = bb["ymin"],
        ymx = bb["ymax"],
        resolution = c(grid_res, grid_res),
        crs = sp::CRS("+proj=longlat +datum=WGS84")
      )

      grid_sf <- sf::st_as_sf(raster::rasterToPolygons(grid_r))
      grid_sf$grid_id <- seq_len(nrow(grid_sf))

      grid_keep <- lengths(sf::st_intersects(grid_sf, sf::st_geometry(bins_sf))) > 0
      grid_sf <- grid_sf[grid_keep, , drop = FALSE]
      if (nrow(grid_sf) == 0) stop("No regular grid cells intersect the uploaded irregular polygons.")

      point_grid_hits <- sf::st_intersects(occ_sf, sf::st_geometry(grid_sf), sparse = TRUE)
      point_grid <- vapply(point_grid_hits, function(ids) {
        if (length(ids) > 0) grid_sf$grid_id[ids[1]] else NA_integer_
      }, integer(1))

      point_grid_df <- data.frame(
        spp = as.character(occ_sf$spp),
        grid_id = point_grid,
        stringsAsFactors = FALSE
      )
      point_grid_df <- point_grid_df[!is.na(point_grid_df$grid_id), , drop = FALSE]
      if (nrow(point_grid_df) == 0) stop("No occurrence points were assigned to regular grid cells inside irregular polygons.")

      grid_points <- suppressWarnings(sf::st_point_on_surface(grid_sf))
      grid_bins <- sf::st_join(
        grid_points,
        bins_sf[, c(bin_col, "geometry")],
        join = sf::st_within,
        left = TRUE
      )

      missing_bin <- is.na(grid_bins[[bin_col]])
      if (any(missing_bin)) {
        fallback <- sf::st_join(
          grid_points[missing_bin, , drop = FALSE],
          bins_sf[, c(bin_col, "geometry")],
          join = sf::st_intersects,
          left = TRUE,
          largest = TRUE
        )
        grid_bins[[bin_col]][missing_bin] <- fallback[[bin_col]]
      }

      grid_bin_map <- data.frame(
        grid_id = grid_sf$grid_id,
        bin_id = as.character(grid_bins[[bin_col]]),
        stringsAsFactors = FALSE
      )
      grid_bin_map <- grid_bin_map[!is.na(grid_bin_map$bin_id), , drop = FALSE]

      point_grid_df <- dplyr::inner_join(point_grid_df, grid_bin_map, by = "grid_id")
      if (nrow(point_grid_df) == 0) stop("No grid cells with occurrences could be linked to irregular polygons.")

      pairs <- unique(data.frame(
        bin_id = point_grid_df$bin_id,
        spp = point_grid_df$spp,
        stringsAsFactors = FALSE
      ))

      bin_summary <- point_grid_df %>%
        dplyr::group_by(bin_id) %>%
        dplyr::summarise(
          n_species = dplyr::n_distinct(spp),
          n_occurrences = dplyr::n_distinct(grid_id),
          species_list = paste(sort(unique(spp)), collapse = ", "),
          .groups = "drop"
        )
      names(bin_summary)[1] <- bin_col
    }

    pres_abs <- matrix(0, nrow = length(all_bins), ncol = length(all_species), dimnames = list(all_bins, all_species))
    if (nrow(pairs) > 0) {
      for (i in seq_len(nrow(pairs))) {
        b <- pairs$bin_id[i]
        s <- pairs$spp[i]
        if (!is.na(b) && !is.na(s) && b %in% rownames(pres_abs) && s %in% colnames(pres_abs)) {
          pres_abs[b, s] <- 1
        }
      }
    }
    pres_abs <- rbind(pres_abs, ROOT = rep(0, ncol(pres_abs)))

    bin_summary <- as.data.frame(bin_summary)
    names(bin_summary)[1] <- bin_col
    bins_with_richness <- bins_sf %>%
      dplyr::left_join(bin_summary, by = bin_col) %>%
      dplyr::mutate(
        n_species = ifelse(is.na(n_species), 0L, as.integer(n_species)),
        n_occurrences = ifelse(is.na(n_occurrences), 0L, as.integer(n_occurrences)),
        species_list = ifelse(is.na(species_list), "", species_list)
      )

    species_per_bin <- bins_with_richness %>%
      sf::st_drop_geometry() %>%
      dplyr::select(dplyr::all_of(bin_col), n_species, n_occurrences, species_list)

    bin_id_mapping <- data.frame(bin_name = all_bins, stringsAsFactors = FALSE)
    bin_id_mapping$bin_number <- seq_len(nrow(bin_id_mapping))

    list(
      pres_abs = pres_abs,
      bins_richness = bins_with_richness,
      species_per_bin = species_per_bin,
      bin_id_mapping = bin_id_mapping,
      bin_id_column = bin_col,
      geometry = bins_with_richness
    )
  }

  aggregate_regular_matrix_to_irregular_bins <- function(pres_abs, study_shape, bins_shape, bin_col, grid_res) {
    if (is.null(pres_abs) || !is.matrix(pres_abs)) {
      stop("Regular-grid matrix is missing or invalid for irregular aggregation.")
    }
    if (is.null(grid_res) || !is.finite(grid_res) || grid_res <= 0) {
      stop("Grid resolution must be > 0 to aggregate matrix by irregular polygons.")
    }

    bins_sf <- safe_valid_sf(normalize_to_wgs84_sf(bins_shape))
    if (!(bin_col %in% names(bins_sf))) {
      stop("Invalid irregular polygon ID column for matrix aggregation.")
    }

    study_sf <- safe_valid_sf(normalize_to_wgs84_sf(study_shape))
    if (nrow(study_sf) == 0) {
      stop("Study-area shapefile has no valid geometry for irregular aggregation.")
    }

    mat <- pres_abs
    if ("ROOT" %in% rownames(mat)) {
      mat <- mat[rownames(mat) != "ROOT", , drop = FALSE]
    }
    if (nrow(mat) == 0 || ncol(mat) == 0) {
      stop("No matrix content available after removing ROOT for irregular aggregation.")
    }

    cell_ids <- suppressWarnings(as.integer(rownames(mat)))
    if (any(is.na(cell_ids))) {
      stop("Current matrix rows are not regular-grid cell IDs, so irregular aggregation is not possible for this run.")
    }

    study_sp <- as(study_sf, "Spatial")
    mask_raster <- raster::raster(
      raster::extent(study_sp),
      resolution = c(grid_res, grid_res),
      crs = sp::CRS("+proj=longlat +datum=WGS84")
    )
    area_raster <- raster::rasterize(study_sp, mask_raster)
    area_raster <- raster::merge(area_raster, mask_raster)

    max_cell <- raster::ncell(area_raster)
    in_bounds <- cell_ids >= 1 & cell_ids <= max_cell
    if (!all(in_bounds)) {
      mat <- mat[in_bounds, , drop = FALSE]
      cell_ids <- cell_ids[in_bounds]
    }
    if (nrow(mat) == 0) {
      stop("No matrix cells could be aligned with the generated regular grid.")
    }

    grid_sp <- raster::rasterToPolygons(area_raster)
    grid_sf <- sf::st_as_sf(grid_sp)
    grid_centers <- sf::st_coordinates(sf::st_centroid(grid_sf$geometry))
    grid_sf$grid_id <- raster::cellFromXY(area_raster, grid_centers)
    grid_sf <- grid_sf[!is.na(grid_sf$grid_id) & grid_sf$grid_id %in% unique(cell_ids), c("grid_id", "geometry")]

    if (nrow(grid_sf) == 0) {
      stop("No regular-grid polygons could be recovered for matrix aggregation.")
    }

    grid_points <- suppressWarnings(sf::st_centroid(grid_sf))
    grid_bins <- sf::st_join(
      grid_points,
      bins_sf[, c(bin_col, "geometry")],
      join = sf::st_within,
      left = TRUE
    )

    missing_bin <- is.na(grid_bins[[bin_col]])
    if (any(missing_bin)) {
      fallback <- sf::st_join(
        grid_points[missing_bin, , drop = FALSE],
        bins_sf[, c(bin_col, "geometry")],
        join = sf::st_intersects,
        left = TRUE,
        largest = TRUE
      )
      grid_bins[[bin_col]][missing_bin] <- fallback[[bin_col]]
    }

    grid_bin_map <- unique(data.frame(
      grid_id = as.integer(grid_bins$grid_id),
      bin_id = as.character(grid_bins[[bin_col]]),
      stringsAsFactors = FALSE
    ))
    grid_bin_map <- grid_bin_map[!is.na(grid_bin_map$grid_id) & !is.na(grid_bin_map$bin_id), , drop = FALSE]

    if (nrow(grid_bin_map) == 0) {
      stop("No matrix grid cells intersect the uploaded irregular polygons.")
    }

    mat_df <- as.data.frame(mat, stringsAsFactors = FALSE)
    mat_df$grid_id <- cell_ids
    mat_df <- dplyr::left_join(mat_df, grid_bin_map, by = "grid_id")
    mat_df <- mat_df[!is.na(mat_df$bin_id), , drop = FALSE]

    if (nrow(mat_df) == 0) {
      stop("No grid cells from the matrix could be assigned to irregular polygons.")
    }

    all_bins <- sort(unique(as.character(bins_sf[[bin_col]])))
    all_species <- colnames(mat)

    pres_abs_irregular <- matrix(
      0,
      nrow = length(all_bins),
      ncol = length(all_species),
      dimnames = list(all_bins, all_species)
    )

    by_bin <- split(mat_df, mat_df$bin_id)
    for (bin_name in names(by_bin)) {
      block <- by_bin[[bin_name]][, all_species, drop = FALSE]
      pres_abs_irregular[bin_name, ] <- as.integer(colSums(as.matrix(block), na.rm = TRUE) > 0)
    }

    pres_abs_irregular <- rbind(pres_abs_irregular, ROOT = rep(0, ncol(pres_abs_irregular)))

    agg_no_root <- pres_abs_irregular[rownames(pres_abs_irregular) != "ROOT", , drop = FALSE]
    species_list <- vapply(seq_len(nrow(agg_no_root)), function(i) {
      spp <- colnames(agg_no_root)[agg_no_root[i, ] > 0]
      if (length(spp) == 0) "" else paste(spp, collapse = ", ")
    }, character(1))

    n_occ_per_bin <- vapply(all_bins, function(x) {
      length(unique(mat_df$grid_id[mat_df$bin_id == x]))
    }, integer(1))

    species_per_bin <- data.frame(
      n_species = as.integer(rowSums(agg_no_root, na.rm = TRUE)),
      n_occurrences = as.integer(n_occ_per_bin),
      species_list = species_list,
      stringsAsFactors = FALSE
    )
    species_per_bin[[bin_col]] <- rownames(agg_no_root)
    species_per_bin <- species_per_bin[, c(bin_col, "n_species", "n_occurrences", "species_list")]

    bins_with_richness <- bins_sf %>%
      dplyr::left_join(species_per_bin, by = bin_col) %>%
      dplyr::mutate(
        n_species = ifelse(is.na(n_species), 0L, as.integer(n_species)),
        n_occurrences = ifelse(is.na(n_occurrences), 0L, as.integer(n_occurrences)),
        species_list = ifelse(is.na(species_list), "", species_list)
      )

    bin_id_mapping <- data.frame(bin_name = all_bins, stringsAsFactors = FALSE)
    bin_id_mapping$bin_number <- seq_len(nrow(bin_id_mapping))

    list(
      pres_abs = pres_abs_irregular,
      bins_richness = bins_with_richness,
      species_per_bin = species_per_bin,
      bin_id_mapping = bin_id_mapping,
      bin_id_column = bin_col,
      geometry = bins_with_richness
    )
  }

  # Update taxa choices when data is loaded
  observe({
    taxa_from_occ <- if (!is.null(data_store$occurrence)) unique(data_store$occurrence$spp) else character(0)

    taxa_from_layers <- character(0)
    if (!is.null(data_store$shapefile_info) && length(data_store$shapefile_info) > 0) {
      taxa_from_layers <- unique(vapply(data_store$shapefile_info, function(info) {
        sp <- info$species_id %||% NA_character_
        ifelse(is.na(sp), "", as.character(sp))
      }, character(1)))
      taxa_from_layers <- taxa_from_layers[nzchar(taxa_from_layers)]
    }

    taxa_list <- sort(unique(c(taxa_from_occ, taxa_from_layers)))

    updateSelectizeInput(session, "mst_taxa_select", choices = taxa_from_occ)
  })

  observe({
    if (!is.null(data_store$tree)) {
      n_tips <- ape::Ntip(data_store$tree)
      n_nodes <- data_store$tree$Nnode
      if (!is.null(n_nodes) && n_nodes > 0) {
        internal_nodes <- as.character((n_tips + 1):(n_tips + n_nodes))
        updateSelectizeInput(session, "mst_node_ids", choices = internal_nodes, selected = character(0))
        updateSelectizeInput(session, "clade_node_id", choices = internal_nodes, selected = character(0))
      } else {
        updateSelectizeInput(session, "mst_node_ids", choices = character(0), selected = character(0))
        updateSelectizeInput(session, "clade_node_id", choices = character(0), selected = character(0))
      }
    } else {
      updateSelectizeInput(session, "mst_node_ids", choices = character(0), selected = character(0))
      updateSelectizeInput(session, "clade_node_id", choices = character(0), selected = character(0))
    }
  })

  output$clade_filter_status <- renderPrint({
    if (!isTRUE(input$use_clade_filter)) {
      cat("Clade filter is disabled.\n")
      return()
    }
    if (is.null(data_store$tree)) {
      cat("Load a phylogenetic tree to enable clade filtering.\n")
      return()
    }
    if (is.null(input$clade_node_id) || !nzchar(input$clade_node_id)) {
      cat("Select an internal node to filter taxa for extrapolation.\n")
      return()
    }

    node_num <- suppressWarnings(as.integer(input$clade_node_id))
    if (is.na(node_num)) {
      cat("Invalid node ID.\n")
      return()
    }

    n_tips <- ape::Ntip(data_store$tree)
    n_nodes <- data_store$tree$Nnode
    valid_internal <- (n_tips + 1):(n_tips + n_nodes)
    if (!(node_num %in% valid_internal)) {
      cat("Selected node is not a valid internal node.\n")
      return()
    }

    clade_tree <- ape::extract.clade(data_store$tree, node = node_num)
    clade_tips <- clade_tree$tip.label

    cat("Clade filter enabled\n")
    cat("Node:", node_num, "\n")
    cat("Descendant taxa:", length(clade_tips), "\n")
  })
  
  # Render tree with node numbers for MST node selection
  output$mst_tree_plot <- renderPlot({
    if (is.null(data_store$tree)) {
      plot(1, type = "n", main = "No tree loaded", axes = FALSE, xlab = "", ylab = "")
      text(1, 1, "Please load a phylogenetic tree in Step 1", cex = 1.2)
    } else {
      tree <- data_store$tree
      
      # Plot tree with nice styling
      par(mar = c(2.5, 1.5, 5, 1))
      phytools::plotTree(tree, fsize = 1.05, lwd = 1.8, color = "#1f1f1f", 
                         offset = 0.7, main = "Phylogenetic Tree with Node Numbers")
      
      # Add node labels
      n_tips <- ape::Ntip(tree)
      n_nodes <- tree$Nnode
      all_nodes <- 1:(n_tips + n_nodes)
      
      # Only label internal nodes to avoid cluttering
      internal_nodes <- (n_tips + 1):(n_tips + n_nodes)
      
      phytools::labelnodes(text = internal_nodes, node = internal_nodes,
                           interactive = FALSE, cex = 1.15,
                           circle.exp = 1.7, col = "white", bg = "#a61c1c")
      
      legend("bottomleft", legend = "Internal Nodes", pch = 21, 
             pt.bg = "#d9534f", col = "white", pt.cex = 2.2, bty = "n")
    }
  })

  # Handle shapefile upload
  observeEvent(input$load_shapefile, {
    tryCatch({
      if (is.null(input$study_area_shapefile) || nrow(input$study_area_shapefile) == 0) {
        output$shapefile_status <- renderPrint({
          cat("No shapefile loaded\n")
        })
      } else {
        # Load shapefile from multiple files
        shape <- load_shapefile_from_files(input$study_area_shapefile)
        data_store$study_area_shapefile <- shape
        # Keep the original layer so the crop tool can be applied or undone at any time
        data_store$study_area_shapefile_original <- shape
        data_store$study_area_shapefile_cropped <- NULL
        data_store$study_area_crop_info <- NULL
        
        # Extract available columns from shapefile
        shapefile_columns <- names(as.data.frame(shape))
        # Remove geometry column if present
        shapefile_columns <- shapefile_columns[shapefile_columns != "geom"]
        
        # Update column choices for irregular polygon dropdowns
        shiny::updateSelectInput(session, "points_irregular_bin_id_column",
                                choices = c("(Auto-detect)" = "", shapefile_columns))
        shiny::updateSelectInput(session, "irregular_richness_id_column",
                                choices = c("(Auto-detect)" = "", shapefile_columns))
        
        output$shapefile_status <- renderText({
          file_list <- paste(sapply(seq_len(nrow(input$study_area_shapefile)), function(i) {
            paste0("<small>✓ ", input$study_area_shapefile$name[i], "</small>")
          }), collapse = "<br/>")
          
          paste0(
            "<div style='display: flex; align-items: flex-start; gap: 12px;'>",
            "<div style='width: 40px; height: 40px; background-color: #28a745; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-size: 24px; font-weight: bold; flex-shrink: 0;'>✓</div>",
            "<div>",
            "<strong style='color: #28a745; font-size: 16px;'>Shapefile loaded successfully!</strong><br/>",
            "<small style='color: #666;'>Files uploaded: ", nrow(input$study_area_shapefile), "</small><br/>",
            file_list,
            "</div>",
            "</div>"
          )
        })
      }
    }, error = function(e) {
      output$shapefile_status <- renderText({
        paste0(
          "<div style='display: flex; align-items: flex-start; gap: 12px;'>",
          "<div style='width: 40px; height: 40px; background-color: #dc3545; border-radius: 50%; display: flex; align-items: center; justify-content: center; color: white; font-size: 24px; font-weight: bold; flex-shrink: 0;'>✗</div>",
          "<div>",
          "<strong style='color: #dc3545; font-size: 16px;'>Error loading shapefile:</strong><br/>",
          "<small style='color: #666;'>", e$message, "</small><br/><br/>",
          "<strong style='color: #666; font-size: 14px;'>Troubleshooting:</strong><br/>",
          "<small style='color: #666;'>1. Make sure you selected ALL files together (use Ctrl+Click)<br/>",
          "2. Required files: .shp, .shx, .dbf<br/>",
          "3. All files must have the SAME base name (e.g., America_Sul.*)<br/>",
          "4. Try uploading again with all files selected at once</small>",
          "</div>",
          "</div>"
        )
      })
    })
  })

  observeEvent(input$plot_points_only, {
    if (is.null(data_store$occurrence) || nrow(data_store$occurrence) == 0) {
      reset_extrap_log("Points-only map not started: occurrence data is missing.")
      output$extrap_status <- renderPrint({
        cat("Error: Please load occurrence data first\n")
      })
      return(invisible(NULL))
    }

    tryCatch({
      run_started_at <- Sys.time()
      reset_extrap_log(c(
        "=== Points-Only Map Log ===",
        paste0("Started: ", format(run_started_at, "%Y-%m-%d %H:%M:%S"))
      ))

      occ_data <- data_store$occurrence
      tree <- data_store$tree

      if (isTRUE(input$use_clade_filter)) {
        clade_subset <- extract_clade_subset(
          occ_data = occ_data,
          tree = tree,
          node_id = input$clade_node_id
        )
        occ_data <- clade_subset$occurrence
        tree <- clade_subset$tree
        append_extrap_log(paste0("Clade filter active (node ", clade_subset$node, ")."))
        append_extrap_log(paste0("Rows after clade filter: ", nrow(occ_data)))
      }

      data_store$analysis_occurrence <- occ_data
      data_store$analysis_tree <- tree
      data_store$loaded_shapefiles <- list()
      data_store$loaded_rasters <- list()
      data_store$shapefile_info <- list()
      data_store$regular_grid_all_sf <- NULL
      data_store$regular_grid_presence_sf <- NULL
      data_store$regular_grid_presence_points_sf <- NULL
      data_store$regular_grid_presence_extrap_sf <- NULL
      data_store$regular_grid_presence_points_by_taxon <- list()
      data_store$regular_grid_presence_extrap_by_taxon <- list()
      data_store$regular_grid_presence_extrap_label <- NULL
      data_store$regular_grid_presence_by_taxon <- list()
      data_store$irregular_polygon_grids_by_taxon <- list()
      data_store$regular_grid_res <- NULL
      data_store$last_extrap_started_at <- NULL
      data_store$visual_layers_method <- "occurrence_only"
      data_store$last_extrap_started_at <- run_started_at
      data_store$last_extrap_taxa <- unique(as.character(occ_data$spp))
      distribution_visible_groups(NULL)

      ensure_species_palette(extra_species = unique(as.character(occ_data$spp)))

      append_extrap_log("Loaded occurrence points directly into visualization map.")
      append_extrap_log("No extrapolation was executed.")
      append_extrap_log(paste0("Finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

      output$extrap_status <- renderPrint({
        cat("✓ Points loaded for visualization (no extrapolation)\n")
        cat("Rows:", nrow(occ_data), "\n")
        cat("Species:", length(unique(occ_data$spp)), "\n")
        cat("Map mode: occurrence points only\n")
      })
    }, error = function(e) {
      append_extrap_log(paste0("[error] ", e$message))
      output$extrap_status <- renderPrint({
        cat("Error loading points-only map:\n", e$message, "\n")
      })
    })
  })
  
  observeEvent(input$run_extrap, {
    if (is.null(data_store$occurrence)) {
      reset_extrap_log("No run started: occurrence data is missing.")
      output$extrap_status <- renderPrint({
        cat("Error: Please load occurrence data first\n")
      })
    } else {
      tryCatch({
        run_started_at <- Sys.time()
        reset_extrap_log(c(
          "=== Range Extrapolation Log ===",
          paste0("Started: ", format(run_started_at, "%Y-%m-%d %H:%M:%S"))
        ))

        # Use already preprocessed data from the preprocessing tab
        occ_data <- data_store$occurrence
        tree <- data_store$tree
        append_extrap_log(paste0("Loaded occurrence rows: ", nrow(occ_data)))
        append_extrap_log(paste0("Loaded occurrence taxa: ", length(unique(occ_data$spp))))
        append_extrap_log(paste0("Tree loaded: ", if (is.null(tree)) "no" else paste0("yes (", length(tree$tip.label), " tips)")))
        
        # Data should already be cleaned from preprocessing tab
        if (is.null(occ_data) || nrow(occ_data) == 0) {
          append_extrap_log("No occurrence data available after preprocessing.")
          output$extrap_status <- renderPrint({
            cat("Error: No occurrence data available. Please run Data Preprocessing first.
")
          })
          return()
        }

        if (isTRUE(input$use_clade_filter)) {
          clade_subset <- extract_clade_subset(
            occ_data = occ_data,
            tree = tree,
            node_id = input$clade_node_id
          )
          occ_data <- clade_subset$occurrence
          tree <- clade_subset$tree
          append_extrap_log(paste0("Clade filter active (node ", clade_subset$node, ")."))
          append_extrap_log(paste0("Clade descendant taxa: ", length(clade_subset$tips)))
          append_extrap_log(paste0("Rows after clade filter: ", nrow(occ_data)))
        }

        method <- input$extrap_method
        removed_before_run <- clear_visual_output_files(method = method)
        if (length(removed_before_run) > 0) {
          append_extrap_log(paste0("Cleared ", length(removed_before_run), " previous visual output file(s) for method '", method, "'."))
        }

        if (!all(c("spp", "long", "lat") %in% names(occ_data))) {
          stop("Occurrence data must include columns spp, long and lat.")
        }

        if (identical(method, "mst")) {
          occ_data_ordered <- data.frame(
            spp = occ_data$spp,
            lat = occ_data$lat,
            long = occ_data$long,
            stringsAsFactors = FALSE
          )

          singleton_result <- singleton_to_data_frame(data = occ_data_ordered, phylogeny = tree)
          occ_data <- singleton_result$data_df
          tree <- singleton_result$treeMod %||% singleton_result$treeNonMod %||% tree
          data_store$singleton_result <- singleton_result

          # GUARANTEE: Ensure occ_data has spp, long, lat columns
          if (!all(c("spp", "long", "lat") %in% names(occ_data))) {
            stop("[MST] singleton_to_data_frame returned data without required columns. Got: ", paste(names(occ_data), collapse = ", "))
          }

          append_extrap_log("Applied MST singleton/tree harmonization.")
          append_extrap_log(paste0("Rows after MST harmonization: ", nrow(occ_data)))
          append_extrap_log(paste0("Taxa after MST harmonization: ", length(unique(occ_data$spp))))
          append_extrap_log(paste0("Tree after MST harmonization: ", if (is.null(tree)) "none" else paste0(length(tree$tip.label), " tips")))
        } else if (identical(method, "convex_hull")) {
          spp_counts <- table(occ_data$spp)
          lt3_taxa <- names(spp_counts[spp_counts < 3])
          if (length(lt3_taxa) > 0) {
            occ_data <- occ_data[!(occ_data$spp %in% lt3_taxa), , drop = FALSE]
            append_extrap_log(paste0("Convex hull fallback removed ", length(lt3_taxa), " taxa with < 3 points."))
            if (nrow(occ_data) == 0) {
              stop("No taxa with >= 3 points are available for convex hull extrapolation.")
            }
          }
          # GUARANTEE: Ensure occ_data has spp, long, lat columns
          if (!all(c("spp", "long", "lat") %in% names(occ_data))) {
            stop("[Convex Hull] occ_data missing required columns. Got: ", paste(names(occ_data), collapse = ", "))
          }
          data_store$singleton_result <- NULL
        } else {
          # GUARANTEE: Ensure occ_data has spp, long, lat columns
          if (!all(c("spp", "long", "lat") %in% names(occ_data))) {
            stop("[Other method] occ_data missing required columns. Got: ", paste(names(occ_data), collapse = ", "))
          }
          data_store$singleton_result <- NULL
        }
        # FINAL GUARANTEE: occ_data must have spp, long, lat before continuing
        if (!all(c("spp", "long", "lat") %in% names(occ_data))) {
          stop("[FINAL CHECK] occ_data is missing required columns before processing. Got: ", paste(names(occ_data), collapse = ", "))
        }

        points_mode <- if (identical(method, "occurrence_only")) (input$points_occurrence_mode %||% "regular_grid") else "regular_grid"
        points_use_irregular <- identical(method, "occurrence_only") && points_mode %in% c("irregular_direct", "irregular_with_grid")
        points_use_grid_overlay <- identical(method, "occurrence_only") && identical(points_mode, "irregular_with_grid")
        grid_res <- input$grid_resolution
        data_store$irregular_bins_richness <- NULL
        data_store$irregular_bins_species_table <- NULL
        data_store$irregular_bins_id_column <- NULL
        data_store$irregular_bins_bin_id_mapping <- NULL
        data_store$irregular_bins_method <- NULL
        data_store$matrix_is_irregular_aggregated <- FALSE
        data_store$secondary_study_areas <- list()
        data_store$regular_grid_all_sf <- NULL
        data_store$regular_grid_presence_sf <- NULL
        data_store$regular_grid_presence_points_sf <- NULL
        data_store$regular_grid_presence_extrap_sf <- NULL
        data_store$regular_grid_presence_points_by_taxon <- list()
        data_store$regular_grid_presence_extrap_by_taxon <- list()
        data_store$regular_grid_presence_by_taxon <- list()
        data_store$irregular_polygon_grids_by_taxon <- list()
        data_store$regular_grid_res <- NULL
        
        # Check if shapefile is loaded
        if (is.null(data_store$study_area_shapefile)) {
          append_extrap_log("Study-area shapefile not loaded.")
          output$extrap_status <- renderPrint({
            cat("Error: Please upload a shapefile first!\n")
          })
          return()
        }
        
        shape_file <- data_store$study_area_shapefile
        
        # Ensure occurrence data has the correct column names for the functions
        # calcRange_convexHull expects 'species', 'long', 'lat'
        if ("spp" %in% names(occ_data) && !("species" %in% names(occ_data))) {
          occ_data$species <- occ_data$spp
        }

        if (method == "mst" && !is.null(tree)) {
          taxa_data <- unique(as.character(occ_data$spp))
          taxa_tree_only <- setdiff(tree$tip.label, taxa_data)
          taxa_data_only <- setdiff(taxa_data, tree$tip.label)

          if (length(taxa_tree_only) > 0) {
            tree <- ape::drop.tip(tree, taxa_tree_only)
            append_extrap_log(paste0("Pruned ", length(taxa_tree_only), " tree-only taxa before MST."))
          }
          if (length(taxa_data_only) > 0) {
            occ_data <- occ_data[!(occ_data$spp %in% taxa_data_only), , drop = FALSE]
            append_extrap_log(paste0("Removed ", length(taxa_data_only), " data-only taxa before MST."))
          }
        }

        append_extrap_log(paste0("Method selected: ", method))
        mst_level_selected <- if (identical(method, "mst")) (input$mst_level %||% "single_all") else NULL
        
        # Call the appropriate extrapolation function and capture console logs
        method_run <- capture_analysis_output({
          if (method == "buffer") {
            buffer_width <- input$buffer_width * 1000
            calcRange_buffers(
              xy = occ_data,
              buffer.width = buffer_width,
              shape_file = shape_file,
              resol = grid_res,
              mean_dist = input$use_mean_dist
            )
          } else if (method == "convex_hull") {
            calcRange_convexHull(
              xy = occ_data,
              shape_file = shape_file,
              resol = grid_res
            )
          } else if (method == "mst") {
            # Get MST specific parameters
            mst_level <- mst_level_selected

            # Prepare parameters for MST_node
            nodes_param <- NULL
            taxon_param <- NULL
            mintreeall_param <- FALSE

            if (mst_level == "single_all") {
              mintreeall_param <- TRUE
            } else if (mst_level == "node") {
              if (is.null(tree)) {
                stop("A phylogenetic tree is required for node-based MST analysis. Please load a tree in Step 1.")
              }
              if (is.null(input$mst_node_ids) || length(input$mst_node_ids) == 0) {
                stop("Please select at least one internal node for node-based MST analysis.")
              }
              nodes_param <- as.integer(input$mst_node_ids)
              mintreeall_param <- TRUE
            } else if (mst_level == "node_taxa") {
              if (is.null(tree)) {
                stop("A phylogenetic tree is required for node + taxa MST analysis. Please load a tree in Step 1.")
              }
              if (is.null(input$mst_node_ids) || length(input$mst_node_ids) == 0) {
                stop("Please select at least one internal node for node + taxa MST analysis.")
              }
              nodes_param <- as.integer(input$mst_node_ids)
              if (!is.null(input$mst_taxa_select) && length(input$mst_taxa_select) > 0) {
                taxon_param <- input$mst_taxa_select
              }
              mintreeall_param <- TRUE
            } else if (mst_level == "taxa") {
              if (is.null(input$mst_taxa_select) || length(input$mst_taxa_select) == 0) {
                stop("Please select at least one taxon for MST analysis.")
              }
              taxon_param <- input$mst_taxa_select
              mintreeall_param <- TRUE
            }

            # Use singleton_result data for MST
            mst_data <- occ_data
            mst_tree <- tree

            if ((mst_level %in% c("node", "node_taxa")) && !is.null(mst_tree) && !is.null(nodes_param) && length(nodes_param) > 0) {
              descendant_tips <- unique(unlist(lapply(nodes_param, function(nn) {
                tryCatch(ape::extract.clade(mst_tree, node = as.integer(nn))$tip.label, error = function(e) character(0))
              })))
              descendant_tips <- descendant_tips[nzchar(descendant_tips)]
              if (length(descendant_tips) > 0) {
                taxon_param <- unique(c(as.character(taxon_param), descendant_tips))
                append_extrap_log(paste0("MST node mode uses descendant tips as taxa set: ", length(taxon_param), " taxa."))
              }
            }

            mst_shape_for_grid <- shape_file
            if (is.finite(grid_res) && grid_res > 0) {
              mst_shape_for_grid <- tryCatch(
                build_bbox_grid_shape(shape_file = shape_file, pad_degrees = 0),
                error = function(e) shape_file
              )
            }
            append_extrap_log("MST grid extent uses study-area bbox for full border cells.")

            # Call MST_node function
            MST_node(
              coordin = mst_data,
              shape_file = mst_shape_for_grid,
              resol = c(grid_res, grid_res),
              tree = mst_tree,
              nodes = nodes_param,
              taxon = taxon_param,
              mintreeall = mintreeall_param,
              caption = TRUE,
              sobrepo = FALSE,
              seeres = FALSE
            )
          } else if (method == "occurrence_only") {
            if (points_use_irregular) {
              # Try to use study_area_shapefile from Step 1 first, then fall back to upload
              if (!is.null(data_store$study_area_shapefile)) {
                bins_shape <- data_store$study_area_shapefile
                bins_sf <- sf::st_as_sf(bins_shape)
              } else if (!is.null(input$points_irregular_bins_shapefile) && nrow(input$points_irregular_bins_shapefile) > 0) {
                bins_shape <- load_shapefile_from_files(input$points_irregular_bins_shapefile)
                bins_sf <- sf::st_as_sf(bins_shape)
              } else {
                stop("Please load a study area shapefile in Step 1 or upload an irregular polygons shapefile.")
              }
              bin_col <- input$points_irregular_bin_id_column

              if (!is.null(bin_col) && nzchar(bin_col) && !(bin_col %in% names(bins_sf))) {
                stop(paste0("Invalid irregular polygon ID column: '", bin_col,
                            "'. Available columns: ", paste(setdiff(names(bins_sf), "geometry"), collapse = ", ")))
              }

              if (is.null(bin_col) || !nzchar(bin_col)) {
                candidate_cols <- setdiff(names(bins_sf), "geometry")
                valid_cols <- candidate_cols[sapply(candidate_cols, function(x) sum(!is.na(bins_sf[[x]])) > 0)]
                if (length(valid_cols) == 0) {
                  stop("Could not detect a valid ID column in the irregular polygons shapefile.")
                }
                nn <- sapply(valid_cols, function(x) sum(!is.na(bins_sf[[x]])))
                bin_col <- valid_cols[which.max(nn)]
              }

              out <- if (points_use_grid_overlay) {
                build_occurrence_irregular_matrix(
                  occ_data = occ_data,
                  bins_shape = bins_shape,
                  bin_col = bin_col,
                  mode = "grid_overlay",
                  grid_res = grid_res
                )
              } else {
                build_occurrence_irregular_matrix(
                  occ_data = occ_data,
                  bins_shape = bins_shape,
                  bin_col = bin_col,
                  mode = "direct"
                )
              }

              secondary_label <- if (points_use_grid_overlay) {
                "Irregular Polygons (Points + Regular Grid Overlay)"
              } else {
                "Irregular Polygons (Points Direct)"
              }
              data_store$secondary_study_areas <- c(data_store$secondary_study_areas, setNames(list(bins_shape), secondary_label))
              out
            } else {
              build_points_presence_absence(
                occ_data = occ_data,
                shape_file = shape_file,
                grid_res = grid_res
              )
            }
          } else if (method == "irregular_bins") {
            if (is.null(input$irregular_bins_shapefile) || nrow(input$irregular_bins_shapefile) == 0) {
              stop("Please upload a shapefile for irregular bins")
            }

            bins_shape <- load_shapefile_from_files(input$irregular_bins_shapefile)
            bins_sf <- sf::st_as_sf(bins_shape)
            bin_col <- input$irregular_bin_id_column

            if (!is.null(bin_col) && nzchar(bin_col) && !(bin_col %in% names(bins_sf))) {
              stop(paste0("Invalid irregular bins ID column: '", bin_col,
                          "'. Available columns: ", paste(setdiff(names(bins_sf), "geometry"), collapse = ", ")))
            }

            if (is.null(bin_col) || !nzchar(bin_col)) {
              candidate_cols <- setdiff(names(bins_sf), "geometry")
              valid_cols <- candidate_cols[sapply(candidate_cols, function(x) sum(!is.na(bins_sf[[x]])) > 0)]
              if (length(valid_cols) == 0) {
                stop("Could not detect a valid bin ID column in irregular bins shapefile.")
              }
              # choose the column with the largest number of non-NA entries
              nn <- sapply(valid_cols, function(x) sum(!is.na(bins_sf[[x]])))
              bin_col <- valid_cols[which.max(nn)]
            }

            calcRange_irregular_bins(
              xy = occ_data,
              bins_shapefile = bins_shape,
              bin_id_column = bin_col,
              resol = c(grid_res, grid_res)
            )
          }
        })

        result <- method_run$result
        if (length(method_run$log) > 0) {
          append_extrap_log(method_run$log)
        }

        if (identical(method, "mst") && (mst_level_selected %in% c("node", "node_taxa"))) {
          rebuilt <- tryCatch(
            ensure_mst_node_intersection_outputs(shape_file = shape_file, grid_res = grid_res),
            error = function(e) {
              append_extrap_log(paste0("[warning] Could not rebuild MST node intersection outputs: ", e$message))
              FALSE
            }
          )
          if (isTRUE(rebuilt)) {
            append_extrap_log("Rebuilt MST node outputs from MST-grid intersections (line + grid + presence raster).")
          }

          mst_outputs_now <- list.files(file.path(getwd(), "out_MST"), pattern = "(mst_.*\\.shp$|GRIDS_.*\\.shp$|presence_.*\\.tif$)", full.names = FALSE)
          append_extrap_log(paste0("MST output files available: ", length(mst_outputs_now)))
          if (length(mst_outputs_now) > 0) {
            append_extrap_log(paste0("MST files: ", paste(sort(mst_outputs_now), collapse = ", ")))
          }
        }

        if (is.matrix(result)) {
          data_store$pres_abs <- result
          data_store$geometry <- NULL
        } else {
          data_store$pres_abs <- result$pres_abs
          data_store$geometry <- result$geometry %||% result$bins_richness

          if (!is.null(result$bins_richness) && !is.null(result$species_per_bin)) {
            data_store$irregular_bins_richness <- result$bins_richness
            data_store$irregular_bins_species_table <- result$species_per_bin
            data_store$irregular_bins_bin_id_mapping <- result$bin_id_mapping %||% NULL

            result_id_col <- names(result$species_per_bin)[1]
            if (is.null(result_id_col) || !nzchar(result_id_col)) {
              result_id_col <- NA_character_
            }
            data_store$irregular_bins_id_column <- result_id_col
            data_store$irregular_bins_method <- if (method == "occurrence_only" && points_use_irregular) {
              if (points_use_grid_overlay) "occurrence_only_irregular_grid_overlay" else "occurrence_only_irregular_direct"
            } else {
              method
            }
          }
        }

        data_store$pres_abs_regular <- NULL
        data_store$pres_abs_irregular <- NULL
        if (identical(method, "occurrence_only")) {
          # Store occurrence_only matrix for both regular and irregular grids
          data_store$pres_abs_occurrence_only <- data_store$pres_abs
          data_store$pres_abs_occurrence_only_grid_res <- grid_res
          if (points_use_irregular) {
            data_store$pres_abs_irregular <- data_store$pres_abs
          }
        } else if (identical(method, "irregular_bins")) {
          data_store$pres_abs_irregular <- data_store$pres_abs
          data_store$pres_abs_occurrence_only <- data_store$pres_abs
          data_store$pres_abs_occurrence_only_grid_res <- grid_res
        } else {
          data_store$pres_abs_regular <- data_store$pres_abs
          if (identical(method, "mst")) {
            data_store$pres_abs_mst <- data_store$pres_abs
            data_store$pres_abs_mst_grid_res <- grid_res
          } else if (identical(method, "convex_hull")) {
            data_store$pres_abs_mpc <- data_store$pres_abs
            data_store$pres_abs_mpc_grid_res <- grid_res
          } else if (identical(method, "buffer")) {
            data_store$pres_abs_buff <- data_store$pres_abs
            data_store$pres_abs_buff_grid_res <- grid_res
          }
        }

        if (identical(method, "occurrence_only") && isTRUE(points_use_grid_overlay) &&
            (is.null(data_store$pres_abs_regular) || !is.matrix(data_store$pres_abs_regular))) {
          regular_overlay <- tryCatch(
            build_points_presence_absence(
              occ_data = occ_data,
              shape_file = shape_file,
              grid_res = grid_res
            ),
            error = function(e) NULL
          )
          if (!is.null(regular_overlay) && is.list(regular_overlay) && !is.null(regular_overlay$pres_abs)) {
            data_store$pres_abs_regular <- regular_overlay$pres_abs
            append_extrap_log("Built auxiliary regular-grid matrix for occurrence points + irregular overlay workflow.")
            # Polygon expansion will be done after align_regular_matrix_to_grid
          }
        }

        regular_grid_needed <- !identical(method, "irregular_bins") && !(
          identical(method, "occurrence_only") && identical(points_mode, "irregular_direct")
        )
        if (isTRUE(regular_grid_needed) && is.finite(grid_res) && grid_res > 0) {
          grid_sf <- tryCatch({
            if (identical(method, "convex_hull") && is.list(result) && !is.null(result$grid_all_sf)) {
              normalize_to_wgs84_sf(result$grid_all_sf)
            } else {
              build_regular_grid_sf(shape_file = shape_file, grid_res = grid_res)
            }
          }, error = function(e) NULL)
          extrap_methods_with_dual_grid <- c("convex_hull", "buffer", "mst")
          extrap_method_label <- switch(method,
            convex_hull = "Convex Hull",
            buffer = "Buffer",
            mst = "MST",
            "Extrapolation"
          )
          # For occurrence_only with irregular + grid overlay, use pres_abs_regular (has the grids);
          # For occurrence_only with regular grid only, use pres_abs_occurrence_only;
          # For other methods, use pres_abs_regular
          matrix_to_use <- if (identical(method, "occurrence_only") && isTRUE(points_use_grid_overlay)) {
            data_store$pres_abs_regular  # Use grid-based matrix for irregular overlay
          } else if (identical(method, "occurrence_only")) {
            data_store$pres_abs_occurrence_only  # Use occurrence-only matrix for regular grid
          } else {
            data_store$pres_abs_regular  # Use regular matrix for other methods
          }
          if (!is.null(grid_sf) && nrow(grid_sf) > 0 && !is.null(matrix_to_use)) {
            geom_col <- attr(grid_sf, "sf_column")
            if (!is.null(geom_col) && nzchar(geom_col) && geom_col %in% names(grid_sf) && !identical(geom_col, "geometry")) {
              names(grid_sf)[names(grid_sf) == geom_col] <- "geometry"
              sf::st_geometry(grid_sf) <- "geometry"
            }
            if (!("grid_id" %in% names(grid_sf)) && nrow(grid_sf) > 0) {
              grid_sf$grid_id <- seq_len(nrow(grid_sf))
            }
            grid_sf <- grid_sf[, c("grid_id", "geometry")]
            matrix_to_use <- align_regular_matrix_to_grid(matrix_to_use, grid_sf)
            if (identical(method, "occurrence_only")) {
              data_store$pres_abs_occurrence_only <- matrix_to_use
            } else {
              data_store$pres_abs_regular <- matrix_to_use
            }
            
            # Expand matrix to cover full irregular polygons (after alignment)
            if (identical(method, "occurrence_only") && isTRUE(points_use_grid_overlay) && !is.null(bins_shape) && nrow(bins_shape) > 0) {
              tryCatch({
                current_mat <- matrix_to_use
                if ("ROOT" %in% rownames(current_mat)) {
                  current_mat <- current_mat[rownames(current_mat) != "ROOT", , drop = FALSE]
                }
                
                # Build a spatial index: for each grid cell, find which polygon(s) it intersects
                bins_shape_sf <- if (!inherits(bins_shape, "sf")) sf::st_as_sf(bins_shape) else bins_shape
                grid_to_polygon_intersects <- sf::st_intersects(grid_sf, bins_shape_sf, sparse = FALSE)
                grid_to_polygon_map <- apply(grid_to_polygon_intersects, 1, function(row) which(row))
                
                expanded_mat <- current_mat
                all_grid_ids_to_add <- integer(0)
                
                for (tx_col in colnames(current_mat)) {
                  occ_grid_ids <- suppressWarnings(as.integer(rownames(current_mat)[current_mat[, tx_col] > 0]))
                  occ_grid_ids <- unique(occ_grid_ids[!is.na(occ_grid_ids)])
                  
                  if (length(occ_grid_ids) > 0) {
                    grid_id_to_pos <- match(occ_grid_ids, as.integer(grid_sf$grid_id))
                    grid_id_to_pos <- grid_id_to_pos[!is.na(grid_id_to_pos)]
                    
                    if (length(grid_id_to_pos) > 0) {
                      polygons_with_tx_indices <- unique(unlist(grid_to_polygon_map[grid_id_to_pos]))
                      
                      if (length(polygons_with_tx_indices) > 0) {
                        grids_touching_tx_polygons <- integer(0)
                        for (poly_idx in polygons_with_tx_indices) {
                          grids_for_poly <- which(sapply(grid_to_polygon_map, function(x) poly_idx %in% x))
                          grids_touching_tx_polygons <- c(grids_touching_tx_polygons, grids_for_poly)
                        }
                        grids_touching_tx_polygons <- unique(grids_touching_tx_polygons)
                        
                        if (length(grids_touching_tx_polygons) > 0) {
                          for (grid_idx in grids_touching_tx_polygons) {
                            grid_id <- as.integer(grid_sf$grid_id[grid_idx])
                            grid_id_str <- as.character(grid_id)
                            if (!(grid_id_str %in% rownames(expanded_mat))) {
                              new_row <- matrix(0, nrow = 1, ncol = ncol(expanded_mat), dimnames = list(grid_id_str, colnames(expanded_mat)))
                              expanded_mat <- rbind(expanded_mat, new_row)
                              all_grid_ids_to_add <- c(all_grid_ids_to_add, grid_id)
                            }
                            expanded_mat[grid_id_str, tx_col] <- 1
                          }
                        }
                      }
                    }
                  }
                }
                
                matrix_to_use <- expanded_mat
                data_store$pres_abs_occurrence_only <- matrix_to_use
                append_extrap_log(paste0("Expanded grid matrix to cover full irregular polygons. Added ", length(unique(all_grid_ids_to_add)), " new grid cells."))
              }, error = function(e) {
                append_extrap_log(paste0("[warning] Could not expand grid matrix for polygons: ", e$message))
              })
            }
            
            mat_no_root <- matrix_to_use
            if ("ROOT" %in% rownames(mat_no_root)) {
              mat_no_root <- mat_no_root[rownames(mat_no_root) != "ROOT", , drop = FALSE]
            }
            append_extrap_log(paste0("Matrix dimensions: ", nrow(mat_no_root), " rows x ", ncol(mat_no_root), " cols"))
            occ_ids <- suppressWarnings(as.integer(rownames(mat_no_root)))
            occ_ids <- unique(occ_ids[!is.na(occ_ids) & rowSums(mat_no_root, na.rm = TRUE) > 0])
            append_extrap_log(paste0("Occupied grid cells: ", length(occ_ids)))
            data_store$regular_grid_all_sf <- grid_sf
            matrix_presence_sf <- if (length(occ_ids) > 0) {
              grid_sf[grid_sf$grid_id %in% occ_ids, c("grid_id", "geometry")]
            } else {
              grid_sf[0, c("grid_id", "geometry")]
            }
            data_store$regular_grid_presence_sf <- matrix_presence_sf
            data_store$regular_grid_presence_points_sf <- NULL
            data_store$regular_grid_presence_extrap_sf <- NULL
            data_store$regular_grid_presence_points_by_taxon <- list()
            data_store$regular_grid_presence_extrap_by_taxon <- list()
            presence_by_taxon <- list()
            taxa_cols <- colnames(mat_no_root)
            append_extrap_log(paste0("Taxa in matrix: ", paste(taxa_cols, collapse = ", ")))
            for (tx in taxa_cols) {
              tx_hits <- suppressWarnings(as.integer(rownames(mat_no_root)[mat_no_root[, tx] > 0]))
              tx_hits <- unique(tx_hits[!is.na(tx_hits)])
              if (length(tx_hits) == 0) {
                append_extrap_log(paste0("  - ", tx, ": 0 cells"))
                next
              }
              append_extrap_log(paste0("  - ", tx, ": ", length(tx_hits), " cells"))
              presence_by_taxon[[tx]] <- grid_sf[grid_sf$grid_id %in% tx_hits, c("grid_id", "geometry")]
            }
            if (method %in% extrap_methods_with_dual_grid) {
              data_store$regular_grid_presence_extrap_sf <- matrix_presence_sf
              data_store$regular_grid_presence_extrap_by_taxon <- presence_by_taxon
              data_store$regular_grid_presence_extrap_label <- extrap_method_label
              points_overlay <- tryCatch(
                build_points_presence_absence(
                  occ_data = occ_data,
                  shape_file = shape_file,
                  grid_res = grid_res
                ),
                error = function(e) NULL
              )
              if (!is.null(points_overlay) && is.list(points_overlay) && !is.null(points_overlay$pres_abs)) {
                points_mat <- tryCatch(align_regular_matrix_to_grid(points_overlay$pres_abs, grid_sf), error = function(e) NULL)
                if (!is.null(points_mat)) {
                  points_no_root <- points_mat
                  if ("ROOT" %in% rownames(points_no_root)) {
                    points_no_root <- points_no_root[rownames(points_no_root) != "ROOT", , drop = FALSE]
                  }
                  point_ids <- suppressWarnings(as.integer(rownames(points_no_root)))
                  point_ids <- unique(point_ids[!is.na(point_ids) & rowSums(points_no_root, na.rm = TRUE) > 0])
                  data_store$regular_grid_presence_points_sf <- if (length(point_ids) > 0) {
                    grid_sf[grid_sf$grid_id %in% point_ids, c("grid_id", "geometry")]
                  } else {
                    grid_sf[0, c("grid_id", "geometry")]
                  }
                  points_by_taxon <- list()
                  point_taxa_cols <- colnames(points_no_root)
                  for (tx in point_taxa_cols) {
                    tx_hits <- suppressWarnings(as.integer(rownames(points_no_root)[points_no_root[, tx] > 0]))
                    tx_hits <- unique(tx_hits[!is.na(tx_hits)])
                    if (length(tx_hits) == 0) next
                    points_by_taxon[[tx]] <- grid_sf[grid_sf$grid_id %in% tx_hits, c("grid_id", "geometry")]
                  }
                  data_store$regular_grid_presence_points_by_taxon <- points_by_taxon
                }
              }
            } else {
              data_store$regular_grid_presence_extrap_label <- NULL
            }
            data_store$regular_grid_presence_by_taxon <- presence_by_taxon
            data_store$regular_grid_res <- grid_res
            append_extrap_log(paste0("Per-taxon grids generated: ", length(presence_by_taxon), " taxa"))
            
            # Load pre-generated grids by taxon for irregular polygon overlay (occurrence_only + irregular + grid)
            if (identical(method, "occurrence_only") && isTRUE(points_use_grid_overlay) && !is.null(bins_shape) && nrow(bins_shape) > 0) {
              tryCatch({
                append_extrap_log("Loading per-taxon grids for irregular polygon overlay...")
                
                # Load pre-generated grid shapefiles for each taxon
                grids_by_taxon <- list()
                
                for (tx in taxa_cols) {
                  # Look for shapefile: GRIDS_taxon_<taxon_name>_<method>_q<resolution>.shp
                  grid_file_pattern <- paste0("GRIDS_taxon_", tx, "_", method, "_q", grid_res, ".shp")
                  grid_files <- list.files(file.path(out_dir, "out_grid"), pattern = grid_file_pattern, full.names = TRUE, fixed = TRUE)
                  
                  if (length(grid_files) > 0) {
                    # Load the shapefile
                    tryCatch({
                      grid_sf_tx <- sf::read_sf(grid_files[1])
                      if (nrow(grid_sf_tx) > 0) {
                        grids_by_taxon[[tx]] <- grid_sf_tx
                        append_extrap_log(paste0("  Loaded grids for ", tx, ": ", nrow(grid_sf_tx), " cells"))
                      }
                    }, error = function(e) {
                      append_extrap_log(paste0("    Warning: Could not load shapefile for ", tx, ": ", e$message))
                    })
                  }
                }
                
                data_store$irregular_polygon_grids_by_taxon <- grids_by_taxon
                append_extrap_log(paste0("Loaded grids for ", length(grids_by_taxon), " taxa from irregular polygon overlay."))

              }, error = function(e) {
                append_extrap_log(paste0("[warning] Could not load irregular polygon grids by taxon: ", e$message))
              })
            }
            
            if (!identical(method, "occurrence_only") || !points_use_irregular) {
              data_store$pres_abs <- data_store$pres_abs_regular
            }
            # Use the correct matrix for writing grid layers
            matrix_for_grid_write <- if (identical(method, "occurrence_only")) data_store$pres_abs_occurrence_only else data_store$pres_abs_regular
            write_regular_grid_layers(
              method = method,
              grid_sf = grid_sf,
              regular_matrix = matrix_for_grid_write,
              grid_res = grid_res,
              per_taxon_grids = presence_by_taxon
            )
          }
        }

        data_store$mst_pres_abs <- if (method == "mst") data_store$pres_abs else NULL
        data_store$mst_context <- if (method == "mst") list(
          preabsMat = data_store$pres_abs,
          shapeFile = shape_file,
          resol = c(grid_res, grid_res),
          taxa = colnames(data_store$pres_abs),
          timestamp = Sys.time()
        ) else NULL
        data_store$extrap_method <- method
        data_store$analysis_occurrence <- occ_data
        data_store$analysis_tree <- tree
        data_store$extrap_shapefile <- shape_file
        data_store$study_area <- shape_file
        
        if (isTRUE(input$enable_irregular_richness) && method %in% c("buffer", "convex_hull", "mst", "occurrence_only")) {
          if (is.null(data_store$study_area_shapefile)) {
            stop("To compute diversity by irregular polygons, please load the study area shapefile in Step 1.")
          }
          if (is.null(input$irregular_richness_id_column) || input$irregular_richness_id_column == "") {
            stop("To compute diversity by irregular polygons, please select a Subdivision ID column from your shapefile.")
          }
        }

        # Auto-load output files for visualization
        load_method <- if (method == "occurrence_only" && points_use_irregular) {
          "irregular_bins"
        } else {
          method
        }
        taxa_filter_for_layers <- if (identical(method, "mst")) character(0) else unique(as.character(occ_data$spp))
        output_files <- load_output_shapefiles(
          extrap_method = load_method,
          since_time = NULL,
          taxa_filter = taxa_filter_for_layers
        )
        output_files <- filter_visual_outputs(output_files)
        data_store$loaded_shapefiles <- output_files$shapefiles
        data_store$loaded_rasters <- output_files$rasters
        data_store$shapefile_info <- output_files$shapefile_info
        data_store$visual_layers_method <- if (method == "occurrence_only") "occurrence_only" else method
        data_store$last_extrap_started_at <- run_started_at
        data_store$last_extrap_taxa <- if (identical(method, "mst")) character(0) else unique(as.character(occ_data$spp))
        distribution_visible_groups(NULL)

        loaded_keys <- names(data_store$loaded_shapefiles)
        grid_loaded <- loaded_keys[grepl("GRIDS_", loaded_keys, ignore.case = TRUE)]
        append_extrap_log(paste0("Loaded shapefile layers: ", length(loaded_keys)))
        if (length(grid_loaded) > 0) {
          append_extrap_log(paste0("Loaded grid layers: ", paste(grid_loaded, collapse = ", ")))
        } else {
          append_extrap_log("Loaded grid layers: none found in output loader")
        }

        ensure_species_palette(extra_species = unique(occ_data$spp))

        if (isTRUE(input$enable_irregular_richness) && method %in% c("buffer", "convex_hull", "mst", "occurrence_only")) {
          if (!is.null(data_store$study_area_shapefile) && !is.null(input$irregular_richness_id_column) && input$irregular_richness_id_column != "") {
            # Determine buffer width if method is buffer
            buffer_w <- if (method == "buffer" && !is.null(input$buffer_width)) {
              as.numeric(input$buffer_width)
            } else {
              50
            }
            richness_result <- tryCatch({
              # Recalculate extrapolation per species and intersect with irregular polygons (no grids)
              compute_richness_by_extrapolation_intersection(
                occ_data = occ_data,
                bins_shape = data_store$study_area_shapefile,
                bin_id_column = input$irregular_richness_id_column,
                method = method,
                buffer_width_km = buffer_w
              )
            }, error = function(e) {
              append_extrap_log(paste0("ERROR: Could not compute irregular polygon richness: ", e$message))
              NULL
            })

            if (!is.null(richness_result)) {
              # Store richness data for Leaflet visualisation ONLY - do NOT overwrite pres_abs
              data_store$irregular_bins_richness <- richness_result$bins_richness
              data_store$irregular_bins_species_table <- richness_result$species_per_bin
              data_store$irregular_bins_id_column <- input$irregular_richness_id_column
              data_store$irregular_bins_bin_id_mapping <- richness_result$bin_id_mapping
              data_store$irregular_bins_method <- method
              data_store$geometry <- richness_result$bins_richness
              data_store$secondary_study_areas <- c(
                data_store$secondary_study_areas,
                list("Irregular Polygons (Diversity)" = data_store$study_area_shapefile)
              )
              # Log diagnostic info
              n_with_richness <- sum(richness_result$bins_richness$n_species > 0, na.rm = TRUE)
              n_total_bins <- nrow(richness_result$bins_richness)
              max_richness <- max(richness_result$bins_richness$n_species, na.rm = TRUE)
              append_extrap_log(paste0("Irregular polygon richness computed: ", n_with_richness, " of ", n_total_bins, " polygons have species (max richness = ", max_richness, ")."))
            }
          } else {
            append_extrap_log("ERROR: Study area shapefile or ID column not selected. Cannot compute irregular polygon diversity.")
          }
        }
        
        # Store the output directory for later access (e.g., loading grids in Step 7)
        data_store$output_dir <- getwd()
        data_store$regular_grid_res <- grid_res
        data_store$method <- method
        
        output$extrap_status <- renderPrint({
          cat("✓ Extrapolation completed!\n")
          cat("Method:", method, "\n")
          if (!identical(method, "occurrence_only") || !identical(points_mode, "irregular_direct")) {
            cat("Grid resolution:", grid_res, "degrees\n")
          }
          cat("Presence-absence matrix:", nrow(data_store$pres_abs), "x", ncol(data_store$pres_abs), "\n")
          if (!is.null(data_store$pres_abs_regular)) {
            cat("Regular-grid matrix available:", nrow(data_store$pres_abs_regular), "x", ncol(data_store$pres_abs_regular), "\n")
          }
          if (!is.null(data_store$pres_abs_irregular)) {
            cat("Irregular-polygon matrix available:", nrow(data_store$pres_abs_irregular), "x", ncol(data_store$pres_abs_irregular), "\n")
          }
          if (method == "occurrence_only") {
            if (identical(points_mode, "irregular_direct")) {
              cat("Matrix basis: occurrence points counted directly in user irregular polygons (no regular grid)\n")
            } else if (identical(points_mode, "irregular_with_grid")) {
              cat("Matrix basis: occurrence points assigned to regular grid cells, then aggregated to user irregular polygons\n")
            } else {
              cat("Matrix basis: occurrence points assigned to regular grid cells\n")
            }
          } else if (isTRUE(data_store$matrix_is_irregular_aggregated)) {
            cat("Matrix basis: regular-grid presence aggregated to user irregular polygons\n")
          }
          if (!is.null(data_store$irregular_bins_richness)) {
            cat("\n✓ Diversity by irregular polygons computed\n")
            cat("  Source method:", data_store$irregular_bins_method, "\n")
            cat("  Subdivision ID column:", data_store$irregular_bins_id_column, "\n")
            n_valid <- nrow(data_store$irregular_bins_richness)
            cat("  Subpolygons with valid data:", n_valid, "\n")
            if (!is.null(data_store$study_area_shapefile)) {
              n_total <- nrow(data_store$study_area_shapefile)
              cat("  Total subpolygons in shapefile:", n_total, "\n")
              if (n_total > n_valid) {
                n_invalid <- n_total - n_valid
                cat("  (Note:", n_invalid, "subpolygon(s) excluded due to invalid geometries)\n")
              }
            }
          }
          if (isTRUE(data_store$matrix_is_irregular_aggregated)) {
            cat("\n✓ Matrix areas were reduced to irregular subdivisions for downstream exports/BioGeoBEARS\n")
          }
          cat("\nOutput files saved in:\n")
          cat("  - /out_buffers/ (if using buffers)\n")
          cat("  - /out_MCP/ (if using convex hulls)\n")
          cat("  - /out_MST/ (if using MST)\n")
          cat("  - /out_grid/ (regular-grid outputs for grid-based workflows)\n")
          cat("  - /out_irregular_bins/ (if using irregular bins)\n")
        })
        append_extrap_log(paste0("Finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
      }, error = function(e) {
        append_extrap_log(paste0("[error] ", e$message))
        output$extrap_status <- renderPrint({
          cat("Error in extrapolation:\n", e$message, "\n")
        })
      })
    }
  })

  output$extrap_console_log <- renderText({
    if (is.null(data_store$extrap_log) || length(data_store$extrap_log) == 0) {
      return("Run an extrapolation to see the execution log here.")
    }
    paste(data_store$extrap_log, collapse = "\n")
  })

  output$download_extrap_log <- downloadHandler(
    filename = function() {
      paste0("extrapolation_log_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt")
    },
    content = function(file) {
      log_lines <- data_store$extrap_log
      if (is.null(log_lines) || length(log_lines) == 0) {
        log_lines <- c(
          "=== Range Extrapolation Log ===",
          "No extrapolation run has been executed yet."
        )
      }
      writeLines(log_lines, con = file, useBytes = TRUE)
    }
  )
  
  # ===== VISUALIZATIONS TAB =====

  observeEvent(input$clear_visual_outputs, {
    removed <- clear_visual_output_files(method = NULL)
    data_store$loaded_shapefiles <- list()
    data_store$loaded_rasters <- list()
    data_store$shapefile_info <- list()
    data_store$regular_grid_all_sf <- NULL
    data_store$regular_grid_presence_sf <- NULL
    data_store$regular_grid_presence_points_sf <- NULL
    data_store$regular_grid_presence_extrap_sf <- NULL
    data_store$regular_grid_presence_points_by_taxon <- list()
    data_store$regular_grid_presence_extrap_by_taxon <- list()
    data_store$regular_grid_presence_by_taxon <- list()
    data_store$irregular_polygon_grids_by_taxon <- list()
    data_store$regular_grid_res <- NULL
    distribution_visible_groups(NULL)

    output$polygons_status <- renderPrint({
      cat("✓ Visual output layers cleared\n")
      cat("Files removed:", length(removed), "\n")
      cat("Run Step 5 again to regenerate fresh layers.\n")
    })
  })
  
  observeEvent(input$load_polygons, {
    tryCatch({
      overlay_all_methods <- isTRUE(input$viz_overlay_all_methods)
      reload_method <- if (overlay_all_methods) NULL else (data_store$visual_layers_method %||% data_store$extrap_method)
      reload_since_time <- NULL
      reload_taxa <- if (overlay_all_methods) character(0) else data_store$last_extrap_taxa
      output_files <- load_output_shapefiles(
        extrap_method = reload_method,
        since_time = reload_since_time,
        taxa_filter = reload_taxa
      )
      output_files <- filter_visual_outputs(output_files)
      data_store$loaded_shapefiles <- output_files$shapefiles
      data_store$loaded_rasters <- output_files$rasters
      data_store$shapefile_info <- output_files$shapefile_info

      species_from_shapes <- character(0)
      if (!is.null(output_files$shapefiles) && length(output_files$shapefiles) > 0) {
        species_from_shapes <- unique(vapply(seq_along(output_files$shapefiles), function(i) {
          layer_key <- names(output_files$shapefiles)[i]
          layer_info <- output_files$shapefile_info[[layer_key]]
          layer_species_name(layer_info, layer_key)
        }, character(1)))
      }

      species_from_occ <- if (!is.null(data_store$occurrence) && nrow(data_store$occurrence) > 0) {
        unique(as.character(data_store$occurrence$spp))
      } else {
        character(0)
      }

      species_list <- unique(c(species_from_shapes, species_from_occ))
      ensure_species_palette(extra_species = species_list)
      
      output$polygons_status <- renderPrint({
        cat("✓ Output files loaded!\n")
        cat("Shapefiles:", length(output_files$shapefiles), "\n")
        cat("Rasters:", length(output_files$rasters), "\n")
      })
    }, error = function(e) {
      output$polygons_status <- renderPrint({
        cat("Error loading files:\n", e$message, "\n")
      })
    })
  })

  observeEvent(input$refresh_distribution_map, {
    # Invalidate the distribution map to force re-render
    shiny::invalidateLater(0)
    # Force Leaflet map to refresh by clearing and redrawing
    leafletProxy("distribution_map") %>%
      clearShapes() %>%
      clearMarkers() %>%
      clearControls()
  })
  


  observeEvent(input$viz_overlay_all_methods, {
    tryCatch({
      overlay_all_methods <- isTRUE(input$viz_overlay_all_methods)
      reload_method <- if (overlay_all_methods) NULL else (data_store$visual_layers_method %||% data_store$extrap_method)
      reload_since_time <- NULL
      reload_taxa <- if (overlay_all_methods) character(0) else data_store$last_extrap_taxa
      output_files <- load_output_shapefiles(
        extrap_method = reload_method,
        since_time = reload_since_time,
        taxa_filter = reload_taxa
      )
      output_files <- filter_visual_outputs(output_files)
      data_store$loaded_shapefiles <- output_files$shapefiles
      data_store$loaded_rasters <- output_files$rasters
      data_store$shapefile_info <- output_files$shapefile_info
    }, error = function(e) {
      NULL
    })
  }, ignoreInit = TRUE)

  output$distribution_map_panel <- renderUI({
    leaflet::leafletOutput("distribution_map", height = "600px")
  })

  output$distribution_map_static <- renderPlot({
    req(identical(data_store$extrap_method, "mst"))

    is_mst_node_mode <- ((input$mst_level %||% "") %in% c("node", "node_taxa"))
    poly_opacity <- polygon_opacity_debounced()

    map_occurrence <- data_store$analysis_occurrence %||% data_store$occurrence

    legend_species <- character(0)
    legend_colors <- character(0)

    preferred_taxa <- character(0)
    if (!is.null(data_store$mst_context) && !is.null(data_store$mst_context$taxa)) {
      preferred_taxa <- c(preferred_taxa, as.character(data_store$mst_context$taxa))
    }
    if (!is.null(data_store$pres_abs) && ncol(data_store$pres_abs) > 0) {
      preferred_taxa <- c(preferred_taxa, colnames(data_store$pres_abs))
    }
    if (!is.null(map_occurrence) && nrow(map_occurrence) > 0) {
      preferred_taxa <- c(preferred_taxa, as.character(unique(map_occurrence$spp)))
    }
    preferred_taxa <- unique(preferred_taxa[nzchar(preferred_taxa)])

    if (length(preferred_taxa) > 0) {
      base_colors <- unname(data_store$species_colors[preferred_taxa])
      if (length(base_colors) != length(preferred_taxa)) {
        base_colors <- rep(NA_character_, length(preferred_taxa))
      }
      missing_base <- is.na(base_colors)
      if (any(missing_base)) {
        base_colors[missing_base] <- grDevices::hcl.colors(sum(missing_base), "Dark 3")
      }
      legend_species <- preferred_taxa
      legend_colors <- base_colors
    }

    if (!is.null(data_store$study_area_shapefile)) {
      plot(data_store$study_area_shapefile, col = "gray95", border = "gray35", axes = TRUE)
    } else if (!is.null(map_occurrence) && nrow(map_occurrence) > 0) {
      plot(
        range(map_occurrence$long, na.rm = TRUE),
        range(map_occurrence$lat, na.rm = TRUE),
        type = "n", xlab = "Longitude", ylab = "Latitude", axes = TRUE
      )
    } else {
      plot(1, type = "n", axes = FALSE, xlab = "", ylab = "")
    }

    if (isTRUE(input$viz_show_grid) && !is.null(data_store$loaded_rasters) && length(data_store$loaded_rasters) > 0) {
      for (i in seq_along(data_store$loaded_rasters)) {
        tryCatch({
          raster_key <- names(data_store$loaded_rasters)[i]
          rr <- raster::raster(data_store$loaded_rasters[[i]])
          raster::plot(rr, add = TRUE, legend = FALSE, col = grDevices::adjustcolor("#FDBB84", alpha.f = 0.45))
        }, error = function(e) NULL)
      }
    }

    if (!is.null(data_store$loaded_shapefiles) && length(data_store$loaded_shapefiles) > 0) {
      for (i in seq_along(data_store$loaded_shapefiles)) {
        tryCatch({
          layer_key <- names(data_store$loaded_shapefiles)[i]
          layer_info <- data_store$shapefile_info[[layer_key]]
          species_name <- layer_species_name(layer_info, layer_key)
          source_name <- if (!is.null(layer_info) && !is.null(layer_info$path)) {
            basename(layer_info$path)
          } else {
            basename(layer_key)
          }
          base_name <- tools::file_path_sans_ext(source_name)
          if (is_helper_points_layer(base_name)) {
            next
          }
          if (is_mst_internal_helper_layer(base_name, species_name)) {
            next
          }
          if (is_mst_onlyterminal_points_layer(base_name, species_name) && !identical(input$mst_level %||% "", "node_taxa")) {
            next
          }
          is_grid_layer <- grepl("^q[0-9]+$", base_name, ignore.case = TRUE) || grepl("^GRIDS_", base_name, ignore.case = TRUE)
          species_color <- unname(data_store$species_colors[species_name])
          if (is.na(species_color)) species_color <- "#FF6B6B"

          shp_sf <- normalize_to_wgs84_sf(data_store$loaded_shapefiles[[i]])
          empty_idx <- tryCatch(sf::st_is_empty(shp_sf), error = function(e) rep(FALSE, nrow(shp_sf)))
          keep_idx <- is.na(empty_idx) | !empty_idx
          if (!all(keep_idx)) shp_sf <- shp_sf[keep_idx, , drop = FALSE]
          if (nrow(shp_sf) == 0) next

          geom_types <- as.character(sf::st_geometry_type(shp_sf, by_geometry = TRUE))
          poly_idx <- !is.na(geom_types) & geom_types %in% c("POLYGON", "MULTIPOLYGON")
          line_idx <- !is.na(geom_types) & geom_types %in% c("LINESTRING", "MULTILINESTRING")
          geom_collection_idx <- !is.na(geom_types) & geom_types %in% c("GEOMETRYCOLLECTION", "GEOMETRY")

          if (any(poly_idx)) {
            plot(sf::st_geometry(shp_sf[poly_idx, , drop = FALSE]), add = TRUE, border = species_color, col = grDevices::adjustcolor(species_color, alpha.f = poly_opacity), lwd = 1)
          }
          if (any(line_idx)) {
            plot(sf::st_geometry(shp_sf[line_idx, , drop = FALSE]), add = TRUE, col = species_color, lwd = 3)
            if (!(species_name %in% legend_species)) {
              legend_species <- c(legend_species, species_name)
              legend_colors <- c(legend_colors, species_color)
            }
          }

          if (any(geom_collection_idx)) {
            extracted_line <- suppressWarnings(
              sf::st_collection_extract(shp_sf[geom_collection_idx, , drop = FALSE], "LINESTRING")
            )
            if (!is.null(extracted_line) && nrow(extracted_line) > 0) {
              plot(sf::st_geometry(extracted_line), add = TRUE, col = species_color, lwd = 3)
              if (!(species_name %in% legend_species)) {
                legend_species <- c(legend_species, species_name)
                legend_colors <- c(legend_colors, species_color)
              }
            }
          }
        }, error = function(e) NULL)
      }
    }

    if (!is.null(map_occurrence) && nrow(map_occurrence) > 0) {
      species_colors <- get_species_color_map(unique(map_occurrence$spp))
      for (sp in unique(map_occurrence$spp)) {
        sp_data <- map_occurrence[map_occurrence$spp == sp, , drop = FALSE]
        sp_color <- unname(species_colors[sp])
        if (is.na(sp_color)) sp_color <- "#2C7FB8"
        points(sp_data$long, sp_data$lat, pch = 21, cex = 0.8, bg = sp_color, col = "black")
      }
    }

    if (length(legend_species) == 0) {
      fallback_taxa <- character(0)

      if (length(preferred_taxa) > 0) {
        fallback_taxa <- preferred_taxa
      }

      if (length(fallback_taxa) == 0 && !is.null(data_store$loaded_shapefiles) && length(data_store$loaded_shapefiles) > 0) {
        fallback_taxa <- unique(vapply(seq_along(data_store$loaded_shapefiles), function(i) {
          layer_key <- names(data_store$loaded_shapefiles)[i]
          layer_info <- data_store$shapefile_info[[layer_key]]
          layer_species_name(layer_info, layer_key)
        }, character(1)))
        fallback_taxa <- fallback_taxa[!grepl("mintreeall|ancterminal", fallback_taxa, ignore.case = TRUE)]
      }

      fallback_taxa <- fallback_taxa[nzchar(fallback_taxa)]
      if (length(fallback_taxa) > 0) {
        palette_colors <- unname(data_store$species_colors[fallback_taxa])
        if (length(palette_colors) != length(fallback_taxa)) {
          palette_colors <- rep(NA_character_, length(fallback_taxa))
        }
        missing_idx <- is.na(palette_colors)
        if (any(missing_idx)) {
          gen_cols <- grDevices::hcl.colors(sum(missing_idx), "Dark 3")
          palette_colors[missing_idx] <- gen_cols
        }
        legend_species <- fallback_taxa
        legend_colors <- palette_colors
      }
    }

    if (length(legend_species) > 0) {
      keep <- !duplicated(legend_species)
      legend(
        x = "bottomleft",
        legend = legend_species[keep],
        col = legend_colors[keep],
        lwd = 3,
        bty = "n",
        cex = 1.05,
        title = "MST tracks"
      )
    }
  })
  
  distribution_visible_groups <- reactiveVal(NULL)
  distribution_layer_catalog <- reactiveVal(list())
  polygon_opacity_debounced <- shiny::debounce(reactive(input$polygon_opacity %||% 0.5), millis = 250)

  observeEvent(input$distribution_map_groups, {
    distribution_visible_groups(input$distribution_map_groups)
  }, ignoreInit = TRUE)

  # Group overlay layer names by layer type for quick bulk Show/Hide controls
  classify_distribution_groups <- function(overlay_groups, secondary_names = character(0), grid_res_txt = NULL) {
    overlay_groups <- unique(as.character(overlay_groups))
    overlay_groups <- overlay_groups[!is.na(overlay_groups) & nzchar(overlay_groups)]
    if (length(overlay_groups) == 0) {
      return(list())
    }

    study_set <- unique(c("Study Area", as.character(secondary_names)))
    is_study <- overlay_groups %in% study_set
    is_grid <- !is_study & (grepl("^Grid ", overlay_groups) | grepl(" - Grid$", overlay_groups))
    is_polygon <- !is_study & !is_grid & grepl(" - Polygon$", overlay_groups)
    is_track <- !is_study & !is_grid & !is_polygon & grepl(" - Tracks$", overlay_groups)
    is_point <- !is_study & !is_grid & !is_polygon & !is_track & grepl(" - Points$", overlay_groups)
    is_raster <- !is_study & !is_grid & !is_polygon & !is_track & !is_point &
      (grepl(" - Presence raster$", overlay_groups) | grepl(" - Raster$", overlay_groups))
    is_occ <- !is_study & !is_grid & !is_polygon & !is_track & !is_point & !is_raster &
      grepl(" - Occurrence points$", overlay_groups)
    is_other <- !(is_study | is_grid | is_polygon | is_track | is_point | is_raster | is_occ)

    grid_label <- if (!is.null(grid_res_txt) && nzchar(grid_res_txt) &&
                      any(grepl(paste0("^Grid ", grid_res_txt, " x ", grid_res_txt, " deg"), overlay_groups))) {
      paste0("Grid ", grid_res_txt, " x ", grid_res_txt, " deg")
    } else {
      "Grid layers"
    }

    defs <- list(
      study_area = list(label = "Study Area", groups = overlay_groups[is_study]),
      grid = list(label = grid_label, groups = overlay_groups[is_grid]),
      polygons = list(label = "Extrapolated polygons", groups = overlay_groups[is_polygon]),
      tracks = list(label = "MST tracks", groups = overlay_groups[is_track]),
      points = list(label = "Point layers", groups = overlay_groups[is_point]),
      rasters = list(label = "Presence rasters", groups = overlay_groups[is_raster]),
      occurrence_points = list(label = "Occurrence points", groups = overlay_groups[is_occ]),
      other = list(label = "Other layers", groups = overlay_groups[is_other])
    )

    Filter(function(x) length(x$groups) > 0, defs)
  }

  output$viz_layer_type_controls_ui <- renderUI({
    catalog <- distribution_layer_catalog()
    if (is.null(catalog) || length(catalog) == 0) {
      return(NULL)
    }

    total_layers <- sum(vapply(catalog, function(x) length(x$groups), integer(1)))
    layer_word <- if (total_layers == 1L) "layer" else "layers"
    chips <- lapply(names(catalog), function(cat_id) {
      entry <- catalog[[cat_id]]
      div(
        class = "viz-layer-chip",
        tags$span(
          strong(entry$label),
          sprintf(" (%d)", length(entry$groups))
        ),
        actionButton(paste0("viz_show_", cat_id), "Show", class = "btn btn-default btn-xs"),
        actionButton(paste0("viz_hide_", cat_id), "Hide", class = "btn btn-default btn-xs")
      )
    })

    div(
      class = "viz-layer-bar",
      div(
        style = "display: flex; align-items: center; flex-wrap: wrap; gap: 8px;",
        tags$span(
          strong("Quick layer visibility by type"),
          sprintf(" (%d %s):", total_layers, layer_word),
          style = "color: #2c5aa0; font-size: 13px;"
        ),
        actionButton("viz_show_all_layers", "Show all", class = "btn btn-primary btn-xs"),
        actionButton("viz_hide_all_layers", "Hide all", class = "btn btn-default btn-xs")
      ),
      div(class = "viz-layer-chips", chips)
    )
  })

  observeEvent(input$viz_show_all_layers, {
    catalog <- distribution_layer_catalog()
    all_groups <- unique(unlist(lapply(catalog, `[[`, "groups"), use.names = FALSE))
    if (length(all_groups) > 0) {
      leaflet::leafletProxy("distribution_map") %>% leaflet::showGroup(all_groups)
      distribution_visible_groups(all_groups)
    }
  }, ignoreInit = TRUE)

  observeEvent(input$viz_hide_all_layers, {
    catalog <- distribution_layer_catalog()
    all_groups <- unique(unlist(lapply(catalog, `[[`, "groups"), use.names = FALSE))
    if (length(all_groups) > 0) {
      leaflet::leafletProxy("distribution_map") %>% leaflet::hideGroup(all_groups)
      distribution_visible_groups(character(0))
    }
  }, ignoreInit = TRUE)

  for (cat_id_val in c("study_area", "grid", "polygons", "tracks", "points", "rasters", "occurrence_points", "other")) {
    local({
      cat_id <- cat_id_val
      observeEvent(input[[paste0("viz_show_", cat_id)]], {
        catalog <- distribution_layer_catalog()
        entry <- catalog[[cat_id]]
        if (!is.null(entry) && length(entry$groups) > 0) {
          leaflet::leafletProxy("distribution_map") %>% leaflet::showGroup(entry$groups)
          all_groups <- unique(unlist(lapply(catalog, `[[`, "groups"), use.names = FALSE))
          cur <- distribution_visible_groups()
          if (is.null(cur)) cur <- all_groups
          distribution_visible_groups(unique(c(cur, entry$groups)))
        }
      }, ignoreInit = TRUE)

      observeEvent(input[[paste0("viz_hide_", cat_id)]], {
        catalog <- distribution_layer_catalog()
        entry <- catalog[[cat_id]]
        if (!is.null(entry) && length(entry$groups) > 0) {
          leaflet::leafletProxy("distribution_map") %>% leaflet::hideGroup(entry$groups)
          all_groups <- unique(unlist(lapply(catalog, `[[`, "groups"), use.names = FALSE))
          cur <- distribution_visible_groups()
          if (is.null(cur)) cur <- all_groups
          distribution_visible_groups(setdiff(cur, entry$groups))
        }
      }, ignoreInit = TRUE)
    })
  }

  output$distribution_map <- renderLeaflet({
    poly_opacity <- polygon_opacity_debounced()
    method_label_map <- c(
      occurrence_only = "Occurrence Only",
      buffer = "Buffer",
      convex_hull = "Convex Hull",
      mst = "MST",
      irregular_bins = "Irregular Bins"
    )
    active_render_method <- data_store$visual_layers_method %||% data_store$extrap_method
    active_method_label <- unname(method_label_map[active_render_method])
    overlay_all_methods <- isTRUE(input$viz_overlay_all_methods)
    is_mst_node_mode <- identical(active_render_method, "mst") && ((input$mst_level %||% "") %in% c("node", "node_taxa"))

    # Create base map
    m <- leaflet::leaflet() %>%
      leaflet::addProviderTiles("OpenStreetMap.Mapnik") %>%
      leaflet::addMapPane("presence-rasters", zIndex = 350) %>%
      leaflet::addMapPane("range-polygons", zIndex = 420) %>%
      leaflet::addMapPane("mst-traces", zIndex = 450) %>%
      leaflet::addMapPane("occurrence-points", zIndex = 460)

    overlay_groups <- c("Study Area")

    selected_species <- character(0)
    map_occurrence <- data_store$analysis_occurrence %||% data_store$occurrence
    
    # Add study area shapefile if available
    if (!is.null(data_store$study_area_shapefile)) {
      tryCatch({
        shapefile_sf <- normalize_to_wgs84_sf(data_store$study_area_shapefile)
        m <- m %>%
          leaflet::addPolygons(
            data = shapefile_sf,
            color = "black",
            weight = 2,
            fillColor = "lightblue",
            fillOpacity = poly_opacity,
            popup = "Study Area",
            options = leaflet::pathOptions(pane = "range-polygons"),
            group = "Study Area"
          )
      }, error = function(e) {
        warning("Could not add study area shapefile: ", e$message)
      })
    }

    # Add optional secondary study areas (irregular polygons uploaded by user)
    if (!is.null(data_store$secondary_study_areas) && length(data_store$secondary_study_areas) > 0) {
      for (secondary_name in names(data_store$secondary_study_areas)) {
        tryCatch({
          secondary_sf <- normalize_to_wgs84_sf(data_store$secondary_study_areas[[secondary_name]])
          if (nrow(secondary_sf) == 0) next

          group_name <- secondary_name
          m <- m %>%
            leaflet::addPolygons(
              data = secondary_sf,
              color = "#1F78B4",
              weight = 2,
              dashArray = "6,4",
              fill = FALSE,
              popup = secondary_name,
              options = leaflet::pathOptions(pane = "range-polygons"),
              group = group_name
            )

          overlay_groups <- c(overlay_groups, group_name)
        }, error = function(e) {
          warning("Could not add secondary study area shapefile: ", e$message)
        })
      }
    }

    grid_res_label <- data_store$regular_grid_res
    grid_res_txt <- if (!is.null(grid_res_label) && is.finite(grid_res_label)) {
      format(grid_res_label, scientific = FALSE, trim = TRUE)
    } else {
      "custom"
    }
    grid_group_all <- paste0("Grid ", grid_res_txt, " x ", grid_res_txt, " deg - All cells")
    grid_group_presence <- paste0("Grid ", grid_res_txt, " x ", grid_res_txt, " deg - Occupied")
    extrap_grid_label <- data_store$regular_grid_presence_extrap_label %||% active_method_label %||% "Extrapolation"
    grid_group_presence_points <- paste0("Grid ", grid_res_txt, " x ", grid_res_txt, " deg - All taxa - Occurrence points")
    grid_group_presence_extrap <- paste0("Grid ", grid_res_txt, " x ", grid_res_txt, " deg - All taxa - ", extrap_grid_label)

    if (!is.null(data_store$regular_grid_all_sf) && nrow(data_store$regular_grid_all_sf) > 0) {
      m <- m %>% leaflet::addPolygons(
        data = data_store$regular_grid_all_sf,
        color = "#4d4d4d",
        weight = 1,
        fill = FALSE,
        popup = ~paste("Grid cell:", grid_id),
        options = leaflet::pathOptions(pane = "range-polygons"),
        group = grid_group_all
      )
      overlay_groups <- c(overlay_groups, grid_group_all)
    }

    if (!is.null(data_store$regular_grid_presence_extrap_sf) && nrow(data_store$regular_grid_presence_extrap_sf) > 0) {
      m <- m %>% leaflet::addPolygons(
        data = data_store$regular_grid_presence_extrap_sf,
        color = "#1f9e89",
        weight = 1,
        fillColor = "#1f9e89",
        fillOpacity = poly_opacity,
        popup = ~paste0(extrap_grid_label, " occupied grid cell: ", grid_id),
        options = leaflet::pathOptions(pane = "range-polygons"),
        group = grid_group_presence_extrap
      )
      overlay_groups <- c(overlay_groups, grid_group_presence_extrap)
    } else if (!is.null(data_store$regular_grid_presence_sf) && nrow(data_store$regular_grid_presence_sf) > 0) {
      m <- m %>% leaflet::addPolygons(
        data = data_store$regular_grid_presence_sf,
        color = "#1f9e89",
        weight = 1,
        fillColor = "#1f9e89",
        fillOpacity = poly_opacity,
        popup = ~paste("Occupied grid cell:", grid_id),
        options = leaflet::pathOptions(pane = "range-polygons"),
        group = grid_group_presence
      )
      overlay_groups <- c(overlay_groups, grid_group_presence)
    }

    if (!is.null(data_store$regular_grid_presence_points_sf) && nrow(data_store$regular_grid_presence_points_sf) > 0) {
      m <- m %>% leaflet::addPolygons(
        data = data_store$regular_grid_presence_points_sf,
        color = "#355C7D",
        weight = 1,
        fillColor = "#355C7D",
        fillOpacity = poly_opacity,
        popup = ~paste("Occurrence-point occupied grid cell:", grid_id),
        options = leaflet::pathOptions(pane = "range-polygons"),
        group = grid_group_presence_points
      )
      overlay_groups <- c(overlay_groups, grid_group_presence_points)
    }

    if (!is.null(data_store$regular_grid_presence_by_taxon) && length(data_store$regular_grid_presence_by_taxon) > 0) {
      taxa_grid_names <- names(data_store$regular_grid_presence_by_taxon)
      taxa_grid_colors <- get_species_color_map(taxa_grid_names)
      for (tx in taxa_grid_names) {
        tx_sf <- data_store$regular_grid_presence_by_taxon[[tx]]
        if (is.null(tx_sf) || nrow(tx_sf) == 0) next
        tx_col <- unname(taxa_grid_colors[tx])
        if (is.na(tx_col) || !nzchar(tx_col)) tx_col <- "#2C7FB8"
        tx_label <- if (!is.null(data_store$regular_grid_presence_extrap_by_taxon) && length(data_store$regular_grid_presence_extrap_by_taxon) > 0) {
          paste0(tx, " (", extrap_grid_label, ")")
        } else {
          paste0(tx, " (presence)")
        }
        tx_group <- paste0("Grid ", grid_res_txt, " x ", grid_res_txt, " deg - ", tx_label)
        m <- m %>% leaflet::addPolygons(
          data = tx_sf,
          color = tx_col,
          weight = 1,
          fillColor = tx_col,
          fillOpacity = poly_opacity,
          popup = ~paste0("Taxon: ", tx, "<br>Occupied grid cell: ", grid_id),
          options = leaflet::pathOptions(pane = "range-polygons"),
          group = tx_group
        )
        overlay_groups <- c(overlay_groups, tx_group)
      }
    }

    if (!is.null(data_store$regular_grid_presence_points_by_taxon) && length(data_store$regular_grid_presence_points_by_taxon) > 0) {
      taxa_grid_names <- names(data_store$regular_grid_presence_points_by_taxon)
      taxa_grid_colors <- get_species_color_map(taxa_grid_names)
      for (tx in taxa_grid_names) {
        tx_sf <- data_store$regular_grid_presence_points_by_taxon[[tx]]
        if (is.null(tx_sf) || nrow(tx_sf) == 0) next
        tx_col <- unname(taxa_grid_colors[tx])
        if (is.na(tx_col) || !nzchar(tx_col)) tx_col <- "#355C7D"
        tx_group <- paste0("Grid ", grid_res_txt, " x ", grid_res_txt, " deg - ", tx, " (occurrence points)")
        m <- m %>% leaflet::addPolygons(
          data = tx_sf,
          color = tx_col,
          weight = 1,
          fillColor = tx_col,
          fillOpacity = poly_opacity,
          popup = ~paste0("Taxon: ", tx, "<br>Occurrence-point grid cell: ", grid_id),
          options = leaflet::pathOptions(pane = "range-polygons"),
          group = tx_group
        )
        overlay_groups <- c(overlay_groups, tx_group)
      }
    }

    # Add irregular polygon grids by taxon
    if (!is.null(data_store$irregular_polygon_grids_by_taxon) && length(data_store$irregular_polygon_grids_by_taxon) > 0) {
      taxa_grid_names <- names(data_store$irregular_polygon_grids_by_taxon)
      taxa_grid_colors <- get_species_color_map(taxa_grid_names)
      for (tx in taxa_grid_names) {
        tx_sf <- data_store$irregular_polygon_grids_by_taxon[[tx]]
        if (is.null(tx_sf) || nrow(tx_sf) == 0) next
        tx_col <- unname(taxa_grid_colors[tx])
        if (is.na(tx_col) || !nzchar(tx_col)) tx_col <- "#2C7FB8"
        tx_label <- paste0(tx, " (irregular polygon)")
        tx_group <- paste0("Grid ", grid_res_txt, " x ", grid_res_txt, " deg - ", tx_label)
        m <- m %>% leaflet::addPolygons(
          data = tx_sf,
          color = tx_col,
          weight = 1,
          fillColor = tx_col,
          fillOpacity = poly_opacity,
          popup = ~paste0("Taxon: ", tx, "<br>Polygon-based grid cell: ", grid_id),
          options = leaflet::pathOptions(pane = "range-polygons"),
          group = tx_group
        )
        overlay_groups <- c(overlay_groups, tx_group)
      }
    }

    # Add extrapolation polygons with species names and dynamic opacity
    if (!is.null(data_store$loaded_shapefiles) && length(data_store$loaded_shapefiles) > 0) {
      for (i in seq_along(data_store$loaded_shapefiles)) {
        tryCatch({
          shp_sf <- normalize_to_wgs84_sf(data_store$loaded_shapefiles[[i]])
          empty_idx <- tryCatch(sf::st_is_empty(shp_sf), error = function(e) rep(FALSE, nrow(shp_sf)))
          keep_idx <- is.na(empty_idx) | !empty_idx
          if (!all(keep_idx)) {
            shp_sf <- shp_sf[keep_idx, , drop = FALSE]
          }
          if (nrow(shp_sf) == 0) {
            next
          }
          
          layer_key <- names(data_store$loaded_shapefiles)[i]
          layer_info <- data_store$shapefile_info[[layer_key]]
          if (!overlay_all_methods && !is.null(active_method_label) && !is.null(layer_info) && !is.null(layer_info$method) && !identical(layer_info$method, active_method_label)) {
            next
          }
          species_name <- layer_species_name(layer_info, layer_key)
          source_name <- if (!is.null(layer_info) && !is.null(layer_info$path)) {
            basename(layer_info$path)
          } else {
            basename(layer_key)
          }
          base_name <- tools::file_path_sans_ext(source_name)
          if (is_helper_points_layer(base_name)) {
            next
          }
          if (is_mst_internal_helper_layer(base_name, species_name)) {
            next
          }
          if (is_mst_onlyterminal_points_layer(base_name, species_name) && !identical(input$mst_level %||% "", "node_taxa")) {
            next
          }
          is_grid_layer <- grepl("^q[0-9]+$", base_name, ignore.case = TRUE) || grepl("^GRIDS_", base_name, ignore.case = TRUE)
          
          # Get color for this species from pre-calculated palette
          species_color <- unname(data_store$species_colors[species_name])
          if (is.na(species_color)) {
            species_color <- "#FF6B6B"  # Default color
          }
          
          # Get opacity from slider
          opacity <- poly_opacity
          if (is.null(opacity)) opacity <- 0.5
          
          is_summary_layer <- grepl("species_richness_bins", basename(layer_key), fixed = TRUE)
          if (length(selected_species) == 0 || species_name %in% selected_species || is_summary_layer) {
            geom_types <- as.character(sf::st_geometry_type(shp_sf, by_geometry = TRUE))

            poly_idx <- !is.na(geom_types) & geom_types %in% c("POLYGON", "MULTIPOLYGON")
            line_idx <- !is.na(geom_types) & geom_types %in% c("LINESTRING", "MULTILINESTRING")
            point_idx <- !is.na(geom_types) & geom_types %in% c("POINT", "MULTIPOINT")

            if (any(poly_idx)) {
              polygon_group <- if (is_grid_layer) {
                paste0(base_name, " - Grid")
              } else {
                paste0(species_name, " - Polygon")
              }
              m <- m %>%
                leaflet::addPolygons(
                  data = shp_sf[poly_idx, , drop = FALSE],
                  color = if (is_grid_layer) "#2b2b2b" else species_color,
                  weight = if (is_grid_layer) 0.8 else 1,
                  opacity = if (is_grid_layer) opacity else 1,
                  fillColor = if (is_grid_layer) "#FFFFFF" else species_color,
                  fillOpacity = opacity,
                  popup = if (is_grid_layer) paste("Grid layer:", base_name) else paste("Species:", species_name),
                  options = leaflet::pathOptions(pane = "range-polygons"),
                  group = polygon_group
                )
              overlay_groups <- c(overlay_groups, polygon_group)
            }

            if (any(line_idx)) {
              mst_group <- paste0(species_name, " - Tracks")
              m <- m %>%
                leaflet::addPolylines(
                  data = shp_sf[line_idx, , drop = FALSE],
                  color = species_color,
                  weight = 3,
                  opacity = pmax(opacity, 0.6),
                  popup = paste("MST Track:", species_name),
                  options = leaflet::pathOptions(pane = "mst-traces"),
                  group = mst_group
                )
              overlay_groups <- c(overlay_groups, mst_group)
            }

            if (any(point_idx)) {
              point_group <- paste0(species_name, " - Points")
              m <- m %>%
                leaflet::addCircleMarkers(
                  data = shp_sf[point_idx, , drop = FALSE],
                  radius = 4,
                  color = "black",
                  weight = 1,
                  fillColor = species_color,
                  fillOpacity = pmax(opacity, 0.5),
                  popup = paste("Point Layer:", species_name),
                  options = leaflet::pathOptions(pane = "occurrence-points"),
                  group = point_group
                )
              overlay_groups <- c(overlay_groups, point_group)
            }

            geom_collection_idx <- !is.na(geom_types) & geom_types %in% c("GEOMETRYCOLLECTION", "GEOMETRY")
            if (any(geom_collection_idx)) {
              geom_collection_sf <- shp_sf[geom_collection_idx, , drop = FALSE]

              extracted_poly <- suppressWarnings(sf::st_collection_extract(geom_collection_sf, "POLYGON"))
              if (!is.null(extracted_poly) && nrow(extracted_poly) > 0) {
                polygon_group <- if (is_grid_layer) {
                  paste0(base_name, " - Grid")
                } else {
                  paste0(species_name, " - Polygon")
                }
                m <- m %>%
                  leaflet::addPolygons(
                    data = extracted_poly,
                    color = if (is_grid_layer) "#2b2b2b" else species_color,
                    weight = if (is_grid_layer) 0.8 else 1,
                    opacity = if (is_grid_layer) opacity else 1,
                    fillColor = if (is_grid_layer) "#FFFFFF" else species_color,
                    fillOpacity = opacity,
                    popup = if (is_grid_layer) paste("Grid layer:", base_name) else paste("Species:", species_name),
                    options = leaflet::pathOptions(pane = "range-polygons"),
                    group = polygon_group
                  )
                overlay_groups <- c(overlay_groups, polygon_group)
              }

              extracted_line <- suppressWarnings(sf::st_collection_extract(geom_collection_sf, "LINESTRING"))
              if (!is.null(extracted_line) && nrow(extracted_line) > 0) {
                mst_group <- paste0(species_name, " - Tracks")
                m <- m %>%
                  leaflet::addPolylines(
                    data = extracted_line,
                    color = species_color,
                    weight = 3,
                    opacity = pmax(opacity, 0.6),
                    popup = paste("MST Track:", species_name),
                    options = leaflet::pathOptions(pane = "mst-traces"),
                    group = mst_group
                  )
                overlay_groups <- c(overlay_groups, mst_group)
              }

              extracted_point <- suppressWarnings(sf::st_collection_extract(geom_collection_sf, "POINT"))
              if (!is.null(extracted_point) && nrow(extracted_point) > 0) {
                point_group <- paste0(species_name, " - Points")
                m <- m %>%
                  leaflet::addCircleMarkers(
                    data = extracted_point,
                    radius = 4,
                    color = "black",
                    weight = 1,
                    fillColor = species_color,
                    fillOpacity = pmax(opacity, 0.5),
                    popup = paste("Point Layer:", species_name),
                    options = leaflet::pathOptions(pane = "occurrence-points"),
                    group = point_group
                  )
                overlay_groups <- c(overlay_groups, point_group)
              }
            }
          }
        }, error = function(e) {
          warning("Could not add map layer ", i, ": ", e$message)
        })
      }
    }

    if (isTRUE(input$viz_show_grid) && !is.null(data_store$loaded_rasters) && length(data_store$loaded_rasters) > 0) {
      for (i in seq_along(data_store$loaded_rasters)) {
        tryCatch({
          raster_key <- names(data_store$loaded_rasters)[i]
          rast_name <- basename(raster_key)

          # Ignore legacy helper rasters (q5, q10, etc.)
          if (grepl("_q[0-9]+", rast_name, ignore.case = TRUE)) {
            next
          }

          layer_info <- data_store$shapefile_info[[raster_key]]
          if (!overlay_all_methods && !is.null(active_method_label) && !is.null(layer_info) && !is.null(layer_info$method) && !identical(layer_info$method, active_method_label)) {
            next
          }
          raster_species <- if (!is.null(layer_info) && !is.null(layer_info$species_id) && !is.na(layer_info$species_id)) layer_info$species_id else NA_character_
          if (!is.na(raster_species) && length(selected_species) > 0 && !(raster_species %in% selected_species)) {
            next
          }
          rr <- raster::raster(data_store$loaded_rasters[[i]])
          vals <- raster::values(rr)
          vals <- vals[is.finite(vals)]
          if (length(vals) > 0) {
            pal <- leaflet::colorNumeric("YlOrRd", domain = vals, na.color = "transparent")
            raster_group <- if (is_mst_node_mode) {
              "mintreeall_ancterminal - Presence raster"
            } else if (!is.na(raster_species)) {
              paste0(raster_species, " - Presence raster")
            } else {
              paste0(rast_name, " - Raster")
            }
            m <- m %>% leaflet::addRasterImage(
              rr,
              colors = pal,
              opacity = 0.45,
              options = leaflet::gridOptions(zIndex = 1, pane = "presence-rasters"),
              group = raster_group
            )
            overlay_groups <- c(overlay_groups, raster_group)
          }
        }, error = function(e) {
          warning("Could not add raster ", i, ": ", e$message)
        })
      }
    }
    
    # Add occurrence points with colors by species
    if (!is.null(map_occurrence) && nrow(map_occurrence) > 0) {
      # Build a robust per-species color map for the current occurrence layer
      species_colors <- get_species_color_map(unique(map_occurrence$spp))
      
      # Add points by species to allow toggling them with the polygons
      for (sp in unique(map_occurrence$spp)) {
        if (length(selected_species) > 0 && !(sp %in% selected_species)) {
          next
        }
        sp_data <- map_occurrence[map_occurrence$spp == sp, ]
        sp_color <- unname(species_colors[sp])
        if (is.na(sp_color) || !nzchar(sp_color)) {
          sp_color <- "#2C7FB8"
        }
        point_group <- paste0(sp, " - Occurrence points")
        
        m <- m %>%
          leaflet::addCircleMarkers(
            data = sp_data,
            lng = ~long,
            lat = ~lat,
            radius = 5,
            color = "black",
            weight = 1,
            fillColor = sp_color,
            fillOpacity = poly_opacity,
            popup = ~paste("Species:", spp),
            options = leaflet::pathOptions(pane = "occurrence-points"),
            group = point_group
          )
        overlay_groups <- c(overlay_groups, point_group)
      }
    }

    overlay_groups <- unique(overlay_groups)
    secondary_names <- if (!is.null(data_store$secondary_study_areas)) names(data_store$secondary_study_areas) else character(0)
    distribution_layer_catalog(classify_distribution_groups(
      overlay_groups = overlay_groups,
      secondary_names = secondary_names,
      grid_res_txt = grid_res_txt
    ))
    
    # Add layer control
    m <- m %>%
      leaflet::addLayersControl(
        overlayGroups = overlay_groups,
        options = leaflet::layersControlOptions(collapsed = FALSE)
      )

    saved_groups <- isolate(distribution_visible_groups())
    if (!is.null(saved_groups) && length(saved_groups) > 0) {
      keep_groups <- intersect(overlay_groups, saved_groups)
      if (length(keep_groups) > 0) {
        hide_groups <- setdiff(overlay_groups, keep_groups)
        if (length(hide_groups) > 0) {
          m <- m %>% leaflet::hideGroup(hide_groups)
        }
      }
    }

    # Fit bounds to show all data
    if (!is.null(map_occurrence) && nrow(map_occurrence) > 0) {
      m <- m %>%
        leaflet::fitBounds(
          lng1 = min(map_occurrence$long, na.rm = TRUE),
          lat1 = min(map_occurrence$lat, na.rm = TRUE),
          lng2 = max(map_occurrence$long, na.rm = TRUE),
          lat2 = max(map_occurrence$lat, na.rm = TRUE)
        )
    }
    
    m
  })

  # Render dynamic occurrence point taxa checkboxes
  output$occ_point_checkboxes_ui <- renderUI({
    if (!isTRUE(input$show_occ_points)) {
      return(NULL)
    }
    
    # Get available taxa from occurrence data
    if (is.null(data_store$occurrence) || nrow(data_store$occurrence) == 0) {
      return(NULL)
    }
    
    occ_df <- data_store$occurrence
    if (is.null(occ_df$spp)) {
      return(NULL)
    }
    
    taxa_occ_names <- unique(occ_df$spp)
    taxa_occ_names <- sort(taxa_occ_names)
    
    if (length(taxa_occ_names) == 0) {
      return(NULL)
    }
    
    # Create checkboxes for each taxon
    checkbox_list <- lapply(taxa_occ_names, function(tx) {
      checkboxInput(
        inputId = paste0("occ_taxon_", tx),
        label = tx,
        value = TRUE
      )
    })
    
    # Add a header
    div(
      style = "padding: 5px;",
      do.call(tagList, checkbox_list)
    )
  })

  # Render dynamic grid taxa checkboxes
  output$taxon_checkboxes_ui <- renderUI({
    if (!isTRUE(input$show_occ_grids)) {
      return(NULL)
    }
    
    # Get available taxa from grid files
    out_dir <- data_store$output_dir
    if (is.null(out_dir) || !dir.exists(file.path(out_dir, "out_grid"))) {
      return(NULL)
    }
    
    grid_dir <- file.path(out_dir, "out_grid")
    grid_res <- data_store$regular_grid_res %||% 15
    method <- data_store$method %||% "occurrence_only"
    
    grid_pattern <- paste0("GRIDS_taxon_.*_", method, "_q", grid_res, "\\.shp$")
    grid_files <- list.files(grid_dir, pattern = grid_pattern, full.names = TRUE)
    
    if (length(grid_files) == 0) {
      return(NULL)
    }
    
    taxa_grid_names <- unique(gsub(paste0(".*GRIDS_taxon_(.*)_", method, "_q.*"), "\\1", grid_files))
    taxa_grid_names <- sort(taxa_grid_names)
    
    # Create checkboxes for each taxon
    checkbox_list <- lapply(taxa_grid_names, function(tx) {
      checkboxInput(
        inputId = paste0("taxon_", tx),
        label = tx,
        value = TRUE
      )
    })
    
    # Add a header
    div(
      style = "margin-top: 10px; margin-bottom: 10px; padding: 10px; background-color: #f5f5f5; border-radius: 4px;",
      p(strong("Select taxa to display:"), style = "margin: 0 0 10px 0;"),
      do.call(tagList, checkbox_list)
    )
  })

  # Render Occurrence Points Distribution map (static plot)
  output$occurrence_distribution_map <- renderPlot({
    # Force reactivity on checkbox inputs
    input$show_occ_grids
    input$show_occ_points
    input$occ_dist_opacity
    
    # Set up the plot area
    if (!is.null(data_store$study_area_shapefile)) {
      # Plot study area as base
      plot(data_store$study_area_shapefile, col = "gray95", border = "gray35", axes = TRUE,
           main = "Occurrence Points Distribution by Taxon")
    } else if (!is.null(data_store$occurrence) && nrow(data_store$occurrence) > 0) {
      # Or use occurrence extent if no shapefile
      plot(
        range(data_store$occurrence$long, na.rm = TRUE),
        range(data_store$occurrence$lat, na.rm = TRUE),
        type = "n", xlab = "Longitude", ylab = "Latitude", axes = TRUE,
        main = "Occurrence Points Distribution by Taxon"
      )
    } else {
      plot(1, type = "n", axes = FALSE, xlab = "", ylab = "",
           main = "No data available")
      return()
    }
    
    # Add grids by taxon if show_occ_grids is TRUE - load directly from shapefile
    if (isTRUE(input$show_occ_grids)) {
      tryCatch({
        cat("\n=== DEBUG: Starting grid loading ===\n")
        out_dir <- data_store$output_dir
        cat("DEBUG: out_dir =", out_dir, "\n")
        
        if (!is.null(out_dir) && dir.exists(file.path(out_dir, "out_grid"))) {
          grid_dir <- file.path(out_dir, "out_grid")
          cat("DEBUG: grid_dir =", grid_dir, "\n")
          cat("DEBUG: grid_dir exists =", dir.exists(grid_dir), "\n")
          
          grid_res <- data_store$regular_grid_res %||% 15
          method <- data_store$method %||% "occurrence_only"
          cat("DEBUG: grid_res =", grid_res, ", method =", method, "\n")
          
          # Find all grid shapefiles
          grid_pattern <- paste0("GRIDS_taxon_.*_", method, "_q", grid_res, "\\.shp$")
          cat("DEBUG: grid_pattern =", grid_pattern, "\n")
          grid_files <- list.files(grid_dir, pattern = grid_pattern, full.names = TRUE)
          cat("DEBUG: Found", length(grid_files), "grid files\n")
          if (length(grid_files) > 0) cat("DEBUG: First file:", grid_files[1], "\n")
          
          if (length(grid_files) > 0) {
            taxa_grid_names <- unique(gsub(paste0(".*GRIDS_taxon_(.*)_", method, "_q.*"), "\\1", grid_files))
            cat("DEBUG: taxa_grid_names =", paste(taxa_grid_names, collapse = ", "), "\n")
            taxa_grid_colors <- get_species_color_map(taxa_grid_names)
            
            for (tx in taxa_grid_names) {
              # Check if this taxon is selected
              taxon_checkbox_id <- paste0("taxon_", tx)
              if (!isTRUE(input[[taxon_checkbox_id]])) {
                cat("DEBUG: Skipping taxon", tx, "(not selected)\n")
                next
              }
              
              grid_file <- file.path(grid_dir, paste0("GRIDS_taxon_", tx, "_", method, "_q", grid_res, ".shp"))
              cat("DEBUG: Processing taxon", tx, "- file:", grid_file, "\n")
              cat("DEBUG: File exists =", file.exists(grid_file), "\n")
              
              if (file.exists(grid_file)) {
                tx_sf <- sf::read_sf(grid_file)
                cat("DEBUG: Loaded sf object with", nrow(tx_sf), "rows\n")
                
                if (!is.null(tx_sf) && nrow(tx_sf) > 0) {
                  # Convert sf to Spatial for proper plotting
                  tx_sp <- as(tx_sf, "Spatial")
                  cat("DEBUG: Converted to Spatial\n")
                  
                  tx_col <- unname(taxa_grid_colors[tx])
                  if (is.na(tx_col) || !nzchar(tx_col)) tx_col <- "#2C7FB8"
                  cat("DEBUG: Color =", tx_col, "\n")
                  
                  cat("DEBUG: About to plot taxon", tx, "\n")
                  plot(tx_sp, col = grDevices::adjustcolor(tx_col, alpha.f = input$occ_dist_opacity %||% 0.5),
                       border = tx_col, lwd = 0.5, add = TRUE)
                  cat("DEBUG: Plotted taxon", tx, "\n")
                } else {
                  cat("DEBUG: sf object is NULL or empty\n")
                }
              }
            }
          } else {
            cat("DEBUG: No grid files found!\n")
          }
        } else {
          cat("DEBUG: out_dir is NULL or out_grid doesn't exist\n")
          cat("DEBUG: out_dir is NULL?", is.null(out_dir), "\n")
          if (!is.null(out_dir)) cat("DEBUG: out_grid exists?", dir.exists(file.path(out_dir, "out_grid")), "\n")
        }
        cat("=== DEBUG: Finished grid loading ===\n\n")
      }, error = function(e) {
        cat("ERROR in grid loading:", e$message, "\n")
        warning("Could not add taxon grids: ", e$message)
      })
    }
    
    # Add occurrence points by taxon if show_occ_points is TRUE
    if (isTRUE(input$show_occ_points) && !is.null(data_store$occurrence) && nrow(data_store$occurrence) > 0) {
      tryCatch({
        occ_df <- data_store$occurrence
        if (!is.null(occ_df$long) && !is.null(occ_df$lat)) {
          taxa_names <- unique(occ_df$spp)
          taxa_colors <- get_species_color_map(taxa_names)
          
          for (tx in taxa_names) {
            # Check if this taxon is selected
            occ_taxon_checkbox_id <- paste0("occ_taxon_", tx)
            if (!isTRUE(input[[occ_taxon_checkbox_id]])) {
              next
            }
            
            tx_occ <- occ_df[occ_df$spp == tx, ]
            if (nrow(tx_occ) == 0) next
            
            tx_col <- unname(taxa_colors[tx])
            if (is.na(tx_col) || !nzchar(tx_col)) tx_col <- "#2C7FB8"
            
            # Add occurrence points
            points(tx_occ$long, tx_occ$lat, col = tx_col, pch = 16, cex = 1.5)
          }
        }
      }, error = function(e) {
        warning("Could not add occurrence points: ", e$message)
      })
    }
    
    # Add legend for grids
    if (isTRUE(input$show_occ_grids)) {
      tryCatch({
        out_dir <- data_store$output_dir
        if (!is.null(out_dir) && dir.exists(file.path(out_dir, "out_grid"))) {
          grid_dir <- file.path(out_dir, "out_grid")
          grid_res <- data_store$regular_grid_res %||% 15
          method <- data_store$method %||% "occurrence_only"
          
          grid_pattern <- paste0("GRIDS_taxon_.*_", method, "_q", grid_res, "\\.shp$")
          grid_files <- list.files(grid_dir, pattern = grid_pattern, full.names = TRUE)
          
          if (length(grid_files) > 0) {
            taxa_grid_names <- unique(gsub(paste0(".*GRIDS_taxon_(.*)_", method, "_q.*"), "\\1", grid_files))
            taxa_grid_colors <- get_species_color_map(taxa_grid_names)
            legend_cols <- unname(taxa_grid_colors[taxa_grid_names])
            legend("topright", legend = taxa_grid_names, fill = legend_cols, border = "black", cex = 0.8)
          }
        }
      }, error = function(e) {
        # Silently fail if legend cannot be added
      })
    }
  })

  output$irregular_bins_map <- leaflet::renderLeaflet({
    req(!is.null(data_store$irregular_bins_richness))
    bins_sf <- normalize_to_wgs84_sf(data_store$irregular_bins_richness)
    vals <- bins_sf$n_species
    pal <- leaflet::colorNumeric("viridis", domain = vals, na.color = "transparent")

    leaflet::leaflet(bins_sf) %>%
      leaflet::addProviderTiles("CartoDB.Positron") %>%
      leaflet::addPolygons(
        fillColor = ~pal(n_species),
        fillOpacity = 0.6,
        color = "#333333",
        weight = 1,
        popup = ~paste0(
          "Richness (n_species): ", n_species,
          "<br>Species: ", ifelse(is.na(species_list) | species_list == "", "none", species_list)
        )
      ) %>%
      leaflet::addLegend(
        position = "bottomright",
        pal = pal,
        values = vals,
        title = "Species richness"
      )
  })
  
  # Observer to refresh the irregular_bins_map when data changes
  observe({
    if (!is.null(data_store$irregular_bins_richness)) {
      bins_sf <- normalize_to_wgs84_sf(data_store$irregular_bins_richness)
      vals <- bins_sf$n_species
      pal <- leaflet::colorNumeric("viridis", domain = vals, na.color = "transparent")
      
      leaflet::leafletProxy("irregular_bins_map", data = bins_sf) %>%
        leaflet::clearShapes() %>%
        leaflet::clearControls() %>%
        leaflet::addPolygons(
          fillColor = ~pal(n_species),
          fillOpacity = 0.6,
          color = "#333333",
          weight = 1,
          popup = ~paste0(
            "Richness (n_species): ", n_species,
            "<br>Species: ", ifelse(is.na(species_list) | species_list == "", "none", species_list)
          )
        ) %>%
        leaflet::addLegend(
          position = "bottomright",
          pal = pal,
          values = vals,
          title = "Species richness"
        )
    }
  })

  output$irregular_bins_table <- DT::renderDataTable({
    req(!is.null(data_store$irregular_bins_species_table))
    DT::datatable(data_store$irregular_bins_species_table, options = list(pageLength = 10, scrollX = TRUE))
  })
  
  output$download_irregular_bins_table <- downloadHandler(
    filename = function() {
      paste0("irregular_polygon_diversity_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      req(!is.null(data_store$irregular_bins_species_table))
      write.csv(data_store$irregular_bins_species_table, file, row.names = FALSE)
    }
  )
  
  
  output$phylo_tree_plot <- renderPlot({
    if (is.null(data_store$tree)) {
      plot(1, type = "n", main = "No tree loaded")
    } else {
      plot(data_store$tree, main = "Phylogenetic Tree")
    }
  })
  
  # ===== PAE-PCE ANALYSIS TAB =====
  
  # Reactive value to store PAE-PCE results
  pae_results <- reactiveVal(NULL)
  pae_input_matrix_snapshot <- reactiveVal(NULL)
  pae_plot_args <- reactiveVal(NULL)  # Store args to replay plot for download
  pae_log_content <- reactiveVal("")  # Store log text from pae_pce analysis
  
  observeEvent(input$run_pae_pce, {
    # Check if using custom data
    # Get selected method
    selected_method <- input$pae_method_choice %||% "mst"
    use_custom <- (selected_method == "custom")
    
    if (use_custom) {
      # Validate custom data inputs
      if (is.null(input$pae_custom_matrix) || is.null(input$pae_custom_shapefile)) {
        pae_log_content("Error: Please upload both the presence-absence matrix and shapefile for custom data analysis.")
        return()
      }
    } else if (selected_method == "occurrence_only" || selected_method == "occurrence_irregular") {
      # For occurrence_only or occurrence_irregular, validate inputs
      if (is.null(data_store$occurrence)) {
        pae_log_content("Error: No occurrence data loaded. Please load occurrence data in Step 1 first.")
        return()
      }
      # Check if shapefile is loaded
      if (is.null(data_store$study_area_shapefile)) {
        pae_log_content("Error: No study area shapefile loaded. Please load a shapefile in Step 1.")
        return()
      }
      # For occurrence_irregular, check that irregular matrix exists
      if (selected_method == "occurrence_irregular" && is.null(data_store$pres_abs_irregular)) {
        pae_log_content("Error: No irregular polygon matrix available. Please run Step 5 with 'Irregular polygons + regular grid' workflow first.")
        return()
      }
    } else {
      # For MST, MPC, BUFF: check if the selected method has been run
      method_matrix <- switch(selected_method,
        "mst" = data_store$pres_abs_mst,
        "mpc" = data_store$pres_abs_mpc,
        "buffer" = data_store$pres_abs_buff,
        NULL
      )
      
      if (is.null(method_matrix)) {
        pae_log_content(paste0("Error: No presence-absence matrix available for the selected method (", selected_method, ").\nPlease go to Step 5, select the desired extrapolation method, and run it first."))
        return()
      }
      
      # Check if shapefile is loaded
      if (is.null(data_store$mst_context$shapeFile) && is.null(data_store$study_area_shapefile)) {
        pae_log_content("Error: No study area shapefile loaded. Please load a shapefile in Step 1.")
        return()
      }
    }
    # Show running status
    pae_log_content("Running PAE-PCE analysis... This may take a while depending on the number of iterations and species.")
    
    # Run the analysis in a tryCatch block to handle errors gracefully
    tryCatch({
      # Get parameters - distinguish between custom and MST data
      if (use_custom) {
        # Load custom matrix
        mat_raw <- read.csv(input$pae_custom_matrix$datapath, row.names = 1)
        
        # Load custom shapefile
        shp_files <- input$pae_custom_shapefile
        shp_path <- shp_files$datapath[grep("\\.shp$", shp_files$name)]
        if (length(shp_path) == 0) {
          stop("Shapefile (.shp) not found in uploaded files")
        }
        shape <- rgdal::readOGR(shp_path, verbose = FALSE)
        res <- c(input$pae_custom_resol_x, input$pae_custom_resol_y)
      } else if (selected_method == "occurrence_only") {
        # Use occurrence_only matrix and grid resolution stored in Step 5
        mat_raw <- data_store$pres_abs_occurrence_only
        res <- data_store$pres_abs_occurrence_only_grid_res
        shape <- data_store$study_area_shapefile
      } else if (selected_method == "occurrence_irregular") {
        # Use irregular polygon matrix (points -> irregular polygons -> regular grid)
        mat_raw <- data_store$pres_abs_irregular
        res <- data_store$pres_abs_occurrence_only_grid_res
        shape <- data_store$study_area_shapefile
      } else {
        # Use selected method's matrix (MST, MPC, BUFF) with stored grid resolution
        mat_raw <- switch(selected_method,
          "mst" = data_store$pres_abs_mst,
          "mpc" = data_store$pres_abs_mpc,
          "buffer" = data_store$pres_abs_buff,
          NULL
        )
        res <- switch(selected_method,
          "mst" = data_store$pres_abs_mst_grid_res,
          "mpc" = data_store$pres_abs_mpc_grid_res,
          "buffer" = data_store$pres_abs_buff_grid_res,
          data_store$mst_context$resol %||% input$grid_resolution %||% 1
        )
        shape <- data_store$mst_context$shapeFile %||% data_store$study_area_shapefile
      }
      n_iter <- input$pae_n_iterations

      # SpatVector (terra) does not need geometry validation - terra handles it natively.
      # Only validate if shape is Spatial* or sf (which use S2 geometry engine).
      if (inherits(shape, "SpatVector")) {
        # No validation needed - terra handles geometries without S2 issues
      } else if (inherits(shape, "SpatialPolygonsDataFrame") || inherits(shape, "SpatialPolygons")) {
        shape_sf <- sf::st_as_sf(shape)
        sf::sf_use_s2(FALSE)
        shape_sf <- sf::st_make_valid(shape_sf)
        shape_sf <- shape_sf[!sf::st_is_empty(shape_sf), ]
        sf::sf_use_s2(TRUE)
        shape <- as(shape_sf, "Spatial")
      } else if (inherits(shape, "sf")) {
        sf::sf_use_s2(FALSE)
        shape <- sf::st_make_valid(shape)
        shape <- shape[!sf::st_is_empty(shape), ]
        sf::sf_use_s2(TRUE)
      }

      mat <- as.matrix(mat_raw)
      mat_num <- suppressWarnings(matrix(as.numeric(mat), nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat)))
      non_zero_rows <- rowSums(mat_num != 0, na.rm = TRUE) > 0
      is_root_row <- !is.null(rownames(mat)) & rownames(mat) == "ROOT"
      keep_rows <- non_zero_rows | is_root_row

      removed_rows <- rownames(mat)[!keep_rows]
      removed_rows <- removed_rows[!is.na(removed_rows)]
      mat <- mat[keep_rows, , drop = FALSE]

      filter_note <- paste0(
        "PAE input filter: removed ",
        sum(!keep_rows),
        " grid row(s) with all-zero species values",
        ifelse(length(removed_rows) > 0,
               paste0(" [", paste(head(removed_rows, 10), collapse = ", "), ifelse(length(removed_rows) > 10, ", ...", ""), "]"),
               "")
      )

      pae_input_matrix_snapshot(list(
        matrix = mat,
        method = selected_method,
        timestamp = Sys.time(),
        n_rows_before = nrow(mat_raw),
        n_rows = nrow(mat),
        n_cols = ncol(mat),
        has_root = "ROOT" %in% rownames(mat),
        removed_zero_rows = sum(!keep_rows),
        removed_zero_row_names = removed_rows
      ))
      
      # Optional zoom parameters
      xmin <- if(!is.na(input$pae_xmin)) input$pae_xmin else NULL
      xmax <- if(!is.na(input$pae_xmax)) input$pae_xmax else NULL
      ymin <- if(!is.na(input$pae_ymin)) input$pae_ymin else NULL
      ymax <- if(!is.na(input$pae_ymax)) input$pae_ymax else NULL
      
      # Capture plot output
      # Build args list before renderPlot
      pae_args <- list(
        preabsMat = mat,
        shapeFile = shape,
        resol = res,
        N = n_iter,
        gridView = input$pae_grid_view,
        labelGrid = input$pae_label_grid,
        nonHomoplasticSpeciesList = TRUE,
        random_seed = input$pae_seed,
        sobrepo = input$pae_sobrepo,
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax,
        bin_column_name_input = data_store$irregular_bins_id_column
      )

      # Store args for download replay
      pae_plot_args(pae_args)

      # Run analysis: capture text output and return value, then render plot
      log_file <- tempfile(fileext = ".txt")
      tmp_png <- tempfile(fileext = ".png")
      pae_fun <- get_pae_pce_function()
      
      # Use capture.output to get all text output, and run in a temp PNG device
      # to absorb the plot side-effect while capturing the return value
      png(tmp_png, width = 1200, height = 900)
      log_text <- capture.output({
        result <- tryCatch(
          do.call(pae_fun, pae_args),
          error = function(e) {
            cat(paste("Error during PAE-PCE analysis:", e$message, "\n"))
            NULL
          }
        )
      }, type = "output")
      try(dev.off(), silent = TRUE)
      try(unlink(tmp_png), silent = TRUE)

      # Store log: fix carriage returns from pratchet trace output
      # pratchet uses \r to overwrite lines in console; replace with \n for display
      log_combined <- paste(c(filter_note, log_text), collapse = "\n")
      log_combined <- gsub("\r", "\n", log_combined)  # replace \r with \n
      log_combined <- gsub("\n{3,}", "\n\n", log_combined)  # collapse excessive blank lines
      pae_log_content(log_combined)

      # Store result
      pae_results(result)

      # Render the plot (the function plots as side-effect)
      output$pae_pce_plot <- renderPlot({
        pae_fun <- get_pae_pce_function()
        invisible(do.call(pae_fun, pae_args))
      })
      
    }, error = function(e) {
      pae_log_content(paste("Error during PAE-PCE analysis:", e$message))
    })
  })
  
  # Render the analysis log from reactiveVal
  output$pae_pce_log <- renderText({
    pae_log_content()
  })

  # Render the results table
  output$pae_pce_table <- DT::renderDataTable({
    res <- pae_results()
    if (is.null(res)) return(NULL)

    # Check if it's a data frame (successful result) or a list (elegant termination)
    if (is.data.frame(res)) {
      DT::datatable(res, options = list(pageLength = 10, scrollX = TRUE))
    } else if (is.list(res) && !is.null(res$nonHomoplastic_species)) {
      assembled <- do.call(rbind, lapply(seq_along(res$nonHomoplastic_species), function(i) {
        x <- res$nonHomoplastic_species[[i]]
        if (is.null(x) || !is.data.frame(x) || nrow(x) == 0) return(NULL)
        x$iteration <- i
        x
      }))
      if (is.null(assembled) || nrow(assembled) == 0) {
        DT::datatable(data.frame(Message = "PAE-PCE completed but no non-homoplastic table was generated."), options = list(dom = 't'))
      } else {
        DT::datatable(assembled, options = list(pageLength = 10, scrollX = TRUE))
      }
    } else if (is.list(res) && !is.null(res$status)) {
      # It's an elegant termination object
      df <- data.frame(
        Status = res$status,
        Reason = res$reason,
        Iteration = res$iteration_parada
      )
      DT::datatable(df, options = list(dom = 't'))
    }
  })

  output$pae_input_matrix_info <- renderPrint({
    snap <- pae_input_matrix_snapshot()
    if (is.null(snap) || is.null(snap$matrix)) {
      cat("No PAE-PCE run matrix snapshot available yet.\n")
      cat("Run PAE-PCE once, then download the exact matrix used in that run.\n")
      return(invisible(NULL))
    }

    mat <- snap$matrix
    cat("PAE input matrix snapshot\n")
    cat("Timestamp:", format(snap$timestamp), "\n")
    cat("Source method:", snap$method %||% "unknown", "\n")
    if (!is.null(snap$n_rows_before)) {
      cat("Rows before filter:", snap$n_rows_before, "\n")
    }
    cat("Dimensions:", nrow(mat), "rows x", ncol(mat), "columns\n")
    if (!is.null(snap$removed_zero_rows)) {
      cat("Removed all-zero grid rows:", snap$removed_zero_rows, "\n")
    }
    cat("Contains ROOT row:", ifelse("ROOT" %in% rownames(mat), "yes", "no"), "\n")

    if (ncol(mat) > 0) {
      preview_cols <- head(colnames(mat), 8)
      cat("First species columns:", paste(preview_cols, collapse = ", "), "\n")
    }
  })

  output$download_pae_input_matrix <- downloadHandler(
    filename = function() {
      snap <- pae_input_matrix_snapshot()
      ts <- if (!is.null(snap) && !is.null(snap$timestamp)) {
        format(snap$timestamp, "%Y%m%d_%H%M%S")
      } else {
        format(Sys.time(), "%Y%m%d_%H%M%S")
      }
      paste0("pae_input_matrix_snapshot_", ts, ".txt")
    },
    content = function(file) {
      snap <- pae_input_matrix_snapshot()
      if (is.null(snap) || is.null(snap$matrix)) {
        writeLines("No PAE-PCE matrix snapshot available. Run PAE-PCE first.", con = file)
        return(invisible(NULL))
      }

      mat <- as.matrix(snap$matrix)
      write.table(mat, file = file, sep = "\t", quote = FALSE, col.names = NA)
    }
  )
  
  # Download handler for the table
  output$download_pae_table <- downloadHandler(
    filename = function() {
      "pae_pce_results.csv"
    },
    content = function(file) {
      res <- pae_results()
      if (!is.null(res) && is.data.frame(res)) {
        write.csv(res, file, row.names = FALSE)
      } else if (!is.null(res) && is.list(res) && !is.null(res$nonHomoplastic_species)) {
        assembled <- do.call(rbind, lapply(seq_along(res$nonHomoplastic_species), function(i) {
          x <- res$nonHomoplastic_species[[i]]
          if (is.null(x) || !is.data.frame(x) || nrow(x) == 0) return(NULL)
          x$iteration <- i
          x
        }))
        if (is.null(assembled)) {
          assembled <- data.frame(Message = "No non-homoplastic species table generated")
        }
        write.csv(assembled, file, row.names = FALSE)
      } else if (!is.null(res) && is.list(res) && !is.null(res$status)) {
        # Create a simple summary for elegant termination
        df <- data.frame(
          Status = res$status,
          Reason = res$reason,
          Iteration = res$iteration_parada
        )
        write.csv(df, file, row.names = FALSE)
      } else {
        write.csv(data.frame(Error = "No results available"), file, row.names = FALSE)
      }
    }
  )
  
  # ===== EXPORT FILES TAB =====
  area_code_mapping_snapshot <- reactiveVal(NULL)
  bgb_area_code_mapping_snapshot <- reactiveVal(NULL)

  resolve_matrix_for_export <- function(preference = NULL) {
    pref <- preference %||% (input$matrix_export_basis %||% "current")

    current_mat <- data_store$pres_abs
    # For occurrence_only with regular grid, use pres_abs_occurrence_only; otherwise use pres_abs_regular
    regular_mat <- if (!is.null(data_store$pres_abs_occurrence_only)) data_store$pres_abs_occurrence_only else data_store$pres_abs_regular
    irregular_mat <- data_store$pres_abs_irregular

    selected <- current_mat
    selected_basis <- "current"
    notice <- NULL

    if (identical(pref, "regular")) {
      if (!is.null(regular_mat)) {
        selected <- regular_mat
        selected_basis <- "regular"
      } else {
        notice <- "Regular-grid matrix is not available for the last run; using current matrix instead."
      }
    } else if (identical(pref, "irregular")) {
      if (!is.null(irregular_mat)) {
        selected <- irregular_mat
        selected_basis <- "irregular"
      } else {
        notice <- "Irregular-polygon matrix is not available for the last run; using current matrix instead."
      }
    }

    list(
      matrix = selected,
      basis = selected_basis,
      notice = notice,
      is_irregular = if (identical(selected_basis, "irregular")) {
        TRUE
      } else if (identical(selected_basis, "regular")) {
        FALSE
      } else {
        isTRUE(data_store$matrix_is_irregular_aggregated) ||
          identical(data_store$extrap_method, "irregular_bins") ||
          (identical(data_store$extrap_method, "occurrence_only") &&
             ((input$points_occurrence_mode %||% "") %in% c("irregular_direct", "irregular_with_grid")))
      },
      available_regular = !is.null(regular_mat),
      available_irregular = !is.null(irregular_mat)
    )
  }
  # Areas (rows of the presence-absence matrix) without any species (all-zero
  # rows) are not useful in NEXUS/TNT exports. Keep ROOT only when asked
  # (TNT needs it as outgroup). Robust to numeric, logical or text matrices.
  drop_empty_area_rows <- function(mat, keep_root = FALSE) {
    if (is.null(mat) || nrow(mat) == 0) {
      return(mat)
    }
    is_root <- toupper(rownames(mat)) == "ROOT"
    has_pres <- apply(mat, 1, function(r) {
      any(!is.na(r) & r != 0 & r != "0" & r != "")
    })
    keep <- has_pres | (is_root & keep_root)
    mat[keep, , drop = FALSE]
  }

  output$matrix_export_status <- renderPrint({
    info <- resolve_matrix_for_export(input$matrix_export_basis)
    cat("Matrix export selector\n")
    cat("- Current matrix available:", !is.null(data_store$pres_abs), "\n")
    cat("- Regular-grid matrix available:", info$available_regular, "\n")
    cat("- Irregular-polygon matrix available:", info$available_irregular, "\n")
    cat("- Active basis for downloads:", info$basis, "\n")
    if (!is.null(info$notice) && nzchar(info$notice)) {
      cat("- Note:", info$notice, "\n")
    }
  })

  output$area_code_mapping_status <- renderPrint({
    snap <- area_code_mapping_snapshot()
    if (is.null(snap) || is.null(snap$mapping)) {
      cat("No area-code mapping generated yet.\n")
      cat("Export BioGeoBEARS/TNT/NEXUS to generate abbreviations.\n")
      return(invisible(NULL))
    }

    cat("Latest mapping format:", snap$format, "\n")
    cat("Generated at:", format(snap$timestamp), "\n")
    cat("Areas mapped:", nrow(snap$mapping), "\n")
    if (nrow(snap$mapping) > 0) {
      preview <- head(snap$mapping, 8)
      cat("Preview (code => area):\n")
      for (i in seq_len(nrow(preview))) {
        area_txt <- if ("label" %in% names(preview)) preview$label[i] else preview$original[i]
        cat("  ", preview$code[i], "=>", area_txt)
        if ("label" %in% names(preview) && !is.na(preview$original[i]) && nzchar(preview$original[i]) && preview$original[i] != area_txt) {
          cat(" [matrix id:", preview$original[i], "]")
        }
        cat("\n")
      }
      if (nrow(snap$mapping) > 8) {
        cat("  ...\n")
      }
    }
  })

  output$download_area_code_mapping <- downloadHandler(
    filename = function() {
      snap <- area_code_mapping_snapshot()
      ts <- if (!is.null(snap) && !is.null(snap$timestamp)) format(snap$timestamp, "%Y%m%d_%H%M%S") else format(Sys.time(), "%Y%m%d_%H%M%S")
      fmt <- if (!is.null(snap) && !is.null(snap$format)) snap$format else "export"
      paste0("area_code_mapping_", fmt, "_", ts, ".csv")
    },
    content = function(file) {
      snap <- area_code_mapping_snapshot()
      if (is.null(snap) || is.null(snap$mapping) || nrow(snap$mapping) == 0) {
        write.csv(data.frame(message = "No mapping available yet. Export BioGeoBEARS/TNT/NEXUS first."), file, row.names = FALSE)
        return(invisible(NULL))
      }
      write.csv(snap$mapping, file, row.names = FALSE)
    }
  )
  

  # BioGeoBEARS area-code mapping
  output$bgb_area_code_mapping_status <- renderPrint({
    snap <- bgb_area_code_mapping_snapshot()
    if (is.null(snap) || is.null(snap$mapping)) {
      cat("No area-code mapping generated yet.\n")
      cat("Generate a BioGeoBEARS matrix to create abbreviations.\n")
      return(invisible(NULL))
    }
    cat("Latest mapping format:", snap$format, "\n")
    cat("Generated at:", format(snap$timestamp), "\n")
    cat("Areas mapped:", nrow(snap$mapping), "\n")
    if (nrow(snap$mapping) > 0) {
      preview <- head(snap$mapping, 8)
      cat("Preview (code => area):\n")
      for (i in seq_len(nrow(preview))) {
        cat("  ", preview$code[i], "=>", preview$original_name[i], "\n")
      }
      if (nrow(snap$mapping) > 8) {
        cat("  ...\n")
      }
    }
  })

  output$download_bgb_area_code_mapping <- downloadHandler(
    filename = function() {
      snap <- bgb_area_code_mapping_snapshot()
      ts <- if (!is.null(snap) && !is.null(snap$timestamp)) format(snap$timestamp, "%Y%m%d_%H%M%S") else format(Sys.time(), "%Y%m%d_%H%M%S")
      fmt <- if (!is.null(snap) && !is.null(snap$format)) snap$format else "biogeobears"
      paste0("area_code_mapping_", fmt, "_", ts, ".csv")
    },
    content = function(file) {
      snap <- bgb_area_code_mapping_snapshot()
      if (is.null(snap) || is.null(snap$mapping) || nrow(snap$mapping) == 0) {
        write.csv(data.frame(message = "No mapping available yet."), file, row.names = FALSE)
        return(invisible(NULL))
      }
      write.csv(snap$mapping, file, row.names = FALSE)
    }
  )
  output$download_biogeobears <- downloadHandler(
    filename = function() { 
      method <- data_store$extrap_method
      if (is.null(method)) method <- "MST"
      matrix_sel <- resolve_matrix_for_export(input$matrix_export_basis)
      
      method_code <- switch(method,
        "occurrence_only" = "PTS",
        "buffer" = "BUFF",
        "convex_hull" = "MPC",
        "mst" = "MST",
        "irregular_bins" = "BINS",
        "MST"
      )
      
      paste0("pres_abs_", method_code, "_", matrix_sel$basis, "_geog.data") 
    },
    content = function(file) {
      matrix_sel <- resolve_matrix_for_export(input$matrix_export_basis)
      if (is.null(matrix_sel$matrix)) {
        writeLines("Error: No presence-absence matrix available", file)
      } else {
        tryCatch({
          method <- data_store$extrap_method
          if (is.null(method)) method <- "MST"
          
          method_code <- switch(method,
            "occurrence_only" = "PTS",
            "buffer" = "BUFF",
            "convex_hull" = "MPC",
            "mst" = "MST",
            "irregular_bins" = "BINS",
            "MST"
          )
          
          # We need to capture the output of range_BioGeoBears since it writes to a file
          # but we want to return it as a download
          
          # Create a temporary file
          temp_file <- tempfile()
          
          # Call the function (it will write to its own hardcoded path or the current dir)
          # We'll just use the logic from the function directly to write to our file
          
          mat <- matrix_sel$matrix
          
          # Remove ROOT (last row) if present
          if ("ROOT" %in% rownames(mat)) {
            mat <- mat[rownames(mat) != "ROOT", , drop = FALSE]
          } else if (nrow(mat) > 0) {
            # Sometimes ROOT is just the last row without name
            # Let's be safe and check if the last row is all zeros
            if (all(mat[nrow(mat), ] == 0)) {
              mat <- mat[-nrow(mat), , drop = FALSE]
            }
          }
          
          # Drop areas without any species (all-zero rows)
          mat <- drop_empty_area_rows(mat, keep_root = FALSE)

          
          # Abbreviate area names for compatibility (A, B, C, ...)
          area_codes <- abbreviate_area_labels(row.names(mat), label_lookup = get_area_label_lookup())
          row.names(mat) <- area_codes$labels
          taxa <- row.names(mat)
          n.cara <- ncol(mat)
          n.taxa <- nrow(mat)
          
          # Replace dots with underscores in species names
          colnames(mat) <- gsub(pattern = '\\.', replacement = '_', x = colnames(mat))
          
          area_code_mapping_snapshot(list(
            mapping = area_codes$mapping,
            format = "BioGeoBEARS",
            timestamp = Sys.time()
          ))

          # Write to file
          cat(paste(n.cara, n.taxa, paste0('(', paste(taxa, collapse = ' '), ')'), sep = ' '), file = file, sep = '\n')
          
          for(i in 1:n.cara){
            cat(paste(colnames(mat)[i], paste(mat[,i], collapse = ''), sep = '\t'), file = file, sep = '\n', append = TRUE)
          }
          
        }, error = function(e) {
          writeLines(paste("Error generating BioGeoBEARS file:", e$message), file)
        })
      }
    }
  )
  
  output$download_tnt_matrix <- downloadHandler(
    filename = function() {
      # Same name as the "proc" line of the TNT PAE-PCE script (pres_abs.tnt)
      "pres_abs.tnt"
    },
    content = function(file) {
      matrix_sel <- resolve_matrix_for_export(input$matrix_export_basis)
      if (is.null(matrix_sel$matrix)) {
        writeLines("Error: No presence-absence matrix available", file)
      } else {
        tryCatch({
          # Ensure out_TNT directory exists
          dir.create(file.path(getwd(), "out_TNT"), showWarnings = FALSE)
          
          # Extract logic from tnt_matrix to write directly to file
          mat <- matrix_sel$matrix
          
          # TNT requires an outgroup row; preserve ROOT if present or create it
          if (!("ROOT" %in% rownames(mat))) {
            mat <- rbind(mat, ROOT = rep(0, ncol(mat)))
          }
          

          # Drop areas without any species (all-zero rows); ROOT is kept
          mat <- drop_empty_area_rows(mat, keep_root = TRUE)
          
          # Abbreviate area names for compatibility (A, B, C, ...), preserving ROOT
          area_codes <- abbreviate_area_labels(row.names(mat), label_lookup = get_area_label_lookup())
          row.names(mat) <- area_codes$labels
          taxa <- row.names(mat)
          n.cara <- ncol(mat)
          n.taxa <- nrow(mat)
          
          # Replace dots and spaces with underscores in species names
          colnames(mat) <- gsub(pattern = '\\.', replacement = '_', x = colnames(mat))
          colnames(mat) <- gsub(pattern = ' ', replacement = '_', x = colnames(mat))
          
          area_code_mapping_snapshot(list(
            mapping = area_codes$mapping,
            format = "TNT",
            timestamp = Sys.time()
          ))

          # Write TNT format to the download file
          cat('nstates num 32;', file = file, sep = '\n')
          cat('xread', file = file, sep = '\n', append = TRUE)
          cat(paste(n.cara, n.taxa, sep = ' '), file = file, sep = '\n', append = TRUE)
          
          for(i in 1:n.taxa){
            cat(paste(taxa[i], paste(mat[i,], collapse = ''), sep = ' '), file = file, sep = '\n', append = TRUE)
          }
          
          cat(';', file = file, sep = '\n', append = TRUE)
          cat('cnames', file = file, sep = '\n', append = TRUE)
          
          for(i in 1:n.cara){
            cat(paste0('{', i-1, ' ', colnames(mat)[i], ';'), file = file, sep = '\n', append = TRUE)
          }
          
          cat(';', file = file, sep = '\n', append = TRUE)
          cat('proc/;', file = file, sep = '\n', append = TRUE)
          
          # Also save a copy to out_TNT/pres_abs.tnt for the PAE-PCE script to use
          tnt_path <- file.path(getwd(), "out_TNT", "pres_abs.tnt")
          file.copy(file, tnt_path, overwrite = TRUE)
          
        }, error = function(e) {
          writeLines(paste("Error generating TNT matrix:", e$message), file)
        })
      }
    }
  )
  
  output$download_nexus <- downloadHandler(
    filename = function() { 
      method <- input$nexus_method
      if (is.null(method)) method <- "MST"
      matrix_sel <- resolve_matrix_for_export(input$matrix_export_basis)
      paste0("pres_abs_", method, "_", matrix_sel$basis, ".nex") 
    },
    content = function(file) {
      matrix_sel <- resolve_matrix_for_export(input$matrix_export_basis)
      if (is.null(matrix_sel$matrix)) {
        writeLines("Error: No presence-absence matrix available", file)
      } else {
        tryCatch({
          method <- input$nexus_method
          if (is.null(method)) method <- "MST"
          
          # The range_nexus function writes to a file, so we need to capture it
          # First, we'll extract the logic from range_nexus to write directly to our file
          
          mat <- matrix_sel$matrix
          
          # Remove ROOT outgroup for NEXUS/BioGeoBEARS exports
          if ("ROOT" %in% rownames(mat)) {
            mat <- mat[rownames(mat) != "ROOT", , drop = FALSE]
          } else if (nrow(mat) > 0 && all(mat[nrow(mat), ] == 0)) {
            mat <- mat[-nrow(mat), , drop = FALSE]
          }
          

          # Drop areas without any species (all-zero rows)
          mat <- drop_empty_area_rows(mat, keep_root = FALSE)
          
          # Abbreviate area names for compatibility (A, B, C, ...)
          area_codes <- abbreviate_area_labels(row.names(mat), label_lookup = get_area_label_lookup())
          row.names(mat) <- area_codes$labels
          taxa <- row.names(mat)
          n.cara <- ncol(mat)
          n.taxa <- nrow(mat)
          
          # Replace dots and spaces with underscores in species names
          colnames(mat) <- gsub(pattern = '\\.', replacement = '_', x = colnames(mat))
          colnames(mat) <- gsub(pattern = ' ', replacement = '_', x = colnames(mat))
          
          area_code_mapping_snapshot(list(
            mapping = area_codes$mapping,
            format = "NEXUS",
            timestamp = Sys.time()
          ))

          # Write NEXUS format
          cat('#NEXUS', file = file, sep = '\n')
          cat('begin data;', file = file, sep = '\n', append = TRUE)
          cat(paste0('dimensions ntax=', n.taxa, ' nchar=', n.cara, ';'), file = file, sep = '\n', append = TRUE)
          cat('format datatype=standard symbols="01" gap=-;', file = file, sep = '\n', append = TRUE)
          cat('', file = file, sep = '\n', append = TRUE)
          cat('CHARSTATELABELS', file = file, sep = '\n', append = TRUE)
          
          for(i in 1:n.cara){
            if(i == n.cara){
              cat(paste0(i, ' ', colnames(mat)[i], ';'), file = file, sep = '\n', append = TRUE)
            } else {
              cat(paste0(i, ' ', colnames(mat)[i], ','), file = file, sep = '\n', append = TRUE)
            }
          }
          
          cat('', file = file, sep = '\n', append = TRUE)
          cat('matrix', file = file, sep = '\n', append = TRUE)
          
          for(i in 1:n.taxa){
            cat(paste(taxa[i], paste(mat[i,], collapse = ''), sep = ' '), file = file, sep = '\n', append = TRUE)
          }
          
          cat(';', file = file, sep = '\n', append = TRUE)
          cat('end;', file = file, sep = '\n', append = TRUE)
          
        }, error = function(e) {
          writeLines(paste("Error generating NEXUS file:", e$message), file)
        })
      }
    }
  )
  
  output$download_tnt_script <- downloadHandler(
    filename = function() { "PAE_PCE_tntAUTO.run" },
    content = function(file) {
      # Create out_TNT directory if it doesn't exist
      dir.create(file.path(getwd(), "out_TNT"), showWarnings = FALSE)
      
      tryCatch({
        # First, we need to ensure the matrix file exists in the expected location
        # The generate_tnt_pae_pce function expects a matrix file to exist
        matrix_path <- "out_TNT/pres_abs.tnt"
        
        # Always (re)write the matrix used by the script, so that it never uses a
        # stale file from an earlier run; the script refers to it as "pres_abs.tnt"
        if (!file.exists(matrix_path) && !is.null(data_store$pres_abs)) {
          dir.create("out_TNT", showWarnings = FALSE)
          matrix_sel <- resolve_matrix_for_export(input$matrix_export_basis)
          
          # Create a temporary TNT matrix file
          mat <- matrix_sel$matrix %||% data_store$pres_abs
          
          # TNT bootstrap matrix requires ROOT outgroup row
          if (!("ROOT" %in% rownames(mat))) {
            mat <- rbind(mat, ROOT = rep(0, ncol(mat)))
          }
          

          # Drop areas without any species (all-zero rows); ROOT is kept
          mat <- drop_empty_area_rows(mat, keep_root = TRUE)
          
          area_codes <- abbreviate_area_labels(row.names(mat), label_lookup = get_area_label_lookup())
          row.names(mat) <- area_codes$labels
          taxa <- row.names(mat)
          n.cara <- ncol(mat)
          n.taxa <- nrow(mat)
          
          colnames(mat) <- gsub(pattern = '\\.', replacement = '_', x = colnames(mat))
          colnames(mat) <- gsub(pattern = ' ', replacement = '_', x = colnames(mat))
          
          area_code_mapping_snapshot(list(
            mapping = area_codes$mapping,
            format = "TNT_script",
            timestamp = Sys.time()
          ))

          # Write TNT format to the expected path
          cat('nstates num 32;', file = matrix_path, sep = '\n')
          cat('xread', file = matrix_path, sep = '\n', append = TRUE)
          cat(paste(n.cara, n.taxa, sep = ' '), file = matrix_path, sep = '\n', append = TRUE)
          
          for(i in 1:n.taxa){
            cat(paste(taxa[i], paste(mat[i,], collapse = ''), sep = ' '), file = matrix_path, sep = '\n', append = TRUE)
          }
          
          cat(';', file = matrix_path, sep = '\n', append = TRUE)
          cat('cnames', file = matrix_path, sep = '\n', append = TRUE)
          
          for(i in 1:n.cara){
            cat(paste0('{', i-1, ' ', colnames(mat)[i], ';'), file = matrix_path, sep = '\n', append = TRUE)
          }
          
          cat(';', file = matrix_path, sep = '\n', append = TRUE)
          cat('proc/;', file = matrix_path, sep = '\n', append = TRUE)
        }
        
        # Now call the function with default parameters as requested
        # Matrix, logs and round outputs all live in out_TNT/ (the script uses
        # out_TNT/pres_abs.tnt): save the downloaded pres_abs.tnt there and run
        # the script from the folder that contains out_TNT/.
        script_path <- generate_tnt_pae_pce(
          matrix_file = matrix_path,
          script_matrix_file = "out_TNT/pres_abs.tnt",
          output_file = "PAE_PCE_tntAUTO.run",
          max_iterations = 10,
          search_replicates = 4,
          search_method = "new_technology",
          output_dir = "out_TNT/"
        )
        
        # Read the generated script and write to the download file
        if (file.exists(script_path)) {
          script_content <- readLines(script_path)
          writeLines(script_content, file)
        } else {
          writeLines("Error: Script file was not generated properly.", file)
        }
      }, error = function(e) {
        writeLines(paste("Error generating TNT script:", e$message), file)
      })
    }
  )
  
  # NDM/VNDM export (.xyd file, syntax of VNDM-NDM, June 2025)
  num_or <- function(x, default) {
    v <- suppressWarnings(as.numeric(x))
    if (length(v) != 1 || !is.finite(v)) default else v
  }

  ndm_status <- reactiveVal("Choose the options and click 'Download NDM File'.")

  output$ndm_export_status <- renderPrint({
    cat(ndm_status(), sep = "\n")
  })
  # --- Data source for the NDM export -------------------------------------
  # Step 5 stores the extrapolated presence cells per taxon
  # (regular_grid_presence_by_taxon: list of sf with grid_id + geometry), the
  # grid resolution (regular_grid_res) and all grid cells (regular_grid_all_sf).
  # Origin of the Step 5 grid = lower-left corner of the lowest/leftmost cell.
  ndm_step5_grid_info <- function() {
    cells_by_taxon <- data_store$regular_grid_presence_by_taxon
    res <- data_store$regular_grid_res
    info <- list(ok = FALSE, res_x = NA_real_, res_y = NA_real_,
                 x0 = NA_real_, y0 = NA_real_, x1 = NA_real_, y1 = NA_real_,
                 n_taxa = 0L, n_cells = 0L, msg = NULL)
    if (!is.list(cells_by_taxon)) {
      cells_by_taxon <- list()
    }
    info$n_taxa <- length(cells_by_taxon)
    info$n_cells <- sum(vapply(cells_by_taxon, function(x) {
      if (is.null(x)) 0L else nrow(x)
    }, integer(1)))
    if (!is.null(res) && length(res) >= 1 && is.finite(suppressWarnings(as.numeric(res[1])))) {
      info$res_x <- as.numeric(res[1])
      info$res_y <- if (length(res) >= 2 && is.finite(suppressWarnings(as.numeric(res[2])))) as.numeric(res[2]) else info$res_x
    }
    if (length(cells_by_taxon) == 0 || info$n_cells == 0L) {
      info$msg <- "No extrapolated presence grid found. Run Step 5 (MST, Convex Hull or Buffer with a regular grid) first, or choose 'Raw occurrence points'."
      return(info)
    }
    if (!is.finite(info$res_x)) {
      info$msg <- "The Step 5 grid resolution is not available. Run Step 5 again."
      return(info)
    }
    all_cells <- data_store$regular_grid_all_sf
    src <- tryCatch({
      if (!is.null(all_cells) && inherits(all_cells, "sf") && nrow(all_cells) > 0) {
        all_cells
      } else {
        parts <- Filter(function(x) !is.null(x) && nrow(x) > 0, cells_by_taxon)
        if (length(parts) == 0) NULL else do.call(rbind, unname(parts))
      }
    }, error = function(e) NULL)
    if (is.null(src)) {
      info$msg <- "The Step 5 grid geometry is not available. Run Step 5 again."
      return(info)
    }
    bb <- tryCatch(sf::st_bbox(sf::st_geometry(src)), error = function(e) NULL)
    if (is.null(bb)) {
      info$msg <- "Could not read the Step 5 grid geometry. Run Step 5 again."
      return(info)
    }
    # Round to 6 decimals: removes floating point noise of floor(bbox / res) * res
    info$x0 <- round(as.numeric(bb[["xmin"]]), 6)
    info$y0 <- round(as.numeric(bb[["ymin"]]), 6)
    info$x1 <- round(as.numeric(bb[["xmax"]]), 6)
    info$y1 <- round(as.numeric(bb[["ymax"]]), 6)
    info$ok <- TRUE
    info
  }
  output$ndm_extrap_info <- renderUI({
    info <- ndm_step5_grid_info()
    if (!info$ok) {
      return(div(style = "color:#a94442; background:#fdf2f2; border-left:4px solid #d9534f; padding:6px 10px; margin-bottom:8px;",
                 tags$b("Extrapolated presence cells unavailable. "), info$msg))
    }
    div(style = "background:#eef7ee; border-left:4px solid #5cb85c; padding:6px 10px; margin-bottom:8px;",
        tags$b("Step 5 grid detected. "),
        sprintf("Cell size %s x %s degrees; origin (x0, y0) = (%s, %s); %d taxa; %d occupied cells.",
                ndm_num(info$res_x), ndm_num(info$res_y), ndm_num(info$x0), ndm_num(info$y0),
                info$n_taxa, info$n_cells),
        tags$br(),
        "Each occupied cell becomes one point (its centroid). The grid mode is forced to 'Custom origin and cell size' and the cell size and origin are filled in from Step 5. You can still edit them; keep the origin on a multiple of the cell size to keep the cells aligned with the Step 5 grid.")
  })
  # Fill cell size and origin from Step 5 when the user chooses extrapolated cells
  # (the user can edit them afterwards). Falls back to the default for raw points.
  observeEvent(list(input$ndm_data_source, data_store$regular_grid_res,
                    data_store$regular_grid_presence_by_taxon), {
    if (identical(input$ndm_data_source, "extrapolated")) {
      info <- ndm_step5_grid_info()
      if (!info$ok) {
        return()
      }
      updateRadioButtons(session, "ndm_grid_mode", selected = "origin")
      updateNumericInput(session, "ndm_cell_x", value = info$res_x)
      updateNumericInput(session, "ndm_cell_y", value = info$res_y)
      updateNumericInput(session, "ndm_grid_x0", value = info$x0)
      updateNumericInput(session, "ndm_grid_y0", value = info$y0)
    } else if (identical(input$ndm_grid_mode, "origin") && !is.null(data_store$occurrence)) {
      cell <- 0.5
      lon_rng <- range(data_store$occurrence$long, na.rm = TRUE)
      lat_rng <- range(data_store$occurrence$lat, na.rm = TRUE)
      updateNumericInput(session, "ndm_cell_x", value = cell)
      updateNumericInput(session, "ndm_cell_y", value = cell)
      updateNumericInput(session, "ndm_grid_x0", value = floor(lon_rng[1] / cell) * cell)
      updateNumericInput(session, "ndm_grid_y0", value = floor(lat_rng[1] / cell) * cell)
    }
  }, ignoreInit = TRUE)

  # Columns with extra information (e.g. genus, supra-specific taxon) in the occurrence file
  output$ndm_group_column_ui <- renderUI({
    cols <- if (is.null(data_store$ndm_extra)) character(0) else setdiff(names(data_store$ndm_extra), "spp")
    if (length(cols) == 0) {
      return(helpText("No extra columns found in the occurrence file. Upload a file with a column naming the supra-specific taxon (e.g., 'genus')."))
    }
    selectInput("ndm_group_column", "Column with the supra-specific taxon name:", choices = cols)
  })

  # Node choices for groups defined from the phylogeny
  observe({
    if (!is.null(data_store$tree) && !is.null(data_store$tree$Nnode) && data_store$tree$Nnode > 0) {
      n_tip <- ape::Ntip(data_store$tree)
      node_choices <- as.character((n_tip + 1):(n_tip + data_store$tree$Nnode))
    } else {
      node_choices <- character(0)
    }
    updateSelectizeInput(session, "ndm_group_nodes", choices = node_choices, selected = character(0))
  })

  # Default grid origin: lower-left corner of the data rounded down to the cell size
  observeEvent(list(input$ndm_grid_mode, data_store$occurrence), {
    # In extrapolated-cells mode the origin/cell size come from Step 5
    if (identical(input$ndm_data_source, "extrapolated")) {
      return()
    }
    if (!identical(input$ndm_grid_mode, "origin") || is.null(data_store$occurrence)) {
      return()
    }
    cell <- 0.5
    lon_rng <- range(data_store$occurrence$long, na.rm = TRUE)
    lat_rng <- range(data_store$occurrence$lat, na.rm = TRUE)
    updateNumericInput(session, "ndm_cell_x", value = cell)
    updateNumericInput(session, "ndm_cell_y", value = cell)
    updateNumericInput(session, "ndm_grid_x0", value = floor(lon_rng[1] / cell) * cell)
    updateNumericInput(session, "ndm_grid_y0", value = floor(lat_rng[1] / cell) * cell)
  })

  # The file is built when the user clicks "Download NDM File". The observer
  # runs before the download request is served, and the download handler only
  # copies the finished file (it never reads reactives: this avoids errors in
  # the download request, which the browser would save as download_ndm.html).
  # The NDM file is built inside the download handler, because in a real
  # browser the download request is served BEFORE observers triggered by the
  # button click. All inputs are read once with isolate() and passed as plain
  # values; any error is turned into a readable message (never an HTML error
  # page saved as download_ndm.html).
  build_ndm_export <- function(inp = NULL) {
    get_in <- function(nm, default = NULL) {
      v <- if (is.null(inp)) input[[nm]] else inp[[nm]]
      if (is.null(v)) default else v
    }
    messages <- character(0)
    tmp <- tempfile(fileext = ".xyd")
    fname <- paste0("bra_ndm_", format(Sys.Date(), "%Y%m%d"), ".xyd")
    tryCatch({
      if (is.null(data_store$occurrence)) {
        stop("No occurrence data available")
      }
      data_source <- get_in("ndm_data_source", "raw")
      extrapolated <- identical(data_source, "extrapolated")
      step5 <- NULL
      if (extrapolated) {
        # One point per occupied Step 5 cell, at the cell centroid
        step5 <- ndm_step5_grid_info()
        if (!step5$ok) {
          stop(step5$msg)
        }
        cells_by_taxon <- data_store$regular_grid_presence_by_taxon
        occ_rows <- list()
        for (tx in names(cells_by_taxon)) {
          cells <- cells_by_taxon[[tx]]
          if (is.null(cells) || nrow(cells) == 0) next
          geom <- tryCatch(sf::st_geometry(cells), error = function(e) NULL)
          if (is.null(geom) || length(geom) == 0) next
          crs_cells <- sf::st_crs(geom)
          if (!is.na(crs_cells) && !isTRUE(sf::st_is_longlat(crs_cells))) {
            geom <- tryCatch(sf::st_transform(geom, 4326), error = function(e) {
              stop(sprintf("Could not reproject the grid cells of %s to WGS84: %s", tx, conditionMessage(e)))
            })
          }
          cen <- tryCatch(suppressWarnings(sf::st_coordinates(sf::st_centroid(geom))),
                          error = function(e) NULL)
          if (is.null(cen) || nrow(cen) == 0) {
            cen <- tryCatch(suppressWarnings(sf::st_coordinates(sf::st_point_on_surface(geom))),
                            error = function(e) NULL)
          }
          if (is.null(cen) || nrow(cen) == 0) next
          occ_rows[[length(occ_rows) + 1]] <- data.frame(
            spp = as.character(tx), long = cen[, 1], lat = cen[, 2],
            stringsAsFactors = FALSE
          )
        }
        if (length(occ_rows) == 0) {
          stop("No occupied cells found in the Step 5 extrapolated grid.")
        }
        data <- do.call(rbind, occ_rows)
      } else {
        data <- data_store$occurrence
      }
      # In extrapolated mode the grid is always gridx/gridy (Step 5 values as
      # defaults; the user may still edit cell size and origin)
      grid_mode <- if (extrapolated) "origin" else get_in("ndm_grid_mode", "default")
      cell_def <- 0.5
      lon_min <- suppressWarnings(min(data$long, na.rm = TRUE))
      lat_min <- suppressWarnings(min(data$lat, na.rm = TRUE))
      def_cell_x <- if (extrapolated) step5$res_x else cell_def
      def_cell_y <- if (extrapolated) step5$res_y else cell_def
      def_x0 <- if (extrapolated) step5$x0 else floor(lon_min / def_cell_x) * def_cell_x
      def_y0 <- if (extrapolated) step5$y0 else floor(lat_min / def_cell_y) * def_cell_y
      grid <- list(
        mode = grid_mode,
        x0 = num_or(get_in("ndm_grid_x0"), def_x0),
        y0 = num_or(get_in("ndm_grid_y0"), def_y0),
        cell_x = num_or(get_in("ndm_cell_x"), def_cell_x),
        cell_y = num_or(get_in("ndm_cell_y"), def_cell_y),
        rows = num_or(get_in("ndm_rows"), 10),
        cols = num_or(get_in("ndm_cols"), 10),
        # Step 5 grid: northern edge of the grid (bbox of the study-area grid)
        y_max = if (extrapolated) step5$y1 else NULL
      )
      if (extrapolated) {
        # Centroids sit at the centre of Step 5 cells: warn if the user changed
        # the cell size or moved the origin off the Step 5 grid alignment
        if (abs(grid$cell_x - step5$res_x) > 1e-6 || abs(grid$cell_y - step5$res_y) > 1e-6) {
          messages <- c(messages, sprintf(
            "Warning: NDM cell size (%s x %s) differs from the Step 5 grid (%s x %s); VNDM may split or merge the presence cells",
            ndm_num(grid$cell_x), ndm_num(grid$cell_y), ndm_num(step5$res_x), ndm_num(step5$res_y)))
        }
        off_x <- (grid$x0 - step5$x0) / grid$cell_x
        off_y <- (grid$y0 - step5$y0) / grid$cell_y
        if (abs(off_x - round(off_x)) > 1e-4 || abs(off_y - round(off_y)) > 1e-4) {
          messages <- c(messages, sprintf(
            "Warning: grid origin (%s, %s) is not aligned with the Step 5 grid (origin %s, %s); some points may fall into neighbouring VNDM cells",
            ndm_num(grid$x0), ndm_num(grid$y0), ndm_num(step5$x0), ndm_num(step5$y0)))
        }
      }
      fill <- c(num_or(get_in("ndm_fill_x"), 0), num_or(get_in("ndm_fill_y"), 0))
      assume <- c(num_or(get_in("ndm_assume_x"), 0), num_or(get_in("ndm_assume_y"), 0))

      # Species order used in the file (groups refer to these 0-based numbers)
      species_order <- sort(unique(as.character(data$spp)))
      grp <- build_ndm_groups(
        species_order,
        mode = get_in("ndm_group_mode", "none"),
        extra = data_store$ndm_extra,
        column = get_in("ndm_group_column"),
        sep = get_in("ndm_group_sep", "_"),
        tree = data_store$tree,
        nodes = get_in("ndm_group_nodes"),
        text = get_in("ndm_group_text")
      )
      messages <- c(messages, grp$messages)

      map_rings <- NULL
      if (isTRUE(get_in("ndm_include_map"))) {
        study_area <- data_store$study_area_shapefile %||% data_store$study_area
        map_rings <- tryCatch(
          ndm_map_lines_from_sf(study_area, tol = num_or(get_in("ndm_map_tol"), 0.01)),
          error = function(e) {
            messages <<- c(messages, paste0("Map lines skipped: ", conditionMessage(e)))
            NULL
          }
        )
        if (!is.null(map_rings)) {
          messages <- c(messages, attr(map_rings, "messages"))
        }
      }

      lines <- withCallingHandlers(
        build_ndm_xyd(data, grid = grid, fill = fill, assume = assume,
                      groups = grp$groups, map_rings = map_rings),
        warning = function(w) {
          messages <<- c(messages, paste0("Warning: ", conditionMessage(w)))
          invokeRestart("muffleWarning")
        }
      )
      writeLines(lines, useBytes = TRUE, con = tmp)

      n_sp <- attr(lines, "n_species")
      n_rec <- attr(lines, "n_records")
      n_grp <- attr(lines, "n_groups")
      grid_label <- switch(
        grid_mode,
        "origin" = sprintf("gridx %s %s / gridy %s %s%s",
                           ndm_num(grid$x0), ndm_num(grid$cell_x),
                           ndm_num(attr(lines, "grid_north") %||% grid$y0), ndm_num(grid$cell_y),
                           if (extrapolated) " (Step 5 values as defaults)" else ""),
        "rows_cols" = sprintf("rows %d / cols %d", as.integer(grid$rows), as.integer(grid$cols)),
        "VNDM default (10 x 10 cells, no gridx/gridy)"
      )
      source_label <- if (extrapolated) {
        sprintf("extrapolated presence cells (Step 5 grid; %d cells at cell centroids, %d taxa)", nrow(data), length(unique(data$spp)))
      } else {
        "raw occurrence points"
      }
      summary_lines <- c(
        sprintf("NDM (.xyd) file written: %s", fname),
        sprintf("Data source: %s", source_label),
        sprintf("Species: %d  |  records: %d", n_sp, n_rec),
        sprintf("Grid: %s", grid_label),
        sprintf("Groups: %d (VNDM limit: %d = N - 2)", n_grp, max(0L, n_sp - 2L)),
        if (!is.null(map_rings)) sprintf("Map lines: %d", length(map_rings)),
        if (length(messages) > 0) c("Messages:", paste0("  - ", messages))
      )
      list(name = fname, path = tmp, summary = paste(summary_lines, collapse = "\n"))
    }, error = function(e) {
      writeLines(paste("Error generating NDM file:", e$message), con = tmp)
      list(
        name = "bra_ndm_error.txt",
        path = tmp,
        summary = paste(c(
          sprintf("Error: %s", e$message),
          if (length(messages) > 0) c("Messages:", paste0("  - ", messages))
        ), collapse = "\n")
      )
    })
  }

  # Update the status box without an observer on the button (see comment above)
  set_ndm_status <- function(txt) {
    tryCatch(ndm_status(txt), error = function(e) NULL)
  }

  output$download_ndm <- downloadHandler(
    filename = function() {
      f <- session$userData$ndm_file
      if (is.null(f)) paste0("bra_ndm_", format(Sys.Date(), "%Y%m%d"), ".xyd") else f$name
    },
    content = function(file) {
      inp <- tryCatch(shiny::isolate(shiny::reactiveValuesToList(input)),
                      error = function(e) NULL)
      res <- tryCatch(
        build_ndm_export(inp),
        error = function(e) {
          tmp <- tempfile(fileext = ".txt")
          writeLines(paste("Error generating NDM file:", e$message), tmp)
          list(
            name = "bra_ndm_error.txt",
            path = tmp,
            summary = paste("Error: ", e$message, "\nNo file was written. Change the options and try again.", sep = "")
          )
        }
      )
      session$userData$ndm_file <- res
      set_ndm_status(res$summary)
      ok <- tryCatch(file.copy(res$path, file, overwrite = TRUE),
                     error = function(e) FALSE)
      if (!isTRUE(ok)) {
        writeLines("Error: could not write the NDM file to the download location.", file)
      }
    }
  )

  # Shapefiles Download Logic
  
  # Reactive value to store the list of files
  available_shapefiles <- reactiveVal(character(0))
  
  # Update file list when directory changes or refresh button is clicked
  observeEvent(c(input$shapefile_dir, input$refresh_shapefiles), {
    req(input$shapefile_dir)
    
    dir_path <- file.path(getwd(), input$shapefile_dir)
    
    if (dir.exists(dir_path)) {
      # Get all files in the directory
      all_files <- list.files(dir_path)
      
      # Filter for main downloadable outputs (.shp, .tif, .txt)
      # We don't list .dbf/.shx/.prj separately; they are bundled when downloading a .shp
      main_files <- all_files[grepl("\\.(shp|tif|txt)$", all_files, ignore.case = TRUE)]

      available_shapefiles(main_files)
    } else {
      available_shapefiles(character(0))
    }
  })
  
  # Generate UI for file downloads
  output$shapefile_download_ui <- renderUI({
    files <- available_shapefiles()
    
    if (length(files) == 0) {
      return(p("No files found in the selected directory. Run an extrapolation method first."))
    }
    
    # Create a list of download buttons
    download_buttons <- lapply(seq_along(files), function(i) {
      file_name <- files[i]
      # Create a unique ID for each button
      btn_id <- paste0("dl_shp_", i)
      
      div(
        style = "margin-bottom: 10px;",
        downloadButton(btn_id, label = paste("Download", file_name), class = "btn btn-sm btn-primary")
      )
    })
    
    do.call(tagList, download_buttons)
  })
  
  # Generate download handlers dynamically
  observe({
    files <- available_shapefiles()
    req(length(files) > 0)
    
    for (i in seq_along(files)) {
      local({
        my_i <- i
        my_file <- files[my_i]
        btn_id <- paste0("dl_shp_", my_i)
        
        output[[btn_id]] <- downloadHandler(
          filename = function() {
            # If it's a shapefile, we'll download a zip containing all components
            if (grepl("\\.shp$", my_file)) {
              paste0(tools::file_path_sans_ext(my_file), ".zip")
            } else {
              my_file
            }
          },
          content = function(file) {
            dir_path <- file.path(getwd(), input$shapefile_dir)
            source_path <- file.path(dir_path, my_file)
            
            if (grepl("\\.shp$", my_file)) {
              # For shapefiles, zip all related files (.shp, .shx, .dbf, .prj)
              base_name <- tools::file_path_sans_ext(my_file)
              related_files <- list.files(dir_path, pattern = paste0("^", base_name, "\\.(shp|shx|dbf|prj)$"), full.names = TRUE)
              
              # Create a temporary directory to store files before zipping
              temp_dir <- tempdir()
              zip_dir <- file.path(temp_dir, base_name)
              dir.create(zip_dir, showWarnings = FALSE)
              
              # Copy files to temp dir
              file.copy(related_files, zip_dir)
              
              # Zip them
              old_wd <- setwd(temp_dir)
              on.exit(setwd(old_wd))
              
              zip(file, files = base_name)
            } else {
              # For other files (.tif, .txt), just copy them
              file.copy(source_path, file)
            }
          }
        )
      })
    }
  })
  
  # ===== BIOGEOBEARS SETUP TAB =====
  bgb_model_results_table <- reactiveVal(NULL)
  bgb_model_results_raw <- reactiveVal(list())
  bgb_analysis_status <- reactiveVal("Waiting for BioGeoBEARS run...")
  bgb_last_inputs <- reactiveVal(NULL)
  bgb_last_plot_data <- reactiveVal(NULL)
  bgb_last_run_config <- reactiveVal(NULL)
  bgb_plot_error_text <- reactiveVal(NULL)
  bgb_pie_error_text <- reactiveVal(NULL)
  bgb_plot_diag_text <- reactiveVal(NULL)

  sanitize_taxon_names <- function(x) {
    x <- gsub("\\.", "_", x)
    x <- gsub("\\s+", "_", x)
    gsub("[^A-Za-z0-9_]", "_", x)
  }

  write_geog_from_current_matrix <- function(file_path) {
    # Use the matrix generated in Step 9 (BioGeoBEARS Matrix Preparation)
    mat <- data_store$bgb_matrix
    if (is.null(mat)) {
      stop("No matrix available from Step 9. Run BioGeoBEARS Matrix Preparation first or upload .data file.")
    }

    if ("ROOT" %in% rownames(mat)) {
      mat <- mat[rownames(mat) != "ROOT", , drop = FALSE]
    }
    if (nrow(mat) > 0) {
      mat <- mat[rowSums(mat, na.rm = TRUE) > 0, , drop = FALSE]
    }
    if (nrow(mat) == 0 || ncol(mat) == 0) {
      stop("Current matrix has no informative data for BioGeoBEARS.")
    }

    area_codes <- abbreviate_area_labels(row.names(mat), label_lookup = get_area_label_lookup())
    row.names(mat) <- area_codes$labels
    area_code_mapping_snapshot(list(mapping = area_codes$mapping, format = "BioGeoBEARS_input", timestamp = Sys.time()))

    colnames(mat) <- sanitize_taxon_names(colnames(mat))
    mat[is.na(mat)] <- 0
    mat <- ifelse(mat > 0, 1, 0)

    # BioGeoBEARS::getranges_from_LagrangePHYLIP expects taxa in rows
    # (listed in header parentheses), and areas as line labels.
    # Internal workflows may produce either area x taxon or taxon x area.
    # Detect orientation from known species names and coerce to taxon x area.
    species_ref <- NULL
    if (!is.null(data_store$analysis_occurrence) && nrow(data_store$analysis_occurrence) > 0) {
      species_ref <- unique(as.character(data_store$analysis_occurrence$spp))
    } else if (!is.null(data_store$occurrence) && nrow(data_store$occurrence) > 0) {
      species_ref <- unique(as.character(data_store$occurrence$spp))
    }
    should_transpose <- FALSE
    if (!is.null(species_ref) && length(species_ref) > 0) {
      species_ref <- sanitize_taxon_names(species_ref)
      row_hits <- sum(rownames(mat) %in% species_ref)
      col_hits <- sum(colnames(mat) %in% species_ref)
      should_transpose <- (col_hits > row_hits)
    } else {
      tree_ref <- NULL
      if (!is.null(data_store$analysis_tree) && !is.null(data_store$analysis_tree$tip.label)) {
        tree_ref <- as.character(data_store$analysis_tree$tip.label)
      } else if (!is.null(data_store$tree) && !is.null(data_store$tree$tip.label)) {
        tree_ref <- as.character(data_store$tree$tip.label)
      }

      if (!is.null(tree_ref) && length(tree_ref) > 0) {
        tree_ref <- sanitize_taxon_names(tree_ref)
        row_hits <- sum(rownames(mat) %in% tree_ref)
        col_hits <- sum(colnames(mat) %in% tree_ref)
        should_transpose <- (col_hits > row_hits)
      } else {
        is_area_code <- function(x) grepl("^[A-Z]+$", x)
        row_area_score <- mean(is_area_code(rownames(mat)))
        col_area_score <- mean(is_area_code(colnames(mat)))
        should_transpose <- is.finite(row_area_score) && is.finite(col_area_score) && row_area_score > 0.8 && col_area_score < 0.5
      }
    }

    if (isTRUE(should_transpose)) {
      mat <- t(mat)
    }

    n_taxa <- nrow(mat)
    n_areas <- ncol(mat)
    taxa <- rownames(mat)
    areas <- colnames(mat)

    # Header: n_taxa n_areas (area names)
    # Body: one line per taxon with a 0/1 vector over areas.
    cat(paste(n_taxa, n_areas, paste0("(", paste(areas, collapse = " "), ")"), sep = " "), file = file_path, sep = "\n")
    for (i in seq_len(n_taxa)) {
      cat(paste(taxa[i], paste(mat[i, ], collapse = ""), sep = "\t"), file = file_path, sep = "\n", append = TRUE)
    }
  }

  write_geog_from_tipranges_df <- function(tip_df, file_path) {
    if (is.null(tip_df) || nrow(tip_df) == 0 || ncol(tip_df) == 0) {
      stop("Cannot write BioGeoBEARS geography file: empty taxa/area table.")
    }

    tip_df <- as.data.frame(tip_df, stringsAsFactors = FALSE)
    tip_df[is.na(tip_df)] <- 0
    tip_df <- ifelse(as.matrix(tip_df) > 0, 1, 0)
    rownames(tip_df) <- sanitize_taxon_names(rownames(tip_df))
    colnames(tip_df) <- sanitize_taxon_names(colnames(tip_df))

    n.taxa <- nrow(tip_df)
    n.cara <- ncol(tip_df)
    taxa <- rownames(tip_df)
    areas <- colnames(tip_df)

    cat(paste(n.taxa, n.cara, paste0("(", paste(areas, collapse = " "), ")"), sep = " "), file = file_path, sep = "\n")
    for (i in seq_len(n.taxa)) {
      cat(paste(taxa[i], paste(tip_df[i, ], collapse = ""), sep = "\t"), file = file_path, sep = "\n", append = TRUE)
    }
  }

  harmonize_tree_and_geog_files <- function(tree_file, geog_file) {
    tr <- read_bgb_tree_safe(tree_file)
    tipranges <- BioGeoBEARS::getranges_from_LagrangePHYLIP(lgdata_fn = geog_file)
    geog_df <- as.data.frame(tipranges@df)

    tree_tips <- sanitize_taxon_names(as.character(tr$tip.label))
    geog_taxa <- sanitize_taxon_names(rownames(geog_df))
    rownames(geog_df) <- geog_taxa

    keep_taxa <- intersect(tree_tips, geog_taxa)
    missing_in_geog <- setdiff(tree_tips, geog_taxa)
    missing_in_tree <- setdiff(geog_taxa, tree_tips)

    if (length(keep_taxa) == 0) {
      tree_preview <- paste(utils::head(tree_tips, 5), collapse = ", ")
      geog_preview <- paste(utils::head(geog_taxa, 5), collapse = ", ")
      stop(
        paste0(
          "Tree and geography file share zero taxa after normalization. ",
          "Tree tips (n=", length(tree_tips), ") sample: [", tree_preview, "]; ",
          "Geography taxa (n=", length(geog_taxa), ") sample: [", geog_preview, "]"
        )
      )
    }

    changed <- (length(missing_in_geog) > 0 || length(missing_in_tree) > 0)
    if (changed) {
      if (length(missing_in_geog) >= length(tree_tips)) {
        stop("All tree tips are absent from the geography file after normalization.")
      }

      drop_from_tree <- setdiff(tree_tips, keep_taxa)
      if (length(drop_from_tree) > 0) {
        tr <- ape::drop.tip(tr, drop_from_tree)
      }
      tr$tip.label <- sanitize_taxon_names(tr$tip.label)
      ape::write.tree(tr, file = tree_file)

      keep_order <- tr$tip.label
      geog_df <- geog_df[keep_order, , drop = FALSE]
      write_geog_from_tipranges_df(geog_df, geog_file)
    }

    list(
      changed = changed,
      kept_n = length(keep_taxa),
      missing_in_geog = missing_in_geog,
      missing_in_tree = missing_in_tree
    )
  }

  get_bgb_areanames <- function(geogfn) {
    tipranges <- BioGeoBEARS::getranges_from_LagrangePHYLIP(lgdata_fn = geogfn)
    areas <- names(tipranges@df)
    areas <- as.character(areas)
    areas <- areas[!is.na(areas) & nzchar(areas)]
    if (length(areas) == 0) {
      stop("Could not extract area names from BioGeoBEARS geography file.")
    }
    areas
  }

  coerce_square_matrix_for_bgb <- function(mat, label, areanames, require_positive_offdiag = FALSE) {
    if (is.null(mat)) {
      stop(paste0(label, " matrix is NULL."))
    }

    m <- as.matrix(mat)
    suppressWarnings(storage.mode(m) <- "numeric")

    if (nrow(m) == 0 || ncol(m) == 0) {
      stop(paste0(label, " matrix is empty."))
    }
    if (nrow(m) != ncol(m)) {
      stop(paste0(label, " matrix must be square (nrow == ncol)."))
    }
    if (any(!is.finite(m), na.rm = TRUE)) {
      stop(paste0(label, " matrix contains non-finite values."))
    }

    rn <- rownames(m)
    cn <- colnames(m)
    if (is.null(rn) || any(!nzchar(rn))) {
      rn <- cn
    }
    if (is.null(cn) || any(!nzchar(cn))) {
      cn <- rn
    }
    if (is.null(rn) || is.null(cn) || any(!nzchar(rn)) || any(!nzchar(cn))) {
      stop(paste0(label, " matrix must have row and column names matching BioGeoBEARS area codes."))
    }
    rownames(m) <- as.character(rn)
    colnames(m) <- as.character(cn)

    if (!setequal(rownames(m), areanames) || !setequal(colnames(m), areanames)) {
      stop(
        paste0(
          label,
          " matrix area names do not match geography area names.\n",
          "Expected: ", paste(areanames, collapse = ", "), "\n",
          "Rows: ", paste(rownames(m), collapse = ", "), "\n",
          "Cols: ", paste(colnames(m), collapse = ", ")
        )
      )
    }

    m <- m[areanames, areanames, drop = FALSE]

    if (require_positive_offdiag) {
      diag(m) <- NA_real_
      if (any(m <= 0, na.rm = TRUE)) {
        stop(paste0(label, " matrix must have strictly positive off-diagonal values (>0)."))
      }
      diag(m) <- 0
    }

    m
  }

  write_bgb_matrix_list_file <- function(mats_list, out_file) {
    BioGeoBEARS::write_distances_to_fn(new_distmats_list = mats_list, outfn = out_file)
    out_file
  }

  file_looks_like_bgb_matrix_file <- function(file_info) {
    if (is.null(file_info)) {
      return(FALSE)
    }
    lines <- readLines(file_info$datapath, warn = FALSE)
    any(toupper(trimws(lines)) == "END")
  }

  count_bgb_matrix_blocks <- function(file_info) {
    if (is.null(file_info)) {
      return(NA_integer_)
    }
    lines <- readLines(file_info$datapath, warn = FALSE)
    lines <- gsub("\\r", "", lines)
    end_idx <- which(toupper(trimws(lines)) == "END")
    if (length(end_idx) > 0) {
      lines <- lines[seq_len(end_idx[1] - 1)]
    }
    if (length(lines) == 0) {
      return(0L)
    }
    is_blank <- trimws(lines) == ""
    blocks <- sum(!is_blank & c(TRUE, head(is_blank, -1)))
    as.integer(blocks)
  }

  summarize_upload_file <- function(file_info) {
    if (is.null(file_info)) {
      return(list(name = NA_character_, has_end = FALSE, blocks = NA_integer_))
    }
    list(
      name = file_info$name,
      has_end = file_looks_like_bgb_matrix_file(file_info),
      blocks = count_bgb_matrix_blocks(file_info)
    )
  }

  copy_uploaded_file_to_temp <- function(file_info, fileext = ".txt") {
    tmp <- tempfile(fileext = fileext)
    file.copy(file_info$datapath, tmp, overwrite = TRUE)
    tmp
  }

  prepare_bgb_constraints <- function(geogfn) {
    areanames <- get_bgb_areanames(geogfn)
    n_time <- 1L
    notes <- character(0)
    out <- list()

    if (isTRUE(input$use_time_slices)) {
      tp <- data_store$time_periods
      if (is.null(tp) || length(tp) == 0) {
        stop("'Use time slices' is enabled, but no time periods were loaded.")
      }
      n_time <- length(tp)
      out$timeperiods <- tp
      times_file <- tempfile(fileext = ".txt")
      writeLines(as.character(tp), con = times_file)
      out$timesfn <- times_file
      notes <- c(notes, paste0("time slices enabled (", n_time, " periods)"))
    }

    if (isTRUE(input$use_distance_matrix)) {
      if (!is.null(input$distance_matrix_file) && file_looks_like_bgb_matrix_file(input$distance_matrix_file)) {
        out$distsfn <- copy_uploaded_file_to_temp(input$distance_matrix_file)
        notes <- c(notes, "distance matrix applied from uploaded BioGeoBEARS file (x)")
      } else {
      if (is.null(data_store$distance_matrix) && !is.null(input$distance_matrix_file)) {
        data_store$distance_matrix <- load_named_square_matrix(
          file_info = input$distance_matrix_file,
          matrix_label = "Distance matrix",
          require_binary = FALSE,
          require_positive_offdiag = TRUE
        )
      }
      if (is.null(data_store$distance_matrix)) {
        has_file <- !is.null(input$distance_matrix_file)
        stop(
          paste0(
            "'Use distance matrix' is enabled, but no distance matrix was loaded. ",
            "File selected in UI: ", has_file, ". ",
            "Please reselect the file and click 'Load Matrix'."
          )
        )
      }
      dmat <- coerce_square_matrix_for_bgb(
        mat = data_store$distance_matrix,
        label = "Distance",
        areanames = areanames,
        require_positive_offdiag = TRUE
      )
      dlist <- rep(list(dmat), n_time)
      d_file <- tempfile(fileext = ".txt")
      write_bgb_matrix_list_file(dlist, d_file)
      out$distsfn <- d_file
      notes <- c(notes, "distance matrix applied (x)")
      }
    }

    if (!is.null(data_store$env_distance_matrix)) {
      envmat <- coerce_square_matrix_for_bgb(
        mat = data_store$env_distance_matrix,
        label = "Environmental distance",
        areanames = areanames,
        require_positive_offdiag = TRUE
      )
      elist <- rep(list(envmat), n_time)
      e_file <- tempfile(fileext = ".txt")
      write_bgb_matrix_list_file(elist, e_file)
      out$envdistsfn <- e_file
      notes <- c(notes, "environmental distance matrix applied (n)")
    } else if (!is.null(input$env_distance_matrix_file) && file_looks_like_bgb_matrix_file(input$env_distance_matrix_file)) {
      out$envdistsfn <- copy_uploaded_file_to_temp(input$env_distance_matrix_file)
      notes <- c(notes, "environmental distance matrix applied from uploaded BioGeoBEARS file (n)")
    }

    if (isTRUE(input$use_dispersal_multiplier)) {
      if (!is.null(input$dispersal_multipliers_file) && file_looks_like_bgb_matrix_file(input$dispersal_multipliers_file)) {
        out$dispersal_multipliers_fn <- copy_uploaded_file_to_temp(input$dispersal_multipliers_file)
        notes <- c(notes, "dispersal multipliers applied from uploaded BioGeoBEARS file (w)")
      } else {
      if (is.null(data_store$dispersal_multipliers) && !is.null(input$dispersal_multipliers_file)) {
        data_store$dispersal_multipliers <- load_named_square_matrix(
          file_info = input$dispersal_multipliers_file,
          matrix_label = "Dispersal multipliers matrix",
          require_binary = TRUE,
          require_positive_offdiag = FALSE
        )
      }
      if (is.null(data_store$dispersal_multipliers)) {
        stop("'Use dispersal multiplier' is enabled, but no dispersal multipliers matrix was loaded.")
      }
      dmm <- coerce_square_matrix_for_bgb(
        mat = data_store$dispersal_multipliers,
        label = "Dispersal multipliers",
        areanames = areanames,
        require_positive_offdiag = FALSE
      )
      dmlist <- rep(list(dmm), n_time)
      dm_file <- tempfile(fileext = ".txt")
      write_bgb_matrix_list_file(dmlist, dm_file)
      out$dispersal_multipliers_fn <- dm_file
      notes <- c(notes, "dispersal multipliers applied (w)")
      }
    }

    if (!is.null(data_store$areas_allowed_matrix)) {
      aam <- coerce_square_matrix_for_bgb(
        mat = data_store$areas_allowed_matrix,
        label = "Areas-allowed",
        areanames = areanames,
        require_positive_offdiag = FALSE
      )
      aalist <- rep(list(aam), n_time)
      aa_file <- tempfile(fileext = ".txt")
      write_bgb_matrix_list_file(aalist, aa_file)
      out$areas_allowed_fn <- aa_file
      notes <- c(notes, "areas-allowed matrix applied")
    } else if (!is.null(input$areas_allowed_file) && file_looks_like_bgb_matrix_file(input$areas_allowed_file)) {
      out$areas_allowed_fn <- copy_uploaded_file_to_temp(input$areas_allowed_file)
      notes <- c(notes, "areas-allowed matrix applied from uploaded BioGeoBEARS file")
    }

    if (!is.null(data_store$areas_adjacency_matrix)) {
      ajm <- coerce_square_matrix_for_bgb(
        mat = data_store$areas_adjacency_matrix,
        label = "Areas-adjacency",
        areanames = areanames,
        require_positive_offdiag = FALSE
      )
      ajlist <- rep(list(ajm), n_time)
      aj_file <- tempfile(fileext = ".txt")
      write_bgb_matrix_list_file(ajlist, aj_file)
      out$areas_adjacency_fn <- aj_file
      notes <- c(notes, "areas-adjacency matrix applied")
    } else if (!is.null(input$areas_adjacency_file) && file_looks_like_bgb_matrix_file(input$areas_adjacency_file)) {
      out$areas_adjacency_fn <- copy_uploaded_file_to_temp(input$areas_adjacency_file)
      notes <- c(notes, "areas-adjacency matrix applied from uploaded BioGeoBEARS file")
    }

    out$notes <- notes
    out
  }

  make_bgb_run_object <- function(trfn, geogfn, constraints = NULL) {
    run_obj <- BioGeoBEARS::define_BioGeoBEARS_run()
    run_obj$trfn <- trfn
    run_obj$geogfn <- geogfn
    run_obj$max_range_size <- input$bgb_max_range_size
    run_obj$min_branchlength <- input$bgb_min_branchlength
    run_obj$include_null_range <- isTRUE(input$bgb_include_null_range)
    run_obj$use_optimx <- identical(input$bgb_optimizer, "optimx")
    run_obj$num_cores_to_use <- input$bgb_num_cores
    run_obj$return_condlikes_table <- FALSE
    run_obj$calc_ancprobs <- TRUE

    # Compatibility guard for BioGeoBEARS builds where envdistsfn
    # is expected by check_BioGeoBEARS_run() but not pre-initialized.
    if (is.null(run_obj$envdistsfn)) {
      run_obj$envdistsfn <- NA
    }

    if (!is.null(constraints)) {
      if (!is.null(constraints$timesfn)) run_obj$timesfn <- constraints$timesfn
      if (!is.null(constraints$timeperiods)) run_obj$timeperiods <- constraints$timeperiods
      if (!is.null(constraints$distsfn)) run_obj$distsfn <- constraints$distsfn
      if (!is.null(constraints$envdistsfn)) run_obj$envdistsfn <- constraints$envdistsfn
      if (!is.null(constraints$dispersal_multipliers_fn)) run_obj$dispersal_multipliers_fn <- constraints$dispersal_multipliers_fn
      if (!is.null(constraints$areas_allowed_fn)) run_obj$areas_allowed_fn <- constraints$areas_allowed_fn
      if (!is.null(constraints$areas_adjacency_fn)) run_obj$areas_adjacency_fn <- constraints$areas_adjacency_fn
    }

    run_obj
  }

  detect_max_tipsize_from_geog <- function(geogfn) {
    tipranges <- BioGeoBEARS::getranges_from_LagrangePHYLIP(lgdata_fn = geogfn)
    tip_df <- as.data.frame(tipranges@df)
    if (nrow(tip_df) == 0 || ncol(tip_df) == 0) {
      return(0L)
    }
    rs <- rowSums(tip_df > 0, na.rm = TRUE)
    mx <- suppressWarnings(max(rs, na.rm = TRUE))
    if (!is.finite(mx)) {
      return(0L)
    }
    as.integer(mx)
  }

  extract_optimizer_diagnostics <- function(model_fit) {
    safe_get <- function(expr) {
      tryCatch(eval.parent(substitute(expr)), error = function(e) NULL)
    }

    conv_candidates <- list(
      safe_get(model_fit$optim_result$convergence),
      safe_get(model_fit$optim_result$opt_result$convergence),
      safe_get(model_fit$optim_result$details$convergence),
      safe_get(model_fit$outputs$optim_result$convergence),
      safe_get(model_fit$convergence)
    )

    msg_candidates <- list(
      safe_get(model_fit$optim_result$message),
      safe_get(model_fit$optim_result$opt_result$message),
      safe_get(model_fit$optim_result$details$message),
      safe_get(model_fit$outputs$optim_result$message),
      safe_get(model_fit$message)
    )

    conv <- NA_integer_
    for (candidate in conv_candidates) {
      val <- suppressWarnings(as.integer(candidate))[1]
      if (!is.na(val)) {
        conv <- val
        break
      }
    }

    msg <- NA_character_
    for (candidate in msg_candidates) {
      txt <- as.character(candidate)[1]
      if (!is.na(txt) && nzchar(txt)) {
        msg <- txt
        break
      }
    }

    list(convergence = conv, message = msg)
  }

  read_bgb_tree_safe <- function(tree_file) {
    if (is.null(tree_file) || !file.exists(tree_file)) {
      stop("Tree file used by BioGeoBEARS is not available in this session.")
    }

    raw_tree <- tryCatch(
      ape::read.tree(tree_file),
      error = function(e_tree) {
        tryCatch(
          ape::read.nexus(tree_file),
          error = function(e_nexus) {
            stop(
              paste0(
                "Could not read BioGeoBEARS tree file for plotting as Newick or Nexus. ",
                "Newick error: ", conditionMessage(e_tree), "; ",
                "Nexus error: ", conditionMessage(e_nexus)
              )
            )
          }
        )
      }
    )

    if (inherits(raw_tree, "multiPhylo")) {
      if (length(raw_tree) == 0) {
        stop("BioGeoBEARS tree file has no trees available for plotting.")
      }
      return(raw_tree[[1]])
    }

    raw_tree
  }

  get_bgb_results_params_table <- function(res_obj) {
    candidates <- list(
      tryCatch(res_obj$output@params_table, error = function(e) NULL),
      tryCatch(res_obj$outputs@params_table, error = function(e) NULL),
      tryCatch(res_obj$inputs$BioGeoBEARS_model_object@params_table, error = function(e) NULL)
    )

    for (candidate in candidates) {
      if (!is.null(candidate) && !is.null(dim(candidate)) && nrow(candidate) > 0) {
        return(candidate)
      }
    }

    NULL
  }

  get_bgb_plot_inputs <- function(res_obj, inputs) {
    merged <- inputs

    if (is.null(merged)) {
      merged <- list()
    }

    result_inputs <- tryCatch(res_obj$inputs, error = function(e) NULL)
    if (is.null(result_inputs)) {
      return(merged)
    }

    if (is.null(merged$trfn) && !is.null(result_inputs$trfn)) {
      merged$trfn <- result_inputs$trfn
    }
    if (is.null(merged$geogfn) && !is.null(result_inputs$geogfn)) {
      merged$geogfn <- result_inputs$geogfn
    }
    if (is.null(merged$include_null_range) && !is.null(result_inputs$include_null_range)) {
      merged$include_null_range <- result_inputs$include_null_range
    }

    merged
  }

  build_bgb_plot_data_cache <- function(inputs) {
    out <- list(tr = NULL, tipranges = NULL)
    if (is.null(inputs)) {
      return(out)
    }

    if (!is.null(inputs$trfn) && file.exists(inputs$trfn)) {
      out$tr <- tryCatch(read_bgb_tree_safe(inputs$trfn), error = function(e) NULL)
    }
    if (!is.null(inputs$geogfn) && file.exists(inputs$geogfn)) {
      out$tipranges <- tryCatch(
        BioGeoBEARS::getranges_from_LagrangePHYLIP(lgdata_fn = inputs$geogfn),
        error = function(e) NULL
      )
    }
    out
  }

  extract_plot_data_from_run_obj <- function(run_obj) {
    tr_obj <- tryCatch(run_obj$tr, error = function(e) NULL)
    if (inherits(tr_obj, "multiPhylo") && length(tr_obj) > 0) {
      tr_obj <- tr_obj[[1]]
    }

    tipranges_obj <- tryCatch(run_obj$tipranges, error = function(e) NULL)

    list(
      tr = tr_obj,
      tipranges = tipranges_obj
    )
  }

  plot_bgb_results_safe <- function(res_obj, model_name, inputs, plot_data = NULL, plotwhat = c("text", "pie"), title_suffix = NULL, label_offset_override = NULL, tipcex_override = NULL, statecex_override = NULL) {
    plotwhat <- match.arg(plotwhat)
    inputs <- get_bgb_plot_inputs(res_obj = res_obj, inputs = inputs)

    tr <- tryCatch(plot_data$tr, error = function(e) NULL)
    tipranges <- tryCatch(plot_data$tipranges, error = function(e) NULL)

    # Prefer re-reading tree/geography from files at plot time (as in the
    # standalone app workflow), which is the most reliable path for Shiny devices.
    read_plot_inputs_from_files <- function(inp) {
      out <- list(tr = NULL, tipranges = NULL)
      tr_path <- tryCatch(inp$trfn, error = function(e) NULL)
      geog_path <- tryCatch(inp$geogfn, error = function(e) NULL)
      if (!is.null(tr_path) && file.exists(tr_path)) {
        out$tr <- tryCatch(read_bgb_tree_safe(tr_path), error = function(e) NULL)
      }
      if (!is.null(geog_path) && file.exists(geog_path)) {
        out$tipranges <- tryCatch(BioGeoBEARS::getranges_from_LagrangePHYLIP(lgdata_fn = geog_path), error = function(e) NULL)
      }
      out
    }

    file_inputs <- read_plot_inputs_from_files(inputs)
    if (is.null(file_inputs$tr) || is.null(file_inputs$tipranges)) {
      res_inputs <- tryCatch(res_obj$inputs, error = function(e) NULL)
      if (!is.null(res_inputs)) {
        res_file_inputs <- read_plot_inputs_from_files(res_inputs)
        if (is.null(file_inputs$tr)) file_inputs$tr <- res_file_inputs$tr
        if (is.null(file_inputs$tipranges)) file_inputs$tipranges <- res_file_inputs$tipranges
      }
    }
    if (!is.null(file_inputs$tr)) tr <- file_inputs$tr
    if (!is.null(file_inputs$tipranges)) tipranges <- file_inputs$tipranges

    if (is.null(tr) || is.null(tipranges)) {
      cache_fallback <- build_bgb_plot_data_cache(inputs)
      if (is.null(tr)) {
        tr <- cache_fallback$tr
      }
      if (is.null(tipranges)) {
        tipranges <- cache_fallback$tipranges
      }
    }

    if (is.null(tr) && is.null(tipranges) && is.null(tryCatch(res_obj$inputs, error = function(e) NULL))) {
      stop("BioGeoBEARS plotting could not recover tree/geography inputs from session files or result object.")
    }

    params_table <- get_bgb_results_params_table(res_obj)

    addl_params <- list("j")
    if (!is.null(params_table) && "j" %in% rownames(params_table)) {
      j_type <- tryCatch(as.character(params_table["j", "type"]), error = function(e) NA_character_)
      j_est <- tryCatch(as.numeric(params_table["j", "est"]), error = function(e) NA_real_)

      if (isTRUE(identical(j_type, "fixed")) && (is.na(j_est) || isTRUE(all.equal(j_est, 0)))) {
        addl_params <- list()
      }
    }

    title_txt <- paste0("BioGeoBEARS ", model_name)
    if (!is.null(title_suffix) && nzchar(title_suffix)) {
      title_txt <- paste0(title_txt, " - ", title_suffix)
    }

    label_offset_default <- if (identical(plotwhat, "text")) 0.35 else 0.2
    label_offset_value <- suppressWarnings(as.numeric(label_offset_override)[1])
    if (is.na(label_offset_value) || !is.finite(label_offset_value)) {
      label_offset_value <- label_offset_default
    }

    tipcex_value <- suppressWarnings(as.numeric(tipcex_override)[1])
    if (is.na(tipcex_value) || !is.finite(tipcex_value) || tipcex_value <= 0) {
      tipcex_value <- 0.6
    }

    statecex_value <- suppressWarnings(as.numeric(statecex_override)[1])
    if (is.na(statecex_value) || !is.finite(statecex_value) || statecex_value <= 0) {
      statecex_value <- 0.7
    }

    args <- list(
      results_object = res_obj,
      analysis_titletxt = title_txt,
      addl_params = addl_params,
      plotwhat = plotwhat,
      label.offset = label_offset_value,
      tipcex = tipcex_value,
      statecex = statecex_value,
      splitcex = 0.6,
      titlecex = 0.8,
      plotsplits = FALSE,
      include_null_range = isTRUE(inputs$include_null_range),
      tr = tr,
      tipranges = tipranges
    )

    if (is.null(args$tr)) {
      args$tr <- NULL
    }
    if (is.null(args$tipranges)) {
      args$tipranges <- NULL
    }

    scriptdir <- system.file("extdata/a_scripts", package = "BioGeoBEARS")
    if (nzchar(scriptdir) && dir.exists(scriptdir)) {
      args$cornercoords_loc <- BioGeoBEARS::np(scriptdir)
    }

    call_plot_bgb <- function(plot_args, strict_text_warnings = FALSE) {
      tryCatch(
        withCallingHandlers(
          do.call(BioGeoBEARS::plot_BioGeoBEARS_results, plot_args),
          warning = function(w) {
            msg <- conditionMessage(w)
            if (isTRUE(strict_text_warnings) && grepl("mean\\.default|not numeric|não é numérico|retornando NA|returning NA", msg, ignore.case = TRUE)) {
              stop(simpleError(msg))
            }
            invokeRestart("muffleWarning")
          }
        ),
        error = function(e) e
      )
    }

    strict_warn <- identical(plotwhat, "text")
    out <- call_plot_bgb(args, strict_text_warnings = strict_warn)

    if (inherits(out, "error") && length(args$addl_params) > 0) {
      args$addl_params <- list()
      out <- call_plot_bgb(args, strict_text_warnings = strict_warn)
    }
    if (inherits(out, "error") && !is.null(args$cornercoords_loc)) {
      args$cornercoords_loc <- NULL
      out <- call_plot_bgb(args, strict_text_warnings = strict_warn)
    }
    res_include_null <- tryCatch(res_obj$inputs$include_null_range, error = function(e) NULL)
    if (inherits(out, "error") && !is.null(res_include_null) && !identical(args$include_null_range, isTRUE(res_include_null))) {
      args$include_null_range <- isTRUE(res_include_null)
      out <- call_plot_bgb(args, strict_text_warnings = strict_warn)
    }
    if (inherits(out, "error")) {
      fallback_args <- args
      fallback_args$tr <- NULL
      fallback_args$tipranges <- NULL
      out <- call_plot_bgb(fallback_args, strict_text_warnings = strict_warn)
    }

    if (inherits(out, "error")) {
      stop(conditionMessage(out))
    }

    if (identical(plotwhat, "pie") && !is.null(tr) && !is.null(tipranges)) {
      try({
        bgb_ns <- asNamespace("BioGeoBEARS")
        tips <- seq_along(tr$tip.label)
        areas <- bgb_ns$getareas_from_tipranges_object(tipranges)

        max_range_size <- tryCatch(as.numeric(res_obj$inputs$max_range_size)[1], error = function(e) NA_real_)
        if (is.na(max_range_size)) {
          max_range_size <- length(areas)
        }

        states_list_0based_index <- tryCatch(res_obj$inputs$states_list, error = function(e) NULL)
        if (is.null(states_list_0based_index)) {
          states_list_0based_index <- bgb_ns$rcpp_areas_list_to_states_list(
            areas,
            maxareas = max_range_size,
            include_null_range = isTRUE(res_obj$inputs$include_null_range)
          )
        }

        ranges_list <- tryCatch(
          bgb_ns$states_list_0based_to_ranges_txt_list(
            state_indices_0based = states_list_0based_index,
            areanames = areas
          ),
          error = function(e) NULL
        )
        if (is.null(ranges_list)) {
          ranges_list <- bgb_ns$areas_list_to_states_list_new(
            areas,
            maxareas = max_range_size,
            split_ABC = FALSE,
            include_null_range = isTRUE(res_obj$inputs$include_null_range)
          )
        }

        statenames <- unlist(ranges_list)
        relprobs_matrix <- res_obj$ML_marginal_prob_each_state_at_branch_top_AT_node
        MLstates <- bgb_ns$get_ML_states_from_relprobs(
          relprobs_matrix,
          statenames,
          returnwhat = "states",
          if_ties = "takefirst"
        )

        colors_matrix <- bgb_ns$get_colors_for_numareas(length(areas))
        colors_list_for_states <- bgb_ns$mix_colors_for_states(
          colors_matrix,
          states_list_0based_index,
          plot_null_range = isTRUE(res_obj$inputs$include_null_range)
        )
        cols_byNode <- bgb_ns$rangestxt_to_colors(ranges_list, colors_list_for_states, MLstates)

        ape::tiplabels(
          text = MLstates[tips],
          tip = tips,
          bg = cols_byNode[tips],
          col = "black",
          frame = "rect",
          cex = statecex_value,
          adj = c(0.5, 0.5)
        )
      }, silent = TRUE)
    }

    invisible(out)
  }

  draw_bgb_plot_with_replay <- function(plot_fun) {
    tmp_png <- tempfile(fileext = ".png")
    rec <- NULL

    tryCatch({
      grDevices::png(filename = tmp_png, width = 2200, height = 1400, res = 180)
      grDevices::dev.control(displaylist = "enable")
      plot_fun()
      rec <- grDevices::recordPlot()
      grDevices::dev.off()
    }, error = function(e) {
      if (!is.null(grDevices::dev.list())) {
        try(grDevices::dev.off(), silent = TRUE)
      }
      stop(e)
    }, finally = {
      if (file.exists(tmp_png)) {
        unlink(tmp_png)
      }
    })

    if (is.null(rec)) {
      stop("BioGeoBEARS plot was generated without a replayable graphics record.")
    }

    grDevices::replayPlot(rec)
    invisible(TRUE)
  }

  should_use_bgb_replay <- function(inputs) {
    method <- tryCatch(inputs$extrap_method, error = function(e) NULL)
    isTRUE(method %in% c("mst", "buffer", "convex_hull"))
  }

  configure_bgb_model <- function(run_obj, model_code) {
    p <- run_obj$BioGeoBEARS_model_object@params_table

    set_fixed <- function(param, value) {
      p[param, "type"] <<- "fixed"
      p[param, "init"] <<- value
      p[param, "est"] <<- value
    }
    set_free <- function(param, value) {
      p[param, "type"] <<- "free"
      p[param, "init"] <<- value
      p[param, "est"] <<- value
    }

    set_fixed("j", 0)
    set_fixed("x", 0)
    set_fixed("n", 0)
    set_fixed("w", 1)

    # Numerical-stability bounds (following common BioGeoBEARS guidance,
    # especially useful for +J models like BAYAREALIKE+J on some platforms).
    if ("d" %in% rownames(p)) {
      p["d", "min"] <- 1e-7
      p["d", "max"] <- 4.9999999
    }
    if ("e" %in% rownames(p)) {
      p["e", "min"] <- 1e-7
      p["e", "max"] <- 4.9999999
    }
    if ("j" %in% rownames(p)) {
      p["j", "min"] <- 1e-5
      p["j", "max"] <- 0.99999
    }

    if (isTRUE(input$use_distance_matrix) && !is.null(data_store$distance_matrix)) {
      set_free("x", 0.1)
    }
    if (!is.null(data_store$env_distance_matrix)) {
      set_free("n", 1)
    }
    if (isTRUE(input$use_dispersal_multiplier) && !is.null(data_store$dispersal_multipliers)) {
      set_free("w", 1)
    }

    if (model_code %in% c("DECJ", "DIVALIKEJ", "BAYAREALIKEJ")) {
      set_free("j", 0.01)
    }

    if (model_code %in% c("DIVALIKE", "DIVALIKEJ")) {
      set_fixed("s", 0)
      p["ysv", "type"] <- "2-j"
      p["ys", "type"] <- "ysv*1/2"
      p["y", "type"] <- "ysv*1/2"
      p["v", "type"] <- "ysv*1/2"
      set_fixed("mx01v", 0.5)
    }

    if (model_code %in% c("BAYAREALIKE", "BAYAREALIKEJ")) {
      set_fixed("s", 0)
      set_fixed("v", 0)
      p["ysv", "type"] <- "1-j"
      p["ys", "type"] <- "ysv*1/1"
      p["y", "type"] <- "1-j"
      set_fixed("mx01y", 0.9999)
    }

    run_obj$BioGeoBEARS_model_object@params_table <- p
    BioGeoBEARS::fix_BioGeoBEARS_params_minmax(BioGeoBEARS_run_object = run_obj)
  }

  get_nested_base_model <- function(model_code) {
    switch(
      model_code,
      DECJ = "DEC",
      DIVALIKEJ = "DIVALIKE",
      BAYAREALIKEJ = "BAYAREALIKE",
      NULL
    )
  }

  get_model_param_estimate <- function(model_result, param_name) {
    if (is.null(model_result)) {
      return(NA_real_)
    }
    val <- tryCatch(as.numeric(model_result$output@params_table[param_name, "est"]), error = function(e) NA_real_)
    if (length(val) == 0 || !is.finite(val)) {
      return(NA_real_)
    }
    val
  }

  apply_nested_warm_start <- function(run_obj, model_code, nested_result, include_extra = FALSE) {
    if (is.null(nested_result)) {
      return(list(run_obj = run_obj, applied = FALSE, note = NULL))
    }

    p <- run_obj$BioGeoBEARS_model_object@params_table
    applied_params <- character(0)

    param_names <- c("d", "e")
    if (isTRUE(include_extra)) {
      param_names <- c(param_names, "x", "w", "n")
    }

    for (param_name in param_names) {
      if (!(param_name %in% rownames(p))) {
        next
      }
      if (!identical(p[param_name, "type"], "free")) {
        next
      }
      start_val <- get_model_param_estimate(nested_result, param_name)
      if (!is.finite(start_val)) {
        next
      }
      pmin <- suppressWarnings(as.numeric(p[param_name, "min"]))
      pmax <- suppressWarnings(as.numeric(p[param_name, "max"]))
      if (is.finite(pmin) && start_val <= pmin) {
        start_val <- pmin + 1e-8
      }
      if (is.finite(pmax) && start_val >= pmax) {
        start_val <- pmax - 1e-8
      }
      if (is.finite(start_val)) {
        p[param_name, "init"] <- start_val
        p[param_name, "est"] <- start_val
        applied_params <- c(applied_params, paste0(param_name, "=", signif(start_val, 5)))
      }
    }

    if (model_code %in% c("DECJ", "DIVALIKEJ", "BAYAREALIKEJ") && ("j" %in% rownames(p))) {
      j_start <- 1e-4
      jmin <- suppressWarnings(as.numeric(p["j", "min"]))
      jmax <- suppressWarnings(as.numeric(p["j", "max"]))
      if (is.finite(jmin) && j_start <= jmin) {
        j_start <- jmin + 1e-8
      }
      if (is.finite(jmax) && j_start >= jmax) {
        j_start <- jmax - 1e-8
      }
      if (is.finite(j_start)) {
        p["j", "init"] <- j_start
        p["j", "est"] <- j_start
      }
    }

    run_obj$BioGeoBEARS_model_object@params_table <- p
    run_obj <- BioGeoBEARS::fix_BioGeoBEARS_params_minmax(BioGeoBEARS_run_object = run_obj)

    if (length(applied_params) == 0) {
      return(list(run_obj = run_obj, applied = FALSE, note = NULL))
    }

    list(
      run_obj = run_obj,
      applied = TRUE,
      note = paste0("warm-start from nested model (", paste(applied_params, collapse = ", "), ")")
    )
  }

  output$bgb_input_status <- renderPrint({
    cat("BioGeoBEARS input status\n")
    cat("- Geographic source:", ifelse(input$bgb_geog_source %||% "current" == "current", "Current matrix (Step 9)", "Uploaded .data file"), "\n")
    cat("- Tree source:", ifelse(input$bgb_tree_source %||% "step1" == "step1", "Tree from Step 1", "Uploaded Newick file"), "\n")
    if ((input$bgb_geog_source %||% "current") == "current" && !is.null(data_store$bgb_matrix)) {
      mat_status <- data_store$bgb_matrix
      if ("ROOT" %in% rownames(mat_status)) {
        mat_status <- mat_status[rownames(mat_status) != "ROOT", , drop = FALSE]
      }
      if (nrow(mat_status) > 0) {
        cat("- Areas in current matrix:", nrow(mat_status), "\n")
        if (!isTRUE(data_store$matrix_is_irregular_aggregated) && nrow(mat_status) > 200) {
          cat("  Note: many areas can make BioGeoBEARS very slow/unstable. Consider aggregating matrix to irregular subdivisions in Step 5.\n")
        }
      }
    }
    if ((input$bgb_geog_source %||% "current") == "upload") {
      cat("- Uploaded .data:", ifelse(is.null(input$bgb_geog_file), "not loaded", input$bgb_geog_file$name), "\n")
    }
    if ((input$bgb_tree_source %||% "step1") == "upload") {
      cat("- Uploaded tree:", ifelse(is.null(input$bgb_tree_file), "not loaded", input$bgb_tree_file$name), "\n")
    }

  output$bgb_configuration_summary <- renderPrint({
    cat("═══════════════════════════════════════════════════════════════\n")
    cat("BioGeoBEARS CONFIGURATION SUMMARY\n")
    cat("═══════════════════════════════════════════════════════════════\n\n")
    
    cat("[INPUTS]\n")
    cat("Geography source:", ifelse(input$bgb_geog_source %||% "current" == "current", "current", "upload"), "\n")
    cat("Tree source:", ifelse(input$bgb_tree_source %||% "step1" == "step1", "step1", "upload"), "\n")
    
    cat("\n[MODELS]\n")
    models <- input$bgb_models %||% c("DEC", "DECJ")
    cat("Models:", paste(models, collapse=", "), "\n")
    
    cat("\n[PARAMETERS]\n")
    cat("Max range size (requested):", input$bgb_max_range_size %||% 3, "\n")
    cat("Min branch length:", input$bgb_min_branchlength %||% 0.000001, "\n")
    cat("Number of cores:", input$bgb_num_cores %||% 1, "\n")
    cat("Optimizer:", input$bgb_optimizer %||% "GenSA", "\n")
    cat("Include null range:", input$bgb_include_null_range %||% FALSE, "\n")
    
    cat("\n[OPTIONS]\n")
    cat("Warm-start d/e from nested model:", input$bgb_use_nested_starts %||% TRUE, "\n")
    cat("Warm-start x/w/n from nested model:", input$bgb_use_nested_starts_xwn %||% FALSE, "\n")
    cat("Use distance matrix (x):", input$use_distance_matrix %||% FALSE, "\n")
    cat("Use dispersal multiplier:", input$use_dispersal_multiplier %||% FALSE, "\n")
    cat("Use time slices:", input$use_time_slices %||% FALSE, "\n")
    
    cat("\n═══════════════════════════════════════════════════════════════\n")
  })

  output$download_bgb_configuration <- downloadHandler(
    filename = function() {
      paste0("biogeobears_config_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt")
    },
    content = function(file) {
      sink(file)
      on.exit(sink())
      
      cat("BioGeoBEARS CONFIGURATION REPORT\n")
      cat("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
      
      cat("[INPUTS]\n")
      cat("Geography source:", ifelse(input$bgb_geog_source %||% "current" == "current", "current", "upload"), "\n")
      cat("Tree source:", ifelse(input$bgb_tree_source %||% "step1" == "step1", "step1", "upload"), "\n")
      
      cat("\n[MODELS]\n")
      models <- input$bgb_models %||% c("DEC", "DECJ")
      cat("Models:", paste(models, collapse=", "), "\n")
      
      cat("\n[PARAMETERS]\n")
      cat("Max range size (requested):", input$bgb_max_range_size %||% 3, "\n")
      cat("Min branch length:", input$bgb_min_branchlength %||% 0.000001, "\n")
      cat("Number of cores:", input$bgb_num_cores %||% 1, "\n")
      cat("Optimizer:", input$bgb_optimizer %||% "GenSA", "\n")
      cat("Include null range:", input$bgb_include_null_range %||% FALSE, "\n")
      
      cat("\n[OPTIONS]\n")
      cat("Warm-start d/e from nested model:", input$bgb_use_nested_starts %||% TRUE, "\n")
      cat("Warm-start x/w/n from nested model:", input$bgb_use_nested_starts_xwn %||% FALSE, "\n")
      cat("Use distance matrix (x):", input$use_distance_matrix %||% FALSE, "\n")
      cat("Use dispersal multiplier:", input$use_dispersal_multiplier %||% FALSE, "\n")
      cat("Use time slices:", input$use_time_slices %||% FALSE, "\n")
    }
  )
  })

  observeEvent(input$run_analysis, {
    bgb_analysis_status("Running BioGeoBEARS models...")

    tryCatch({
      if (!requireNamespace("BioGeoBEARS", quietly = TRUE)) {
        stop(
          paste(
            "Package 'BioGeoBEARS' is not installed in this R environment.",
            "Install in the SAME R session used by Shiny with:",
            "install.packages('devtools', repos='https://cloud.r-project.org')",
            "devtools::install_github('nmatzke/BioGeoBEARS', INSTALL_opts='--byte-compile', upgrade='never')",
            sep = "\n"
          )
        )
      }

      models_selected <- input$bgb_models
      if (is.null(models_selected) || length(models_selected) == 0) {
        stop("Select at least one BioGeoBEARS model.")
      }

      model_priority <- c("DEC", "DIVALIKE", "BAYAREALIKE", "DECJ", "DIVALIKEJ", "BAYAREALIKEJ")
      models_selected <- c(intersect(model_priority, models_selected), setdiff(models_selected, model_priority))

      geog_file <- tempfile(fileext = ".data")
      if ((input$bgb_geog_source %||% "current") == "upload") {
        if (is.null(input$bgb_geog_file)) stop("Please upload a BioGeoBEARS .data file.")
        file.copy(input$bgb_geog_file$datapath, geog_file, overwrite = TRUE)
      } else {
        write_geog_from_current_matrix(geog_file)
      }

      tree_file <- tempfile(fileext = ".newick")
      if ((input$bgb_tree_source %||% "step1") == "upload") {
        if (is.null(input$bgb_tree_file)) stop("Please upload a Newick tree file.")
        file.copy(input$bgb_tree_file$datapath, tree_file, overwrite = TRUE)
      } else {
        if (is.null(data_store$tree)) stop("No tree loaded in Step 1.")
        ape::write.tree(data_store$tree, file = tree_file)
      }

      taxa_sync <- harmonize_tree_and_geog_files(tree_file = tree_file, geog_file = geog_file)
      if (isTRUE(taxa_sync$changed)) {
        sync_msg <- paste0(
          "Auto-harmonized tree and geography taxa (kept ", taxa_sync$kept_n,
          "; tree-only removed: ", length(taxa_sync$missing_in_geog),
          "; geog-only removed: ", length(taxa_sync$missing_in_tree), ")."
        )
        bgb_analysis_status(paste("Running BioGeoBEARS models...", sync_msg))
      }

      ntaxa <- length(read_bgb_tree_safe(tree_file)$tip.label)
      observed_max_tipsize <- detect_max_tipsize_from_geog(geog_file)
      requested_max_range <- as.integer(input$bgb_max_range_size)
      effective_max_range <- max(requested_max_range, observed_max_tipsize)

      if (effective_max_range > requested_max_range) {
        bgb_analysis_status(
          paste0(
            "⚠️  WARNING: Max range size auto-adjusted!\n",
            "Requested: ", requested_max_range, " | Adjusted to: ", effective_max_range, "\n",
            "Reason: At least one species occupies ", observed_max_tipsize, " areas.\n",
            "Note: The maximum range size cannot be smaller than the largest observed range.\n\n",
            "Running BioGeoBEARS models..."
          )
        )
      }

      bgb_constraints <- prepare_bgb_constraints(geog_file)
      previous_model_raw <- bgb_model_results_raw()

      run_config <- list(
        timestamp = Sys.time(),
        geog_source = input$bgb_geog_source %||% "current",
        tree_source = input$bgb_tree_source %||% "step1",
        selected_models = models_selected,
        max_range_size = effective_max_range,
        max_range_size_requested = requested_max_range,
        max_tipsize_observed = observed_max_tipsize,
        min_branchlength = input$bgb_min_branchlength,
        include_null_range = isTRUE(input$bgb_include_null_range),
        optimizer = input$bgb_optimizer,
        num_cores = input$bgb_num_cores,
        use_time_slices = isTRUE(input$use_time_slices),
        use_distance_matrix = isTRUE(input$use_distance_matrix),
        use_dispersal_multiplier = isTRUE(input$use_dispersal_multiplier),
        warmstart_de = isTRUE(input$bgb_use_nested_starts),
        warmstart_xwn = isTRUE(input$bgb_use_nested_starts_xwn),
        time_periods = data_store$time_periods,
        constraints_notes = bgb_constraints$notes,
        taxa_sync = taxa_sync,
        uploaded_files = list(
          distance = summarize_upload_file(input$distance_matrix_file),
          env_distance = summarize_upload_file(input$env_distance_matrix_file),
          dispersal = summarize_upload_file(input$dispersal_multipliers_file),
          areas_allowed = summarize_upload_file(input$areas_allowed_file),
          areas_adjacency = summarize_upload_file(input$areas_adjacency_file),
          time_periods = if (is.null(input$time_periods_file)) NA_character_ else input$time_periods_file$name
        )
      )

      model_rows <- list()
      model_raw <- list()
      plot_data_acc <- list(tr = NULL, tipranges = NULL)
      messages <- c()
      failed_models <- list()

      for (m in models_selected) {
        run_obj <- make_bgb_run_object(trfn = tree_file, geogfn = geog_file, constraints = bgb_constraints)
        run_obj$max_range_size <- effective_max_range
        run_obj <- configure_bgb_model(run_obj, m)

        warm_note <- NULL
        if (isTRUE(input$bgb_use_nested_starts)) {
          base_model <- get_nested_base_model(m)
          if (!is.null(base_model)) {
            nested_result <- model_raw[[base_model]]
            if (is.null(nested_result) && !is.null(previous_model_raw) && length(previous_model_raw) > 0) {
              nested_result <- previous_model_raw[[base_model]]
            }
            warm_applied <- apply_nested_warm_start(
              run_obj = run_obj,
              model_code = m,
              nested_result = nested_result,
              include_extra = isTRUE(input$bgb_use_nested_starts_xwn)
            )
            run_obj <- warm_applied$run_obj
            warm_note <- warm_applied$note
          }
        }

        run_obj <- BioGeoBEARS::readfiles_BioGeoBEARS_run(run_obj)
        if (is.character(run_obj$timesfn)) {
          run_obj <- BioGeoBEARS::section_the_tree(inputs = run_obj, make_master_table = TRUE, plot_pieces = FALSE)
        }

        run_plot_data <- extract_plot_data_from_run_obj(run_obj)
        if (is.null(plot_data_acc$tr) && !is.null(run_plot_data$tr)) {
          plot_data_acc$tr <- run_plot_data$tr
        }
        if (is.null(plot_data_acc$tipranges) && !is.null(run_plot_data$tipranges)) {
          plot_data_acc$tipranges <- run_plot_data$tipranges
        }

        model_fit <- tryCatch({
          BioGeoBEARS::check_BioGeoBEARS_run(run_obj)
          BioGeoBEARS::bears_optim_run(run_obj)
        }, error = function(e) {
          failed_models[[m]] <<- conditionMessage(e)
          NULL
        })

        used_fallback_optimizer <- FALSE
        fit_diag <- if (!is.null(model_fit)) extract_optimizer_diagnostics(model_fit) else list(convergence = NA_integer_, message = NA_character_)
        needs_fallback <- is.null(model_fit) || (!is.na(fit_diag$convergence) && fit_diag$convergence != 0)

        if (needs_fallback) {
          fallback_run_obj <- make_bgb_run_object(trfn = tree_file, geogfn = geog_file, constraints = bgb_constraints)
          fallback_run_obj$max_range_size <- effective_max_range
          fallback_run_obj <- configure_bgb_model(fallback_run_obj, m)
          fallback_run_obj <- BioGeoBEARS::readfiles_BioGeoBEARS_run(fallback_run_obj)
          if (is.character(fallback_run_obj$timesfn)) {
            fallback_run_obj <- BioGeoBEARS::section_the_tree(inputs = fallback_run_obj, make_master_table = TRUE, plot_pieces = FALSE)
          }

          fallback_plot_data <- extract_plot_data_from_run_obj(fallback_run_obj)
          if (is.null(plot_data_acc$tr) && !is.null(fallback_plot_data$tr)) {
            plot_data_acc$tr <- fallback_plot_data$tr
          }
          if (is.null(plot_data_acc$tipranges) && !is.null(fallback_plot_data$tipranges)) {
            plot_data_acc$tipranges <- fallback_plot_data$tipranges
          }

          fallback_run_obj$use_optimx <- !isTRUE(run_obj$use_optimx)

          fallback_fit <- tryCatch({
            BioGeoBEARS::check_BioGeoBEARS_run(fallback_run_obj)
            BioGeoBEARS::bears_optim_run(fallback_run_obj)
          }, error = function(e2) {
            first_msg <- failed_models[[m]] %||% "primary optimizer failed"
            failed_models[[m]] <<- paste0(first_msg, " | fallback optimizer failed: ", conditionMessage(e2))
            NULL
          })

          if (!is.null(fallback_fit)) {
            fallback_diag <- extract_optimizer_diagnostics(fallback_fit)
            prefer_fallback <- is.null(model_fit) ||
              (is.na(fit_diag$convergence) || fit_diag$convergence != 0) ||
              (!is.na(fallback_diag$convergence) && fallback_diag$convergence == 0)

            if (prefer_fallback) {
              model_fit <- fallback_fit
              fit_diag <- fallback_diag
              used_fallback_optimizer <- TRUE
            }
          }
        }

        if (is.null(model_fit)) {
          messages <- c(messages, paste0("- ", m, " failed"))
          next
        }

        lnL <- as.numeric(model_fit$total_loglikelihood)
        k <- sum(model_fit$output@params_table$type == "free")
        aic <- 2 * k - 2 * lnL
        aicc <- if ((ntaxa - k - 1) > 0) aic + (2 * k * (k + 1)) / (ntaxa - k - 1) else NA_real_

        row <- data.frame(
          Model = m,
          LnL = lnL,
          nPar = k,
          AIC = aic,
          AICc = aicc,
          d = as.numeric(model_fit$output@params_table["d", "est"]),
          e = as.numeric(model_fit$output@params_table["e", "est"]),
          j = as.numeric(model_fit$output@params_table["j", "est"]),
          Convergence = fit_diag$convergence,
          Optimizer_message = ifelse(is.na(fit_diag$message), "", fit_diag$message),
          stringsAsFactors = FALSE
        )

        model_rows[[m]] <- row
        model_raw[[m]] <- model_fit
        msg_suffix <- if (used_fallback_optimizer) " [fallback optimizer]" else ""
        warm_suffix <- if (!is.null(warm_note)) paste0(" [", warm_note, "]") else ""
        conv_suffix <- if (!is.na(fit_diag$convergence) && fit_diag$convergence != 0) {
          paste0(" [optimizer convergence code ", fit_diag$convergence, "]")
        } else {
          ""
        }
        messages <- c(messages, paste0("- ", m, " completed (LnL=", round(lnL, 3), ")", msg_suffix, warm_suffix, conv_suffix))
      }

      if (length(model_rows) == 0) {
        fail_lines <- vapply(names(failed_models), function(mm) {
          paste0("- ", mm, ": ", failed_models[[mm]])
        }, FUN.VALUE = character(1), USE.NAMES = FALSE)
        stop(paste(c("All selected BioGeoBEARS models failed.", fail_lines), collapse = "\n"))
      }

      results_df <- do.call(rbind, model_rows)
      results_df <- results_df[order(results_df$AICc, na.last = TRUE), , drop = FALSE]
      best_aicc <- suppressWarnings(min(results_df$AICc, na.rm = TRUE))
      if (is.finite(best_aicc)) {
        results_df$DeltaAICc <- results_df$AICc - best_aicc
        rel_like <- exp(-0.5 * results_df$DeltaAICc)
        denom <- sum(rel_like, na.rm = TRUE)
        results_df$AICcWt <- if (is.finite(denom) && denom > 0) rel_like / denom else NA_real_
      } else {
        results_df$DeltaAICc <- NA_real_
        results_df$AICcWt <- NA_real_
      }

      bgb_model_results_table(results_df)
      bgb_model_results_raw(model_raw)
      last_inputs_obj <- list(
        trfn = tree_file,
        geogfn = geog_file,
        include_null_range = isTRUE(input$bgb_include_null_range),
        extrap_method = data_store$extrap_method,
        tr = plot_data_acc$tr,
        tipranges = plot_data_acc$tipranges
      )
      bgb_last_inputs(last_inputs_obj)
      file_plot_data <- build_bgb_plot_data_cache(last_inputs_obj)
      bgb_last_plot_data(list(
        tr = plot_data_acc$tr %||% file_plot_data$tr,
        tipranges = plot_data_acc$tipranges %||% file_plot_data$tipranges
      ))
      run_config$model_comparison <- results_df
      bgb_last_run_config(run_config)
      if (!is.null(bgb_constraints$notes) && length(bgb_constraints$notes) > 0) {
        messages <- c(messages, paste0("Constraints: ", paste(bgb_constraints$notes, collapse = "; ")))
      }
      fail_lines <- character(0)
      if (length(failed_models) > 0) {
        fail_lines <- vapply(names(failed_models), function(mm) {
          paste0("- ", mm, ": ", failed_models[[mm]])
        }, FUN.VALUE = character(1), USE.NAMES = FALSE)
      }
      status_header <- if (length(failed_models) > 0) {
        "BioGeoBEARS completed with partial failures."
      } else {
        "BioGeoBEARS completed."
      }
      bgb_analysis_status(paste(c(status_header, messages, fail_lines), collapse = "\n"))
    }, error = function(e) {
      bgb_analysis_status(paste0("BioGeoBEARS run failed: ", e$message))
      bgb_model_results_table(NULL)
      bgb_model_results_raw(list())
      bgb_last_inputs(NULL)
      bgb_last_plot_data(NULL)
      bgb_last_run_config(NULL)
    })
  })

  output$analysis_status <- renderText({
    bgb_analysis_status()
  })

  output$model_comparison_table <- DT::renderDataTable({
    res <- bgb_model_results_table()
    if (is.null(res)) return(NULL)
    DT::datatable(res, options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE)
  })

  output$download_model_comparison <- downloadHandler(
    filename = function() {
      paste0("biogeobears_model_comparison_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      res <- bgb_model_results_table()
      if (is.null(res) || nrow(res) == 0) {
        write.csv(data.frame(message = "No model-comparison results available. Run BioGeoBEARS first."), file, row.names = FALSE)
        return(invisible(NULL))
      }
      write.csv(res, file, row.names = FALSE)
    }
  )

  output$download_bgb_models_rdata <- downloadHandler(
    filename = function() {
      paste0("biogeobears_fitted_models_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".RData")
    },
    content = function(file) {
      model_results <- bgb_model_results_raw()
      model_comparison <- bgb_model_results_table()
      bgb_inputs <- bgb_last_inputs()

      if (is.null(model_results) || length(model_results) == 0) {
        tmp_msg <- data.frame(message = "No fitted BioGeoBEARS models available. Run analysis first.", stringsAsFactors = FALSE)
        save(tmp_msg, file = file)
        return(invisible(NULL))
      }

      export_timestamp <- Sys.time()
      area_code_mapping <- area_code_mapping_snapshot()

      save(
        model_results,
        model_comparison,
        bgb_inputs,
        area_code_mapping,
        export_timestamp,
        file = file
      )
    }
  )

  output$download_bgb_run_report <- downloadHandler(
    filename = function() {
      paste0("biogeobears_run_config_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt")
    },
    content = function(file) {
      cfg <- bgb_last_run_config()
      if (is.null(cfg)) {
        writeLines("No BioGeoBEARS run configuration available. Run analysis first.", con = file)
        return(invisible(NULL))
      }

      lines <- c(
        "BioGeoBEARS Run Configuration Report",
        paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
        paste0("Run timestamp: ", format(cfg$timestamp, "%Y-%m-%d %H:%M:%S")),
        "",
        "[Inputs]",
        paste0("Geography source: ", cfg$geog_source),
        paste0("Tree source: ", cfg$tree_source),
        paste0("Models: ", paste(cfg$selected_models, collapse = ", ")),
        paste0("Max range size: ", cfg$max_range_size),
        paste0("Min branch length: ", cfg$min_branchlength),
        paste0("Include null range: ", cfg$include_null_range),
        paste0("Optimizer: ", cfg$optimizer),
        paste0("Cores: ", cfg$num_cores),
        "",
        "[Options]",
        paste0("Use time slices: ", cfg$use_time_slices),
        paste0("Use distance matrix (x): ", cfg$use_distance_matrix),
        paste0("Use dispersal multiplier (w): ", cfg$use_dispersal_multiplier),
        paste0("Warm-start d/e: ", cfg$warmstart_de),
        paste0("Warm-start x/w/n: ", cfg$warmstart_xwn),
        ""
      )

      if (!is.null(cfg$taxa_sync)) {
        lines <- c(
          lines,
          "[Taxa harmonization]",
          paste0("Auto-harmonized: ", isTRUE(cfg$taxa_sync$changed)),
          paste0("Kept taxa: ", cfg$taxa_sync$kept_n %||% NA_integer_),
          paste0("Tree-only removed: ", length(cfg$taxa_sync$missing_in_geog %||% character(0))),
          paste0("Geog-only removed: ", length(cfg$taxa_sync$missing_in_tree %||% character(0))),
          ""
        )
      }

      if (!is.null(cfg$time_periods) && length(cfg$time_periods) > 0) {
        lines <- c(lines, "[Time periods]", paste(cfg$time_periods, collapse = ", "), "")
      }

      if (!is.null(cfg$constraints_notes) && length(cfg$constraints_notes) > 0) {
        lines <- c(lines, "[Applied constraints]", paste0("- ", cfg$constraints_notes), "")
      }

      uf <- cfg$uploaded_files
      lines <- c(
        lines,
        "[Uploaded files]",
        paste0("Distance: ", uf$distance$name %||% "NA", " | blocks=", uf$distance$blocks %||% NA_integer_, " | END=", uf$distance$has_end %||% FALSE),
        paste0("Env distance: ", uf$env_distance$name %||% "NA", " | blocks=", uf$env_distance$blocks %||% NA_integer_, " | END=", uf$env_distance$has_end %||% FALSE),
        paste0("Dispersal: ", uf$dispersal$name %||% "NA", " | blocks=", uf$dispersal$blocks %||% NA_integer_, " | END=", uf$dispersal$has_end %||% FALSE),
        paste0("Areas allowed: ", uf$areas_allowed$name %||% "NA", " | blocks=", uf$areas_allowed$blocks %||% NA_integer_, " | END=", uf$areas_allowed$has_end %||% FALSE),
        paste0("Areas adjacency: ", uf$areas_adjacency$name %||% "NA", " | blocks=", uf$areas_adjacency$blocks %||% NA_integer_, " | END=", uf$areas_adjacency$has_end %||% FALSE),
        paste0("Time periods: ", uf$time_periods %||% "NA"),
        ""
      )

      if (!is.null(cfg$model_comparison) && nrow(cfg$model_comparison) > 0) {
        lines <- c(lines, "[Model comparison]", utils::capture.output(print(cfg$model_comparison, row.names = FALSE)))
      }

      writeLines(lines, con = file)
    }
  )

  observe({
    res <- bgb_model_results_table()
    choices <- if (!is.null(res) && nrow(res) > 0) res$Model else c("DEC", "DECJ")
    updateSelectInput(session, "lrt_model1", choices = choices, selected = choices[1])
    updateSelectInput(session, "lrt_model2", choices = choices, selected = choices[min(2, length(choices))])
    viz_choices <- if (!is.null(res) && nrow(res) > 0) res$Model else c("(Run BioGeoBEARS first)" = "")
    viz_selected <- if (!is.null(res) && nrow(res) > 0) res$Model[1] else ""
    updateSelectInput(session, "bgb_visual_model", choices = viz_choices, selected = viz_selected)
    updateSelectInput(session, "bgb_visual_model_ancestral", choices = viz_choices, selected = viz_selected)
  })

  output$ancestral_ranges_plot <- renderPlot({
    req(nzchar(input$bgb_visual_model))
    raw <- bgb_model_results_raw()
    inputs <- bgb_last_inputs() %||% list()
    req(!is.null(raw), !is.null(raw[[input$bgb_visual_model]]))
    bgb_plot_error_text(NULL)
    bgb_plot_diag_text(NULL)

    res_obj <- raw[[input$bgb_visual_model]]

    tryCatch({
      plot_data <- bgb_last_plot_data()
      plot_call <- function() {
        plot_bgb_results_safe(
          res_obj = res_obj,
          model_name = input$bgb_visual_model,
          inputs = inputs,
          plot_data = plot_data,
          plotwhat = "text",
          title_suffix = "Ancestral ranges",
          label_offset_override = input$ancestral_ranges_label_offset,
          tipcex_override = input$ancestral_ranges_tip_cex_app,
          statecex_override = input$ancestral_ranges_state_cex_app
        )
      }
      if (isTRUE(should_use_bgb_replay(inputs))) {
        draw_bgb_plot_with_replay(plot_call)
      } else {
        plot_call()
      }
    }, error = function(e) {
      bgb_plot_error_text(conditionMessage(e))
      bgb_plot_diag_text(NULL)
      plot.new()
      title(main = paste0("Could not plot ancestral ranges (", input$bgb_visual_model, ")"))
      text(0.5, 0.5, labels = conditionMessage(e), cex = 0.9)
    })
  })

  output$range_uncertainty_plot <- renderPlot({
    req(nzchar(input$bgb_visual_model))
    raw <- bgb_model_results_raw()
    inputs <- bgb_last_inputs() %||% list()
    req(!is.null(raw), !is.null(raw[[input$bgb_visual_model]]))
    bgb_pie_error_text(NULL)

    res_obj <- raw[[input$bgb_visual_model]]

    tryCatch({
      plot_data <- bgb_last_plot_data()
      plot_call <- function() {
        plot_bgb_results_safe(
          res_obj = res_obj,
          model_name = input$bgb_visual_model,
          inputs = inputs,
          plot_data = plot_data,
          plotwhat = "pie",
          title_suffix = "Range uncertainty",
          label_offset_override = input$range_uncertainty_label_offset,
          tipcex_override = input$range_uncertainty_tip_cex_app,
          statecex_override = input$range_uncertainty_state_cex_app
        )
      }
      if (isTRUE(should_use_bgb_replay(inputs))) {
        draw_bgb_plot_with_replay(plot_call)
      } else {
        plot_call()
      }
    }, error = function(e) {
      bgb_pie_error_text(conditionMessage(e))
      plot.new()
      title(main = paste0("Could not plot uncertainty pies (", input$bgb_visual_model, ")"))
      text(0.5, 0.5, labels = conditionMessage(e), cex = 0.9)
    })
  })

  output$ancestral_ranges_status <- renderText({
    if (!nzchar(input$bgb_visual_model %||% "")) {
      return("Run BioGeoBEARS in Step 11 and select a model to visualize ancestral ranges.")
    }
    res <- bgb_model_results_table()
    warn <- ""
    if (!is.null(res) && "Convergence" %in% names(res)) {
      idx <- which(res$Model == input$bgb_visual_model)[1]
      if (!is.na(idx) && !is.na(res$Convergence[idx]) && res$Convergence[idx] != 0) {
        warn <- paste0(" (warning: optimizer convergence code ", res$Convergence[idx], ")")
      }
    }
    err <- bgb_plot_error_text()
    diag_txt <- bgb_plot_diag_text()
    if (!is.null(err) && nzchar(err)) {
      return(paste0("Ancestral ranges plot error: ", err))
    }
    base_txt <- paste0("Displaying ancestral ranges for model: ", input$bgb_visual_model, warn)
    if (!is.null(diag_txt) && nzchar(diag_txt)) {
      paste0(base_txt, " | ", diag_txt)
    } else {
      base_txt
    }
  })

  output$range_uncertainty_status <- renderText({
    if (!nzchar(input$bgb_visual_model %||% "")) {
      return("Run BioGeoBEARS in Step 11 and select a model to visualize uncertainty pies.")
    }
    err <- bgb_pie_error_text()
    if (!is.null(err) && nzchar(err)) {
      return(paste0("Range uncertainty plot error: ", err))
    }
    paste0("Displaying range uncertainty (pie charts) for model: ", input$bgb_visual_model)
  })

  output$download_bgb_ancestral_pdf <- downloadHandler(
    filename = function() {
      mdl <- input$bgb_visual_model %||% "model"
      mdl <- gsub("[^A-Za-z0-9_]+", "_", mdl)
      paste0("BioGeoBEARS_ancestral_", mdl, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf")
    },
    content = function(file) {
      raw <- bgb_model_results_raw()
      inputs <- bgb_last_inputs() %||% list()
      plot_data <- bgb_last_plot_data()
      model_name <- input$bgb_visual_model %||% ""

      grDevices::pdf(file = file, width = 12, height = 8)
      on.exit(grDevices::dev.off(), add = TRUE)

      if (!nzchar(model_name) || is.null(raw) || is.null(raw[[model_name]])) {
        plot.new()
        text(0.5, 0.6, "No BioGeoBEARS model available for export", cex = 1.2)
        text(0.5, 0.5, "Run Step 11 and select a model in Step 7.", cex = 1)
        return(invisible(NULL))
      }

      res_obj <- raw[[model_name]]
      plot_bgb_results_safe(
        res_obj = res_obj,
        model_name = model_name,
        inputs = inputs,
        plot_data = plot_data,
        plotwhat = "text",
        title_suffix = "Ancestral ranges",
        label_offset_override = input$ancestral_ranges_label_offset
      )

      plot.new()
      plot_bgb_results_safe(
        res_obj = res_obj,
        model_name = model_name,
        inputs = inputs,
        plot_data = plot_data,
        plotwhat = "pie",
        title_suffix = "Range uncertainty",
        label_offset_override = input$range_uncertainty_label_offset,
        tipcex_override = input$range_uncertainty_tip_cex_app,
        statecex_override = input$range_uncertainty_state_cex_app
      )
    }
  )

  output$model_comparison_plot <- plotly::renderPlotly({
    res <- bgb_model_results_table()
    req(!is.null(res), nrow(res) > 0)

    plotly::plot_ly(
      data = res,
      x = ~Model,
      y = ~AICc,
      type = "bar",
      hovertemplate = "Model: %{x}<br>AICc: %{y:.3f}<extra></extra>",
      marker = list(color = "#2C7FB8")
    ) %>%
      plotly::layout(title = "Model Comparison (AICc)", xaxis = list(title = "Model"), yaxis = list(title = "AICc"))
  })

  output$lrt_results <- renderPrint({
    req(input$run_lrt)
    res <- bgb_model_results_table()
    if (is.null(res) || nrow(res) == 0) {
      cat("No model results available. Run BioGeoBEARS first.\n")
      return(invisible(NULL))
    }

    m1 <- input$lrt_model1
    m2 <- input$lrt_model2
    r1 <- res[res$Model == m1, , drop = FALSE]
    r2 <- res[res$Model == m2, , drop = FALSE]

    if (nrow(r1) == 0 || nrow(r2) == 0) {
      cat("Selected model(s) not found in current results.\n")
      return(invisible(NULL))
    }

    base <- if (r1$nPar <= r2$nPar) r1 else r2
    full <- if (r1$nPar <= r2$nPar) r2 else r1
    df <- full$nPar - base$nPar
    if (df <= 0) {
      cat("LRT requires nested models with different number of parameters.\n")
      return(invisible(NULL))
    }

    LR <- 2 * (full$LnL - base$LnL)
    pval <- stats::pchisq(LR, df = df, lower.tail = FALSE)

    cat("LRT Results:\n")
    cat("Base model:", base$Model, "(k=", base$nPar, ")\n", sep = "")
    cat("Full model:", full$Model, "(k=", full$nPar, ")\n", sep = "")
    cat("LR statistic:", round(LR, 4), "\n")
    cat("df:", df, "\n")
    cat("p-value:", signif(pval, 4), "\n")
  })
  

  # ===== MATRIX LOADING HANDLERS =====
  
  # Helper function to parse TNT format
  parse_tnt_matrix <- function(file_path) {
    lines <- readLines(file_path)
    header <- lines[1]
    header_parts <- strsplit(header, "\\s+")[[1]]
    n_taxa <- as.numeric(header_parts[1])
    n_chars <- as.numeric(header_parts[2])
    
    data_lines <- lines[2:(n_taxa + 1)]
    taxa_names <- character(n_taxa)
    matrix_data <- matrix(nrow = n_taxa, ncol = n_chars)
    
    for (i in seq_along(data_lines)) {
      parts <- strsplit(data_lines[i], "\\s+")[[1]]
      taxa_names[i] <- parts[1]
      matrix_data[i, ] <- as.numeric(strsplit(parts[2], "")[[1]])
    }
    
    rownames(matrix_data) <- taxa_names
    colnames(matrix_data) <- paste0("Char", 1:n_chars)
    
    return(list(matrix = matrix_data, n_taxa = n_taxa, n_chars = n_chars))
  }

  load_named_square_matrix <- function(file_info, matrix_label = "Matrix", require_binary = FALSE, require_positive_offdiag = FALSE) {
    if (is.null(file_info)) {
      stop("Please select a file")
    }

    split_tokens <- function(line) {
      x <- trimws(gsub("\\r", "", line))
      if (!nzchar(x)) {
        return(character(0))
      }
      if (grepl("\t", x)) {
        tok <- strsplit(x, "\t", fixed = TRUE)[[1]]
      } else if (grepl(",", x, fixed = TRUE)) {
        tok <- strsplit(x, ",", fixed = TRUE)[[1]]
      } else {
        tok <- strsplit(x, "\\s+")[[1]]
      }
      tok <- trimws(tok)
      tok[nzchar(tok)]
    }

    raw_lines <- readLines(file_info$datapath, warn = FALSE)
    clean_lines <- trimws(gsub("\\r", "", raw_lines))
    clean_lines <- clean_lines[nzchar(clean_lines)]
    clean_lines <- clean_lines[toupper(clean_lines) != "END"]

    if (length(clean_lines) < 2) {
      stop(paste0(matrix_label, " file is empty or incomplete."))
    }

    header_tokens <- split_tokens(clean_lines[1])
    n_areas <- length(header_tokens)
    if (n_areas < 2) {
      stop(paste0(matrix_label, " header must contain at least 2 area names."))
    }

    rows_numeric <- list()
    for (i in seq_along(clean_lines[-1])) {
      line_idx <- i + 1
      tok <- split_tokens(clean_lines[line_idx])
      if (length(tok) == 0) {
        next
      }

      if (length(tok) == (n_areas + 1)) {
        first_num <- suppressWarnings(as.numeric(tok[1]))
        if (is.na(first_num)) {
          tok <- tok[-1]
        }
      }

      if (length(tok) != n_areas) {
        next
      }

      nums <- suppressWarnings(as.numeric(tok))
      if (any(is.na(nums))) {
        next
      }

      rows_numeric[[length(rows_numeric) + 1]] <- nums
      if (length(rows_numeric) == n_areas) {
        break
      }
    }

    if (length(rows_numeric) != n_areas) {
      stop(
        paste0(
          matrix_label,
          " could not be parsed as a square matrix. Expected ",
          n_areas,
          " numeric rows matching the header."
        )
      )
    }

    mat <- do.call(rbind, rows_numeric)
    rownames(mat) <- header_tokens
    colnames(mat) <- header_tokens

    if (nrow(mat) != ncol(mat)) {
      stop(paste0(matrix_label, " must be square (same number of rows and columns)."))
    }
    if (any(!is.finite(mat), na.rm = TRUE)) {
      stop(paste0(matrix_label, " contains non-finite values."))
    }

    if (require_binary && !all(mat %in% c(0, 1, NA))) {
      stop(paste0(matrix_label, " should contain only 0 and 1 values."))
    }

    if (require_positive_offdiag) {
      tmp <- mat
      diag(tmp) <- NA_real_
      if (any(tmp <= 0, na.rm = TRUE)) {
        stop(paste0(matrix_label, " requires off-diagonal values > 0."))
      }
    }

    mat
  }
  
  load_distance_matrix_handler <- function(file_info) {
    tryCatch({
      if (is.null(file_info)) {
        output$distance_matrix_status <- renderPrint({
          cat("Please select a file\n")
        })
      } else {
        matrix_data <- load_named_square_matrix(
          file_info = file_info,
          matrix_label = "Distance matrix",
          require_binary = FALSE,
          require_positive_offdiag = TRUE
        )
        data_store$distance_matrix <- matrix_data
        
        output$distance_matrix_status <- renderPrint({
          cat("✓ Distance matrix loaded!\n")
          cat("Dimensions:", nrow(matrix_data), "x", ncol(matrix_data), "\n")
          cat("Areas:", paste(rownames(matrix_data), collapse = ", "), "\n")
        })
      }
    }, error = function(e) {
      output$distance_matrix_status <- renderPrint({
        cat("Error loading matrix:\n", e$message, "\n")
      })
    })
  }

  # Load distance matrix
  observeEvent(input$load_distance_matrix, {
    load_distance_matrix_handler(input$distance_matrix_file)
  })

  observeEvent(input$distance_matrix_file, {
    load_distance_matrix_handler(input$distance_matrix_file)
  })

  load_env_distance_matrix_handler <- function(file_info) {
    tryCatch({
      if (is.null(file_info)) {
        output$env_distance_matrix_status <- renderPrint({
          cat("Please select a file\n")
        })
      } else {
        matrix_data <- load_named_square_matrix(
          file_info = file_info,
          matrix_label = "Environmental distance matrix",
          require_binary = FALSE,
          require_positive_offdiag = TRUE
        )
        data_store$env_distance_matrix <- matrix_data

        output$env_distance_matrix_status <- renderPrint({
          cat("✓ Environmental distance matrix loaded!\n")
          cat("Dimensions:", nrow(matrix_data), "x", ncol(matrix_data), "\n")
          cat("Areas:", paste(rownames(matrix_data), collapse = ", "), "\n")
        })
      }
    }, error = function(e) {
      output$env_distance_matrix_status <- renderPrint({
        cat("Error loading matrix:\n", e$message, "\n")
      })
    })
  }

  # Load environmental distance matrix
  observeEvent(input$load_env_distance_matrix, {
    load_env_distance_matrix_handler(input$env_distance_matrix_file)
  })

  observeEvent(input$env_distance_matrix_file, {
    load_env_distance_matrix_handler(input$env_distance_matrix_file)
  })
  
  load_dispersal_multipliers_handler <- function(file_info) {
    tryCatch({
      if (is.null(file_info)) {
        output$dispersal_multipliers_status <- renderPrint({
          cat("Please select a file\n")
        })
      } else {
        matrix_data <- load_named_square_matrix(
          file_info = file_info,
          matrix_label = "Dispersal multipliers matrix",
          require_binary = TRUE,
          require_positive_offdiag = FALSE
        )
        
        data_store$dispersal_multipliers <- matrix_data
        
        output$dispersal_multipliers_status <- renderPrint({
          cat("✓ Dispersal multipliers loaded!\n")
          cat("Dimensions:", nrow(matrix_data), "x", ncol(matrix_data), "\n")
          cat("Areas:", paste(rownames(matrix_data), collapse = ", "), "\n")
        })
      }
    }, error = function(e) {
      output$dispersal_multipliers_status <- renderPrint({
        cat("Error loading matrix:\n", e$message, "\n")
      })
    })
  }

  # Load dispersal multipliers
  observeEvent(input$load_dispersal_multipliers, {
    load_dispersal_multipliers_handler(input$dispersal_multipliers_file)
  })

  observeEvent(input$dispersal_multipliers_file, {
    load_dispersal_multipliers_handler(input$dispersal_multipliers_file)
  })

  load_areas_allowed_handler <- function(file_info) {
    tryCatch({
      if (is.null(file_info)) {
        output$areas_allowed_status <- renderPrint({
          cat("Please select a file\n")
        })
      } else {
        matrix_data <- load_named_square_matrix(
          file_info = file_info,
          matrix_label = "Areas-allowed matrix",
          require_binary = TRUE,
          require_positive_offdiag = FALSE
        )
        data_store$areas_allowed_matrix <- matrix_data

        output$areas_allowed_status <- renderPrint({
          cat("✓ Areas-allowed matrix loaded!\n")
          cat("Dimensions:", nrow(matrix_data), "x", ncol(matrix_data), "\n")
          cat("Areas:", paste(rownames(matrix_data), collapse = ", "), "\n")
        })
      }
    }, error = function(e) {
      output$areas_allowed_status <- renderPrint({
        cat("Error loading matrix:\n", e$message, "\n")
      })
    })
  }

  # Load areas-allowed matrix
  observeEvent(input$load_areas_allowed, {
    load_areas_allowed_handler(input$areas_allowed_file)
  })

  observeEvent(input$areas_allowed_file, {
    load_areas_allowed_handler(input$areas_allowed_file)
  })

  load_areas_adjacency_handler <- function(file_info) {
    tryCatch({
      if (is.null(file_info)) {
        output$areas_adjacency_status <- renderPrint({
          cat("Please select a file\n")
        })
      } else {
        matrix_data <- load_named_square_matrix(
          file_info = file_info,
          matrix_label = "Areas-adjacency matrix",
          require_binary = TRUE,
          require_positive_offdiag = FALSE
        )
        data_store$areas_adjacency_matrix <- matrix_data

        output$areas_adjacency_status <- renderPrint({
          cat("✓ Areas-adjacency matrix loaded!\n")
          cat("Dimensions:", nrow(matrix_data), "x", ncol(matrix_data), "\n")
          cat("Areas:", paste(rownames(matrix_data), collapse = ", "), "\n")
        })
      }
    }, error = function(e) {
      output$areas_adjacency_status <- renderPrint({
        cat("Error loading matrix:\n", e$message, "\n")
      })
    })
  }

  # Load areas-adjacency matrix
  observeEvent(input$load_areas_adjacency, {
    load_areas_adjacency_handler(input$areas_adjacency_file)
  })

  observeEvent(input$areas_adjacency_file, {
    load_areas_adjacency_handler(input$areas_adjacency_file)
  })
  
  # Load traits matrix (TNT format)
  observeEvent(input$load_traits_matrix, {
    tryCatch({
      if (is.null(input$traits_matrix_file)) {
        output$traits_matrix_status <- renderPrint({
          cat("Please select a file\n")
        })
      } else {
        tnt_data <- parse_tnt_matrix(input$traits_matrix_file$datapath)
        data_store$traits_matrix <- tnt_data$matrix
        
        output$traits_matrix_status <- renderPrint({
          cat("✓ Traits matrix loaded!\n")
          cat("Taxa:", tnt_data$n_taxa, "\n")
          cat("Characters:", tnt_data$n_chars, "\n")
          cat("Species:", paste(rownames(tnt_data$matrix)[1:min(5, nrow(tnt_data$matrix))], collapse = ", "))
          if (tnt_data$n_taxa > 5) cat(", ...")
          cat("\n")
        })
      }
    }, error = function(e) {
      output$traits_matrix_status <- renderPrint({
        cat("Error loading matrix:\n", e$message, "\n")
      })
    })
  })
  
  # Load constraint matrix (TNT format)
  observeEvent(input$load_constraint_matrix, {
    tryCatch({
      if (is.null(input$constraint_matrix_file)) {
        output$constraint_matrix_status <- renderPrint({
          cat("Please select a file\n")
        })
      } else {
        tnt_data <- parse_tnt_matrix(input$constraint_matrix_file$datapath)
        data_store$constraint_matrix <- tnt_data$matrix
        
        output$constraint_matrix_status <- renderPrint({
          cat("✓ Constraint matrix loaded!\n")
          cat("Taxa:", tnt_data$n_taxa, "\n")
          cat("Characters:", tnt_data$n_chars, "\n")
          cat("Species:", paste(rownames(tnt_data$matrix)[1:min(5, nrow(tnt_data$matrix))], collapse = ", "))
          if (tnt_data$n_taxa > 5) cat(", ...")
          cat("\n")
        })
      }
    }, error = function(e) {
      output$constraint_matrix_status <- renderPrint({
        cat("Error loading matrix:\n", e$message, "\n")
      })
    })
  })
  
  # Load time periods
  observeEvent(input$load_time_periods, {
    tryCatch({
      if (is.null(input$time_periods_file)) {
        output$time_periods_status <- renderPrint({
          cat("Please select a file\n")
        })
      } else {
        time_data <- as.numeric(readLines(input$time_periods_file$datapath))
        time_data <- time_data[!is.na(time_data)]
        time_data <- time_data[time_data > 0]
        if (length(time_data) == 0) {
          stop("Time periods file must contain positive values (> 0).")
        }
        data_store$time_periods <- sort(unique(time_data), decreasing = FALSE)
        
        output$time_periods_status <- renderPrint({
          cat("✓ Time periods loaded!\n")
          cat("Number of periods:", length(data_store$time_periods), "\n")
          cat("Range:", min(data_store$time_periods), "-", max(data_store$time_periods), "Ma\n")
          cat("Periods (Ma, youngest to oldest):", paste(data_store$time_periods, collapse = ", "), "\n")
        })
      }
    }, error = function(e) {
      output$time_periods_status <- renderPrint({
        cat("Error loading time periods:\n", e$message, "\n")
      })
    })
  })

  observeEvent(input$time_periods_file, {
    if (!is.null(input$time_periods_file)) {
      tryCatch({
        time_data <- as.numeric(readLines(input$time_periods_file$datapath))
        time_data <- time_data[!is.na(time_data)]
        time_data <- time_data[time_data > 0]
        if (length(time_data) == 0) {
          stop("Time periods file must contain positive values (> 0).")
        }
        data_store$time_periods <- sort(unique(time_data), decreasing = FALSE)
        output$time_periods_status <- renderPrint({
          cat("✓ Time periods loaded!\n")
          cat("Number of periods:", length(data_store$time_periods), "\n")
          cat("Range:", min(data_store$time_periods), "-", max(data_store$time_periods), "Ma\n")
          cat("Periods (Ma, youngest to oldest):", paste(data_store$time_periods, collapse = ", "), "\n")
        })
      }, error = function(e) {
        output$time_periods_status <- renderPrint({
          cat("Error loading time periods:\n", e$message, "\n")
        })
      })
    }
  })
  
  # Summary of loaded matrices
  output$matrices_summary <- renderPrint({
    cat("=== LOADED MATRICES SUMMARY ===\n\n")
    
    if (!is.null(data_store$distance_matrix)) {
      cat("✓ Distance Matrix:", nrow(data_store$distance_matrix), "x", ncol(data_store$distance_matrix), "\n")
    } else {
      cat("✗ Distance Matrix: Not loaded\n")
    }

    if (!is.null(data_store$env_distance_matrix)) {
      cat("✓ Environmental Distance Matrix:", nrow(data_store$env_distance_matrix), "x", ncol(data_store$env_distance_matrix), "\n")
    } else {
      cat("✗ Environmental Distance Matrix: Not loaded\n")
    }
    
    if (!is.null(data_store$dispersal_multipliers)) {
      cat("✓ Dispersal Multipliers:", nrow(data_store$dispersal_multipliers), "x", ncol(data_store$dispersal_multipliers), "\n")
    } else {
      cat("✗ Dispersal Multipliers: Not loaded\n")
    }

    if (!is.null(data_store$areas_allowed_matrix)) {
      cat("✓ Areas-Allowed Matrix:", nrow(data_store$areas_allowed_matrix), "x", ncol(data_store$areas_allowed_matrix), "\n")
    } else {
      cat("✗ Areas-Allowed Matrix: Not loaded\n")
    }

    if (!is.null(data_store$areas_adjacency_matrix)) {
      cat("✓ Areas-Adjacency Matrix:", nrow(data_store$areas_adjacency_matrix), "x", ncol(data_store$areas_adjacency_matrix), "\n")
    } else {
      cat("✗ Areas-Adjacency Matrix: Not loaded\n")
    }
    
    if (!is.null(data_store$traits_matrix)) {
      cat("✓ Traits Matrix:", nrow(data_store$traits_matrix), "x", ncol(data_store$traits_matrix), "\n")
    } else {
      cat("✗ Traits Matrix: Not loaded\n")
    }
    
    if (!is.null(data_store$constraint_matrix)) {
      cat("✓ Constraint Matrix:", nrow(data_store$constraint_matrix), "x", ncol(data_store$constraint_matrix), "\n")
    } else {
      cat("✗ Constraint Matrix: Not loaded\n")
    }
    
    if (!is.null(data_store$time_periods)) {
      cat("✓ Time Periods:", length(data_store$time_periods), "periods\n")
    } else {
      cat("✗ Time Periods: Not loaded\n")
    }
  })

  output$bgb_strat_validation <- renderPrint({
    cat("=== TIME-STRATIFIED VALIDATION ===\n\n")

    use_ts <- isTRUE(input$use_time_slices)
    cat("Use time slices:", use_ts, "\n")

    if (!use_ts) {
      cat("- Status: 🟡 time stratification is disabled\n")
      return(invisible(NULL))
    }

    n_time <- if (!is.null(data_store$time_periods)) length(data_store$time_periods) else 0L
    cat("Expected strata (from time periods):", n_time, "\n")

    if (n_time == 0) {
      cat("- Status: 🔴 no time periods loaded\n")
      return(invisible(NULL))
    }

    status_counts <- c(green = 0L, yellow = 0L, red = 0L)

    check_file <- function(label, file_info, required = FALSE) {
      if (is.null(file_info)) {
        if (required) {
          cat("🔴 ", label, ": not provided (required)\n", sep = "")
          status_counts[["red"]] <<- status_counts[["red"]] + 1L
        } else {
          cat("🟡 ", label, ": not provided (optional)\n", sep = "")
          status_counts[["yellow"]] <<- status_counts[["yellow"]] + 1L
        }
        return(invisible(NULL))
      }

      blocks <- count_bgb_matrix_blocks(file_info)
      has_end <- file_looks_like_bgb_matrix_file(file_info)
      ok <- !is.na(blocks) && blocks >= n_time

      if (ok) {
        cat("🟢 ", label, ": ", file_info$name,
            " | blocks=", blocks, " | END=", has_end,
            " | needs >=", n_time, "\n", sep = "")
        status_counts[["green"]] <<- status_counts[["green"]] + 1L
      } else {
        cat("🔴 ", label, ": ", file_info$name,
            " | blocks=", blocks, " | END=", has_end,
            " | needs >=", n_time, "\n", sep = "")
        status_counts[["red"]] <<- status_counts[["red"]] + 1L
      }
    }

    check_file("Dispersal multipliers", input$dispersal_multipliers_file, required = isTRUE(input$use_dispersal_multiplier))
    check_file("Areas allowed", input$areas_allowed_file, required = FALSE)
    check_file("Areas adjacency", input$areas_adjacency_file, required = FALSE)
    if (isTRUE(input$use_distance_matrix)) {
      check_file("Distance matrix", input$distance_matrix_file, required = TRUE)
    }
    if (!is.null(input$env_distance_matrix_file)) {
      check_file("Environmental distance matrix", input$env_distance_matrix_file, required = FALSE)
    }

    cat("\nSummary: ",
        "🟢=", status_counts[["green"]], " ",
        "🟡=", status_counts[["yellow"]], " ",
        "🔴=", status_counts[["red"]], "\n", sep = "")

    if (status_counts[["red"]] > 0) {
      cat("Overall: 🔴 inconsistent/missing required stratified inputs\n")
    } else if (status_counts[["yellow"]] > 0) {
      cat("Overall: 🟡 runnable, with optional files missing\n")
    } else {
      cat("Overall: 🟢 ready for time-stratified run\n")
    }
  })

  # Step 12: Ancestral Ranges Visualization (mirrors Step 7 outputs)
  # Sync model selection between Step 7 and Step 12
  observe({
    shiny::updateSelectInput(session, "bgb_visual_model_ancestral", selected = input$bgb_visual_model)
  })
  
  output$ancestral_ranges_plot_step8 <- renderPlot({
    req(nzchar(input$bgb_visual_model_ancestral))
    raw <- bgb_model_results_raw()
    inputs <- bgb_last_inputs() %||% list()
    req(!is.null(raw), !is.null(raw[[input$bgb_visual_model_ancestral]]))
    bgb_plot_error_text(NULL)
    bgb_plot_diag_text(NULL)

    res_obj <- raw[[input$bgb_visual_model_ancestral]]

    tryCatch({
      plot_data <- bgb_last_plot_data()
      plot_call <- function() {
        plot_bgb_results_safe(
          res_obj = res_obj,
          model_name = input$bgb_visual_model_ancestral,
          inputs = inputs,
          plot_data = plot_data,
          plotwhat = "text",
          title_suffix = "Ancestral ranges",
          label_offset_override = input$ancestral_ranges_label_offset_step8,
          tipcex_override = input$ancestral_ranges_tip_cex_app_step8,
          statecex_override = input$ancestral_ranges_state_cex_app_step8
        )
      }
      if (isTRUE(should_use_bgb_replay(inputs))) {
        draw_bgb_plot_with_replay(plot_call)
      } else {
        plot_call()
      }
    }, error = function(e) {
      bgb_plot_error_text(conditionMessage(e))
      bgb_plot_diag_text(NULL)
      plot.new()
      title(main = paste0("Could not plot ancestral ranges (", input$bgb_visual_model_ancestral, ")"))
      text(0.5, 0.5, labels = conditionMessage(e), cex = 0.9)
    })
  })

  output$range_uncertainty_plot_step8 <- renderPlot({
    req(nzchar(input$bgb_visual_model_ancestral))
    raw <- bgb_model_results_raw()
    inputs <- bgb_last_inputs() %||% list()
    req(!is.null(raw), !is.null(raw[[input$bgb_visual_model_ancestral]]))
    bgb_pie_error_text(NULL)

    res_obj <- raw[[input$bgb_visual_model_ancestral]]

    tryCatch({
      plot_data <- bgb_last_plot_data()
      plot_call <- function() {
        plot_bgb_results_safe(
          res_obj = res_obj,
          model_name = input$bgb_visual_model_ancestral,
          inputs = inputs,
          plot_data = plot_data,
          plotwhat = "pie",
          title_suffix = "Range uncertainty",
          label_offset_override = input$range_uncertainty_label_offset_step8,
          tipcex_override = input$range_uncertainty_tip_cex_app_step8,
          statecex_override = input$range_uncertainty_state_cex_app_step8
        )
      }
      if (isTRUE(should_use_bgb_replay(inputs))) {
        draw_bgb_plot_with_replay(plot_call)
      } else {
        plot_call()
      }
    }, error = function(e) {
      bgb_pie_error_text(conditionMessage(e))
      plot.new()
      title(main = paste0("Could not plot uncertainty pies (", input$bgb_visual_model_ancestral, ")"))
      text(0.5, 0.5, labels = conditionMessage(e), cex = 0.9)
    })
  })

  output$ancestral_ranges_status_step8 <- renderText({
    if (!nzchar(input$bgb_visual_model_ancestral %||% "")) {
      return("Run BioGeoBEARS in Step 11 and select a model to visualize ancestral ranges.")
    }
    res <- bgb_model_results_table()
    warn <- ""
    if (!is.null(res) && "Convergence" %in% names(res)) {
      idx <- which(res$Model == input$bgb_visual_model_ancestral)[1]
      if (!is.na(idx) && !is.na(res$Convergence[idx]) && res$Convergence[idx] != 0) {
        warn <- paste0(" (warning: optimizer convergence code ", res$Convergence[idx], ")")
      }
    }
    err <- bgb_plot_error_text()
    if (!is.null(err) && nzchar(err)) {
      return(paste0("Ancestral ranges plot error: ", err))
    }
    paste0("Displaying ancestral ranges for model: ", input$bgb_visual_model_ancestral, warn)
  })

  output$range_uncertainty_status_step8 <- renderText({
    if (!nzchar(input$bgb_visual_model_ancestral %||% "")) {
      return("Run BioGeoBEARS in Step 11 and select a model to visualize uncertainty pies.")
    }
    err <- bgb_pie_error_text()
    if (!is.null(err) && nzchar(err)) {
      return(paste0("Range uncertainty plot error: ", err))
    }
    paste0("Displaying range uncertainty (pie charts) for model: ", input$bgb_visual_model_ancestral)
  })

  output$download_bgb_ancestral_pdf_step8 <- downloadHandler(
    filename = function() {
      mdl <- input$bgb_visual_model_ancestral %||% "model"
      mdl <- gsub("[^A-Za-z0-9_]+", "_", mdl)
      paste0("BioGeoBEARS_ancestral_", mdl, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".pdf")
    },
    content = function(file) {
      tryCatch({
        raw <- bgb_model_results_raw()
        inputs <- bgb_last_inputs() %||% list()
        if (is.null(raw) || is.null(raw[[input$bgb_visual_model_ancestral]])) {
          stop("No model results available. Run BioGeoBEARS first.")
        }
        res_obj <- raw[[input$bgb_visual_model_ancestral]]
        plot_data <- bgb_last_plot_data()
        pdf(file, width = 14, height = 10)
        plot_bgb_results_safe(
          res_obj = res_obj,
          model_name = input$bgb_visual_model_ancestral,
          inputs = inputs,
          plot_data = plot_data,
          plotwhat = "text",
          title_suffix = "Ancestral ranges",
          label_offset_override = input$ancestral_ranges_label_offset_step8,
          tipcex_override = input$ancestral_ranges_tip_cex_app_step8,
          statecex_override = input$ancestral_ranges_state_cex_app_step8
        )
        plot_bgb_results_safe(
          res_obj = res_obj,
          model_name = input$bgb_visual_model_ancestral,
          inputs = inputs,
          plot_data = plot_data,
          plotwhat = "pie",
          title_suffix = "Range uncertainty",
          label_offset_override = input$range_uncertainty_label_offset_step8,
          tipcex_override = input$range_uncertainty_tip_cex_app_step8,
          statecex_override = input$range_uncertainty_state_cex_app_step8
        )
        dev.off()
      }, error = function(e) {
        cat("Error generating PDF:", conditionMessage(e), "\n")
      })
    }
  )


  # ===== OCCURRENCE STATISTICS TAB (STEP 3) =====
  # Read-only summaries of the occurrence dataset: sampling effort per species,
  # the species with the most records and the raw points on a simple map.
  # Nothing here modifies the objects used by the following steps.

  # Dataset summarized by this tab: the raw data loaded in Step 1 or the
  # current (possibly filtered) dataset.
  occ_stats_data <- reactive({
    use_raw <- identical(input$occ_stats_source %||% "current", "raw")
    raw_data <- data_store$occurrence_raw
    current_data <- data_store$occurrence

    if (use_raw) {
      if (is.null(raw_data)) return(current_data)
      return(raw_data)
    }
    if (is.null(current_data)) return(raw_data)
    current_data
  })

  # Occurrence records with a species name and numeric coordinates
  occ_stats_valid <- reactive({
    occ <- occ_stats_data()
    if (is.null(occ) || nrow(occ) == 0) return(NULL)
    occ <- as.data.frame(occ)
    if (!all(c("spp", "long", "lat") %in% names(occ))) return(NULL)
    occ$spp <- as.character(occ$spp)
    occ$long <- suppressWarnings(as.numeric(occ$long))
    occ$lat <- suppressWarnings(as.numeric(occ$lat))
    occ <- occ[!is.na(occ$spp) & nzchar(occ$spp), , drop = FALSE]
    if (nrow(occ) == 0) return(NULL)
    occ
  })

  # Number of records per species, sorted from the most to the least recorded
  occ_stats_counts <- reactive({
    occ <- occ_stats_valid()
    if (is.null(occ)) return(NULL)
    counts <- as.data.frame(table(occ$spp), stringsAsFactors = FALSE)
    names(counts) <- c("spp", "n_records")
    counts$n_records <- as.integer(counts$n_records)
    counts <- counts[order(-counts$n_records, counts$spp), , drop = FALSE]
    rownames(counts) <- NULL
    counts
  })

  # Records with usable coordinates for the map
  occ_stats_geo <- reactive({
    occ <- occ_stats_valid()
    if (is.null(occ)) return(NULL)
    occ <- occ[is.finite(occ$long) & is.finite(occ$lat), , drop = FALSE]
    occ <- occ[occ$long >= -180 & occ$long <= 180 & occ$lat >= -90 & occ$lat <= 90, , drop = FALSE]
    if (nrow(occ) == 0) return(NULL)
    occ
  })

  # Colour palette that stays readable from a handful of species up to dozens
  occ_stats_palette <- function(n_species) {
    if (n_species <= 0) return(character(0))
    if (n_species <= 8) return(grDevices::hcl.colors(n_species, "Dark 3"))
    grDevices::hcl.colors(n_species, "Set 2")
  }

  output$occ_stats_status <- renderUI({
    occ <- occ_stats_valid()
    if (is.null(occ)) {
      return(div(
        class = "upload-status-info",
        "No occurrence data available yet. Load a CSV/TXT file in Step 1 (Data Input) to see the statistics."
      ))
    }
    n_records <- nrow(occ)
    n_species <- length(unique(occ$spp))
    n_no_coords <- sum(!is.finite(occ$long) | !is.finite(occ$lat))
    source_label <- if (identical(input$occ_stats_source %||% "current", "raw")) {
      "raw data (as loaded in Step 1)"
    } else {
      "current dataset"
    }
    div(
      class = "upload-status-info",
      HTML(paste0(
        "<strong>Summarizing: ", source_label, "</strong><br/>",
        "Records: ", format(n_records, big.mark = ","),
        " | Species: ", format(n_species, big.mark = ","),
        if (n_no_coords > 0) {
          paste0(" | Records without valid coordinates: ", n_no_coords, " (excluded from the map)")
        } else {
          ""
        }
      ))
    )
  })

  output$occ_stats_value_boxes <- renderUI({
    counts <- occ_stats_counts()
    if (is.null(counts) || nrow(counts) == 0) return(NULL)
    records <- counts$n_records

    stat_box <- function(label, value, background, footer = NULL) {
      div(
        style = paste0(
          "background-color: ", background, "; color: #ffffff; padding: 15px; ",
          "border-radius: 6px; text-align: center; margin-bottom: 12px;"
        ),
        div(style = "font-size: 13px; opacity: 0.9;", label),
        div(style = "font-size: 26px; font-weight: bold;", value),
        if (!is.null(footer)) div(style = "font-size: 11px; opacity: 0.85;", footer)
      )
    }

    fluidRow(
      column(3, stat_box("Species", format(nrow(counts), big.mark = ","), "#2c5aa0")),
      column(3, stat_box("Occurrence records", format(sum(records), big.mark = ","), "#28a745")),
      column(
        3,
        stat_box(
          "Mean records per species",
          sprintf("%.2f", mean(records)),
          "#f0ad4e",
          sprintf("median: %.1f", stats::median(records))
        )
      ),
      column(
        3,
        stat_box(
          "Min / Max records per species",
          paste0(min(records), " / ", max(records)),
          "#d9534f",
          if (length(records) > 1) sprintf("sd: %.2f", stats::sd(records)) else "single species"
        )
      )
    )
  })

  output$occ_stats_bar_plot <- plotly::renderPlotly({
    counts <- occ_stats_counts()
    if (is.null(counts) || nrow(counts) == 0) {
      return(plotly::plotly_empty(type = "scatter", mode = "markers") %>%
               plotly::layout(title = "No occurrence data loaded"))
    }

    top_n <- suppressWarnings(as.integer(input$occ_stats_top_n %||% 20))
    if (!is.finite(top_n) || top_n < 1) top_n <- 20
    shown <- utils::head(counts, top_n)
    if (isTRUE(input$occ_stats_order_asc)) shown <- shown[order(shown$n_records), , drop = FALSE]
    shown$spp <- factor(shown$spp, levels = shown$spp)

    plotly::plot_ly(
      shown,
      x = ~n_records,
      y = ~spp,
      type = "bar",
      orientation = "h",
      marker = list(color = "#2c5aa0"),
      text = ~n_records,
      textposition = if (isTRUE(input$occ_stats_label_bars)) "outside" else "none",
      hovertemplate = "%{y}<br>%{x} records<extra></extra>"
    ) %>%
      plotly::layout(
        title = paste0("Top ", nrow(shown), " species by number of records (of ", nrow(counts), " species)"),
        xaxis = list(title = "Number of records"),
        yaxis = list(title = "", automargin = TRUE),
        margin = list(l = 10)
      )
  })

  output$occ_stats_hist_plot <- renderPlot({
    counts <- occ_stats_counts()
    if (is.null(counts) || nrow(counts) == 0) {
      graphics::plot.new()
      graphics::text(0.5, 0.5, "No occurrence data loaded")
      return(invisible(NULL))
    }

    binwidth <- suppressWarnings(as.numeric(input$occ_stats_binwidth %||% 1))
    if (!is.finite(binwidth) || binwidth <= 0) binwidth <- 1

    hist_data <- data.frame(n_records = counts$n_records)
    p <- ggplot2::ggplot(hist_data, ggplot2::aes(x = n_records)) +
      ggplot2::geom_histogram(binwidth = binwidth, boundary = 0, fill = "#2c5aa0", colour = "white") +
      ggplot2::labs(
        title = "Distribution of records per species",
        subtitle = paste0(nrow(counts), " species; bin width = ", binwidth, " record(s)"),
        x = "Records per species",
        y = "Number of species"
      ) +
      ggplot2::theme_minimal(base_size = 13)

    if (isTRUE(input$occ_stats_log_x)) {
      p <- p + ggplot2::scale_x_log10()
    }
    print(p)
  })

  output$occ_stats_hist_summary <- renderPrint({
    counts <- occ_stats_counts()
    if (is.null(counts) || nrow(counts) == 0) {
      cat("Load occurrence data in Step 1 to see the distribution.\n")
      return(invisible(NULL))
    }

    records <- counts$n_records
    cat("Records per species\n")
    cat("  species:", length(records), "\n")
    cat("  mean:", round(mean(records), 2), "| median:", stats::median(records), "\n")
    cat("  sd:", round(stats::sd(records), 2), "| min:", min(records), "| max:", max(records), "\n")
    cat("  quartiles (25/50/75%):",
        paste(stats::quantile(records, c(0.25, 0.5, 0.75), names = FALSE), collapse = " / "), "\n")
    cat("  species by number of records:\n")
    for (k in seq_len(min(5, max(records)))) {
      cat(sprintf("    %d record(s): %d species\n", k, sum(records == k)))
    }
  })

  output$occ_stats_table <- DT::renderDataTable({
    counts <- occ_stats_counts()
    if (is.null(counts) || nrow(counts) == 0) {
      return(DT::datatable(data.frame(Message = "No occurrence data loaded"), rownames = FALSE))
    }

    table_out <- counts
    table_out$percent <- round(100 * table_out$n_records / sum(table_out$n_records), 2)
    table_out$cumulative_percent <- round(cumsum(table_out$percent), 2)
    names(table_out) <- c("Species", "Records", "Percent", "Cumulative percent")

    DT::datatable(
      table_out,
      rownames = FALSE,
      options = list(
        pageLength = 15,
        lengthMenu = c(10, 15, 25, 50),
        order = list(list(1, "desc"))
      )
    )
  })

  output$download_occ_stats_table <- downloadHandler(
    filename = function() {
      paste0("occ_stats_records_per_species_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      counts <- occ_stats_counts()
      if (is.null(counts) || nrow(counts) == 0) {
        writeLines("No occurrence data available.", con = file)
        return(invisible(NULL))
      }
      table_out <- counts
      table_out$percent <- round(100 * table_out$n_records / sum(table_out$n_records), 2)
      utils::write.csv(table_out, file, row.names = FALSE)
    }
  )

  # Keep the species selector of the map in sync with the loaded dataset
  observeEvent(occ_stats_counts(), {
    counts <- occ_stats_counts()
    species_choices <- if (is.null(counts)) character(0) else counts$spp
    current_selection <- intersect(isolate(input$occ_stats_map_species), species_choices)
    if (length(current_selection) == 0) current_selection <- species_choices
    updateSelectizeInput(
      session,
      "occ_stats_map_species",
      choices = species_choices,
      selected = current_selection,
      server = TRUE
    )
  }, ignoreNULL = FALSE)

  output$occ_stats_map_plot <- renderPlot({
    geo <- occ_stats_geo()
    if (is.null(geo) || nrow(geo) == 0) {
      graphics::plot.new()
      graphics::text(0.5, 0.5, "No occurrence data with valid coordinates")
      return(invisible(NULL))
    }

    selected_species <- input$occ_stats_map_species
    if (!is.null(selected_species) && length(selected_species) > 0) {
      geo <- geo[geo$spp %in% selected_species, , drop = FALSE]
    }
    if (nrow(geo) == 0) {
      graphics::plot.new()
      graphics::text(0.5, 0.5, "No species selected")
      return(invisible(NULL))
    }

    species_levels <- sort(unique(geo$spp))
    palette <- occ_stats_palette(length(species_levels))
    point_colors <- palette[match(geo$spp, species_levels)]

    span <- max(diff(range(geo$long)), diff(range(geo$lat)))
    if (!is.finite(span) || span <= 0) span <- 1
    pad <- span * 0.08
    xlim <- range(geo$long) + c(-pad, pad)
    ylim <- range(geo$lat) + c(-pad, pad)
    xlim[1] <- max(-180, xlim[1])
    xlim[2] <- min(180, xlim[2])
    ylim[1] <- max(-90, ylim[1])
    ylim[2] <- min(90, ylim[2])

    point_cex <- suppressWarnings(as.numeric(input$occ_stats_map_cex %||% 0.9))
    if (!is.finite(point_cex) || point_cex <= 0) point_cex <- 0.9

    graphics::par(mar = c(4, 4, 3, 1))
    graphics::plot(
      NA,
      xlim = xlim,
      ylim = ylim,
      asp = 1,
      xlab = "Longitude",
      ylab = "Latitude",
      main = paste0(
        "Raw occurrence points (", format(nrow(geo), big.mark = ","), " records, ",
        length(species_levels), " species)"
      ),
      las = 1
    )
    graphics::grid(col = "grey90", lty = 1)

    if (isTRUE(input$occ_stats_map_coast) && requireNamespace("maps", quietly = TRUE)) {
      tryCatch(
        maps::map("world", add = TRUE, xlim = xlim, ylim = ylim, col = "grey75", fill = FALSE, lwd = 0.6),
        error = function(e) NULL
      )
    }

    if (isTRUE(input$occ_stats_map_outline) && !is.null(data_store$study_area_shapefile)) {
      study_area <- tryCatch(
        normalize_to_wgs84_sf(data_store$study_area_shapefile),
        error = function(e) NULL
      )
      if (!is.null(study_area)) {
        tryCatch(
          graphics::plot(sf::st_geometry(study_area), add = TRUE, border = "#2c5aa0", lwd = 1.6),
          error = function(e) NULL
        )
      }
    }

    graphics::points(
      geo$long,
      geo$lat,
      pch = 19,
      cex = point_cex,
      col = grDevices::adjustcolor(point_colors, alpha.f = 0.8)
    )

    if (isTRUE(input$occ_stats_map_legend) && length(species_levels) <= 25) {
      graphics::legend(
        "bottomleft",
        legend = species_levels,
        col = palette,
        pch = 19,
        cex = 0.7,
        bty = "o",
        bg = grDevices::adjustcolor("white", alpha.f = 0.85),
        box.col = "grey80",
        ncol = if (length(species_levels) > 12) 2 else 1,
        inset = 0.01
      )
    }

    invisible(NULL)
  })

  output$occ_stats_map_info <- renderUI({
    geo <- occ_stats_geo()
    if (is.null(geo)) {
      return(div(class = "upload-status-info", "No occurrence data with valid coordinates available."))
    }

    selected_species <- input$occ_stats_map_species
    shown <- geo
    if (!is.null(selected_species) && length(selected_species) > 0) {
      shown <- geo[geo$spp %in% selected_species, , drop = FALSE]
    }
    if (nrow(shown) == 0) {
      return(div(class = "upload-status-info", "No species selected for the map."))
    }

    div(
      class = "upload-status-info",
      HTML(paste0(
        "<strong>Map summary:</strong> ", format(nrow(shown), big.mark = ","), " of ",
        format(nrow(geo), big.mark = ","), " records displayed | species: ", length(unique(shown$spp)),
        " | longitude ", sprintf("%.2f", min(shown$long)), " to ", sprintf("%.2f", max(shown$long)),
        " | latitude ", sprintf("%.2f", min(shown$lat)), " to ", sprintf("%.2f", max(shown$lat))
      ))
    )
  })
}
