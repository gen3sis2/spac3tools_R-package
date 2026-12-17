#' Create gen3sis2 inputs from H3 cells
#'
#' @param h3_list Named list of data frames, one per environmental variable.
#'   Each contains `h3_address`, `x`, `y` and one column per timestep, oldest
#'   first. Use the same unique H3 addresses in the same row order throughout.
#'   A missing value in any variable marks the cell uninhabitable.
#' @param cost_function Function `(source, dest)` returning cost per metre,
#'   or `Inf` to block movement. Both arguments contain `index`,
#'   `coordinates`, `value` (named environmental values), and `habitable`.
#' @param output_directory Directory for `spaces.rds` and distance matrices.
#' @param full_dists Whether to also compute full shortest-path matrices.
#' @param overwrite_output Whether to replace an existing output directory.
#' @param verbose Print distance calculation progress.
#' @param duration List with `from`, `to`, `by`, and `unit`, matching the
#'   timestep columns. An `NA` interval or unit defaults to 1 or `"Myr"`,
#'   respectively. A missing endpoint is inferred from the other endpoint
#'   using `(number of timesteps - 1) * by`. If both are missing, `to`
#'   defaults to 0.
#' @param geodynamic Logical override or `NULL` to infer from changes in
#'   environmental values or habitability. `FALSE` uses first-timestep
#'   distances and warns if the environment changes.
#' @param ... Additional arguments passed to [gen3sis2::create_spaces()].
#' @return Invisibly returns `NULL` and writes gen3sis2 input files. Local
#'   matrices use `[destination, source]`. Full matrices use
#'   `[source, destination]` and index habitable sites by ID.
#' @details Direct movement costs are the callback's cost per metre multiplied
#'   by the geodesic distance between the supplied cell coordinates.
#'   The builder reuses one-ring edges and their lengths across timesteps.
#' @importFrom gen3sis2 create_spaces check_spaces
#' @importFrom h3jsr cell_area get_res get_disk
#' @importFrom geosphere distGeo
#' @importFrom Matrix sparseMatrix drop0
#' @md
#' @export
#' @example inst/examples/create_spaces_h3_help.R
create_spaces_h3 <- function(
    h3_list,
    cost_function,
    output_directory,
    full_dists = FALSE,
    overwrite_output = FALSE,
    verbose = FALSE,
    duration = list(from = NA, to = 0, by = 1, unit = "Myr"),
    geodynamic = NULL,
    ...
    ) {
  h3_cells <- if (length(h3_list)) h3_list[[1]][["h3_address"]]
  if (!length(h3_cells) || anyNA(h3_cells) || anyDuplicated(h3_cells)) {
    stop("Supply at least one H3 address and use unique, non-missing addresses.",
         call. = FALSE)
  }
  if (!all(vapply(h3_list, function(v) identical(v[["h3_address"]], h3_cells), logical(1)))) {
    stop("Inconsistencies found in H3 addresses between variables.", call. = FALSE)
  }

  n_steps <- ncol(h3_list[[1]]) - 3
  if (n_steps < 1 || !all(vapply(h3_list, ncol, integer(1)) - 3 == n_steps)) {
    stop("Supply the same number of timestep columns in every H3 data frame.",
         call. = FALSE)
  }
  if (!is.list(duration) || !all(c("from", "to", "by", "unit") %in% names(duration))) {
    stop("duration must be a list with from, to, by, and unit.", call. = FALSE)
  }
  if (is.na(duration$by)) duration$by <- 1
  if (is.na(duration$unit)) duration$unit <- "Myr"
  if (is.na(duration$from) && is.na(duration$to)) duration$to <- 0
  if (is.na(duration$from)) duration$from <- duration$to - (n_steps - 1) * duration$by
  if (is.na(duration$to)) duration$to <- duration$from + (n_steps - 1) * duration$by
  timesteps <- paste0(seq(duration$from, duration$to, by = duration$by), duration$unit)
  if (length(timesteps) != n_steps) {
    stop("duration must match the timestep columns in every H3 data frame.", call. = FALSE)
  }

  compiled_env <- lapply(h3_list, function(v) {
    v <- v[, c("x", "y", setdiff(names(v), c("h3_address", "x", "y")))]
    names(v) <- c("x", "y", timesteps)
    v
  })
  masks <- lapply(timesteps, function(ts) {
    Reduce(`&`, lapply(compiled_env, function(v) !is.na(v[[ts]])))
  })
  for (step in seq_along(timesteps)) {
    for (v in seq_along(compiled_env)) {
      compiled_env[[v]][!masks[[step]], timesteps[step]] <- NA
    }
  }

  geodynamic <- resolve_spaces_geodynamic(geodynamic, compiled_env, n_steps)
  coords <- compiled_env[[1]][, c("x", "y")]
  gs <- gen3sis2::create_spaces(
    env = compiled_env,
    type = "h3",
    duration = duration,
    area = list(extent = c(xmin = min(coords$x), xmax = max(coords$x),
                           ymin = min(coords$y), ymax = max(coords$y)),
                total_area = sum(h3jsr::cell_area(h3_cells, unit = "km2", simple = TRUE),
                                 na.rm = TRUE),
                n_sites = length(h3_cells), unit = "km2"),
    geodynamic = geodynamic,
    cost_function = list(cost_function),
    ...
  )
  gs$meta$type_spec <- list(res = h3jsr::get_res(h3_cells[[1]]))
  gen3sis2::check_spaces(gs)

  neighbours <- get_h3_neighbours(h3_cells, as.matrix(coords))
  gen3sis2:::create_directories(output_directory, overwrite_output, full_dists)
  saveRDS(gs, file.path(output_directory, "spaces.rds"))

  nts <- if (isTRUE(geodynamic)) n_steps else 1
  for (step in seq_len(nts)) {
    if (verbose) message("Starting distance calculations for timestep ", step)
    values <- lapply(compiled_env, function(v) v[[timesteps[step]]])
    var_step <- cbind(coords, as.data.frame(values, check.names = FALSE))
    habitable <- masks[[step]]
    distance_local <- get_h3_distances(var_step, h3_cells, habitable, cost_function,
                                       neighbours)

    index <- nts - step
    saveRDS(distance_local, file.path(output_directory, "distances_local",
                                      paste0("distances_local_", index, ".rds")))
    if (full_dists) {
      # Each sparse column already contains the outgoing costs for one source.
      dist_matrix <- gen3sis2:::get_distance_matrix(
        which(habitable), length(h3_cells), distance_local@p,
        distance_local@i, distance_local@x
      )
      saveRDS(dist_matrix, file.path(output_directory, "distances_full",
                                     paste0("distances_full_", index, ".rds")))
      rm(dist_matrix)
      gc()
    }
  }
  invisible(NULL)
}

#' Extract raster values onto an H3 domain
#'
#' @param h3_address Optional vector of unique H3 addresses. Supplied addresses
#'   define the domain and row order.
#' @param res H3 resolution used to generate a global grid when addresses
#'   are omitted. For a regional domain, select H3 addresses before extraction.
#' @param raster_list Named list of `SpatRaster` objects or raster filenames,
#'   one element per environmental variable. Each raster's layers are ordered
#'   from oldest to newest and must have a defined CRS.
#' @param method `"centroid"` samples each cell centre. `"area_weighted"`
#'   computes a weighted mean of numeric raster values across the whole H3
#'   polygon using exact raster-cell overlap fractions and cell areas.
#'   Missing values contribute no weight for that layer.
#' @return Named list of data frames with the same H3 rows in each table,
#'   layer columns `ts_1`, `ts_2`, and so on, and geographic centroid
#'   coordinates `x` and `y`. Values are `NA` when a layer has no data
#'   at the centre or no valid overlap, depending on the extraction method.
#'
#' @importFrom h3jsr get_children get_res0 cell_to_point
#' @importFrom sf st_coordinates st_set_geometry
#' @importFrom terra ext nlyr extract vect
#'
#' @md
#' @export
#' @example inst/examples/create_spaces_h3_help.R
data_raster_to_h3 <- function(
    h3_address = NULL,
    res = NULL,
    raster_list,
    method = c("centroid", "area_weighted")) {
  method <- match.arg(method)
  if (!is.list(raster_list) || !length(raster_list) ||
      is.null(names(raster_list)) || any(!nzchar(names(raster_list)))) {
    stop("raster_list must be a named list of rasters or raster filenames.", call. = FALSE)
  }
  if (is.null(h3_address)) {
    if (is.null(res)) {
      stop("Either a set of H3 addresses or a resolution must be provided.", call. = FALSE)
    }
    if (!is.numeric(res) || length(res) != 1 || is.na(res) || !res %in% 0:15) {
      stop("res must be an integer from 0 to 15.", call. = FALSE)
    }
    h3_address <- unlist(h3jsr::get_children(h3jsr::get_res0(), res = res), use.names = FALSE)
  } else if (!is.null(res)) {
    warning("Ignoring parameter res", call. = FALSE)
  }

  if (!is.character(h3_address) || !length(h3_address) ||
      anyNA(h3_address) || anyDuplicated(h3_address)) {
    stop("Supply at least one unique, non-missing H3 address.", call. = FALSE)
  }

  points <- h3jsr::cell_to_point(h3_address, simple = FALSE)
  coords <- sf::st_coordinates(points)
  geometry <- if (method == "centroid") {
    points
  } else {
    # Coarse H3 edges can cross the dateline far from their vertices.
    sf::st_wrap_dateline(h3jsr::cell_to_polygon(h3_address, simple = FALSE),
                         options = c("WRAPDATELINE=YES", "DATELINEOFFSET=60"))
  }
  result <- lapply(seq_along(raster_list), function(i) {
    raster <- raster_list[[i]]
    if (is.character(raster)) raster <- terra::rast(raster)
    if (!inherits(raster, "SpatRaster") || !nzchar(terra::crs(raster))) {
      stop("Raster '", names(raster_list)[i], "' must have a defined CRS.",
           call. = FALSE)
    }
    layer_names <- paste0("ts_", seq_len(terra::nlyr(raster)))
    names(raster) <- layer_names
    sites <- terra::vect(sf::st_transform(geometry, terra::crs(raster)))
    values <- if (method == "centroid") {
      terra::extract(raster, sites, ID = FALSE)
    } else {
      if (any(!terra::is.valid(sites), na.rm = TRUE)) sites <- terra::makeValid(sites)
      extract_h3_area_weighted(raster, sites)
    }
    data.frame(h3_address = h3_address, values, x = coords[, 1], y = coords[, 2],
               row.names = NULL)
  })
  stats::setNames(result, names(raster_list))
}

#' Calculate per-layer area-weighted means within H3 polygons
#'
#' @param raster Numeric SpatRaster with named layers.
#' @param sites H3 polygons as a SpatVector in the raster CRS.
#' @return Data frame with one row per polygon and one column per raster layer.
#' @details Weight each valid raster value by its exact overlap fraction times
#'   its raster cell area in square metres.
#' @noRd
extract_h3_area_weighted <- function(raster, sites) {
  if (any(is.factor(raster))) {
    stop("Area-weighted extraction requires numeric raster layers.", call. = FALSE)
  }
  overlaps <- terra::extract(raster, sites, exact = TRUE, cells = TRUE, raw = TRUE)
  keep <- !is.na(overlaps[, "cell"]) & is.finite(overlaps[, "fraction"]) &
    overlaps[, "fraction"] > 0
  overlaps <- overlaps[keep, , drop = FALSE]
  values <- matrix(NA_real_, nrow(sites), terra::nlyr(raster),
                   dimnames = list(NULL, names(raster)))
  if (nrow(overlaps)) {
    cells <- unique(overlaps[, "cell"])
    cell_areas <- h3_raster_cell_areas(raster, cells)
    area <- overlaps[, "fraction"] * cell_areas[match(overlaps[, "cell"], cells)]
    id <- overlaps[, "ID"]
    for (layer in names(raster)) {
      valid <- !is.na(overlaps[, layer]) & is.finite(area) & area > 0
      if (!any(valid)) next
      weighted <- cbind(area[valid] * overlaps[valid, layer], area[valid])
      totals <- rowsum(weighted, id[valid])
      values[as.integer(rownames(totals)), layer] <- totals[, 1] / totals[, 2]
    }
  }
  as.data.frame(values)
}

#' Calculate areas of the original raster cells that intersect H3 polygons
#'
#' @param raster SpatRaster that defines the grid and CRS.
#' @param cells Numeric vector of raster cell indices.
#' @return Areas in square metres, in the order of `cells`.
#' @noRd
h3_raster_cell_areas <- function(raster, cells) {
  centres <- terra::xyFromCell(raster, cells)
  half_size <- terra::res(raster) / 2
  x <- outer(centres[, 1], half_size[1] * c(-1, 1, 1, -1, -1), "+")
  y <- outer(centres[, 2], half_size[2] * c(-1, -1, 1, 1, -1), "+")
  vertices <- cbind(rep(seq_along(cells), each = 5), as.vector(t(x)), as.vector(t(y)))
  polygons <- terra::vect(vertices, type = "polygons", crs = terra::crs(raster))
  terra::expanse(polygons, unit = "m")
}

#' Build reusable H3 neighbour geometry
#'
#' @param h3_cells Vector of unique H3 addresses in site row order.
#' @param coords Two-column matrix of longitude and latitude in degrees,
#'   aligned with `h3_cells`.
#' @return List of equal-length vectors `from`, `to`, and `distance`.
#'   The first two contain 1-based site indices. `distance` contains the
#'   corresponding geodesic lengths in metres, calculated with
#'   `geosphere::distGeo()`.
#' @details Only one-ring neighbours present in `h3_cells` become edges.
#'   Self-pairs are excluded. Edges are sorted by source and then destination
#'   to match the sparse matrix's column order.
#' @noRd
get_h3_neighbours <- function(h3_cells, coords) {
  disks <- h3jsr::get_disk(h3_cells, 1)
  from <- rep(seq_along(h3_cells), lengths(disks))
  to <- match(unlist(disks, use.names = FALSE), h3_cells)
  keep <- !is.na(to) & from != to
  from <- from[keep]
  to <- to[keep]

  # Use sparse-column order for cost callbacks.
  ordered <- order(from, to)
  from <- from[ordered]
  to <- to[ordered]
  distance <- if (length(from)) {
    geosphere::distGeo(coords[from, , drop = FALSE], coords[to, , drop = FALSE])
  } else {
    numeric()
  }
  list(from = from, to = to, distance = distance)
}

#' Compute local H3 movement costs for one timestep
#'
#' @param var_step Data frame with longitude and latitude columns `x` and
#'   `y`, followed by named environmental values in site row order.
#' @param h3_cells Vector of H3 addresses aligned with `var_step`.
#' @param habitable_mask Logical vector giving habitat status for each row.
#' @param cost_function Function `(source, dest)` returning cost per metre.
#'   Each argument contains `index`, `coordinates`, `value`, and `habitable`.
#'   Return `Inf` to block a direction. The callback decides whether
#'   movement through an uninhabitable site is allowed.
#' @param neighbours Reusable edge geometry from `get_h3_neighbours()`.
#'   If omitted, build it from the supplied cells and coordinates.
#' @return A sparse matrix indexed `[destination, source]`, with one row and
#'   column per input site, including isolated sites.
#' @details Multiply each directional cost by the edge's geodesic length.
#'   Blocked directions and zero costs are omitted from sparse storage.
#' @noRd
get_h3_distances <- function(var_step, h3_cells, habitable_mask, cost_function,
                             neighbours = get_h3_neighbours(h3_cells, coords)) {
  coords <- as.matrix(var_step[, c("x", "y")])
  values <- as.matrix(var_step[, setdiff(names(var_step), c("x", "y")), drop = FALSE])
  ids <- seq_along(h3_cells)
  site_values <- lapply(ids, function(i) stats::setNames(values[i, ], colnames(values)))
  habitable_mask <- as.logical(habitable_mask)

  from <- neighbours$from
  to <- neighbours$to
  costs <- numeric(length(from))
  for (k in seq_along(from)) {
    s <- from[k]
    d <- to[k]
    source <- list(index = s, coordinates = coords[s, ],
                   value = site_values[[s]], habitable = habitable_mask[s])
    dest <- list(index = d, coordinates = coords[d, ],
                 value = site_values[[d]], habitable = habitable_mask[d])
    cost <- cost_function(source, dest)
    if (cost == Inf) next
    costs[k] <- cost * neighbours$distance[k]
  }

  Matrix::drop0(Matrix::sparseMatrix(
    i = to, j = from, x = costs, dims = rep(length(ids), 2),
    dimnames = list(as.character(ids), as.character(ids))
  ))
}
