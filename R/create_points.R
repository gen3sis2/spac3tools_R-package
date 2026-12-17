
#' Create gen3sis2 input files from points
#'
#' @param point_list Named list of data frames, one per environmental variable.
#'   Each has `x`, `y`, then one numeric column per timestep, oldest first.
#'   All data frames contain the same points in the same row order. Missing
#'   values indicate uninhabitable sites; coordinates remain fixed over time.
#' @param edges Two-column matrix/data frame of point indices (`from`, `to`).
#'   Each row describes an undirected connection. No graph is inferred from
#'   point proximity.
#' @param cost_function Function `(source, dest)` returning the cost per unit
#'   distance. Both arguments contain `index`, `coordinates`, `value` and
#'   `habitable`. Return `Inf` for an impassable direction.
#' @param output_directory Directory for `spaces.rds` and distance matrices.
#' @param full_dists Write full shortest-path matrices as well as local costs.
#' @param overwrite_output Whether to replace an existing output directory.
#' @param verbose Print progress.
#' @param duration List `from`, `to`, `by`, `unit`, matching the timestep
#'   columns of `point_list`, e.g. `list(from=-1,to=0,by=1,unit="Myr")`.
#' @param geodynamic `NULL` to infer from changes in environmental values
#'   across timesteps, or a logical override. `FALSE` uses the first timestep
#'   for distances and warns if environmental values change.
#' @param crs CRS string, or `""` for Cartesian coordinates with no CRS.
#' @param ... Additional arguments for [gen3sis2::create_spaces()] (author, source,
#'   description). Area is not used for points.
#' @return Invisibly returns `NULL` and writes files to `output_directory`.
#' @md
#' @export
create_spaces_points_static <- function(
    point_list,
    edges,
    cost_function,
    output_directory,
    full_dists = FALSE,
    overwrite_output = FALSE,
    verbose = FALSE,
    duration = list(from = NA, to = NA, by = NA, unit = "Myr"),
    geodynamic = NULL,
    crs = "",
    ...
) {
  # prepare directories
  gen3sis2:::create_directories(output_directory, overwrite_output, full_dists)

  timesteps <- paste0(seq(duration$from, duration$to, by = duration$by),
                      duration$unit)
  coords <- as.matrix(point_list[[1]][, c("x", "y")])
  n <- nrow(coords)

  compiled_env <- point_list
  for (step in seq_along(timesteps)) {
    # go through all environmental variables and check if any cells are non-habitable
    habitable <- Reduce(`&`, lapply(point_list, function(x)
      !is.na(x[[step + 2]])))
    for (name in names(compiled_env)) {
      names(compiled_env[[name]])[step + 2] <- timesteps[step]
      compiled_env[[name]][!habitable, step + 2] <- NA
    }
  }

  gs <- gen3sis2::create_spaces(
    env = compiled_env,
    type = "points",
    duration = duration,
    area = list(extent = NULL,
                total_area = NULL,
                n_sites = n,
                unit = NULL
    ),
    crs = crs,
    cost_function = list(cost_function),
    geodynamic = resolve_spaces_geodynamic(geodynamic, point_list, length(timesteps)),
    type_spec = list(connections = "edges"),
    ...
  )
  gen3sis2::check_spaces(gs)
  geodynamic <- gs$meta$geodynamic
  saveRDS(gs, file.path(output_directory, "spaces.rds"))

  # a full edge table is created from the undirected matrix
  # asymmetric dispersal is determined by the cost function instead
  edges <- unique(rbind(as.matrix(edges), as.matrix(edges)[, 2:1]))
  # nzchar rejects empty crs'
  if (nrow(edges) == 0) {
    distances <- numeric()
  } else if (nzchar(crs) && terra::is.lonlat(crs)) {
    p1 <- terra::vect(coords[edges[, 1], , drop = FALSE], crs = crs)
    p2 <- terra::vect(coords[edges[, 2], , drop = FALSE], crs = crs)
    distances <- as.numeric(terra::distance(p1, p2, pairwise = TRUE, unit = "m"))
  } else {
    distances <- sqrt(rowSums((coords[edges[, 1], , drop = FALSE] -
                                 coords[edges[, 2], , drop = FALSE])^2))
  }

  nts <- if (geodynamic) length(timesteps) else 1
  for (step in seq_len(nts)) {
    if (verbose) cat("Calculating point distances for timestep", step, "\n")
    values <- do.call(cbind, lapply(point_list, function(x) x[[step + 2]]))
    habitable <- Reduce(`&`, lapply(point_list, function(x)
      !is.na(x[[step + 2]])))
    costs <- numeric(nrow(edges))
    for (k in seq_len(nrow(edges))) {
      j <- edges[k, 1]  # source
      i <- edges[k, 2]  # destination
      source <- list(index = j, coordinates = coords[j, ],
                     value = values[j, ], habitable = habitable[j])
      dest <- list(index = i, coordinates = coords[i, ],
                   value = values[i, ], habitable = habitable[i])
      cost <- cost_function(source, dest)
      # if is.infinite, the value will remain 0, which equals no connection in the sparseMatrix
      if (is.infinite(cost)) next
      costs[k] <- cost * distances[k]
    }
    distance_local <- Matrix::sparseMatrix(
      i = edges[, 2], j = edges[, 1], x = costs, dims = c(n, n)
    )
    distance_local <- Matrix::drop0(distance_local)
    file_name <- paste0("distances_local_", nts - step, ".rds")
    saveRDS(distance_local, file.path(output_directory, "distances_local",
                                      file_name))

    if (full_dists) {
      outbound <- Matrix::t(distance_local)
      dist_matrix <- gen3sis2:::get_distance_matrix(which(habitable), n,
                                                    outbound@p, outbound@i, outbound@x)
      saveRDS(dist_matrix, file.path(output_directory, "distances_full",
                                     paste0("distances_full_", nts - step,
                                            ".rds")))
    }
  }
  # nothing is returned because the files are saved
  return(invisible(NULL))
}


#' Create gen3sis2 input files from points with optional moving geometry
#'
#' @param point_list Named list of numeric matrices, one per environmental
#'   variable. Each matrix has columns `x`, `y`, followed by one column per
#'   timestep, oldest first. Rows represent stable site IDs. The `x`, `y`
#'   columns are reference coordinates; the `coords` argument is authoritative.
#' @param coords Named list of n-by-2 numeric coordinate matrices (`x`, `y`).
#'   Supply one matrix for static coordinates or one per timestep for dynamic
#'   coordinates, in oldest-to-newest order. Each row represents the same ID.
#' @param edges Named list of two-column matrices containing 1-based site
#'   index pairs. A pair denotes a possible undirected connection; movement
#'   costs are calculated separately for both directions. Supply one matrix
#'   for static topology or one per timestep for dynamic topology.
#' @param cost_function Function `(source, dest)` returning cost per distance
#'   unit (or `Inf` for forbidden movement). Each argument contains `index`,
#'   `coordinates`, `value`, and `habitable`.
#' @param output_directory Directory for `spaces.rds` and distance matrices.
#' @param full_dists Whether to also calculate full shortest-path matrices.
#' @param overwrite_output Whether to replace an existing output directory.
#' @param verbose Print progress.
#' @param duration List with `from`, `to`, `by`, `unit`, matching the number of
#'   environmental time columns. All time-dependent lists follow this order.
#' @param geodynamic `NULL` to infer from changes in environmental values,
#'   coordinates, or topology across timesteps, or a logical override.
#'   `FALSE` uses the first timestep for distances and warns if inputs change.
#' @param crs CRS string, or `""` for Cartesian coordinates without a CRS.
#'   Geographic distances use meters; Euclidean distances use coordinate units.
#' @param ... Additional arguments passed to [gen3sis2::create_spaces()].
#' @return Invisibly returns `NULL` and saves `spaces.rds` and distance matrices.
#' @md
#' @export
create_spaces_points <- function(point_list, coords, edges, cost_function,
                                 output_directory, full_dists = FALSE,
                                 overwrite_output = FALSE, verbose = FALSE,
                                 duration = list(from = 0, to = 0,
                                                 by = 1, unit = "Myr"),
                                 geodynamic = NULL, crs = "", ...) {

  gen3sis2:::create_directories(output_directory, overwrite_output, full_dists)

  timesteps <- paste0(seq(duration$from, duration$to, by = duration$by),
                      duration$unit)
  n <- nrow(coords[[1]])

  compiled_env <- point_list
  for (step in seq_along(timesteps)) {
    # go through all environmental variables and check if any cells are non-habitable
    habitable <- Reduce(`&`, lapply(point_list, function(x)
      !is.na(x[, step + 2])))
    for (name in names(compiled_env)) {
      colnames(compiled_env[[name]])[step + 2] <- timesteps[step]
      compiled_env[[name]][!habitable, step + 2] <- NA
    }
  }

  spaces <- gen3sis2::create_spaces(
    env = compiled_env,
    type = "points",
    duration = duration,
    area = list(extent = NULL,
                total_area = NULL,
                n_sites = n,
                unit = NULL
    ),
    crs = crs,
    cost_function = list(cost_function),
    geodynamic = resolve_spaces_geodynamic(geodynamic, point_list, length(timesteps),
                                           coords, edges),
    type_spec = list(coords = coords, edges = edges),
    ...
  )
  gen3sis2::check_spaces(spaces)
  saveRDS(spaces, file.path(output_directory, "spaces.rds"))

  get_distances_points(spaces, output_directory = output_directory,
                       full_dists = full_dists)

  return(invisible(NULL))
}



#' Resolve whether a space needs distances for every timestep
#'
#' @param geodynamic Logical override or `NULL` to infer from the inputs.
#' @param env List of environmental tables with two reference coordinate
#'   columns followed by one value column per timestep.
#' @param n_steps Number of timesteps to compare.
#' @param coords,edges Optional lists of point coordinates and undirected
#'   edge matrices. A single element is reused across timesteps.
#' @return A logical indicating whether to calculate timestep-specific
#'   distances. An explicit `FALSE` is honored and warns when inputs change.
#' @noRd
resolve_spaces_geodynamic <- function(geodynamic, env, n_steps, coords = NULL,
                                      edges = NULL) {
  if (isTRUE(geodynamic)) return(TRUE)

  same_values <- function(x, y) {
    isTRUE(all.equal(x, y, tolerance = 0, check.attributes = FALSE))
  }
  changes_over_time <- function(x, normalise = identity) {
    if (length(x) < 2) return(FALSE)

    first <- normalise(x[[1]])
    any(vapply(x[-1], function(step) !same_values(first, normalise(step)),
               logical(1)))
  }
  environment_changes <- any(vapply(env, function(x) {
    any(vapply(seq_len(n_steps)[-1], function(step) {
      !same_values(x[, 3], x[, step + 2])
    }, logical(1)))
  }, logical(1)))
  coordinates_change <- changes_over_time(coords)
  topology_changes <- changes_over_time(edges, function(x) {
    x <- as.matrix(x)
    pairs <- unique(cbind(pmin(x[, 1], x[, 2]), pmax(x[, 1], x[, 2])))
    pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
  })

  changes <- c("environmental values" = environment_changes,
               "coordinates" = coordinates_change,
               "topology" = topology_changes)
  if (is.null(geodynamic)) return(any(changes))
  if (identical(geodynamic, FALSE) && any(changes)) {
    warning("geodynamic = FALSE uses first-timestep distances despite changes in ",
            paste(names(changes)[changes], collapse = ", "), ".", call. = FALSE)
  }
  geodynamic
}


#' Reconstruct point movement distances for all timesteps
#'
#' @param spaces A gen3sis2 spaces object, including environmental matrices,
#'   `meta$cost_function`, and point geometry in `meta$type_spec`.
#' @param coords List of n-by-2 coordinate matrices. One element is reused
#'   across timesteps; otherwise supply one per timestep, oldest first.
#' @param edges List of two-column matrices of undirected, 1-based site pairs.
#'   One element is reused across timesteps; otherwise one per timestep.
#' @param cost_function Function `(source, dest)` giving cost per unit distance,
#'   or `Inf` to prohibit movement. Defaults to the function stored in `spaces`.
#' @param output_directory Directory for `distances_local` and `distances_full`.
#' @param full_dists Whether to also compute full shortest-path matrices.
#' @return Invisibly returns `NULL`; writes distance matrices to disk.
#'   Matrix rows are destinations and columns are sources. Geographic distances
#'   use meters; other coordinates use their native units.
#' @export
get_distances_points <- function(spaces,
                                 coords = spaces$meta$type_spec$coords,
                                 edges = spaces$meta$type_spec$edges,
                                 cost_function = spaces$meta$cost_function[[1]],
                                 output_directory,
                                 full_dists = FALSE) {
  n <- spaces$meta$area$n_sites
  crs <- spaces$meta$crs
  nts <- if (isTRUE(spaces$meta$geodynamic)) ncol(spaces$env[[1]]) - 2 else 1

  dir.create(file.path(output_directory, "distances_local"),
             recursive = TRUE, showWarnings = FALSE)
  if (full_dists) {
    dir.create(file.path(output_directory, "distances_full"),
               recursive = TRUE, showWarnings = FALSE)
  }

  for (step in seq_len(nts)) {
    xy <- as.matrix(coords[[if (length(coords) == 1) 1 else step]])
    connections <- as.matrix(edges[[if (length(edges) == 1) 1 else step]])
    connections <- unique(rbind(connections,
                                connections[, 2:1, drop = FALSE]))

    values <- do.call(cbind, lapply(spaces$env, function(x) x[, step + 2]))
    colnames(values) <- names(spaces$env)
    habitable <- stats::complete.cases(values)

    if (nrow(connections) == 0) {
      distances <- numeric()
    } else if (nzchar(crs) && terra::is.lonlat(crs)) {
      p1 <- terra::vect(xy[connections[, 1], , drop = FALSE], crs = crs)
      p2 <- terra::vect(xy[connections[, 2], , drop = FALSE], crs = crs)
      distances <- as.numeric(terra::distance(p1, p2,
                                              pairwise = TRUE, unit = "m"))
    } else {
      distances <- sqrt(rowSums((xy[connections[, 1], , drop = FALSE] -
                                   xy[connections[, 2], , drop = FALSE])^2))
    }

    costs <- numeric(nrow(connections))
    for (k in seq_len(nrow(connections))) {
      j <- connections[k, 1]  # source
      i <- connections[k, 2]  # destination
      source <- list(index = j, coordinates = xy[j, ],
                     value = values[j, ], habitable = habitable[j])
      dest <- list(index = i, coordinates = xy[i, ],
                   value = values[i, ], habitable = habitable[i])
      cost <- cost_function(source, dest)
      if (is.infinite(cost)) next
      costs[k] <- cost * distances[k]
    }

    distance_local <- Matrix::sparseMatrix(
      i = connections[, 2], j = connections[, 1], x = costs,
      dims = c(n, n)
    )
    distance_local <- Matrix::drop0(distance_local)
    index <- nts - step
    saveRDS(distance_local, file.path(output_directory, "distances_local",
                                      paste0("distances_local_", index, ".rds")))

    if (full_dists) {
      outbound <- Matrix::t(distance_local)
      dist_matrix <- gen3sis2:::get_distance_matrix(
        which(habitable), n, outbound@p, outbound@i, outbound@x
      )
      saveRDS(dist_matrix, file.path(output_directory, "distances_full",
                                     paste0("distances_full_", index, ".rds")))
    }
  }

  return(invisible(NULL))
}
