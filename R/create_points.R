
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
#' @param geodynamic `NULL` to infer from environmental values, or a logical.
#' @param crs CRS string, or `""` for Cartesian coordinates with no CRS.
#' @param ... Additional arguments for [create_spaces()] (author, source,
#'   description). Area is not used for points.
#' @return Invisibly returns `NULL`; files are written to `output_directory`.
#' @export
create_spaces_points <- function(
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
    geodynamic = geodynamic,
    type_spec = list(connections = "edges"),
    ...
  )
  gen3sis2::check_spaces(gs)
  geodynamic <- gs$meta$geodynamic
  saveRDS(gs, file.path(output_directory, "spaces.rds"))

  # a full edge table is created from the undirected matrix
  # assymmetric dispersal is determined by the cost function instead
  edges <- unique(rbind(as.matrix(edges), as.matrix(edges)[, 2:1]))
  # nzchar rejects empty crs'
  if (nzchar(crs) && terra::is.lonlat(crs)) {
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
                                         outbound@p, outbound@i, outbound@x, Inf)
      saveRDS(dist_matrix, file.path(output_directory, "distances_full",
                                     paste0("distances_full_", nts - step,
                                            ".rds")))
    }
  }
  # nothing is returned because the files are saved
  return(invisible(NULL))
}
