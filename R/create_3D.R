#' Create gen3sis2 inputs for a regular three-dimensional grid
#'
#' @param voxel_list Named list of numeric matrices, one per environmental
#'   variable, with one row per voxel and one column per timestep (oldest first).
#'   Rows follow expand.grid(x = x, y = y, z = z): x varies fastest.
#'   Use NA for uninhabitable voxels. Do not remove rows or include coordinates.
#' @param x,y,z Numeric vectors of regularly spaced voxel-center coordinates
#'   along each axis, in the same Cartesian distance unit.
#' @param cost_function Function (source, dest) returning a positive cost per
#'   coordinate unit, or Inf to forbid a transition. Arguments contain index,
#'   coordinates (x, y, z), value (named environmental vector), and habitable.
#' @param output_directory Directory for spaces.rds and distance matrices.
#' @param directions Neighborhood size: 6 (faces), 18 (faces and edges),
#'   or 26 (faces, edges and corners).
#' @param duration List with from, to, by and unit, matching timestep columns.
#' @param geodynamic Logical override or NULL to infer from changes in
#'   environmental values or habitability. FALSE uses first-timestep distances
#'   and warns if the environment changes.
#' @param full_dists Whether to precompute full shortest-path matrices.
#' @param overwrite_output Whether to replace an existing output directory.
#' @param verbose Print progress.
#' @param ... Additional arguments passed to create_spaces().
#' @return Invisibly returns NULL; writes gen3sis2 input files.
#' @export
create_spaces_3D <- function(voxel_list, x, y, z, cost_function,
                             output_directory, directions = 6,
                             duration = list(from = 0, to = 0, by = 1,
                                             unit = "Myr"),
                             geodynamic = NULL, full_dists = FALSE,
                             overwrite_output = FALSE, verbose = FALSE, ...) {
  timesteps <- paste0(seq(duration$from, duration$to, by = duration$by),
                      duration$unit)
  coords <- as.matrix(expand.grid(x = x, y = y, z = z))
  n <- nrow(coords)

  # Harmonize habitat masks and retain two reference coordinate columns.
  habitable <- Reduce(`&`, lapply(voxel_list, function(v) !is.na(v)))
  compiled_env <- lapply(voxel_list, function(v) {
    v[!habitable] <- NA_real_
    v <- cbind(coords[, 1:2, drop = FALSE], v)
    colnames(v) <- c("x", "y", timesteps)
    rownames(v) <- seq_len(n)
    return(v)
  })

  spaces <- gen3sis2::create_spaces(
    env = compiled_env, type = "3D", duration = duration,
    area = list(extent = c(xmin = min(x), xmax = max(x),
                           ymin = min(y), ymax = max(y)),
                total_area = NULL, n_sites = n, unit = NULL),
    crs = "", cost_function = list(cost_function),
    geodynamic = resolve_spaces_geodynamic(geodynamic, compiled_env, length(timesteps)),
    type_spec = list(x = x, y = y, z = z, directions = directions), ...
  )
  check_spaces(spaces)
  gen3sis2:::create_directories(output_directory, overwrite_output, full_dists)
  saveRDS(spaces, file.path(output_directory, "spaces.rds"))
  get_distances_3D(spaces, output_directory = output_directory,
                   full_dists = full_dists, verbose = verbose)
  return(invisible(NULL))
}

#' Reconstruct movement matrices for a three-dimensional grid
#'
#' @param spaces A 3D gen3sis2 spaces object, as returned by readRDS().
#' @param cost_function Movement cost function; defaults to the stored function.
#' @param output_directory Directory for local and optional full matrices.
#' @param full_dists Whether to compute full shortest-path matrices.
#' @param verbose Print progress.
#' @return Invisibly returns NULL; writes distance matrices using reverse
#'   timestep numbering. Static spaces use the first timestep only.
#'   Local matrices use [destination, source]. Full matrices use
#'   [source, destination], with rows and columns named by habitable site ID.
#' @export
get_distances_3D <- function(spaces,
                             cost_function = spaces$meta$cost_function[[1]],
                             output_directory, full_dists = FALSE,
                             verbose = FALSE) {
  spec <- spaces$meta$type_spec
  coords <- as.matrix(expand.grid(x = spec$x, y = spec$y, z = spec$z))
  grid_dim <- lengths(spec[c("x", "y", "z")])
  n <- nrow(coords)
  nts <- if (spaces$meta$geodynamic) ncol(spaces$env[[1]]) - 2 else 1

  dir.create(file.path(output_directory, "distances_local"),
             recursive = TRUE, showWarnings = FALSE)
  if (full_dists) {
    dir.create(file.path(output_directory, "distances_full"),
               recursive = TRUE, showWarnings = FALSE)
  }

  for (step in seq_len(nts)) {
    if (verbose) message("Calculating distances for timestep ", step)
    values <- do.call(cbind, lapply(spaces$env, function(v) v[, step + 2]))
    colnames(values) <- names(spaces$env)
    habitable <- stats::complete.cases(values)

    distance_local <- get_local_distances_3D(
      coords, grid_dim, values, habitable, cost_function, spec$directions
    )
    index <- nts - step
    saveRDS(distance_local, file.path(output_directory, "distances_local",
                                      paste0("distances_local_", index, ".rds")))

    if (full_dists) {
      # Match setup_distance_matrix() in simulation.R.
      dist_matrix <- gen3sis2:::get_distance_matrix(which(habitable), n,
                                         distance_local@p, distance_local@i,
                                         distance_local@x
                                         )
      saveRDS(dist_matrix, file.path(output_directory, "distances_full",
                                     paste0("distances_full_", index, ".rds")))
      rm(dist_matrix)
      gc()
    }
  }
  return(invisible(NULL))
}


#' Calculate local movement costs for a regular three-dimensional grid
#'
#' @param coords Numeric n-by-3 matrix of voxel-center coordinates (x, y, z).
#' @param grid_dim Grid dimensions (nx, ny, nz), with x varying fastest.
#' @param values Numeric matrix of voxel-by-environment values for one timestep.
#' @param habitable Logical vector indicating habitable voxels in cell order.
#' @param cost_function Function (source, dest) returning cost per coordinate
#'   unit, or Inf for forbidden movement.
#' @param directions Neighborhood size: 6, 18 or 26. Diagonal connections may
#'   cross impermeable corners; use 6 to prevent this.
#' @return Sparse n-by-n movement-cost matrix indexed [destination, source].
#' @noRd
get_local_distances_3D <- function(coords, grid_dim, values, habitable,
                                   cost_function, directions = 6) {
  n <- nrow(coords)
  ids <- array(seq_len(n), dim = grid_dim)
  offsets <- as.matrix(expand.grid(x = -1:1, y = -1:1, z = -1:1))
  offsets <- offsets[rowSums(abs(offsets)) > 0, , drop = FALSE]
  offsets <- switch(as.character(directions),
                    "6" = offsets[rowSums(abs(offsets)) == 1, , drop = FALSE],
                    "18" = offsets[rowSums(abs(offsets)) <= 2, , drop = FALSE],
                    "26" = offsets,
                    stop("directions must be 6, 18 or 26"))

  # Retain environmental names even when there is only one variable.
  site_values <- lapply(seq_len(n), function(i) {
    stats::setNames(values[i, ], colnames(values))
  })
  connections <- vector("list", nrow(offsets))
  for (k in seq_len(nrow(offsets))) {
    offset <- offsets[k, ]
    if (any(grid_dim <= abs(offset))) next

    # Restrict source indices to those whose neighbors stay inside the grid.
    a <- lapply(seq_along(grid_dim), function(d) {
      seq_len(grid_dim[d] - abs(offset[d])) + max(0, -offset[d])
    })
    b <- Map(`+`, a, as.list(offset))
    from <- as.vector(ids[a[[1]], a[[2]], a[[3]], drop = FALSE])
    to <- as.vector(ids[b[[1]], b[[2]], b[[3]], drop = FALSE])
    distances <- sqrt(rowSums((coords[to, , drop = FALSE] -
                                 coords[from, , drop = FALSE])^2))
    costs <- numeric(length(from))

    for (j in seq_along(from)) {
      s <- from[j]
      d <- to[j]
      source <- list(index = s, coordinates = coords[s, ],
                     value = site_values[[s]], habitable = habitable[s])
      dest <- list(index = d, coordinates = coords[d, ],
                   value = site_values[[d]], habitable = habitable[d])
      cost <- cost_function(source, dest)
      if (cost == Inf) next
      costs[j] <- cost * distances[j]
    }
    keep <- costs != 0
    connections[[k]] <- cbind(i = to[keep], j = from[keep], x = costs[keep])
  }

  connections <- do.call(rbind, connections)
  if (is.null(connections)) connections <- matrix(numeric(), ncol = 3)
  distance_local <- Matrix::sparseMatrix(
    i = connections[, 1], j = connections[, 2], x = connections[, 3],
    dims = c(n, n)
  )
  return(distance_local)
}
