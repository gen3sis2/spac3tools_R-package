#' Construct point edges from spatial neighbours
#'
#' @param coords Numeric matrix with two columns (x and y), or a list of such
#'   matrices in timestep order. Row numbers identify sites.
#' @param radius Non-negative maximum distance, inclusive. Use coordinate
#'   units for Cartesian coordinates and metres for longitude/latitude.
#' @param k Positive integer giving the number of neighbours to select per
#'   site, up to the number of other sites. A pair is retained if either site
#'   selects the other. The search chooses among ties at the kth distance.
#' @param crs CRS string shared by all coordinate matrices, or `""` for
#'   Cartesian coordinates. Longitude/latitude search uses spherical distances.
#' @return A two-column integer matrix (`from`, `to`) of undirected, 1-based
#'   site pairs, with each pair listed once. A list of coordinates returns
#'   a list of edge matrices with the same names and order.
#' @details Supply exactly one of `radius` and `k`. An indexed search is
#'   performed independently for each coordinate matrix. Pass the matrix to
#'   `create_spaces_points_static()`, or pass a list of matrices to
#'   `create_spaces_points()`.
#' @examples
#' xy <- rbind(c(0, 0), c(3, 0), c(3, 4))
#' create_point_edges(xy, radius = 4)
#' create_point_edges(list(xy, xy * 2), k = 1)
#' @md
#' @export
create_point_edges <- function(coords, radius = NULL, k = NULL, crs = "") {
  if (is.null(radius) == is.null(k)) {
    stop("Supply exactly one of radius and k.", call. = FALSE)
  }
  if (!is.null(radius) &&
      (!is.numeric(radius) || length(radius) != 1 || !is.finite(radius) || radius < 0)) {
    stop("radius must be a finite non-negative number.", call. = FALSE)
  }
  if (!is.null(k) &&
      (!is.numeric(k) || length(k) != 1 || !is.finite(k) || k < 1 || k != floor(k))) {
    stop("k must be a positive integer.", call. = FALSE)
  }

  lonlat <- nzchar(crs) && terra::is.lonlat(crs)
  if (lonlat && !is.null(radius)) {
    # Use the same sphere as terra's haversine distance.
    earth_radius <- 6378137
    angle <- min(radius / earth_radius, pi)
    radius <- 2 * sin(angle / 2)
    if (radius > 0) radius <- radius + 4 * .Machine$double.eps
  }
  if (is.list(coords)) {
    return(lapply(coords, point_edges_at_timestep, radius = radius, k = k,
                  lonlat = lonlat))
  }
  point_edges_at_timestep(coords, radius, k, lonlat)
}

point_edges_at_timestep <- function(xy, radius, k, lonlat) {
  if (!is.matrix(xy) || !is.numeric(xy) || ncol(xy) != 2 || any(!is.finite(xy))) {
    stop("coords must contain finite numeric x and y coordinates in two-column matrices.",
         call. = FALSE)
  }
  if (lonlat) {
    if (any(abs(xy[, 2]) > 90)) {
      stop("Latitude must be between -90 and 90 degrees.", call. = FALSE)
    }
    longitude <- (xy[, 1] %% 360) * (pi / 180)
    latitude <- xy[, 2] * (pi / 180)
    cos_latitude <- cos(latitude)
    cos_latitude[abs(xy[, 2]) == 90] <- 0
    # Chord distances preserve great-circle distance order on the unit sphere.
    xy <- cbind(cos_latitude * cos(longitude),
                cos_latitude * sin(longitude), sin(latitude))
  }
  n <- nrow(xy)
  if (n < 2) {
    return(cbind(from = integer(), to = integer()))
  }

  if (is.null(radius)) {
    neighbours <- dbscan::kNN(xy, k = min(k, n - 1), sort = FALSE)$id
    from <- rep(seq_len(n), times = ncol(neighbours))
    to <- as.integer(neighbours)
  } else {
    neighbours <- dbscan::frNN(xy, eps = radius, sort = FALSE)$id
    from <- rep(seq_len(n), lengths(neighbours))
    to <- as.integer(unlist(neighbours, use.names = FALSE))
  }

  pairs <- unique(cbind(from = pmin(from, to), to = pmax(from, to)))
  pairs[order(pairs[, 1], pairs[, 2]), , drop = FALSE]
}
