test_that("indexed neighbours agree with exhaustive Euclidean search", {
  withr::local_seed(328)
  xy <- matrix(runif(100), ncol = 2)
  distances <- unname(as.matrix(stats::dist(xy)))
  diag(distances) <- Inf

  for (radius in c(0.1, 0.25, 0.5)) {
    expected <- upper.tri(distances) & distances <= radius
    edges <- create_point_edges(xy, radius = radius)
    observed <- matrix(FALSE, nrow(xy), nrow(xy))
    observed[edges] <- TRUE
    expect_identical(observed, expected)
  }

  for (k in c(1, 4, 12)) {
    nearest <- apply(distances, 1, function(x) order(x)[seq_len(k)])
    directed <- matrix(FALSE, nrow(xy), nrow(xy))
    directed[cbind(rep(seq_len(nrow(xy)), each = k), as.vector(nearest))] <- TRUE
    expected <- upper.tri(distances) & (directed | t(directed))
    edges <- create_point_edges(xy, k = k)
    observed <- matrix(FALSE, nrow(xy), nrow(xy))
    observed[edges] <- TRUE
    expect_identical(observed, expected)
  }
})

test_that("neighbour policy changes reachability on real earthquake locations", {
  quakes <- datasets::quakes
  unique_sites <- !duplicated(quakes[, c("long", "lat")])
  xy <- cbind(x = (quakes$long[unique_sites] + 180) %% 360 - 180,
              y = quakes$lat[unique_sites])
  n <- nrow(xy)
  crs <- "EPSG:4326"
  points <- terra::vect(xy, crs = crs)
  env <- list(depth = cbind(xy, t = quakes$depth[unique_sites]))
  cost <- function(source, dest) 1
  radius_edges <- create_point_edges(xy, radius = 40000, crs = crs)
  knn_edges <- create_point_edges(xy, k = 8, crs = crs)
  root <- withr::local_tempdir()

  build_and_check <- function(edges, name) {
    out <- file.path(root, name)
    create_spaces_points(env, list(xy), list(edges), cost, out, crs = crs,
                         full_dists = TRUE)
    local <- readRDS(file.path(out, "distances_local", "distances_local_0.rds"))
    full <- readRDS(file.path(out, "distances_full", "distances_full_0.rds"))
    weights <- as.numeric(terra::distance(points[edges[, 1], ], points[edges[, 2], ],
                                         pairwise = TRUE))
    graph <- igraph::graph_from_data_frame(as.data.frame(edges), directed = FALSE,
                                          vertices = seq_len(n))

    expect_equal(dim(local), c(n, n))
    expect_equal(Matrix::nnzero(local), 2 * nrow(edges))
    expect_equal(as.numeric(local[edges]), weights)
    expect_equal(as.numeric(local[edges[, 2:1]]), weights)
    expect_equal(unname(as.matrix(full)),
                 unname(igraph::distances(graph, weights = weights)),
                 tolerance = 1e-12)
    list(component_sizes = igraph::components(graph)$csize,
         reachable = mean(is.finite(full[upper.tri(full)])),
         longest_edge = max(weights))
  }

  radius <- build_and_check(radius_edges, "radius")
  knn <- build_and_check(knn_edges, "knn")
  expect_equal(nrow(radius_edges), 5392)
  expect_equal(length(radius$component_sizes), 165)
  expect_equal(sum(radius$component_sizes == 1), 86)
  expect_lt(radius$reachable, 0.1)
  expect_lte(radius$longest_edge, 40000)
  expect_equal(knn$component_sizes, n)
  expect_equal(knn$reachable, 1)
  expect_gt(knn$longest_edge, 500000)
})

test_that("geographic radius edges respect the builder's distance scale", {
  xy <- rbind(c(0, 0), c(1, 0), c(20, 0))
  crs <- "EPSG:4326"
  points <- terra::vect(xy, crs = crs)
  cutoff <- as.numeric(terra::distance(points[1, ], points[2, ], pairwise = TRUE))
  expect_equal(nrow(create_point_edges(xy, radius = cutoff - 0.01, crs = crs)), 0)
  expect_equal(nrow(create_point_edges(xy, radius = cutoff, crs = crs)), 1)
  expect_equal(nrow(create_point_edges(xy, radius = cutoff + 0.01, crs = crs)), 1)
})
