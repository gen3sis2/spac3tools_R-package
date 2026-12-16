test_that("radius edges include the boundary and exclude self-pairs", {
  xy <- rbind(c(0, 0), c(3, 0), c(3, 4), c(30, 0))
  expected <- cbind(from = c(1L, 2L), to = c(2L, 3L))
  expect_identical(create_point_edges(xy, radius = 4), expected)
  expect_identical(create_point_edges(xy, radius = 4, crs = "EPSG:3857"), expected)
  expect_identical(create_point_edges(xy, radius = 1),
                   cbind(from = integer(), to = integer()))
  expect_identical(create_point_edges(xy[c(1, 1, 2), ], radius = 0),
                   cbind(from = 1L, to = 2L))
})

test_that("k-nearest edges are the undirected union of site choices", {
  xy <- rbind(c(0, 0), c(3, 0), c(3, 4), c(30, 0))
  expect_identical(create_point_edges(xy, k = 1),
                   cbind(from = c(1L, 2L, 2L), to = c(2L, 3L, 4L)))
  expect_equal(nrow(create_point_edges(xy, k = 10)), choose(nrow(xy), 2))
  expect_equal(dim(create_point_edges(xy[1, , drop = FALSE], k = 1)), c(0, 2))

  tied <- create_point_edges(rbind(c(0, 0), c(0, 0), c(0, 0), c(2, 0)), k = 1)
  expect_true(all(tied[, "from"] < tied[, "to"]))
  expect_setequal(as.vector(tied), 1:4)
})

test_that("geographic searches follow spherical distances across the antimeridian", {
  xy <- rbind(c(179.99, 0), c(-179.99, 0), c(-179.92, 0))
  crs <- "EPSG:4326"
  expect_identical(create_point_edges(xy, radius = 3000, crs = crs),
                   cbind(from = 1L, to = 2L))
  expect_identical(create_point_edges(xy, k = 1, crs = crs),
                   cbind(from = c(1L, 2L), to = c(2L, 3L)))
  expect_identical(create_point_edges(rbind(c(-180, 0), c(180, 0)),
                                      radius = 0, crs = crs),
                   cbind(from = 1L, to = 2L))

  withr::local_seed(32)
  xy <- cbind(runif(40, -180, 180), runif(40, -90, 90))
  points <- terra::vect(xy, crs = crs)
  distances <- terra::distance(points, points)
  radius <- 3000000
  expected <- which(upper.tri(distances) & distances <= radius, arr.ind = TRUE)
  expected <- expected[order(expected[, 1], expected[, 2]), , drop = FALSE]
  expect_identical(unname(create_point_edges(xy, radius = radius, crs = crs)),
                   unname(expected))
})

test_that("generated timestep edges work with both point builders", {
  xy <- cbind(x = c(0, 3, 3), y = c(0, 0, 4))
  coords <- list(old = xy, new = xy * 2)
  duration <- list(from = -1, to = 0, by = 1, unit = "Myr")
  env <- list(temperature = cbind(xy, old = 1:3, new = 1:3))
  cost <- function(source, dest) 1
  edges <- create_point_edges(coords, radius = 6)
  manual <- list(old = rbind(c(1, 2), c(1, 3), c(2, 3)), new = rbind(c(1, 2)))
  expect_identical(names(edges), names(coords))

  out <- withr::local_tempdir()
  inferred <- file.path(out, "inferred")
  supplied <- file.path(out, "supplied")
  static <- file.path(out, "static")
  create_spaces_points(env, coords, edges, cost, inferred, duration = duration,
                       full_dists = TRUE)
  create_spaces_points(env, coords, manual, cost, supplied, duration = duration,
                       full_dists = TRUE)
  create_spaces_points_static(lapply(env, as.data.frame), edges$old, cost, static,
                              duration = duration, full_dists = TRUE)

  for (type in c("local", "full")) {
    for (step in 0:1) {
      path <- file.path(paste0("distances_", type),
                        paste0("distances_", type, "_", step, ".rds"))
      expect_identical(readRDS(file.path(inferred, path)), readRDS(file.path(supplied, path)))
    }
    path <- file.path(paste0("distances_", type),
                      paste0("distances_", type, "_"))
    expect_identical(readRDS(file.path(inferred, paste0(path, "1.rds"))),
                     readRDS(file.path(static, paste0(path, "0.rds"))))
  }
})

test_that("empty geographic graphs can be passed to either point builder", {
  xy <- cbind(x = c(0, 1), y = c(0, 0))
  crs <- "EPSG:4326"
  edges <- create_point_edges(xy, radius = 10, crs = crs)
  env <- list(temperature = cbind(xy, t = 1:2))
  cost <- function(source, dest) stop("no edges to evaluate")
  out <- withr::local_tempdir()
  moving <- file.path(out, "moving")
  static <- file.path(out, "static")
  create_spaces_points(env, list(xy), list(edges), cost, moving, crs = crs,
                       full_dists = TRUE)
  create_spaces_points_static(lapply(env, as.data.frame), edges, cost, static,
                              crs = crs, full_dists = TRUE,
                              duration = list(from = 0, to = 0, by = 1, unit = "Myr"))
  for (path in c(moving, static)) {
    local <- readRDS(file.path(path, "distances_local", "distances_local_0.rds"))
    full <- readRDS(file.path(path, "distances_full", "distances_full_0.rds"))
    expect_equal(as.matrix(local), matrix(0, nrow = 2, ncol = 2))
    expect_equal(unname(as.matrix(full)), rbind(c(0, Inf), c(Inf, 0)))
  }
})

test_that("neighbour search validates its arguments", {
  xy <- cbind(1:3, 1:3)
  expect_error(create_point_edges(xy), "exactly one")
  expect_error(create_point_edges(xy, radius = 1, k = 1), "exactly one")
  expect_error(create_point_edges(xy, radius = -1), "non-negative")
  expect_error(create_point_edges(xy, k = 1.5), "positive integer")
  expect_error(create_point_edges(cbind(xy, NA), k = 1), "two-column")
  expect_error(create_point_edges(xy * 100, k = 1, crs = "EPSG:4326"), "Latitude")
})
