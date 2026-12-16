point_fixture <- function() {
  coords <- cbind(x = c(0, 3, 3, 3), y = c(0, 0, 4, 0.1))
  list(
    coords = coords,
    edges = rbind(c(1, 2), c(2, 3)),
    env = list(temperature = cbind(coords, old = 1:4)),
    duration = list(from = -1, to = 0, by = 1, unit = "Myr")
  )
}

read_point_matrix <- function(path, step, type = "local") {
  readRDS(file.path(path, paste0("distances_", type),
                    paste0("distances_", type, "_", step, ".rds")))
}

test_that("single-timestep points infer static and can write full distances", {
  f <- point_fixture()
  cost <- function(source, dest) if (source$index > dest$index) 2 else 1
  moving <- tempfile(tmpdir = withr::local_tempdir())
  static <- tempfile(tmpdir = withr::local_tempdir())

  create_spaces_points(f$env, list(f$coords), list(f$edges), cost, moving,
                       full_dists = TRUE)
  create_spaces_points_static(lapply(f$env, as.data.frame), f$edges, cost, static,
                              full_dists = TRUE,
                              duration = list(from = 0, to = 0, by = 1, unit = "Myr"))

  local <- rbind(c(0, 6, 0, 0), c(3, 0, 8, 0), c(0, 4, 0, 0), c(0, 0, 0, 0))
  full <- rbind(c(0, 6, 14, Inf), c(3, 0, 8, Inf),
                c(7, 4, 0, Inf), c(Inf, Inf, Inf, 0))
  for (out in c(moving, static)) {
    expect_false(readRDS(file.path(out, "spaces.rds"))$meta$geodynamic)
    matrix <- read_point_matrix(out, 0)
    expect_s4_class(matrix, "dgCMatrix")
    expect_equal(as.matrix(matrix), local)
    expect_equal(unname(as.matrix(read_point_matrix(out, 0, "full"))), full)
  }
})

test_that("changing environmental values produce timestep-specific distances", {
  f <- point_fixture()
  f$env$temperature <- cbind(f$env$temperature, new = c(4, 5, 6, 7))
  cost <- function(source, dest) dest$value[["temperature"]]
  moving <- tempfile(tmpdir = withr::local_tempdir())
  static <- tempfile(tmpdir = withr::local_tempdir())
  create_spaces_points(f$env, list(f$coords), list(f$edges), cost, moving,
                       duration = f$duration, full_dists = TRUE)
  # The static callback receives environmental values by position.
  create_spaces_points_static(lapply(f$env, as.data.frame), f$edges,
                              function(source, dest) dest$value[[1]], static,
                              duration = f$duration, full_dists = TRUE)

  old <- rbind(c(0, 3, 0, 0), c(6, 0, 8, 0), c(0, 12, 0, 0), c(0, 0, 0, 0))
  new <- rbind(c(0, 12, 0, 0), c(15, 0, 20, 0), c(0, 24, 0, 0), c(0, 0, 0, 0))
  for (out in c(moving, static)) {
    expect_true(readRDS(file.path(out, "spaces.rds"))$meta$geodynamic)
    expect_equal(as.matrix(read_point_matrix(out, 1)), old)
    expect_equal(as.matrix(read_point_matrix(out, 0)), new)
    expect_equal(read_point_matrix(out, 1, "full")[3, 1], 18)
    expect_equal(read_point_matrix(out, 0, "full")[3, 1], 39)
  }
})

test_that("changes in habitability are reflected in timestep-specific costs", {
  f <- point_fixture()
  f$env$temperature <- cbind(f$env$temperature, new = c(1, NA, 3, 4))
  out <- tempfile(tmpdir = withr::local_tempdir())
  create_spaces_points(f$env, list(f$coords), list(f$edges),
                       function(source, dest) {
                         if (source$habitable && dest$habitable) 1 else Inf
                       }, out, duration = f$duration)

  expect_true(readRDS(file.path(out, "spaces.rds"))$meta$geodynamic)
  expect_equal(Matrix::nnzero(read_point_matrix(out, 1)), 4)
  expect_equal(Matrix::nnzero(read_point_matrix(out, 0)), 0)
})

test_that("coordinate and topology changes are detected independently", {
  f <- point_fixture()
  f$env$temperature <- cbind(f$env$temperature, new = 1:4)
  out <- withr::local_tempdir()
  cost <- function(source, dest) 1

  moved <- file.path(out, "moved")
  create_spaces_points(f$env, list(f$coords, f$coords * 2), list(f$edges),
                       cost, moved, duration = f$duration)
  expect_true(readRDS(file.path(moved, "spaces.rds"))$meta$geodynamic)
  expect_equal(as.matrix(read_point_matrix(moved, 0)),
               2 * as.matrix(read_point_matrix(moved, 1)))

  rewired <- file.path(out, "rewired")
  create_spaces_points(f$env, list(f$coords), list(f$edges, matrix(c(1, 3), nrow = 1)),
                       cost, rewired, duration = f$duration)
  expect_true(readRDS(file.path(rewired, "spaces.rds"))$meta$geodynamic)
  expected <- matrix(0, nrow = 4, ncol = 4)
  expected[1, 3] <- expected[3, 1] <- 5
  expect_equal(as.matrix(read_point_matrix(rewired, 0)), expected)
})

test_that("explicit geodynamic values override inference", {
  f <- point_fixture()
  f$env$temperature <- cbind(f$env$temperature, new = 1:4)
  out <- withr::local_tempdir()
  cost <- function(source, dest) 1
  local_files <- function(path) list.files(file.path(path, "distances_local"))

  same_edges <- rbind(f$edges[2:1, 2:1], f$edges[1, ])
  inferred <- file.path(out, "inferred")
  create_spaces_points(f$env, list(f$coords, f$coords), list(f$edges, same_edges),
                       cost, inferred, duration = f$duration)
  expect_false(readRDS(file.path(inferred, "spaces.rds"))$meta$geodynamic)
  expect_equal(local_files(inferred), "distances_local_0.rds")

  dynamic <- file.path(out, "dynamic")
  create_spaces_points(f$env, list(f$coords), list(f$edges), cost, dynamic,
                       duration = f$duration, geodynamic = TRUE)
  expect_true(readRDS(file.path(dynamic, "spaces.rds"))$meta$geodynamic)
  expect_equal(local_files(dynamic), paste0("distances_local_", 0:1, ".rds"))

  f$env$temperature[, "new"] <- 4:7
  static <- file.path(out, "static")
  expect_warning(
    create_spaces_points(f$env, list(f$coords, f$coords * 2),
                         list(f$edges, matrix(c(1, 3), nrow = 1)), cost, static,
                         duration = f$duration, geodynamic = FALSE),
    "changes in environmental values, coordinates, topology"
  )
  expect_false(readRDS(file.path(static, "spaces.rds"))$meta$geodynamic)
  expect_equal(local_files(static), "distances_local_0.rds")
  expect_equal(read_point_matrix(static, 0), read_point_matrix(dynamic, 1))

  static_builder <- file.path(out, "static-builder")
  expect_warning(
    create_spaces_points_static(lapply(f$env, as.data.frame), f$edges, cost,
                                static_builder, duration = f$duration,
                                geodynamic = FALSE),
    "changes in environmental values"
  )
  expect_false(readRDS(file.path(static_builder, "spaces.rds"))$meta$geodynamic)
  expect_equal(local_files(static_builder), "distances_local_0.rds")
  expect_equal(read_point_matrix(static_builder, 0), read_point_matrix(dynamic, 1))
})
