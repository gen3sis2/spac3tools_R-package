read_3D_matrix <- function(path, type, step = 0) {
  folder <- paste0("distances_", type)
  readRDS(file.path(path, folder, paste0(folder, "_", step, ".rds")))
}

test_that("3D neighbourhoods match an independent grid adjacency calculation", {
  x <- c(0, 2, 4)
  y <- c(0, 3, 6)
  z <- c(0, 5, 10)
  coords <- as.matrix(expand.grid(x = x, y = y, z = z))
  n <- nrow(coords)
  env <- list(temperature = matrix(1, nrow = n, ncol = 1))
  offsets <- lapply(seq_len(3), function(axis) {
    abs(outer(coords[, axis], coords[, axis], "-")) / c(2, 3, 5)[axis]
  })
  neighbours <- Reduce(`&`, lapply(offsets, function(x) x <= 1))
  axes_changed <- Reduce(`+`, offsets)
  expected_lengths <- unname(as.matrix(stats::dist(coords)))
  root <- withr::local_tempdir()

  for (directions in c(6, 18, 26)) {
    out <- file.path(root, paste0("grid-", directions))
    create_spaces_3D(env, x, y, z, function(source, dest) 1, out,
                     directions = directions)
    local <- read_3D_matrix(out, "local")
    expected <- expected_lengths * neighbours *
      (axes_changed <= match(directions, c(6, 18, 26)))
    expect_s4_class(local, "dgCMatrix")
    expect_equal(as.matrix(local), expected)
    expect_equal(sum(local[, 14] != 0), directions)
    expect_false(dir.exists(file.path(out, "distances_full")))
  }
})

test_that("asymmetric full 3D distances agree with gen3sis2's runtime calculation", {
  env <- list(resistance = matrix(c(1, 2, 4), ncol = 1))
  cost <- function(source, dest) {
    if (source$coordinates[["z"]] > dest$coordinates[["z"]]) return(Inf)
    dest$value[["resistance"]]
  }
  out <- tempfile(tmpdir = withr::local_tempdir())
  create_spaces_3D(env, 0, 0, c(0, 2, 4), cost, out, full_dists = TRUE)
  local <- read_3D_matrix(out, "local")
  full <- read_3D_matrix(out, "full")
  spaces <- readRDS(file.path(out, "spaces.rds"))

  expect_false(spaces$meta$geodynamic)
  expect_identical(spaces$meta$type, "3D")
  expect_equal(spaces$meta$area$n_sites, 3)
  expect_equal(spaces$meta$type_spec$z, c(0, 2, 4))
  expect_equal(as.matrix(local), rbind(c(0, 0, 0), c(4, 0, 0), c(0, 8, 0)))
  expect_equal(unname(full), rbind(c(0, 4, 12), c(Inf, 0, 8), c(Inf, Inf, 0)))

  rebuilt <- tempfile(tmpdir = withr::local_tempdir())
  get_distances_3D(spaces, output_directory = rebuilt)
  config <- list(directories = list(input = rebuilt))
  data <- list(space = list(geodynamic = FALSE, coordinates = spaces$env[[1]][, 1:2]))
  runtime <- gen3sis2:::setup_distance_matrix(config, data, list(ti = 0))
  expect_identical(read_3D_matrix(rebuilt, "local"), local)
  expect_identical(runtime$data$distance_matrix, full)
})

test_that("3D environmental changes trigger timestep-specific movement costs", {
  env <- list(resistance = cbind(c(1, 2), c(3, 4)))
  cost <- function(source, dest) dest$value[[1]]
  duration <- list(from = -1, to = 0, by = 1, unit = "Myr")
  root <- withr::local_tempdir()
  dynamic <- file.path(root, "dynamic")
  static <- file.path(root, "static")
  create_spaces_3D(env, c(0, 2), 0, 0, cost, dynamic, duration = duration)
  expect_true(readRDS(file.path(dynamic, "spaces.rds"))$meta$geodynamic)
  expect_equal(as.matrix(read_3D_matrix(dynamic, "local", 1)),
               rbind(c(0, 2), c(4, 0)))
  expect_equal(as.matrix(read_3D_matrix(dynamic, "local", 0)),
               rbind(c(0, 6), c(8, 0)))

  expect_warning(
    create_spaces_3D(env, c(0, 2), 0, 0, cost, static, duration = duration,
                     geodynamic = FALSE),
    "changes in environmental values"
  )
  expect_false(readRDS(file.path(static, "spaces.rds"))$meta$geodynamic)
  expect_equal(list.files(file.path(static, "distances_local")), "distances_local_0.rds")
  expect_identical(read_3D_matrix(static, "local"), read_3D_matrix(dynamic, "local", 1))
})

test_that("a missing variable masks the whole voxel and removes its paths", {
  env <- list(temperature = cbind(c(10, 11, 12), c(10, 11, 12)),
              moisture = cbind(c(1, 1, 1), c(1, NA, 1)))
  cost <- function(source, dest) {
    if (!source$habitable || !dest$habitable) return(Inf)
    dest$value[["moisture"]]
  }
  out <- tempfile(tmpdir = withr::local_tempdir())
  create_spaces_3D(env, 0:2, 0, 0, cost, out, full_dists = TRUE,
                   duration = list(from = -1, to = 0, by = 1, unit = "Myr"))
  spaces <- readRDS(file.path(out, "spaces.rds"))
  expect_true(spaces$meta$geodynamic)
  expect_true(is.na(spaces$env$temperature["2", "0Myr"]))
  expect_equal(Matrix::nnzero(read_3D_matrix(out, "local", 1)), 4)
  expect_equal(Matrix::nnzero(read_3D_matrix(out, "local", 0)), 0)
  expect_equal(read_3D_matrix(out, "full", 1)["1", "3"], 2)
  full <- read_3D_matrix(out, "full", 0)
  expect_identical(rownames(full), c("1", "3"))
  expect_equal(unname(full), rbind(c(0, Inf), c(Inf, 0)))
})

test_that("diagonal neighbourhoods can cross a blocked corner", {
  env <- list(temperature = matrix(c(1, NA, NA, 1)))
  cost <- function(source, dest) {
    if (source$habitable && dest$habitable) 1 else Inf
  }
  root <- withr::local_tempdir()
  faces <- file.path(root, "faces")
  diagonals <- file.path(root, "diagonals")
  create_spaces_3D(env, c(0, 3), c(0, 4), 0, cost, faces,
                   directions = 6, full_dists = TRUE)
  create_spaces_3D(env, c(0, 3), c(0, 4), 0, cost, diagonals,
                   directions = 18, full_dists = TRUE)

  expect_equal(read_3D_matrix(faces, "full")["1", "4"], Inf)
  expect_equal(read_3D_matrix(diagonals, "local")[4, 1], 5)
  expect_equal(read_3D_matrix(diagonals, "full")["1", "4"], 5)
})

test_that("3D spaces can contain a single voxel or no habitable voxels", {
  root <- withr::local_tempdir()
  for (value in list(1, NA_real_)) {
    out <- tempfile(tmpdir = root)
    env <- list(temperature = matrix(value))
    create_spaces_3D(env, 0, 0, 0, function(source, dest) stop("unexpected edge"),
                     out, directions = 26, full_dists = TRUE)
    expect_equal(as.matrix(read_3D_matrix(out, "local")), matrix(0))
    n <- as.integer(!is.na(value))
    expect_equal(dim(read_3D_matrix(out, "full")), c(n, n))
  }
})
