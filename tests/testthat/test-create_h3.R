h3_fixture <- function(values = matrix(1:3, ncol = 1),
                       cells = c("841fa29ffffffff", "841fa67ffffffff", "841fa65ffffffff")) {
  coords <- sf::st_coordinates(h3jsr::cell_to_point(cells))
  list(resistance = data.frame(h3_address = cells, x = coords[, 1],
                               y = coords[, 2], values))
}

read_h3_matrix <- function(path, type, step = 0) {
  folder <- paste0("distances_", type)
  readRDS(file.path(path, folder, paste0(folder, "_", step, ".rds")))
}

test_that("precomputed asymmetric H3 paths agree with runtime paths", {
  env <- h3_fixture()
  cost <- function(source, dest) {
    if (source$index > dest$index) return(Inf)
    dest$value[["resistance"]]
  }
  out <- tempfile(tmpdir = withr::local_tempdir())
  create_spaces_h3(env, cost, out, full_dists = TRUE,
                   duration = list(from = 0, to = 0, by = 1, unit = "Myr"),
                   geodynamic = TRUE)

  xy <- as.matrix(env$resistance[, c("x", "y")])
  d12 <- geosphere::distGeo(xy[1, ], xy[2, ]) * 2
  d23 <- geosphere::distGeo(xy[2, ], xy[3, ]) * 3
  local <- read_h3_matrix(out, "local")
  full <- read_h3_matrix(out, "full")
  expect_s4_class(local, "dgCMatrix")
  expect_equal(unname(as.matrix(local)), rbind(c(0, 0, 0), c(d12, 0, 0), c(0, d23, 0)))
  expect_equal(unname(full), rbind(c(0, d12, d12 + d23), c(Inf, 0, d23), c(Inf, Inf, 0)))

  runtime_dir <- tempfile(tmpdir = withr::local_tempdir())
  create_spaces_h3(env, cost, runtime_dir, geodynamic = TRUE)
  config <- list(directories = list(input = runtime_dir))
  data <- list(space = list(geodynamic = FALSE, coordinates = env$resistance[, c("x", "y")]))
  runtime <- gen3sis2:::setup_distance_matrix(config, data, list(ti = 0))
  expect_identical(runtime$data$distance_matrix, full)
})

test_that("H3 defaults handle one timestep and infer environmental changes", {
  root <- withr::local_tempdir()
  cost <- function(source, dest) dest$value[[1]]
  single <- file.path(root, "single")
  create_spaces_h3(h3_fixture(), cost, single)
  spaces <- readRDS(file.path(single, "spaces.rds"))
  expect_false(spaces$meta$geodynamic)
  expect_equal(spaces$meta$duration, list(from = 0, to = 0, by = 1, unit = "Myr"))
  expect_equal(names(spaces$env$resistance), c("x", "y", "0Myr"))

  dynamic <- file.path(root, "dynamic")
  env <- h3_fixture(cbind(1:3, 2 * (1:3)))
  create_spaces_h3(env, cost, dynamic)
  spaces <- readRDS(file.path(dynamic, "spaces.rds"))
  expect_true(spaces$meta$geodynamic)
  expect_equal(names(spaces$env$resistance), c("x", "y", "-1Myr", "0Myr"))
  expect_equal(as.matrix(read_h3_matrix(dynamic, "local", 0)),
               2 * as.matrix(read_h3_matrix(dynamic, "local", 1)))

  repeated <- file.path(root, "repeated")
  create_spaces_h3(h3_fixture(cbind(1:3, 1:3)), cost, repeated,
                   duration = list(from = -2, to = NA, by = 2, unit = "Myr"),
                   geodynamic = TRUE)
  spaces <- readRDS(file.path(repeated, "spaces.rds"))
  expect_true(spaces$meta$geodynamic)
  expect_equal(spaces$meta$duration$to, 0)
  expect_identical(read_h3_matrix(repeated, "local", 0),
                   read_h3_matrix(repeated, "local", 1))
})

test_that("H3 habitability masks affect paths and explicit static overrides", {
  env <- h3_fixture(cbind(1:3, 1:3))
  env$moisture <- h3_fixture(cbind(1:3, c(1, NA, 3)))[[1]]
  cost <- function(source, dest) {
    if (!source$habitable || !dest$habitable) return(Inf)
    1
  }
  root <- withr::local_tempdir()
  dynamic <- file.path(root, "dynamic")
  create_spaces_h3(env, cost, dynamic, full_dists = TRUE)
  expect_true(readRDS(file.path(dynamic, "spaces.rds"))$meta$geodynamic)
  expect_equal(Matrix::nnzero(read_h3_matrix(dynamic, "local", 1)), 4)
  expect_equal(Matrix::nnzero(read_h3_matrix(dynamic, "local", 0)), 0)
  full <- read_h3_matrix(dynamic, "full", 0)
  expect_identical(rownames(full), c("1", "3"))
  expect_equal(unname(full), rbind(c(0, Inf), c(Inf, 0)))

  static <- file.path(root, "static")
  expect_warning(create_spaces_h3(env, cost, static, geodynamic = FALSE),
                 "changes in environmental values")
  expect_false(readRDS(file.path(static, "spaces.rds"))$meta$geodynamic)
  expect_equal(list.files(file.path(static, "distances_local")), "distances_local_0.rds")
  expect_identical(read_h3_matrix(static, "local"), read_h3_matrix(dynamic, "local", 1))
})

test_that("H3 keeps all sites in sparse matrices, including isolated cells", {
  connected <- c("841fa29ffffffff", "841fa67ffffffff")
  isolated <- "841fb43ffffffff"
  expect_false(isolated %in% unlist(h3jsr::get_disk(connected, 1)))
  root <- withr::local_tempdir()

  for (cells in list(c(connected, isolated), c(isolated, connected),
                     c(connected[1], isolated), isolated)) {
    out <- tempfile(tmpdir = root)
    n <- length(cells)
    create_spaces_h3(h3_fixture(matrix(seq_len(n), ncol = 1), cells),
                     function(source, dest) 1, out, full_dists = TRUE)
    local <- read_h3_matrix(out, "local")
    full <- read_h3_matrix(out, "full")
    expect_equal(dim(local), c(n, n))
    expect_equal(dim(full), c(n, n))
    expect_equal(Matrix::nnzero(local), if (n == 3) 2 else 0)
    index <- which(cells == isolated)
    expect_true(all(is.infinite(full[index, -index])))
  }
})

test_that("a pentagon's geometry is built once for changing timesteps", {
  pentagon <- h3jsr::get_pentagons(res = 4)[[1]][1]
  cells <- c(pentagon, setdiff(h3jsr::get_disk(pentagon, 1)[[1]], pentagon))
  env <- h3_fixture(cbind(seq_along(cells), 2 * seq_along(cells)), cells)
  build_neighbours <- get_h3_neighbours
  builds <- 0
  testthat::local_mocked_bindings(
    get_h3_neighbours = function(...) {
      builds <<- builds + 1
      build_neighbours(...)
    },
    .package = "spac3tools"
  )

  out <- tempfile(tmpdir = withr::local_tempdir())
  create_spaces_h3(env, function(source, dest) dest$value[["resistance"]], out)
  old <- read_h3_matrix(out, "local", 1)
  new <- read_h3_matrix(out, "local", 0)
  expect_equal(builds, 1)
  expect_equal(sum(old[, 1] > 0), 5)
  expect_equal(sum(old[1, ] > 0), 5)
  expect_equal(as.matrix(new), 2 * as.matrix(old))
})

test_that("invalid H3 timestep counts and duplicate addresses fail before writing", {
  out <- tempfile(tmpdir = withr::local_tempdir())
  cost <- function(source, dest) 1
  expect_error(create_spaces_h3(h3_fixture(), cost, out,
                               duration = list(from = -1, to = 0, by = 1, unit = "Myr")),
               "duration must match the timestep columns")
  expect_false(dir.exists(out))

  env <- h3_fixture()
  env[[1]]$h3_address[2] <- env[[1]]$h3_address[1]
  expect_error(create_spaces_h3(env, cost, out), "unique, non-missing addresses")
  expect_false(dir.exists(out))
})
