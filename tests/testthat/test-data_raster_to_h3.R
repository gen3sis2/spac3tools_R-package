h3_extraction_raster <- function() {
  raster <- terra::rast(nrows = 8, ncols = 8, xmin = 3, xmax = 7,
                        ymin = 48, ymax = 52, crs = "EPSG:4326")
  terra::setValues(raster, seq_len(terra::ncell(raster)))
}

test_that("explicit addresses define the same rows regardless of raster order", {
  wide <- h3_extraction_raster()
  narrow <- terra::crop(wide, terra::ext(4.5, 6, 48, 52))
  cells <- c("841fa65ffffffff", "841fb43ffffffff", "841fa29ffffffff")
  rasters <- list(wide = wide, narrow = narrow)
  forward <- data_raster_to_h3(cells, raster_list = rasters)
  reverse <- data_raster_to_h3(cells, raster_list = rev(rasters))

  expect_identical(forward, rev(reverse))
  for (table in forward) {
    expect_identical(table$h3_address, cells)
    expect_identical(names(table), c("h3_address", "ts_1", "x", "y"))
  }
  expect_identical(is.na(forward$wide$ts_1), c(FALSE, TRUE, FALSE))
  expect_identical(is.na(forward$narrow$ts_1), c(TRUE, TRUE, FALSE))
  all_outside <- data_raster_to_h3(cells[2], raster_list = rasters)
  expect_identical(all_outside$wide$h3_address, cells[2])
  expect_true(is.na(all_outside$wide$ts_1))
})

test_that("filename and projected raster inputs retain layer names and geographic coordinates", {
  raster <- h3_extraction_raster()
  stack <- c(raster, raster + 100)
  file <- tempfile(tmpdir = withr::local_tempdir(), fileext = ".tif")
  terra::writeRaster(stack, file)
  cells <- c("841fa29ffffffff", "841fa67ffffffff")
  projected <- terra::project(raster, "EPSG:3857", method = "near")
  out <- data_raster_to_h3(cells, raster_list = list(
    projected = projected, file = file, memory = stack
  ))
  centroids <- h3jsr::cell_to_point(cells)
  expected <- terra::extract(projected, terra::vect(sf::st_transform(centroids, 3857)),
                             ID = FALSE)[[1]]
  expect_equal(out$projected$ts_1, expected)
  expect_equal(unname(as.matrix(out$projected[, c("x", "y")])),
               unname(sf::st_coordinates(centroids)))
  expect_identical(names(out$file), c("h3_address", "ts_1", "ts_2", "x", "y"))
  expect_equal(out$file, out$memory)
  expect_equal(out$file$ts_2 - out$file$ts_1, rep(100, length(cells)))

  terra::crs(raster) <- ""
  expect_error(data_raster_to_h3(cells, raster_list = list(unknown = raster)),
               "unknown.*defined CRS")
})

test_that("resolution-based extraction retains the global H3 grid", {
  raster <- h3_extraction_raster()
  centroid <- data_raster_to_h3(res = 0, raster_list = list(a = raster))$a
  weighted <- data_raster_to_h3(res = 0, raster_list = list(a = raster),
                                method = "area_weighted")$a
  expect_setequal(centroid$h3_address, h3jsr::get_res0())
  expect_identical(weighted$h3_address, centroid$h3_address)
  expect_true(anyNA(centroid$ts_1))
  expect_true(anyNA(weighted$ts_1))
})

test_that("exact H3 extraction matches geometric intersection areas", {
  raster <- h3_extraction_raster()
  missing <- terra::setValues(raster, NA_real_)
  raster_partial <- raster
  raster_partial[terra::cellFromXY(raster, cbind(4.75, 49.75))] <- NA
  cells <- c("841fb43ffffffff", "841fa29ffffffff")
  rasters <- list(a = c(raster, raster_partial, missing))
  result <- data_raster_to_h3(cells, raster_list = rasters, method = "area_weighted")$a
  polygons <- terra::as.polygons(rasters$a, aggregate = FALSE, na.rm = FALSE)
  h3 <- terra::vect(h3jsr::cell_to_polygon(cells[2], simple = FALSE))
  overlaps <- terra::intersect(polygons, h3)
  area <- terra::expanse(overlaps)
  expected <- vapply(as.data.frame(overlaps)[, seq_len(3)], function(values) {
    weighted.mean(values, area, na.rm = TRUE)
  }, numeric(1))

  expect_identical(result$h3_address, cells)
  expect_true(all(is.na(result[1, c("ts_1", "ts_2", "ts_3")])))
  expect_equal(unname(unlist(result[2, c("ts_1", "ts_2")])), unname(expected[1:2]))
  expect_true(is.na(result$ts_3[2]))
  expect_false(isTRUE(all.equal(result$ts_1[2], result$ts_2[2])))
  centroid <- data_raster_to_h3(cells, raster_list = rasters)$a
  expect_false(isTRUE(all.equal(result$ts_1, centroid$ts_1)))
})

test_that("area weighting accounts for unequal geographic raster cell areas", {
  raster <- terra::rast(nrows = 6, ncols = 4, xmin = -30, xmax = 10,
                        ymin = 30, ymax = 90, crs = "EPSG:4326")
  terra::values(raster) <- rep(seq_len(6), each = 4)
  point <- sf::st_sfc(sf::st_point(c(-10, 65)), crs = 4326)
  cell <- h3jsr::point_to_cell(point, res = 0)
  h3 <- terra::vect(h3jsr::cell_to_polygon(cell, simple = FALSE))
  overlaps <- terra::intersect(terra::as.polygons(raster, aggregate = FALSE), h3)
  expected <- weighted.mean(overlaps[[1]][[1]], terra::expanse(overlaps))
  fractions <- terra::extract(raster, h3, exact = TRUE, raw = TRUE)
  fraction_only <- weighted.mean(fractions[, 2], fractions[, "fraction"], na.rm = TRUE)
  result <- data_raster_to_h3(cell, raster_list = list(a = raster),
                              method = "area_weighted")$a$ts_1
  expect_equal(result, expected)
  expect_gt(abs(result - fraction_only), 0.01)
})

test_that("a projected raster can overlap an H3 cell without covering its centre", {
  cell <- "841fa29ffffffff"
  polygon <- terra::vect(sf::st_transform(h3jsr::cell_to_polygon(cell), 3857))
  centre <- sf::st_coordinates(sf::st_transform(h3jsr::cell_to_point(cell), 3857))
  bounds <- terra::ext(polygon)
  raster <- terra::rast(nrows = 2, ncols = 2, crs = "EPSG:3857",
                        xmin = centre[1, 1] + 2000, xmax = bounds$xmax + 2000,
                        ymin = bounds$ymin, ymax = bounds$ymax)
  terra::values(raster) <- c(2, 8, 2, 8)
  overlaps <- terra::intersect(terra::as.polygons(raster, aggregate = FALSE), polygon)
  expected <- weighted.mean(overlaps[[1]][[1]], terra::expanse(overlaps))

  centroid <- data_raster_to_h3(cell, raster_list = list(a = raster))$a
  weighted <- data_raster_to_h3(cell, raster_list = list(a = raster),
                                method = "area_weighted")$a
  expect_true(is.na(centroid$ts_1))
  expect_equal(weighted$ts_1, expected)
  expect_gt(weighted$ts_1, 2)
  expect_lt(weighted$ts_1, 8)
})

test_that("area-weighted H3 extraction handles antimeridian polygons", {
  raster <- terra::rast(nrows = 4, ncols = 360, xmin = -180, xmax = 180,
                        ymin = -2, ymax = 2, crs = "EPSG:4326")
  values <- rep(NA_real_, terra::ncell(raster))
  values[seq(1, length(values), by = 360)] <- 1
  values[seq(360, length(values), by = 360)] <- 3
  terra::values(raster) <- values
  point <- sf::st_sfc(sf::st_point(c(179.99, 0)), crs = 4326)
  cell <- h3jsr::point_to_cell(point, res = 3)
  area <- data_raster_to_h3(cell, raster_list = list(a = raster), method = "area_weighted")$a
  expect_gt(area$ts_1, 1)
  expect_lt(area$ts_1, 3)
})
