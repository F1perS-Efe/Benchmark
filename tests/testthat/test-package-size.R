test_that("no single packaged data/inst/R file exceeds 5 MB; data/ total < 5 MB", {
  root <- testthat::test_path("..", "..")
  dirs <- file.path(root, c("data", "inst", "R"))
  dirs <- dirs[dir.exists(dirs)]
  skip_if(length(dirs) < 1L)

  files <- unlist(lapply(dirs, function(d) {
    list.files(d, recursive = TRUE, full.names = TRUE)
  }), use.names = FALSE)
  files <- files[file.info(files)$isdir %in% FALSE]
  skip_if(length(files) < 1L)

  sizes <- file.info(files)$size
  expect_true(all(sizes < 5 * 1024^2), info = {
    bad <- files[which(sizes >= 5 * 1024^2)]
    paste(basename(bad), collapse = ", ")
  })

  data_dir <- file.path(root, "data")
  if (dir.exists(data_dir)) {
    data_bytes <- sum(file.info(list.files(data_dir, full.names = TRUE))$size, na.rm = TRUE)
    expect_lt(data_bytes, 5 * 1024^2)
  }
})
