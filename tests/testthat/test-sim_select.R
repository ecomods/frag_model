library(testthat)
library(data.table)
library(dplyr)
library(stringr)
library(magrittr)
library(here)

source(here("R/sim_select.R"))

# Fixtures ----------------------------------------------------------------

local_log <- function(sampled_files = c("s1_all.csv", "s2_all.csv", "s3_all.csv"),
                      state_file = c("s1.rds", "s2.rds", "s3.rds"),
                      habitat = 0.15,
                      env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".csv", .local_envir = env)
  fwrite(data.table(
    sim_id = 1:3, job_id = "local", scenario_key = c("a", "b", "c"),
    replicate_num = 1L, run_date = "2026-12-29", project_version = 3,
    origin_seed = 43:45, seed_landscape = 101:103, seed_sampling = 201:203,
    fragmentation = c(0.2, 0.5, 0.8), habitat = habitat,
    state_file = state_file, sampled_files = sampled_files
  ), path, na = "NA")
  path
}

# Seed columns ------------------------------------------------------------

test_that("seed columns never split the static-variable groups", {
  expect_identical(
    unname(sim_select(file_type = "state", log_file = local_log())),
    c("s1.rds", "s2.rds", "s3.rds")
  )
})

test_that("conditions can still filter on seed columns", {
  expect_identical(
    unname(sim_select(origin_seed == 44, file_type = "state", log_file = local_log())),
    "s2.rds"
  )
})

# File selection ----------------------------------------------------------

test_that("each sampling method returns only files with its own suffix", {
  suffixes <- c(all = "all", random = "rand", checkerboard = "cb", fixed = "fixed")
  # The folder name contains "_all" to check that patterns are anchored
  files <- sapply(1:3, function(i) {
    paste(sprintf("x_all/s%d_%s.csv", i, suffixes), collapse = "; ")
  })
  path <- local_log(sampled_files = files)

  for (method in names(suffixes)) {
    expect_identical(
      unname(sim_select(sampled = method, log_file = path)),
      sprintf("x_all/s%d_%s.csv", 1:3, suffixes[[method]])
    )
  }
})

test_that("simulations without the requested file are dropped with a warning", {
  path <- local_log(
    sampled_files = c("s1_all.csv", NA, "s3_cb.csv"),
    state_file = c("s1.rds", NA, "s3.rds")
  )
  expect_warning(out <- sim_select(sampled = "all", log_file = path), "2 of 3")
  expect_identical(unname(out), "s1_all.csv")

  expect_warning(out <- sim_select(file_type = "state", log_file = path), "1 of 3")
  expect_identical(unname(out), c("s1.rds", "s3.rds"))
})

test_that("by default, only files sampled from all habitat cells are returned", {
  files <- sprintf("s%1$d_all.csv; s%1$d_rand.csv", 1:3)
  expect_identical(
    unname(sim_select(log_file = local_log(sampled_files = files))),
    sprintf("s%d_all.csv", 1:3)
  )
})

test_that("several sampling methods can be requested at once", {
  files <- sprintf("s%1$d_all.csv; s%1$d_rand.csv", 1:3)
  out <- sim_select(
    sampled = c("all", "random"), log_file = local_log(sampled_files = files)
  )
  expect_identical(unname(out), unlist(strsplit(files, "; ")))
})

test_that("unknown sampling methods error, also next to a valid one", {
  expect_error(sim_select(sampled = c("all", "typo"), log_file = local_log()), "typo")
})

test_that("an empty character vector is returned if no file exists", {
  path <- local_log(sampled_files = rep(NA_character_, 3))
  expect_warning(out <- sim_select(log_file = path), "3 of 3")
  expect_identical(out, character(0))
})

# Biggest-sample mode -----------------------------------------------------

test_that("the most frequent combination of static variables is kept", {
  path <- local_log(habitat = c(0.15, 0.3, 0.3))
  expect_identical(
    unname(sim_select(log_file = path)),
    c("s2_all.csv", "s3_all.csv")
  )
})

test_that("tied combinations raise an error", {
  path <- local_log(habitat = c(0.15, 0.3, 0.45))
  capture.output(
    expect_error(sim_select(log_file = path), "tied combinations")
  )
})

# User-defined mode -------------------------------------------------------

test_that("the combination chosen by the user is returned", {
  path <- local_log(habitat = c(0.15, 0.3, 0.3))
  rlang::local_bindings(ask_row = function() "1", .env = globalenv())
  capture.output(
    out <- sim_select(mode = "user_defined", log_file = path)
  )
  expect_identical(unname(out), "s1_all.csv")
})

test_that("invalid row numbers are rejected", {
  path <- local_log(habitat = c(0.15, 0.3, 0.3))
  answer <- NULL
  rlang::local_bindings(ask_row = function() answer, .env = globalenv())
  for (answer in c("1.5", "0", "3", "abc", "")) {
    capture.output(expect_error(
      sim_select(mode = "user_defined", log_file = path), "Invalid row number"
    ))
  }
})

test_that("a single combination is returned without prompting", {
  rlang::local_bindings(
    ask_row = function() stop("prompted"), .env = globalenv()
  )
  out <- sim_select(mode = "user_defined", log_file = local_log())
  expect_length(out, 3)
})


# Helpers -----------------------------------------------------------------

test_that("sim_ids returns the matching IDs and errors without a match", {
  path <- local_log()
  expect_identical(sim_ids(fragmentation > 0.2, log_file = path), 2:3)
  expect_error(sim_ids(habitat == 1, log_file = path), "No matches")
})

test_that("sim_vars lists queryable columns with one type each", {
  expect_output(vars <- sim_vars(local_log()), "run_date \\(IDate\\)")
  expect_false(any(c("state_file", "sampled_files") %in% vars))
})