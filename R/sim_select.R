# Wrapper around readline() so that tests can replace the user's answer
ask_row <- function() {
  return(readline())
}

#' Select simulation output files by matching conditions
#'
#' Queries a simulation log file to find outputs matching specified conditions,
#' then returns paths to either state files or sampled output files. For sampled
#' outputs, you can specify which sampling strategy (all, checkerboard, random 
#' or fixed) to retrieve.
#'
#' @param ... Filter expressions to match against log columns (e.g., `param1 == value1, param2 == value2`).
#'   All conditions must be valid column names in the log file. To get a list of valid conditions, see `sim_vars()`.
#' @param vars Columns allowed to vary among the selected simulations.
#' @param file_type Type of output file to return. One of 
#'   `"sampled"` (default) or `"state"`.
#' @param sampled Sampling methods whose files are returned, one or more of
#'   `"all"` (all habitat cells), `"random"`, `"checkerboard"`
#'   and `"fixed"`. Defaults to `"all"`. Ignored if `file_type = "state"`.
#' @param ignore Columns not treated as static variables. Seed columns
#'   (`origin_seed`, `seed_*`) are always ignored.
#' @param mode How to resolve several combinations of static variables.
#'   `"biggest_sample"` (default) keeps the most frequent one and stops on
#'   ties; `"user_defined"` asks which one to use (if there are several).
#' @param log_file Path to the simulation log CSV file. Defaults to `"output/simulations_log.csv"`.
#'
#' @return A character vector of file paths matching the specified conditions, 
#'   named `<sim_id>_<method>` for sampled files and `<sim_id>` for state files. 
#'   Simulations without the requested file are left out with a warning.
#'
#' @details
#' The function expects the log file to contain columns for each condition as well as
#' `state_file` and `sampled_files` columns. When `file_type = "sampled"`, the `sampled_files`
#' column should contain semicolon-separated paths (e.g., `"path_rand; path_cb; path_all"`).
#'
#' @examples
#' \dontrun{
#' # Get state files for a specific set of conditions
#' sim_select(fragmentation == 0.7, dispersal_dist == 10, file_type = "state")
#'
#' # Get randomly sampled output files
#' sim_select(fragmentation == 0.7, dispersal_dist == 10, file_type = "sampled", sampled = "random")
#' }
#'
#' @importFrom data.table fread
#' @importFrom here here
#' @importFrom stringr str_split str_subset
#' @importFrom magrittr %>%
#' @export
sim_select <- function(
  ...,
  vars = "fragmentation",
  file_type = c("sampled", "state"),
  sampled = "all",
  ignore = c(
    "sim_id",
    "job_id",
    "scenario_key",
    "run_date",
    "project_version",
    "replicate_num"
  ),
  mode = c("biggest_sample", "user_defined"),
  log_file = here::here("output/simulations_log.csv")
) {

  # Validate arguments
  ftype <- match.arg(file_type)
  checkmate::assert_subset(
    sampled, c("all", "checkerboard", "random", "fixed"), empty.ok = FALSE
  )
  mode <- match.arg(mode)

  # Check that log file exists and read it in
  if (!file.exists(log_file)) {
    stop("Log not found.", call. = FALSE)
  }
  log <- data.table::fread(log_file)

  # Check that specified variables and conditions are valid columns in the log
  unused <- setdiff(c(vars, ignore), names(log))
  if (length(unused) > 0) {
    stop(
      "Variables not found in log: ",
      paste(unused, collapse = ", "),
      "\n To see valid variables, use sim_vars().",
      call. = FALSE
    )
  }

  # First, filter matches by the user-specified conditions.
  # If no conditions are specified, we will return all matches.
  matches <- log %>%
    dplyr::filter(...) %>% 
    dplyr::select(
      -dplyr::all_of(setdiff(ignore, "sim_id")), 
      -dplyr::matches("^(seed_|origin_seed$)")
    )
  if (nrow(matches) == 0) stop("No matches found.", call. = FALSE)
  
  # Now we want to filter matches so that the static variables are the same across all returned rows.
  # Whenever we encounter multiple values for a static variable, we will either:
  # mode == "biggest_sample": keep only the most common combination of all static variables;
  # mode == "user_defined": ask the user to specify the wanted combination. Group sizes should still 
  # be printed to help the user make an informed decision.
  static <- matches %>%
    dplyr::select(
      -dplyr::any_of("sim_id"), 
      -dplyr::all_of(vars), 
      -state_file, 
      -sampled_files
    ) %>%
    names()
  combs <- matches %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(static))) %>%
    dplyr::summarise(n = dplyr::n(), .groups = "drop")
  if (mode == "biggest_sample") {
    biggest <- combs %>% dplyr::filter(n == max(n))

    if (nrow(biggest) > 1) {
      cat("Several static-variable combinations tie for the largest sample (n = ",
          max(combs$n), "):\n", sep = "")
      print(biggest, n = Inf, width = Inf)
      stop(
        "Cannot choose between tied combinations. ",
        "Narrow the conditions in `...` or use mode = \"user_defined\".",
        call. = FALSE
      )
    }

    matches <- matches %>%
      dplyr::inner_join(dplyr::select(biggest, -n), by = static)
  } else if (mode == "user_defined") {
    # With a single combination there is nothing to choose
    if (nrow(combs) > 1) {
      cat("Multiple combinations of static variables found:\n")
      print(combs, n = Inf, width = Inf)
      cat("\nPlease specify which combination to use by entering the row number:\n")
      row <- suppressWarnings(as.numeric(ask_row()))
      if (!checkmate::test_int(row, lower = 1, upper = nrow(combs))) {
        stop("Invalid row number.", call. = FALSE)
      }
      matches <- matches %>%
        dplyr::inner_join(dplyr::select(combs[row, ], -n), by = static)
    }
  }


  # Return the requested paths, warning about simulations without such a file
  if (ftype == "state") {
    selected <- lapply(matches$state_file, function(x) x[!is.na(x)])    
    label <- "state"
  } else {
    suffixes <- c(all = "all", checkerboard = "cb", random = "rand", fixed = "fixed")
    pattern <- paste0("_(", paste(suffixes[sampled], collapse = "|"), ")\\.csv$")
    selected <- stringr::str_split(as.character(matches$sampled_files), "; ") %>%
      lapply(str_subset, pattern = pattern)
    label <- paste(sampled, collapse = "/")
  }

  n_missing <- nrow(matches) - sum(lengths(selected) > 0)
  if (n_missing > 0) {
    warning(n_missing, " of ", nrow(matches), " selected simulations have no ",
            label, " file.", call. = FALSE)
  }

  paths <- as.character(unlist(selected))
  if (length(paths) == 0) return(character(0))

  path_names <- sprintf("%04d", rep(matches$sim_id, lengths(selected)))
  if (ftype == "sampled") {
    suffix <- sub(".*_(.*)\\.csv$", "\\1", paths)
    path_names <- paste(path_names, names(suffixes)[match(suffix, suffixes)], sep = "_")
  }
  names(paths) <- path_names
  return(paths)
}


#' List the variables available in the simulation log
#'
#' @param log_file Path to the simulation log.
#' @return Invisibly, the variable names. Called to print names and types.
#' @export
sim_vars <- function(log_file = here::here("output/simulations_log.csv")) {
  if (!file.exists(log_file)) stop("Log not found.", call. = FALSE)
  log <- data.table::fread(log_file)

  vars <- setdiff(names(log), c("state_file", "sampled_files"))
  types <- vapply(vars, function(v) class(log[[v]])[1], character(1))

  cat("Available variables in log:\n")
  cat(paste0("- ", vars, " (", types, ")\n"), sep = "")
  return(invisible(vars))
}


#' Get the IDs of simulations matching conditions
#'
#' @param ... Filter expressions on log columns, e.g. `habitat == 0.15`.
#' @param log_file Path to the simulation log.
#' @return A vector of `sim_id`s. Errors if nothing matches.
#' @export
sim_ids <- function(..., log_file = here::here("output/simulations_log.csv")) {
  if (!file.exists(log_file)) stop("Log not found.", call. = FALSE)
  matches <- data.table::fread(log_file) %>%
    dplyr::filter(...)
  if (nrow(matches) == 0) stop("No matches found.", call. = FALSE)
  return(matches$sim_id)
}
