# Download the data of Robison, Unsworth, & Brewer (2021) from OSF.
# Run from the repository root:  source("R/00_download_data.R")
#
# The whole OSF storage of the project (https://osf.io/n7qa2/) is downloaded
# as one zip file and unpacked into data/, keeping the folder structure of OSF.
# We analyze the four trial files of Experiment 2; their MD5 checksums are
# checked so that everyone works with identical files.

osf_zip_url <- "https://files.osf.io/v1/resources/n7qa2/providers/osfstorage/?zip="
data_dir <- "data"
experiment_2_dir <- file.path(data_dir, "Data", "Experiment 2")

expected_md5 <- c(
  "goal_feedback.csv"     = "3c118b125abf216f6ebd254653834b2d",
  "goal_nofeedback.csv"   = "48d27d5668a54e07e84016a9b850bcec",
  "nogoal_feedback.csv"   = "b612eb15171029e28c84697270d46827",
  "nogoal_nofeedback.csv" = "680f90163a5d31cccb6607c24412fdc0"
)

experiment_2_files_verified <- function() {
  paths <- file.path(experiment_2_dir, names(expected_md5))
  all(file.exists(paths)) && all(unname(tools::md5sum(paths)) == expected_md5)
}

if (experiment_2_files_verified()) {
  message("Experiment 2 data already present and verified; nothing downloaded.")
} else {
  options(timeout = max(300, getOption("timeout")))
  zip_path <- tempfile(fileext = ".zip")
  download.file(osf_zip_url, zip_path, mode = "wb")
  unzip(zip_path, exdir = data_dir)
  unlink(zip_path)
  if (!experiment_2_files_verified()) {
    stop("The downloaded Experiment 2 files do not match the expected checksums.")
  }
  message("Experiment 2 data downloaded to ", experiment_2_dir, " and verified.")
}
