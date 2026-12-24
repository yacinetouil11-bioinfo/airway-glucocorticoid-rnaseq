Sys.setenv(PROJECT_ROOT = normalizePath("."))
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)
