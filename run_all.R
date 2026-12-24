# Rscript run_all.R

run_script <- function(name) {
  rscript <- file.path(R.home("bin"), "Rscript")
  status <- system2(rscript, file.path("scripts", name), stdout = FALSE, stderr = FALSE)
  if (status != 0) {
    stop(name, " failed, run it on its own to see the error", call. = FALSE)
  }
  message("done: ", name)
}

run_script("01_get_data.R")
run_script("02_discovery.R")

# 03 does not depend on 04 and 05, so run them side by side
cl <- parallel::makeCluster(2, outfile = "")
parallel::clusterExport(cl, "run_script")
invisible(parallel::parLapply(
  cl, list("03_robustness.R", c("04_replication.R", "05_pathways.R")),
  function(scripts) for (s in scripts) run_script(s)
))
parallel::stopCluster(cl)

run_script("06_figures.R")
