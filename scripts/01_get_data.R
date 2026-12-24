# Discovery: airway package (GSE52778)
# Confirmation: NCBI-processed count tables from GEO (GSE130715, GSE94335)

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(airway)
})
source("R/config.R")
source("R/functions.R")

dir.create("data/raw", showWarnings = FALSE, recursive = TRUE)
dir.create("data/metadata", showWarnings = FALSE, recursive = TRUE)

fetch <- function(url, dest) {
  if (!file.exists(dest)) {
    tmp <- paste0(dest, ".part")
    download.file(url, tmp, mode = "wb", quiet = TRUE, method = "libcurl")
    file.rename(tmp, dest)
  }
  dest
}

read_counts <- function(acc) {
  url <- paste0(
    "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=", acc,
    "&format=file&file=", acc, "_raw_counts_GRCh38.p13_NCBI.tsv.gz"
  )
  path <- fetch(url, file.path("data/raw", paste0(acc, "_counts.tsv.gz")))
  as.matrix(read.delim(gzfile(path), row.names = 1, check.names = FALSE))
}

# Characteristics are stored as "key: value", one line per key
read_geo_meta <- function(acc) {
  url <- sprintf(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/matrix/%s_series_matrix.txt.gz",
    substr(acc, 1, nchar(acc) - 3), acc, acc
  )
  path <- fetch(url, file.path("data/raw", paste0(acc, "_series_matrix.txt.gz")))
  lines <- readLines(gzfile(path))
  get_values <- function(line) gsub('"', "", strsplit(line, "\t")[[1]][-1])

  meta <- data.frame(
    sample = get_values(grep("^!Sample_geo_accession", lines, value = TRUE)[1])
  )
  for (line in grep("^!Sample_characteristics_ch1", lines, value = TRUE)) {
    values <- get_values(line)
    key <- gsub("[^a-z]+", "_", tolower(sub(":.*", "", values[1])))
    meta[[key]] <- sub("^[^:]*: *", "", values)
  }
  meta
}

save_cohort <- function(name, counts, meta) {
  counts <- counts[, meta$sample]
  storage.mode(counts) <- "integer"
  check_alignment(counts, meta)
  saveRDS(list(counts = counts, meta = meta), file.path("data", paste0(name, ".rds")))
  write.csv(meta, file.path("data/metadata", paste0(name, ".csv")), row.names = FALSE)
  message(name, ": ", nrow(counts), " genes, ", ncol(counts), " samples")
}

# GSE52778
data(airway)
save_cohort("GSE52778", assay(airway), data.frame(
  sample = colnames(airway),
  donor = as.character(airway$cell),
  treatment = ifelse(airway$dex == "trt", "steroid", "control")
))

# GSE130715, without the GNAS knock-down samples
geo <- read_geo_meta("GSE130715")
geo <- geo[!grepl("knockdown", geo$treatment_condition), ]
save_cohort("GSE130715", read_counts("GSE130715"), data.frame(
  sample = geo$sample,
  donor = gsub(" ", "", geo$subject_id),
  treatment = ifelse(grepl("budesonide", geo$treatment_condition), "steroid", "control")
))

# GSE94335. The "donor" field is a sample number, so pairs cannot be recovered.
geo <- read_geo_meta("GSE94335")
save_cohort("GSE94335", read_counts("GSE94335"), data.frame(
  sample = geo$sample,
  disease = geo$disease_state,
  treatment = ifelse(geo$treatment == "budesonide", "steroid", "control")
))
