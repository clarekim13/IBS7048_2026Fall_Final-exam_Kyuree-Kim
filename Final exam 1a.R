## 0. Packages: install Biostrings if it is missing
if (!requireNamespace("Biostrings", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("Biostrings", update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages(library(Biostrings))

## 1. Where the data files are (change this line if needed)
data_dir <- "C:/Users/user/Downloads"

rds_file   <- file.path(data_dir, "exam_data.rds")
fasta_file <- file.path(data_dir, "asv.fasta")
files <- c(rds_file, fasta_file)
if (!all(file.exists(files))) {
  stop("Cannot find: ", paste(files[!file.exists(files)], collapse = ", "),
       "\nCheck data_dir and the exact file names.")
}

## 2. Read the data
d    <- readRDS(rds_file)
dna  <- readDNAStringSet(fasta_file)
cnt  <- d$counts      # samples in rows, ASVs in columns
meta <- d$metadata
tax  <- d$taxonomy
cat("Sequences read from FASTA:", length(dna), "\n")

## 3. Are IDs unique in each object?
ids <- list(counts_samples = rownames(cnt),
            metadata       = rownames(meta),
            counts_ASVs    = colnames(cnt),
            taxonomy       = rownames(tax),
            fasta          = names(dna))
id_check <- data.frame(
  object  = names(ids),
  n       = sapply(ids, length),
  unique  = sapply(ids, function(x) !anyDuplicated(x)),
  missing = sapply(ids, function(x) sum(is.na(x) | x == ""))
)
print(id_check, row.names = FALSE)

## 4. Do IDs match across files?
match_check <- data.frame(
  comparison = c("counts rows vs metadata",
                 "counts cols vs taxonomy",
                 "counts cols vs FASTA"),
  same_set   = c(setequal(rownames(cnt), rownames(meta)),
                 setequal(colnames(cnt), rownames(tax)),
                 setequal(colnames(cnt), names(dna))),
  same_order = c(identical(rownames(cnt), rownames(meta)),
                 identical(colnames(cnt), rownames(tax)),
                 identical(colnames(cnt), names(dna)))
)
print(match_check, row.names = FALSE)
stopifnot(all(match_check$same_set))

## Same IDs, different order -> reorder everything by ID
meta <- meta[rownames(cnt), , drop = FALSE]
tax  <- tax[colnames(cnt), , drop = FALSE]
dna  <- dna[colnames(cnt)]
stopifnot(identical(rownames(cnt), rownames(meta)),
          identical(colnames(cnt), rownames(tax)),
          identical(colnames(cnt), names(dna)))
cat("All objects now in the same ID order.\n")

## 5. Dimensions and read depth
cat("Count table:", nrow(cnt), "samples x", ncol(cnt), "ASVs;",
    sum(cnt), "reads in total\n")
cat("Any NA:", anyNA(cnt),
    "| ASVs with 0 reads:", sum(colSums(cnt) == 0),
    "| samples with 0 reads:", sum(rowSums(cnt) == 0), "\n")

meta$depth <- rowSums(cnt)
cat("Reads per sample: min", min(meta$depth),
    "(", rownames(meta)[which.min(meta$depth)], ")",
    "- max", max(meta$depth),
    "(", rownames(meta)[which.max(meta$depth)], ")",
    "- median", median(meta$depth), "\n")

## 6. Diet-by-batch table
print(addmargins(table(Diet = meta$diet, Batch = meta$batch)))

## Depth by diet and batch (for the confounding comment)
print(aggregate(depth ~ diet + batch, data = meta,
                FUN = function(x) c(n = length(x), median = median(x),
                                    min = min(x), max = max(x))))

