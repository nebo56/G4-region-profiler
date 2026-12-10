# pqsfinder (default settings, both strands) on the + strand region sequence.
# Usage: Rscript pqsfinder.R <workdir> <chrom> <start0>
# Reads <workdir>/plus.fa, writes <workdir>/pqsfinder.tsv in genome coordinates (0-based).
suppressMessages({library(pqsfinder); library(Biostrings)})
args <- commandArgs(trailingOnly = TRUE)
wd <- args[1]; chrom <- args[2]; off <- as.numeric(args[3])
s <- readDNAStringSet(file.path(wd, "plus.fa"))[[1]]
p <- pqsfinder(s)
df <- data.frame(chr = chrom, start = start(p) - 1 + off, end = end(p) + off,
                 name = paste0("pqs_", score(p)), score = pmin(1000, score(p) * 10),
                 strand = as.character(strand(p)), raw = score(p))
write.table(df, file.path(wd, "pqsfinder.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("pqsfinder", as.character(packageVersion("pqsfinder")), ":", nrow(df), "PQS; strands:",
    paste(names(table(df$strand)), table(df$strand)), "\n")
