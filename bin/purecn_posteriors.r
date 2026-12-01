#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
res <- readRDS(args[1])
id <- 1
bm <- res$results[[id]]$SNV.posterior$posteriors
write.table(bm, args[2], sep = "\t", quote = FALSE, row.names = FALSE)