#!/usr/bin/env Rscript
# GAPIT Kansas primary scan on the shared HD panel.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=9L) stop("Expected panel, phenotype, map, PCs, trait, output, seed, GAPIT library and reader")
source(args[9])
tr <- args[5]
cmap_path <- args[3]
out_dir <- args[6]
set.seed(as.integer(args[7]))
data <- gapit_input(args[1],args[2],args[4],tr,args[8],out_dir)
bim <- data$bim
fam_ids <- data$fam$V2
myY <- data$Y
myCV <- data$CV
gmat <- data$X
rm(data)
setwd(out_dir)

chr_map <- fread(cmap_path, header = FALSE)
chr_to_num <- setNames(as.character(chr_map$V2), as.character(chr_map$V1))
chrom_num <- ifelse(as.character(bim$V1) %in% names(chr_to_num), chr_to_num[as.character(bim$V1)], sub("^[Cc]hr", "", as.character(bim$V1)))
myGM <- data.frame(SNP = bim$V2, Chromosome = as.integer(chrom_num), Position = bim$V4, stringsAsFactors = FALSE)

myGD <- data.frame(Taxa = fam_ids, gmat, check.names = FALSE, stringsAsFactors = FALSE)
colnames(myGD)[-1] <- bim$V2
rm(gmat); gc()

# Kansas is the whole-genome result before the optional regional NYC reruns.
# GAPIT can omit its Kansas CSV when nothing crosses its threshold. Read the
# primary fit directly for both cases, preserving the normal BLINK iterations.
fit <- GAPIT(
  Y = myY, GD = myGD, GM = myGM, CV = myCV,
  model = "Blink", PCA.total = 0,
  file.output = FALSE, Multi_iter = FALSE, Random.model = FALSE,
  Geno.View.output = FALSE, PCA.View.output = FALSE, Phenotype.View = FALSE
)
tab <- fit$GWAS
if (!is.data.frame(tab) || !all(c("SNP", "P.value", "effect") %in% names(tab)) ||
    nrow(tab) != nrow(myGM) || !setequal(tab$SNP, myGM$SNP)) {
  stop("Incomplete GAPIT primary BLINK table")
}
write.csv(tab, paste0("BLINK.Kansas.", tr, ".csv"), row.names = FALSE)
cat("BLINK Kansas primary scan:", nrow(tab), "markers. Check blink_audit.json.\n")
