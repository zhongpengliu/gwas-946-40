#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(Fast3VmrMLM))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4 || length(args) > 10) stop("Usage: run_fast3_qtn.R <geno_prefix> <phe_csv> <out_dir> <n_threads> [svpal] [svrad] [svmlod] [seed=2026] [full|original] [out-scale]")
fileGen <- args[1]; filePhe <- args[2]; fileOut <- args[3]; nThreads <- as.integer(args[4])
svpal <- if (length(args) >= 5) as.numeric(args[5]) else 0.01
svrad <- if (length(args) >= 6) as.numeric(args[6]) else 2e4
svmlod <- if (length(args) >= 7) as.numeric(args[7]) else 3
seed <- if (length(args) >= 8) as.integer(args[8]) else 2026L
mode <- if (length(args) >= 9) match.arg(args[9],c("full","original")) else "full"
stopifnot(as.character(packageVersion("Fast3VmrMLM"))=="3.0", nThreads>=1)
if (!dir.exists(fileOut)) stopifnot(dir.create(fileOut, recursive=TRUE))
if (length(list.files(fileOut,all.files=TRUE,no..=TRUE))) stop("Fast3 output is not empty")
fileOut <- paste0(normalizePath(fileOut),"/")
set.seed(seed)

if (mode=="original") {
    Fast3VmrMLM(fileGen=fileGen, filePhe=filePhe, fileKin=NULL, filePS=NULL,
                fileOut=fileOut, genoType="SNP", trait=1, svpal=svpal, svrad=svrad,
                svmlod=svmlod, nThreads=nThreads, DrawPlot=FALSE)
} else {
    script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
    source(file.path(dirname(normalizePath(script)),"fast3_calibration.R"))
    source(file.path(dirname(normalizePath(script)),"fast3_null.R"))
    source(file.path(dirname(normalizePath(script)),"fast3_scan.R"))
    # Preserve the native fit as the comparison. Later AI failures use the package's HE routine.
    kin <- file.path(fileOut,"preKinship.csv")
    native_fit <- function(he=FALSE) {
        dest <- fileOut
        if (he) {
            dest <- file.path(fileOut,"he_fallback","")
            stopifnot(dir.create(dest))
        }
        fitNULLMLM_Fast3V_NCII(plinkFile=fileGen, phenoFile=filePhe, trait=1,
            population="nature", covPedigree=FALSE, nThreads=nThreads, numMarkers=200,
            outputPrefix=dest, SampleMarkersforGRM=FALSE, SampleMarkersforGRMNum=1e6,
            intergenic=FALSE, boundary=0, HEregression=TRUE, HEregressionOnly=he,
            KinshipDir=if (he) kin else NULL, filemidresult="NULL", pvalueGene=1.1)
    }
    cat("FAST3_PILOT_BEGIN\n")
    original <- native_fit()
    stopifnot(file.exists(kin))
    model <- checked_null(original,kin,function() native_fit(TRUE),fileOut)
    cat("FAST3_PILOT_END\n")
    result <- calibrate_full(fileGen,filePhe,model,kin,nThreads)
    report_calibration(result,original$varRatioTable,fileOut)
    model$varRatioTable <- result$table

    chosen <- scan_fast3(fileGen,model,fileOut,nThreads,svpal,svrad,result$markers)
    hits <- Fast3VmrMLM_EbayesEM_NCII(plinkFile=fileGen, fitMLMFile=model, trait=1,
        SelectIndex_C=chosen, nThreads=nThreads, svmlod=svmlod, EM_limit_Q=c(100,0),
        fileOut=fileOut, DrawPlot=FALSE)
}

if (length(args)==10L) {
    if (mode=="full") {
        source(file.path(dirname(normalizePath(script)),"fast3_scale.R"))
        scale_report(original,filePhe,kin,fileOut,seed,args[10])
    } else {
        trait <- names(read.csv(filePhe,nrows=0,check.names=FALSE))[2]
        write.table(data.frame(Trait=trait,Decision="NATIVE_CONTROL",Status="NOT_RUN_ORIGINAL"),
                    args[10],sep="\t",quote=FALSE,row.names=FALSE)
    }
}
cat("FAST3_QTN_DONE\n")
