# Fast3VmrMLM 3.0 quantitative SNP screen. Its parallel wrapper reads the
# class-by-component matrix differently. Run the original serial kernel on
# independent ranges, then select loci once with full-precision P values.

open_scan_panel <- function(prefix, model) {
    setPLINKobjInCPP_NCII(paste0(prefix,".bim"), paste0(prefix,".fam"), paste0(prefix,".bed"),
                         model$sampleID, model$match_fa, model$match_mo, model$matchInd)
}

scan_range <- function(prefix, model, start, end, cutoff, file) {
    # Each worker needs its own PLINK reader. Shared file offsets corrupt parallel reads.
    open_scan_panel(prefix,model)
    on.exit(closegenofile_R_NCII())
    stopifnot(openOutfile_single_NCII(FALSE,file,"SNP"))
    result <- mainMarkerInCPP_NCII(as.character(start:end), 0.15, 0, 0.5, "best_guess",
        model$Py, model$varRatioTable, model$obj.noK$XXVX_inv, model$obj.noK$XV, cutoff, TRUE)
    # Index_C starts at zero again at EACH call, including calls using a nonzero first SNP.
    idx <- as.numeric(result$Index_C)
    stopifnot(length(idx)==length(result$MarkerID), all(idx>=0 & idx<=end-start),
              !is.unsorted(idx,strictly=TRUE))
    result$Index_C <- idx+start
    result
}

# The raw CSV contains every marker, including rows filtered by the native screen.
# Only the first header is retained. Stage05 checks all coordinates against the BIM.
merge_scans <- function(files, target, counts) {
    out <- file(target,"wt")
    on.exit(close(out))
    for (i in seq_along(files)) {
        stream <- file(files[i],"rt")
        line <- readLines(stream,n=1L)
        if (i==1L) {
            header <- line
            writeLines(header,out)
        }
        stopifnot(length(line)==1L, identical(line,header))
        n <- 0L
        repeat {
            rows <- readLines(stream,n=65536L)
            if (!length(rows)) break
            writeLines(rows,out)
            n <- n+length(rows)
        }
        close(stream)
        stopifnot(n==counts[i])
    }
}

scan_fast3 <- function(prefix, model, directory, threads, svpal, svrad, markers) {
    target <- file.path(directory,paste0(model$Traitname,"_midresult.csv"))
    stopifnot(!file.exists(target), markers>0L, threads>0L)
    workers <- min(threads,markers)
    cat("FAST3_SCREEN serial kernel, blocks",workers,"maxMissing 0.15 minMAF 0 minMAC 0.5\n")
    if (workers==1L) {
        return(Fast3VmrMLM_Waldtest_NCII(plinkFile=prefix,fitMLMFile=model,
            Outdir=paste0(directory,"/"), svpal=svpal,svpal2=svpal*10,svrad=svrad,
            reselectNum=0,cor_threshold=0,pvalueGene=1.1,scainngParallel=FALSE,nThreads=1L))
    }

    edges <- floor(seq(0,markers,length.out=workers+1L))
    files <- tempfile(rep("fast3_",workers),fileext=".csv")
    parts <- parallel::mclapply(seq_len(workers),function(i) {
        scan_range(prefix,model,edges[i],edges[i+1L]-1,svpal*10,files[i])
    },mc.cores=workers,mc.set.seed=FALSE)
    # mclapply returns errors as values. Never send a partial scan into locus selection.
    for (part in parts) {
        if (inherits(part,"try-error")) stop(as.character(part))
        stopifnot(is.list(part), all(c("MarkerID","CHR","POS","pval","Index_C") %in% names(part)),
                  all(lengths(part)==length(part$Index_C)))
    }
    merge_scans(files,target,diff(edges))
    combine <- function(name) do.call(c,lapply(parts,"[[",name))
    index <- combine("Index_C")
    if (length(index)<=1L) return(as.numeric(index))
    # The native global selector also uses the panel. It runs in the parent process.
    open_scan_panel(prefix,model)
    on.exit(closegenofile_R_NCII())
    selected <- pSelect_cpp_NCII(combine("MarkerID"),character(),combine("CHR"),character(),
        combine("POS"),character(),combine("pval"),index,svpal,svpal*10,svrad,c(20000,50),0,"SNP")
    as.numeric(selected$Index_C)
}
