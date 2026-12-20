# Fast3VmrMLM 3.0, quantitative SNP model. The screen still receives the entire BED.
# Decode only observed samples. Every byte holds four genotypes, least significant first.
marker_support <- function(path, first, last, samples, observed, classes) {
    width <- ceiling(samples/4)
    count <- last-first+1
    stopifnot(length(classes)==count, all(observed>=1 & observed<=samples), !anyDuplicated(observed))
    stream <- file(path, "rb")
    on.exit(close(stream))
    stopifnot(identical(readBin(stream,"raw",3), as.raw(c(108,27,1))))
    seek(stream, 3+(first-1)*width)
    bytes <- as.integer(readBin(stream, "raw", width*count))
    stopifnot(length(bytes)==width*count)

    # A four-bit mask per byte selects genotypes for the current phenotype.
    mask <- numeric(width*4)
    mask[observed] <- 1
    mask <- as.vector(crossprod(c(1,2,4,8), matrix(mask,4)))
    offsets <- bytes + 1L + as.integer(mask*256)
    selected <- outer(0:15, c(1,2,4,8), function(x,k) x %/% k %% 2)
    calls <- outer(0:255, c(1,4,16,64), function(x,k) x %/% k %% 4)
    number <- function(code) {
        lookup <- as.integer((calls==code) %*% t(selected))
        colSums(matrix(lookup[offsets], width))
    }
    a <- number(0)
    b <- number(3)
    # A and D have zero sample cross-product at equal homozygote counts.
    a>0 & b>0 & (classes==2 | (classes==3 & number(2)>0 & a!=b))
}

# Pool marker sums in BIM order, independent of worker completion order.
pool_ratios <- function(blocks) {
    fields <- c("A","D","AD")
    stopifnot(nrow(blocks)>0, all(is.finite(as.matrix(blocks[,fields]))),
              all(blocks$Used>=0 & blocks$Used<=blocks$Eligible))
    by_chr <- aggregate(cbind(Eligible,Used,A,D,AD) ~ Class+Chr, blocks, sum)
    rows <- lapply(sort(unique(blocks$Class), decreasing=TRUE), function(k) {
        b <- by_chr[by_chr$Class==k,]
        n <- sum(b$Used)
        if (n<1) stop("No estimable calibration markers for Fast3 class ", k)
        totals <- colSums(b[,fields])
        means <- totals/n
        if (means["A"]<=0 || (k==3 && means["D"]<=0)) stop("Invalid Fast3 variance ratios")
        delta <- vapply(fields, function(f) {
            keep <- b$Used < n
            if (!any(keep)) return(NA_real_)
            max(abs((totals[f]-b[[f]][keep])/(n-b$Used[keep])-means[f]))
        }, numeric(1))
        names(delta) <- paste0("MaxDropChr", fields)
        data.frame(Class=k, Eligible=sum(b$Eligible), Used=n, t(means), t(delta), row.names=NULL)
    })
    totals <- do.call(rbind, rows)
    ratios <- as.matrix(totals[,fields])
    if (nrow(ratios)==1) ratios <- rbind(ratios,ratios)
    list(table=unname(ratios), summary=totals, chromosomes=by_chr)
}


# Keep the upstream per-marker calculation, but request a fixed, complete block.
# A package CV or "iterations finished" line here is not a stopping decision.
native_block <- function(model, sigma, idx, kind) {
    n <- length(idx)
    ratio <- VarianceRatio_preKin_NCII(sigma, model$cov, model$Sigma_iX, model$X,
        idx-1L, n, n, model$obj.noK$XXVX_inv, model$obj.noK$XV, 500, 1e-5,
        0.001, 0.01, kind, FALSE, model$W, model$theta)
    total <- function(x) {
        if (length(x)!=n || any(!is.finite(x))) stop("Incomplete or non-finite Fast3 ratio block")
        sum(x)
    }
    c(A=total(ratio$gamma_ratio_a),
      D=if (kind==3) total(ratio$gamma_ratio_d) else 0,
      AD=if (kind==3) total(ratio$gamma_ratio_ad) else 0)
}

calibrate_full <- function(prefix, phenotype, model, kinship, threads) {
    # Re-open the native marker arrays once. Forked workers share these read-only pages.
    fam <- read.table(paste0(prefix,".fam"), colClasses="character", comment.char="", quote="")
    phe <- read.csv(phenotype, colClasses="character", check.names=FALSE)
    obs <- as.integer(model$matchInd)+1L
    kin <- as.matrix(data.table::fread(kinship, header=TRUE))
    stopifnot(identical(fam[[2]], phe[[1]]), identical(colnames(kin), fam[[2]]),
              nrow(kin)==nrow(fam), identical(which(!is.na(phe[[2]])), obs),
              ncol(model$X)==1, all(model$X==1), length(model$theta)==2,
              all(is.finite(model$theta)), model$theta[1]>0, model$theta[2]>=0)
    sigma <- kin[obs,obs]*model$theta[2] + diag(model$theta[1],length(obs))
    chrom <- data.table::fread(paste0(prefix,".bim"), header=FALSE, select=1L)[[1]]
    m <- length(chrom)
    stopifnot(m>0, file.size(paste0(prefix,".bed"))==3+m*ceiling(nrow(fam)/4))
    setgeno_preKin_NCII(prefix, model$sampleListwithGeno_IndexGeno_0, model$match_fa,
                        model$match_mo, 2, 0:(m-1L), model$matchInd)
    on.exit(closeGenoFile_plink_preKin_NCII())
    classes <- as.vector(getn_elements_preKin_NCII())
    mac <- as.vector(getMACVec_preKin_NCII())
    stopifnot(length(classes)==m, length(mac)==m, all(classes %in% 1:3), all(is.finite(mac)))
    eligible <- mac>20 & mac<max(mac)
    if (!any(eligible)) eligible <- mac>0 & mac<=max(mac)

    # Keep chromosome boundaries so deletions can be checked without a new fit.
    starts <- which(c(TRUE, diff(chrom)!=0))
    starts <- sort(unique(c(starts, seq.int(1L,m,by=16384L))))
    ends <- c(starts[-1L]-1L,m)
    block <- function(j) {
        rows <- starts[j]:ends[j]
        kind <- classes[rows]
        valid <- marker_support(paste0(prefix,".bed"), starts[j], ends[j],
                                nrow(fam), obs, kind)
        records <- lapply(intersect(c(3,2), kind), function(k) {
            take <- kind==k & eligible[rows]
            idx <- rows[take & valid]
            total <- c(A=0,D=0,AD=0)
            if (length(idx)) total <- native_block(model, sigma, idx, k)
            data.frame(Chr=chrom[rows[1]], Class=k, Eligible=sum(take), Used=length(idx), t(total))
        })
        do.call(rbind, records)
    }
    cat("FAST3_FIXED_BLOCKS_BEGIN",length(starts),"blocks. Fixed counts, no CV stopping.\n")
    data.table::setDTthreads(1L)
    parts <- parallel::mclapply(seq_along(starts), block, mc.cores=min(threads,length(starts)),
                                mc.set.seed=FALSE)
    failed <- which(vapply(parts, inherits, logical(1), "try-error"))
    if (length(failed)) stop(parts[[failed[1]]])
    sums <- do.call(rbind, parts)
    if (is.null(sums) || sum(sums$Eligible)!=sum(eligible & classes>1))
        stop("Missing Fast3 calibration blocks")
    out <- pool_ratios(sums)
    out$markers <- m
    # Match the native table layout for a constant-marker class, when present.
    if (any(classes==1) && nrow(out$summary)==2)
        out$table <- rbind(out$table,out$table[2,])
    stopifnot(identical(dim(model$varRatioTable), dim(out$table)))
    out
}

report_calibration <- function(result, pilot, directory) {
    detail <- result$summary
    pilot <- pilot[seq_len(nrow(detail)),,drop=FALSE]
    colnames(pilot) <- c("PilotA","PilotD","PilotAD")
    write.table(cbind(detail,pilot),file.path(directory,"calibration.tsv"),sep="\t",
                row.names=FALSE,quote=FALSE)
    write.table(result$chromosomes,file.path(directory,"chromosome_sums.tsv"),sep="\t",
                row.names=FALSE,quote=FALSE)
    cat("FAST3_FULL_CALIBRATION\n")
    print(detail, row.names=FALSE)
    if (any(detail$Used<200)) cat("FAST3_DIAGNOSTIC GAMMA_FEW_MARKERS\n")
    # A 5% leave-one-chromosome shift is a report flag, never an exclusion rule.
    sensitive <- with(detail, MaxDropChrA > .05*A |
        (Class==3 & (MaxDropChrD > .05*D | MaxDropChrAD > .05*pmax(abs(AD),sqrt(A*D)))))
    if (any(sensitive,na.rm=TRUE)) cat("FAST3_DIAGNOSTIC GAMMA_CHR_SENSITIVE\n")
    cat("The final Grammar-gamma is ", result$table, "\n")
}
