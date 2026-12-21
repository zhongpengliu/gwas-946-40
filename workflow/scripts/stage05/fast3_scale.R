# Diagnostic after scanning. Use the same fitted sample order, K, transformation
# and trace seed at the original SD, SD 10 and SD 1. The returned values never enter Fast3's selection.
paired_scale <- function(fit,raw,kin,seed,decision,estimate=quantitative_ai) {
    y <- as.numeric(fit$y)
    n <- length(y)
    stopifnot(length(raw)==n,n>1,all(is.finite(raw)),is.finite(sd(y)),sd(y)>0,
              identical(dim(kin),c(n,n)),all(is.finite(kin)))
    rank_int <- var(raw)<=0.1
    expected <- if (rank_int) qnorm((rank(raw)-0.5)/n) else raw
    expected <- expected-mean(expected)
    stopifnot(max(abs(y-expected))<1e-8*max(1,sd(y)))

    run <- function(multiplier) {
        model <- list(y=y*multiplier,X=fit$X,W=fit$W)
        set.seed(seed)
        history <- estimate(model,kin)
        last <- tail(history,1)
        fraction <- if (last$Status=="CONVERGED") last$G/(last$E+last$G) else NA_real_
        list(status=last$Status,rounds=last$Round,first=history$G[1],
             e=last$E,g=last$G,fraction=fraction)
    }
    a <- run(1)
    b <- run(10/sd(y))
    stress <- run(1/sd(y))
    changed <- length(unique(c(a$status,b$status,stress$status)))>1
    status <- if (a$status!=b$status) "SCALE_SENSITIVE" else if (a$status=="CONVERGED")
        "BOTH_CONVERGED" else "BOTH_UNRESOLVED"
    data.frame(Decision=decision,Status=status,N=n,Seed=seed,Input_Variance=var(raw),
        Transform=if (rank_int) "RANK_INT" else "CENTERED",Original_SD=sd(y),Target_SD=10,
        Original_Status=a$status,Original_Rounds=a$rounds,Original_First_G=a$first,
        Original_E=a$e,Original_G=a$g,Original_Fraction=a$fraction,
        SD10_Status=b$status,SD10_Rounds=b$rounds,SD10_First_G=b$first,
        SD10_E=b$e,SD10_G=b$g,SD10_Fraction=b$fraction,Fraction_Delta=b$fraction-a$fraction,
        SD1_Status=stress$status,SD1_Rounds=stress$rounds,SD1_First_G=stress$first,
        SD1_E=stress$e,SD1_G=stress$g,SD1_Fraction=stress$fraction,
        Path_Change=if (changed) "YES" else "NO")
}

scale_report <- function(fit,phe_path,kin_path,outdir,seed,path) {
    phe <- read.csv(phe_path,colClasses=c("character","numeric"),check.names=FALSE)
    obs <- which(is.finite(phe[,2]))
    kin <- as.matrix(data.table::fread(kin_path,header=TRUE))
    stopifnot(!anyDuplicated(phe[,1]),identical(colnames(kin),phe[,1]),nrow(kin)==nrow(phe),
              identical(as.integer(fit$matchInd)+1L,obs))
    decision <- unique(read.delim(file.path(outdir,"null_fit.tsv"))$Decision)
    stopifnot(length(decision)==1L,decision %in% c("AI_CHECKED","HE_AFTER_AI","HE_NATIVE"))
    d <- paired_scale(fit,phe[obs,2],kin[obs,obs],seed,decision)
    write.table(data.frame(Trait=names(phe)[2],d),path,sep="\t",quote=FALSE,row.names=FALSE)
}
