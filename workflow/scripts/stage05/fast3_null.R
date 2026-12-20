# Quantitative Fast3 3.0, intercept only. The public AI kernel updates its input vector.
# Keep the previous two scalars outside the mutable buffer used by each compiled call.
ai_iterations <- function(start, update) {
    stopifnot(length(start)==2L, all(is.finite(start)), start[1]>0, start[2]>=0)
    previous <- as.numeric(start)
    history <- vector("list",20L)
    for (i in 1:20) {
        current <- as.numeric(update(c(previous[1],previous[2])))
        stopifnot(length(current)==2L, all(is.finite(current)))
        # Preserve the package's safeguard for non-positive residual variance.
        if (current[1]<=0) current[1] <- 10
        change <- max(abs(current-previous)/(abs(current)+abs(previous)+0.02))
        status <- if (current[2]<=0) "NONPOSITIVE_G" else if (change<0.02) "CONVERGED" else
            if (max(current)>0.02^(-2)) "LARGE" else "CONTINUE"
        if (i==20L && status %in% c("CONTINUE","CONVERGED")) status <- "ITERATION_LIMIT"
        if (status=="CONVERGED" && current[2]<=1e-4) status <- "SMALL_G"
        if (status=="CONVERGED" && round(current[1],4)==round(current[2],4)) status <- "EQUAL"
        history[[i]] <- data.frame(Round=i,Previous_E=previous[1],Previous_G=previous[2],
                                   E=current[1],G=current[2],Change=change,Status=status)
        previous <- current
        if (status!="CONTINUE") break
    }
    do.call(rbind,history[seq_len(i)])
}

# Use the original initialization, trace settings, AI updates and PCG tolerance.
quantitative_ai <- function(model,kin) {
    n <- length(model$y)
    y <- as.numeric(model$y)
    x <- model$X
    w <- model$W
    stopifnot(n>1, identical(dim(kin),c(n,n)),all(is.finite(kin)),all(is.finite(y)),
              nrow(x)==n,ncol(x)==1L, all(x==1),length(w)==n,all(w==1))
    # Native starting variances are (1,0). Only the first score correction can be nonzero.
    start <- c(1,0)
    coef <- getCoefficients_preKin_NCII(y,x,diag(n),start,500L,1e-5,FALSE,w)
    score <- getAIScore_q_preKin_NCII(y,x,diag(n),kin,coef$Sigma_iY,coef$Sigma_iX,
                                     coef$cov,30L,500L,1e-5,0.0025,FALSE,w,start)
    first <- c(max(0,1+(score$YPA0PY-score$Trace[1])/n),0)
    ai_iterations(first,function(tau) {
        sigma <- kin*tau[2]+diag(tau[1],n)
        coef <- getCoefficients_preKin_NCII(y,x,sigma,tau,500L,1e-5,FALSE,w)
        fit <- fitglmmaiRPCG_q_preKin_NCII(y,x,sigma,kin,tau,coef$Sigma_iY,coef$Sigma_iX,
                                           coef$cov,30L,500L,1e-5,0.02,0.0025,FALSE,w)
        fit$tau
    })
}

# Re-evaluate the original quantitative null-model quantities at the accepted pair of variances.
at_variances <- function(model,kin,theta) {
    y <- as.numeric(model$y)
    x <- model$X
    n <- length(y)
    sigma <- kin*theta[2]+diag(theta[1],n)
    fit <- getCoefficients_preKin_NCII(y,x,sigma,theta,500L,1e-5,FALSE,model$W)
    mu <- fit$eta
    residual <- y-mu
    model$theta <- theta
    model$coefficients <- fit$alpha
    model$linear.predictors <- mu
    model$fitted.values <- mu
    model$Y <- mu+residual
    model$residuals <- residual
    model$cov <- fit$cov
    model$Sigma_iX <- fit$Sigma_iX

    # Same single-intercept score projection as the package, using the new residual precision.
    w <- rep(1/theta[1],n)
    weighted <- t(x*w)
    info <- weighted %*% x
    inverse <- solve(info)
    projection <- x %*% inverse
    model$obj.noK <- structure(list(XV=weighted,XVX=info,XXVX_inv=projection,XVX_inv=inverse,
       S_a=colSums(x*as.numeric(residual)),XVX_inv_XV=projection*w,V=w),class="SA_NULL")
    model$Py <- getPy_preKin_NCII(sigma,fit$cov,fit$Sigma_iX,500L,1e-5,
                                   as.numeric(model$Y),FALSE,model$W,theta)
    model
}

# A native HE fit is never promoted to a formal hit by a second calculation.
checked_null <- function(model,kinship,fallback,outdir) {
    obs <- as.integer(model$matchInd)+1L
    kin <- as.matrix(data.table::fread(kinship,header=TRUE))[obs,obs,drop=FALSE]
    stopifnot(is.logical(model$converged),length(model$converged)==1,!is.na(model$converged))
    history <- quantitative_ai(model,kin)
    last <- tail(history,1)
    native <- as.numeric(model$theta)
    if (!model$converged) {
        decision <- "HE_NATIVE"
    } else if (last$Status!="CONVERGED") {
        decision <- "HE_AFTER_AI"
        model <- fallback()
    } else {
        decision <- "AI_CHECKED"
        model <- at_variances(model,kin,c(last$E,last$G))
    }
    history$Decision <- decision
    history$Native_E <- native[1]
    history$Native_G <- native[2]
    history$Applied_E <- model$theta[1]
    history$Applied_G <- model$theta[2]
    write.table(history,file.path(outdir,"null_fit.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    cat("FAST3_NULL",decision,"rounds",last$Round,"change",last$Change,
        "status",last$Status,"applied",model$theta,"\n")
    model
}
