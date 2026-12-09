analyse_call_replacement=function(data,landmark=730,weighted=TRUE){
  # analysis after matching with replacement: point estimate and the three variance versions
  # same model as in analyse_call(): cox with trt + calendar, ridge on trt if the standard fit does not converge
  f_std=Surv(time_trial,event)~trt+calendar
  f_ridge=Surv(time_trial,event)~ridge(trt,theta=1)+calendar
  # weights used to decide on the fallback, the same as in the analysis
  data$w_fit=if (weighted) data$cweight else rep(1,nrow(data))
  # decide once, on the full matched data, which model to use
  # the same formula is then used in every refit of the variance estimators, so that the
  # variance refers to the estimator that is actually reported
  ridge=tryCatch(
    withCallingHandlers({
      coxph(f_std,data=data,weights=w_fit)
      FALSE
    },
    warning=function(w){
      if (grepl("coefficient may be infinite|did not converge",conditionMessage(w))) {
        stop("convergence_warning")
      }
    }),
    error=function(e){
      if (conditionMessage(e)=="convergence_warning") TRUE else stop(e)
    })
  formula=if (ridge) f_ridge else f_std
  # point estimate and variances (one row per version: a, b, c)
  out=if (weighted) {
    variance_estimator(data,formula=formula,treatment=trt,patientid=id,clusterid=cluster,
                       weights=cweight,landmark=landmark)
  } else {
    variance_estimator(data,formula=formula,treatment=trt,patientid=id,clusterid=cluster,
                       landmark=landmark)
  }
  # return
  list(results=out,class=if (ridge) "coxph.penal" else "coxph")
}
