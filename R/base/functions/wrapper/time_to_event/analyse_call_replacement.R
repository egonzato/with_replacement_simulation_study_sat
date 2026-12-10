analyse_call_replacement=function(data,landmark=730,weighted=TRUE,B=0){
  # analysis after matching with replacement: point estimate and the three variance versions
  # B>0: also the weighted bootstrap (B perturbations, matched sets kept fixed); B=0 skips it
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
  t0=proc.time()[["elapsed"]]
  out=if (weighted) {
    variance_estimator(data,formula=formula,treatment=trt,patientid=id,clusterid=cluster,
                       weights=cweight,landmark=landmark)
  } else {
    variance_estimator(data,formula=formula,treatment=trt,patientid=id,clusterid=cluster,
                       landmark=landmark)
  }
  secs_analysis=proc.time()[["elapsed"]]-t0
  # weighted bootstrap, same formula (ridge or not) and same weights as the point estimate;
  # no seed: inside the simulation doRNG gives each task its own random stream
  boot=list(se=NA_real_,failed=NA_real_)
  t0=proc.time()[["elapsed"]]
  if (B>0) {
    boot=if (weighted) {
      weighted_bootstrap(data,formula=formula,patientid=id,weights=cweight,B=B,landmark=landmark)
    } else {
      weighted_bootstrap(data,formula=formula,patientid=id,B=B,landmark=landmark)
    }
  }
  secs_boot=proc.time()[["elapsed"]]-t0
  # return
  list(results=out,class=if (ridge) "coxph.penal" else "coxph",
       se_boot=boot$se,boot_failed=boot$failed,
       secs_analysis=secs_analysis,secs_boot=secs_boot)
}
