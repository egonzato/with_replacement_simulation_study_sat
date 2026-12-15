point_replacement=function(matched,landmark=730,weighted=TRUE){
  # point estimate (log rr) after matching with replacement, without any variance:
  # the same cox model and ridge fallback as analyse_call_replacement(), decided on this matched dataset
  f_std=Surv(time_trial,event)~trt+calendar
  f_ridge=Surv(time_trial,event)~ridge(trt,theta=1)+calendar
  # weights of the analysis: cweight, or all equal to one
  matched$w_fit=if (weighted) matched$cweight else rep(1,nrow(matched))
  # standard fit; a convergence warning switches to the ridge fit, other warnings are ignored
  ridge=FALSE
  model=withCallingHandlers(
    coxph(f_std,data=matched,weights=w_fit),
    warning=function(w){
      if (grepl("coefficient may be infinite|did not converge",conditionMessage(w))) ridge<<-TRUE
      invokeRestart("muffleWarning")
    })
  if (ridge) model=suppressWarnings(coxph(f_ridge,data=matched,weights=w_fit))
  # standardisation over the treated (their weights are 1)
  log(risk_ratio(matched,model=model,treatment="trt",estimand="ATT",landmark=landmark,weight=w_fit)[[1]])
}

nonparametric_bootstrap=function(data,design,ntrt,nctrl,B=200,weighted=c(TRUE,FALSE),landmark=730){
  # non-parametric bootstrap after matching with replacement, as in the main study:
  # resample treated and controls separately (bootstrap_sampler, new ids, so a patient drawn twice
  # counts as two patients), re-match with replacement, refit, recompute the log rr; se = sd of the B log rr
  # one bootstrap sample per b, shared by every method and ratio (as in the main study)
  # design: data frame with one row per analysis, columns method and ratio (Inf = all available controls)
  # no seed: inside the simulation doRNG gives each task its own random stream
  # with replacement the standard bootstrap is not guaranteed to be valid (Abadie & Imbens 2008):
  # it is included as the comparator that practitioners would use
  n_design=nrow(design)
  # log rr per bootstrap sample, analysis and value of weighted (NA = failed); seconds per analysis
  logrrs=array(NA_real_,dim=c(B,n_design,length(weighted)))
  secs=matrix(0,nrow=n_design,ncol=length(weighted))
  for (b in seq_len(B)){
    boot_data=bootstrap_sampler(data=data,treatment=trt,ntrt=ntrt,nctrl=nctrl)
    for (k in seq_len(n_design)){
      t0=proc.time()[["elapsed"]]
      # a failed matching (e.g. no treated matched) gives NA for every value of weighted
      matched=tryCatch(suppressWarnings(matching_call(data=boot_data,ratio=design$ratio[k],methods=design$method[k],
                                                      landmark=landmark,replacement=TRUE)),
                       error=function(e) NULL)
      t_match=proc.time()[["elapsed"]]-t0
      if (is.null(matched)) {secs[k,1]=secs[k,1]+t_match; next}
      # every weight 1 (e.g. ratio 1 with all sets complete): one fit, copied (as in run_matching_methods)
      all_one=all(matched$cweight==1)
      for (w in seq_along(weighted)){
        t0=proc.time()[["elapsed"]]
        logrrs[b,k,w]=if (all_one && w>1) logrrs[b,k,1] else
          tryCatch(point_replacement(matched,landmark=landmark,weighted=weighted[w]),error=function(e) NA_real_)
        # the matching time goes to the first value of weighted, as secs_match in run_matching_methods
        secs[k,w]=secs[k,w]+(proc.time()[["elapsed"]]-t0)+(if (w==1) t_match else 0)
      }
    }
  }
  # one row per analysis and value of weighted
  bind_rows(lapply(seq_len(n_design),function(k){
    bind_rows(lapply(seq_along(weighted),function(w){
      x=logrrs[,k,w]
      # infinite estimates (e.g. no events in one arm of the matched data): counted as failed
      x[!is.finite(x)]=NA_real_
      data.frame(method=design$method[k],ratio=design$ratio[k],weighted=weighted[w],
                 se_npboot=if (sum(!is.na(x))>1) sd(x,na.rm=TRUE) else NA_real_,
                 npboot_failed=sum(is.na(x)),
                 secs_npboot=secs[k,w])
    }))
  }))
}
