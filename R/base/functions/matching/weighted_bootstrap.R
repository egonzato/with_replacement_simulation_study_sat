weighted_bootstrap=function(data,formula,patientid,B=200,seed=NULL,weights=NULL,landmark=730,treatment=trt){
  # tighter tolerance than the default
  ctl=coxph.control(eps=1e-12,toler.chol=1e-13,iter.max=50)
  environment(formula)=environment()
  # get variables out
  id_quo=enquo(patientid); w_quo=enquo(weights); trt_name=as_name(enquo(treatment))
  if (quo_is_missing(id_quo)) stop("patientid must be supplied (one weight per patient)")
  # analysis weight (e.g. cweight), 1 if none
  data$w_orig=if (quo_is_null(w_quo)) 1 else pull(data,!!w_quo)
  # only set a seed when asked: inside the simulation doRNG already gives each task its own stream
  if (!is.null(seed)) set.seed(seed)
  logrrs=rep(NA_real_,B)
  for (b in 1:B){
    # perturb weights
    dfi=data %>% 
      group_by(!!id_quo) %>% 
      mutate(xi=rexp(1)) %>% 
      ungroup() %>%
      mutate(w_pert=w_orig*xi)
    # re-run model with the perturbed weights
    logrrs[b]=tryCatch({
      modeli=coxph(formula,weights=w_pert,data=dfi,control=ctl)
      log(risk_ratio(dfi,model=modeli,treatment=trt_name,estimand="ATT",
                     landmark=landmark,weight=w_pert)[[1]])
    },error=function(e) NA_real_)
  }
  list(se=sd(logrrs,na.rm=TRUE),failed=sum(is.na(logrrs)),logrrs=logrrs)
}