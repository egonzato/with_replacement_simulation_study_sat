theta_minus=function(data=NULL,formula=NULL,treatment=trt,weights=NULL,
                     cluster=NULL,landmark=730){
  # tighter tolerance than the default, the same control as in inf_jack()
  ctl=coxph.control(eps=1e-12,toler.chol=1e-13,iter.max=50)
  # coxph looks for data and weights in the environment of the formula (usually the global one):
  # point it to this function, so that the local data and weights are found
  environment(formula)=environment()
  # capture the column names given as symbols
  treatment=as_name(enquo(treatment))
  weights_quo=enquo(weights)
  # grouping vector: the column given in cluster, or one group per row if cluster is NULL
  cluster_quo=enquo(cluster)
  group=if (quo_is_null(cluster_quo)) seq_len(nrow(data)) else data %>% pull(!!cluster_quo)
  # weights used in the analysis, all equal to one if not given (same as in inf_jack())
  data$w_orig=if (quo_is_null(weights_quo)) rep(1,nrow(data)) else data %>% pull(!!weights_quo)
  # groups to delete, one at a time
  groups=unique(group)
  # vector for the results, one value per group, in the same order as groups
  logrrs=rep(NA_real_,length(groups))
  # loop
  for (j in seq_along(groups)){
    # delete all rows of group j
    dfj=data[group!=groups[j],,drop=FALSE]
    # refit on the remaining rows with the original weights, recompute log rr
    # tryCatch: a failed refit gives NA instead of stopping the loop
    logrrs[j]=tryCatch({
      modelj=coxph(formula,weights=w_orig,data=dfj,control=ctl)
      log(risk_ratio(dfj,model=modelj,treatment=treatment,
                     estimand="ATT",landmark=landmark,weight=w_orig)[[1]])
    }, error=function(err) NA_real_)
  }
  # return
  return(list(group=groups,logrr=logrrs,failed=sum(is.na(logrrs))))
}
