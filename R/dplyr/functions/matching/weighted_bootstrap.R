weighted_bootstrap=function(data=NULL,id=NULL,B=200,seed=181299,f=NULL){
  # tighter tolerance than the default
  ctl=coxph.control(eps=1e-12,toler.chol=1e-13,iter.max=50)
  # get id out
  id_enquo=enquo(id)
  # initialize vector
  logrrs=c()
  # set seed
  set.seed(seed)
  for (b in 1:B){
    # perturb weights
    dfi=data %>% 
      group_by(!!id_enquo) %>% 
      mutate(w_pert=cweight*rexp(1)) %>% 
      ungroup()
    # re-run model with the perturbed weights
    # no robust/cluster needed here: only the point estimates are used
    modeli=coxph(f,weights=w_pert,data=dfi,control=ctl)
    # calculate risk ratio, averaging over treated with the perturbed weights
    rri=risk_ratio(dfi,model=modeli,treatment="trt",estimand="ATT",landmark=730,weight=w_pert)
    logrri=log(rri[[1]])
    # pile up
    logrrs=c(logrrs,logrri)  
  }
  se=sd(logrrs)
  return(se)
}