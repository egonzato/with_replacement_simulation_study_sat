inf_jack=function(data=NULL,formula=NULL,treatment=trt,
                  weights=NULL,patientid=NULL,clusterid=NULL,
                  landmark=730,e=1e-5){
  # tighter tolerance than the default, so that changes of order e are not lost in the convergence error
  # the same control is used in the original fit and in every refit
  ctl=coxph.control(eps=1e-12,toler.chol=1e-13,iter.max=50)
  # coxph looks for data and weights in the environment of the formula (usually the global one):
  # point it to this function, so that the local data, w_orig and w_pert are found
  environment(formula)=environment()
  # weights used in the analysis, all equal to one if not given
  # [[ ]] returns a vector also when data is a tibble ([, ] would return a one-column tibble)
  # capture the column names given as symbols
  treatment=as_name(enquo(treatment))       # coefficient names and risk_ratio() need a string
  weights_quo=enquo(weights)
  patient=data %>% pull(!!enquo(patientid))
  cluster=data %>% pull(!!enquo(clusterid))
  n=nrow(data)
  data$w_orig=if (quo_is_null(weights_quo)) rep(1,n) else data %>% pull(!!weights_quo)
  # original fit and point estimate, computed here so that they use the same control as the refits
  model=coxph(formula,weights=w_orig,data=data,control=ctl)
  # position of the treatment coefficient (named "ridge(trt)" when the ridge fallback is used)
  k=which(names(coefficients(model)) %in% c(treatment,paste0("ridge(",treatment,")")))
  beta=coefficients(model)[k]
  logrr=log(risk_ratio(data,model=model,treatment=treatment,
                       estimand="ATT",landmark=landmark,weight=w_orig)[[1]])
  # check: influence on beta should equal dfbeta of the original fit
  # (not applicable to a penalised (ridge) fit, where dfbeta does not include the penalty)
  ridge_fit=inherits(model,"coxph.penal")
  dfb=residuals(model,type="dfbeta",weighted=FALSE)[,k]
  # vectors for the results, one value per row
  D=numeric(n); betas=numeric(n)
  # loop
  for (i in seq_len(n)){
    # copy of the data, so that only row i is perturbed in this iteration
    dfi=data
    dfi$w_pert=dfi$w_orig
    dfi$w_pert[i]=dfi$w_pert[i]+e
    # re-run model with the perturbed weights
    modeli=coxph(formula,weights=w_pert,data=dfi,control=ctl)
    # calculate risk ratio, averaging over treated with the perturbed weights
    logrri=log(risk_ratio(dfi,model=modeli,treatment=treatment,
                          estimand="ATT",landmark=landmark,weight=w_pert)[[1]])
    # influence of row i on log rr and on beta
    # the derivative is multiplied by the row's weight: removing or adding the row changes its weight by w_i, not by 1
    # (this is also what coxph does for its robust variance, which uses the weighted dfbeta)
    D[i]=dfi$w_orig[i]*(logrri-logrr)/e
    betas[i]=(coefficients(modeli)[k]-beta)/e
  }
  # store the influences next to the ids
  data$D=D
  # components: V1 by matched set, V2 by patient, V3 by row
  V1=sum(tapply(D,cluster,sum)^2)
  V2=sum(tapply(D,patient,sum)^2)
  V3=sum(D^2)
  # number of clusters at each level
  K1=length(unique(cluster))
  K2=length(unique(patient))
  K3=n
  # variance, version a (uncorrected) and version b (K/(K-1))
  var_a=V1+V2-V3
  var_b=K1/(K1-1)*V1+K2/(K2-1)*V2-K3/(K3-1)*V3
  if (var_a<=0|var_b<=0) warning("negative variance: version a = ",var_a,", version b = ",var_b)
  return(list(logrr=logrr,
              var_a=var_a,se_a=sqrt(var_a),
              var_b=var_b,se_b=sqrt(var_b),
              V1=V1,V2=V2,V3=V3,K1=K1,K2=K2,K3=K3,
              check_dfbeta=if (ridge_fit) NA_real_ else max(abs(betas-dfb)),
              ridge=ridge_fit,
              dataset=data))
}
