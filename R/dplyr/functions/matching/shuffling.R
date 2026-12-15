shuffling=function(data,S=1,methods="psm_p_greedy_noc",ratio=1,
                   replacement=FALSE,maxuse=Inf,landmark=730,seed=NULL){
  # only set a seed when asked: inside the simulation doRNG already gives each task its own stream
  if (!is.null(seed)) set.seed(seed)
  logrrs=c()
  for (s in 1:S){
    # shuffle the rows (order of trial participants and of controls)
    datas=data[sample(1:nrow(data),nrow(data)),]
    # same matching and censoring at the landmark as the main analysis
    matched=matching_call(data=datas,ratio=ratio,methods=methods,landmark=landmark,
                          replacement=replacement,maxuse=maxuse)
    # same cox model (ridge fallback) and standardisation as the main analysis
    rr=analyse_call(matched,landmark=landmark,methods=methods)
    logrrs=c(logrrs,log(rr[[1]]))
  }
  logrrs
}