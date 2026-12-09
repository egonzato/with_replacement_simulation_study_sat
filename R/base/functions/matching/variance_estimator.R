variance_estimator=function(data=NULL,formula=NULL,treatment=trt,patientid=NULL,clusterid=NULL,
                            weights=NULL,landmark=730,level=0.95){
  # column names are given as symbols and passed on with {{ }}, so that inf_jack() and theta_minus()
  # receive the original names (e.g. cweight) and not the names of the arguments of this function
  # versions a and b: infinitesimal jackknife
  res=inf_jack(data,formula=formula,treatment={{treatment}},weights={{weights}},
               patientid={{patientid}},clusterid={{clusterid}},landmark=landmark)
  # version c: delete-one jackknife, one loop per level
  th1=theta_minus(data,formula,treatment={{treatment}},weights={{weights}},cluster={{clusterid}},landmark=landmark)
  th2=theta_minus(data,formula,treatment={{treatment}},weights={{weights}},cluster={{patientid}},landmark=landmark)
  th3=theta_minus(data,formula,treatment={{treatment}},weights={{weights}},landmark=landmark)
  # jackknife variance from the leave-one-out estimates
  jk=function(th){K=sum(!is.na(th)); (K-1)/K*sum((th-mean(th,na.rm=TRUE))^2,na.rm=TRUE)}
  V1c=jk(th1$logrr); V2c=jk(th2$logrr); V3c=jk(th3$logrr)
  # one row per version
  results=data.frame(version=c("a","b","c"),
                     logrr=res$logrr,
                     var=c(res$var_a,res$var_b,V1c+V2c-V3c),
                     V1=c(res$V1,res$K1/(res$K1-1)*res$V1,V1c),
                     V2=c(res$V2,res$K2/(res$K2-1)*res$V2,V2c),
                     V3=c(res$V3,res$K3/(res$K3-1)*res$V3,V3c),
                     K1=res$K1,K2=res$K2,K3=res$K3,
                     failed=c(0,0,th1$failed+th2$failed+th3$failed),
                     check_dfbeta=res$check_dfbeta,
                     ridge=res$ridge)
  # negative variances: flagged, se and ci set to NA
  z=qnorm(1-(1-level)/2)
  results$negative=results$var<=0
  results$se=ifelse(results$negative,NA_real_,sqrt(pmax(results$var,0)))
  results$rr=exp(results$logrr)
  results$lower=exp(results$logrr-z*results$se)
  results$upper=exp(results$logrr+z*results$se)
  # return
  return(results)
}
