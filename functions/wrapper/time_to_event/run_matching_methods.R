run_matching_methods=function(data=NULL,methods=NULL,ratio=NULL,landmark=730,
                              replacement=FALSE,weighted=TRUE){
  # define quantities 
   message=NA_character_
   # define quantities for ess
   # call functions 
  out=tryCatch({
    withCallingHandlers({
      ## match
      matched=matching_call(data=data,ratio=ratio,methods=methods,landmark=landmark,
                            replacement=replacement)
      ## run model
      if (!replacement) {
        # without replacement: point estimate only, se from the bootstrap in the analysis script
        rr=analyse_call(matched,landmark=landmark,methods=methods)
        variance=NULL
      } else {
        # with replacement: point estimate and variance versions a, b, c (no bootstrap)
        ana=analyse_call_replacement(matched,landmark=landmark,weighted=weighted)
        rr=list(ana$results$rr[1],ana$class)
        # one row with the results of the three versions side by side (e.g. se_a, se_b, se_c)
        v=ana$results
        variance=data.frame(K1=v$K1[1],K2=v$K2[1],K3=v$K3[1],
                            failed_c=v$failed[v$version=="c"],
                            check_dfbeta=v$check_dfbeta[1],
                            ridge=v$ridge[1])
        for (ver in c("a","b","c")){
          for (col in c("var","se","lower","upper","negative","V1","V2","V3")){
            variance[[paste0(col,"_",ver)]]=v[[col]][v$version==ver]
          }
        }
      }
      ## results
      out_row=data.frame(method=methods,
                 ratio=ratio,
                 replacement=replacement,
                 weighted=if (replacement) weighted else NA,
                 result=rr[[1]],
                 smdagea = smd(matched$ageonset, matched$trt)$estimate,
                 smdsexa = smd(matched$sex, matched$trt)$estimate,
                 esst=NA_real_,
                 essc=NA_real_,
                 ess=NA_real_,
                 event_post=sum(matched$event==1,na.rm=TRUE),
                 ntrt_event_post=sum(matched$event[matched$trt==1]==1,na.rm=TRUE),
                 nctrl_event_post=sum(matched$event[matched$trt==0]==1,na.rm=TRUE),
                 ntrt_post=unname(table(matched$trt)[2]),
                 nctrl_post=unname(table(matched$trt)[1]),
                 nctrl_unique_post=length(unique(matched$id[matched$trt==0])),
                 converged=TRUE,
                 class=rr[[2]],
                 message=message)
      # add the variance columns (with replacement only)
      if (!is.null(variance)) out_row=cbind(out_row,variance)
      out_row
    },warning=function(w){
      # store message
      message<<-conditionMessage(w)
      # invoke restart
      invokeRestart("muffleWarning")
    })
  },error=function(e){
    ## results
    data.frame(method=methods,
               ratio=ratio,
               replacement=replacement,
               weighted=if (replacement) weighted else NA,
               result=NA_real_,
               smdagea=NA_real_,
               smdsexa=NA_real_,
               esst=NA_real_,
               essc=NA_real_,
               ess=NA_real_,
               event_post=NA_real_,
               ntrt_event_post=NA_real_,
               nctrl_event_post=NA_real_,
               ntrt_post=NA_real_,
               nctrl_post=NA_real_,
               converged=FALSE,
               class=NA_character_,
               message=ifelse(is.na(message),
                              conditionMessage(e),
                              paste(message,conditionMessage(e),sep=" | ")))
  })
  out
}