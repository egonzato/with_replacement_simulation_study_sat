run_matching_methods=function(data=NULL,methods=NULL,ratio=NULL,landmark=730,
                              replacement=FALSE,weighted=TRUE,maxuse=Inf,B=0){
  # define quantities 
   message=NA_character_
   # define quantities for ess
   # call functions 
  out=tryCatch({
    withCallingHandlers({
      ## match (timed: secs_match, the same on every row of this matched dataset)
      t0=proc.time()[["elapsed"]]
      matched=matching_call(data=data,ratio=ratio,methods=methods,landmark=landmark,
                            replacement=replacement,maxuse=maxuse)
      secs_match=proc.time()[["elapsed"]]-t0
      ## post-matching summaries, the same for every analysis of this matched dataset
      post=data.frame(method=methods,
                 ratio=ratio,
                 replacement=replacement,
                 maxuse=maxuse,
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
                 secs_match=secs_match)
      ## re-use of controls (with replacement only): uses per control = 1/iweight
      ## max_uses: most-used control; max_usage: the same as a share of the matched sets formed;
      ## prop_reused: share of the unique controls used more than once
      if (replacement){
        uses=tapply(1/matched$iweight[matched$trt==0],matched$id[matched$trt==0],max)
        post$max_uses=max(uses)
        post$max_usage=max(uses)/sum(matched$trt==1)
        post$prop_reused=mean(uses>1)
      }
      ## run model
      if (!replacement) {
        # without replacement: point estimate only, se from the bootstrap in the analysis script
        rr=analyse_call(matched,landmark=landmark,methods=methods)
        out_row=cbind(post,weighted=NA,result=rr[[1]],converged=TRUE,class=rr[[2]],message=message)
      } else {
        # with replacement: one analysis per value of weighted, all on the same matched dataset
        # if every weight is 1 (e.g. ratio 1 with all sets complete) the analyses are identical, so fit once and copy
        all_one=all(matched$cweight==1)
        fits=list()
        for (wi in weighted){
          key=if (all_one) "same" else as.character(wi)
          # refit only when needed; a copied fit costs no time (secs_analysis and secs_boot 0)
          refit=is.null(fits[[key]])
          if (refit) fits[[key]]=analyse_call_replacement(matched,landmark=landmark,weighted=wi,B=B)
          ana=fits[[key]]
          # one row with the results of the three versions side by side (e.g. se_a, se_b, se_c)
          v=ana$results
          # weighted bootstrap (NA when B=0); the interval uses the same z as the other versions
          variance=data.frame(B=B,se_boot=ana$se_boot,boot_failed=ana$boot_failed,
                              lower_boot=exp(log(v$rr[1])-qnorm(0.975)*ana$se_boot),
                              upper_boot=exp(log(v$rr[1])+qnorm(0.975)*ana$se_boot),
                              secs_analysis=if (refit) ana$secs_analysis else 0,
                              secs_boot=if (refit) ana$secs_boot else 0,
                              K1=v$K1[1],K2=v$K2[1],K3=v$K3[1],
                              failed_c=v$failed[v$version=="c"],
                              check_dfbeta=v$check_dfbeta[1],
                              ridge=v$ridge[1])
          for (ver in c("a","b","c")){
            for (col in c("var","se","lower","upper","negative","V1","V2","V3")){
              variance[[paste0(col,"_",ver)]]=v[[col]][v$version==ver]
            }
          }
          fits[[paste0("row_",wi)]]=cbind(post,weighted=wi,result=v$rr[1],converged=TRUE,
                                          class=ana$class,message=message,variance)
        }
        out_row=do.call(rbind,fits[paste0("row_",weighted)])
        rownames(out_row)=NULL
      }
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
               maxuse=maxuse,
               weighted=if (replacement) weighted else NA,
               nctrl_unique_post=NA_real_,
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