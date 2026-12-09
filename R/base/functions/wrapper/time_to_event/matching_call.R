matching_call=function(data,ratio,methods,landmark=730,replacement=FALSE,maxuse=Inf){
  # cap on control re-use (maxuse, share of the trial participants): only with replacement, and not for duration matching
  if (is.finite(maxuse) & !replacement){stop("maxuse (cap on control re-use) is only defined with replacement")}
  if (is.finite(maxuse) & methods=="duration_matching"){stop("maxuse (cap on control re-use) is not implemented for duration matching")}
  # optimal matching is only defined without replacement
  if (replacement & grepl("optimal",methods)){stop("Optimal matching is only available without replacement: ",methods)}
  # ratio=Inf means 1 to all available: every eligible control is kept (ratio=NULL in the matching functions)
  # only defined with replacement, since without replacement the first treated would take all controls
  if (is.infinite(ratio) & !replacement){stop("Ratio Inf (all available controls) is only available with replacement")}
  # without a caliper every control with a longer duration is eligible, the same set as duration matching
  if (is.infinite(ratio) & grepl("_noc",methods)){stop("Ratio Inf (all available controls) needs a caliper: ",methods)}
  ratio_m=if (is.infinite(ratio)) NULL else ratio
  # branche based on run
  duration_var=if ("duration" %in% names(data)) {rlang::sym("duration")} else {quote(NULL)}
  time_var=rlang::sym(if ("duration" %in% names(data)) "time" else "timetotal")  
  # branch based on methods
    if (methods=="exact_greedy"){
      matched=rlang::inject(matching(data=data,treatment=trt,ageofonset=ageonset,sex=sex,
                                     duration=!!duration_var,time=!!time_var,method="greedy",
                                     caliper=0.5,step=0.1,maxcaliper=0.5,ratio=ratio_m,
                                     replacement=replacement,maxuse=maxuse,history=F,warning=F))
    } else if (methods=="exact_optimal"){
      matched=rlang::inject(matching(data=data,treatment=trt,ageofonset=ageonset,sex=sex,
                                     duration=!!duration_var,time=!!time_var,method="optimal",
                                     caliper=NULL,step=NULL,maxcaliper=NULL,ratio=ratio_m,
                                     replacement=replacement,maxuse=maxuse,history=F,warning=F))
    } else if (methods=="psm_p_greedy_noc"){
      matched=rlang::inject(psm_matching(data=data,
                           formula=trt~ageonset+sex,
                           ratio=ratio_m,
                           replacement=replacement,
                           maxuse=maxuse,
                           distance="glm",
                           method="greedy",
                           caliper=NULL,
                           duration=!!duration_var,
                           time=!!time_var))
    } else if (methods=="psm_p_greedy_caliper_01"){
      matched=rlang::inject(psm_matching(data=data,
                           formula=trt~ageonset+sex,
                           ratio=ratio_m,
                           replacement=replacement,
                           maxuse=maxuse,
                           distance="glm",
                           method="greedy",
                           caliper=0.1,
                           duration=!!duration_var,
                           time=!!time_var))
    } else if (methods=="psm_p_greedy_caliper_005"){
      matched=rlang::inject(psm_matching(data=data,
                           formula=trt~ageonset+sex,
                           ratio=ratio_m,
                           replacement=replacement,
                           maxuse=maxuse,
                           distance="glm",
                           method="greedy",
                           caliper=0.05,
                           duration=!!duration_var,
                           time=!!time_var))
    }else if (methods=="psm_m_greedy_noc"){
      matched=rlang::inject(psm_matching(data=data,
                           formula=trt~ageonset+sex,
                           ratio=ratio_m,
                           replacement=replacement,
                           maxuse=maxuse,
                           distance="mahalanobis",
                           method="greedy",
                           caliper=NULL,
                           duration=!!duration_var,
                           time=!!time_var))
    }else if (methods=="psm_m_greedy_caliper_01"){
      matched=rlang::inject(psm_matching(data=data,
                           formula=trt~ageonset+sex,
                           ratio=ratio_m,
                           replacement=replacement,
                           maxuse=maxuse,
                           distance="mahalanobis",
                           method="greedy",
                           caliper=0.1,
                           duration=!!duration_var,
                           time=!!time_var))
    }else if (methods=="psm_m_greedy_caliper_005"){
      matched=rlang::inject(psm_matching(data=data,
                           formula=trt~ageonset+sex,
                           ratio=ratio_m,
                           replacement=replacement,
                           maxuse=maxuse,
                           distance="mahalanobis",
                           method="greedy",
                           caliper=0.05,
                           duration=!!duration_var,
                           time=!!time_var))
    }else if (methods=="psm_p_optimal"){
      matched=rlang::inject(psm_matching(data=data,
                           formula=trt~ageonset+sex,
                           ratio=ratio_m,
                           replacement=replacement,
                           maxuse=maxuse,
                           distance="glm",
                           method="optimal",
                           caliper=NULL,
                           duration=!!duration_var,
                           time=!!time_var))
    } else if (methods=="psm_m_optimal"){
      matched=rlang::inject(psm_matching(data=data,
                           formula=trt~ageonset+sex,
                           ratio=ratio_m,
                           replacement=replacement,
                           maxuse=maxuse,
                           distance="mahalanobis",
                           method="optimal",
                           caliper=NULL,
                           duration=!!duration_var,
                           time=!!time_var))
    } else if (methods=="duration_matching"){
      matched=rlang::inject(duration_matching(data=data,
                                              treatment=trt, 
                                              duration=!!duration_var,
                                              time=!!time_var,
                                              ratio=ratio_m,
                                              replacement=replacement))
    }
  # extract dataset
  matcheddf=matched$dataset %>% 
    mutate(event=ifelse(time_trial>landmark,0,event),
           time_trial=ifelse(time_trial>landmark,landmark,time_trial))
  # return
  matcheddf
}





