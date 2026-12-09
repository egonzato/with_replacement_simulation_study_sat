duration_matching=function(data=NULL,treatment=NULL,duration,time=NULL,ratio=NULL,replacement=FALSE,warning=FALSE,history=FALSE){
  #  warnings to avoid wrong input
  if(!(replacement %in% c(TRUE,FALSE))){stop("Error: replacement must be either TRUE or FALSE")}
  if(replacement==FALSE & is.null(ratio)){stop("Please specify ratio when replacement = FALSE")}
  if(!is.null(ratio)&&!(is.numeric(ratio)&&length(ratio)==1&&ratio==as.integer(ratio)&&ratio>0)){stop("Ratio must be an integer or set to NULL")}
  # create id column to identify patients from the initial dataset
  data=data %>% mutate(id=1:n())
  # column names to look into the dataset
  duration_quo=enquo(duration); treatment_quo=enquo(treatment); time_quo=enquo(time)
  # initialize matrix for the matched dataset and vector for unmatched
  matched=data.frame(); unmatched=c()
  # divide into treated and untreated
  treated=data %>%
    filter(!!treatment_quo==1) %>%
    mutate(idx=row_number()) %>% 
    arrange(desc(!!duration_quo))
  untreated=data %>% filter(!!treatment_quo==0) %>% mutate(idx=row_number())
  # plain data frames: taking rows inside the loops is much cheaper than on (grouped) tibbles
  treated=as.data.frame(treated); untreated=as.data.frame(untreated)
  #treated_duration=treated %>% pull(!!duration_quo)
  treated_duration=treated %>% pull(!!duration_quo)
  # build filter expression dynamically: duration and caliper always included, sex conditional on exact
  filter_expr=expr((!!duration_quo)>current_duration)
  # pull for untreated, needed for distance matrix
  untreated_duration=untreated %>% pull(!!duration_quo)
  # start with methods
  if(replacement==FALSE){
    # first loop looks for controls sequentially, since all treated patients need at least a control and then the procedure starts again for the j-th
    for(j in 1:ratio){
      for(i in 1:nrow(treated)){
        # at the beginning of each search the caliper is reset to its initial value
        filtered=NULL; controls=NULL; treatedp=NULL
        # extract values for current individual, for the matching criteria
        current_duration=treated_duration[i]
        # while loop runs until: i) one control is found or ii) current caliper is higher than the maximum allowed
        filtered=base_filter(untreated,filter_expr) 
        # at the end of the loop, whether stopped because a number of controls was found
        # or because the caliper was greater than the maximum allowed, the number of rows is evaluated
        if(nrow(filtered)==0){
          # if the number of rows is equal to zero (i.e. no control was found), then the id is added to the unmatched vector
          # this can happen also if the first control was found but not the second one, so all individuals with a number of controls
          # lower than the ratio specified will appear in this vector
          unmatched=c(unmatched,treated$id[i]); next
        }
        # since the filtered dataset is arranged in descending order for year, then the first control is the most recent
        controls=filtered[sample.int(nrow(filtered),1),]
        # create cluster variable, which in this case is the id value of the treated participant
        controls$cluster=treated$id[i]; treatedp=treated[i,]; treatedp$cluster=treated$id[i]
        # create disease duration for both controls and treated
        if(!is.null(enexpr(duration))){controls$enter=current_duration; treatedp$enter=current_duration}
        # bind together, both treated and control if this is the first iteration, otherwise only the control
        if(j==1){matched=rbind(matched,treatedp,controls)} else{matched=rbind(matched,controls)}
        # get control id to delete from the pool of available controls
        idxs=controls$idx; untreated=untreated[!(untreated$idx %in% idxs),,drop=FALSE]
      }
    }
  } else {
    for(i in 1:nrow(treated)){
      # at the beginning of each search the caliper is reset to its initial value
      # extract values for current individual, for the matching criteria
      current_duration=treated_duration[i]; filtered=NULL; controls=NULL; treatedp=NULL
      # while loop runs until: i) one control is found or ii) current caliper is higher than the maximum allowed
      filtered=base_filter(untreated,filter_expr) 
      # if set to TRUE, prints the number of available controls for each treated participant (given the criteria), at each sequential search
      if(history==TRUE){print(paste('Patient n.:',i,'Available:',nrow(filtered),sep=' '))}
      # given that the argument ratio can be an integer or set to NULL, in matching with replacement it is needed to specify
      # the update of caliper in following way:
      # i) 1 to ratio, update if the number of controls is lower than ratio, up to the maximum allowed
      # ii) 1 to n, update until at least a control is found
      ratio.rep=ifelse(is.null(ratio),1,ratio)
      # if the number of rows is equal to zero (i.e. no control was found), then the id is added to the unmatched vector
      # if the number of controls is lower than the ratio specified (when it is not null), then add to the unmatched vector
      if(nrow(filtered)==0|(!is.null(ratio)&nrow(filtered)<ratio.rep)){unmatched=c(unmatched,treated$id[i])}
      # however, since every treated patients is priceless in terms of information, only those who have zero controls will be discarded
      if(nrow(filtered)==0){next}
      # if ratio == NULL, then keep all controls, otherwise pick just the number specified in the function
      n_controls=ifelse(is.null(ratio),nrow(filtered),min(ratio.rep,nrow(filtered)))
      # controls drawn at random among the eligible ones, as in matching without replacement
      # (the first rows in data order would always pick the same controls)
      controls=filtered[sample.int(nrow(filtered),n_controls),]
      # create cluster variable, which in this case is the id value of the treated participant
      controls$cluster=treated$id[i]; treatedp=treated[i,]; treatedp$cluster=treated$id[i]
      # create disease duration for both controls and treated
      if(!is.null(enexpr(duration))){controls$enter=current_duration; treatedp$enter=current_duration}
      # bind together, both treated and controls if this is the first iteration, otherwise only the controls
      matched=rbind(matched,treatedp,controls)
    }
  }
  # calculate time and keep only the variable of interest for the analysis
  # then calculate the weights as explained in the readme file
  dftrial=matched %>%
    { if(!'idx' %in% names(.)) mutate(.,idx=row_number()) else . } %>%
    { if(!is.null(enexpr(duration)))
      mutate(.,time_trial=ifelse((!!treatment_quo)==0,(!!duration_quo)-enter,(!!time_quo)))
      else
        mutate(.,time_trial=(!!time_quo))
    } %>%
    # drop rows without follow-up time before weighting, so that weights still sum to one
    filter(!is.na(time_trial)) %>%
    group_by(cluster) %>%
    mutate(wcluster=1/(max(row_number())-1)) %>%
    ungroup() %>%
    group_by(idx,(!!treatment_quo)) %>%
    mutate(cweight=ifelse((!!treatment_quo)==0,wcluster,1),
           iweight=1/max(row_number())) %>% 
    ungroup() %>%
    arrange(cluster,desc((!!treatment_quo)))
  # delete weights if replacement == FALSE
  if(replacement==FALSE){dftrial=dftrial %>% select(-cweight,-iweight)}
  # keep unique values of unmatched patients
  unmatched=unique(unmatched)
  # set unmatched to null if empty
  discarded=if(length(unmatched)>0) unmatched else NULL
  # warning unmatched
  if(warning&&length(unmatched)>0){warning("Some treated patients were unmatched")}
  # list the robjects to return
  return(list(dataset=dftrial,discarded=discarded,ratio=ratio,replacement=replacement))
}