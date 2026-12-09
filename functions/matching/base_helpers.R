## =============================================================================================
## Base-R helpers for the greedy matching loops (base-R version of the matching functions)
##
## The greedy loops look for controls once per trial participant (and per round of the ratio).
## In the dplyr version every search runs filter/mutate/arrange/select on the control pool, and the
## fixed cost of each dplyr call is far larger than the work on 50-150 rows. These helpers do the
## same steps with plain R; the matching logic in the loops is unchanged.
## =============================================================================================

# rows of df that satisfy the condition, in their original order (as dplyr::filter):
# - cond_expr is the same expression the dplyr version passes to filter(), evaluated with the
#   columns of df and the current values (current_duration, current_caliper, ...) of the caller
# - rows where the condition is NA are dropped, as in filter()
base_filter=function(df,cond_expr,env=parent.frame()){
  keep=rlang::eval_tidy(cond_expr,data=df,env=env)
  if (length(keep)==1) keep=rep(keep,nrow(df))
  df[which(keep),,drop=FALSE]
}
