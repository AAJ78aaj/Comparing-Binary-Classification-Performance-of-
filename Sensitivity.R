# Dissertation-supported revision: fold-confined feature-screening sensitivity.
# Run from the supplied package root: Rscript Sensitivity.R
# Requires randomForest and e1071. Inputs and full-model outputs are never changed.
args <- grep('^--file=', commandArgs(), value=TRUE)
root <- if(length(args)) dirname(normalizePath(sub('^--file=','',args[1]))) else getwd()
base_script <- Sys.getenv('MPBB_BASE_SCRIPT', file.path(root,'Manuscript_Analysis.R'))
data_dir <- Sys.getenv('MPBB_DATA_DIR', file.path(root,'data'))
full_dir <- Sys.getenv('MPBB_FULL_OUTPUT_DIR', file.path(root,'outputs'))
out <- file.path(root,'screening_outputs'); dir.create(out,showWarnings=FALSE,recursive=TRUE)
library(randomForest); library(e1071)
# Load function definitions only. Do not rerun the base script or mutate its outputs.
for(e in parse(base_script)) {
 if(is.call(e) && as.character(e[[1]]) %in% c('<-','=') && length(e)==3 &&
    is.call(e[[3]]) && identical(e[[3]][[1]],as.name('function'))) eval(e)
}
features <- c('band4','NBR','B54','TCG','DEM','AnomB54','DiffB54')
block_size <- 5000; buffer_size <- 1000; outer_shift_x <- 0; outer_shift_y <- 0
outer_k <- 5; inner_k <- 3; threshold <- .7
cost_grid <- c(.25,1,4,16); gamma_multipliers <- c(.5,1,2)
RNGkind('Mersenne-Twister','Inversion','Rejection')
screen <- function(d) {
 keep <- character(0)
 for(nm in features) {
  if(length(unique(d[[nm]]))<2) next
  if(!length(keep) || all(abs(cor(d[[nm]],d[,keep,drop=FALSE],method='pearson')) <= threshold)) keep <- c(keep,nm)
 }
 if(!length(keep)) stop('No nonconstant features retained')
 keep
}
fit_reduced <- function(tr,te,model,param,seed) {
 selected <- screen(tr); p <- length(selected)
 if(model=='RF') {
  set.seed(seed)
  fit <- randomForest(x=tr[,selected,drop=FALSE],y=factor(tr$PresenceAb,levels=c(0,1)),
                      ntree=500,mtry=min(param$mtry,p),importance=TRUE)
  prediction <- predict(fit,te[,selected,drop=FALSE],type='response')
 } else {
  set.seed(seed)
  fit <- svm(x=tr[,selected,drop=FALSE],y=factor(tr$PresenceAb,levels=c(0,1)),
             type='C-classification',kernel='radial',cost=param$cost,
             gamma=param$gamma_multiplier/p,scale=TRUE,class.weights=NULL)
  prediction <- predict(fit,te[,selected,drop=FALSE])
 }
 list(prediction=prediction,selected=selected,p=p,
      mtry=if(model=='RF') min(param$mtry,p) else NA_real_,
      gamma=if(model=='SVM') param$gamma_multiplier/p else NA_real_)
}
selection_log <- list(); inner_membership <- list(); tuning_log <- list(); oof <- list()
for(yi in 1:2) {
 year <- c(2005,2009)[yi]; d <- read.csv(file.path(data_dir,paste0('Book',year,'.csv')),check.names=FALSE)
 stopifnot(nrow(d)==1021,all(d$PresenceAb %in% 0:1),!anyDuplicated(d$OID_))
 d$block_outer <- make_blocks(d,block_size); d$fold_outer <- assign_folds(d$block_outer,d$PresenceAb,outer_k)
 for(f in 1:outer_k) {
  message(sprintf('Screened spatial comparison: %d, outer fold %d/5',year,f))
  test_idx <- which(d$fold_outer==f)
  train_idx <- buffer_train_idx(d,test_idx,which(d$fold_outer!=f),buffer_size)
  tr <- d[train_idx,]; te <- d[test_idx,]
  selected_outer <- screen(tr)
  selection_log[[length(selection_log)+1]] <- data.frame(year,outer_fold=f,level='outer',inner_fold=NA,
      n_train=nrow(tr),n_test=nrow(te),p=length(selected_outer),selected=paste(selected_outer,collapse=';'))
  tr$block_inner <- make_blocks(tr,block_size,block_size/2,block_size/2)
  k <- min(inner_k,length(unique(tr$block_inner))); tr$fold_inner <- assign_folds(tr$block_inner,tr$PresenceAb,k)
  inner <- list()
  for(g in seq_len(k)) {
   ii <- which(tr$fold_inner==g); jj <- buffer_train_idx(tr,ii,which(tr$fold_inner!=g),buffer_size)
   stopifnot(length(jj)>=30,length(unique(tr$PresenceAb[jj]))==2,length(unique(tr$PresenceAb[ii]))==2)
   inner[[g]] <- list(train=tr[jj,],test=tr[ii,])
   selected <- screen(tr[jj,])
   selection_log[[length(selection_log)+1]] <- data.frame(year,outer_fold=f,level='inner',inner_fold=g,
       n_train=length(jj),n_test=length(ii),p=length(selected),selected=paste(selected,collapse=';'))
   inner_membership[[length(inner_membership)+1]] <- data.frame(year,outer_fold=f,inner_fold=g,
       train_n=length(jj),train_positive=sum(tr$PresenceAb[jj]==1),test_n=length(ii),
       test_positive=sum(tr$PresenceAb[ii]==1),excluded_by_buffer=sum(tr$fold_inner!=g)-length(jj))
  }
  ans <- list()
  for(model in c('RF','SVM')) {
   grid <- if(model=='RF') data.frame(mtry=c(2,4,7)) else
      expand.grid(cost=cost_grid,gamma_multiplier=gamma_multipliers)
   grid$inner_MCC <- vapply(seq_len(nrow(grid)),function(q) {
     mean(vapply(seq_len(k),function(g) {
       fit <- fit_reduced(inner[[g]]$train,inner[[g]]$test,model,grid[q,,drop=FALSE],
                          100000+yi*1000+f*100+g)
       metric_row(inner[[g]]$test$PresenceAb,fit$prediction)$MCC
     },numeric(1)))
   },numeric(1))
   best <- which.max(grid$inner_MCC)
   grid$selected <- seq_len(nrow(grid))==best
   grid$year <- year; grid$outer_fold <- f; grid$model <- model
   if(model=='RF') {grid$cost <- NA_real_;grid$gamma_multiplier <- NA_real_} else grid$mtry <- NA_real_
   tuning_log[[length(tuning_log)+1]] <- grid[,c('year','outer_fold','model','mtry','cost','gamma_multiplier','inner_MCC','selected')]
   ans[[model]] <- fit_reduced(tr,te,model,grid[best,,drop=FALSE],10000+yi*100+f)
  }
  oof[[length(oof)+1]] <- data.frame(year,OID=te$OID_,Long=te$Long,Lat=te$Lat,observed=te$PresenceAb,
      RF_prediction=as.integer(as.character(ans$RF$prediction)),SVM_prediction=as.integer(as.character(ans$SVM$prediction)),
      outer_block=te$block_outer,outer_fold=f,p=length(selected_outer),selected=paste(selected_outer,collapse=';'),
      RF_mtry=ans$RF$mtry,SVM_gamma=ans$SVM$gamma)
 }
}
pred <- do.call(rbind,oof); full <- read.csv(file.path(full_dir,'spatial_oof_predictions.csv'))
key <- paste(pred$year,pred$OID); ix <- match(key,paste(full$year,full$OID)); stopifnot(!anyNA(ix))
full <- full[ix,]; stopifnot(all(full$observed==pred$observed),all(full$outer_fold==pred$outer_fold),
                            all(full$outer_block==pred$outer_block),!anyDuplicated(key))
write.csv(pred,file.path(out,'screened_spatial_oof_predictions.csv'),row.names=FALSE)
write.csv(do.call(rbind,selection_log),file.path(out,'fold_feature_selection.csv'),row.names=FALSE)
write.csv(do.call(rbind,inner_membership),file.path(out,'inner_fold_accounting.csv'),row.names=FALSE)
write.csv(do.call(rbind,tuning_log),file.path(out,'screened_nested_tuning.csv'),row.names=FALSE)
metrics <- list(); differences <- list()
for(year in c(2005,2009)) {
 s <- pred[pred$year==year,]; b <- full[full$year==year,]
 for(model in c('RF','SVM')) {
  col <- paste0(model,'_prediction')
  metrics[[length(metrics)+1]] <- cbind(year,model,workflow='Full seven predictors',metric_row(b$observed,b[[col]]))
  metrics[[length(metrics)+1]] <- cbind(year,model,workflow='Fold-screened predictors',metric_row(s$observed,s[[col]]))
  # Block-bootstrap function uses RF-minus-SVM field names; here map to screened-minus-full.
  pair <- data.frame(observed=s$observed,RF_prediction=s[[col]],SVM_prediction=b[[col]])
  boot <- block_bootstrap(pair,s$outer_block,B=9999,seed=73000+year+match(model,c('RF','SVM')))
  delta <- boot[boot$metric=='Delta_MCC_RF_minus_SVM',]
  differences[[length(differences)+1]] <- data.frame(year,model,delta_screened_minus_full=delta$estimate,
                                                   CI_low=delta$CI_low,CI_high=delta$CI_high)
 }
}
metrics <- do.call(rbind,metrics); differences <- do.call(rbind,differences)
write.csv(metrics,file.path(out,'screening_performance.csv'),row.names=FALSE)
write.csv(differences,file.path(out,'screening_paired_MCC_intervals.csv'),row.names=FALSE)
# Exact-model Gini importance for verified fixed-setting RF models.
importance_rows <- list()
for(year in c(2005,2009)) {
 d <- read.csv(file.path(data_dir,paste0('Book',year,'.csv')));d$PresenceAb <- factor(d$PresenceAb,levels=c(0,1))
 set.seed(123); split <- sample(2,nrow(d),replace=TRUE,prob=c(.7,.3))
 fit <- randomForest(PresenceAb~.,data=d[split==1,c('PresenceAb',features)],ntree=500,mtry=4,
                     importance=TRUE,proximity=TRUE)
 m <- metric_row(d$PresenceAb[split==2],predict(fit,d[split==2,features]))
 expected <- if(year==2005) c(251,4,7,37) else c(253,2,4,40)
 stopifnot(all(as.numeric(m[1,c('TN','FP','FN','TP')])==expected))
 g <- importance(fit,type=2,scale=FALSE)[,'MeanDecreaseGini']; pct <- 100*g/sum(g)
 importance_rows[[length(importance_rows)+1]] <- data.frame(year,predictor=names(g),mean_decrease_gini=as.numeric(g),
                                                         normalized_gini_percent=as.numeric(pct))
 saveRDS(fit,file.path(out,paste0('verified_binary_RF_',year,'.rds')))
}
write.csv(do.call(rbind,importance_rows),file.path(out,'verified_binary_RF_importance.csv'),row.names=FALSE)
writeLines(c('Fold-screened sensitivity completed. Threshold |Pearson r| > 0.7; fixed input feature priority.',
 'Selection is response-blind and repeated separately within each inner/outer training set.',
 'Same primary outer folds/buffers/observations as archived full model; RF500; training-only tuning.',
 'RF mtry candidates are {2,4,7}, capped at p separately for every inner/outer training fit; first tie retained.',
 'SVM C grid {.25,1,4,16}; gamma={.5,1,2}/p with p specific to each training fit.',
 'Comparisons are between complete tuned workflows; not isolated causal effects of one variable.',
 '9999 paired block-bootstrap replicates per year/model, conditional on fixed OOF predictions, no refitting.',
 'Gini importance is from exact verified fixed-call seven-predictor RF fits; not conditional importance.',
 capture.output(print(metrics,row.names=FALSE)),capture.output(print(differences,row.names=FALSE))),
 file.path(out,'screening_summary.txt'))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
message('Completed screening sensitivity and verified binary RF importance.')
