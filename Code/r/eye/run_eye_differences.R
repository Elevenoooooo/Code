# Native-rate, 13-endpoint eye-tracking Task inference.
# Usage: Rscript run_eye_differences.R MODE CONFIG INPUT_DIR OUTPUT_DIR MODEL_ROOT FEATURES OVERWRITE
# MODE=fit re-estimates actual full/null ML models. MODE=replay reads actual RDS
# likelihoods and covariance matrices; no previous statistic, P or q is an input.
suppressPackageStartupMessages({
  library(lme4)
  library(glmmTMB)
  library(emmeans)
  library(splines)
  library(jsonlite)
  library(digest)
})
options(contrasts=c('contr.sum','contr.poly'))
Sys.setenv(OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')

args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 5L) stop('Expected MODE CONFIG INPUT_DIR OUTPUT_DIR MODEL_ROOT [FEATURES] [OVERWRITE]')
mode <- args[1]; config_path <- args[2]; input_dir <- args[3]; output_dir <- args[4]; model_root <- args[5]
stopifnot(mode %in% c('fit','replay'))
selected <- if (length(args)>=6 && nzchar(args[6])) strsplit(args[6],',',fixed=TRUE)[[1]] else character()
overwrite <- length(args)>=7 && identical(args[7],'true')
historical <- length(args)>=8 && identical(args[8],'true')
stopifnot(!historical || mode=='replay')
final_tables<-c(file.path(output_dir,c('TaskEffects_FDR13.csv','Historical_TaskEffects_FDR13.csv')),
  file.path(output_dir,'reporting',c('Eye_Density13_TaskProfiles.csv','Historical_Eye_Density13_TaskProfiles.csv')))
if(any(file.exists(final_tables)))stop('Output directory contains completed-family tables; use a new directory. Existing results are not deleted or overwritten.')
if(mode=='replay' && normalizePath(output_dir,winslash='/',mustWork=FALSE)==normalizePath(model_root,winslash='/',mustWork=FALSE))
  stop('Replay output must be separate from the read-only model root')
spec <- jsonlite::fromJSON(config_path, simplifyVector=FALSE)
endpoints <- spec$endpoints
tasks <- unlist(spec$tasks)
groups <- unlist(spec$random_intercepts)
stopifnot(length(endpoints)==13L, length(unique(vapply(endpoints,`[[`,'','FeatureID')))==13L,
          identical(tasks,c('Safety','Vitality','Beauty','Imageability')), identical(spec$resampling,FALSE))
if (length(selected)) {
  stopifnot(mode=='fit', all(selected %in% vapply(endpoints,`[[`,'','FeatureID')))
  endpoints <- Filter(function(e)e$FeatureID %in% selected,endpoints)
}
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
writeLines(capture.output(sessionInfo()),file.path(output_dir,'Eye_RSession.txt'))

read_utf8 <- function(path) {
  b <- readBin(path,'raw',n=file.info(path)$size)
  if(length(b)>=3 && identical(b[1:3],as.raw(c(239,187,191)))) b<-b[-(1:3)]
  s<-rawToChar(b);Encoding(s)<-'UTF-8'
  read.csv(text=s,stringsAsFactors=FALSE,encoding='UTF-8',check.names=FALSE)
}
sha <- function(path)digest::digest(file=path,algo='sha256')
yes <- function(x)tolower(trimws(as.character(x))) %in% c('true','1')
near <- function(a,b,tolerance=1e-9) {
  isTRUE(all.equal(unname(a),unname(b),check.attributes=FALSE,tolerance=tolerance))
}
cache <- new.env(parent=emptyenv())
prepare <- function(e) {
  path <- file.path(input_dir,e$Input)
  if (!exists(e$Input,envir=cache,inherits=FALSE)) assign(e$Input,read_utf8(path),envir=cache)
  d <- get(e$Input,envir=cache,inherits=FALSE)
  needed <- c(groups,'Task','Run','NativeRateFactor','Order_z','BaseQC','ExposureSeconds',e$Column)
  if (e$Family=='betabinomial') needed<-c(needed,'FixationCount')
  if (e$Domain=='Semantic') needed<-c(needed,paste0('Area_',e$AOI))
  if (!all(needed %in% names(d))) stop(e$FeatureID,': missing input columns: ',paste(setdiff(needed,names(d)),collapse=', '))
  d <- d[yes(d$BaseQC),,drop=FALSE]
  value <- as.numeric(d[[e$Column]])
  keep <- is.finite(value)
  if (e$Transform=='log') keep<-keep & value>0
  if (e$Family=='betabinomial') keep<-keep & is.finite(d$FixationCount) & d$FixationCount>0 & value>=0 & value<=d$FixationCount
  if (e$Domain=='Semantic') {
    area<-as.numeric(d[[paste0('Area_',e$AOI)]])
    stopifnot(all(area[is.finite(area)]<=1))
    keep<-keep & is.finite(area) & area>0 & area<=1 & value>=0
  }
  if (e$Family=='poisson') keep<-keep & value>=0
  d<-d[keep,,drop=FALSE];value<-value[keep]
  if(e$Column=='DepthPreference')stopifnot(all(value>=0 & value<=1))
  stopifnot(nrow(d)>0L, setequal(as.character(d$Task),tasks), all(is.finite(d$Order_z)),
            all(d$ExposureSeconds==4), all(as.character(d$NativeRateFactor) %in% c('500','1000')))
  if (e$Family %in% c('poisson','nbinom2','betabinomial')) stopifnot(all(value==round(value)))
  if (e$Family=='betabinomial') {
    stopifnot(all(d$FixationCount==round(d$FixationCount)))
    d$Success<-value;d$Failure<-d$FixationCount-value
  } else d$Response<-if(e$Transform=='log')log(value) else value
  d$Offset<-if(e$Offset=='time')log(d$ExposureSeconds) else if(e$Offset=='area')log(d[[paste0('Area_',e$AOI)]]) else 0
  for (g in c(groups,'NativeRateFactor')) {
    stopifnot(!anyNA(d[[g]]));d[[g]]<-factor(d[[g]])
  }
  d$Task<-factor(d$Task,levels=tasks);d$RunFactor<-factor(d$Run)
  response<-if(e$Family=='betabinomial')'cbind(Success,Failure)' else 'Response'
  rhs<-paste('Task+RunFactor+NativeRateFactor+ns(Order_z,df=3)+',paste(sprintf('(1|%s)',groups),collapse='+'),
             if(e$Offset!='none')'+offset(Offset)' else '')
  full<-as.formula(paste(response,'~',rhs))
  null<-update(full,.~.-Task)
  stopifnot(qr(model.matrix(lme4::nobars(full),d))$rank==ncol(model.matrix(lme4::nobars(full),d)))
  list(data=d,full=full,null=null,input_path=path,input_sha=sha(path))
}

valid <- function(model) {
  if (inherits(model,'merMod')) {
    messages<-model@optinfo$conv$lme4$messages
    return(!lme4::isREML(model) && all(model@optinfo$conv$opt==0) && is.finite(as.numeric(logLik(model))) &&
             (is.null(messages)||all(grepl('singular',messages,ignore.case=TRUE))) && all(is.finite(vcov(model))))
  }
  inherits(model,'glmmTMB') && !isTRUE(model$modelInfo$REML) &&
    model$fit$convergence==0 && isTRUE(model$sdr$pdHess) && is.finite(as.numeric(logLik(model))) &&
    all(is.finite(as.matrix(vcov(model)$cond)))
}

check_model <- function(model,d,e,form,side) {
  if (!valid(model)) stop(e$FeatureID,' ',side,': optimizer/Hessian/ML/covariance validation failed')
  expected_family<-e$Family
  actual_family<-family(model)$family
  stopifnot(actual_family==expected_family)
  expected_link<-if(e$Family=='betabinomial')'logit' else if(e$Family %in% c('nbinom2','poisson'))'log' else 'identity'
  stopifnot(family(model)$link==expected_link)
  frame<-model.frame(model)
  response<-if(e$Family=='betabinomial')cbind(d$Success,d$Failure) else d$Response
  stopifnot(nrow(frame)==nrow(d),nobs(model)==nrow(d),near(model.response(frame),response,1e-12))
  required<-c('RunFactor','NativeRateFactor',groups,if(side=='Full')'Task' else NULL)
  for(g in required) stopifnot(g %in% names(frame),identical(as.character(frame[[g]]),as.character(d[[g]])))
  expected_x<-model.matrix(lme4::nobars(form),data=d)
  actual_x<-if(inherits(model,'merMod'))lme4::getME(model,'X') else model.matrix(model,component='cond')
  stopifnot(identical(dim(actual_x),dim(expected_x)),identical(colnames(actual_x),colnames(expected_x)),near(actual_x,expected_x,1e-10))
  off<-model.offset(frame)
  if(e$Offset!='none') stopifnot(near(as.numeric(off),d$Offset,1e-10))
  else stopifnot(is.null(off)||all(off==0))
  weights<-model.weights(frame)
  stopifnot(is.null(weights)||all(weights==1))
  if(inherits(model,'merMod')) {
    actual_groups<-names(lme4::getME(model,'flist'));variance<-VarCorr(model)
  }
  else {
    variance<-VarCorr(model)$cond;actual_groups<-names(variance)
    stopifnot(length(fixef(model)$zi)==0L,length(fixef(model)$disp)<=1L)
  }
  stopifnot(setequal(actual_groups,groups),length(variance)==7L,
    all(vapply(variance,function(v)identical(dim(v),c(1L,1L)) && identical(colnames(v),'(Intercept)'),TRUE)))
  invisible(TRUE)
}

capture_fit <- function(form,d,e,label) {
  fits<-list();notes<-character()
  for(optimizer in if(e$Family=='gaussian')c('bobyqa','nloptwrap') else c('nlminb','BFGS')) {
    message(e$FeatureID,' ',label,' ',optimizer,' ML fit')
    model<-tryCatch(withCallingHandlers({
      if(e$Family=='gaussian') {
        lme4::lmer(form,data=d,REML=FALSE,
          control=lmerControl(optimizer=optimizer,optCtrl=if(optimizer=='bobyqa')list(maxfun=150000) else list(maxeval=150000)))
      } else {
        fam<-switch(e$Family,poisson=poisson(),nbinom2=glmmTMB::nbinom2(),betabinomial=glmmTMB::betabinomial())
        control<-if(optimizer=='nlminb')glmmTMBControl(parallel=1,rank_check='stop',optCtrl=list(iter.max=2000,eval.max=3000)) else
          glmmTMBControl(parallel=1,rank_check='stop',optimizer=optim,optArgs=list(method='BFGS'),optCtrl=list(maxit=3000))
        glmmTMB(form,data=d,family=fam,REML=FALSE,control=control)
      }
    },warning=function(w){notes<<-c(notes,conditionMessage(w));invokeRestart('muffleWarning')}),
    error=function(x){notes<<-c(notes,conditionMessage(x));NULL})
    if(valid(model)) fits[[length(fits)+1L]]<-model
    # The retry is numerical only; family, cases, controls, and random structure
    # never change in response to significance or to a failed fit.
    if(length(fits)) break
  }
  if(!length(fits)) stop(e$FeatureID,' ',label,' did not produce an admissible ML fit: ',paste(unique(notes),collapse='; '))
  list(model=fits[[which.max(vapply(fits,function(m)as.numeric(logLik(m)),0.))]],warnings=unique(notes))
}

parameter_map <- function(m,key) {
  if(!inherits(m,'glmmTMB'))return(NULL)
  x<-m$modelInfo$map[[key]]
  # A missing map and an explicit 1..n map both leave every parameter free.
  # Compare equivalence classes, not these two serialization spellings.
  if(is.null(x))return(seq_len(if(key=='theta')length(VarCorr(m)$cond) else length(fixef(m)$disp)))
  match(as.character(x),unique(as.character(x)[!is.na(x)]))
}

results<-list();profiles<-list();registry<-list();validation<-list()
for(i in seq_along(endpoints)) {
  e<-endpoints[[i]];prepared<-prepare(e);d<-prepared$data
  full_path<-file.path(if(mode=='fit')output_dir else model_root,e$FullModel)
  null_path<-file.path(if(mode=='fit')output_dir else model_root,e$NullModel)
  notes<-character()
  if(mode=='fit') {
    if(!overwrite && (file.exists(full_path)||file.exists(null_path))) stop('Output models already exist; use replay or explicitly request --overwrite: ',e$FeatureID)
    f<-capture_fit(prepared$full,d,e,'Full');n<-capture_fit(prepared$null,d,e,'Null')
    full<-f$model;null<-n$model;notes<-unique(c(f$warnings,n$warnings))
    check_model(full,d,e,prepared$full,'Full');check_model(null,d,e,prepared$null,'Null')
    dir.create(dirname(full_path),recursive=TRUE,showWarnings=FALSE)
    dir.create(dirname(null_path),recursive=TRUE,showWarnings=FALSE)
    saveRDS(full,full_path);saveRDS(null,null_path)
  } else {
    if(!file.exists(full_path)||!file.exists(null_path))stop('Saved model missing for ',e$FeatureID)
    full<-readRDS(full_path);null<-readRDS(null_path)
  }
  full_sha<-sha(full_path);null_sha<-sha(null_path)
  check_model(full,d,e,prepared$full,'Full');check_model(null,d,e,prepared$null,'Null')
  maps_match<-identical(parameter_map(full,'theta'),parameter_map(null,'theta')) &&
    identical(parameter_map(full,'betadisp'),parameter_map(null,'betadisp'))
  if(maps_match && inherits(full,'glmmTMB')) {
    fixed_theta<-is.na(parameter_map(full,'theta'))
    if(any(fixed_theta)) {
      sf<-vapply(VarCorr(full)$cond,function(v)unname(attr(v,'stddev')[1L]),0.)
      sn<-vapply(VarCorr(null)$cond,function(v)unname(attr(v,'stddev')[1L]),0.)
      maps_match<-maps_match && near(log(sf[fixed_theta]),log(sn[fixed_theta]),1e-12)
    }
    if(anyNA(parameter_map(full,'betadisp')))
      maps_match<-maps_match && near(fixef(full)$disp,fixef(null)$disp,1e-12)
  }
  llf<-logLik(full);lln<-logLik(null);actual_df<-attr(llf,'df')-attr(lln,'df')
  inference_validated<-isTRUE(maps_match) && actual_df==3L
  if(!inference_validated && !historical) stop(e$FeatureID,': full/null nuisance parameter maps or actual parameter counts differ (actual difference=',actual_df,
    '). Strict Task LRT replay stopped. Refit a common model specification; --historical-nominal-df only reproduces clearly labelled historical numbers.')
  df<-3L
  stopifnot(as.numeric(llf)>=as.numeric(lln)-1e-5)
  statistic<-max(0,2*(as.numeric(llf)-as.numeric(lln)))
  p<-pchisq(statistic,df=3,lower.tail=FALSE)
  result<-data.frame(FeatureID=e$FeatureID,FeatureZH=if(is.null(e$FeatureZH))e$Feature else e$FeatureZH,Domain=e$Domain,
    Statistic=statistic,DF1=df,PValue=p,N=nrow(d),NParticipants=nlevels(d$Participant),NImages=nlevels(d$Image),
    Family=e$Family,Estimation='ML',AOI=e$AOI,Metric=if(e$Domain=='Semantic')'Density' else 'FixedAnchor',
    DisplayPosition=e$DisplayPosition,FullLogLik=as.numeric(llf),NullLogLik=as.numeric(lln),
    ActualFullParameterCount=attr(llf,'df'),ActualNullParameterCount=attr(lln,'df'),
    ActualFreeParameterDifference=actual_df,ComparableParameterMaps=maps_match,InferenceValidated=inference_validated,
    Test=if(inference_validated)'Full versus no-Task ML likelihood-ratio chi-square(3)' else 'Historical nominal chi-square(3) likelihood replay; nuisance maps differ',stringsAsFactors=FALSE)
  # Equal Run/native-rate weighting, zero random effects and mid-run order.
  # Offset=0 returns rates per second, or counts per full-image area equivalent.
  em<-emmeans(full,~Task,at=list(Order_z=0),weights='equal',offset=0,data=d,lmer.df='asymptotic')
  means<-as.data.frame(summary(em,type='link',infer=c(TRUE,FALSE),level=.95))
  means<-means[match(tasks,means$Task),,drop=FALSE]
  lo<-intersect(c('asymp.LCL','lower.CL'),names(means));hi<-intersect(c('asymp.UCL','upper.CL'),names(means))
  stopifnot(length(lo)==1L,length(hi)==1L,near(means$emmean-qnorm(.975)*means$SE,means[[lo]]),near(means$emmean+qnorm(.975)*means$SE,means[[hi]]))
  back<-if(e$Family=='betabinomial')function(x)100*plogis(x) else if(e$Family %in% c('poisson','nbinom2')||e$Transform=='log')exp else identity
  profile<-data.frame(DisplayPosition=e$DisplayPosition,FeatureID=e$FeatureID,Domain=e$Domain,Feature=e$Feature,Unit=e$Unit,
    Task=tasks,Estimate=back(means$emmean),CI95_Low=back(means[[lo]]),CI95_High=back(means[[hi]]),
    N=nrow(d),NTaskTrials=as.integer(table(d$Task)[tasks]),NParticipants=nlevels(d$Participant),NImages=nlevels(d$Image),
    Statistic=statistic,DF1=df,PValue=p,SummaryScale=e$SummaryScale,InferenceValidated=inference_validated,stringsAsFactors=FALSE)
  stopifnot(all(is.finite(profile$Estimate)),all(profile$CI95_Low<=profile$Estimate),all(profile$Estimate<=profile$CI95_High))
  results[[i]]<-result;profiles[[i]]<-profile
  registry[[i]]<-data.frame(FeatureID=e$FeatureID,FullModelPath=full_path,FullSHA256=full_sha,
    NullModelPath=null_path,NullSHA256=null_sha,InputPath=prepared$input_path,InputSHA256=prepared$input_sha,
    FullFormula=paste(deparse(formula(full),width.cutoff=500),collapse=' '),
    NullFormula=paste(deparse(formula(null),width.cutoff=500),collapse=' '),stringsAsFactors=FALSE)
  validation[[i]]<-list(FeatureID=e$FeatureID,Mode=mode,ML=TRUE,SameCases=TRUE,
    FixedDesignMatches=TRUE,SevenRandomIntercepts=TRUE,NativeSamplingRetained=TRUE,ParameterDifference=actual_df,
    ComparableParameterMaps=maps_match,InferenceValidated=inference_validated,NominalReferenceDF=df,
    FullParameterMapTheta=parameter_map(full,'theta'),FullParameterMapDispersion=parameter_map(full,'betadisp'),
    InputSHA256=prepared$input_sha,FullSHA256=full_sha,NullSHA256=null_sha,Warnings=notes)
  stopifnot(sha(full_path)==full_sha,sha(null_path)==null_sha)
  message(sprintf('%02d %s: LRT=%.10g, df=%d, p=%.10g, N=%d',e$DisplayPosition,e$FeatureID,statistic,df,p,nrow(d)))
  rm(full,null,em,prepared,d);gc(verbose=FALSE)
}

tests<-do.call(rbind,results);means<-do.call(rbind,profiles);regs<-do.call(rbind,registry)
tests<-tests[order(tests$DisplayPosition),,drop=FALSE]
prefix<-if(historical)'Historical_' else ''
write.csv(tests,file.path(output_dir,paste0(prefix,'Eye_Omnibus_Unadjusted.csv')),row.names=FALSE)
write.csv(regs,file.path(output_dir,paste0(prefix,'Current13_ModelRegistry.csv')),row.names=FALSE)
write_json(list(Status=if(historical) {
  if(all(tests$InferenceValidated))'HISTORICAL_NUMERICAL_REPLAY' else 'HISTORICAL_NUMERICAL_REPLAY_WITH_UNVALIDATED_PAIRS'
} else 'PASS',Mode=mode,HistoricalNumericalReplay=historical,Endpoints=validation,PartialFamily=nrow(tests)!=13L,
  InferenceScope=spec$history),file.path(output_dir,'Eye_Validation.json'),auto_unbox=TRUE,pretty=TRUE,null='null')
if(nrow(tests)==13L) {
  stopifnot(all(is.finite(tests$PValue)),all(tests$PValue>=0 & tests$PValue<=1))
  tests$Q_BH13<-p.adjust(tests$PValue,method='BH',n=13)
  tests$Significant_BH13<-tests$Q_BH13<.05;tests$FDRFamilySize<-13L
  tests$InferenceScope<-spec$history
  means$Q_BH13<-tests$Q_BH13[match(means$FeatureID,tests$FeatureID)]
  means<-means[order(means$DisplayPosition,match(means$Task,tasks)),,drop=FALSE]
  stopifnot(nrow(means)==52L,all(table(means$FeatureID,means$Task)==1L))
  dir.create(file.path(output_dir,'reporting'),showWarnings=FALSE)
  write.csv(tests,file.path(output_dir,paste0(prefix,'TaskEffects_FDR13.csv')),row.names=FALSE)
  write.csv(means,file.path(output_dir,'reporting',paste0(prefix,'Eye_Density13_TaskProfiles.csv')),row.names=FALSE)
  message(if(historical)'Historical nominal BH13 numbers and 52 profiles written; consult InferenceValidated before interpretation.' else 'Complete validated BH13 family and 52 task profiles written.')
} else message('Partial fit: no BH correction or complete-family result was emitted. Replay all 13 models to assemble BH13.')
