# Reproduce the image-level -1/+1 composite analysis from valid trial records.
# Rscript analyze_image_scores.R --model-data inputs/Behavior_ModelData.csv --output-dir outputs/behavior_differences
# Optional --prepare-only writes aggregate scores without fitting any model.
suppressPackageStartupMessages({ library(splines) })
args <- commandArgs(trailingOnly=TRUE)
get_arg <- function(name, required=TRUE) {
  i <- match(name,args)
  if (is.na(i)) {
    if(required)stop('Missing argument: ',name)
    return(NULL)
  }
  if(i==length(args) || startsWith(args[i+1],'--'))stop('Missing value for ',name)
  args[i+1]
}
source_csv <- normalizePath(get_arg('--model-data'),mustWork=TRUE)
out <- get_arg('--output-dir')
prepare_only <- '--prepare-only' %in% args
needed <- c('jsonlite',if(!prepare_only)c('lme4','emmeans'))
missing <- needed[!vapply(needed,requireNamespace,quietly=TRUE,FUN.VALUE=logical(1))]
if(length(missing))stop('Install required R packages: ',paste(missing,collapse=', '))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
options(contrasts=c('contr.sum','contr.poly'))
Sys.setenv(OMP_NUM_THREADS='1')
tasks <- c('Safety','Vitality','Beauty','Imageability')
d <- read.csv(source_csv,stringsAsFactors=FALSE,fileEncoding='UTF-8-BOM')
source_md5 <- unname(tools::md5sum(source_csv))
required <- c('RawKey','Positive','Participant','Image','CanonicalIndex','Task',
              'Group','Run','GroupRun','OrderPosition','Order_z')
if(!all(required %in% names(d)))stop('Missing columns: ',paste(setdiff(required,names(d)),collapse=', '))
checks <- list()
write_csv <- function(x,name)write.csv(x,file.path(out,name),row.names=FALSE,na='')
check <- function(name,pass,detail='') {
  checks[[length(checks)+1]] <<- data.frame(Check=name,Pass=isTRUE(pass),Detail=detail)
  write_csv(do.call(rbind,checks),'Validation.csv')
  if(!isTRUE(pass))stop(name,': ',detail)
}
check('ValidBinaryResponses',nrow(d)>0 && all(d$Positive %in% 0:1) && all(d$RawKey %in% 1:2))
check('OriginalKeyMapping',all(d$Positive==as.integer(d$RawKey==2)))
check('OneResponsePerParticipantImage',!anyDuplicated(d[c('Participant','Image')]))
check('FourTaskLabels',setequal(unique(d$Task),tasks))
check('FiniteOrderAndCanonicalIndex',all(is.finite(as.matrix(d[c('OrderPosition','Order_z','CanonicalIndex')]))))
check('WithinRunOrderCoding',all(d$OrderPosition %in% 1:100) &&
  max(abs(d$Order_z-(d$OrderPosition-50.5)/sqrt((100^2-1)/12)))<1e-10)
d$SignedScore <- 2*d$Positive-1
bs <- ns(d$Order_z,df=3)
for(j in 1:3)d[[paste0('OrderSpline',j)]]<-bs[,j]
idx <- split(seq_len(nrow(d)),interaction(d$Image,d$Task,drop=TRUE,lex.order=TRUE))
a <- do.call(rbind,lapply(idx,function(ii) {
  x<-d[ii,,drop=FALSE]
  if(length(unique(x$Group))!=1 || length(unique(x$Run))!=1 ||
     length(unique(x$GroupRun))!=1)stop('Inconsistent Group/Run within an image/task cell')
  n<-nrow(x);np<-sum(x$Positive);p<-np/n;z<-qnorm(.975)
  center<-(p+z*z/(2*n))/(1+z*z/n)
  half<-z*sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
  data.frame(CanonicalIndex=x$CanonicalIndex[1],Image=x$Image[1],Task=x$Task[1],
    Group=x$Group[1],Run=x$Run[1],GroupRun=x$GroupRun[1],
    NValid=n,NPositive=np,NNegative=n-np,PositiveProportion=p,
    CompositeScore=mean(x$SignedScore),ScoreSD=sd(x$SignedScore),
    ScoreSE=sd(x$SignedScore)/sqrt(n),
    ScoreCI95_Wilson_Low=2*(center-half)-1,ScoreCI95_Wilson_High=2*(center+half)-1,
    MeanOrder=mean(x$OrderPosition),MeanOrderZ=mean(x$Order_z),
    OrderSpline1=mean(x$OrderSpline1),OrderSpline2=mean(x$OrderSpline2),
    OrderSpline3=mean(x$OrderSpline3))
}))
rownames(a)<-NULL
a<-a[order(a$CanonicalIndex,match(a$Task,tasks)),]
n_images<-length(unique(d$Image));n_participants<-length(unique(d$Participant))
check('FourScoresPerImage',nrow(a)==4*n_images && all(table(a$Image)==4) && all(table(a$Task)==n_images))
check('AggregateCountConservation',sum(a$NValid)==nrow(d) && sum(a$NPositive)==sum(d$Positive))
check('SignedMeanIdentity',max(abs(a$CompositeScore-(2*a$PositiveProportion-1)))<1e-14)
write_csv(a,'ImageTask_CompositeScores.csv')
wide<-reshape(a[c('CanonicalIndex','Image','Task','CompositeScore','NValid')],
              idvar=c('CanonicalIndex','Image'),timevar='Task',direction='wide')
write_csv(wide[order(wide$CanonicalIndex),],'ImageTask_CompositeScores_Wide.csv')
raw<-do.call(rbind,lapply(tasks,function(tt) {
  x<-a[a$Task==tt,];y<-d[d$Task==tt,]
  data.frame(Task=tt,NImages=nrow(x),NTrials=nrow(y),
    MeanImageCompositeScore=mean(x$CompositeScore),AcrossImageSD=sd(x$CompositeScore),
    MeanImagePositiveProportion=mean(x$PositiveProportion),
    PooledTrialCompositeScore=mean(y$SignedScore),PooledTrialPositiveProportion=mean(y$Positive),
    MinRatingsPerImage=min(x$NValid),MaxRatingsPerImage=max(x$NValid))
}))
write_csv(raw,'TaskSummary_ImageScores_Unadjusted.csv')
metadata<-list(Status='AGGREGATED',Encoding='RawKey 1=-1; 2=+1; invalid responses excluded upstream',
  Source=source_csv,SourceMD5=source_md5,NTrials=nrow(d),NParticipants=n_participants,
  NImages=n_images,NImageTaskCells=nrow(a),Weighting='Equal weights for image/task means')
jsonlite::write_json(metadata,file.path(out,'AggregationSummary.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
if(prepare_only) {
  writeLines(capture.output(sessionInfo()),file.path(out,'RSession.txt'))
  cat('Aggregate scores prepared; no inference requested.\n')
  quit(status=0)
}
suppressPackageStartupMessages({library(lme4);library(emmeans)})
# NValid is reported, not used as replicated observations or fitting weights.
for(v in c('Image','Group','GroupRun'))a[[v]]<-factor(a[[v]])
a$Task<-factor(a$Task,levels=tasks);a$RunFactor<-factor(a$Run)
fullform<-CompositeScore~Task+RunFactor+OrderSpline1+OrderSpline2+OrderSpline3+
  (1|Image)+(1|Group)+(1|GroupRun)
nullform<-update(fullform,.~.-Task)
warnings_seen<-character()
fit<-function(form)withCallingHandlers(lmer(form,data=a,REML=FALSE,
  control=lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000))),
  warning=function(w){warnings_seen<<-c(warnings_seen,conditionMessage(w));invokeRestart('muffleWarning')})
cat('Fitting image-level full and null ML mixed models\n')
full<-fit(fullform);null<-fit(nullform)
check('SameRowsInFullAndNull',nobs(full)==nrow(a)&&nobs(null)==nrow(a))
check('ExactlyThreeTaskParameters',attr(logLik(full),'df')-attr(logLik(null),'df')==3)
check('FixedDesignFullRank',is.null(attr(getME(full,'X'),'col.dropped')))
converged<-function(m) {
  msgs<-m@optinfo$conv$lme4$messages
  (is.null(m@optinfo$conv$opt)||all(m@optinfo$conv$opt==0))&&
    (is.null(msgs)||all(grepl('boundary.*singular',msgs)))
}
check('OptimizerConvergence',converged(full)&&converged(null))
check('FiniteFixedCovariance',all(is.finite(vcov(full))))
ll1<-as.numeric(logLik(full));ll0<-as.numeric(logLik(null))
check('NestedLikelihood',ll1>=ll0-1e-6)
stat<-max(0,2*(ll1-ll0));p<-pchisq(stat,3,lower.tail=FALSE)
omni<-data.frame(Outcome='Image-level composite score (-1/+1)',NImageTaskCells=nrow(a),
  NImages=n_images,NParticipantsContributing=n_participants,NTrialsContributing=nrow(d),
  Test='Gaussian mixed-model ML likelihood-ratio chi-square',Statistic=stat,DF=3,PValue=p,
  FullLogLik=ll1,NullLogLik=ll0,FullSingular=isSingular(full),NullSingular=isSingular(null),
  FullConverged=converged(full),NullConverged=converged(null),OmnibusFDR='Not applied: one omnibus test')
write_csv(omni,'Omnibus_ImageScores.csv')
saveRDS(full,file.path(out,'ImageScore_FullModel.rds'))
saveRDS(null,file.path(out,'ImageScore_NullModel.rds'))
write_csv(as.data.frame(VarCorr(full)),'ImageScore_RandomEffects.csv')
write_csv(as.data.frame(VarCorr(null)),'ImageScore_NullRandomEffects.csv')
at<-setNames(lapply(1:3,function(j)mean(d[[paste0('OrderSpline',j)]])),paste0('OrderSpline',1:3))
emm<-emmeans(full,~Task,at=at,weights='equal',lmer.df='asymptotic')
means<-as.data.frame(summary(emm,infer=c(TRUE,FALSE)))
means$Interpretation<-'Conditional composite-score mean; equal Run weights and common mean order basis'
write_csv(means,'TaskMeans_ImageScores_Adjusted.csv')
posthoc<-as.data.frame(summary(pairs(emm,adjust='none'),infer=c(TRUE,TRUE),adjust='none'))
posthoc$PValue<-posthoc$p.value;posthoc$Q_BH6<-p.adjust(posthoc$PValue,'BH')
posthoc$EffectScale<-'Difference of -1/+1 image composite scores'
check('SixFinitePosthocTests',nrow(posthoc)==6 && all(is.finite(posthoc$PValue)))
write_csv(posthoc,'TaskContrasts_ImageScores_BH6.csv')
check('BH6Recalculation',max(abs(posthoc$Q_BH6-p.adjust(posthoc$p.value,'BH')))<1e-15)
check('SourceDataUnchanged',identical(source_md5,unname(tools::md5sum(source_csv))))
notes<-c('Image-level composite-score Task analysis',
  paste('Full:',paste(deparse(fullform),collapse=' ')),
  paste('Null:',paste(deparse(nullform),collapse=' ')),
  'ML fit with equal weights for image/task means. NValid is not a fitting weight.',
  'The trial-level ns(Order_z,df=3) basis is averaged within each image/task cell.',
  'One omnibus LRT is unadjusted; six two-sided asymptotic posthoc tests form one BH family.',
  'The aggregation does not preserve participant or participant-by-task random effects.',
  'This model is distinct from the original trial-level binomial mixed model.',
  'No random term is removed when its estimated variance is at the boundary.',
  sprintf('Full singular=%s; null singular=%s.',isSingular(full),isSingular(null)),
  paste('Warnings:',paste(unique(warnings_seen),collapse=' | ')))
writeLines(notes,file.path(out,'METHODS_AND_LIMITATIONS.txt'),useBytes=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'RSession.txt'))
metadata$Status<-'PASS';metadata$FullFormula<-paste(deparse(fullform),collapse=' ')
metadata$NullFormula<-paste(deparse(nullform),collapse=' ')
metadata$ImageLevelOmnibus<-omni;metadata$ImageLevelMeans<-means;metadata$ImageLevelPairs<-posthoc
metadata$AllChecksPass<-all(do.call(rbind,checks)$Pass);metadata$Warnings<-unique(warnings_seen)
jsonlite::write_json(metadata,file.path(out,'AnalysisSummary.json'),pretty=TRUE,auto_unbox=TRUE,digits=NA)
print(omni,row.names=FALSE)
cat('Output:',normalizePath(out),'\n')
