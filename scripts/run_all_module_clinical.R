run_all_module_clinical <- function(root=getwd()) {
 root<-normalizePath(root,winslash='/',mustWork=TRUE)
 .libPaths(c(file.path(root,'work/priority1_r_lib'),file.path(root,'r_lib'),.libPaths()))
 for(p in c('dtangle','limma','matrixStats','survival','jsonlite','openssl','ggplot2')) if(!requireNamespace(p,quietly=TRUE))stop('Missing ',p)
 out<-file.path(root,'results/all_module_clinical',paste0(format(Sys.time(),'%Y%m%dT%H%M%S'),'_',Sys.getpid()));dir.create(out,recursive=TRUE)
 log<-function(...) {s<-paste(format(Sys.time(),'%FT%T%z'),paste(...,collapse=' '));cat(s,'\n');cat(s,'\n',file=file.path(out,'execution.log'),append=TRUE)}
 csv<-function(x,n)write.csv(x,file.path(out,paste0(n,'.csv')),row.names=FALSE,na='')
 sha<-function(p){con<-file(p,'rb');on.exit(close(con));paste0(as.character(openssl::sha256(con)))}
 wt<-file.path(root,'data/frozen_module_weights.csv');stopifnot(sha(wt)=='e9afda89b13e15fcf79dce1c050c03234a1cf22be2a1eed75a90b2ef422e3783');w<-read.csv(wt);mods<-sort(unique(w$module));stopifnot(length(mods)==11,!anyDuplicated(w$gene))
 selected<-readRDS(file.path(root,'submission_package/reproducibility/data/discovery_snapshot/WGCNA_results.rds'))$selected_genes
 refdir<-file.path(root,'results/all_module_clinical/reference');rmdata<-read.csv(file.path(refdir,'reference_metadata.csv'));rr<-read.csv(gzfile(file.path(refdir,'reference_log2CPM.csv.gz')),check.names=FALSE);ref<-as.matrix(rr[,-1]);rownames(ref)<-rr[[1]];rm(rr)
 rmdata<-rmdata[tolower(as.character(rmdata$eligible))=='true',];ref<-ref[,rmdata$reference_id,drop=FALSE]
 # Equal donor weight: average available N/T pseudobulks within donor/lineage.
 keys<-paste(rmdata$patient,rmdata$lineage,sep='|');gi<-split(seq_len(nrow(rmdata)),keys)
 ref<-vapply(gi,function(ii)rowMeans(ref[,ii,drop=FALSE]),numeric(nrow(ref)));refmd<-rmdata[match(names(gi),keys),];rownames(refmd)<-names(gi)
 readtab<-function(p,mark,n){con<-gzfile(p,'rt');on.exit(close(con));repeat {s<-readLines(con,1,warn=FALSE);if(!length(s))stop('Missing table ',p);if(s==mark)break};read.delim(con,nrows=n,check.names=FALSE,quote='"',comment.char='',fill=TRUE)}
 ann<-readtab(file.path(root,'data/reference/GSE39582/GPL570.annot.gz'),'!platform_table_begin',60000);sym<-trimws(ann[['Gene symbol']]);ok<-!is.na(sym)&nzchar(sym)&!grepl('///|//|;',sym)&!sym%in%c('---','NA','N/A');mapping<-unique(data.frame(probe=as.character(ann$ID[ok]),gene=sym[ok]));rm(ann)
 hc3<-function(fit,term){D<-model.matrix(fit);if(qr(D)$rank<ncol(D))stop('Rank deficient');b<-solve(crossprod(D));u<-residuals(fit)/(1-hatvalues(fit));V<-b%*%crossprod(D,D*u^2)%*%b;se<-unname(sqrt(diag(V))[term]);v<-unname(coef(fit)[term]);df<-df.residual(fit);c(effect=v,se=se,low=v-qt(.975,df)*se,high=v+qt(.975,df)*se,p=2*pt(-abs(v/se),df))}
 rows<-list();coverage<-list();phrows<-list();eligibility<-list();models<-list()
 for(cohort in c('GSE39582','GSE4554')) {
  log('READING',cohort)
  if(cohort=='GSE39582') {
   md<-read.csv(file.path(root,'results/GSE39582_magenta_composition_sensitivity/20261009T225043_27116/tables/GSE39582_scores_and_composition_proxies.csv'),check.names=FALSE,na.strings=c('','NA','N/A'));md$patient<-md$title
   md$MMR<-ifelse(md$mmr_status=='dMMR',1,ifelse(md$mmr_status=='pMMR',0,NA));md$metastasis<-ifelse(md$tnm.m=='M1',1,ifelse(md$tnm.m=='M0',0,NA));md$T_category<-suppressWarnings(as.numeric(sub('^T','',md$tnm.t)));md$T_category[!md$T_category%in%1:4]<-NA;md$N_category<-suppressWarnings(as.numeric(sub('^N','',md$tnm.n)));md$N_category[!md$N_category%in%0:2]<-NA
   md$age<-as.numeric(md$age);md$stage<-factor(md$stage,levels=as.character(1:4));md$sex<-factor(md$sex);md$location<-factor(md$location);md$split<-factor(md$dataset_split);md$chemo<-factor(md$chemotherapy.adjuvant,levels=c('N','Y'))
   series<-file.path(root,'GSE39582_series_matrix.txt.gz');clinical<-c('age','sex','stage','location','split');endpoints<-c('MMR','metastasis','T_category','N_category','RFS','OS')
  } else {
   md<-read.csv(file.path(root,'data/reference/GSE4554/GSE4554_sample_status_curated.csv'),na.strings=c('','NA','N/A'));md$patient<-md$GSM;md$MMR<-ifelse(md$MSI_status=='MSI-H',1,ifelse(md$MSI_status=='MSS',0,NA));clinical<-character();endpoints<-'MMR';series<-file.path(root,'data/reference/GSE4554/GSE4554_series_matrix.txt.gz')
  }
  stopifnot(!anyDuplicated(md$patient));tab<-readtab(series,'!series_matrix_table_begin',54675);x<-as.matrix(tab[,-1]);storage.mode(x)<-'double';rownames(x)<-tab[[1]];rm(tab);stopifnot(all(md$GSM%in%colnames(x)));x<-x[,md$GSM,drop=FALSE];if(cohort=='GSE4554'){stopifnot(all(is.finite(x)),all(x>=0));log('PREPROCESSING','MAS5 linear intensity -> log2(pmax(intensity,1))','floored values',sum(x<1));x<-log2(pmax(x,1))};map<-mapping[mapping$probe%in%rownames(x),];groups<-split(map$probe,map$gene)
  expr<-t(vapply(groups,function(p)if(length(p)==1)as.numeric(x[p,])else matrixStats::colMedians(x[p,,drop=FALSE]),numeric(ncol(x))));colnames(expr)<-md$GSM;rm(x);csv(map,paste0(cohort,'_probe_mapping'));gc(FALSE)
  scores<-sapply(mods,function(m){ww<-w[w$module==m,];obs<-intersect(ww$gene,rownames(expr));wg<-ww$weight[match(obs,ww$gene)];gcov<-length(obs)/nrow(ww);wcov<-sum(abs(wg))/sum(abs(ww$weight));coverage[[length(coverage)+1]]<<-data.frame(cohort=cohort,module=m,total=nrow(ww),mapped=length(obs),gene_coverage=gcov,weight_coverage=wcov,eligible=gcov>=.8&&wcov>=.8);if(gcov<.8||wcov<.8)return(rep(NA_real_,nrow(md)));mu<-rowMeans(expr[obs,,drop=FALSE]);sdv<-apply(expr[obs,,drop=FALSE],1,sd);z<-sweep(sweep(expr[obs,,drop=FALSE],1,mu,'-'),1,sdv,'/');z[!is.finite(z)]<-0;csv(data.frame(gene=obs,weight=wg,mean=mu,SD=sdv),paste0(cohort,'_',m,'_anchors'));as.numeric(scale(as.numeric(crossprod(wg,z)/sum(abs(wg)))))})
  common<-setdiff(intersect(rownames(ref),rownames(expr)),selected);stopifnot(length(common)>1000)
  Y<-t(limma::normalizeBetweenArrays(cbind(ref[common,,drop=FALSE],expr[common,,drop=FALSE]),method='quantile'));pure<-split(seq_len(ncol(ref)),refmd$lineage)
  markers<-dtangle::find_markers(Y[seq_len(ncol(ref)),,drop=FALSE],pure_samples=pure,data_type='rna-seq',marker_method='ratio');saveRDS(markers,file.path(out,paste0(cohort,'_reference_marker_ranking.rds')))
  stopifnot(all(lengths(markers$L)>=50));fracsets<-list()
  for(nm in c(50,100)) {
   nmark<-pmin(nm,lengths(markers$L));fit<-dtangle::dtangle(Y,pure_samples=pure,markers=markers$L,n_markers=nmark,data_type='microarray-gene');frac<-fit$estimates[ncol(ref)+seq_len(nrow(md)),,drop=FALSE];colnames(frac)<-paste0('frac_',names(pure));stopifnot(all(is.finite(frac)),max(abs(rowSums(frac)-1))<1e-6);fracsets[[as.character(nm)]]<-frac
   csv(cbind(md[,c('GSM','patient')],frac),paste0(cohort,'_dtangle_',nm,'_fractions'));csv(do.call(rbind,lapply(seq_along(pure),function(i)data.frame(lineage=names(pure)[i],gene=names(markers$L[[i]])[seq_len(nmark[i])]))),paste0(cohort,'_dtangle_',nm,'_markers'))
  }
  for(nm in names(fracsets))log('DECONVOLUTION',cohort,nm,'markers','correlation sensitivity',if(nm=='100')mean(diag(cor(fracsets[['50']],fracsets[['100']])) )else NA)
  csv(cbind(md,scores),paste0(cohort,'all_scores_metadata'))
  for(endpoint in endpoints) {
   d<-md;isSurv<-endpoint%in%c('RFS','OS');base<-clinical
   if(endpoint%in%c('metastasis','T_category','N_category'))base<-setdiff(base,'stage')
   if(isSurv){d$time<-as.numeric(d[[if(endpoint=='RFS')'rfs.delay' else 'os.delay (months)']]);d$event<-as.numeric(d[[if(endpoint=='RFS')'rfs.event' else 'os.event']]);base<-c(clinical,'MMR');if(endpoint=='RFS')base<-c(base,'chemo')}
   d<-cbind(d,fracsets[['50']]);fraccols<-setdiff(colnames(fracsets[['50']]),'frac_epithelial');f100<-fracsets[['100']];colnames(f100)<-paste0(colnames(f100),'_100');d<-cbind(d,f100);frac100<-paste0(fraccols,'_100')
   needed<-c(base,fraccols,frac100,if(isSurv)c('time','event')else endpoint);keep<-complete.cases(d[,needed,drop=FALSE]);if(isSurv)keep<-keep & is.finite(d$time)&d$time>0 & d$event%in%c(0,1);if(endpoint=='RFS')keep<-keep & as.character(d$stage)%in%c('2','3');keep[is.na(keep)]<-FALSE
   eligibility[[length(eligibility)+1]]<-data.frame(cohort=cohort,endpoint=endpoint,patient=d$patient,eligible=keep);d<-droplevels(d[keep,]);adjust<-list(raw=character(),clinical=base,deconvolved=c(base,fraccols),deconvolved_100=c(base,frac100))
   for(m in mods)for(model in names(adjust)) {
    d$score<-scores[keep,m];r<-data.frame(cohort=cohort,endpoint=endpoint,module=m,model=model,n=nrow(d),events=if(isSurv)sum(d$event)else NA,effect=NA_real_,se=NA_real_,low=NA_real_,high=NA_real_,p=NA_real_,status='not_estimated');key<-paste(cohort,endpoint,m,model,sep='|')
    tryCatch({
     if(any(!is.finite(d$score)))stop('Insufficient module coverage')
     if(isSurv){form<-reformulate(c('score',adjust[[model]]),response='survival::Surv(time,event)');D<-model.matrix(form,d)[,-1,drop=FALSE];if(qr(D)$rank<ncol(D))stop('Rank deficient');if(sum(d$event)/ncol(D)<5)stop('Fewer than 5 events per coefficient');fit<-survival::coxph(form,d,ties='efron',x=TRUE,y=TRUE);v<-summary(fit)$coefficients['score',];r$effect<-v['coef'];r$se<-v['se(coef)'];r$low<-r$effect-qnorm(.975)*r$se;r$high<-r$effect+qnorm(.975)*r$se;r$p<-v['Pr(>|z|)'];ph<-survival::cox.zph(fit)$table;phrows[[length(phrows)+1]]<-data.frame(cohort=cohort,endpoint=endpoint,module=m,model=model,term=rownames(ph),p=ph[,'p'])
     }else{fit<-lm(reformulate(c(endpoint,adjust[[model]]),response='score'),d);v<-hc3(fit,endpoint);r$effect<-v['effect'];r$se<-v['se'];r$low<-v['low'];r$high<-v['high'];r$p<-v['p']}
     r$status<-'estimated';models[[key]]<-fit
    },error=function(e){r$status<<-conditionMessage(e)})
    rows[[length(rows)+1]]<-r
   }
   log('ENDPOINT_FINISHED',cohort,endpoint,nrow(d))
  };rm(expr,Y);gc(FALSE)
 }
 results<-do.call(rbind,rows);results$q_endpoint<-NA_real_;results$q_joint_primary<-NA_real_
 for(k in unique(paste(results$cohort,results$endpoint,results$model))){i<-which(paste(results$cohort,results$endpoint,results$model)==k);results$q_endpoint[i]<-p.adjust(results$p[i],'BH',n=11)}
 for(model in unique(results$model)){i<-which(results$cohort=='GSE39582' & results$model==model & results$endpoint%in%c('MMR','metastasis','RFS','OS'));results$q_joint_primary[i]<-p.adjust(results$p[i],'BH',n=44)}
 results$HR<-ifelse(results$endpoint%in%c('RFS','OS'),exp(results$effect),NA);results$HR_low<-ifelse(results$endpoint%in%c('RFS','OS'),exp(results$low),NA);results$HR_high<-ifelse(results$endpoint%in%c('RFS','OS'),exp(results$high),NA)
 csv(results,'all_module_clinical_associations');csv(do.call(rbind,coverage),'module_coverage');csv(do.call(rbind,eligibility),'patient_eligibility');csv(do.call(rbind,phrows),'Cox_PH_diagnostics');saveRDS(models,file.path(out,'model_objects.rds'));writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
 file.copy(file.path(root,'discovery_composition/ALL_MODULE_CLINICAL_PROTOCOL.md'),out);file.copy(file.path(root,'discovery_composition/run_all_module_clinical.R'),out);jsonlite::write_json(list(status='COMPLETED',signature_sha256=sha(wt),modules=mods,limitations=c('Exploratory associations','Estimated composition, not measured fractions','No tumor diameter or verified DSS','No clinical prediction validation')),file.path(out,'manifest.json'),auto_unbox=TRUE,pretty=TRUE);log('COMPLETED',out);invisible(out)
}
tryCatch(withCallingHandlers(run_all_module_clinical(),warning=function(w){message('MODEL_WARNING: ',conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)message('Analysis stopped safely: ',conditionMessage(e)))
