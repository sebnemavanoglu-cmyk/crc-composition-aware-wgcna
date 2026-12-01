# Run from the project root. Base R + existing rhdf5, Matrix, jsonlite.
# Descriptive maps, not a new patient-level hypothesis test.
main <- function() {
 .libPaths(c('r_lib', .libPaths()))
 for(p in c('rhdf5','Matrix','jsonlite')) if(!requireNamespace(p,quietly=TRUE)) stop('Missing package: ',p)
 root <- getwd(); out <- file.path(root,'output/all_module_GO_spatial'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
 sample <- 'SN048_A121573_Rep1' # same first-sorted eligible section as the existing figure; not effect-selected
 d <- file.path(root,'data/reference/ST_CRC_CMS')
 h <- file.path(d,'counts',sample,'filtered_feature_bc_matrix.h5')
 ap <- file.path(d,'annotations/Pathology_SpotAnnotations',paste0('Pathologist_Annotations_',sample,'.csv'))
 cp <- file.path(d,'coordinates',sample,'tissue_positions_list.csv')
 wp <- file.path(root,'data/frozen_module_weights.csv')
 w <- read.csv(wp); colors <- c('turquoise','blue','brown','yellow','green','red','black','pink','magenta','purple','greenyellow')
 a <- rhdf5::h5read(h,'matrix'); rhdf5::H5close()
 x <- Matrix::sparseMatrix(i=as.integer(a$indices)+1L,p=as.integer(a$indptr),x=as.numeric(a$data),dims=as.integer(a$shape))
 genes <- as.character(a$features$name); bars <- as.character(a$barcodes)
 ann <- read.csv(ap,check.names=FALSE); coords <- read.csv(cp,header=FALSE,col.names=c('Barcode','in_tissue','array_row','array_col','pixel_y','pixel_x'))
 stopifnot(!anyDuplicated(bars),!anyDuplicated(ann$Barcode),!anyDuplicated(coords$Barcode),all(bars %in% ann$Barcode),all(bars %in% coords$Barcode))
 ann <- ann[match(bars,ann$Barcode),]; coords <- coords[match(bars,coords$Barcode),]; lib <- Matrix::colSums(x)
 labels <- as.character(ann[[2]]); labels[is.na(labels)] <- 'UNLABELED'
 keep <- lib>0 & tolower(labels)!='exclude' & coords$in_tissue==1
 x <- x[,keep,drop=FALSE]; coords <- coords[keep,]; labels <- labels[keep]; lib <- lib[keep]; bars <- bars[keep]
 uniquegene <- !duplicated(genes) & !duplicated(genes,fromLast=TRUE)
 scores <- matrix(NA_real_,ncol(x),11,dimnames=list(bars,paste0('Module_',1:11))); coverage <- list()
 for(k in 1:11) {
  ww <- w[w$module==colors[k],]; ix <- match(ww$gene,genes); use <- !is.na(ix); use[use] <- uniquegene[ix[use]]
  wc <- sum(abs(ww$weight[use]))/sum(abs(ww$weight)); gc <- mean(use)
  coverage[[k]] <- data.frame(module=k,n_genes=sum(use),total=nrow(ww),gene_coverage=gc,weight_coverage=wc,eligible=gc>=.8 & wc>=.8)
  if(gc<.8 || wc<.8) next
  e <- log1p(sweep(as.matrix(x[ix[use],,drop=FALSE]),2,lib,'/')*10000)
  sdg <- apply(e,1,sd); z <- sweep(sweep(e,1,rowMeans(e),'-'),1,sdg,'/'); z[!is.finite(z)] <- 0
  s <- as.numeric(crossprod(ww$weight[use],z))/sum(abs(ww$weight[use]))
  if(sd(s)>0) scores[,k] <- as.numeric(scale(s))
 }
 coverage <- do.call(rbind,coverage); write.csv(coverage,file.path(out,'spatial_module_coverage.csv'),row.names=FALSE)
 write.csv(data.frame(sample=sample,Barcode=bars,coords,source_pathology=labels,scores,check.names=FALSE),file.path(out,'same_section_all_module_scores.csv'),row.names=FALSE)
 pal <- hcl.colors(101,'Blue-Red 3'); categories <- sort(unique(labels)); pc <- setNames(hcl.colors(length(categories),'Dark 3'),categories)
 draw <- function() {
  par(mfrow=c(3,4),mar=c(.5,.5,2,.5),oma=c(4,1,3,1),bg='white')
  plot(coords$pixel_x,-coords$pixel_y,pch=16,cex=1.05,col=pc[labels],asp=1,axes=FALSE,xlab='',ylab='',main='Source pathology',cex.main=1)
  legend('topleft',legend=categories,col=pc,pch=16,bty='n',cex=.65)
  for(k in 1:11) {
   ss <- scores[,k]; idx <- round((pmax(-2,pmin(2,ss))+2)/4*100)+1L
   plot(coords$pixel_x,-coords$pixel_y,pch=16,cex=1.05,col=ifelse(is.na(ss),'#CCCCCC',pal[idx]),asp=1,axes=FALSE,xlab='',ylab='',main=paste('Module',k),cex.main=1)
   if(all(is.na(ss))) text(mean(range(coords$pixel_x)),-mean(range(coords$pixel_y)),'Insufficient coverage',cex=.65)
  }
  mtext(paste('All 11 fixed programs on the same measured Visium section |',sample),outer=TRUE,side=3,line=1,cex=1.05)
  mtext('Shared scale: blue = -2 SD; white = 0; red = +2 SD (display clipped). Within-section calibration, not cross-module absolute activity.',outer=TRUE,side=1,line=1,cex=.75)
  mtext('Exploratory single-section map; mixed spots; no HD/cell-resolution claim or patient-level inference.',outer=TRUE,side=1,line=2.4,cex=.75)
 }
 png(file.path(out,'All_11_modules_same_Visium_section.png'),width=3600,height=2550,res=220); draw(); dev.off()
 pdf(file.path(out,'All_11_modules_same_Visium_section.pdf'),width=16.36,height=11.59); draw(); dev.off()
 # Pathology summaries are descriptive spot means, not independent replicates.
 tab <- aggregate(as.data.frame(scores),list(source_pathology=labels),mean,na.rm=TRUE)
 write.csv(tab,file.path(out,'descriptive_pathology_mean_scores.csv'),row.names=FALSE)
 jsonlite::write_json(list(sample=sample,date=as.character(Sys.time()),inputs=as.list(tools::md5sum(c(h,ap,cp,wp))),score='log1p(counts/library*10000); within-section gene z scores; fixed weighted mean divided by absolute weight sum; within-section score SD',coverage_threshold=.8,display='shared +/-2 SD clipped color scale',limitations=c('not Visium HD','no histology image registered here','mixed spots','one section, descriptive','not composition-adjusted','not cross-module absolute activity')),file.path(out,'spatial_provenance.json'),pretty=TRUE,auto_unbox=TRUE)
 writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
 message('Maps completed: ',out)
}
tryCatch(main(),error=function(e) {message('Stopped safely: ',conditionMessage(e)); invisible(NULL)})

