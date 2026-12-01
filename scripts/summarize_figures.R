# Run after enrichment and map scripts, from project root.
o <- file.path(getwd(),'output/all_module_GO_spatial')
d <- read.csv(file.path(o,'descriptive_pathology_mean_scores.csv'),check.names=FALSE)
m <- as.matrix(d[,-1]); storage.mode(m) <- 'double'; pal <- hcl.colors(101,'Blue-Red 3')
spots <- read.csv(file.path(o,'same_section_all_module_scores.csv'),check.names=FALSE)
ns <- table(spots$source_pathology)
draw_regions <- function() {
 par(mar=c(9,20,4,2)); plot.new(); plot.window(xlim=c(.5,11.5),ylim=c(.5,nrow(m)+.5))
 for(i in seq_len(nrow(m))) for(j in 1:11) {
  v <- m[i,j]; col <- if(is.finite(v)) pal[round((max(-2,min(2,v))+2)/4*100)+1] else '#dddddd'
  rect(j-.48,i-.48,j+.48,i+.48,col=col,border='white'); text(j,i,if(is.finite(v)) sprintf('%.2f',v) else 'NA',cex=.78)
 }
 axis(1,at=1:11,labels=paste('Module',1:11),las=2,tick=FALSE); axis(2,at=seq_len(nrow(m)),labels=paste0(d[[1]],' (n=',ns[d[[1]]],')'),las=2,tick=FALSE,cex.axis=.75)
 title(main='Same-section mean module scores by source pathology')
 mtext('Descriptive spot means, within-section SD; colors clipped at +/-2. No patient-level inference.',side=1,line=7,cex=.75)
}
png(file.path(o,'Pathology_module_summary.png'),width=2400,height=1300,res=180);draw_regions();dev.off()
pdf(file.path(o,'Pathology_module_summary.pdf'),width=13.33,height=7.22);draw_regions();dev.off()
f <- file.path(o,'all_modules_GO_full_results.csv')
if(file.exists(f)) {
 g <- read.csv(f); g$significant <- tolower(as.character(g$significant))=='true'; b <- g[g$source=='GO:BP' & g$significant,]
 pdf(file.path(o,'All_modules_GO_BP_summary.pdf'),width=11,height=7)
 for(k in 1:11) {
  s <- b[b$module_number==k,];s <- head(s[order(s$adjusted_p),],8)
  par(mar=c(5,22,4,2))
  if(nrow(s)) {
   labs <- vapply(s$term_name,function(z) paste(strwrap(z,42),collapse='\n'),character(1))
   barplot(rev(-log10(pmax(s$adjusted_p,1e-300))),names.arg=rev(labs),horiz=TRUE,las=1,col='#007E87',border=NA,cex.names=.7,xlab='-log10(g:SCS adjusted P)',main=paste('Module',k,'| strongest significant GO biological processes'))
  } else {plot.new();title(main=paste('Module',k,'| no significant GO:BP terms'))}
  mtext('Complete module membership; 5,000 discovery genes as background. Overlapping annotations do not establish pathway activity.',side=1,line=3.7,cex=.7)
 }
 dev.off()
}

