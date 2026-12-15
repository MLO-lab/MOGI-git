gsea<-function(topDeg,genesets,stat="p"){
  library(fgsea)
  library(GSEABase)
  pathways_list <- geneIds(genesets)
  
  trans=topDeg
  dim(trans)
  colnames(trans)
  
  if(stat=="t"){
    stats <- topDeg$t
    names(stats)=rownames(topDeg)
    stats <- sort(stats, decreasing = TRUE)
  } else if(stat=="p"){
    pvals <- pmax(topDeg$P.Value, 1e-300)
    stats <- -log10(pvals) * sign(topDeg$t)
    names(stats)=rownames(topDeg)
    stats <- sort(stats, decreasing = TRUE)
  } else{
    stop("Error: for stat parameter enter t or p ")
  }
  
  fgsea_res3 <- fgsea(
    pathways = pathways_list,
    stats    = stats,       # Your ranked gene list
    minSize  = 10,
  )
  return(fgsea_res3)
}
