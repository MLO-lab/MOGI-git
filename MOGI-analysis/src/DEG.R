limmaDeg=function(exp,metadata){
  
  library(limma)
  
  
  exp=t(exp)
  identical(names(metadata),colnames(exp))
  level=table(metadata)
  
  
  indexClust1=which(metadata==names(level)[1])
  indexClust2=which(metadata==names(level)[2])
  
  tableClust1=exp[,indexClust1]
  tableClust2=exp[,indexClust2]
  
  
  
  exprmat=cbind(tableClust1,tableClust2)
  clusters=c(rep("class1",length(indexClust1)),rep("class2",length(indexClust2)))
  
  clusters=as.factor(clusters)
  
  
  design <- model.matrix(~ 0+clusters, data=clusters) 
  
  
  colnames(design)=levels(clusters)
  
  
  fit <- lmFit(exprmat, design)
  #dim(fit$coefficients)
  
  cont.matrix=makeContrasts(class1-class2,levels = design)
  fit2=contrasts.fit(fit,cont.matrix)
  fit2=eBayes(fit2)
  
  
  topDeg=topTable(fit2,adjust.method = "fdr",sort.by = "t" ,number = Inf)
  return(topDeg)
  
  
}






