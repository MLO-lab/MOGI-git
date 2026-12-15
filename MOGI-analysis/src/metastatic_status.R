
metastatic_status=function(new_metaData2_complete,morphology_cluster,name){
  
  new_metaData2_complete=new_metaData2_complete %>%
    filter(patient_id %in% morphology_cluster$patient_id)
  
  immuneTab=new_metaData2_complete[,c(1,3,11)]
  prev_colname=colnames(immuneTab)
  temp=c("cohort_id","patient_id","stat_metastatic")
  names(temp)=prev_colname
  colnames(immuneTab)=temp
  immuneTab=na.omit(immuneTab)
  immuneTab=unique(immuneTab)
  dim(immuneTab)
  
  # immuneTab = immuneTab %>%
  #   filter(patient_id %in% morphology_cluster_SCLC$patient_id)
  
  
  
  immuneTab$stat_metastatic <- factor(immuneTab$stat_metastatic,
                                      levels = c("Pre-metastatic", "Unknown", "Metastatic"))
  
  #clusters=data.frame(patient_id=names(cluster),cluster=cluster)
  #morphology_cluster=merge(morphology,clusters,by="patient_id")
  #all.equal(clusters$patient_id,rownames(morphology))
  
  
  
  
  morphology_cluster_immune=merge(immuneTab,morphology_cluster,by = c("patient_id","cohort_id"))
  
  table(morphology_cluster_immune$Cluster, morphology_cluster_immune$stat_metastatic)
  
  
  pvalClust=chisq.test(table(morphology_cluster_immune$Cluster, morphology_cluster_immune$stat_metastatic))
  pvalClust$p.value
  morphology_cluster_immune$Cluster=as.factor(morphology_cluster_immune$Cluster)
  library(ggplot2)
  
  p=ggplot(morphology_cluster_immune, aes(x = stat_metastatic, fill = Cluster)) +
    geom_bar(position = "fill") +  # relative proportions
    scale_y_continuous(labels = scales::percent_format()) +
    theme_minimal() +
    labs(title = paste0("Proporttion of Metastatic Status Across ",name ,"_Clusters pval=",pvalClust$p.value),
         x = "Metastatic Status", y = "Proportion")
  tab=table(morphology_cluster_immune$Cluster, morphology_cluster_immune$stat_metastatic)
  res=list("tab"=tab,"p"=p)
  
  return(res)
  
}
