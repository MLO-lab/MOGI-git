#' Plot feature loadings for selected factors
#'
#' \code{plot_top_loadings} visualizes the top features with the highest loadings
#' for one or more latent factors and a selected data view in a fitted MOGI model.
#'
#' @param object Output object from \code{\link{mogi}} containing the trained
#'   model, including the embedded \code{MOFA2} object used for downstream
#'   analysis and visualization.
#'
#' @param factors A character vector specifying factor names, or an integer
#' vector indicating factor indices. Multiple factors can be provided.
#'
#' @param topG Number of top features(genes) to display per factor. Default is 20.
#'
#' @param view A character string specifying the view name, or an integer
#' indicating the index of the view.
#'
#'
#' @param ABS Logical indicating whether to rank features based on absolute
#'   loadings. Default is FALSE.
#'
#'
#'
#' @details
#' Feature loadings represent the contribution of each feature to a latent
#' factor. Visualizing the top loadings helps interpret the biological or
#' functional meaning of the factors.
#'
#' When multiple factors are provided, the top features are selected separately
#' for each factor.
#'
#' Loadings are relative within each view and factor, and should not be
#' interpreted on an absolute scale. For improved interpretability, scaling
#' the loadings (\code{scale=TRUE}) is recommended.
#'
#' @return plots showing the top features ranked by their loadings for the
#'   selected factors and view.
#'
#'
#' @export



plot_top_loadings<-function(object,factors=10,topG=20,view="exp",ABS=FALSE){

  if(!is.null(object$sorted_rescored_MOFAobject)){
    MOFAobject=object$sorted_rescored_MOFAobject
  }
  else if(!is.null(object$sorted_MOFAobject)){
    MOFAobject=object$sorted_MOFAobject
  } else {
    MOFAobject=object$MOFAobject
  }
  #MOFAobject=object$MOFAobject
  binary_genesets=object$opts$binary_genesets

  if(view %in% names(MOFAobject@dimensions$D)){
    Ws_sorted=MOFAobject@expectations$W


    Wsorted=Ws_sorted[[view]]

    plots=list()
    for(f in factors){
      #factName=colnames(Wsorted)[f]
      if(is.numeric(f)){
        factName=colnames(Wsorted)[f]
      } else if(is.character(f)){
        factName=f
      } else{
        stop("Error: factors should be a numeric vector or full factors name in the MOFAobject")
      }
      loadingF=Wsorted[,f]
      contains_hidden <- grepl("hidden", factName)
      loadingF_sorted_Fil = loadingF[order(abs(loadingF),decreasing = T)[1:topG]]
      if(ABS){
        loadingF_sorted_Fil=abs(loadingF_sorted_Fil)
      }

      namesTop=names(loadingF_sorted_Fil)
      interGenes=c()
      if(!contains_hidden){
        geneIDsF=names(which(binary_genesets[factName,]==1))

        interGenes=intersect(geneIDsF,namesTop)
      }
      cats=rep("Inferred",topG)
      names(cats)=namesTop
      if(length(interGenes)>0)
      {
        cats[interGenes]="Annotated"
      }
      data <- data.frame( Feature = names(loadingF_sorted_Fil), Loading = loadingF_sorted_Fil , Category = cats)
      data$Feature <- reorder(data$Feature, data$Loading)

      p<-ggplot(data, aes(x = Loading, y = Feature)) +
        geom_point(aes(color = Category), size = 3) +       # Points with category-specific color
        theme_minimal() +                                   # Minimal theme for clean look
        labs(title = paste0(factName,"_Rank_",f), x = "Loading", y = "Feature") + # Axis labels and title
        scale_color_manual(values = c("Inferred" = "red", "Annotated" = "black")) +    # Manual color assignment to match the image
        theme(
          axis.title.y = element_text(angle = 90, vjust = 0.5),
          axis.text.y = element_text(size = 10),            # Adjust size of feature labels
          plot.title = element_text(hjust = 0.5),            # Center align title
          text = element_text(size = 16)
        )
      # ggsave( filename = paste0(pathsave,"/view_",view,"/detailed",factName,"_Rank_",f,".pdf"),
      #         plot = p,
      #         device = "pdf",
      #         width = 8, height = 6 )
      plots[[factName]]=p
      #names(plots)[f]=factName
    }
    return(plots)
  }else {
    stop ("view paramter only get names of one of the views")
  }

}

