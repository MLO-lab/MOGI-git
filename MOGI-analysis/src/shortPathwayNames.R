clean_name <- function(x) {
  
  # --- Rule 1: hallmark50 pathways ---
  if (grepl("^hallmark50_", x)) {
    
    no_prefix <- sub("^hallmark50_", "", x)           # remove hallmark50_
    parts <- strsplit(no_prefix, "_")[[1]]
    
    # --- Rule 3: if MYC inside → keep first 2 parts ---
    if (grepl("MYC", no_prefix)) {
      n <- min(2, length(parts))
      return(paste(parts[1:n], collapse = "_"))
    }
    
    if (grepl("bile_acis_metabolism", x)) {
      return("bile_acids")
    }
    
    # otherwise keep ONLY the first word
    return(parts[1])
  }
  if (grepl("human_lung_not_cancer",x)){
    parts <- strsplit(x, "_")[[1]]
    n <- c(1:5,(length(parts)-1))
    return(paste(parts[n], collapse = "_"))
    
  }
  
  if (grepl("human_lung",x)){
    parts <- strsplit(x, "_")[[1]]
    n <- c(1:3,(length(parts)-1))
    return(paste(parts[n], collapse = "_"))
    
  }
  
  # --- Rule 2: non-hallmark pathways ---
  parts <- strsplit(x, "_")[[1]]
  
  # if MYC appears anywhere (rare but covered)
  if (grepl("MYC", x)) {
    n <- min(2, length(parts))
    return(paste(parts[1:n], collapse = "_"))
  }
  
  if (grepl("EGFR_Mischel2003_12700671", x)) {
    return("EGFR")
  }
  
  if (grepl("classical_PCA_Collisson2011", x)) {
    return("classical_PCA")
  }
  
  if (grepl("Coactivation_molecules_Bagaev2021", x)) {
    return("Coactivation_molecules")
  }
  
  if (grepl("Endothelium_Bagaev2021", x)) {
    return("Endothelium")
  }
  
  if (grepl("B_cells_Bagaev2021", x)) {
    return("B_cells")
  }
  
  # default: keep first 3 parts
  n <- min(3, length(parts))
  return(paste(parts[1:n], collapse = "_"))
}

