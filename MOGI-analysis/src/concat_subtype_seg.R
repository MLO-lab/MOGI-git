
concat_subtype_seg<-function(strings){
  library(dplyr)
  # Split into parts
  parts <- strsplit(strings, " ")
  
  # Data frame with first word (x) and the rest (yz)
  df <- data.frame(
    x = sapply(parts, `[`, 1),
    yz = sapply(parts, function(p) paste(p[-1], collapse = " ")),
    stringsAsFactors = FALSE
  )
  
  library(dplyr)
  
  # Build collapsed mapping
  collapsed <- df %>%
    group_by(yz) %>%
    summarise(new_str = paste(unique(x), collapse = ","), .groups = "drop") %>%
    mutate(new_str = paste(new_str, yz))
  
  # Join back to original
  result <- df %>%
    left_join(collapsed, by = "yz") %>%
    pull(new_str)
  result <- gsub("LUNSC", "LUAD", result)  # replace LUNSC with LUAD
  return(result)
  
}

