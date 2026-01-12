export_gseGO_with_counts <- function(gsego_result, filename = "gseGO_results.tsv") {
  
  # Convert to dataframe
  results_df <- as.data.frame(gsego_result)
  
  # Ensure core_enrichment is character
  results_df$core_enrichment <- as.character(results_df$core_enrichment)
  
  # Calculate core_enrichment_count
  results_df$core_enrichment_count <- sapply(
    strsplit(results_df$core_enrichment, "/", fixed = TRUE),
    function(x) {
      if (is.na(x[1]) || x[1] == "") {
        return(0)
      }
      length(x)
    }
  )
  
  # Reorder columns nicely
  preferred_order <- c("ID", "Description", "setSize", "enrichmentScore", "NES",
                       "pvalue", "p.adjust", "qvalue", "core_enrichment_count",
                       "core_enrichment", "rank", "leading_edge")
  
  
  
  # ~~~~~~~~~~~~~~~~~~~
  # Check your version
#  packageVersion("clusterProfiler")
  # Versions < 3.14 had some qvalue issues
  
  # Try recalculating manually
#@  if ("qvalue" %in% names(results_df)) {
     # Remove the suspect qvalues
#@     results_df$qvalue <- NULL
     
    # Recalculate properly
#@    qobj <- tryCatch({
#@       qvalue::qvalue(results_df$pvalue)
#@     }, error = function(e) {
#@       cat("qvalue error:", e$message, "\n")
#@       return(NULL)
#@     })
    
#@    if (!is.null(qobj)) {
#@       results_df$qvalue_proper <- qobj$qvalues
#@     }
#@   }
  # ~~~~~~~~~~~~~~~~~~~
  
  # Keep only existing columns
  existing_cols <- intersect(preferred_order, names(results_df))
  other_cols <- setdiff(names(results_df), preferred_order)
  results_df <- results_df[, c(existing_cols, other_cols)]
  
  # Sort by significance
  results_df <- results_df[order(results_df$p.adjust, -abs(results_df$NES)), ]
  
  # Export
  write.table(results_df,
              file = filename,
              sep = "\t",
              quote = FALSE,
              row.names = FALSE,
              na = "")
  
  message("Exported ", nrow(results_df), " GO terms to: ", filename)
  message("core_enrichment_count column added (range: ", 
          min(results_df$core_enrichment_count), "-", 
          max(results_df$core_enrichment_count), ")")
  
  return(invisible(results_df))
}

# Usage
# export_gseGO_with_counts(gsego_result, "my_gseGO_counts.tsv")