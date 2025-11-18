#' NBmetaR
#'
#' This function calculates the NBmetaRscores based on a given gene expression matrix.
#' The expression matrix should have rows as samples and columns as genes.
#' If the matrix is missing required genes, an error will be thrown.
#'
#' @param my_expr A numeric matrix with rows as samples and columns as genes.
#' @return A data frame with sample names and their NBmetaR scores.
#' @export
predict_NBmetaR <- function(my_expr) {
  required_genes <- c("ACHE","ADCY1","AGPAT4","DPYD","ENTPD3","INPP4B","MTHFD2","NME4","PDE11A" ,"PIK3CD","PLCD4","POLA2","POLD1","POLR3D","PRIM1","RRM2","UCK2")
  missing_genes <- required_genes[!required_genes %in% colnames(my_expr)]
  if (length(missing_genes) > 0) {
    stop("Error: The following genes are missing in the expression matrix and are required for NBmetaRscore calculation: ",
         paste(missing_genes, collapse = ", "), ". Please provide a complete expression matrix.")
  }
  load(system.file("data/fit.rdata", package = "NBmetaRscore"))
  NBmetaRscore <- cbind(rownames(my_expr), NBmetaRscore=predict(fit, newdata = my_expr)$predicted)
  return(NBmetaRscore)
}
