#' The function reads the BPP MCMC output and removes the initial samples
#' according to the specified burn-in fraction. It identifies all columns
#' whose names contain \code{"theta"}, converts their values into effective
#' population size estimates by dividing theta by four times the mutation
#' rate, and calculates summary statistics for each parameter.
#'
#' Parameter identifiers are extracted from column names using the pattern
#' \code{"theta_(.*)"}.
#'
#' @examples
#' \dontrun{
#' # Estimate Ne using a mutation rate of 1e-8 per site per generation
#' Ne <- get.bpp.Ne(
#'   mcmc.name = "bpp.mcmc.txt",
#'   mut.rate = 1e-8,
#'   burnin = 0.1,
#'   outname = "Ne.summary.txt"
#' )
#' }
#'
#' @export
get.bpp.Ne <- function(mcmc.name, mut.rate, burnin=0.1, outname){
  table <- read.table(mcmc.name, sep="\t", header=T)
  # apply burnin
  burnin.rows <- nrow(table)*burnin
  new.table <- table[burnin.rows:nrow(table),]
  
  #calculate Ne per theta column
  theta.col <- grep(pattern="theta", colnames(new.table))
  summ.table <- NULL
  row.name.vec <- NULL
  for(i in 1:length(theta.col)){
    col <- new.table[,theta.col[i]]
    col <- col/(4*mut.rate)
    stats <- c(summary(col), sd(col))
    names(stats)[7] <- "sd"
    row.name.vec[i] <- gsub(pattern="theta_(.*)",replacement="\\1", colnames(new.table)[theta.col[i]])
    summ.table <- rbind(summ.table, stats)
  }
  row.names(summ.table) <- row.name.vec
  write.table(summ.table, outname, quote=F, col.names = T, sep="\t")
  return(summ.table)
}