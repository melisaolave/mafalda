#' Calculate Pairwise Population FST
#'
#' Calculates pairwise genetic differentiation (FST) between populations
#' using Nei's FST estimator. The function iteratively subsets the
#' genind object to compare pairs of populations and generates a matrix
#' of pairwise FST values.
#'
#' @param gind A genind object containing the genetic data and population
#'   assignments. Population information is retrieved from the \code{pop}
#'   slot unless explicitly provided through the \code{pop} argument.
#' @param save.temp Logical. If \code{TRUE} (default), saves an intermediate
#'   pairwise FST table to a file named \code{"fst.temp.txt"} during
#'   calculations.
#' @param output Character string specifying the name or path of the output
#'   CSV file containing the pairwise FST matrix. Defaults to
#'   \code{"fst.table.csv"}.
#' @param start Integer indicating the population index from which pairwise
#'   comparisons should start. Defaults to \code{1}. This argument can be
#'   used to resume calculations from a given population index.
#' @param pop Optional character vector specifying the populations to include
#'   in the analysis. If \code{NULL} (default), population names are
#'   extracted from the genind object using \code{adegenet::pop()}.
#'
#' @return A numeric vector containing the pairwise FST estimates calculated
#'   during the analysis. The function also writes a CSV file containing
#'   the pairwise FST matrix to the path specified by \code{output}.
#'   If \code{save.temp = TRUE}, an intermediate table is also written
#'   to \code{"fst.temp.txt"}.
#'
#' @details
#' Pairwise FST values are calculated using
#' \code{hierfstat::pairwise.neifst()}, after subsetting the genind object
#' to include only the two populations being compared.
#' The resulting estimates are assembled into a population-by-population
#' matrix.
#'
#' @seealso \code{\link[hierfstat]{pairwise.neifst}},
#'   \code{\link[adegenet]{genind}},
#'   \code{\link[adegenet]{pop}}
#'
#' @examples
#' \dontrun{
#' library(adegenet)
#' library(hierfstat)
#'
#' # Calculate pairwise FST between all populations
#' fst <- pairwise.pop.fst(
#'   gind = my.genind,
#'   save.temp = TRUE,
#'   output = "fst.table.csv"
#' )
#'
#' # Calculate pairwise FST starting from the second population
#' fst <- pairwise.pop.fst(
#'   gind = my.genind,
#'   start = 2,
#'   output = "fst.table.csv"
#' )
#' }
#'
#' @importFrom adegenet pop
#' @importFrom hierfstat pairwise.neifst
#' @export
pairwise.pop.fst <- function(gind, save.temp=T,output="fst.table.csv", start=1, pop=NULL){
  if(is.null(pop)){
    pop <- as.character(unique(pop(gind)));
  }
  fst.table <- data.frame(1:length(pop));
  fst.vecPlot <- NULL;
  dist.vecPlot <- NULL;
  count <- start+1;
  guion <- rep("-", start-1)
  for(i in start:length(pop)){
    if(length(pop) != count-1){
      fst.vec <- NULL;
      new.pop <- pop[count:length(pop)];
      for(j in 1:length(new.pop)){
        cat("Calculating Fst between pop", pop[i], "and", new.pop[j], "\n");
        subset <- gind[gind$pop == pop[i]| gind$pop == new.pop[j]];
        fst <- pairwise.neifst(subset);
        fst.vec <- c(fst.vec, fst[2]);
        fst.vecPlot <- c(fst.vecPlot, fst[2]);
      }
      guion <- c(guion, "-");
      fst.vec <- c(guion, fst.vec);
      fst.table <- data.frame(fst.table, fst.vec);
      count <- count +1;
      if(save.temp){
        temp <- as.data.frame(fst.table[,2:ncol(fst.table)])
        rownames(temp) <- pop
        write.table(temp, "fst.temp.txt", sep=",", col.names=F, row.names=T, quote=F);
      }
      
    }
  }
  new.fst.table <- as.data.frame(fst.table[,2:ncol(fst.table)]);
  rownames(new.fst.table) <- pop
  colnames(new.fst.table) <- pop[start:(length(pop)-1)];
  write.table(new.fst.table, output, sep=",", col.names=T, row.names=T, quote=F);
  return(fst.vecPlot)
}
