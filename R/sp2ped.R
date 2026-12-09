#' Convert Individual Identifiers to Species Identifiers in a PED File
#'
#' Replaces individual identifiers in a PED file with their corresponding
#' species identifiers using an individual-to-species mapping file.
#' This function is useful for preparing genetic datasets for
#' downstream analyses at the species level.
#'
#' @param ped.name Character string specifying the path to the input PED file.
#'   The file is read line by line.
#' @param Imap.name Character string specifying the path to the individual-to-
#'   species mapping file. The file must be tab-delimited and contain two
#'   columns: \code{traits}, with individual identifiers, and \code{species},
#'   with the corresponding species identifiers. Defaults to
#'   \code{"Imap.txt"}.
#' @param output Character string specifying the path and name of the output
#'   PED file.
#' @param sep Character string specifying the field separator in the output
#'   file. Defaults to a space (\code{" "}). If another separator is
#'   provided, all spaces in the processed PED file are replaced with it.
#'
#' @return Writes a modified PED file to the specified output path.
#'   Individual identifiers matching the entries in the \code{traits} column
#'   are replaced with their corresponding species identifiers from the
#'   \code{species} column.
#'
#' @details
#' The function reads the PED file and iterates over the rows of the mapping
#' file. For each individual, it replaces the individual identifier in the
#' first two fields of the PED file with the corresponding species identifier.
#' A progress message is printed during processing.
#'
#' @examples
#' \dontrun{
#' sp2ped(
#'   ped.name = "input.ped",
#'   Imap.name = "Imap.txt",
#'   output = "species.ped"
#' )
#'
#' # Export the resulting PED file using tabs as separators
#' sp2ped(
#'   ped.name = "input.ped",
#'   Imap.name = "Imap.txt",
#'   output = "species.ped",
#'   sep = "\t"
#' )
#' }
#'
#' @export

sp2ped <- function(ped.name, Imap.name="Imap.txt", output, sep=" "){
  ped <- readLines(ped.name)
  Imap <- read.table(Imap.name, sep="\t", header=T)
  for(i in 1:nrow(Imap)){
    ind <- as.character(Imap$traits[i])
    sp <- as.character(Imap$species[i])
    ped<-gsub(pattern=paste("^",ind," ",ind," ", sep=""), replacement=paste(ind, " ",sp, " ", sep=""), ped)
    cat(i, "/", nrow(Imap), "done\n")
  }
  if(sep != " "){
    ped <- gsub(pattern=" ", replacement=sep, ped)
  }
  write(ped,output)
}
