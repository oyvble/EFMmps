#' @title freqImport
#' @author Oyvind Bleka
#' @description Imports allele frequencies directly from file(s) or URLs
#' @details The function supports XML as input, directly from an URL or local file (for instance from the STRidER webpage).
#' @param f The path of file(s) or an url. If file(s), then the url argument must be FALSE.
#' @return dblist A list giving the population frequencies for every population
#' @export

freqImport = function(f=NULL) {
 if(is.null(f) || length(f)==0) {
  stop("No frequency file were given!")
 }
 dbList <- list() #list of populations
  for(ff in f) { #for each file
   tab=tableReader(ff)
   Anames = tab[,1] #first column is allele frequeneies
   tab = tab[,-1,drop=FALSE] 
   freqlist = list()
   for(j in 1:ncol(tab)) { #for each locus
     tmp = tab[,j]
     tmp2 = tmp[!is.na(tmp) & as.numeric(tmp)>0] #require that allele is not NA and is>0
     names(tmp2) = Anames[!is.na(tmp)]
     freqlist[[j]] = tmp2
   }
   names(freqlist) = toupper(colnames(tab)) #LOCUS-names are assigned as Upper-case! This is important to do!
   pop = unlist(strsplit(basename(ff),"\\."))[1] #get population name (remove '.' symbols)
   dbList[[pop]] <- freqlist
  } #end for each file ff in f
 return(dbList)
}
