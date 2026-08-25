#' @title deconvolve
#' @author Oyvind Bleka
#' @description deconvolve ranks the set of the most conditional posterior probability of genotypes the STR DNA mixture given a fitted model under a hypothesis.
#' @details The procedure calculates the likelihood for each single locus. Then it combines the most probable genotypes from each loci to produce a ranked list of deconvolved profiles.
#'
#' @param mlefit Fitted object using calcMLE/contLikMLE function.
#' @param alpha Required sum of the listed posterior probabilities
#' @param signif Number of significant numbers
#' @param export Logical. If TRUE, returns formatted export tables. If FALSE, returns only sparse genotype/allele lists with zero probabilities removed.
#' @return If export=TRUE: list(table1,table2,table3,table4,toprankGi,rankGi,deconvlistic,deconvlistica).
#'   If export=FALSE: list(deconvlistic,deconvlistica).
#' @export

deconvolve = function(mlefit, alpha=0.99, signif=4, export=TRUE) {
  c <- mlefit$prepareC
  if(isTRUE(c$SNPmodule)) return(deconvolve_SNP(mlefit)) 
  
  # Obtain list of marginal probs (already performed in MLE step)
  DCmargList = mlefit$DCmargList
  locs = c$markerNames
  nC = c$nC

  contrcn <- paste0("C", seq_len(nC))
  topRankcn <- c("TopGenotype","probability","ratioToNextGenotype")

  # output containers
  Gset <- vector("list", length(locs))
  deconvlistic <- vector("list", length(locs))
  deconvlistica <- vector("list", length(locs))
  names(Gset) <- locs
  names(deconvlistic) <- locs
  names(deconvlistica) <- locs

  if(export) {
    toplist <- vector("list", length(locs))
    names(toplist) <- locs
    table2_list <- vector("list", length(locs))
    table3_list <- vector("list", length(locs) * nC)
    table4_list <- vector("list", length(locs) * nC)
    idx3 <- 1L
    idx4 <- 1L
  }

  for(markerIdx in seq_along(locs)) {
#    markerIdx=1
    loc = locs[markerIdx]
    DCmarg <- DCmargList[[loc]]

    if(is.null(c$genoList)) {
      Gset1 = colnames(DCmarg)
      splitG <- strsplit(Gset1, "/", fixed = TRUE)
      A1 <- vapply(splitG, `[`, character(1), 1L)
      A2 <- vapply(splitG, `[`, character(1), 2L)
    } else {
      A1 <- c$genoList[[loc]][,1]
      A2 <- c$genoList[[loc]][,2]
      Gset1 = paste0(A1, "/", A2)
    }
    Gset[[markerIdx]] = Gset1 #store this
    nGenos = length(Gset1)

    # obtain genotype of known individuals
    NOK0 = c$NOK
    uind = seq_len(nC)
    kind = integer()
    if(NOK0 > 0) {
      knownGind = c$knownGind[(markerIdx - 1L) * NOK0 + seq_len(NOK0)]
      kind = which(knownGind != -1L)
      if(length(kind) > 0L) {
        uind = setdiff(uind, kind)
      }
    }

    # construct full matrix (also including knowns)
    DCmargFull = matrix(0, ncol = nC, nrow = nGenos)
    if(length(uind) > 0L) DCmargFull[,uind] = t(DCmarg)
    if(length(kind) > 0L) DCmargFull[cbind(knownGind[kind] + 1L, kind)] = 1

    deconvlistic[[loc]] <- vector("list", nC)
    deconvlistica[[loc]] <- vector("list", nC)
    names(deconvlistic[[loc]]) <- contrcn
    names(deconvlistica[[loc]]) <- contrcn

    if(export) {
      tab <- matrix(NA_character_, nrow = 3, ncol = nC,
                    dimnames = list(topRankcn, contrcn))
    }

    for(k in seq_len(nC)) {
      vals <- DCmargFull[,k]

      # -------- genotype marginals: keep only nonzero --------
      idx <- which(vals > 0)
      prob_k <- vals[idx]

      if(export) {
        geno_k <- Gset1[idx]
        if(length(prob_k) > 1L) {
          ord_g <- order(prob_k, decreasing = TRUE)
          geno_k <- geno_k[ord_g]
          prob_k <- prob_k[ord_g]
        }

        tmp_g <- list(Genotype = geno_k, Probability = prob_k)
        deconvlistic[[loc]][[contrcn[k]]] <- tmp_g

        nProb <- length(prob_k)
        RTN <- if(nProb > 1L) signif(prob_k[1] / prob_k[2], signif) else NA
        if(is.infinite(RTN)) RTN <- NA
        topG <- if(nProb > 0L) geno_k[1] else NA_character_
        topP <- if(nProb > 0L) as.character(signif(prob_k[1], signif)) else NA_character_
        tab[,k] <- c(topG, topP, as.character(RTN))
      } else {
        deconvlistic[[loc]][[contrcn[k]]] <- list(idx = idx, prob = prob_k)
      }

      # -------- allele marginals from nonzero genotype probs only --------
      A1k <- A1[idx]
      A2k <- A2[idx]
      alleles_k <- unique(c(A1k, A2k))
      probA <- numeric(length(alleles_k))
      for(ii in seq_along(alleles_k)) {
        aa <- alleles_k[ii]
        probA[ii] <- sum(prob_k[(A1k == aa) | (A2k == aa)])
      }

      keepA <- probA > 0
      alleles_k <- alleles_k[keepA]
      probA <- probA[keepA]

      if(export) {
        if(length(probA) > 1L) {
          ord_a <- order(probA, decreasing = TRUE)
          alleles_k <- alleles_k[ord_a]
          probA <- probA[ord_a]
        }
        deconvlistica[[loc]][[contrcn[k]]] <- list(Allele = alleles_k, Probability = probA)
      } else {
        deconvlistica[[loc]][[contrcn[k]]] <- list(allele = alleles_k, prob = probA)
      }
    }

    if(export) {
      toplist[[loc]] <- tab
      table2_list[[markerIdx]] <- c(tab)

      for(cc in contrcn) {
        # genotypes
        tmp <- deconvlistic[[loc]][[cc]]
        nProb <- length(tmp$Probability)
        if(nProb > 0L) {
          cs <- cumsum(tmp$Probability)
          top_last <- findInterval(alpha, cs) + 1L
          if(top_last < 1L) top_last <- 1L
          if(top_last > nProb) top_last <- nProb
          table3_list[[idx3]] <- rbind(
            cbind(cc, loc, tmp$Genotype[seq_len(top_last)],
                  signif(tmp$Probability[seq_len(top_last)], signif)),
            c("", "", "", "")
          )
          idx3 <- idx3 + 1L
        }

        # alleles
        tmpa <- deconvlistica[[loc]][[cc]]
        top_idx <- which(tmpa$Probability > (1 - alpha))
        if(length(top_idx) > 0L) {
          table4_list[[idx4]] <- rbind(
            cbind(cc, loc,
                  tmpa$Allele[top_idx],
                  signif(tmpa$Probability[top_idx], signif)),
            c("", "", "", "")
          )
          idx4 <- idx4 + 1L
        }
      }
    }
  }

  if(!export) {
    return(list(
      Gset = Gset,
      deconvlistic = deconvlistic,
      deconvlistica = deconvlistica
    ))
  }

  # Preparing exported tables (optional)
  table2 <- do.call(rbind, table2_list)
  table3_list <- table3_list[seq_len(idx3 - 1L)]
  table4_list <- table4_list[seq_len(idx4 - 1L)]

  table3 <- if(length(table3_list) > 0L) do.call(rbind, table3_list) else matrix(numeric(), 0, 4)
  table4 <- if(length(table4_list) > 0L) do.call(rbind, table4_list) else matrix(numeric(), 0, 4)

  if(nrow(table3) > 0L) colnames(table3)[1:2] <- c("Contr.","Locus")
  if(nrow(table4) > 0L) colnames(table4)[1:2] <- c("Contr.","Locus")

  colnames(table2) <- paste0(topRankcn, "_", c(t(replicate(length(topRankcn), contrcn))))
  rownames(table2) <- locs

  return(list(
    table1 = NULL,
    table2 = table2,
    table3 = table3,
    table4 = table4,
    toprankGi = toplist,
    rankGi = NULL
  ))
}
