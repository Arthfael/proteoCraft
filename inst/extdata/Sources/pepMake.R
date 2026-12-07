# Peptides: create pep object
requireNamespace("data.table")
source(parSrc)
if (exists("scrptType")) {
  mtchCol <- "MQ.Exp"
  if (scrptType == "withReps") {
    tmp_EM <- Exp.map
    colnames(tmp_EM)[colnames(tmp_EM) == "Ref.Sample.Aggregate"] <- "Parent_sample"
  }
  if (scrptType == "noReps") {
    ev[[mtchCol]] <- FracMap[match(ev$"Raw file path", FracMap$"Raw file"), mtchCol]
    tmp_EM <- aggregate(FracMap[[mtchCol]], list(FracMap$"Parent sample"), unique)
    colnames(tmp_EM) <- c("Parent_sample", mtchCol)
    tmp_EM$Use <- FracMap$Use[match(tmp_EM$Parent_sample, FracMap$"Parent sample")]
  }
} else {
  mtchCol <- "Experiment"
  tmp_EM <- aggregate(ev$`Raw file`, list(ev$Experiment), \(x) { list(unique(x)) })
  tmp_EM <- listMelt(tmp_EM$x, tmp_EM$Group.1, c("Parent_sample", mtchCol))
  tmp_EM$Use <- TRUE
}
tmp <- as.character(ev$id)
tmp2 <- data.table::data.table(id = tmp, mqxp = ev[[mtchCol]], mod = ev$"Modified sequence")
tmp2 <- tmp2[order(ev$id, decreasing = FALSE),]
tmpFl1 <- tempfile(fileext = ".RDS")
tmpFl2 <- tempfile(fileext = ".RDS")
xprts <- list("tmpFl1", "tmpFl2", "mtchCol")
if (exists("scrptType")) { xprts <- append(xprts, "scrptType") }
parallel::clusterExport(parClust, xprts, envir = environment())
readr::write_rds(tmp_EM, tmpFl1)
readr::write_rds(tmp2, tmpFl2)
invisible(parallel::clusterCall(parClust, \() {
  assign("tmp_EM", readr::read_rds(tmpFl1), envir = .GlobalEnv)
  assign("tmp2", readr::read_rds(tmpFl2), envir = .GlobalEnv)
  return()
}))
unlink(tmpFl1)
unlink(tmpFl2)
myGrps <- "ALLMYSAMPLESTUDUDUDUMMMDADA"
if (exists("scrptType")) {
  if (scrptType == "withReps") {
    myGrps <- c(myGrps, RSA$values)
  }
  if (scrptType == "noReps") {
    myGrps <- c(myGrps, Exp)
  }
} else {
  Smpls <- unique(ev$`Raw file`)
  myGrps <- c(myGrps, Smpls)
}
invisible(parallel::clusterCall(parClust, \() {
  requireNamespace("data.table")
}))
tmp4 <- setNames(parallel::parLapply(parClust, myGrps, \(i) { #i <- myGrps[1L] #i <- myGrps[2L]
  tmp3 <- data.table::copy(tmp2) # Because of how data.tables work! No idea how that plays with clusters...
  if (i != "ALLMYSAMPLESTUDUDUDUMMMDADA") {
    mqe <- unique(unlist(tmp_EM[tmp_EM$Parent_sample == i, mtchCol]))
    tmp3 <- tmp3[tmp3$mqxp %in% mqe, c("id", "mod")]
  }
  tmp3 <- as.data.frame(tmp3[, .(IDs = paste(id, collapse = ";")),
                             keyby = .(ModSeq = mod)])
  return(tmp3)
}), myGrps)
pep %<o% tmp4[["ALLMYSAMPLESTUDUDUDUMMMDADA"]]
colnames(pep) <- c("Modified sequence", "Evidence IDs")
for (i in myGrps[2L:length(myGrps)]) { #i <- myGrps[2L]
  tmp <- tmp4[[i]]
  ki <- paste0("Evidence IDs - ", i)
  pep[[ki]] <- tmp$IDs[match(pep$"Modified sequence", tmp$ModSeq)]
  pep[is.na(pep[[ki]]), ki] <- ""
}
pep$id <- 1L:nrow(pep)
rvmtch2 <- match(pep$"Modified sequence", ev$"Modified sequence")
if ("Modified sequence_verbose" %in% colnames(ev)) {
  pep$"Modified sequence_verbose" <- ev$"Modified sequence_verbose"[rvmtch2]
}
pep$Sequence <- ev$Sequence[rvmtch2]
pep$Proteins <- ev$Proteins[rvmtch2]
tmp <- data.table::data.table(mod = ev$"Modified sequence", PEP = ev$PEP)
tmp <- as.data.frame(tmp[, .(PEP = min(PEP, na.rm = TRUE)), by = .(mod)])
pep$PEP <- tmp$PEP[match(pep$"Modified sequence", tmp$mod)]
mtch <- match(ev$Sequence, pep$Sequence)
mtch2 <- match(ev$"Modified sequence", pep$"Modified sequence")
# Amino Acid counts
sq <- pep$Sequence
parallel::clusterExport(parClust, "sq", envir = environment())
tmp <- parallel::parSapply(parClust, proteoCraft::AA, \(aa) {
  nchar(sq) - nchar(gsub(aa, "", sq))
})
colnames(tmp) <- paste0(colnames(tmp), " Count")
pep[, colnames(tmp)] <- tmp
ev[, paste0(AA, " Count")] <- pep[mtch, paste0(AA, " Count")]
for (aa in c("O", "U")) { # Only keep the selenocysteine and pyrrolysine amino acid columns if they are non-empty (NB: pyrrolysine should really only be in some bacteria)
  if (sum(ev[[paste0(aa, " Count")]]) == 0L) {
    ev[[paste0(aa, " Count")]] <- NULL
    pep[[paste0(aa, " Count")]] <- NULL
  }
}
#
pep$Length <- nchar(pep$Sequence)
ev$Length <- pep$Length[mtch]
tmp <- data.table::data.table(mod = ev$"Modified sequence", Intensity = ev$Intensity)
tmp$Intensity[!is.finite(tmp$Intensity)] <- NA_real_
w2 <- which(ev[[mtchCol]] %in% unique(unlist(tmp_EM[tmp_EM$Use, mtchCol])))
tmp2 <- data.table::copy(tmp)
tmp2 <- tmp2[w2, .(Intensity = sum(Intensity, na.rm = TRUE)),
             by = .(mod)]
pep$Intensity <- tmp2$Intensity[match(pep$"Modified sequence", tmp2$mod)]
if (sum(!tmp_EM$Use) || (length(unique(ev[[mtchCol]])) > length(unique(unlist(tmp_EM[[mtchCol]]))))) {
  tmp3 <- data.table::copy(tmp)
  tmp3 <- tmp3[, .(Intensity = sum(Intensity, na.rm = TRUE)), by = .(mod)]
  pep$"Intensity (all samples including unused)" <- tmp3$Intensity[match(pep$"Modified sequence", tmp3$mod)]
}
ev$"Peptide ID" <- pep$id[mtch2]
#
# Peptide name
tmp <- pep[, c("Proteins", "Modified sequence")]
w <- which(nchar(tmp$Proteins) > 15L)
tmp$Proteins[w] <- paste0(substr(tmp$Proteins[w], 1L, 12L), "...")
tmp$"Modified sequence" <- gsub("_", "", tmp$"Modified sequence")
pep$"Peptide name" <- do.call(paste, c(tmp, sep = "\n"))
ev$"Peptide name" <- pep$"Peptide name"[mtch2]

# Modification site probabilities, score differences, site IDs, etc...
if (exists("Modifs")) {
  wPr <- which(paste0(Modifs$"Full name", " Probabilities") %in% colnames(ev))
  if (length(wPr)) {
    for (i in wPr) { #i <- wPr[1L]
      for (j in c(" Probabilities", " Score Diffs")) { #j <- " Probabilities"
        j1 <- paste0(Modifs$"Full name"[i], j)
        temp <- ev[, c("Modified sequence", j1, "PEP")]
        temp <- temp[temp[[j1]] != "",]
        a0 <- unique(temp$"Modified sequence")
        parallel::clusterExport(parClust, list("temp", "j1"), envir = environment())
        b1 <- parallel::parLapply(parClust, a0, \(x) { temp[temp$"Modified sequence" == x, j1] })
        b2 <- parallel::parLapply(parClust, a0, \(x) { temp$PEP[temp$"Modified sequence" == x] })
        l <- vapply(b1, \(x) { length(unique(x)) }, 1L)
        wb <- which(l == 1L)
        if (length(wb)) { b1[wb] <- sapply(b1[wb], \(x) { unique(x) }) } 
        wb <- which(l > 1L)
        if (length(wb)) {
          temp1 <- cbind(b1[wb], b2[wb])
          parallel::clusterExport(parClust,
                                  list("temp1", "annot_to_tabl", "Isapply", "insertElems", "AA"),
                                  envir = environment())
          b1[wb] <- parallel::parApply(parClust, temp1, 1L, \(x) {
            p <- 1L-x[[2L]]
            p <- p/sum(p)
            x <- x[[1L]]
            s <- unlist(strsplit(unique(gsub("\\([^)]+\\)", "", x)), ""))
            an <- Isapply(x, \(y) {
              as.numeric(annot_to_tabl(y, Nterm = FALSE, Cterm = FALSE, numeric_data = TRUE)[[1L]]$Annotations)
            })
            an <- sweep(an, 1L, p, "*")
            n <- which(apply(an, 2L, \(y) { sum(c(y)) }) == 0L)
            an <- colSums(an, na.rm = TRUE)
            an[n] <- NA
            n <- which(!is.na(an))
            an <- paste0("(", round(an[n], 3L), ")")
            paste(insertElems(s, n-1L, an), collapse = "")
          })
        }
        b2 <- unlist(b1)
        if (length(b2) != length(b1)) { stop("Something went awry!") }
        pep[[j1]] <- ""
        wp <- which(pep$"Modified sequence" %in% a)
        pep[wp, j1] <- b2[match(pep$"Modified sequence"[wp], a)]
      }
      j1 <- paste0(j, " site IDs")
      pep[[j1]] <- NA
      w <- which(!is.na(ev[[j1]]))
      if (length(w)) {
        e <- ev[w,]
        temp <- aggregate(as.character(e[[j1]]), list(e$"Modified sequence"), \(x) {
          paste(sort(unlist(strsplit(x, ";"))), collapse = ";")
        })
        w1 <- which(pep$"Modified sequence" %in% e$"Modified sequence")
        pep[w1, j1] <- temp$x[match(pep$"Modified sequence"[w1], temp$Group.1)]
      }
    }
  }
}

pep[, c("Reverse", "Potential contaminant")] <- ev[rvmtch2, c("Reverse", "Potential contaminant")]
if (exists("scrptType")) {
  if (scrptType == "withReps") {
    if ((Param$Norma.Pep.Intens)||(Param$Norma.Pep.Ratio)) {
      if (Param$Norma.Ev.Intens) {
        tst <- aggregate(ev$"Normalisation group", list(ev$"Modified sequence"), unique)
        if (is.character(tst$x)) { # It could be that the same sequence is in different normalization groups - if so we do not want to re-use PSM-level normalisation groups!
          pep$"Normalisation group" <- ev$"Normalisation group"[rvmtch2]
        } else { pep$"Normalisation group" <- "Standard" }
      } else { pep$"Normalisation group" <- "Standard" }
      pep[[mtchCol]] <- ev[match(pep$"Modified sequence", ev$"Modified sequence"), mtchCol]
      nms <- Norm.Groups$names
      w <- which(!nms %in% colnames(pep))
      if (length(w)) { pep[, nms[w]] <- tmp_EM[match(pep[[mtchCol]], tmp_EM[[mtchCol]]), nms[w]] }
      pep$"Normalisation group" <- do.call(paste, c(pep[, c(nms, "Normalisation group")], sep = "_"))
    }
  }
  if ("Quantity Quality" %in% colnames(ev)) { # DiaNN specific:
    tmp <- data.table::data.table(Qual = ev$"Quantity Quality", ModSeq = ev$"Modified sequence")
    tmp <- tmp[, .(Qual= mean(Qual)), by = .(ModSeq)]
    tmp <- as.data.frame(tmp)
    pep$"Quantity Quality" <- tmp$Qual[match(pep$"Modified sequence", tmp$ModSeq)]
  }
}
# Interesting note by Vadim on the balance between using more noisy peptides for quant vs fewer high quality ones:
#   https://github.com/vdemichev/DiaNN/issues/1102
# As I expected, they find out that using more is better than filtering.
