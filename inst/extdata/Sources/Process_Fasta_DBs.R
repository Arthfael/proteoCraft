#### Load and process search database(s) (or reload a pre-processed version if available)
requireNamespace("data.table")
#
SSH_on %<o% FALSE
#
# Functions
# =========
# - Function to only display the useful part of paths
pathAbbr <- \(paths) {
  #pathAbbr(c("C:/Users/Default/Documents/A.txt", "C:/Users/Default/Documents/B.txt"))
  #pathAbbr(c("C:/Users/Default/Documents/B.txt", "C:/Users/Default/Documents/B.gff"))
  #pathAbbr(c("C:/file.txt", "C:/file2.txt"))
  #pathAbbr(c("C:/Users/Default/Documents/A.txt", "C:/Users/A.txt"))
  if (missing(paths)) { return("") }
  l <- length(paths)
  if (!l) { return("") }
  wOK <- which((nchar(paths) > 0L) & file.exists(paths))
  wNope <- which((nchar(paths) == 0L) | (!file.exists(paths)))
  l1 <- length(wOK)
  res <- rep("", l)
  if (!l1) { return(res) }
  res[wOK] <- sub(".*/", "", paths[wOK])
  l2 <- length(unique(res[wOK]))
  if ((l1 == 1L) || (l1 == l2)) { return(res) }
  tst <- strsplit(sub("/[^/]+$", "", paths[wOK]), "/")
  l <- lengths(tst)
  m <- min(l)
  tst2 <- vapply(seq_len(m), \(i) {
    length(unique(vapply(tst, \(x) { x[[i]] }, ""))) == 1L
  }, TRUE)
  wN <- suppressWarnings(min(which(!tst2)))
  wY <- which(tst2)
  if (length(wY)) { wY <- max(wY[wY < wN]) }
  if (length(wY)) {
    rmv <- paste(tst[[1L]][wY], collapse = "/")
    nc <- nchar(rmv) + 1L
    res[wOK] <- paste0("...", substring(paths[wOK], nc))
  } else {
    res[wOK] <- paths[wOK]
  }
  return(res)
}
# - Make file type selector
fastaOpt <- c("UniProtKB", "ENSEMBL", "REFSEQPROTEIN", "NCBI", "TAIR", "unknown")
annotOpt <- setNames(c("txt", "gtf", "gff"),
                     c("UniProtKB .txt", "NCBI .gtf", "NCBI .gff"))
flTypeSlct <- \(i, data, opt, root) {
  stopifnot(nrow(data) > 0L)
  if (missing(i)) { i <- seq_len(nrow(data)) }
  vapply(i, \(j) { #j <- 2L
    opt2 <- paste0("<option value=\"", opt, "\"",
                   c("", " selected")[(opt == data$Type[j])+1L],
                   ">", opt, "</option>", collapse = "")
    return(paste0("<select id=\"", root, "___", as.character(j),
                  "\" style=\"width:120px;\">", opt2, "</select>"))
  }, "")
}
fastaTypeSlct <- \(i, data = fastasTbl, opt = fastaOpt, root = "fastaType") {
  flTypeSlct(i = i, data = data, opt = opt, root = root)
}
annotTypeSlct <- \(i, data = annotTbl, opt = names(annotOpt), root = "annotType") {
  flTypeSlct(i = i, data = data, opt = opt, root = root)
}
# - Make dummy tables for display in app:
#   - fastas
fastaTbl4Display <- \(dat) { #dat <- fastasTbl
  if (is.null(dat)) { return(NULL) }
  n <- nrow(dat)
  if (!n) { return(NULL) }
  ids <- as.character(seq_len(n))
  if (!"Exists" %in% colnames(dat)) { dat$Exists <- file.exists(dat$Path) }
  dat$Select <- vapply(paste0("selectFastaFl___", ids), \(id) { as.character(shiny::actionButton(id, "Select fasta")) }, "")
  dat$`File found?` <- ifelse(dat$Exists, "black", "red")
  dat$Species <- shinyTextInput(dat$Species, "Species", "150px")
  dat$Type <- fastaTypeSlct(data = dat)
  dat$Contaminant[is.na(dat$Contaminant)] <- FALSE # Doesn't hurt
  dat$"Contaminants- only?" <- shinyCheckInput(dat$Contaminant, "ContOnly")
  dat$Remove <- vapply(paste0("removeFastaFl___", ids), \(id) { as.character(shiny::actionButton(id, "Remove fasta")) }, "")
  dat$File <- pathAbbr(dat$Path)
  dat <- dat[, c("File", "Select", "File found?", "Species", "Type", "Contaminants- only?", "Contaminants regex",
                 "Reverse regex", "Remove", "Path")]
  colnames(dat)[match("Remove", colnames(dat))] <- ""
  return(dat)
}
#   - annotations
annotTbl4Display <- \(dat) { #dat <- annotTbl
  if (is.null(dat)) { return(NULL) }
  n <- nrow(dat)
  if (!n) { return(NULL) }
  ids <- as.character(seq_len(n))
  dat$File <- pathAbbr(dat$Path)
  dat$Select <- vapply(paste0("selectAnnotFl___", ids), \(id) { as.character(shiny::actionButton(id, "Select file")) }, "")
  dat$Type <- annotTypeSlct(data = dat)
  dat$Remove <- vapply(paste0("removeAnnotFl___", ids), \(id) { as.character(shiny::actionButton(id, "Remove file")) }, "")
  dat <- dat[, c("Select", "File", "Type", "Remove", "Path")]
  colnames(dat)[match("Remove", colnames(dat))] <- ""
  return(dat)
}
# - Detect file type
updtAnnotType <- \(file) {
  if (is.null(file) || (!length(file))) { return(NA_character_) }
  vapply(file, \(fl) {
    if (is.null(fl) || is.na(fl) || (!nchar(fl))) { return(NA_character_) }
    fl <- sub(".*/", "", fl)
    if ((!nchar(fl)) || (!grepl("\\.", fl))) { return(NA_character_) }
    xt <- tolower(sub(".*\\.", "", fl))
    if (!xt %in% annotOpt) {
      warning("Unrecognized file extension!")
      return(NA_character_)
    }
    return(names(annotOpt)[match(xt, annotOpt)])
  }, "")
}
# - Detect species
guessOrg <- \(hdrs) {
  if (!length(hdrs)) { return("unknown") }
  orgpat <- c(" +OS=",
              "\\[[^[]+\\]")
  tst <- vapply(orgpat, \(x) { length(grep(x, hdrs)) }, 1L)
  pat <- c("^.* +OS=| +[A-Z]{2}=.+$",
           "^[^[]+\\[|\\].*$")[which(tst == max(tst))[1L]]
  g <- grep(pat, hdrs)
  hdrs <- gsub(pat, "", hdrs[g])
  hdrs <- hdrs[nchar(hdrs) > 0L]
  hdrs <- grep("^[A-Z][a-z]+( [a-zA-Z]+( .*)?)", hdrs, value = TRUE)
  if (!length(hdrs)) { return("unknown") }
  hdrs <- data.table::data.table(Species = hdrs, Species2 = hdrs)
  hdrs <- hdrs[, .(Count = length(c(Species))),
               by = .(Species = Species2)]
  hdrs <- as.data.frame(hdrs)
  hdrs <- hdrs[order(hdrs$Count, decreasing = TRUE),]
  hdrs <- if (hdrs$Count[1L] > sum(hdrs$Count)*0.95) { hdrs$Species[1L] } else { "mixed" }
  return(hdrs)
}
# - Test regexes
regexTst <- \(i,
              data,
              opt = fastaOpt) {
  if (missing(data) || is.null(data) || (!nrow(data))) { return("") }
  if (missing(i)) { i <- seq_len(nrow(data)) }
  optSrc <- toupper(base::union(opt, "unknown"))
  Pth <- pathAbbr(data$Path)
  vapply(i, \(j) { #j <- 1L #j <- 3L
    x <- data$Headers[[j]]
    if (!length(x)) { return("") }
    mode <- toupper(data$Type[j])
    regex1 <- data$"Contaminants regex"[j]
    regex2 <- data$"Reverse regex"[j]
    if (!mode %in% optSrc) {
      warning(paste0("The value provided for \"mode\" (\"", mode, "\") could not be recognized, defaulting to \"custom\"!"))
      mode <- "CUSTOM"
    }
    if (mode == "UNKNOWN") { mode <- "CUSTOM" }
    PAT <- "^>([^ ]+)"
    if (mode %in% c("UNIPROT", "UNIPROTKB", "SWISSPROT", "TREMBL")) { PAT <- "^>[a-z]{2}\\|([^|]+)" }
    # Ensembl-/RefSeq-RNA/NCBI specific behaviour
    # RefSeq-Protein specific behaviour
    if (mode == "REFSEQPROTEIN") { PAT <- "^>gi\\|[0-9]+\\|[a-z]+\\|([^ ]+(?![ |])[^ |])" }
    # RefSeq-CDS specific behaviour
    if (mode == "REFSEQCDS") { PAT <- "^>.*\\[protein=([^]]+)\\]" }
    xIDs <- vapply(x, \(y) {
      z <- regexpr(PAT, y, perl = TRUE)
      return(substr(y,  attributes(z)$capture.start, attributes(z)$capture.start + attributes(z)$capture.length - 1L))
    }, "")
    g1 <- grep(regex1, xIDs)
    g2 <- grep(regex2, xIDs)
    x <- paste0(Pth[j], "\n - IDs: ", length(x1),
                "\n - Cont: ", length(g1), " (", round(100*length(g1)/length(x1), 3L), "%)",
                "\n - Rev: ", length(g2), " (", round(100*length(g2)/length(x1), 3L), "%)\n\n")
    cat(x)
    return(x)
  }, "")
}
# - Functions to...
#   - ... read fastas
fDat <- \(rng,
          dat) {
  lapply(rng, \(i) { #i <- 1L
    if (!dat$Exists[i]) { return() }
    pth <- dat$Path[i]
    rs <- readr::read_lines(pth)
    if (length(rs) == 0L) { warning(paste0("Fasta database \"", pth, "\" appears to be empty!")) }
    return(rs)
  })
}
#   - ... get fasta headers
fHeid <- \(rng,
           dat) {
  lapply(rng, \(i) { #i <- 1L
    if (!dat$Exists[i]) { return() }
    grep("^>", dat$Data[[i]], value = TRUE)
  })
}
#   - ... guess fasta species
fSpc <- \(rng,
          dat) {
  vapply(rng, \(i) { #i <- 1L
    if (!dat$Exists[i]) { return("unknown") }
    guessOrg(dat$Headers[[i]])
  }, "")
}
#   - ... guess fasta type
fTyp <- \(rng,
          dat) {
  vapply(rng, \(i) { #i <- 1L
    if (!dat$Exists[i]) { return("UniProtKB") }
    x <- dat$Headers[[i]][1L]
    # Note: the , in {2,} below is a concession to a colleague who always, always, uses more than two characters here.
    if (grepl("^>(rev_)?[a-z]{2,}\\|[^|]+\\|[^ ]+ ?", x)) { "UniProtKB" } else {
      if (grepl("^>(rev_)?AT1", x)) { "TAIR" } else { c("unknown", "NCBI")[grepl("^>(rev_)?[WYN]P_", x) + 1L] }
    }
  }, "")
}
#
# Fastas table
# ============
if (exists("fastas") && length(fastas)) {
  fastas <- unique(normalizePath(fastas, "/", FALSE)) # Only full paths!
  #fastas <- fastas$Path
  tmp <- data.frame(Path = fastas,
                    Name = basename(fastas),
                    Dir = dirname(fastas),
                    Contaminant = FALSE,
                    Species = "unknown",
                    Exists = file.exists(fastas),
                    "Contaminants regex" = "^CON__?",
                    "Reverse regex" = "^rev_",
                    check.names = FALSE,
                    row.names = NULL)
  rng1 <- 1L:nrow(tmp)
  tmp$Data <- fDat(rng1, tmp)
  tmp$Headers <- fHeid(rng1, tmp)
  tmp$Species <- fSpc(rng1, tmp)
  tmp$Type <- fTyp(rng1, tmp)
  if (exists("fastasTbl")) {
    if ((!"Path" %in% colnames(fastasTbl)) && ("Full" %in% colnames(fastasTbl))) { # For data run with old versions
      fastasTbl$Path <- fastasTbl$Full
    }
    kol1 <- colnames(tmp)
    kol2 <- base::setdiff(kol1, c("Name", "Exists", "Data", "Headers"))
    if (all(kol2 %in% colnames(fastasTbl))) {
      fastasTbl$Name <- basename(fastasTbl$Path)
      rng2 <- 1L:nrow(fastasTbl)
      # Update
      fastasTbl$Exists <- file.exists(fastasTbl$Path)
      fastasTbl$Data <- fDat(rng2, fastasTbl)
      fastasTbl$Headers <- fHeid(rng2, fastasTbl)
      # ... but do not update Species or Type, unless they are NA:
      w <- which(is.na(fastasTbl$Species))
      fastasTbl$Species[w] <- fSpc(w, fastasTbl)
      w <- which(is.na(fastasTbl$Type))
      fastasTbl$Type[w] <- fTyp(w, fastasTbl)
      #
      fastasTbl <- rbind(fastasTbl[, kol1],
                         tmp[!tmp$Path %in% fastasTbl$Path,])
    } else {
      fastasTbl <- tmp
    }
  } else { fastasTbl <- tmp }
  if (exists("isContaminant")) {
    fastasTbl$Contaminant <- as.logical(isContaminant[fastasTbl$Path])
  }
  fastasTbl$Contaminant[is.na(fastasTbl$Contaminant)] <- FALSE
  fastasTbl$Loc <- c("Local", "Cluster")[grepl("^/+nfs/", fastasTbl$Dir)+1L]
  fastasTbl$ExistsHere <- file.exists(paste0(wd, "/", fastasTbl$Name))
  w1 <- which((fastasTbl$ExistsHere) & (fastasTbl$Loc == "Cluster")) # Conflict between here and cluster
  if (length(w1)) {
    if (!SSH_on) {
      msg <- "SSH session required\nEnter host name!"
      sshost <- svDialogs::dlg_input(msg)$res
      sshsess <- ssh::ssh_connect(sshost)
      kount <- 1L
      while ((kount < 5L) && (!inherits(sshsess, "ssh_session"))) {
        sshsess <- ssh::ssh_connect(sshost)
        kount <- kount + 1L
      }
      #print(sshsess)
      SSH_on <- inherits(sshsess, "ssh_session")
    }
    if (SSH_on) {
      tst1 <- tools::md5sum(fastasTbl$Name[w1])
      tst2 <- vapply(fastasTbl$Path[w1], \(x) { #x <- fastasTbl$Path[w1[1L]]
        gsub(" .*", "", capture.output(ssh::ssh_exec_wait(sshsess, paste0("md5sum \"", x, "\"")))[1L])
      }, "")
      w1y <- w1[tst1 == tst2]
      w1n <- w1[tst1 != tst2]
      fastasTbl$Exists[w1n] <- FALSE
      fastasTbl$ExistsHere[w1y] <- fastasTbl$Exists[w1y] <- TRUE
      fastasTbl$Path[w1y] <- paste0(wd, "/", fastasTbl$Name[w1y])
      fastasTbl$Dir[w1y] <- wd
      fastasTbl$Loc[w1y] <- "Local"
    }
  }
  w2 <- which((!fastasTbl$Exists) & (fastasTbl$Loc == "Local")) # Local but not found...
  if (length(w2)) {
    w2o <- w2[file.exists(paste0(wd, "/", fastasTbl$Name[w2]))] # ... and are currently in the data processing folder...
    if (length(w2o)) {
      tst <- (length(w2o) == 1L)+1L
      msg <- paste0(c("Several", "One")[tst], " Fasta file", c("s", "")[tst], " used to search the data w", c("ere", "as")[tst],
                    " not found at the original location, but ", c("are", "is")[tst], " present in the temporary data processing folder:\n",
                    paste(paste0(" - \"", fastasTbl$Path[w2o], "\""), collapse = "\n"))
      cat(msg)
      fastasTbl$Dir[w2o] <- wd
      fastasTbl$Path[w2o] <- paste0(wd, "/", fastasTbl$Name[w2o])
      fastasTbl$Exists[w2o] <- fastasTbl$ExistsHere[w2o] <- TRUE
      w2 <- which((!fastasTbl$Exists) & (fastasTbl$Loc == "Local"))
    }
  }
  if (length(w2)) {
    fls <- unlist(lapply(inDirs, list.files, full.names = TRUE))
    flNms <- basename(fls)
    w2i <- w2[fastasTbl$Name[w2] %in% flNms] # ... or the input folder...
    if (length(w2i)) {
      tst <- (length(w2i) == 1L)+1L
      msg <- paste0(c("Several", "One")[tst], " Fasta file", c("s", "")[tst], " used to search the data w", c("ere", "as")[tst],
                    " not found at the original location, but ", c("are", "is")[tst], " present in the input folder:\n",
                    paste(paste0(" - \"", fastasTbl$Path[w2i], "\""), collapse = "\n"))
      warning(msg)
      fastasTbl$Path[w2i] <- vapply(fastasTbl$Name[w2], \(x) { fls[match(x, flNms)] }, "")
      fastasTbl$Dir[w2i] <- dirnames(fastasTbl$Path[w2i])
      fastasTbl$Exists[w2i] <- fastasTbl$ExistsHere[w2i] <- TRUE
      w2 <- which((!fastasTbl$Exists) & (fastasTbl$Loc == "Local"))
    }
  }
  if (length(w2)) {
    # ... the ones which were not found should be located one by one by the user!!!
    dfltDr <- wd
    for (i in w2) { #i <- 1L
      tmp <- rstudioapi::selectFile(paste0("Select missing fasta ", fastasTbl$Name[i]), path = wd)
      tmp <- normalizePath(tmp, "/")
      fastasTbl$Dir[i] <- dfltDr <- dirname(tmp)
      fastasTbl$Path[i] <- tmp
      fastasTbl$Name[i] <- basename(tmp)
      fastasTbl$Exists[i] <- fastasTbl$ExistsHere[i] <- TRUE
      fastasTbl$Loc[i] <- "Local"
    }
  }
  w3 <- which((!fastasTbl$ExistsHere) & fastasTbl$Exists) # These exist in the current directory but not at the original location stipulated in their path
  if (length(w3)) {
    fs::file_copy(fastasTbl$Path[w3], wd)
    fastasTbl$ExistsHere[w3] <- TRUE
    nwFast3 <- paste0(wd, "/", fastasTbl$Name[w3])
    w3m <- which(fastas_map$Actual %in% fastasTbl$Path[w3])
    m3 <- match(fastas_map$Actual[w3m], fastasTbl$Path[w3])
    fastas_map$Actual[w3m] <- nwFast3[m3]
    fastasTbl$Path[w3] <- nwFast3
    fastasTbl$Dir[w3] <- wd
  }
  w4 <- which((!fastasTbl$ExistsHere) & (fastasTbl$Loc == "Cluster")) # These do not exist here but are on the cluster
  if (length(w4)) {
    if (!SSH_on) {
      msg <- "SSH session required\nEnter host name!"
      sshost <- svDialogs::dlg_input(msg)$res
      sshsess <- ssh::ssh_connect(sshost)
      kount <- 1L
      while ((kount < 5L) && (!inherits(sshsess, "ssh_session"))) {
        sshsess <- ssh::ssh_connect(sshost)
        kount <- kount + 1L
      }
      #print(sshsess)
      SSH_on <- inherits(sshsess, "ssh_session")
    }
    if (SSH_on) {
      tst <- try(ssh::scp_download(sshsess, fastasTbl$Path[w4], wd), silent = TRUE)
      w4y <- w4[file.exists(paste0(wd, "/", fastasTbl$Name[w4]))]
      w4n <- w4[!file.exists(paste0(wd, "/", fastasTbl$Name[w4]))]
      if (length(w4y)) {
        fastasTbl$ExistsHere[w4y] <- fastasTbl$Exists[w4y] <- TRUE
        fastasTbl$Path[w4y] <- paste0(wd, "/", fastasTbl$Name[w4y])
        fastasTbl$Dir[w4y] <- wd
        fastasTbl$Loc[w4y] <- "Local"
      }
      if (length(w4n)) {
        dfltDr <- wd
        for (i in w4n) { #i <- 1L
          tmp <- rstudioapi::selectFile(paste0("Select missing fasta ", fastasTbl$Name[i]), path = wd)
          tmp <- normalizePath(tmp, "/")
          fastasTbl$Dir[i] <- dfltDr <- dirname(tmp)
          fastasTbl$Path[i] <- tmp
          fastasTbl$Name[i] <- basename(tmp)
          fastasTbl$Exists[i] <- fastasTbl$ExistsHere[i] <- TRUE
          fastasTbl$Loc[i] <- "Local"
        }
      }
    }
  }
  # Remove duplicate paths (just a safety measure, largely useless)
  fastasTbl <- fastasTbl[match(unique(fastasTbl$Path), fastasTbl$Path),]
  # Sometimes, there may be several paths for a same fasta
  fastasTbl$Name <- basename(fastasTbl$Path) # Important to re-run here just in case
  fastasTbl$Path_list <- as.list(fastasTbl$Path)
  tst <- aggregate(fastasTbl$Path, list(fastasTbl$Name), list)
  tst$L <- lengths(tst$x)
  if (max(tst$L) > 1L) {
    msg <- paste0("Possible duplicate fasta databases detected:", 
                  paste(paste0("\n\n", unlist(tst$x[tst$L > 1L])), collapse = ""),
                  "\n\n\nAre they really duplicates?\n")
    simplFasta <- c(TRUE, FALSE)[match(svDialogs::dlg_message(msg, "yesno",
                                                              rstudio = TRUE)$res, c("yes", "no"))]
    if (simplFasta) {
      tst$L <- NULL
      colnames(tst) <- c("Name", "Path_list")
      tst$Path <- fastasTbl$Path[match(tst$Name, fastasTbl$Name)]
      tst$Dir <- dirname(tst$Path)
      kol <- c("Loc", "Exists", "ExistsHere", "Contaminant")
      tmp <- Isapply(tst$Path, \(x) {
        w <- which(fastasTbl$Path == x)
        if (length(w) > 1L) {
          w <- which((fastasTbl$Path == x) & fastasTbl$ExistsHere)
        }
        if (length(w) > 1L) { w <- w[1L] }
        return(fastasTbl[w, kol])
      })
      tst[, kol] <- tmp
      for (k in c("Exists", "ExistsHere", "Contaminant")) {
        tst[[k]] <- as.logical(tst[[k]])
      }
      fastasTbl <- tst
    }
  }
  # Below: commented code for automated calculation of number of reverse and contaminant hits for a given database
  # Impractically slow for inclusion in the app to test regexes
  # May be useful for later though...
  #fastasTbl$"Regexes test" <- regexTst(data = fastasTbl)
} else {
  fastasTbl <- NULL
}
fastasTbl$Loc <- NULL
fastasTbl$ExistsHere <- NULL
#
# Annotation files
locFl <- paste0(homePath, "/Default_locations.xlsx")
dfltLocs <- openxlsx2::read_xlsx(locFl)
annotDir <- fastasDir <- dfltLocs$Path[match("Fasta files", dfltLocs$Folder)]
annotDflt <- paste0(fastasDir, "/.+\\.(txt|gtf|gff)$")
AnnotFls <- if ((!exists("AnnotFls")) || (!is.character(AnnotFls))) { c() } else {
  if (length(AnnotFls)) { AnnotFls[file.exists(AnnotFls)] }
}
if (exists("AnnotFlsTbl") && is.data.frame(AnnotFlsTbl) && nrow(AnnotFlsTbl)) {
  AnnotFls <- unique(c(AnnotFls, AnnotFlsTbl$Path))
}
AnnotFls <- AnnotFls[!is.na(AnnotFls)]
AnnotFls %<o% AnnotFls
nr0 <- length(AnnotFls)
annotTbl <- if (nr0) {
  data.frame(Select = "",
             Path = AnnotFls,
             Type = updtAnnotType(AnnotFls),
             Remove = "",
             row.names = NULL)
} else {
  data.frame(Select = "",
             Path = "",
             Type = names(annotOpt)[1L],
             Remove = "",
             row.names = NULL)
}
annotTbl <- annotTbl[!is.na(annotTbl$Type),]
#
# Expressions
slctFasta <- expression({
  dat <- syncFastaTbls()
  fls <- if (is.null(dat)) { NULL } else { dat$Path[base::setdiff(seq_len(nrow(dat)), i)] }
  fl <- rstudioapi::selectFile(paste0("Select ", c("", "additional ")[(i>1L)+1L], " fasta file"),
                               path = FASTADIR())
  if ((!is.null(fl)) && (!is.na(fl))) {
    dat$Data[[i]] <- readr::read_lines(fl)
    l <- length(dat$Data[[i]])
    if (!l) { warning(paste0("Fasta database \"", fl, "\" appears to be empty!")) } else {
      fl <- normalizePath(fl, "/")
      if (fl %in% fls) {
        warning("You already selected this file! Ignoring...")
      } else {
        assign("fastaDir", dirname(fl), envir = .GlobalEnv)
        FASTADIR(fastaDir)
        dat$Path[i] <- fl
        dat$Path_list[[i]] <- base::union(dat$Path_list[[i]], fl)
        dat$Type[i] <- "UniProtKB"
        dat$Headers[[i]] <- grep("^>", dat$Data[[i]], value = TRUE)
        dat$Species[i] <- guessOrg(hdrs = dat$Headers[[i]])
        FASTATBL(dat)
        assign("fastasTbl", dat, envir = .GlobalEnv)
      }
    } 
  } else if (nuRow) { eval(rmvFasta) }
  tst <- sum(!file.exists(dat$Path))
  if (tst) { shinyjs::disable("saveBtn") } else { shinyjs::enable("saveBtn") }
  output$fastaFls <- updt_FastaFls()
})
slctAnnot <- expression({
  dat <- ANNOTTBL()
  fls <- if (is.null(dat)) { NULL } else { dat$Path[base::setdiff(seq_len(nrow(dat)), i)] }
  fl <- rstudioapi::selectFile(paste0("Select ", c("", "additional ")[(i>1L)+1L], " functional annotation file"),
                               path = ANNOTDIR())
  tp <- updtAnnotType(fl)
  if ((!is.null(fl)) && (!is.na(fl)) && (!is.na(tp))) {
    fl <- normalizePath(fl, "/")
    if (fl %in% fls) {
      warning("You already selected this file! Ignoring...")
    } else {
      assign("annotDir", dirname(fl), envir = .GlobalEnv)
      ANNOTDIR(annotDir)
      dat$Path[i] <- fl
      dat$Type[i] <- tp
      ANNOTTBL(dat)
      assign("annotTbl", dat, envir = .GlobalEnv)
    }
  } else if (nuRow) { eval(rmvAnnot) }
  output$annotFls <- updt_AnnotFls()
})
#eval(parse(text = run_App), envir = .GlobalEnv)
typeFasta <- expression({
  dat <- syncFastaTbls()
  dat$Type[i] <- evnt$value
  FASTATBL(dat)
  assign("fastasTbl", dat, envir = .GlobalEnv)
  tst <- sum(!file.exists(dat$Path))
  if (tst) { shinyjs::disable("saveBtn") } else { shinyjs::enable("saveBtn") }
  output$fastaFls <- updt_FastaFls()
})
typeAnnot <- expression({
  dat <- ANNOTTBL()
  dat$Type[i] <- evnt$value
  ANNOTTBL(dat)
  assign("annotTbl", dat, envir = .GlobalEnv)
  output$annotFls <- updt_AnnotFls()
})
#eval(parse(text = run_App), envir = .GlobalEnv)
rmvFasta <- expression({
  dat <- syncFastaTbls()
  wFast <- nrow(dat)
  w <- base::setdiff(seq_len(wFast), i)
  if (wFast > 1L) {
    dat <- dat[-i, , drop = FALSE]
  } else {
    dat <- fastasTbl
    dat$Path <- ""
  }
  FASTATBL(dat)
  assign("fastasTbl", dat, envir = .GlobalEnv)
  tst <- sum(!file.exists(dat$Path))
  if (tst) { shinyjs::disable("saveBtn") } else { shinyjs::enable("saveBtn") }
  output$fastaFls <- updt_FastaFls()
})
rmvAnnot <- expression({
  dat <- ANNOTTBL()
  nAnnot <- nrow(dat)
  w <- base::setdiff(seq_len(nAnnot), i)
  if (nAnnot > 1L) {
    dat <- dat[-i, , drop = FALSE]
  } else {
    dat <- annotTbl
    dat$Path <- ""
  }
  ANNOTTBL(dat)
  assign("annotTbl", dat, envir = .GlobalEnv)
  output$annotFls <- updt_AnnotFls()
})
#
appNm <- paste0(dtstNm, " - Fasta databases")
if (exists("appRunTest")) { rm(appRunTest) }
ui <- shiny::fluidPage(
  shinyjs::useShinyjs(),
  shinyWidgets::setBackgroundColor( # Doesn't work
    color = c(#"#F8F8FF",
      "#E1E2ED"),
    gradient = "linear",
    direction = "bottom"
  ),
  shinyjs::extendShinyjs(text = jsFun$toggle_full_screen,
                         functions = c("toggleFullScreen")),
  shiny::tags$head(shiny::tags$style(shiny::HTML("
table {
  table-layout: fixed;
}
table.dataTable {
  margin-left: 0 !important;
  margin-right: auto !important;
}
"))),
  shiny::titlePanel(shiny::tag("u", "Fasta databases"),
                    appNm),
  shiny::h2(dtstNm),
  shiny::br(),
  shiny::h5("Indicate the source of fasta databases, which will define how the headers are parsed to extract protein accession and name, gene name, taxonomy etc... as available."),
  shiny::br(),
  shiny::h4("Regexes should be compatible with R's grep function:"),
  shiny::h5(" - Use the \"Contaminants regex\" column when a fasta contains a mixture of non-contaminants and contaminant proteins. Matches to the Protein IDs (accession) column will be marked as contaminants."),
  shiny::h5(" - Use the \"Reverse regex\" column when a fasta contains reverse proteins (decoys). Matches to the Full ID column will be removed from the database."),
  shiny::br(),
  shiny::h5(shiny::em("Whilst you have the option to choose from several types of common fasta, we only ever use UniProtKB, so for now use the other types at your own risk:")),
  shiny::h5(shiny::em("they are likely to break the script at a later stage!")),
  shiny::br(),
  shiny::h4(shiny::strong(shiny::em(shiny::tag("u", "Fasta databases")))),
  DT::DTOutput("fastaFls"),
  shiny::actionButton("addFasta", "+ add .fasta file"),
  shiny::br(),
  shiny::br(),
  shiny::br(),
  shiny::h4(shiny::strong(shiny::em(shiny::tag("u", "Functional annotation files")))),
  DT::DTOutput("annotFls"),
  shiny::actionButton("addAnnot", "+ add annotation file"),
  shiny::br(),
  shiny::br(),
  shiny::br(),
  shinyWidgets::actionBttn("saveBtn", "Save", icon = shiny::icon("save"), color = "success", style = "pill"),
  shiny::br()
)
server <- \(input, output, session) {
  FASTATBL <- shiny::reactiveVal(fastasTbl)
  FASTADIR <- shiny::reactiveVal(fastasDir)
  ANNOTTBL <- shiny::reactiveVal(annotTbl)
  ANNOTDIR <- shiny::reactiveVal(annotDir)
  #
  # Helper functions
  syncFastaTbls <- \() {
    dat <- FASTATBL()
    if (is.null(dat)) { return(NULL) }
    n <- nrow(dat)
    if (n) {
      for (i in seq_len(n)) {
        v <- input[[paste0("Species___", i)]]
        if (!is.null(v)) {
          print(v)
          dat$Species[i] <- v
        }
        v <- input[[paste0("Type___", i)]]
        if (!is.null(v)) {
          print(v)
          dat$Type[i] <- v
        }
        v <- input[[paste0("ContOnly___", i)]]
        if (!is.null(v)) {
          print(v)
          dat$Contaminant[i] <- v
        }
      }
      if (!"Exists" %in% colnames(dat)) { dat$Exists <- file.exists(dat$Path) }
      FASTATBL(dat)
    }
    return(dat)
  }
  # Outputs
  updt_FastaFls <- \(reactive = TRUE) {
    dat2 <- fastaTbl4Display(if (reactive) { FASTATBL() } else { if (exists("fastasTbl")) { fastasTbl } else { NULL } })
    if (is.null(dat2)) { return(NULL) }
    nmWdth <- paste0(as.character(min(c(40L, max(nchar(dat2$File))))*8L), "px")
    mFile <- match("File", colnames(dat2))
    mHide <- match(c("File found?", "Path"), colnames(dat2))
    cols <- seq_len(ncol(dat2))
    rst <- setdiff(cols, c(mFile, mHide))
    wTest <- list(list(width = nmWdth, targets = mFile-1L),
                  list(width = "60px", targets = rst-1L),
                  list(visible = FALSE, targets = mHide-1L))
    edith <- list(target = "cell",
                  disable = list(columns = base::setdiff(cols-1L,
                                                         grep(" regex$", colnames(dat2))-1L)))
    dat2 <- DT::datatable(dat2,
                          escape = FALSE,
                          class = "compact",
                          selection = "none",
                          rownames = FALSE,
                          editable = edith,
                          # the callback is essential to capture the inputs in each row
                          callback = tblCallBack,
                          options = list(dom = "t",
                                         paging = FALSE,
                                         ordering = FALSE,
                                         autoWidth = TRUE,
                                         columnDefs = wTest,
                                         scrollX = TRUE))
    dat2 <- DT::formatStyle(dat2,
                            columns = 1L, # Here somehow this is 1:N, not 0:(N-1) as in columnDefs... *
                            `font-size` = "11px",
                            `white-space` = "normal",
                            `word-wrap` = "break-word",
                            valueColumns = "File found?",
                            color = DT::styleValue())
    return(DT::renderDT({ dat2 }, FALSE))
  }
  output$fastaFls <- updt_FastaFls(FALSE)
  # Reactive functions
  updt_AnnotFls <- \(reactive = TRUE) {
    dat2 <- annotTbl4Display(if (reactive) { ANNOTTBL() } else { if (exists("annotTbl")) { annotTbl } else { NULL } })
    if (is.null(dat2)) { return(NULL) }
    dat2 <- DT::datatable(dat2,
                          escape = FALSE,
                          class = "compact",
                          selection = "none",
                          rownames = FALSE,
                          editable = FALSE,
                          # the callback is essential to capture the inputs in each row
                          callback = tblCallBack,
                          options = list(dom = "t",
                                         paging = FALSE,
                                         ordering = FALSE,
                                         autoWidth = TRUE,
                                         columnDefs = list(list(width = "100px", targets = 0L),
                                                           list(width = "200px", targets = 1L),
                                                           list(width = "130px", targets = 2L),
                                                           list(width = "100px", targets = 3L),
                                                           list(visible = FALSE, targets = 4L)),
                                         scrollX = FALSE))
    dat2 <- DT::formatStyle(dat2,
                            columns = 2L, # Here somehow this is 1:N, not 0:(N-1) as in columnDefs... *
                            `font-size` = "11px",
                            `white-space` = "normal",
                            `word-wrap` = "break-word")
    return(DT::renderDT({ dat2 }, FALSE))
  }
  output$annotFls <- updt_AnnotFls(FALSE)
  # Observers
  #
  shiny::observeEvent(input$fastaFls_cell_edit, {
    info <- input$fastaFls_cell_edit
    dat <- syncFastaTbls()
    kol <- base::setdiff(colnames(fastaTbl4Display(dat)), "Path")[info$col + 1L]
    if (kol %in% c("Contaminants regex", "Reverse regex")) {
      dat[[kol]][info$row] <- info$value
      FASTATBL(dat)
      assign("fastasTbl", dat, envir = .GlobalEnv)
    }
  })
  #
  shiny::observeEvent(input$dt_event, {
    evnt <- input$dt_event
    id <- evnt$id
    i <- as.integer(sub(".*___", "", id))
    root <- sub("___.*", "", id)
    if (evnt$type == "button") {
      nuRow <- FALSE
      # Fastas
      # - File selection
      if (root == "selectFastaFl") { eval(slctFasta) }
      # - Row removal?
      if (root == "removeFastaFl") { eval(rmvFasta) }
      # Annotations
      # - File selection
      if (root == "selectAnnotFl") { eval(slctAnnot) }
      # - Row removal?
      if (root == "removeAnnotFl") { eval(rmvAnnot) }
    }
    if (evnt$type == "select") {
      # Fastas: type selection
      if (root == "fastaType") { eval(typeFasta) }
      # Annotations: software selection
      if (root == "annotType") { eval(typeAnnot) }
    }
    if (evnt$type == "checkbox") {
      if (root == "ContOnly") {
        dat <- syncFastaTbls()
        dat$Contaminant[i] <- isTRUE(evnt$value)
        FASTATBL(dat)
        assign("fastasTbl", dat, envir = .GlobalEnv)
        output$fastaFls <- updt_FastaFls()
      }
    }
  })
  shiny::observeEvent(input$addFasta, {
    dat <- syncFastaTbls()
    tblTst <- !is.null(dat)
    if (tblTst) {
      nri <- nrow(dat)
      pth <- dat$Path[nri]
      dr <- pth
      tp <- dat$Type[nri]
      sp <- dat$Species[nri]
      cntRgx <- dat$"Contaminants regex"[nri]
      revRgx <- dat$"Reverse regex"[nri]
    } else {
      nri <- 0L
      pth <- dr <- FASTADIR()
      tp <- "UniProtKB"
      sp <- "unknown"
      cntRgx <- "^CON__?"
      revRgx <- "^rev_"
    }
    i <- nri+1L
    fkLst <- lapply(pth, \(x) { })
    datDflt <- data.frame(Path = pth,
                          Name = "",
                          Dir = dr,
                          Contaminant = FALSE,
                          Exists = TRUE,
                          Type = tp,
                          Species = sp,
                          #"Regexes test" = "",
                          "Contaminants regex" = cntRgx,
                          "Reverse regex" = revRgx,
                          check.names = FALSE,
                          row.names = NULL)
    datDflt$Path_list <- datDflt$Headers  <- datDflt$Data <- fkLst
    dat <- if (tblTst) { rbind(dat, datDflt) } else { datDflt }
    FASTATBL(dat)
    nuRow <- TRUE
    eval(slctFasta)
  })
  shiny::observeEvent(input$addAnnot, {
    dat <- ANNOTTBL()
    tblTst <- !is.null(dat)
    if (tblTst) {
      nri <- nrow(dat)
      pth <- dirname(dat$Path[nri])
      tp <- dat$Type[nri]
    } else {
      nri <- 0L
      pth <- ANNOTDIR()
      tp <- "UniProtKB .txt"
    }
    i <- nri+1L
    datDflt <- data.frame(Select = "",
                          Path = pth,
                          Type = tp,
                          Remove = "",
                          row.names = NULL)
    dat <- rbind(dat, datDflt)
    ANNOTTBL(dat)
    assign("annotTbl", dat, envir = .GlobalEnv)
    nuRow <- TRUE
    eval(slctAnnot)
  })
  shiny::observeEvent(input$saveBtn, {
    assign("appRunTest", TRUE, envir = .GlobalEnv)
    shiny::stopApp()
  })
  #shiny::observeEvent(input$cancel, { shiny::stopApp() })
  session$onSessionEnded(\() {
    shiny::stopApp()
  })
}
runKount <- 0L
while ((!runKount) || (!exists("appRunTest"))) {
  g <- shiny:::.globals
  g$appState <- NULL
  eval(parse(text = run_App), envir = .GlobalEnv)
  shinyCleanup()
  runKount <- runKount+1L
}
annotTbl <- annotTbl[file.exists(annotTbl$Path),]
isContaminant <- setNames(fastasTbl$Contaminant, fastasTbl$Path)
Annotate %<o% (nrow(annotTbl) > 0L)
if (Annotate) {
  AnnotFlsTbl %<o% annotTbl
  AnnotFls %<o% annotTbl$Path
}
Sp <- sub(" *[(|[].*", "", fastasTbl$Species)
#
# Important! Update name here!
fastasTbl$Name <- basename(fastasTbl$Path)
# Deal with txt annotations:
fasPat <- "\\.fa(s(ta(\\.fas)?)?|a)?$"
fastasTbl$TXT <- sub(fasPat, ".txt", fastasTbl$Path) # Should catch .fasta, .fa, .faa, .fas, .fasta.fas
fastasTbl$TXTHere <- paste0(wd, "/", sub(fasPat, ".txt", fastasTbl$Name))
fastasTbl$TXTExists <- grepl("\\.txt$", fastasTbl$TXT) & file.exists(fastasTbl$TXT)
fastasTbl$TXTExistsHere <- grepl("\\.txt$", fastasTbl$TXTHere) & file.exists(fastasTbl$TXTHere)
w <- which((!fastasTbl$TXTExistsHere) & fastasTbl$TXTExists)
if (length(w)) {
  fs::file_copy(fastasTbl$TXT[w], wd)
  fastasTbl$TXTExistsHere[w] <- TRUE
}
#
fastasTbl$Exists <- file.exists(fastasTbl$Path)
whNotFnd <- which(!fastasTbl$Exists)
stopifnot(length(whNotFnd) == 0L)
allFast <- 1L:nrow(fastasTbl)
if (!"Data" %in% colnames(fastasTbl)) {
  w <- 1L:nrow(fastasTbl)
} else {
  l <- lengths(fastasTbl$Data)
  w0 <- which(l == 0L)
  w1 <- which(l == 1L)
  w1 <- w1[is.na(fastasTbl$Data[w1])]
  w <- c(w0, w1)
}
fastasTbl$Data[w] <- lapply(w, \(x) {
  rs <- readr::read_lines(fastasTbl$Path[x])
  if(length(rs) == 0L) { stop(paste0("Fasta database \"", fastasTbl$Path[x], "\" appears to be empty!")) }
  return(rs)
})
fastasTbl$Headers[w] <- lapply(fastasTbl$Data[w], \(x) { grep("^>", x, value = TRUE) })
fastas %<o% fastasTbl$Path
fastasTbl %<o% fastasTbl
#
# I used to depend on myTAI::taxonomy()... but it has been retired, although it still works!
# Thus, I am redistributing it, barely modified (I dropped the dplyr dependency) so I can save my old code.
source(paste0(libPath, "/extdata/Sources/taxonomy.R"))
#
kount <- 0L
while (((!kount) || inherits(tst, "try-error")) && (kount < 20L)) {
  tst <- try(setNames(lapply(Sp, \(x) {
    if (is.na(x) | (x %in% c("mixed", "unknown"))) { return() }
    suppressMessages(taxonomy(organism = x, db = "ncbi", output = "classification"))
  }), Sp), silent = TRUE)
  kount <- kount + 1L
}
taxTst %<o% !inherits(tst, "try-error")
if (taxTst) {
  Taxonomies <- tst
  w <- which(!is.na(fastasTbl$Species))
  fastasTbl$Kingdom <- fastasTbl$Taxonomy <- NA_character_
  fastasTbl$Taxonomy[w] <- vapply(Taxonomies, \(x) { #x <- Taxonomies[[1L]]
    if (is.null(x)) { return(NA_character_) }
    paste(x$name, collapse = "; ")
  }, "")
  fastasTbl$Kingdom[w] <- vapply(Taxonomies, \(x) { #x <- Taxonomies[[1L]]
    if (is.null(x)) { return(NA_character_) }
    x$name[match("superkingdom", x$rank)]
  }, "")
}
source(parSrc)
dbs <- setNames(lapply(allFast, \(i) { #i <- allFast[1L] #i <- allFast[2L] #i <- allFast[5L]
  tmp <- Format.DB(unlist(fastasTbl$Data[[i]]), #file <- unlist(fastasTbl$Data[[i]])
                   in.env = TRUE,
                   mode = fastasTbl$Type[i],
                   parallel = TRUE,
                   cl = parClust)
  tmp$Source <- fastasTbl$Type[i]
  tmp$"Potential contaminant" <- c("", "+")[fastasTbl$Contaminant[i]+1L]
  if (!fastasTbl$Contaminant[i]) {
    g <- grep(fastasTbl$"Contaminants regex"[i], tmp$"Protein ID")
    tmp$"Potential contaminant"[g] <- "+"
    tmp$"Protein ID"[g] <- gsub(fastasTbl$"Contaminants regex"[i], "", tmp$"Protein ID"[g])
  }
  if (nchar(fastasTbl$`Reverse regex`[i])) {
    g <- try(grep(fastasTbl$"Reverse regex"[i], tmp$"Full ID", invert = TRUE), silent = TRUE)
    if (!inherits(g, "try-error")) { tmp <- tmp[g,] }
  }
  tmp$"Protein of interest" <- (fastasTbl$Name[i] == "Proteins of interest.fasta")
  if ((!is.na(fastasTbl$Species[i])) && (!fastasTbl$Species[i] %in% c("mixed", "unknown"))) {
    w <- which(is.na(tmp$`Potential contaminant`) | (tmp$`Potential contaminant` != "+"))
    tmp$Organism[w] <- fastasTbl$Species[i]
    tmp$Organism_Full[w] <- fastasTbl$Species[i]
  }
  if (taxTst) {
    tmp$Taxonomy <- fastasTbl$Taxonomy[i]
    tmp$Kingdom <- fastasTbl$Kingdom[i]
  }
  return(tmp)
}), fastasTbl$Path)
#
kols <- c("Organism_Full", "Organism")
dbs_Org %<o% setNames(lapply(dbs, \(db) { #db <- dbs[[1L]] #db <- dbs[[2L]] #db <- dbs[[3L]] #db <- dbs[[4L]]
  kol <- base::intersect(kols, colnames(db))
  if (!length(kol)) { return() }
  tst <- vapply(kol, \(x) { length(unique(db[!as.character(db[[x]]) %in% c("", "NA"), x])) }, 1L)
  kol <- kol[order(tst, decreasing = TRUE)][1L]
  w <- which(db$`Potential contaminant` != "+")
  if (!length(w)) { return() }
  org <- aggregate(w, list(db[w, kol]), length)
  colnames(org) <- c("Organism", "Count")
  org <- org[org$Count == max(org$Count)[1L],]
  org$Source <- aggregate(db$Source[db[[kol]] %in% org$Organism], list(db[db[[kol]] %in% org$Organism, kol]), \(x) {
    unique(x[!is.na(x)])
  })$x
  org$Source[is.na(org$Source)] <- ""
  return(org)
}), fastasTbl$Path)
tmp <- listMelt(fastasTbl$Path_list, fastasTbl$Path, c("Original", "Final"))
dbs_Txt <- setNames(vapply(fastas_map$Actual, \(x) { #x <- fastas_map$Actual[[1L]]
  res <- try({
    m <- unique(c(x, tmp$Final[match(basename(x), basename(tmp$Original))]))
    tbl <- do.call(rbind, c(dbs_Org[m]))
    # tbl <- data.frame(Organism = c("Arabidopsis thaliana", "Arabidopsis thaliana", "Brassica oleracea", "Escherichia coli", "Arabidopsis thaliana", "Homo sapiens"),
    #                   Count = c(10000L, 2000L, 5000L, 300L, 1500L, 25L),
    #                   Source = c("UniProtKB", "UniProtKB", "UniProtKB", "UniProtKB", "TAIR", "UniProtKB"))
    tbl <- aggregate(tbl$Count, list(tbl$Source, tbl$Organism), sum)
    colnames(tbl) <- c("Source", "Organism", "Count")
    tbl <- tbl[order(tbl$Organism),]
    tbl <- tbl[order(tbl$Count, decreasing = TRUE),]
    tbl <- tbl[order(tbl$Source),]
    tbl1 <- aggregate(tbl[, c("Organism", "Count")], list(tbl$Source), list)
    colnames(tbl1)[1L] <- "Source"
    tbl1$charTst <- lapply(tbl1$Organism, \(y) {
      (tolower(substr(y, 1L, 1L)) %in% c("a", "e", "i", "o", "u")) + 1L })
    Txt <- vapply(seq_len(nrow(tbl1)), \(y) { #y <- 1L #y <- 2L
      org <- tbl1$Organism[[y]]
      knt <- as.character(tbl1$Count[[y]])
      tst <- tbl1$charTst[[y]]
      l <- length(org)
      if (l > 1L) {
        org <- paste0(paste(org[seq_len(l-1L)], collapse = ", "), " and ", org[l], " databases")
        knt <- paste0(paste(knt[seq_len(l-1L)], collapse = ", "), " and ", knt[l], " entries, resp.")
      } else {
        org <- paste0("a", c("", "n")[tst], " ", org, " database")
        knt <- paste0(knt, " entr", c("y", "ies")[(knt > 1L)+1L])
      }
      return(paste0(org, " obtained from ", tbl1$Source[y], " (", knt, ")"))
    }, "")
    l <- length(Txt)
    if (l > 1L) { Txt <- paste0(paste(Txt[seq_len(l-1L)], collapse = ", "), " as well as ", Txt[l]) }
    paste0(Txt, ".")
  }, silent = TRUE)
  if (inherits(res, "try-error")) { res <- "TEMPLATE" }
  return(res)
}, ""), names(fastas_map$Actual))
# Update MatMet_Search
for (dir in names(MatMet_Search)) { #dir <- names(MatMet_Search)[1L]
  MatMet_Search[[dir]] <- gsub("TEMPLATELIBTEXT", dbs_Txt[dir], MatMet_Search[[dir]])
}
MatMet_Search <- paste(MatMet_Search, collapse = "\n")
#cat(MatMet_Search)
#
Org %<o% do.call(rbind, dbs_Org)
Org <- aggregate(Org$Count, list(Org$Organism), sum)
colnames(Org) <- c("Organism", "Count")
Org <- Org[order(Org$Count, decreasing = TRUE),]
#tstOrgNm %<o% c("", "n")[(tolower(substr(Org$Organism[1L], 1L, 1L)) %in% c("a", "e", "i", "o", "u"))+1]
#
db %<o% plyr::rbind.fill(dbs)
#
# In case we are assembling several databases into one, we may have redundant sequences.
# Remove them, keeping in priority those matching our accessions of interest.
wInt <- which(db$"Protein of interest")
wRst <- which(!db$"Protein of interest")
db <- db[c(wInt, wRst),]
tst <- data.table::data.table(Row = seq_len(nrow(db)), Seq = db$Sequence)
tst <- tst[, .(Row = min(Row)), by = .(Seq)]
n <- nrow(db)-nrow(tst)
if (n) {
  cat(paste0("(Removing ", n, " redundant protein sequence", c("", "s")[(n > 1L)+1L],
             " from the ", c("", "combined ")[(length(dbs) > 1L)+1L], "database.)\n"))
  db <- db[tst$Row,]
}
#
w2 <- which((!db$`Protein ID` %in% db$`Protein ID`[w]) | db$`Protein of interest`)
db <- db[w2,]
db <- db[order(db$"Protein of interest", decreasing = TRUE),]
for (i in seq_len(nrow(fastasTbl))) { if (!file.exists(paste0(wd, "/", fastasTbl$Name[i]))) {
  fs::file_copy(fastasTbl$Path[i], wd)
} }
if (scrptType == "noReps") { AnalysisParam$fastasTbl <- list(fastasTbl$Path) }

# Filter for repeats, mark as contaminants
tmp <- data.table::setDT(db[, c("Potential contaminant", "Protein ID")])
tst <- tmp[, .(x = c(`Potential contaminant`)),
           by = .(Group.1 = `Protein ID`)]
tst <- as.data.frame(tst)
u <- tst$Group.1
tst$L <- lengths(tst$x)
w <- which(tst$L > 1L)
if (length(w)) {
  tst <- tst[w,]
  tst$Cont <- vapply(tst$x, \(x) { c("", "+")[("+" %in% x)+1L] }, "")
  w <- which(db$`Protein ID` %in% tst$Group.1)
  db$`Potential contaminant`[w] <- tst$Cont[match(db$`Protein ID`[w], tst$Group.1)]
  db <- db[match(u, db$`Protein ID`),]
}
#
for (i in seq_len(nrow(fastasTbl))) { if (!file.exists(paste0(wd, "/", fastasTbl$Name[i]))) {
  fs::file_copy(fastasTbl$Path[i], wd)
} }
# Remove reverse entries
db <- db[grep("^>rev_", db$Header, invert = TRUE),]

# Also load and append contaminants database
setwd(wd)
if (sum(c("MAXQUANT", "DIANN", "FRAGPIPE") %in% SearchSoft)) {
  # NB:
  # DIA-NN does not provide an inbuilt contaminants database.
  # But we are providing one, slightly modified from the CCP's cRAPome.fasta, which should normally be used for DiaNN searches.
  # FragPipe can add the CCP's cRAPome.fasta to the search and we recommend to do so.
  # For MaxQuant, use the contaminants.fasta which is also copied with the package.
  contDBFls <- paste0(libPath, "/extData/", c("CCP_cRAPome.fasta",
                                              "contaminants.fasta")[c(sum(c("DIANN", "FRAGPIPE") %in% SearchSoft),
                                                                      "MAXQUANT" %in% SearchSoft)])
  contDBFls <- contDBFls[file.exists(contDBFls)]
  if (length(contDBFls)) {
    source(parSrc)
    contDB <- lapply(contDBFls, \(contDBFl) {
      x <- readr::read_lines(contDBFl)
      x <- Format.DB(x, in.env = TRUE, cl = parClust)
      return(x)
    })
    contDB <- plyr::rbind.fill(contDB)
  }
  if ("MAXQUANT" %in% SearchSoft) {
    contCsv <- paste0(wd, "/contaminants.csv")
    if (file.exists(contCsv)) { contDB <- read.csv(contCsv, check.names = FALSE) } else {
      # This is a bastard Fasta...
      dr <- paste0(fastasDir, "/Contaminants")
      if (!dir.exists(dr)) { dir.create(dr, recursive = TRUE) }
      source(parSrc)
      parallel::clusterExport(parClust, "dr", envir = environment())
      tst <- parallel::parLapply(parClust, contDB$`Full ID`, \(x) { #x <- contDB$`Full ID`[1L]
        if (!grepl(":", x)) {
          tmp <- paste0("https://rest.uniprot.org/uniprotkb/", x, ".fasta")
          dest <- paste0(dr, "/", x, ".fasta")
          if ((!file.exists(dest)) || (base::file.size(dest) == 0)) {
            try(utils::download.file(tmp, dest), silent = TRUE)
            
          }
        }
      })
      w <- which(file.exists(paste0(dr, "/", contDB$`Full ID`, ".fasta")))
      source(parSrc)
      tst <- parallel::parLapply(parClust, paste0(dr, "/", contDB$`Full ID`[w], ".fasta"), \(x) { #x <- paste0(dr, "/", contDB$`Full ID`[w], ".fasta")
        tst <- try(proteoCraft::Format.DB(x), silent = TRUE)
        tst <- if (inherits(tst, "try-error")) { list(Outcome = FALSE) } else {
          list(Outcome = TRUE,
               tbl = tst)
        }
        return(tst)
      })
      tst <- tst[vapply(tst, \(x) { x$Outcome }, TRUE)]
      if (length(tst)) {
        tst <- lapply(tst, \(x) { x$tbl })
        tst <- plyr::rbind.fill(tst)
        contDB <- plyr::rbind.fill(tst,
                                   contDB[!contDB$`Full ID` %in% tst$`Protein ID`,])
        w1 <- which(grepl("^>(sp|tr)\\|", contDB$Header))
        org <- unique(contDB$Organism_Full[w1])
        txIDs <- setNames(lapply(org, \(x) { c() }), org)
        w <- which(org %in% names(Taxonomies))
        if (length(w)) { txIDs[w] <- Taxonomies[w] }
        w <- which(!org %in% names(Taxonomies))
        if (length(w)) {
          source(parSrc)
          parallel::clusterExport(parClust, "taxonomy", envir = environment())
          txIDs[w] <- setNames(parallel::parLapply(parClust, org[w], \(x) {
            tst <- try(taxonomy(organism = x, db = "ncbi", output = "classification"), silent = TRUE)
            rs <- if (inherits(rs, "try-error")) { list(Outcome = FALSE) } else {
              list(Outcome = TRUE,
                   Res = tst) 
            }
          }), org[w])
          wY <- w[vapply(txIDs[w], \(x) { x$Outcome }, TRUE)]
          wN <- w[!vapply(txIDs[w], \(x) { x$Outcome }, TRUE)]
          txIDs[wN] <- c()
          txIDs[wY] <- lapply(txIDs[wY], \(x) { x$Res })
          Taxonomies[org[wY]] <- txIDs[org[wY]]
        }
        txIDs <- Taxonomies[vapply(Taxonomies, \(x) { is.data.frame(x) }, TRUE)]
        txIDs <- vapply(txIDs, \(x) { as.character(x$id[x$rank == "species"]) }, "")
        kount <- 0L
        w2 <- grep("^>(sp|tr)\\|", contDB$Header, invert = TRUE)
        while (length(w2) && (kount < length(txIDs))) {
          kount <- kount + 1L
          sp <- gsub(" ", "+", txIDs[kount])
          #tmp <- paste0("https://www.uniprot.org/uniprot/?query=organism_name:", sp, "&format=fasta") # Old 
          tmp <- paste0("https://rest.uniprot.org/uniprotkb/search?query=organism_id:", sp, "&format=fasta")
          dest <- paste0("D:/Fasta_databases/",
                         gsub(" ", "_", sp), "_-_uniprot-all-accessions_",
                         gsub("-", "", Sys.Date()), ".fasta")
          tmp2 <- if (!file.exists(dest)) { try(download.file(tmp, dest), silent = TRUE) } else { 0L }
          if ((!inherits(tmp2, "try-error")) && (!tmp2)) {
            tmp2 <- Format.DB(dest)
            wY <- which(tmp2$Sequence %in% contDB$Sequence[w2])
            if (length(wY)) {
              contDB <- plyr::rbind.fill(contDB[!contDB$Sequence %in% tmp2$Sequence,],
                                         tmp2[wY,])
              w2 <- grep("^>(sp|tr)\\|", contDB$Header, invert = TRUE)
            }
          }
        }
        contDB <- contDB[grep("^>(sp|tr)\\|", contDB$Header),] # We do not want anything unusable
        contDB$Organism_Full <- "Contaminant"
        contDB$Organism <- "Contaminant"
        contDB$"Protein ID" <- paste0("CON__", sub("^CON__?", "", contDB$"Protein ID"))
        contDB$"Potential contaminant" <- "+"
        write.csv(contDB, contCsv, row.names = FALSE) 
      }
    }
  }
  #db <- db[db$"Potential contaminant" != "+",]
  w <- which(db$Sequence %in% contDB$Sequence)
  db$"Potential contaminant"[w] <- "+"
  for (kol in c("Organism", "Organism_Full")) { if (!kol %in% colnames(db)) { db[[kol]] <- NA_character_ } }
  db[w, c("Organism", "Organism_Full")] <- "Contaminant"
  db$"Protein ID"[w] <- paste0("CON__", sub("^CON__?", "", db$"Protein ID"[w]))
  contDB %<o% contDB[!contDB$Sequence %in% db$Sequence,]
  if (nrow(contDB)) {
    contDB$"Potential contaminant" <- "+"
    db <- plyr::rbind.fill(db, contDB)
  }
} else { if (SearchSoft == "PROTEOMEDISCOVERER") { stop("This part has not yet been re-written for PD!") } }

# Gene column!
# This column can be missing, yet it is critical for some functions (e.g. GO enrichment)
if (!"Gene" %in% colnames(db)) { db$Gene <- "" }
wY <- which((is.na(db$Gene)) | (db$Gene == ""))  # "Yes", as in "yes it's broken, fix it!"
wN <- which((!is.na(db$Gene)) & (db$Gene != "")) # "No", as in "nope, everything's fine here, carry on"
lY <- length(wY)
if (lY) {
  tmp <- as.character(seq_len(lY))
  tst <- max(c(max(nchar(tmp)), 6L))
  gns <- paste0("Gn", vapply(tst-nchar(tmp[seq_len(lY)]), \(x) {
    paste(rep("0", x), collapse = "")
  }, ""), tmp)
  wY2 <- which(gns %in% db$Gene[wN])
  wN2 <- which(!gns %in% db$Gene[wN])
  lY2 <- length(wY2)
  while (lY2) {
    lY2 <- length(wY2)
    tmp2 <- as.character(lY+(seq_len(lY2)))
    tst2 <- max(c(max(nchar(tmp2)), 6L))
    gns2 <- paste0("Gn", vapply(tst2-nchar(tmp2[seq_len(lY2)]), \(x) {
      paste(rep("0", x), collapse = "")
    }, ""), tmp)
    lY <- lY+lY2
    gns <- c(gns[wN2], gns2)
    wY2 <- which(gns %in% db$Gene[wN])
    wN2 <- which(!gns %in% db$Gene[wN])
  }
  db$Gene[wY] <- gns
}

#
w <- which(is.na(db$Organism) | (db$Organism == ""))
if (length(w)) {
  w1 <- w[db$`Potential contaminant`[w] == "+"]
  w2 <- w[db$`Potential contaminant`[w] != "+"]
  db$Organism[w1] <- "Contaminant"
  db$Organism[w2] <- "Unknown"
}
w <- which(is.na(db$Organism_Full) | (db$Organism_Full == ""))
if (length(w)) { db$Organism_Full[w] <- db$Organism[w] }

# Organism columns
w <- which(c("Organism_Full", "Organism") %in% colnames(db))
tstOrg <- (length(w) > 0L)
if (tstOrg) {
  dbOrgKol <- c("Organism_Full", "Organism")[w[1L]]
  tst <- gsub(" *(\\(|\\[).*", "", db[[dbOrgKol]])
  tst <- aggregate(tst, list(tst), length)
  tst <- tst[order(tst$x, decreasing = TRUE),]
  mainOrg %<o% tst$Group.1[1L]
} else {
  dbOrgKol <- c()
  mainOrg <- "[UNKNOWN_ORGANISM]"
}
dbOrgKol %<o% dbOrgKol
tstOrg %<o% tstOrg
mainOrg %<o% mainOrg

# We will not need the super large "Headers" and "Data" columns anymore,
# so let's remove them to make the object smaller.
fastasTbl$Data <- NULL
fastasTbl$Headers <- NULL

# // * "Goddamnit! I hate this hacker crap!" //
