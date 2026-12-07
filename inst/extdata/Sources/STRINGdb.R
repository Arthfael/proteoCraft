#### Create STRINGdb networks for regulated proteins, from LOCAL STRING files (no API) -> visNetwork widgets
#
# Re-written from my original version by Claude with advice from ChatGPT, to:
#  - build STRINdb networks locally
#  - render them into HTML widgets using only R - no Cytoscape needed anymore!
#
# Extend this to modified peptide filters!!! 
#
# NB: currently this gets Ratios from the GO enrichment part of the script.
# If you want to run this, you will thus first need to first run the GO enrichment source first.
#
if (pkgsCheck["STRINGdb"]) {
  setwd(wd)
  #
  # ---- Settings ---------------------------------------------------------------------------------
  STRINGversions <- c("12.5", "12.0")  # Tried in this order if nothing is found locally yet
  STRINGminScore <- 500L               # Combined score threshold, on STRING's 0-1000 scale
  STRINGgeneFallback <- FALSE          # Last-resort mapping by gene symbol (flagged in 'MappedBy'; off = safer)
  STRINGbaseURL <- "https://stringdb-downloads.org/download"
  STRINGdir <- paste0(homePath, "/STRINGdb")  # One sub-folder per taxID
  # Files needed per taxon. Names must match GraphTypes for the two network files.
  STRINGfiles <- c(Functional = "protein.links.detailed",
                   Physical = "protein.physical.links.detailed",
                   info = "protein.info",
                   aliases = "protein.aliases")
  # STRING channel columns -> short names (also covers spelling variants between files)
  chMap <- c(neighborhood = "nscore", fusion = "fscore", cooccurence = "pscore", cooccurrence = "pscore",
             coexpression = "ascore", experimental = "escore", experiments = "escore",
             database = "dscore", textmining = "tscore", homology = "hscore")
  #
  # Create output directories
  GraphTypes <- c("Functional", "Physical")
  dirs <- paste0(wd, "/STRINGdb/", GraphTypes)
  for (dir in dirs) { if (!dir.exists(dir)) { dir.create(dir, recursive = TRUE) } }
  #
  # ---- Local STRING file handling ---------------------------------------------------------------
  # Download one file safely: to a .part file first, validated, then renamed.
  stringDownload <- \(url, dest) {
    old <- options(timeout = max(7200, getOption("timeout")))
    on.exit(options(old), add = TRUE)
    tmp <- paste0(dest, ".part")
    ok <- try(suppressWarnings(utils::download.file(url, tmp, mode = "wb", quiet = TRUE, method = "libcurl")),
              silent = TRUE)
    good <- (!inherits(ok, "try-error")) &&
      identical(as.integer(ok), 0L) &&
      file.exists(tmp) && (file.size(tmp) > 0)
    if (good) { # Check it is really a gzipped STRING table and not an error page
      hdr <- try(readLines(gzfile(tmp), n = 1L, warn = FALSE), silent = TRUE)
      good <- (!inherits(hdr, "try-error")) && (length(hdr) == 1L) && grepl("string_protein_id|protein1", hdr)
    }
    if (good) { file.rename(tmp, dest) } else { unlink(tmp) }
    return(good)
  }
  # Make sure all needed files exist for a taxon; returns list(Version, Files) or NULL.
  # An existing complete set (any version) is used as is. Delete the taxon folder to force an update.
  stringEnsureFiles <- \(taxID, baseDir, versions) {
    dir <- paste0(baseDir, "/", taxID)
    if (!dir.exists(dir)) { dir.create(dir, recursive = TRUE) }
    present <- list.files(dir, pattern = paste0("^", taxID, "\\.protein\\.info\\.v[0-9.]+\\.txt\\.gz$"))
    have <- sub("\\.txt\\.gz$", "", sub(paste0("^", taxID, "\\.protein\\.info\\.v"), "", present))
    have <- have[order(numeric_version(have), decreasing = TRUE)]
    for (v in unique(c(have, versions))) {
      fls <- paste0(dir, "/", taxID, ".", STRINGfiles, ".v", v, ".txt.gz")
      names(fls) <- names(STRINGfiles)
      for (k in names(fls)) {
        if (file.exists(fls[[k]])) { next }
        url <- paste0(STRINGbaseURL, "/", STRINGfiles[[k]], ".v", v, "/",
                      taxID, ".", STRINGfiles[[k]], ".v", v, ".txt.gz")
        cat("   Downloading", basename(fls[[k]]), "...\n")
        if (!stringDownload(url, fls[[k]])) { break }
      }
      if (all(file.exists(fls))) { return(list(Version = v, Files = fls)) }
    }
    warning(" STRINGdb ---> could not get STRING files for taxID ", taxID, ". Either STRING has no such species, ",
            "or the download failed. You can also place the files manually in ", dir, ", named e.g. ",
            taxID, ".", STRINGfiles[[1L]], ".v", versions[1L], ".txt.gz", call. = FALSE)
    return(NULL)
  }
  stringDelim <- \(path) {
    h <- readLines(gzfile(path), n = 1L, warn = FALSE)
    if (grepl("\t", h)) { "\t" } else if (grepl(" ", h)) { " " } else { "," }
  }
  # Map query IDs (UniProt accessions; optionally TAIR / gene symbol) to STRING IDs via the aliases file.
  # Returns data.frame(queryItem, stringId, MappedBy)
  stringMapIDs <- \(queryIDs, genes, tair, aliasFile, info, geneFallback = FALSE) {
    res <- data.frame(queryItem = queryIDs, stringId = NA_character_, MappedBy = NA_character_,
                      stringsAsFactors = FALSE)
    stripIso <- \(x) { sub("-[0-9]+$", "", x) }
    tairKey <- sub("\\..*$", "", tair)
    keys <- unique(stats::na.omit(c(queryIDs, stripIso(queryIDs), tairKey)))
    cb <- readr::DataFrameCallback$new(\(x, pos) {
      colnames(x)[1L] <- "stringId"
      x[x$alias %in% keys, c("stringId", "alias", "source")]
    })
    al <- readr::read_tsv_chunked(aliasFile, cb, chunk_size = 1000000L,
                                  col_types = readr::cols(.default = "c"), quote = "", progress = FALSE)
    al <- as.data.frame(al)
    al <- al[!duplicated(al[, c("stringId", "alias")]), , drop = FALSE]
    alUP <- al[grepl("UniProt", al$source, fixed = TRUE), , drop = FALSE]
    pass <- \(keyVec, tbl, label) {
      todo <- which(is.na(res$stringId) & !is.na(keyVec))
      if (!length(todo) || !nrow(tbl)) { return(invisible()) }
      m <- match(keyVec[todo], tbl$alias)
      ok <- !is.na(m)
      res$stringId[todo[ok]] <<- tbl$stringId[m[ok]]
      res$MappedBy[todo[ok]] <<- label
    }
    pass(queryIDs, alUP, "UniProt alias")
    pass(stripIso(queryIDs), alUP, "UniProt alias (isoform stripped)")
    pass(tairKey, al, "TAIR locus")
    if (geneFallback) { # Only accepted if the symbol is unambiguous in this species
      pnU <- toupper(info$preferred_name)
      uniq <- pnU[!(duplicated(pnU) | duplicated(pnU, fromLast = TRUE))]
      g <- toupper(genes)
      g[!(g %in% uniq)] <- NA
      todo <- which(is.na(res$stringId) & !is.na(g))
      if (length(todo)) {
        m <- match(g[todo], pnU)
        res$stringId[todo] <- info$stringId[m]
        res$MappedBy[todo] <- "gene symbol"
      }
    }
    return(res)
  }
  # Read the links file once per taxon and network type, keeping only edges between the proteins of interest.
  # Output has the same columns/scales as the API's TSV (scores 0-1), plus channel scores.
  stringReadLinks <- \(path, ids, pn, txid, minScore) {
    cb <- readr::DataFrameCallback$new(\(x, pos) {
      x[(x$protein1 %in% ids) & (x$protein2 %in% ids) & (x$combined_score >= minScore), ]
    })
    res <- readr::read_delim_chunked(path, cb, delim = stringDelim(path), chunk_size = 2000000L,
                                     col_types = readr::cols(.default = readr::col_double(),
                                                             protein1 = readr::col_character(),
                                                             protein2 = readr::col_character()),
                                     quote = "", progress = FALSE)
    res <- as.data.frame(res)
    if (!nrow(res)) {
      return(data.frame(stringId_A = character(), stringId_B = character(), score = numeric()))
    }
    res <- res[order(-res$combined_score), ]
    key <- paste(pmin(res$protein1, res$protein2), pmax(res$protein1, res$protein2), sep = "|")
    res <- res[(!duplicated(key)) & (res$protein1 != res$protein2), ] # Files hold both AB and BA
    out <- data.frame(stringId_A = res$protein1,
                      stringId_B = res$protein2,
                      preferredName_A = unname(pn[res$protein1]),
                      preferredName_B = unname(pn[res$protein2]),
                      ncbiTaxonId = txid,
                      score = res$combined_score/1000,
                      stringsAsFactors = FALSE)
    for (k in setdiff(colnames(res), c("protein1", "protein2", "combined_score"))) {
      out[[if (k %in% names(chMap)) { chMap[[k]] } else { k }]] <- res[[k]]/1000
    }
    rownames(out) <- NULL
    return(out)
  }
  #
  # ---- Which proteins / taxa are we dealing with? ----------------------------------------------
  intNets <- list()
  Tsts <- c("t-tests", "F-tests", "Localisation", "SAINTexpress")
  WhTsts <- which(Tsts %in% names(Reg_filters))
  cat("Starting STRINGdb network analysis\n")
  tmpPG <- listMelt(strsplit(PG$"Leading protein IDs", ";"), PG$id)
  tmpPG$L1 <- as.integer(tmpPG$L1)
  IDs <- unique(unlist(lapply(names(Reg_filters), \(x) {
    i <- (x == "SAINTexpress")+1L
    lapply(Reg_filters[[x]]$`By condition`, \(y) {
      w <- y[[c("Filter", "prot_Filter")[i]]]
      dat <- get(c("PG", "allSAINTs")[i])
      w <- w[dat$"Potential contaminant"[w] != "+"]
      y <- dat[[c("Leading protein IDs", "Protein")[i]]][w]
      if (i == 1L) { y <- unlist(strsplit(y, ";")) }
      return(y)
    })
  })))
  w <- which(db$`Protein ID` %in% IDs)
  allTaxIDs <- unique(db$TaxID[w])
  allTaxIDs <- allTaxIDs[!is.na(allTaxIDs)]
  tmpPG <- tmpPG[tmpPG$value %in% IDs,]
  #
  # ---- Per taxon: get files, map IDs, read the edges among our proteins -------------------------
  STRINGlocal <- list()
  if (length(allTaxIDs)) {
    STRINGlocal <- setNames(lapply(allTaxIDs, \(txid) { #txid <- allTaxIDs[1L]
      tryCatch({
        cat(" - TaxID", txid, "\n")
        fl <- stringEnsureFiles(txid, STRINGdir, STRINGversions)
        if (is.null(fl)) { return(NULL) }
        tmpDB <- db[which((db$`Protein ID` %in% IDs) & (db$TaxID == txid)), , drop = FALSE]
        qid <- sub("^cRAP[0-9]{3}", "", sub("^CON__", "", tmpDB$`Protein ID`))
        d <- !duplicated(qid)
        qid <- qid[d]
        genes <- sub(";.*", "", tmpDB$Gene[d])
        tair <- if ("TAIR" %in% colnames(tmpDB)) { sub(";.*", "", tmpDB$TAIR[d]) } else { rep(NA_character_, length(qid)) }
        info <- as.data.frame(readr::read_tsv(fl$Files[["info"]], col_types = readr::cols(.default = "c"),
                                              quote = "", progress = FALSE))
        colnames(info)[1L] <- "stringId"
        map <- stringMapIDs(qid, genes, tair, fl$Files[["aliases"]], info, STRINGgeneFallback)
        map$preferredName <- info$preferred_name[match(map$stringId, info$stringId)]
        cat(sprintf("   STRING v%s: %d/%d proteins mapped\n", fl$Version, sum(!is.na(map$stringId)), nrow(map)))
        ids <- unique(map$stringId[!is.na(map$stringId)])
        pn <- setNames(info$preferred_name, info$stringId)
        edges <- setNames(lapply(GraphTypes, \(gt) {
          stringReadLinks(fl$Files[[gt]], ids, pn, txid, STRINGminScore)
        }), GraphTypes)
        return(list(Version = fl$Version, Map = map, Edges = edges))
      }, error = \(e) {
        warning(" STRINGdb ---> taxID ", txid, " failed: ", conditionMessage(e), call. = FALSE)
        return(NULL)
      })
    }), paste0("TaxID_", allTaxIDs))
    STRINGlocal <- STRINGlocal[!vapply(STRINGlocal, is.null, TRUE)]
  }
  allProteins_mapped <- lapply(STRINGlocal, \(x) { x$Map })
  allProteins_mapped <- allProteins_mapped[vapply(allProteins_mapped, \(x) {
    is.data.frame(x) && (nrow(x) > 0L)
  }, TRUE)]
  if (4L %in% WhTsts) {
    tmpMap <- listMelt(strsplit(PG$`Leading protein IDs`, ";"), PG$id)
  }
  if (length(WhTsts) && length(allProteins_mapped)) {
    filtersDF <- lapply(WhTsts, \(tt) { #tt <- 1L #tt <- 2L #tt <- 3L #tt <- 4L
      Filt <- Reg_filters[[Tsts[tt]]]$"By condition"
      nms <- sort(names(Filt))
      filtDF <- data.frame(Group = Tsts[tt],
                           Name = nms,
                           Type = c(1L, 2L)[(tt == 4L)+1L])
      filtDF$Filter <- lapply(filtDF$Name, \(nm) {
        Filt[[nm]]
      })
      filtDF$Reg <- filtDF$TaxID <- c()
      w <- which(vapply(filtDF$Filter, \(flt) {
        sum(c("Ratios", "Filter") %in% names(flt)) == 2L
      }, TRUE))
      filtDF <- filtDF[w,]
      nr <- nrow(filtDF)
      if ((!is.null(nr)) && nr) {
        filtDF$W <- lapply(1L:nr, \(x) { #x <- 1L
          w <- filtDF$Filter[[x]]$Filter
          typ <- filtDF$Type[x]
          if (length(w)) {
            if (typ == 1L) {
              w <- w[PG$"Potential contaminant"[w] != "+"]
            }
            if (typ == 2L) {
              w <- w[allSAINTs$"Potential contaminant"[w] != "+"]
            }
          }
          return(w)
        })
        filtDF$Reg <- lapply(1L:nr, \(x) { #x <- 1L
          w <- filtDF$W[[x]]
          if (!length(w)) { return(NA) }
          typ <- filtDF$Type[x]
          lfc <- filtDF$Filter[[x]]$Ratios[w]
          if (typ == 1L) {
            reg <- data.frame("Leading protein IDs" = PG$"Leading protein IDs"[w],
                              "PG id" = PG$id[w],
                              "logFC" = lfc, # Here it would be neat to also have expression in the sample,
                              # but for this I need to rewrite filters!!!!!
                              check.names = FALSE)
            
            reg2 <- listMelt(strsplit(reg$"Leading protein IDs", ";"), 1L:nrow(reg), c("ID", "Row"))
            reg2$logFC <- reg$logFC[reg2$Row]
            reg2$"PG id" <- reg$"PG id"[reg2$Row]
            reg3 <- aggregate(reg2$logFC, list(reg2$ID), mean, na.rm = TRUE)
            colnames(reg3) <- c("ID", "logFC")
            reg2 <- aggregate(reg2$"PG id", list(reg2$ID), unique) # Should be only one value since we are using Leading protein IDs, which are unique
            colnames(reg2) <- c("ID", "PG id")
            reg2$logFC <- reg3$logFC[match(reg2$ID, reg3$ID)]
            reg2$Gene <- db$Gene[match(reg2$ID, db$`Protein ID`)]
          }
          if (typ == 2L) {
            reg2 <- data.frame("ID" = allSAINTs$Protein[w],
                               "logFC" = lfc, # Here it would be neat to also have expression in the sample,
                               # but for this I need to rewrite filters!!!!!
                               "Gene" = allSAINTs$Gene[w],
                               check.names = FALSE)
            reg2$"PG id" <- tmpMap$L1[match(reg2$ID, tmpMap$value)]
          }
          reg2$TaxID <- db$TaxID[match(reg2$ID, db$"Protein ID")]
          reg2$ID <- sub("^cRAP[0-9]{3}", "", sub("^CON__", "", reg2$ID))
          reg2 <- aggregate(1L:nrow(reg2), list(reg2$TaxID), \(x) {
            list(reg2[x,])
          })
          reg2 <- setNames(reg2$x, paste0("TaxID_", reg2$Group.1))
          return(reg2)
        })
        filtDF$W <- NULL
        filtDF$Filter <- NULL
        uTx <- unique(unlist(lapply(1L:nr, \(x) { names(filtDF$Reg[[x]]) })))
        filtDF <- lapply(uTx, \(tx) { #tx <- uTx[1L] #tx <- uTx[2L]
          tmp <- filtDF
          nms <- lapply(tmp$Reg, names)
          tmp$Reg <- lapply(1L:length(tmp$Reg), \(y) {
            if (!tx %in% names(tmp$Reg[[y]])) { return() }
            return(tmp$Reg[[y]][[tx]])
          })
          tmp$TaxID <- sub("^TaxID_", "", tx)
          return(tmp)
        })
        filtDF <- plyr::rbind.fill(filtDF)
        if (!is.null(filtDF$Reg)) {
          filtDF <- filtDF[vapply(filtDF$Reg, \(x) { is.data.frame(x) && (nrow(x) > 0L) }, TRUE),]
        }
      }
      return(filtDF)
    })
    filtersDF <- plyr::rbind.fill(filtersDF)
    filtersDF <- filtersDF[paste0("TaxID_", filtersDF$TaxID) %in% names(allProteins_mapped),]
    nr <- nrow(filtersDF)
    if ((!is.null(nr)) && nr) {
      filtersDF <- rbind(filtersDF, filtersDF)
      filtersDF$GraphType <- GraphTypes[2L]
      filtersDF$GraphType[1L:nr] <- GraphTypes[1L]
      nr <- nr*2L
      txidsTst <- (length(unique(filtersDF$TaxID)) > 1L)+1L
      #
      # ---- Per filter and graph type: induced sub-network among the regulated proteins -----------
      # Pure subsetting of the edge tables read above, so this is fast and needs no parallelisation.
      tstSTRINGs <- lapply(1L:nr, \(i) { #i <- 1L
        fltNm <- cleanNms(filtersDF$Name[i], rep = "_")
        regTbl <- filtersDF$Reg[[i]]
        grphType <- filtersDF$GraphType[i]
        tstbee <- filtersDF$Group[i]
        txid <- filtersDF$TaxID[i]
        intNet_I <- NULL
        grphNm <- paste0(c("", paste0("taxID_", txid, "_"))[txidsTst],
                         gsub("[:*?<>/| ,]+", "_", tstbee), "_",
                         gsub("[:*?<>/| ,]+", "_", gsub("\\(|\\)", "", fltNm)))
        proteins_mapped <- allProteins_mapped[[paste0("TaxID_", txid)]]
        proteins_mapped <- proteins_mapped[(!is.na(proteins_mapped$stringId)) &
                                             (proteins_mapped$queryItem %in% regTbl$ID), , drop = FALSE]
        if (nrow(proteins_mapped) > 1L) {
          m <- match(proteins_mapped$queryItem, regTbl$ID)
          proteins_mapped[, c("logFC", "PG id")] <- regTbl[m, c("logFC", "PG id")]
          edg <- STRINGlocal[[paste0("TaxID_", txid)]]$Edges[[grphType]]
          edg <- edg[(edg$stringId_A %in% proteins_mapped$stringId) &
                       (edg$stringId_B %in% proteins_mapped$stringId), , drop = FALSE]
          if (nrow(edg)) {
            intNet_I <- list("Network" = edg,
                             "Mapping" = proteins_mapped)
          }
        }
        return(list(Name = grphNm, Data = intNet_I))
      })
      intNets <- setNames(lapply(GraphTypes, \(grphType) {
        w <- which(filtersDF$GraphType == grphType)
        w <- w[vapply(w, \(x) { inherits(tstSTRINGs[[x]]$Data, "list") }, TRUE)]
        setNames(lapply(w, \(x) { tstSTRINGs[[x]]$Data }),
                 vapply(w, \(x) { tstSTRINGs[[x]]$Name }, ""))
      }), GraphTypes)
      #
      # ---- Interactive widgets ----------------------------------------------------------------
      # Builds one interactive network from one STRING network table (intNet) and its protein mapping.
      # Returns list(widget = <visNetwork htmlwidget>, graph = <igraph>, nodes = <df>, edges = <df>)
      stringNetWidget <- \(intNet, mappings, db, PG, title = NULL) {
        esc <- htmltools::htmlEscape
        fmt <- \(x, d = 2L) {
          ifelse(is.na(x),
                 "NA",
                 as.character(round(as.numeric(x), d)))
        }
        row <- \(k, v) {
          ifelse(is.na(v) | (v == ""),
                 "",
                 paste0("<br><b>", k, ":</b> ", esc(v)))
        }
        #
        # --- Edges: one row per unique undirected pair, best score kept
        channels <- c(nscore = "Neighbourhood", fscore = "Gene fusion", pscore = "Co-occurrence",
                      ascore = "Co-expression", escore = "Experiments", dscore = "Databases",
                      tscore = "Text mining", hscore = "Homology")
        kol <- base::intersect(c("stringId_A", "stringId_B", "score", names(channels)), colnames(intNet))
        edges <- as.data.frame(intNet[, kol, drop = FALSE])
        edges <- edges[(!is.na(edges$stringId_A)) &
                         (!is.na(edges$stringId_B)) &
                         (edges$stringId_A != edges$stringId_B), , drop = FALSE]
        edges <- edges[order(-edges$score), , drop = FALSE]
        edges <- edges[!duplicated(paste(pmin(edges$stringId_A, edges$stringId_B),
                                         pmax(edges$stringId_A, edges$stringId_B), sep = "|")), , drop = FALSE]
        if (!nrow(edges)) {
          warning(" stringNetWidget ---> No edges to draw")
          return(NULL)
        }
        colnames(edges)[1L:2L] <- c("from", "to")
        channels <- channels[names(channels) %in% colnames(edges)]
        #
        # --- Nodes: only proteins that are actually in the network
        ids <- unique(c(edges$from, edges$to))
        mp <- mappings[!duplicated(mappings$stringId), , drop = FALSE]
        m <- match(ids, mp$stringId)
        nodes <- data.frame(id = ids,
                            queryItem = mp$queryItem[m],
                            logFC = mp$logFC[m],
                            PG = mp$`PG id`[m],
                            stringsAsFactors = FALSE)
        pn <- c(intNet$preferredName_A, intNet$preferredName_B)
        names(pn) <- c(intNet$stringId_A, intNet$stringId_B)
        nodes$preferred <- unname(pn[nodes$id]) # Fallback label, if a node is not in the mapping
        d <- match(nodes$queryItem, db$`Protein ID`)
        nodes$CommonName <- db$`Common Name`[d]
        nodes$Gene <- db$Gene[d]
        nodes$TAIR <- if ("TAIR" %in% colnames(db)) { db$TAIR[d] } else { NA_character_ }
        nodes$Expr <- PG$`Av. log10 abundance`[match(nodes$PG, PG$id)]
        #
        # --- Graph metrics via igraph (vectorised, no per-edge loop)
        g <- igraph::graph_from_data_frame(edges[, c("from", "to")], directed = FALSE,
                                           vertices = data.frame(id = nodes$id))
        n <- igraph::vcount(g)
        nodes$degree <- as.numeric(igraph::degree(g))
        bet <- if (n > 2L) { as.numeric(igraph::betweenness(g, directed = FALSE, normalized = TRUE)) } else { rep(0, n) }
        rng <- range(bet)
        nodes$betweenness <- if (diff(rng) > 0) { (bet - rng[1L])/diff(rng) } else { rep(0, n) }
        sim <- igraph::similarity(g, method = "dice")
        edges$similarity <- sim[igraph::as_edgelist(g, names = FALSE)] # Edge order is preserved by igraph
        #
        # --- Visual mappings
        lfc <- nodes$logFC
        lfc[is.na(lfc)] <- 0
        rg <- max(abs(lfc))
        if (!is.finite(rg) || rg == 0) { rg <- 1 }
        pal <- scales::col_numeric(c("#FF0000", "#999999", "#00FF00"), domain = c(-rg, rg))
        col <- pal(lfc)
        sz <- scales::rescale(nodes$Expr, to = c(12, 40))
        sz[is.na(sz)] <- 20
        gene <- sub(";.*", "", nodes$Gene)
        lab <- ifelse(!is.na(gene) & nzchar(gene),
                      gene,
                      ifelse(!is.na(nodes$queryItem),
                             nodes$queryItem,
                             nodes$preferred))
        #
        # --- Tooltips (HTML)
        nodes$title <- paste0("<div style='font-family:sans-serif;font-size:12px'><b>", esc(lab), "</b>",
                              row("Common name", nodes$CommonName),
                              row("Protein", nodes$queryItem),
                              row("Gene", nodes$Gene),
                              row("TAIR", nodes$TAIR),
                              "<br><b>logFC:</b> ", fmt(nodes$logFC),
                              "<br><b>Av. log10 abundance:</b> ", fmt(nodes$Expr),
                              "<br><b>Degree:</b> ", nodes$degree,
                              "<br><b>Betweenness (norm.):</b> ", fmt(nodes$betweenness),
                              "</div>")
        labOf <- setNames(lab, nodes$id)
        edges$title <- vapply(seq_len(nrow(edges)), \(i) {
          sc <- unlist(edges[i, names(channels), drop = FALSE])
          k <- which(sc > 0)
          paste0("<div style='font-family:sans-serif;font-size:12px'><b>",
                 esc(labOf[[edges$from[i]]]), " &ndash; ", esc(labOf[[edges$to[i]]]), "</b>",
                 "<br>Combined score: ", fmt(edges$score[i]),
                 if (length(k)) { paste0("<br>", channels[k], ": ", fmt(sc[k]), collapse = "") } else { "" },
                 "</div>")
        }, "")
        edges$width <- 0.5 + 5*edges$score # Scores are 0-1 (the local files' 0-1000 are rescaled on reading)
        #
        vnodes <- data.frame(id = nodes$id, label = lab, title = nodes$title, size = sz,
                             color.background = col, color.highlight.background = col,
                             color.hover.background = col, color.border = "#333333",
                             color.highlight.border = "#000000", color.hover.border = "#000000",
                             stringsAsFactors = FALSE)
        vedges <- edges[, c("from", "to", "score", "similarity", "width", "title")]
        #
        # --- Widget
        w <- visNetwork::visNetwork(vnodes, vedges, main = title, width = "100%", height = "850px") |>
          visNetwork::visIgraphLayout(layout = "layout_with_fr", randomSeed = 1L) |>
          visNetwork::visNodes(shape = "dot", borderWidth = 1, font = list(size = 14)) |>
          visNetwork::visEdges(smooth = FALSE,
                               color = list(color = "#999999", opacity = 0.6,
                                            highlight = "#000000", hover = "#000000")) |>
          visNetwork::visOptions(highlightNearest = list(enabled = TRUE, degree = 1L, hover = FALSE),
                                 nodesIdSelection = list(enabled = TRUE, useLabels = TRUE)) |>
          visNetwork::visInteraction(hover = TRUE, tooltipDelay = 100L, hideEdgesOnDrag = n > 300L)
        #
        # --- Colour legend (visNetwork has no native continuous legend)
        legend <- htmltools::tags$div(
          style = "font-family:sans-serif;font-size:12px;margin:4px 0;width:220px;",
          htmltools::tags$b("logFC"),
          htmltools::tags$div(style = paste0("height:12px;background:linear-gradient(to right,",
                                             "#FF0000,#999999,#00FF00);border:1px solid #333;")),
          htmltools::tags$div(style = "display:flex;justify-content:space-between;",
                              htmltools::tags$span(round(-rg, 2)), htmltools::tags$span(0),
                              htmltools::tags$span(round(rg, 2))),
          htmltools::tags$div("Node size ~ average log10 abundance"))
        w <- htmlwidgets::prependContent(w, legend)
        return(list(widget = w, graph = g, nodes = nodes, edges = edges))
      }
      #
      # Save as HTML; self-contained needs pandoc, so fall back to a file + _files folder without it
      saveNetHTML <- \(w, path, title) {
        ok <- try(htmlwidgets::saveWidget(w, path, selfcontained = TRUE, title = title), silent = TRUE)
        if (inherits(ok, "try-error")) {
          try(htmlwidgets::saveWidget(w, path, selfcontained = FALSE, title = title), silent = TRUE)
        }
        invisible(file.exists(path))
      }
      #
      wL <- which(vapply(GraphTypes, \(grphType) { length(intNets[[grphType]]) }, 1L) > 0L)
      if (length(wL)) {
        cat("Creating interactive STRINGdb network widgets...\n")
        STRINGnetworks <- setNames(lapply(GraphTypes, \(grphType) { #grphType <- GraphTypes[1L]
          cat(" ->", grphType, "\n")
          nets <- intNets[[grphType]]
          setNames(lapply(names(nets), \(Nm) { #Nm <- names(nets)[1L]
            cat("   -", Nm, "\n")
            res <- try(stringNetWidget(nets[[Nm]]$Network, nets[[Nm]]$Mapping, db, PG,
                                       title = paste0(grphType, " interactions - ", Nm)), silent = TRUE)
            if (inherits(res, "try-error") || is.null(res)) {
              warning(" stringNetWidget ---> Network '", Nm, "' (", grphType, ") failed: ", as.character(res), call. = FALSE)
              return(NULL)
            }
            saveNetHTML(res$widget, paste0(wd, "/STRINGdb/", grphType, "/", Nm, ".html"), Nm)
            return(res)
          }), names(nets))
        }), GraphTypes)
        saveFun(STRINGnetworks, backupFls["STRINGdb"])
      }
    }
  }
}
