#### Heatmaps with clustering at samples and protein groups level, highlighting proteins of interest
#
#
# Note on plotly:
# ---------------
# In some versions of this script, the plotly plots it creates were not properly re-loaded after saving on disk as rds by the data exploration app.
# This seemed to be a problem of lazy evaluation of formulas.
# To avoid the issue, do not use the "~column" formula notation but instead the "data$column" notation when mapping variables to columns in the data of each trace.
#
if ((!exists("plotLeatMaps")) || (!inherits(plotLeatMaps, "list"))) { plotLeatMaps <- list() }
if ((!exists("heatMaps")) || (!inherits(heatMaps, "list"))) { heatMaps <- list() }
if (!exists("clustDat")) {
  if (file.exists(backupFls["HeatMaps_data"])) {
    loadFun(backupFls["HeatMaps_data"])
  } else {
    Src <- paste0(libPath, "/extdata/Sources/cluster_Heatmap_PrepTop.R")
    #rstudioapi::documentOpen(Src)
    source(Src)
  }
}
if (clustHtMp) {
  datNm <- base::intersect(c("ComBat",
                             "Filtered", # only for PG - because of limpa
                             "Original"),
                           names(clustDat[[dataType]]))[1L]
  #
  myClustData <- clustDat[[dataType]][[datNm]]
  myClustDataImp <- clustDat[[dataType]]$Positions_imputed
  w1 <- which(myClustDataImp == 1L, arr.ind = TRUE)
  w2 <- which(is.na(myClustDataImp), arr.ind = TRUE)
  if (nrow(w1)) { # Imputed values
    myClustData[w1] <- clustDat[[dataType]]$Imputed[w1]
  }
  if (nrow(w2)) { # Values from limpa which are not based on any observations
    myClustData[w2] <- clustDat[[dataType]]$Original[w2]
  }
  normTypes <- c("Norm. by row", "None", "Z-scored")
  if (clustMode == "standard") {
    # The order matters: the first is used to generate the PG-level cluster displayed on both heatmaps!
    clustDir <- paste0(wd, "/Clustering")
  }
  useFilt <- grepl("-tests?$", clustMode) || (clustMode %in% c("re-localisation", "SAINTexpress"))
  if (useFilt) {
    stopifnot(dataType == "PG")
    normTypes <- "Z-scored"
    clustRegFilters <- Reg_filters[[clustMode]]$`By condition`
    #
    clustDir <- paste0(wd, "/Reg. analysis/", clustMode, "/Heatmaps")
  }
  mySmpls <- clustMap$Samples
  verbose <- FALSE
  if (!dir.exists(clustDir)) { dir.create(clustDir, recursive = TRUE) }
  if (scrptType == "withReps") {
    I <- list(Global = mySmpls)
    # Cluster groups based on Ratios-, GO enrichment- or Normalisation groups
    # Basically any level where we have specified that we have a group smaller than the whole experiment containing sample groups which may be more
    # closely related to each other than the whole experiment.
    # It may make sense to detect automatically factors such as "Tissue", "Developmental.stage" or "Cell.type" here...
    for (myAggr in c("Ratios.Groups", "GO.enrichment.Ref.Aggr", "Norm.Groups")) {
      if (myAggr %in% colnames(Param)) {
        ClustGrp <- if (gsub(";", "", Param[[myAggr]]) %in% Aggregate.map$Aggregate.Name) {
          Param[[myAggr]]
        } else { "Exp" }
        if ((length(Exp) == 1L) && (nchar(ClustGrp) %% 3L > 0L)) { ClustGrp <- Param_filter(ClustGrp, "Exp") }
        val <- Aggregate.list[[ClustGrp]]
        nms <- unlist(Aggregate.map$Characteristics[Aggregate.map$Aggregate.Name == gsub(";", "", ClustGrp)])
        kol <- if (length(nms) == 1L) { nms } else { ClustGrp }
        ClustGrp <- list(aggregate = ClustGrp,
                         values = val,
                         names = nms,
                         column = kol)
        if (length(ClustGrp$values) > 1L) {
          for (i in ClustGrp$values) {
            iNm <- paste0(ClustGrp$column, " = ", cleanNms(i))
            I[[iNm]] <- mySmpls[clustMap[[ClustGrp$column]] == i]
          }
        }
      }
    }
    Fct <- c("Tis", "Cel", "Dev")
    w <- which(Fct %in% Aggregate.map$Aggregate.Name)
    if (length(w)) {
      Fct <- Fct[w]
      for (fct in Fct) {
        col <- Aggregate.map$Characteristics[[match(fct, Aggregate.map$Aggregate.Name)]]
        val <- unique(clustMap[[col]])
        if (length(val) > 1L) {
          for (i in val) {
            iNm <- paste0(col, " = ", cleanNms(i))
            I[[iNm]] <- mySmpls[clustMap[[col]] == i]
          }
        }
      }
    }
    I <- I[lengths(I) > 1L]
  }
  if (scrptType == "noReps") {
    I <- list(Global = clustMap$Samples)
    if (MakeRatios && (length(unique(clustMap$`Ratios group`)) > 1L)) {
      for (rtGrp in unique(clustMap$`Ratios group`)) {
        tmp <- clustMap$Samples[clustMap$`Ratios group` == rtGrp]
        if (length(tmp) > 1L) {
          I[[as.character(rtGrp)]] <- tmp
        }
      }
    }
  }
  VClustScl <- setNames(1L:MaxVClust, paste0("Cluster", 1L:MaxVClust))
  HClustScl <- setNames(1L:MaxHClust, paste0("Cluster", 1L:MaxHClust))
  VClustScl <- setNames(rainbow(MaxVClust), VClustScl)
  HClustScl <- setNames(rainbow(MaxHClust), HClustScl)
  #
  # Different options for which proteins to use for vertical clustering (samples level)
  VClustUse <- "All" # Use all
  # VClustUse <- 500 # Max number of proteins to use (starting from ones with highest CV)
  # VClustUse <- 25% # Percentage of proteins to use (starting from ones with highest CV)
  # VClustUse <- "DEP" # Use only Differentially Expressed Proteins (from Reg_filters)
  VClustUse <- toupper(VClustUse)
  if (("Compartment marker" %in% colnames(PG)) && sum(PG$"Compartment marker" != "")) {
    uMark <- unique(SubCellMark)
    markColors <- setNames(turbo(length(uMark)), uMark)
  }
  #vapply(clustMap$Samples, \(x) { sum(is.na(myClustData[[x]])) }, 1L)
  h_clustLst <- v_clustLst <- list()
  for (i in names(I)) { #i <- names(I)[1L] #i <- names(I)[2L]
    topData <- myClustData
    nm <- paste0("Clust. heatmap - ", i)
    smpls <- I[[i]]
    smplsMtch <- match(smpls, mySmpls)
    xMp <- clustMap[smplsMtch,]
    cat(paste0("Creating ", c("", paste0(i, " "))[(i == "Global")+1L], "heatmap",
               c(paste0(" for ", i), "")[(i == "Global")+1L], ".\n"))
    for (normType in normTypes) { #normType <- normTypes[1L] #normType <- normTypes[2L] #normType <- normTypes[3L]
      clustNm <- paste0(i, " - ", normType)
      if (length(normTypes) > 1L) {
        cat(" -", normType, "\n")
      }
      normTypeInsrt <- paste0(" (", normTypes, ")")
      normTypeInsrt[match("None", normTypes)] <- ""
      normTypeInsrt <- normTypeInsrt[match(normType, normTypes)]
      tempDat <- as.data.frame(topData[, smpls, drop = FALSE])
      #
      if (useFilt) {
        # In that case we plot only differentially expressed proteins.
        # Only used for withReps for the time being.
        # We will keep it simple, making one filter only and use any protein which is significant in any test.
        preFilt <- PG$Label[sort(unique(unlist(lapply(names(clustRegFilters), \(nm) {
          clustRegFilters[[nm]]$Filter
        }))))]
        w <- which(rownames(tempDat) %in% preFilt)
        tempDat <- tempDat[w, , drop = FALSE]
      }
      # Filter to include only rows for which we have at least one valid value
      wAG <- which(rownames(tempDat) %in% clustFilt[[dataType]])
      if (length(wAG) > 3L) {
        #
        #
        tempDat <- tempDat[wAG,]
        #
        #
        if (normType %in% c("Norm. by row", "Z-scored")) { rwMns <- rowMeans(tempDat, na.rm = TRUE) }
        if (normType == "Norm. by row") {
          tempDat <- sweep(tempDat, 1L, rwMns, "-")
        }
        if (normType == "Z-scored") {
          SDs <- apply(tempDat, 1L, \(x) { sd(x[is.finite(x)]) })
          tempDat <- sweep(sweep(tempDat, 1L, rwMns, "-"), 1L, SDs, "/")
        }
        w <- which(apply(tempDat, 1L, \(x) { sum(is.finite(x)) }) > 0L)
        tempDat <- tempDat[w,] # ... as an extra safety...
        temp2 <- as.matrix(tempDat)
        temp3 <- temp2 <- temp2 + runif(length(temp2), min = 0, max = 1e-10) # Small error added to avoid duplicate rows where this breaks
        # Data is now normalized and either imputed or filtered, so ready for clustering
        # 1/ At samples level
        # We perform hierarchical clustering in all cases, because we want to see the dendrogram.
        # But the clusters displayed using colours may be generated using either k-means or hierarchical clustering (default).
        temp2 <- t(temp2)
        tst2 <- apply(temp2, 2L, \(x) {
          x <- x[is.finite(x)]
          sd(x)/mean(x)
        })
        temp2 <- temp2[, order(tst2, decreasing = TRUE)]
        if (VClustUse != "ALL") {
          if (!is.na(suppressWarnings(as.integer(round(as.numeric(VClustUse)))))) {
            VClustUse <- as.integer(round(as.numeric(VClustUse)))
            if (VClustUse > 0L) { temp2 <- temp2[, 1L:VClustUse] }
          }
          if (grepl("^[0-9]+\\.?[0-9]*%$", VClustUse)) {
            VClustUse <- as.numeric(gsub("%$", "", VClustUse))/100
            if (VClustUse > 0) { temp2 <- temp2[, 1L:max(c(1, round(ncol(temp2)*VClustUse)))] }
          }
          if (VClustUse == "DEP") {
            PGflt <- sapply(names(Reg_filters), \(x) { #x <- names(Reg_filters)[1L]
              x <- Reg_filters[[x]]$"By condition"
              sapply(names(x), \(y) { x[[y]]$Filter })
            })
            PGflt <- unique(unlist(PGflt))
            temp2 <- temp2[, which(colnames(temp2) %in% PG$Label[PGflt])]
          }
        }
        v_clust <- hclust(dist(temp2))
        v_clustLst[[clustNm]] <- v_clust
        # Estimate ideal number of clusters... but ignore it!
        # In fact we know the number of sample groups, so would like to see 1 cluster per group.
        # How well groups and clusters overlap would tell us how well the clustering works, i.e. how different clusters are.
        #
        # Here we use kmeans, but findings apply to any method
        #cat("Estimating optimal number of samples-level clusters...\n")
        vnm <- paste0("Samples-level clusters number analysis - ", i)
        hnm <- paste0("Protein groups-level clusters number analysis - ", i)
        if (scrptType == "withReps") {
          Gr <- xMp[[VPAL$column]] # Here we have replicates and group at samples group level
          Gr <- setNames(match(Gr, unique(Gr)), Gr)
          NVClust[[clustNm]] <- NGr <- length(unique(Gr))
        }
        if (scrptType == "noReps") {
          # Here we do not have replicates and group at comparison group level
          Gr <- xMp$`Ratios group`
          Gr <- setNames(match(Gr, unique(Gr)), Gr)
          NVClust[[clustNm]] <- NGr <- max(c(1L, length(mySmpls)-1L))
        }
        if (nrow(temp2) > 3L) {
          tst <- cluster::clusGap(temp2, stats::kmeans, max(c(2L, min(c(nrow(temp2)-1L, NGr-1L)))))
          tst2 <- as.data.frame(tst$Tab)  
          yHigh <- max(tst2$gap)
          yLow <- min(tst2$gap)
          yScl <- yHigh-yLow
          tst2 <- sapply(1L:NGr, \(x) { tst2$gap[x] >= tst2$gap[x+1L] - tst2$SE.sim[x+1L] })
          tst2 <- which(tst2)
          # I like to do one more, often these methods feel too conservative
          #if (length(tst2)) { NVClust[[clustNm]] <- tst2[1L]+1 } # Not used for now: we use NGr instead
          if (verbose) {
            vplot <- factoextra::fviz_gap_stat(tst)
            tstLy <- capture.output(print(vplot$layers))
            g1 <- grep("geom_vline", tstLy)
            g2 <- grep("\\[\\[[0-9]+\\]\\]", tstLy)
            if (length(g2)) {
              g2 <- as.numeric(gsub("\\[|\\]", "", tstLy[max(g2[g2 < g1])]))
              vplot$layers[[g2]] <- NULL
            }
            vplot <- vplot +
              ggplot2::geom_vline(xintercept = tst2[1L]+1L, colour = "red", linetype = "dashed") +
              ggplot2::geom_vline(xintercept = NGr, colour = "orange", linetype = "dashed") +
              ggplot2::geom_text(label = "opt. N. of sample clust.", x = tst2[1L]+1-0.2, y = yLow+yScl*0.1,
                                 colour = "red", angle = 90, hjust = 1) +
              ggplot2::geom_text(label = "N. of sample groups", x = NGr+0.2, y = yLow+yScl*0.1,
                                 colour = "orange", angle = 90, hjust = 1) +
              ggplot2::theme_bw() + ggplot2::ggtitle(vnm)
            #poplot(vplot)
            suppressMessages({
              ggplot2::ggsave(paste0(clustDir, "/", vnm, normTypeInsrt, ".svg"), vplot, dpi = 150L)
            })
          }
          NVClust[[clustNm]] <- max(min(c(floor(ncol(temp2)/2), c(NGr, 2L))))
        }
        # 2/ At protein groups level
        # As above, we always draw a dendrogram, but colours will be defined by the clustering approach.
        h_clust <- hclust(dist(temp3)) # This is what we will draw, independent of normalisation type
        h_clustLst[[clustNm]] <- h_clust
        if (normType != "None") { #... but we will use cluster colors from "Norm. by row" for "None"
          #NHClust[[clustNm]] <- MaxHClust
          #NHClust[[i]] <- MaxHClust
          Straps <- 10L
          # Here we really want to optimize the number of clusters
          # Apply the same method for optimization for any clustering method
          # Number of cluster should not depend on method
          source(parSrc)
          parallel::clusterExport(parClust, list("temp3", "Straps"), envir = environment())
          HClust_rg <- 2L:MaxHClust
          tst <- setNames(parallel::parLapply(parClust, HClust_rg, \(kl) { #kl <- 2L
            try(stats::kmeans(temp3, kl, nstart = Straps)$tot.withinss, silent = TRUE)
          }), HClust_rg)
          tst <- tst[vapply(tst, \(x) { !inherits(x, "try-error") }, TRUE)]
          tst <- setNames(as.numeric(tst)/stats::kmeans(temp3, 1L, nstart = 1L)$tot.withinss, names(tst))
          yScl2 <- max(tst)
          tst2 <- data.frame("Number of clusters k" = as.integer(names(tst)),
                             "[tot WSS (k)]/[tot WSS (1)]" = tst,
                             check.names = FALSE)
          tst <- parallel::parLapply(parClust, HClust_rg, \(kl) {
            try(stats::kmeans(temp3, kl, nstart = Straps)$tot.withinss, silent = TRUE)
          })
          w <- which(vapply(tst, \(x) { !inherits(x, "try-error") }, TRUE))
          tst <- vapply(tst[w], \(x) { x }, 1)
          tst <- tst/stats::kmeans(temp3, 1L, nstart = 1L)$tot.withinss
          yScl2 <- max(tst)
          tst2 <- data.frame("Number of clusters k" = HClust_rg[w],
                             "[tot WSS (k)]/[tot WSS (1)]" = tst,
                             check.names = FALSE)
          # For the elbow detection method, we need to normalize to a 1x1 graph which we can rotate by 45 degrees
          tst2$X1 <- tst2$`Number of clusters k`/MaxHClust # divide by max theoretical number of clusters 
          tst2$Y1 <- tst2$"[tot WSS (k)]/[tot WSS (1)]" # Here no need to normalize, this is a ratio
          Angle <- -pi/4
          meanX <- mean(tst2$X1)
          meanY <- mean(tst2$Y1)
          tst2$X2 <- tst2$X1 - meanX
          tst2$Y2 <- tst2$Y1 - meanY
          tst2$X2 <- tst2$X2*cos(Angle)+tst2$Y2*sin(Angle)
          tst2$Y2 <- -tst2$X2*sin(Angle)+tst2$Y2*cos(Angle)
          tst2$X2 <- tst2$X2 - mean(tst2$X2) + meanX
          tst2$Y2 <- tst2$Y2 - mean(tst2$Y2) + meanY
          w <- rev(which(tst2$Y2 == min(tst2$Y2)))[1L] # Again, prefer more rather than fewer clusters
          #NHClust[[clustNm]] <- max(c(2, tst2$`Number of clusters k`[w] + 1L), na.rm = TRUE)
          NHClust[[i]] <- max(c(2L, tst2$`Number of clusters k`[w] + 1L), na.rm = TRUE)
          tst2$Size <- 1L
          tst2$Size[w] <- 2L
          xMin <- min(c(tst2$X1, tst2$X2))
          xMax <- max(c(tst2$X1, tst2$X2))
          xScl <- xMax-xMin
          yMin <- min(c(tst2$Y1, tst2$Y2))
          yMax <- max(c(tst2$Y1, tst2$Y2))
          yScl <- yMax-yMin
          if (verbose) {
            hplot <- ggplot2::ggplot(tst2) +
              ggplot2::geom_segment(x = tst2$X2[w], y = tst2$Y2[w],
                                    xend = tst2$X1[w], yend = tst2$Y1[w], color = "grey", linetype = "dotted") +
              ggplot2::geom_point(ggplot2::aes(x = X1, y = Y1, size = Size), color = "blue") +
              ggplot2::geom_point(ggplot2::aes(x = X2, y = Y2, size = Size), color = "red") +
              ggplot2::geom_text(x = xScl*0.98+xMin, y = yMin+yScl*0.98, color = "blue",
                                 label = "ratio of tot. WSS", hjust = 1) +
              ggplot2::geom_text(x = xScl*0.98+xMin, y = yMin+yScl*0.962, color = "red",
                                 label = "ratio of tot. WSS, -pi/4 rotation", hjust = 1) +
              ggplot2::geom_hline(yintercept = tst2$Y2[w], color = "red", linetype = "dashed") +
              ggplot2::geom_vline(xintercept = tst2$X1[w], color = "deepskyblue", linetype = "dashed") +
              ggplot2::geom_text(x = xMin+0.01*xScl, y = tst2$Y2[w]+0.02*yScl, color = "red",
                                 label = "Elbow", hjust = 0) +
              ggplot2::geom_text(x = tst2$X1[w]-0.02*xScl, y = yScl*0.9, angle = 90, color = "deepskyblue",
                                 label = paste0("Optimal = ", tst2$`Number of clusters k`[w], " clusters"), hjust = 1) +
              ggplot2::ggtitle(hnm) + ggplot2::scale_size_identity() + ggplot2::theme_bw() +
              ggplot2::theme(legend.position = "none") +
              ggplot2::ylab("Normalised total Within-clusters vs Total Sum of Squares")
            #poplot(hplot)
            suppressMessages({
              ggplot2::ggsave(paste0(clustDir, "/", hnm, normTypeInsrt, ".svg"), hplot, dpi = 150L)
            })
          }
        }
        # Apply cutoffs
        if (KlustMeth == 1L) {
          #HClusters[[clustNm]] <- stats::kmeans(temp3, NHClust[[clustNm]], 100)$cluster
          if (normType != "None") { # If normType == "None", we inherit this from "Norm. by row"
            clsTst <- try({ HClusters[[i]] <- stats::kmeans(temp3, NHClust[[i]], 100L)$cluster }, silent = TRUE)
            while (inherits(clsTst, "try-error") && (NHClust[[i]] > 2L)) {
              NHClust[[i]] <- NHClust[[i]] - 1L
              clsTst <- try({ HClusters[[i]] <- stats::kmeans(temp3, NHClust[[i]], 100L)$cluster }, silent = TRUE)
            }
          }
          VClusters[[clustNm]] <- stats::kmeans(t(temp3), NVClust[[clustNm]], 100L)$cluster
        }
        if (KlustMeth == 2L) {
          #HClusters[[clustNm]] <- stats::cutree(h_clust, NHClust[[clustNm]])
          if (normType != "None") { # If normType == "None", we inherit this from "Norm. by row"
            clsTst <- try({ HClusters[[i]] <- stats::cutree(h_clust, NHClust[[i]]) }, silent = TRUE)
            while (inherits(clsTst, "try-error") && (NHClust[[i]] > 2L)) {
              NHClust[[i]] <- NHClust[[i]] - 1L
              clsTst <- try({ HClusters[[i]] <- stats::cutree(h_clust, NHClust[[i]]) }, silent = TRUE)
            }
          }
          VClusters[[clustNm]] <- stats::cutree(v_clust, NVClust[[clustNm]])
        }
        KlKol <- paste0(KlustRoot, i)
        if ((clustMode == "standard") && (normType == "Norm. by row")) {
          # We use clusters only from normalised by row,
          # because we want to see the effect of relative expression
          KlustKols <- base::union(KlustKols, KlKol)
          #PG[[KlKol]] <- HClusters[[clustNm]][match(PG$Label, names(HClusters[[clustNm]]))]
          PG[[KlKol]] <- HClusters[[i]][match(PG$Label, names(HClusters[[i]]))]
        }
        #
        #
        # Re-introduce missing values
        whImput <- myClustDataImp[match(rownames(tempDat), rownames(myClustDataImp)),
                                  colnames(tempDat)]
        whImput1 <- which(whImput == 1L, arr.ind = TRUE)
        whImput2 <- which(is.na(whImput), arr.ind = TRUE)
        if (nrow(whImput1)) {
          tempDat[whImput1] <- NA_real_
        }
        if (nrow(whImput2)) {
          tempDat[whImput2] <- NA_real_
        }
        #
        #
        Width <- nrow(tempDat)
        Height <- length(smpls)
        # Get dendrograms
        # Modify dendrograms
        # since we already checkes for number of rows.
        # - Vertical
        v_ddata <- hclust_to_seg(v_clust)
        v_labs <- v_ddata$labels
        v_labs$Cluster <- as.factor(VClusters[[clustNm]][match(v_labs$label, names(VClusters[[clustNm]]))])
        v_Seg <- v_ddata$segments
        # - Horizontal
        h_ddata <- hclust_to_seg(h_clust)
        h_labs <- h_ddata$labels
        #h_labs$Cluster <- as.factor(HClusters[[clustNm]][match(h_labs$label, names(HClusters[[clustNm]]))])
        h_labs$Cluster <- as.factor(HClusters[[i]][match(h_labs$label, names(HClusters[[i]]))])
        h_Seg <- h_ddata$segments
        # Rotate samples-level dendrogram: x -> y, y -> x
        v_labs$y <- v_labs$x
        v_labs$x <- -0.3
        x <- v_Seg$x
        y <- v_Seg$y
        v_Seg$y <- x
        v_Seg$x <- -y
        xend <- v_Seg$xend
        yend <- v_Seg$yend
        v_Seg$yend <- xend
        v_Seg$xend <- -yend
        # Re-scale
        # - Vertical dendrogram
        v_labs_wdth <- Width*0.2 # if heatmap is 100 units then reserve 20 units for labels
        v_dendr_wdth <- Width*0.05 # if heatmap is 100 units then reserve 5 units for labels
        xMn <- min(c(v_Seg$x, v_Seg$xend))
        xMx <- max(c(v_Seg$x, v_Seg$xend))  #Should be 0
        xWdth <- xMx - xMn
        v_Seg$x <- v_Seg$x*v_dendr_wdth/xWdth - v_labs_wdth*1.05
        v_Seg$xend <- v_Seg$xend*v_dendr_wdth/xWdth - v_labs_wdth*1.05
        # - Horizontal dendrogram
        hnch <- Height*0.07*max(nchar(h_labs$label))/800
        ymn <- min(c(h_Seg$y, h_Seg$yend))
        ymx <- max(c(h_Seg$y, h_Seg$yend))
        h_Seg$y <- Height + hnch + 1.5 + (h_Seg$y - ymn)*Height*0.07/ymx
        h_Seg$yend <- Height + hnch + 1.5 + (h_Seg$yend - ymn)*Height*0.07/ymx
        h_Seg$x <- h_Seg$x - 0.5
        h_Seg$xend <- h_Seg$xend - 0.5
        # Order labels by order of appearance
        h_labs <- h_labs[order(h_labs$x, decreasing = FALSE),]
        v_labs <- v_labs[order(v_labs$y, decreasing = FALSE),]
        # Re-order our matrix based on extracted dendrogram labels
        tempDat <- tempDat[, match(v_labs$label, colnames(tempDat))]
        tempDat <- tempDat[match(h_labs$label, rownames(tempDat)),]
        #
        MaxChar <- 13L
        h_labs$label2 <- gsub("^[^ ]+ - ", "", h_labs$label)
        w <- which(nchar(h_labs$label2) > MaxChar)
        h_labs$label2[w] <- paste0(substr(h_labs$label2[w], 1L, MaxChar-3L), "...")
        # Create heatmap
        tempDat$Rowname <- row.names(tempDat)
        temp2 <- dfMelt(tempDat, c("Label", "Sample", "value"), "Rowname")
        temp2$Label <- as.character(temp2$Label)
        temp2$Sample <- as.character(temp2$Sample)
        temp2$"Leading protein IDs" <- PG$"Leading protein IDs"[match(temp2$Label, PG$Label)]
        temp2$Xmax <- match(temp2$Label, h_labs$label) # Explicitly should be the case now!
        temp2$Ymax <- v_labs$y[match(temp2$Sample, v_labs$label)] # Also explicit!
        temp2$Xmin <- temp2$Xmax-1
        temp2$Ymin <- temp2$Ymax-1
        temp2$label2 <- h_labs$label2[temp2$Xmax]
        w1 <- which(temp2$Colour == "green")
        w2 <- which((temp2$Ymin == max(temp2$Ymin))&(temp2$Colour == "green"))
        # Color and fill scales
        wV <- round(c(1L:NVClust[[clustNm]])*MaxVClust/NVClust[[clustNm]])
        #wH <- round(c(1L:NHClust[[clustNm]])*MaxHClust/NHClust[[clustNm]])
        wH <- round(c(1L:NHClust[[i]])*MaxHClust/NHClust[[i]])
        vClScl <- setNames(VClustScl[wV], seq_along(wV))
        hClScl <- setNames(HClustScl[wH], seq_along(wH))
        VcolScale <- ggplot2::scale_color_manual(name = "Samples cluster", values = vClScl)
        VfillScale <- ggplot2::scale_fill_manual(name = "Samples cluster", values = vClScl)
        HcolScale <- ggplot2::scale_color_manual(name = "Protein groups cluster", values = hClScl)
        HfillScale <- ggplot2::scale_fill_manual(name = "Protein groups cluster", values = hClScl)
        # Create heatmap plot
        Ylim <- c(-10, max(c(max(h_Seg$y) + Height*0.6), 20))
        #
        prot.list.marks <- FALSE
        if (prot.list.Cond) {
          w0 <- which(temp2$Ymin == 0)
          g <- grsep2(prot.list, temp2$"Leading protein IDs"[w0])
          #tst <- unlist(strsplit(temp2$"Leading protein IDs"[w0], ";"))[1L]
          #g <- grsep2(tst, temp2$"Leading protein IDs"[w0])
          if (length(g)) {
            prot.list.marks <- TRUE
            Ylim[1L] <- -20
            temp2c <- temp2[w0[g], , drop = FALSE]
          }
        }
        # Main data
        temp2a <- temp2[, c("Xmin", "Ymin", "value", "Label", "Sample")]
        # Colour scale
        sclRng <- 0L:20L
        sclWdth <- Width*0.1/20
        temp2b <- data.frame(i = sclRng,
                             Xmin = -rev(sclRng)*sclWdth - 1 - Width*0.05,
                             Ymin = Ylim[2L]*0.8)
        Mn <- min(temp2a$value, na.rm = TRUE)
        Mx <- max(temp2a$value, na.rm = TRUE)
        temp2b$value <- Mn + temp2b$i*(Mx-Mn)/max(temp2b$i)
        temp2b$Label <- temp2b$Sample <- NA_character_
        w2a <- 1L:nrow(temp2a)
        w2b <- 1L:nrow(temp2b) + max(w2a)
        temp2b$i <- NULL
        temp2a <- rbind(temp2a, temp2b)
        #
        # Annotations
        xCntr <- Width*0.6
        yPadUp <- round(rev((1L:49L + 0.3)*4/49.3), 2L)
        #ind <- Height
        ind <- Width # Counter-intuitive... but this padding is to fit labels, whose cex and hence length is Width-dependent
        if (ind > 50L) { ind <- 50L }
        yPadUp <- yPadUp[ind-1L]
        h_SegMx <- max(c(h_Seg$y, h_Seg$yend))
        lftSpace <- 1.1*(v_labs_wdth + v_dendr_wdth)
        GrLab <- data.frame(label = c(nm,
                                      normType,
                                      "Protein groups",
                                      "Sample",
                                      "Min",
                                      "Max"),
                            x = c(rep(xCntr, 3L),
                                  -lftSpace*1.25,
                                  min(temp2b$Xmin),
                                  max(temp2b$Xmin)+sclWdth),
                            y = c(h_SegMx + yPadUp + c(4.5, 3.5, 2.5)*Height/10,
                                  Height*0.5,
                                  rep(temp2b$Ymin[1L]-Height*0.05, 2L)),
                            angle = c(0, 0, 0, 90, 0, 0),
                            size = c(3, 2.5, 2, 2.5, 2, 2),
                            fontface = c("bold", "italic", "plain", "plain", "plain", "plain"))
        # Samples-level: how well do clusters fit expectations
        smplsClust <- v_labs[, c("label", "Cluster")]
        if (scrptType == "withReps") {
          smplsClust$Group <- as.factor(xMp[match(smplsClust$label, xMp$Samples), VPAL$column])
        }
        if (scrptType == "noReps") {
          smplsClust$Group <- if (MakeRatios) {
            as.factor(xMp$`Ratios group`[match(smplsClust$label, xMp$Samples)])
          } else {
            factor(smplsClust$label, levels = smplsClust$label)
          }
        }
        smplsClust$Cluster <- as.factor(paste0("Cluster", as.character(smplsClust$Cluster)))
        if (length(levels(smplsClust$Cluster)) > 1L) {
          tstSmplClust <- table(smplsClust$Group, smplsClust$Cluster)
          ClustChiSqTst <- suppressWarnings(chisq.test(tstSmplClust))
          GrLab <- rbind(GrLab,
                         data.frame(label = paste0("Chi-squared contingency test P-value: ", round(ClustChiSqTst$p.value, 5)),
                                    x = - lftSpace*1.15,
                                    y = Height*0.5,
                                    angle = 90,
                                    size = 3L,
                                    fontface = "italic"))
        }
        #
        Xlim <- c(min(GrLab$x)-Width*0.01,
                  Width*1.01)
        Ylim[1L] <- min(c(Ylim[1L], min(temp2a$Ymin)))
        Ylim[2L] <- max(c(Ylim[2L], max(c(GrLab$y, temp2b$Ymin+1))))
        xCntr <- mean(Xlim)
        yCntr <- mean(Ylim)
        xScale <- Xlim[2L]-Xlim[1L]
        yScale <- Ylim[2L]-Ylim[1L]
        #
        # Create heatmap
        heatmap.plot <- ggplot2::ggplot(temp2a[w2a,]) +
          ggplot2::geom_rect(ggplot2::aes(xmin = Xmin, xmax = Xmin+1, ymin = Ymin, ymax = Ymin+1,
                                          fill = value, text = Label)) +
          ggplot2::geom_rect(data = temp2a[w2b,],
                             ggplot2::aes(xmin = Xmin, xmax = Xmin+sclWdth, ymin = Ymin, ymax = Ymin+Height*0.05,
                                          fill = value)) +
          ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(), 
                         axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(), 
                         panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
                         plot.margin = ggplot2::margin(0, 0, 0, 0, "cm"),
                         legend.position = "none") +
          #ggplot2::scale_fill_gradient2(low = "darkblue", mid = "lightgrey", high = "darkred") +
          viridis::scale_fill_viridis(option = "D") +
          ggplot2::xlab(NULL) + ggplot2::ylab(NULL) +
          ggplot2::xlim(Xlim[1L], Xlim[2L]) + ggplot2::ylim(Ylim[1L], Ylim[2L])
        #poplot(heatmap.plot, 12L, 22L)
        # heatmap.plot <- heatmap.plot + 
        #   ggplot2::geom_text(data = temp2a[temp2a$Xmin == min(temp2$Xmin),],
        #                      ggplot2::aes(x = Xmin, y = Ymin, label = Sample))
        # Title, axis labels, colour scale annotations
        #
        # Add labels and dendrograms:
        # - Title, scale, chi-squared test
        heatmap.plot <- heatmap.plot +
          ggnewscale::new_scale("size") + ggplot2::scale_size_identity() +
          ggplot2::geom_text(data = GrLab,
                             ggplot2::aes(label = label, x = x, y = y, angle = angle,
                                          size = size, fontface = fontface),
                             color = "black", hjust = 0.5)
        #poplot(heatmap.plot, 12L, 22L)
        # - Clusters
        clustDF <- h_labs[, c("x", "Cluster", "label")]
        #w <- which(!temp2a$Label[w2a] %in% clustDF$label)
        heatmap.plot <- heatmap.plot +
          ggnewscale::new_scale_fill() + HfillScale +
          ggplot2::geom_rect(data = clustDF, ymin = -0.75, ymax = -0.25,
                             ggplot2::aes(xmin = x-1, xmax = x, fill = Cluster, text = Cluster))
        #
        #poplot(heatmap.plot, 12L, 22L)
        # - Horizontal dendrogram and protein names
        heatmap.plot <- heatmap.plot +
          ggplot2::geom_segment(data = h_Seg, linewidth = 0.25,
                                ggplot2::aes(x = x, y = y+yPadUp, xend = xend, yend = yend+yPadUp)) +
          ggplot2::geom_text(data = h_labs,
                             ggplot2::aes(x = x-0.5, label = label2, colour = Cluster),
                             y = Height+0.05, angle = 90, cex = sqrt(yPadUp)*1.5, hjust = 0, vjust = 0)
        if (nrow(h_labs) < 250L) {
          h_labs$label3 <- gsub(" - .*", "", h_labs$label)
          heatmap.plot <- heatmap.plot +
            ggplot2::geom_text(data = h_labs,
                               ggplot2::aes(x = x-0.3, label = label3, colour = Cluster),
                               y = Height+0.05, angle = 90, cex = sqrt(yPadUp)*0.9, hjust = 0, vjust = 0)
        }
        # - Vertical dendrogram and sample names
        heatmap.plot <- heatmap.plot +
          ggnewscale::new_scale_color() + VcolScale +
          ggplot2::geom_segment(data = v_Seg, linewidth = 0.25,
                                ggplot2::aes(x = x, y = y - 0.5, xend = xend, yend = yend - 0.5)) +
          ggplot2::geom_text(data = v_labs,
                             ggplot2::aes(y = y - 0.5, label = label, colour = Cluster),
                             x = -xScale/250, hjust = 1, vjust = 0.5, cex = 2.2)
        # - Proteins of interest
        if (prot.list.marks) {
          heatmap.plot <- heatmap.plot +
            ggplot2::geom_point(data = temp2c,
                                ggplot2::aes(x = Xmin+0.5), y = -0.5, colour = "red", fill = "red", shape = 17) +
            ggplot2::geom_text(data = temp2c,
                               ggplot2::aes(x = Xmin+0.5, label = label2),
                               y = -1, colour = "red", angle = -60, hjust = 0, cex = 2)
        }
        # - Subcellular markers
        addSCmarks <- FALSE
        if (("Compartment marker" %in% colnames(PG)) && (sum(PG$"Compartment marker" != ""))) {
          requireNamespace("data.table")
          temp2m <- data.table::setDT(temp2[, c("Leading protein IDs", "Ymin", "Xmin")])
          temp2m <- temp2m[,
                           .(Xmin = min(Xmin, na.rm = TRUE),
                             Ymin = min(Ymin, na.rm = TRUE)),
                           by = .(`Leading protein IDs` = `Leading protein IDs`)]
          temp2m <- as.data.frame(temp2m)
          m <- match(temp2m$`Leading protein IDs`, PG$`Leading protein IDs`)
          temp2m$Label <- PG$Label[m]
          temp2m$"Compartment marker" <- PG$"Compartment marker"[m]
          temp2m <- temp2m[temp2m$`Compartment marker` != "",]
          addSCmarks <- nrow(temp2m)
          if (addSCmarks) {
            heatmap.plot <- heatmap.plot +
              ggnewscale::new_scale_fill() +
              #viridis::scale_fill_viridis("turbo", discrete = TRUE) +
              ggplot2::scale_color_manual(values = markColors) +
              ggplot2::geom_rect(data = temp2m,
                                 ggplot2::aes(xmin = Xmin, xmax = Xmin+1, fill = `Compartment marker`),
                                 ymin = -1.7, ymax = -1.3)
          }
        }
        #poplot(heatmap.plot, 12L, 22L)
        #
        # Export evaluated version for later parallel saving
        evalPlot <- plotEval(heatmap.plot)
        heatMaps[[paste0(i, " - ", normType, ".jpeg")]] <- list(Plot = evalPlot,
                                                                Ttl = paste0(clustDir, "/", nm, normTypeInsrt, ".jpeg"),
                                                                Width = 18L,
                                                                Height = 9L,
                                                                Units = "in")
        heatMaps[[paste0(i, " - ", normType, ".pdf")]] <- list(Plot = evalPlot,
                                                               Ttl = paste0(clustDir, "/", nm, normTypeInsrt, ".pdf"),
                                                               Width = 18L,
                                                               Height = 9L,
                                                               Units = "in")
        #
        if (clustMode == "standard") {
          # Plotly version
          tempLy <- temp2a[w2a,]
          tempLy$Sample <- factor(tempLy$Sample, levels = smpls)
          ##tempLy$Ymin <- tempLy$Ymin+0.5
          plotleatmap <- plotly::plot_ly(data = data.frame(tempLy), # trick to force inclusion of the data
                                         x = tempLy$Xmin, y = tempLy$Ymin, z = tempLy$value, type = "heatmap",
                                         hovertext = tempLy$Label, hoverinfo = "text")
          # I cannot find a way to remove tick marks!!!!!
          # Vertical dendrogram
          plLyV <- v_Seg
          ##plLyV$x <- -Width*0.2-plLyV$x 
          ##plLyV$xend <- -Width*0.2-plLyV$xend
          plLyV$y <- plLyV$y-1
          plLyV$yend <- plLyV$yend-1
          plotleatmap <- plotly::add_segments(plotleatmap, data = plLyV,
                                              x = plLyV$x, xend = plLyV$xend, y = plLyV$y, yend = plLyV$yend,
                                              inherit = FALSE, color = I("black"),
                                              showlegend = FALSE, hoverinfo = "none")
          # Horizontal dendrogram
          plLyH <- h_Seg
          ##plLyH$x <- plLyH$x-0.5
          ##plLyH$xend <- plLyH$xend-0.5
          plLyH$y <- plLyH$y - hnch - 1.5
          plLyH$yend <- plLyH$yend - hnch - 1.5
          plotleatmap <- plotly::add_segments(plotleatmap, data = plLyH,
                                              x = plLyH$x-0.5, xend = plLyH$xend-0.5, y = plLyH$y, yend = plLyH$yend,
                                              inherit = FALSE, color = I("black"),
                                              showlegend = FALSE, hoverinfo = "none")
          # Sample labels
          v_labs2 <- v_labs
          colnames(v_labs2)[colnames(v_labs2) == "label"] <- "Sample"
          gap <- abs(max(plLyV$x))
          plotleatmap <- plotly::layout(plotleatmap,
                                        shapes = list(list(
                                          type = "rect",
                                          fillcolor = "grey",
                                          line = list(color = "darkgrey"),
                                          opacity = 0.3,
                                          x0 = -gap+0.01,
                                          x1 = -0.51,
                                          xref = "x",
                                          y0 = -0.5,
                                          y1 = max(v_labs2$y)-0.5,
                                          yref = "y"
                                        )))
          if (scrptType == "withReps") {
            allPal <- c("magma", "inferno", "plasma", "rocket", "turbo", "mako", "cividis")
            nPal <- length(allPal)
            m <- match(v_labs2$Sample, clustMap$Samples)
            v_labs2[, RSA$names] <- clustMap[m, RSA$names]
            tst <- vapply(RSA$names, \(x) { length(unique(v_labs2[[x]])) }, 1L) > 1L
            w <- which(tst)
            l <- length(w)+1L
            sq <- seq_len(l)
            fctNms <- data.frame(Factor = c("Sample", RSA$names[w]),
                                 x = - gap + gap*sq/(l+1L))
            for (j in sq) { #j <- 1L #j <- j + 1L
              fct <- fctNms$Factor[j]
              vals <- v_labs2[[fct]]
              fvals <- if (is.factor(vals)) { vals } else { factor(vals, levels = unique(vals)) }
              # choose palette function reliably
              pal_nm <- allPal[((j - 1L) %% nPal) + 1L]
              pal_fun  <- get(pal_nm, mode = "function", envir = asNamespace("viridisLite"))
              lvl_nms <- levels(fvals)
              n_lvls <- length(lvl_nms)
              pal_cols <- pal_fun(n_lvls)    # returns character hex vector
              # Map colors to levels (use levels() to ensure stable mapping)
              col_map <- setNames(pal_cols, lvl_nms)
              # Build per-row color column (character vector of hex colors)
              myCol <- col_map[as.character(fvals)]
              # Attach these as columns to a temporary copy of the data (preserve v_labs2)
              vtmp <- v_labs2
              vtmp$.vals_for_hover <- as.character(fvals)  # hover text as character
              vtmp$.col_for_plot <- myCol                 # hex colors per row
              # Sanity checks (print a small table to debug)
              # print(vtmp[, c("Sample", fct, ".vals_for_hover", ".col_for_plot")])
              plotleatmap <- suppressWarnings(
                plotly::add_markers(plotleatmap,
                                    data = data.frame(vtmp), # trick to force inclusion of the data
                                    x = fctNms$x[j],
                                    y = vtmp$y - 1,
                                    inherit = FALSE,
                                    showlegend = FALSE,
                                    text = vtmp$.vals_for_hover,      # hover text bound to data rows
                                    hoverinfo = "text",
                                    name = fct,
                                    marker = list(color = vtmp$.col_for_plot, # explicit vector aligned to vtmp rows
                                                  size = 10, showscale = FALSE))
              )
            }
            mxY <- max(v_labs2$y)
            plotleatmap <- plotly::layout(plotleatmap,
                                          annotations = lapply(seq_len(nrow(fctNms)), \(j) {
                                            list(x = fctNms$x[j]-0.5,
                                                 y = mxY-0.5,
                                                 text = fctNms$Factor[j],
                                                 textangle = -60,
                                                 showarrow = FALSE,
                                                 xanchor = "left",
                                                 yanchor = "bottom")
                                          }))
          }
          if (scrptType == "noReps") {
            plotleatmap <- plotly::add_trace(plotleatmap,
                                             data = data.frame(v_labs2), # trick to force inclusion of the data
                                             y = v_labs2$y-1, x = -gap/10, text = v_labs2$Sample,
                                             color = I("black"), inherit = FALSE, type = "scatter",
                                             mode = "text", showlegend = FALSE,
                                             textposition = "middle left") # ... which means what I would take to be middle right...
          }
          # Cluster segments
          # uCl <- unique(clustDF$Cluster)
          # segmCol <- setNames(rainbow(length(uCl)), uCl)
          # clustDF$Col <- segmCol[clustDF$Cluster]
          # for (j in seq_len(nrow(clustDF))) {
          #   xs <- c(clustDF$x[j]-1.5, clustDF$x[j]-0.5, clustDF$x[j]-0.5, clustDF$x[j]-1.5, clustDF$x[j]-1.5)
          #   ys <- c(-1.5, -1.5, -1, -1, -1.5)
          #   lbl <- rep(clustDF$Cluster[j], length(xs))
          #   plotleatmap <- plotly::add_trace(plotleatmap, x = xs, y = ys, type = "scatter", mode = "lines",
          #                                    fill = "toself", fillcolor = clustDF$Col[j],
          #                                    line = list(width = 0, color = clustDF$Col[j]),
          #                                    text = clustDF$Cluster[j],
          #                                    hovertemplate = paste0(clustDF$Cluster[j], "<extra></extra>"),
          #                                    hoverinfo = "skip", hovertext = clustDF$Cluster[j],
          #                                    showlegend = FALSE, inherit = FALSE)
          # }
          plotleatmap <- plotly::add_trace(plotleatmap,
                                           data = data.frame(clustDF), # trick to force inclusion of the data
                                           x = clustDF$x-1,
                                           y = -1.5, inherit = FALSE, showlegend = FALSE,
                                           hovertext = clustDF$Cluster, hoverinfo = "text",
                                           type = "scatter", mode = "text",
                                           color = clustDF$Cluster,
                                           marker = list(size = 5,
                                                         showscale = FALSE))
          # Layout
          plotleatmap <- plotly::layout(plotleatmap, title = nm,
                                        xaxis = list(title = "Protein groups",
                                                     tickmode = "array", tickvals = NULL, showticklabels = FALSE,
                                                     showgrid = FALSE, zeroline = FALSE),
                                        yaxis = list(title = "Samples",
                                                     tickmode = "array", tickvals = NULL, showticklabels = FALSE,
                                                     showgrid = FALSE, zeroline = FALSE))
          if (prot.list.marks) {
            plotleatmap <- plotly::add_trace(plotleatmap,
                                             data = data.frame(temp2c), # trick to force inclusion of the data
                                             x = temp2c$Xmin, y = -1L,
                                             text = temp2c$Label, color = "red", inherit = FALSE,
                                             type = "scatter", mode = "markers", showlegend = FALSE,
                                             marker = list(size = 5L,
                                                           showscale = FALSE))
          }
          if (addSCmarks) {
            temp2m$.markCol <- markColors[temp2m$`Compartment marker`]
            temp2m$.size <- 5L
            plotleatmap <- plotly::add_trace(plotleatmap,
                                             data = data.frame(temp2m), # trick to force inclusion of the data
                                             x = temp2m$Xmin, y = -2L,
                                             text = temp2m$`Compartment marker`,
                                             inherit = FALSE,
                                             type = "scatter", mode = "markers", showlegend = FALSE,
                                             marker = list(color = temp2m$.markCol,
                                                           size = temp2m$.size,
                                                           showscale = FALSE,
                                                           showlegend = FALSE))
          }
          # Final edits to the plot
          plotleatmap$x$layout$xaxis$autorange <- TRUE
          plotleatmap$x$layout$yaxis$autorange <- TRUE
          plotleatmap <- htmlwidgets::onRender(plotleatmap, jsFun$global_auto_range)
          plotleatmap <- plotly::config(plotleatmap,
                                        modeBarButtonsToRemove = c("select2d", "lasso2d"))
          plotleatmap <- plotly::plotly_build(plotleatmap)
          #plotleatmap <- plotly::partial_bundle(plotleatmap)
          plotLeatMaps[[i]][[normType]] <- plotLeatMaps[[i]][[normType]] <- list(Ttl = paste0(nm, normTypeInsrt),
                                                                                 Plot = plotleatmap)
        }
        #poplot(heatmap.plot, 12L, 22L)
      } else {
        warning(paste0(i, ", ", normType, ": less than 3 rows, skipping..."))
      }
    }
  }
  #
  # Save ggplots
  source(parSrc)
  invisible(parallel::parLapply(parClust, heatMaps, \(x) {
    ggplot2::ggsave(x$Ttl, x$Plot, width = x$Width, height = x$Height, units = x$Units)
    return()
  }))
  #
  #if (clustMode == "standard") {
  if (clustMode == "standard") {
    saveFun(plotLeatMaps, backupFls["HeatMaps"])
  } else {
    saveFun(plotLeatMaps, paste0(clustDir, "/HeatMaps.RDS"))
  }
  # Save plotly plots
  dr <- clustDir
  myPlotLys <- list()
  for (nm in names(plotLeatMaps)) {
    myPlotLys[paste0(nm, " - ", names(plotLeatMaps[[nm]]))] <- plotLeatMaps[[nm]]
  }
  Src <- paste0(libPath, "/extdata/Sources/save_Plotlys.R")
  #rstudioapi::documentOpen(Src)
  source(Src)
  #}
  #
  if (length(heatMaps)) {
    kol <- base::intersect(c("Leading protein IDs", "Protein names", "Genes", "Mol. weight [kDa]"),
                           colnames(PG))
    temp <- PG[, c(kol, KlustKols)]
    flPath <- paste0(clustDir, "/Protein Groups and Clusters.csv")
    tst <- try(write.csv(temp, file = flPath, row.names = FALSE), silent = TRUE)
    while (inherits(tst, "try-error") && grepl("cannot open the connection", tst[1L])) {
      svDialogs::dlg_message(paste0("File \"", flPath, "\" appears to be locked for editing, close the file then click ok..."), "ok")
      tst <- try(write.csv(temp, file = flPath, row.names = FALSE), silent = TRUE)
    }
  } else {
    unlink(clustDir)
  }
}
