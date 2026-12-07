# Heatmap(s) of peptides mapping to proteins of interest
# no-replicates workflow
#
if ((length(Exp) > 1L) && (!is.null(prot.list)) && length(prot.list)) {
  dir <- paste0(wd, "/Heatmaps")
  if (!dir.exists(dir)) { dir.create(dir, recursive = TRUE) }
  ref <- int.cols[max(c(1L, which(names(int.cols) == "Imputed")-1L))]
  kol <- paste0(ref, " - ", Exp)
  kol <- base::intersect(kol, colnames(pep))
  stopifnot(length(kol) == length(Exp))
  for (plp in prot.list) { #plp <- prot.list[1L]
    Plp <- paste(db[db$"Protein ID" == plp, c("Common Name", "Protein ID")], collapse = " - ")
    grs <- grsep2(plp, pep$Proteins)
    if (length(grs)) {
      temp <- pep[grs, c("Sequence", "Modified sequence", kol)]
      Seq <- db$Sequence[match(plp, db$`Protein ID`)]
      temp$tst1 <- vapply(temp$Sequence, \(x) { nchar(unlist(strsplit(Seq, x))[1L]) }, 1L)
      temp$tst2 <- vapply(temp$Sequence, nchar, 1L)
      temp$tst3 <- vapply(temp$"Modified sequence", nchar, 1L)
      temp <- temp[order(temp$tst1, temp$tst2, temp$tst3),]
      w <- which(rowSums(temp[, kol, drop = FALSE], na.rm = TRUE) == 0)
      #View(temp[, kol, drop = FALSE])
      if (length(w)) {
        warning("Peptide(s) found with all invalid intensity values!")
        w <- which(rowSums(temp[, kol, drop = FALSE], na.rm = TRUE) > 0)
        temp <- temp[w,]
      }
      if (nrow(temp)) {
        colnames(temp) <- sub(topattern(paste0(ref, " - ")), "", colnames(temp))
        # Create heatmap
        temp <- temp[, c("Modified sequence", Exp)]
        # - log2-transform + SD-transform to each row
        temp[, Exp] <- log2(temp[, Exp, drop = FALSE])
        meanLog <- apply(temp[, Exp, drop = FALSE], 1L, \(x) { mean(x[is.finite(x)]) })
        sdLog <- apply(temp[, Exp, drop = FALSE], 1L, \(x) { sd(x[is.finite(x)]) })
        wOK <- which(!is.na(sdLog))
        wNA <- which(is.na(sdLog))
        temp[wOK, Exp] <- sweep(sweep(temp[wOK, Exp, drop = FALSE], 1L, meanLog[wOK], "-"), 1L, sdLog[wOK], "/")
        w <- which(is.finite(as.matrix(temp[wNA, Exp])), arr.ind = TRUE)
        temp[wNA, Exp][w] <- 0
        # - data wrangling
        temp2 <- dfMelt(temp, c("Modified sequence", "Sample", "value"), "Modified sequence")
        temp2$"Modified sequence" <- gsub("^_|_$", "", temp2$"Modified sequence")
        temp2$Sample <- as.character(temp2$Sample)
        w <- which(!is.finite(temp2$value))
        temp2$value[w] <- NA_real_
        sdRng <- c(min = min(temp2$value, na.rm = TRUE),
                   max = max(temp2$value, na.rm = TRUE))
        temp2$Xmin <- match(temp2$Sample, colnames(temp))-1L
        temp2$Xmax <- temp2$Xmin+1L
        temp2$Ymax <- nrow(temp):1L
        temp2$Ymin <- temp2$Ymax-1L
        hlab <- aggregate(temp2[, c("Xmin", "Xmax")], list(temp2$Sample), unique)
        colnames(hlab)[1L] <- "Sample"
        hlab$X <- rowMeans(hlab[, c("Xmin", "Xmax")])
        vlab <- aggregate(temp2[, c("Ymin", "Ymax")], list(temp2$"Modified sequence"), unique)
        colnames(vlab)[1L] <- "Modified sequence"
        vlab$Y <- rowMeans(vlab[, c("Ymin", "Ymax")])
        n_x <- max(temp2$Xmax)
        n_y <- max(temp2$Ymax)
        # Create heatmap plot
        Xlim <- c(-n_x*0.6, n_x*1.25)
        Ylim <- c(0, n_y*1.1)
        temp2a <- temp2[, c("Xmin", "Ymin", "value")]
        Splits <- 20L
        interDist <- n_x*0.55/(Splits+2L)
        temp2b <- data.frame(n = c(0L:(Splits), Splits+4L))
        temp2b$Xmin <- n_x*0.55*(temp2b$n-Splits-5)/(Splits+6L)
        temp2b$Xmax <- temp2b$Xmin + interDist
        temp2b$value <- c((sdRng["max"]-sdRng["min"])*c(0L:Splits)/Splits + sdRng["min"], NA_real_)
        temp2b$Label <- ""
        temp2b$Label[c(1L, Splits+1L, Splits+2L)] <- c(round(sdRng["min"], 3L),
                                                       round(sdRng["max"], 3L),
                                                       "0 or NA")
        # Create graph
        ttl <- paste0("Peptides heatmap (Z-scored log2 int.) - ", gsub("/", "-", Plp))
        heatmap.plot <- ggplot2::ggplot(temp2a) +
          ggplot2::geom_rect(ggplot2::aes(xmin = Xmin, xmax = Xmin+1, ymin = Ymin, ymax = Ymin+1L, fill = value)) +
          ggplot2::geom_rect(data = temp2b, ymin = n_y*1.1, ymax = n_y*1.15,
                             ggplot2::aes(xmin = Xmin, xmax = Xmax, fill = value)) +
          ggplot2::geom_text(data = hlab,
                             ggplot2::aes(x = X, label = Sample),
                             y = n_y*1.025, angle = 60, hjust = 0, size = 2.5) +
          ggplot2::geom_text(data = vlab,
                             ggplot2::aes(y = Y, label = `Modified sequence`),
                             x = n_x*1.05, hjust = 0, size = 1.7) +
          ggplot2::geom_text(data = temp2b,
                             ggplot2::aes(x = Xmin, label = Label),
                             y = n_y*1.08, angle = 90, hjust = 1, vjust = 0.5, size = 2.5) +
          ggplot2::ggtitle(Plp, subtitle = "Peptides heatmap (Z-scored log2 int.)") +
          ggplot2::coord_fixed(n_x*5/n_y) +
          ggplot2::scale_fill_gradient2(low = "#D55E00", mid = "black", high = "#009E73",
                                        na.value = "lightblue", breaks = c(sdRng["min"], 0, sdRng["max"])) +
          ggplot2::xlab(NULL) + ggplot2::ylab(NULL) +
          ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                         axis.ticks.x = ggplot2::element_blank(),
                         axis.text.y = ggplot2::element_blank(),
                         axis.ticks.y = ggplot2::element_blank(),
                         panel.background = ggplot2::element_rect(fill = "transparent", color = NA),
                         plot.margin = ggplot2::margin(0L, 0L, 0L, 0L, "cm"),
                         legend.position = "none") +
          ggplot2::xlim(Xlim[1L], Xlim[2L]) + ggplot2::ylim(Ylim[1L], Ylim[2L])
        poplot(heatmap.plot)
        suppressMessages({
          ggplot2::ggsave(paste0(dir, "/", ttl, ".svg"), heatmap.plot,
                          dpi = 600L, width = 20L, height = 12L, units = "in")
        })
        #system(paste0("open \"", dir, "/", ttl, ".svg", "\""))
      }
    }
  }
  setwd(wd)
}
