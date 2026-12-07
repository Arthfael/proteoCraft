# Create a html report to:
# - organize the most important tables and plots into a coherent set of html files
# - capture user comments on each section

showSmplGrpTabs <- TRUE
if (scrptType == "withReps") {
  smplGrps <- setNames(cleanNms(VPAL$values), VPAL$values)
  if (!"clean_Group_name" %in% colnames(Exp.map)) {
    Exp.map$clean_Group_name <- smplGrps[Exp.map[[VPAL$column]]]
  }
  # For now, as long as we stick to individual HTMLs per tabs as oppose to a single ginormous HTML,
  # also saving sample group tabs in all circumstances is fine.
  # if ((!exists("showSmplGrpTabs")) || (!is.logical(showSmplGrpTabs))) {
  #   showSmplGrpTabs <- ((WorkFlow %in% c("PULLDOWN", "BIOID", "LOCALISATION"))
  #                       | sum(c("TISSUE", "CELLLINE", "COMPARTMENT") %in% toupper(gsub(" _-\\.", "", Factors))))
  # }
  # showSmplGrpTabs %<o% showSmplGrpTabs[1L]
  # if (!exists("showSmplGrpTabs_askedOnce")) { showSmplGrpTabs_askedOnce %<o% FALSE }
  # if (!showSmplGrpTabs_askedOnce) {
  #   m <- match(showSmplGrpTabs, c(TRUE, FALSE))
  #   opt <- c("Yes                                                                                                ",
  #            "No                                                                                                 ")
  #   showSmplGrpTabs <- c(TRUE, FALSE)[match(sub(" +$", "", svDialogs::dlg_list(opt, opt[m],
  #                                                                              title = "Include sample group tabs in the HTML report?")$res),
  #                                           c("Yes", "No"))]
  #   showSmplGrpTabs_askedOnce <- TRUE
  # }
}

# Below: leftover from an aborted attempt at parallelisation
funFile <- paste0(libPath, "/extdata/Sources/HTML_report_Fun.R")
# obj2Xport <- readLines(funFile)
# obj2Xport <- grep("^[^ ]+ *(<-|%<[co]%) *", obj2Xport, value = TRUE)
# obj2Xport <- sub(" *(<-|%<[co]%) *.*", "", obj2Xport)
# obj2Xport <- base::intersect(obj2Xport, ls())

# Materials and methods object
#MatMetCalls$Texts$WetLab <- 
#MatMetCalls$Texts$LCMS <- MatMet_Search
MatMetCalls$Texts$DatAnalysis <- if (exists("matmethTxt") && (!is.null(matmethTxt["Data analysis"]))) {
  unlist(strsplit(matmethTxt["Data analysis"], "\n"))
} else {
  c(MatMetCalls$Texts$DatAnalysis, paste(unlist(DatAnalysisTxt), collapse = " "))
}
MatMetCalls$Texts$DatAnalysis <- unlist(MatMetCalls$Texts$DatAnalysis) # safety
for (i in seq_along(MatMetCalls$Texts$DatAnalysis)) {
  MatMetCalls$Calls <- append(MatMetCalls$Calls,
                              paste0("officer::body_add_fpar(MatMet, officer::fpar(officer::ftext(MatMetCalls$Texts$DatAnalysis[", i,"L], prop = WrdFrmt$",
                                     c("Body", "Template_text")[(MatMetCalls$Texts$DatAnalysis[i] == "TEMPLATE")+1L],
                                     "_text), fp_p = WrdFrmt$just))"))
}
MatMetCalls$Calls <- append(MatMetCalls$Calls, "officer::body_add_par(MatMet, \"\", style = \"Normal\")")
# Create temp edited object if it doesn't exist yet:
if (!exists("matmethTxt")) {
  matmethTxt <- c("Samples preparation" = paste(MatMetCalls$Texts$WetLab, collapse = "\n"),
                  "LC-MS/MS analysis" = paste(MatMetCalls$Texts$LCMS, collapse = "\n"),
                  "Data analysis" = paste(MatMetCalls$Texts$DatAnalysis, collapse = "\n"))
}
matmethSec2Nm <- data.frame(Section = names(matmethTxt),
                            Name = c("WetLab", "LCMS", "DatAnalysis"))

if (!exists("xlDat")) { loadFun(backupFls["Excel report data"]) }
peptidoTst <- "All peptidoforms" %in% names(xlDat)
#
if (!exists("volcPlotly")) { loadFun(backupFls["Vulcan"]) }
#
rat_ON <- exists("ratioPlots")
if (!rat_ON) {
  rat_ON <- (scrptType == "noReps") && file.exists(backupFls["Ratios"])
  if (rat_ON) { loadFun(backupFls["Ratios"]) }
}
if (rat_ON) { rat_ON <- length(ratioPlots) > 0L }
#
heatMaps_ON <- exists("plotLeatMaps")
if (!heatMaps_ON) {
  heatMaps_ON <- file.exists(backupFls["HeatMaps"])
  if (heatMaps_ON) { loadFun(backupFls["HeatMaps"]) }
}
if (heatMaps_ON) {
  heatMaps_ON <- exists("plotLeatMaps") && length(plotLeatMaps)
}
#
PCA_ON <- exists("dimRedPlotLy")
if (!PCA_ON) {
  PCA_ON <- file.exists(backupFls["dimRed"])
  if (PCA_ON) { loadFun(backupFls["dimRed"]) }
}
if (PCA_ON) {
  PCA_ON <- exists("dimRedPlotLy") && (!is.null(dimRedPlotLy$PG$PCA))
}
#
Venn_ON <- exists("plotly_Venn")
if (!Venn_ON) {
  Venn_ON <- file.exists(backupFls["Venn"])
  if (Venn_ON) { loadFun(backupFls["Venn"]) }
}
if (Venn_ON) {
  Venn_ON <- exists("plotly_Venn") && ("Global, LFQ" %in% names(plotly_Venn))
}
#
cov_ON <- exists("covPlots")
if (!cov_ON) {
  cov_ON <- file.exists(backupFls["Coverage"])
  if (cov_ON) { loadFun(backupFls["Coverage"]) }
}
if (cov_ON) {
  cov_ON <- length(covPlots) > 0L
}
#
cov3d_ON <- exists("cov3dPlots")
if (!cov3d_ON) {
  cov3d_ON <- file.exists(backupFls["3D coverage"])
  if (cov3d_ON) { loadFun(backupFls["3D coverage"]) }
}
if (cov3d_ON) {
  tstFun3d <- \(x) {
    if (is.list(x)) { return(sum(vapply(x, tstFun3d, TRUE))) }
    return(inherits(x, "plotly"))
  }
  tst3D <- vapply(cov3dPlots, tstFun3d, 1L) > 0L
  cov3dPlots <- cov3dPlots[tst3D]
  cov3d_ON <- sum(tst3D)
}
if (cov3d_ON) {
  # Possible values
  cov3d_PDBs <- setNames(lapply(cov3dPlots, \(x) { names(cov3dPlots[[x]]) }), names(cov3dPlots))
  cov3d_Smpls <- setNames(lapply(cov3dPlots, \(x) {
    setNames(lapply(cov3d_PDBs[[x]], \(y) {
      names(cov3dPlots[[x]][[y]])
    }), cov3d_PDBs[[x]])
  }), names(cov3dPlots))
  # Dynamic nested defaults for when app running (to ensure memory of previous choices)
  cov3d_dfltPDBs <- setNames(vapply(cov3d_PDBs, \(x) { names(cov3dPlots[[x]])[1L] }, ""), names(cov3dPlots))
  cov3d_dfltSmpls <- setNames(lapply(cov3dPlots, \(x) {
    setNames(vapply(cov3d_PDBs[[x]], \(y) {
      names(cov3dPlots[[x]][[y]])[1L]
    }, ""), cov3d_PDBs[[x]])
  }), names(cov3dPlots))
  # Absolute defaults for when initializing app
  cov3d_dfltPDB <- cov3d_PDBs[[1L]][1L]
  cov3d_dfltSmpl <- cov3d_Smpls[[1L]][[1L]][1L]
}
#
if (runGSEA) {
  if (!exists("GSEA_plotly")) { loadFun(backupFile["GSEA"]) }
}
#
if (runRankAbundPlots) {
  if (!exists("ggQuantLy")) { loadFun(backupFls["Ranked"]) }
}
#
if (!exists("QC_plotLys")) { loadFun(backupFls["QC"]) }
#
GO_ON <- Annotate && (enrichGO || globalGO)
if (GO_ON) {
  if (!exists("GO_plot_ly")) { loadFun(backupFls["GO plots"]) }
}

plotHght <- paste0(round(screenRes$height*0.75), "px")
nmsHtMp <- names(plotLeatMaps$Global)
if ((scrptType == "noReps") && (length(Exp) == 2L)) {
  nmsHtMp <- base::setdiff(nmsHtMp, "Z-scored")
}
nmsHtMp <- base::intersect(base::union("None", nmsHtMp), nmsHtMp)
plotHtMpHght <- paste0(max(c(500L, as.integer(round(vapply(nmsHtMp, \(nm) {
  plotLeatMaps$Global[[nm]]$Plot$sizingPolicy$defaultHeight
}, 1))))), "px")
plotPCAHght <- "700px"

myTabs <- if (scrptType == "noReps") {
  c("Dataset overview", Exp)
} else {
  c("Dataset overview", smplGrps, myContrasts$Contrast)
}
PTMs <- c()
if (exists("PTMs_pep")) { PTMs <- names(PTMs_pep) }
if (length(PTMs)) {
  for (Ptm in PTMs) {
    myTabs <- base::union(myTabs, paste0(Ptm, ": ", myContrasts$Contrast))
  }
}
nms <- myTabs
if (prot.list.Cond) {
  if (cov_ON || cov3d_ON) {
    allProt <- c()
    if (cov3d_ON) {
      allProt <- base::allProt(allProt,
                               names(covPlots)[vapply(names(covPlots), \(x) { length(covPlots[[x]]$logInt) > 0L }, TRUE)])
    }  
    if (cov3d_ON) {
      allProt <- base::allProt(allProt, names(cov3dPlots))
    }
    dfltProt <- allProt[1L]
    nms <- base::union(nms, allProt)
  } else {
    allProt <- do.call(paste, c(db[match(prot.list, db$`Protein ID`), c("Protein ID", "Common Name")], sep = "_"))
    dfltProt <- allProt[1L]
  }
  myTabs <- base::union(myTabs, "Proteins of interest")
} else {
  dfltProt <- c()
}
myTabs <- base::union(myTabs, c("QC", "Materials and methods"))
nms <- base::union(nms, c("QC", names(QC_plotLys)))
dfltComment <- paste0(nrow(PG), " protein groups were identified from ", nrow(ev), " PSMs", " corresponding to ", nrow(pep),
                      " distinct peptidoforms. ...")
if ((!exists("allComments")) || (!is.character(allComments))) {
  allComments <- setNames(vapply(nms, \(nm) {
    if (nm == "Dataset overview") { dfltComment } else { "" }
  }, ""), nms)
}
nms_ <- base::setdiff(nms, names(allComments))
if (length(nms_)) {
  allComments[nms_] <- ""
  if ("Dataset overview" %in% nms_) { allComments$"Dataset overview" <- dfltComment }
}
allComments %<o% allComments[nms]

if (runRankAbundPlots) {
  quantLst <- setNames(lapply(names(ggQuantLy), \(tp) { names(ggQuantLy[[tp]]) }), names(ggQuantLy))
  quantLst <- listMelt(quantLst, ColNames = c("Sample", "Type"))
  quantLst <- aggregate(quantLst$Type, list(quantLst$Sample), list)
  colnames(quantLst) <- c("Sample", "Types")
  if (scrptType == "withReps") {
    quantLst$Sample <- cleanNms(quantLst$Sample)
  }
  dfltQuant <- quantLst[, "Sample", drop = FALSE]
  dfltQuant$Type <- vapply(quantLst$Types, \(x) { x[[1L]] }, "")
  quantLst <- setNames(quantLst$Types, quantLst$Sample)
  dfltQuant <- setNames(dfltQuant$Type, dfltQuant$Sample)
  quantMeth <- unique(unlist(quantLst))
}

myExp <- if (scrptType == "noReps") { Exp } else { setNames(smplGrps, NULL) }


# Define split-file plan
# ======================
sectionFileName <- \(label) { paste0(wd, "/", dtstNm, " - ", gsub(":", "", label), ".html") }

sections <- list()
sections[["Dataset Overview"]] <- list(type = "summary", label = "Dataset Overview", file = sectionFileName("Dataset Overview"))
if ((scrptType == "noReps") || showSmplGrpTabs) {
  sections[myExp] <- lapply(myExp, \(exp) {
    list(type = "sample", label = exp, file = sectionFileName(exp), key = exp)
  })
  # for (exp in myExp) {
  #   sections[[exp]] <- list(type = "sample", label = exp, file = sectionFileName(exp), key = exp)
  # }
}
if (scrptType == "withReps") {
  sections[myContrasts$Contrast] <- lapply(myContrasts$Contrast, \(contr) {
    list(type = "contrast", label = sub(" - ", " /\n", contr), file = sectionFileName(contr), key = contr)
  })
  # for (contr in myContrasts$Contrast) {
  #   sections[[contr]] <- list(type = "contrast", label = sub(" - ", " /\n", contr), file = sectionFileName(contr), key = contr)
  # }
  for (Ptm in PTMs) {
    # NB: key is the plain contrast name (contr), not the combined id --
    # make_ctrst_tab(contr, ...) does match(contr, myContrasts$Contrast) internally,
    # which fails silently/wrongly if fed "Ptm: contr" instead of just "contr".
    sections[paste0(Ptm, ": ", myContrasts$Contrast)] <-  lapply( myContrasts$Contrast, \(contr) {
      id <- paste0(Ptm, ": ", contr)
      list(type = Ptm, label = sub(" - ", " /\n", id), file = sectionFileName(id), key = contr)
    })
    # for (contr in myContrasts$Contrast) {
    #   id <- paste0(Ptm, ": ", contr)
    #   sections[[id]] <- list(type = Ptm, label = sub(" - ", " /\n", id), file = sectionFileName(id), key = contr)
    # }
  }
}
if (prot.list.Cond) {
  sections[["Proteins of interest"]] <- list(type = "proteins", label = "Proteins of interest",
                                             file = sectionFileName("Proteins of interest"))
}
sections[["QC"]] <- list(type = "qc", label = "QC", file = sectionFileName("QC"))
sections[["Materials & Methods"]] <- list(type = "matmeth", label = "Materials & Methods", file = sectionFileName("Materials & Methods"))
sectionFiles <- vapply(sections, `[[`, "", "file")   # named vector: label -> full path

# =============================================================================
#    nav bar + asset-embedding helpers, and the per-file page builder
#    (this calls your real make_*_tab / make_*_ui functions with shiny = FALSE,
#    tables = FALSE)
# =============================================================================
make_nav_bar <- \(current_label) { #current_label <- sec$label
  # One row per group; a row with no items renders nothing (e.g. no "Proteins
  # of interest" row-1 entry when prot.list.Cond is FALSE).
  nav_row <- \(label, items, itemTexts) {
    if (!length(label)) { return(NULL) }
    if (missing(itemTexts)) { itemTexts <- items }
    shiny::tags$div(style = "margin-bottom:6px;",
                    if (nzchar(label)) { shiny::tags$strong(label) },
                    lapply(1L:length(items), \(i) { #i <- 1L
                      itm <- items[i]
                      txt <- itemTexts[i]
                      fn <- basename(sections[[itm]]$file)
                      if (identical(itm, current_label)) {
                        shiny::tags$span(txt, style = "font-weight:bold; margin-right:16px;")
                      } else {
                        shiny::tags$a(txt, href = fn, style = "margin-right:16px;")
                      }
                    }))
  }
  allLbls <- names(sections)
  types <- vapply(sections, `[[`, "", "type")
  # Row 1: the fixed, un-labelled set -- order matters more than lookup speed here.
  topOrder <- c("Dataset Overview", "QC", "Proteins of interest", "Materials & Methods")
  topLbls <- base::intersect(topOrder, allLbls[types %in% c("summary", "qc", "proteins", "matmeth")])
  sampleLbls <- allLbls[types == "sample"]
  ptmTypes <- base::setdiff(unique(types), c("summary", "sample", "contrast", "proteins", "qc", "matmeth"))
  contrastLbls <- allLbls[types == "contrast"]
  contrastLbls2 <- lapply(sections, \(sec){
    if ("key" %in% names(sec)) { return(sec$key) }
    return()
  })
  # Any type that isn't one of the six fixed kinds is a PTM name (see sections
  # construction above); unique() preserves the PTMs' original order since the
  # sections loop nests PTM outside contrast.
  shiny::tags$nav(style = "padding:10px 0 16px 0; border-bottom:1px solid #ddd; margin-bottom:20px;",
                  nav_row("", topLbls),
                  nav_row(paste0("Sample", c(" group", "")[(scrptType == "noReps")+1L], "s: "),
                          sampleLbls),
                  if (length(contrastLbls)) {
                    nav_row(paste0(c("C", "Protein group c"), "ontrasts: ")[(length(ptmTypes) > 0L)+1L],
                            contrastLbls)
                  },
                  lapply(ptmTypes, \(ptm) { nav_row(paste0(ptm, " contrasts: "), allLbls[types == ptm],
                                                    contrastLbls2[types == ptm]) }))
}
# Re-run of the same "reset <select data-default> on load" defensive script the original single-file export used.
select_default_script <- shiny::tags$script(shiny::HTML(
  "document.addEventListener('DOMContentLoaded', function() {
  document.querySelectorAll('select[data-default]').forEach(function(sel) {
    sel.value = sel.dataset.default;
    sel.dispatchEvent(new Event('change'));
  });
});"))

# Self-contained-ness:
# inline every local <script src=...> / <link href=...> referenced from a saved html file's <head>.
# Refactored from the original bottom-of-script embedding logic so it can be called once per output file.
embed_assets <- \(html_path) {
  h1 <- readr::read_lines(html_path)
  h2 <- h1
  rg1 <- grep("</?head>", h1) + c(1L, -1L)
  rg1 <- rg1[1L]:rg1[2L]
  hd1 <- data.frame(original = h1[rg1])
  hd1$new <- hd1$original
  read_asset <- \(path) { readChar(path, nchars = file.info(path)$size, useBytes = TRUE) }
  inline_script <- \(path) {
    txt <- paste(read_asset(path), collapse = "")
    txt <- gsub("</script", "<\\/script", txt, ignore.case = TRUE)
    paste0("<script>\n", txt, "\n</script>")
  }
  inline_css <- \(path) { paste0("<style>\n", read_asset(path), "\n</style>") }
  gs <- grep("^ *<script src=\"", hd1$original)
  if (length(gs)) {
    hd1$new[gs] <- vapply(sub("\".*", "", sub("^ *<script src=\"", paste0(wd, "/"), hd1$original[gs])),
                          inline_script, "")
  }
  gc <- grepl("^ *<link href=\"", hd1$original)
  if (any(gc)) {
    hd1$new[gc] <- vapply(sub("\".*", "", sub("^ *<link href=\"", paste0(wd, "/"), hd1$original[gc])),
                          inline_css, "")
  }
  h2[rg1] <- hd1$new
  write(h2, html_path)
  return()
}

# NB fix (this was the do.call(switch, ...) bug): do.call(switch, list(...)) is
# NOT equivalent to switch() -- list(...) evaluates every element eagerly before
# do.call ever runs, so every branch's make_*_tab() call fired regardless of
# sec$type (that's what produced "attempt to select less than one element" --
# make_ctrst_tab() running with sec$key == NULL whenever sec$type wasn't
# "contrast"). A plain switch() only evaluates its one matched branch, so it's
# lazy on its own -- no dispatch table needed. Since sections already sets
# `type = Ptm` for PTM-contrast entries (see the sections loop above), a single
# if/else fallback for "sec$type is a PTM name" handles any number of PTMs
# without a dynamic branch list.
build_section <- \(sec) { #sec <- sections[[1L]]
  content <- if (sec$type %in% c("summary", "sample", "contrast", "proteins", "qc", "matmeth")) {
    switch(sec$type,
           summary  = make_strt_tab(shiny = FALSE),
           sample   = make_smpl_tab(sec$key, shiny = FALSE),
           contrast = make_ctrst_tab(sec$key, shiny = FALSE),
           proteins = make_prot_tab(dfltProt, allProt, shiny = FALSE),
           qc       = make_QC_tab(shiny = FALSE),
           matmeth  = make_matmet_tab(matmethTxt, shiny = FALSE))
  } else {
    # sec$type is a PTM name here (e.g. "Phospho"); sec$key is the plain
    # contrast name after the sections-loop fix above.
    make_ctrst_tab(sec$key, shiny = FALSE, ptm = sec$type)
  }
  bslib::page_fluid(shiny::tags$head(myCSS),
                    select_default_script,
                    report_header,
                    make_nav_bar(sec$label),
                    content)
}
if (runGSEA) {
  GSEA_plotNms <- c("GSEA dotplot", "GSEA enrichment map", "GSEA ridge plot", "GSEA category net plot")
  wh_GSEA <- setNames(lapply(myContrasts$Contrast, \(contr) {
    c("PG", PTMs)[vapply(c("PG", PTMs), \(GSEA_nm) { #GSEA_nm <- c("PG", PTMs)[1L] #GSEA_nm <- c("PG", PTMs)[2L]
      sum(vapply(GSEA_plotNms, \(plotNm) { #plotNm <- GSEA_plotNms[1L]
        p <- GSEA_plotly$standard[[GSEA_nm]][[plotNm]][[contr]]
        (!is.null(p)) && (inherits(p, "plotly"))
      }, TRUE))
    }, 1L) > 0L]
  }), myContrasts$Contrast)
}

appPage <- 1L
appNm <- "Edit report"
ui <- shiny::fluidPage(
  shinyjs::useShinyjs(),
  shinyjs::extendShinyjs(text = jsFun$toggle_full_screen,
                         functions = c("toggleFullScreen")),
  shiny::tags$head(myCSS),
  shiny::titlePanel(shiny::tag("u", appNm), appNm),
  shiny::br(),
  shiny::fluidRow(shiny::column(4L, shiny::h2(dtstNm), shiny::br()),
                  shiny::column(8L,
                                shinyWidgets::actionBttn("xprtBtn", " export final html report",
                                                         icon = shiny::icon("file-export"),
                                                         color = "success", style = "pill"),
                                shiny::br(), shiny::br(),
                                shiny::uiOutput("xprtMsg"))),
  shiny::br(),
  shiny::uiOutput("myUI"),
  shiny::br(), shiny::br()
)
server <- \(input, output, session) {
  QUANT <- shiny::reactiveVal(dfltQuant)
  XPRTMSG <- shiny::reactiveVal(NULL)
  MYPROT <- shiny::reactiveVal(dfltProt)
  SAMPLE <- shiny::reactiveVal(myExp[1L])
  NORMMETH <- shiny::reactiveVal("None")
  ALLCOMMENTS <- shiny::reactiveVal(allComments)
  if (cov3d_ON) {
    COV3D_PDB <- shiny::reactiveVal(cov3d_dfltPDB)
    COV3D_SMPL <- shiny::reactiveVal(cov3d_dfltSmpl)
    COV3D_PDB_dflts <- shiny::reactiveVal(cov3d_dfltPDBs)
    COV3D_SMPL_dflts <- shiny::reactiveVal(cov3d_dfltSmpls)
    #
    make3DcovPlot <- \(reactive = TRUE) {
      if (reactive) {
        prt_ <- MYPROT()
        pdb_ <- COV3D_PDB()
        smpl_ <- COV3D_SMPL()
      } else {
        prt_ <- dfltProt
        pdb_ <- cov3d_dfltPDB
        smpl_ <- cov3d_dfltSmpl
      }
      plotly::renderPlotly(cov3dPlots[[prt_]][[pdb_]][[smpl_]])
    }
    output$cov3D_Plot <- make3DcovPlot(FALSE)
    #
    # 3D coverage event observers
    observeEvent(input$cov3D_PDB, {
      prt <- MYPROT()
      pdbNow <- COV3D_PDB()
      pdbNew <- input$cov3D_PDB
      if (pdbNew != pdbNow) {
        tmp <- COV3D_PDB_dflts()
        tmp[prt] <- pdbNew
        COV3D_PDB_dflts(tmp)
        smplNow <- input$cov3D_smpl
        smplsNow <- sort(cov3d_Smpls[[prt]][[pdbNow]])
        smplsNew <- sort(cov3d_Smpls[[prt]][[pdbNew]])
        tst <- c(!smplNow %in% smplsNew,
                 !identical(smplsNew, smplsNow))
        if (tst[1L]) {
          COV3D_SMPL(COV3D_SMPL_dflts()[[prt]][pdbNew]) # We update the value, not the default (since we selected a PDB, not a sample)
        }
        if (any(tst)) { # Only update the select input if necessary
          shiny::updateSelectInput(inputId = "cov3D_smpl",
                                   choice = smplsNew,
                                   selected = COV3D_SMPL())
        }
        COV3D_PDB(input$cov3D_PDB)
        output$cov3D_Plot <- make3DcovPlot()
      }
    })
    observeEvent(input$cov3D_smpl, {
      prt <- MYPROT()
      pdb <- COV3D_PDB()
      smplNow <- COV3D_SMPL()
      smplNew <- input$cov3D_smpl
      if (smplNew != smplNow) { # Only update if necessary
        COV3D_SMPL(smplNew)
        tmp <- COV3D_SMPL_dflts()
        tmp[[prt]][pdb] <- smplNew
        COV3D_SMPL_dflts(tmp)
        output$cov3D_Plot <- make3DcovPlot()  
      }
    })
  }
  #
  output$xprtMsg <- shiny::renderUI(XPRTMSG())
  output$myUI <- shiny::renderUI(make_ui())
  if (heatMaps_ON) { output$heatMap <- plotly::renderPlotly(plotLeatMaps$Global[[NORMMETH()]]$Plot) }
  if (PCA_ON) { output$PCA <- plotly::renderPlotly(dimRedPlotLy$PG$PCA) }
  if (Venn_ON) { output$Venn <- plotly::renderPlotly(plotly_Venn$`Global, LFQ`) }
  #
  lapply(myExp, \(exp) {
    exp_ <- safe_id(exp)
    exp2 <- if (scrptType == "noReps") { exp } else { names(smplGrps)[match(exp, smplGrps)] }
    output[[paste0("cmmnt_", exp_)]] <- shiny::renderUI(make_comment_ui(exp))
    idQ <- paste0("quant_", exp)
    idQLy <- paste0("quantLy_", exp)
    idSmplPGTbl <- paste0("PG_table_", exp)
    output[[idQLy]] <- plotly::renderPlotly(ggQuantLy[[input[[idQ]]]][[exp2]]$plotly)
    output[[idSmplPGTbl]] <- shiny::renderUI(make_smpl_tbl_ui(exp))
  })
  #
  if (scrptType == "withReps") {
    lapply(myContrasts$Contrast, \(contr) { #contr <- myContrasts$Contrast[1L]
      contr_ <- safe_id(contr)
      volcIDs <- list(PG = paste0(contr_, "_volcPlot"))
      commentIDs <- list(PG = paste0("cmmnt_", contr_))
      goIDs <- list(PG = paste0(contr_, "_GObars"))
      #tblIDs <- list(PG = ... # For now we do not show tables in the Shiny app
      if (runGSEA) {
        GSEA_IDs <- list(PG = paste0(contr_, "_GSEA", as.character(1L:4L)))
      }
      if (length(PTMs)) {
        volcIDs[PTMs] <- lapply(PTMs, \(Ptm) { paste0(Ptm, "_", volcIDs$PG) })
        commentIDs[PTMs] <- lapply(PTMs, \(Ptm) { paste0("cmmnt_", Ptm, "_", contr_) })
        goIDs[PTMs] <- lapply(PTMs, \(Ptm) { paste0(Ptm, "_", goIDs$PG) })
        #tblIDs[PTMs] <- lapply(PTMs, \(Ptm) { ... # For now we do not show tables in the Shiny app
        if (runGSEA) {
          GSEA_IDs[PTMs] <- lapply(PTMs, \(Ptm) { paste0(Ptm, "_", GSEA_IDs$PG) })
        }
      }
      output[[volcIDs$PG]] <- plotly::renderPlotly(volcPlotly$"t-test"[[paste0("Volcano plot ", contr)]]$Plot)
      output[[commentIDs$PG]] <- shiny::renderUI(make_comment_ui(contr))
      if (enrichGO) { output[[goIDs$PG]] <- plotly::renderPlotly(GO_plot_ly$PG$"t-test"[[contr]]$Bar) }
      saintIDs <- c(paste0("SAINTexpress volcano plot ", contr), paste0(contr_, c("_SAINT_volcPlot", "_SAINT_GObars")))
      if (saintExprs && (saintIDs[1L] %in% names(volcPlotly$SAINTexpress))) {
        output[[saintIDs[2L]]] <- plotly::renderPlotly(volcPlotly$SAINTexpress[[saintIDs[1L]]]$Plot)
        if (enrichGO) { output[[saintIDs[3L]]] <- plotly::renderPlotly(GO_plot_ly$Prot$SAINTexpress[[contr]]$Bar) }
      }
      lapply(PTMs, \(Ptm) { #Ptm <- PTMs[1L]
        output[[volcIDs[[Ptm]]]] <- plotly::renderPlotly(volcPlotly[[paste0(Ptm, " t-test")]][[paste0(Ptm, " volcano plot ", contr)]]$Plot)
        output[[commentIDs[[Ptm]]]] <- shiny::renderUI(make_comment_ui(paste0(Ptm, ": ", contr)))
        if (enrichGO) { output[[goIDs[[Ptm]]]] <- plotly::renderPlotly(GO_plot_ly[[Ptm]]$"t-test"[[contr]]$Bar) }
        # No SAINTexpress analysis with PTMs
      })
      if (runGSEA && length(wh_GSEA[[contr]])) {
        # We will deal with PG and PTMs in one loop
        # We only want to draw space for the plots if they are available
        lapply(wh_GSEA[[contr]], \(GSEA_nm) {
          output[[GSEA_IDs[[GSEA_nm]][[1L]]]] <- plotly::renderPlotly(GSEA_plotly$standard[[GSEA_nm]][[GSEA_plotNms[1L]]][[contr]])
          output[[GSEA_IDs[[GSEA_nm]][[2L]]]] <- plotly::renderPlotly(GSEA_plotly$standard[[GSEA_nm]][[GSEA_plotNms[2L]]][[contr]])
          output[[GSEA_IDs[[GSEA_nm]][[3L]]]] <- plotly::renderPlotly(GSEA_plotly$standard[[GSEA_nm]][[GSEA_plotNms[3L]]][[contr]])
          output[[GSEA_IDs[[GSEA_nm]][[4L]]]] <- plotly::renderPlotly(GSEA_plotly$standard[[GSEA_nm]][[GSEA_plotNms[4L]]][[contr]])
        })
      }
    })
  }
  if (globalGO && (!is.null(GO_plot_ly$PG$Dataset$`Observed dataset`$Bar))) {
    output$GO_enrich_Dataset <- plotly::renderPlotly(GO_plot_ly$PG$Dataset$`Observed dataset`$Bar)
  }
  #
  shiny::observeEvent(input$myHeatMap, { NORMMETH(input$myHeatMap) })
  sapply(names(allComments), \(id) {
    id_ <- paste0("comment_", safe_id(id))
    shiny::observeEvent(input[[id_]], {
      #cat(input[[id_]], "\n", tmp[[id]], "\n\n")
      tmp <- ALLCOMMENTS()
      tmp[[id]] <- input[[id_]]
      ALLCOMMENTS(tmp)
    })
  })
  sapply(myExp, \(exp) {
    exp2 <- if (scrptType == "noReps") { exp } else { names(smplGrps)[match(exp, smplGrps)] }
    idQ <- paste0("quant_", exp)
    idQLy <- paste0("quantLy_", exp)
    shiny::observeEvent(input[[idQ]], {
      dq <- QUANT()
      dq[exp] <- input[[idQ]]
      QUANT(dq)
      assign("dfltQuant", dq, envir = .GlobalEnv)
      output[[idQLy]] <- plotly::renderPlotly(ggQuantLy[[input[[idQ]]]][[exp2]]$plotly)
    })
  })
  if (prot.list.Cond) {
    if (rat_ON) { output$ratioPlot <- plotly::renderPlotly(ratioPlots[[MYPROT()]]) }
    output$coverPlot <- plotly::renderPlotly({
      p <- covPlots[[MYPROT()]]$logInt[[SAMPLE()]]
      if (is.null(p)) {
        return(plotly::plot_ly(type = "scatter", mode = "markers") |>
                 plotly::layout(xaxis = list(visible = FALSE), yaxis = list(visible = FALSE),
                                annotations = list(list(text = "No identifications for this protein in this sample!",
                                                        x = 0.5, y = 0.5, xref = "paper", yref = "paper", showarrow = FALSE))))
      }
      return(p)
    })
    output$protComment <- shiny::renderUI(make_comment_ui(MYPROT()))
    if (peptidoTst) {
      output$protPep <- shiny::renderUI({ make_smpl_tbl_ui(tab = "All peptidoforms", filt = MYPROT()) })
    }
    if ((cov_ON || cov3d_ON) && (length(allProt) > 1L)) {
      shiny::observeEvent(input$myProtein, {
        prtNow <- MYPROT()
        prtNew <- input$myProtein
        if (prtNew != prtNow) {
          pdbNow <- COV3D_PDB()
          pdbsNow <- sort(cov3d_PDBs[[prtNow]])
          pdbsNew <- sort(cov3d_PDBs[[prtNew]])
          tst1 <- c(!pdbNow %in% pdbsNew,
                    !identical(pdbsNew, pdbsNow))
          if (tst1[1L]) {
            COV3D_PDB(COV3D_PDB_dflts()[prtNew]) # We update the value, not the default (since we selected a PDB, not a sample)
          }
          if (any(tst1)) { # Only update the select input if necessary
            shiny::updateSelectInput(inputId = "cov3D_PDB",
                                     choice = pdbsNew,
                                     selected = COV3D_PDB())
          }
          #
          smplNow <- COV3D_SMPL()
          smplsNow <- sort(cov3d_PDBs[[prtNow]][[COV3D_PDB()]])
          smplsNew <- sort(cov3d_PDBs[[prtNew]][[COV3D_PDB()]])
          tst1 <- c(!smplNow %in% smplsNew,
                    !identical(smplsNew, smplsNow))
          if (tst1[1L]) {
            COV3D_SMPL(COV3D_SMPL_dflts()[[prtNew]][COV3D_PDB()]) # We update the value, not the default (since we selected a PDB, not a sample)
          }
          if (any(tst1)) { # Only update the select input if necessary
            shiny::updateSelectInput(inputId = "cov3D_Smpl",
                                     choice = smplsNew,
                                     selected = COV3D_SMPL())
          }
          output$cov3D_Plot <- make3DcovPlot()
          MYPROT(prtNew)
        }
      })
    }
    if (length(myExp) > 1L) { shiny::observeEvent(input$mySample, { SAMPLE(input$mySample) }) }
  }
  shiny::observeEvent(input$QC, {
    output$QCplotLy <- plotly::renderPlotly(QC_plotLys[[input$QC]])
    output$QCtxt <- shiny::renderUI(make_comment_ui(input$QC))
  })
  shiny::observeEvent(input$MatMet_SamplePrep, {
    txt <- matmethTxt; txt[matmethSec2Nm$Section[1L]] <- input$MatMet_SamplePrep
    assign("matmethTxt", txt, envir = .GlobalEnv)
  })
  shiny::observeEvent(input$MatMet_LCMS, {
    txt <- matmethTxt; txt[matmethSec2Nm$Section[2L]] <- input$MatMet_LCMS
    assign("matmethTxt", txt, envir = .GlobalEnv)
  })
  shiny::observeEvent(input$MatMet_DataAnalysis, {
    txt <- matmethTxt; txt[matmethSec2Nm$Section[3L]] <- input$MatMet_DataAnalysis
    assign("matmethTxt", txt, envir = .GlobalEnv)
  })
  # ------------------------------------------------------------------------------
  # Export writes one static, table-free file per section (via build_section(),
  # which calls the make_*_tab functions with shiny = FALSE, tables = FALSE),
  # instead of one combined file previously
  # ------------------------------------------------------------------------------
  shiny::observeEvent(input$xprtBtn, {
    assign("allComments", ALLCOMMENTS(), envir = .GlobalEnv)
    # lapply(names(allComments), \(id) {
    #   id_ <- paste0("comment_", safe_id(id))
    #   print(paste0(id, " = ", input[[id_]], " | ", allComments[id]))
    # })
    XPRTMSG(shiny::em("Exporting .html report(s), this will take a few minutes...", style = "color:green", .noWS = "outside"))
    later::later(\() {
      # Commented attempt at parallelization: this won't work!
      # We are already expending time in this session to reload the plotly widget lists stored as .RDS, and these are massive.
      # We risk not saving much time AND exploding our RAM usage beyong possible.
      # source(parSrc)
      # parallel::clusterExport(parClust, obj2Xport, envir = environment()) # This would have been insufficient, we need to export more objects
      # invisible(parallel::parLapply(parClust, sections, \(sec) {
      #   page <- htmltools::browsable(build_section(sec))
      #   htmltools::save_html(page, sec$file, libdir = "lib")
      # }))
      cat("Writing html report pages:\n")
      for (sec in sections) { #sec <- sections[1L]
        cat(" -", sec$file, "\n")
        page <- htmltools::browsable(build_section(sec))
        htmltools::save_html(page, sec$file, libdir = "lib")
      }
      assign("appRunTst", TRUE, envir = .GlobalEnv)
      shiny::stopApp()
    }, 0.1)
  })
  session$onSessionEnded(\() { shiny::stopApp() })
}
runKount <- 0L
if (exists("appRunTst")) { rm(appRunTst) }
while ((!runKount) || (!exists("appRunTst")) || (!all(file.exists(sectionFiles)))) {
  g <- shiny:::.globals
  g$appState <- NULL
  eval(parse(text = run_App), envir = .GlobalEnv)
  shinyCleanup()
  runKount <- runKount + 1L
}

# Make each file fully portable (embed its local lib/ assets), then clean up
# ==========================================================================
cat("Embedding dependencies...\n")
source(parSrc)
parallel::clusterExport(parClust, "wd", envir = environment())
invisible(parallel::parLapply(parClust, sectionFiles, embed_assets))
R.utils::removeDirectory(paste0(wd, "/lib"), TRUE, FALSE)

# Save the final materials and methods to a local file
# ====================================================
cat("Writing materials and methods file...\n")
# - Update default values - commented, now this is controlled in how matmethTxt is initialized
MatMetCalls$Texts$WetLab <- matmethTxt["Samples preparation"]
MatMetCalls$Texts$LCMS <- matmethTxt["LC-MS/MS analysis"]
MatMetCalls$Texts$DatAnalysis <- unlist(strsplit(matmethTxt["Data analysis"], "\n"))
# - Word formatting styles (package used = officer):
WrdFrmt <-list()
WrdFrmt$Main_title <- officer::fp_text(bold = TRUE, font.family = "Calibri", font.size = 12L, underlined = TRUE) # For Main title
WrdFrmt$Section_title <- officer::fp_text(bold = TRUE, font.family = "Calibri") # For section title
WrdFrmt$Section_title_ital <- officer::fp_text(bold = TRUE, italic = TRUE, font.family = "Calibri") # For italic title
WrdFrmt$Body_text <- officer::fp_text(font.family = "Calibri") # For normal body text
WrdFrmt$Body_text_ital <- officer::fp_text(italic = TRUE, font.family = "Calibri") # For italic body text
WrdFrmt$Body_text_under <- officer::fp_text(underlined = TRUE, font.family = "Calibri") # For underlined body text
WrdFrmt$Template_text <- officer::fp_text(font.family = "Calibri", color = "red") # For empty template body text
WrdFrmt$just <- officer::fp_par(text.align = "justify")
WrdFrmt$left <- officer::fp_par(text.align = "left")
# - Parse
setwd(wd)
tmp <- paste0("MatMet <- ", unlist(MatMetCalls$Calls))
tmpSrc <- paste0(wd, "/tmp.R")
#rstudioapi::documentOpen(tmpSrc)
write(tmp, tmpSrc)
MatMetFl <- paste0(wd, "/Materials and methods_WIP.docx")
tst <- try({
  source(tmpSrc)
  MatMet %<o% MatMet
  print(MatMet, target = MatMetFl)
}, silent = TRUE)
if (inherits(tst, "try-error")) {
  warning("Couldn't write materials and methods template, investigate...")
}
unlink(tmpSrc)
#system(paste0("open \"", tst, "\""))

source(bckpSrc)

cat("Done!\n\n")

# try({
#   rm(ggQuantLy, plotLeatMaps, dimRedPlotLy, plotly_Venn, QC_plotLys)
# }, silent = TRUE)
