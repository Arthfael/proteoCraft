######################
### Start analysis ###
######################

if (!exists("renv")) { renv %<o% FALSE }

# dflt <- "My_latest_proteomics_dataset"
# if (exists("dtstNm")) { dflt <- dtstNm }
# dtstNm %<o% svDialogs::dlg_input("Enter a name for this project or analysis:", dflt)$res
if (!exists("dtstNm")) { dtstNm <- "My_latest_proteomics_dataset" }
dtstNm %<o% dtstNm

# From now on we will set seed to avoid results reproducibility issues
if (!exists("mySeed")) { mySeed <- 1234567 }
# Ultimately this should be made a user-defined input in the App below and be written into dataset details
mySeed %<o% mySeed

# Define input, output, project folder etc...
N.tot <- parallel::detectCores()
if (!exists("N.clust")) { N.clust <- max(c(round(N.tot*0.95)-1L, 1L)) }
if (!exists("writeRaws")) { writeRaws <- TRUE }
if (!exists("writeSearch")) { writeSearch <- TRUE }
if (!exists("splitByOrg")) { splitByOrg <- FALSE }

ObjNm <- "ProcessedByUs"
if (!exists(ObjNm)) {
  if ((scrptType == "withReps") && ReUseAnsw && (ObjNm %in% AllAnsw$Parameter)) {
    ProcessedByUs <- AllAnsw$Value[[match(ObjNm, AllAnsw$Parameter)]]
  } else {
    ProcessedByUs <- TRUE
  }
}
ProcessedByUs %<o% as.logical(ProcessedByUs)
if (is.na(ProcessedByUs)) { ProcessedByUs <- TRUE }
if (scrptType == "withReps") {
  AllAnsw <- AllAnsw[AllAnsw$Parameter != ObjNm, , drop = FALSE]
  if ((!is.null(AllAnsw)) && nrow(AllAnsw)) {
    tmp <- AllAnsw[1L, , drop = FALSE]
    tmp[, c("Parameter", "Message")] <- c(ObjNm, "No questions asked!")
    tmp$Value <- list(get(ObjNm))
    m <- match(ObjNm, AllAnsw$Parameter)
    if (is.na(m)) { AllAnsw <- rbind(AllAnsw, tmp) } else { AllAnsw[m,] <- tmp }
  }
}

N.clust %<o% N.clust
writeRaws %<o% writeRaws
writeSearch %<o% writeSearch
ProcessedByUs %<o% ProcessedByUs
splitByOrg %<o% splitByOrg

scrptPaths <- setNames(ScriptPath,
                       c("Replicates",
                         "No replicates")[match(scrptType, c("withReps", "noReps"))])
WorkFlows %<o% eval(parse(text = sub("^###-\\|-### *Workflows: *", "",
                                     grep("^###-\\|-### *Workflows: *",
                                          readr::read_lines(ScriptPath), value = TRUE))),
                    envir = .GlobalEnv)
stopifnot(length(WorkFlows) > 0L) # This would mean that when ScriptPath was captured we had the wrong script open in the RStudio window!
#
srchSoft_asDir <- c("MaxQuant", "DiaNN", "FragPipe")
srchSoftOpt <- c(srchSoft_asDir,
                 "Proteome Discoverer", "Spectronaut", "alphaDIA", "Peaks", "Scaffold", "Sage", "Skyline")
SearchSoftware %<o% setNames(gsub(" ", "", toupper(srchSoftOpt)),
                             srchSoftOpt)
#
# In case they do not exist yet:
RPath %<o% as.data.frame(library()$results)
RPath <- normalizePath(RPath$LibPath[match("proteoCraft", RPath$Package)], winslash = "/")
libPath %<o% paste0(RPath, "/proteoCraft")
#
locDirsFl2 <- paste0(homePath, "/Default_locations.xlsx")
flTst <- file.exists(locDirsFl2)
if (!flTst) { file.copy(paste0(RPath, "/proteoCraft/extdata/Default_locations.xlsx"), locDirsFl2) }
dirTbl <- openxlsx2::read_xlsx(locDirsFl2)
if (is.na(dirTbl$Path[match("Temporary folder", dirTbl$Folder)])) {
  dirTbl$Path[match("Temporary folder", dirTbl$Folder)] <- homePath
  wb <- openxlsx2::wb_workbook()
  wb <- openxlsx2::wb_add_worksheet(wb, "Default_folders")
  nr <- nrow(dirTbl)
  nc <- ncol(dirTbl)
  wb <- openxlsx2::wb_add_data_table(wb, "Default_folders",
                                     dirTbl, table_style = "TableStyleMedium5")
  wb <- openxlsx2::wb_add_font(wb, "Default_folders",
                               openxlsx2::wb_dims(1L, 1L:nc),
                               bold = TRUE, underline = "single")
  wb <- openxlsx2::wb_add_font(wb, "Default_folders",
                               openxlsx2::wb_dims(1L:nr + 1L, match("Path", colnames(dirTbl))),
                               name = "Consolas", italic = TRUE)
  wb <- openxlsx2::wb_add_font(wb, "Default_folders",
                               openxlsx2::wb_dims(1L:nr + 1L, match("Help", colnames(dirTbl))),
                               italic = TRUE)
  wb <- openxlsx2::wb_add_cell_style(wb, "Default_folders",
                                     openxlsx2::wb_dims(1L:(nr+1L), 1L:nc),
                                     horizontal = "left", vertical = "top", wrap_text = TRUE)
  wb <- openxlsx2::wb_set_col_widths(wb, "Default_folders",
                                     match(c("Folder", "Path", "Help"), colnames(dirTbl)),
                                     c(25L, 60L, 150L))
  openxlsx2::wb_save(wb, locFile2, TRUE)
  #openxlsx2::xl_open(locFile)
}
m <- match(c("Search folder", "Results delivery folder", "Archive folder"), dirTbl$Folder)
dirTbl2 <- setNames(dirTbl$Path[m], paste0(dirTbl$Folder[m], " (", dirTbl$Path[m], ")"))
dirTbl2 <- c(dirTbl2, shinyFiles::getVolumes()()) # this makes the directory at the base of your computer.
if (exists("inDirs")) {
  tst <- vapply(dirTbl2, \(rt) {
    sum(vapply(inDirs, \(indir) {
      grepl(topattern(rt), indir)
    }, TRUE)) > 0L
  }, TRUE)
  dirTbl2 <- c(dirTbl2[tst][order(nchar(dirTbl2[tst]), decreasing = TRUE)],
               dirTbl2[!tst])
}
if (!exists("WhoAmI")) { WhoAmI <- Sys.getenv("USERNAME") }
#
# outRoot <- dirTbl2[c(grep("^Results delivery folder ", names(dirTbl2)),
#                      grep("^Archive folder ", names(dirTbl2)),
#                      grep("^Results delivery folder |^Archive folder ", names(dirTbl2), invert = TRUE))]
if ((!exists("WorkFlow")) || is.null(WorkFlow) || (length(WorkFlow) != 1L) || (!WorkFlow %in% c(WorkFlows, names(WorkFlows)))) {
  WorkFlow <- WorkFlows[1L]
} else {
  #if (scrptType == "withReps") { # Commented because this should apply to both, if incorrect change to if (scrptType == "noReps") {
  if ((!WorkFlow %in% WorkFlows) && (WorkFlow %in% names(WorkFlows))) {
    WorkFlow <- WorkFlows[WorkFlow]
  } # Because I was stupid when I created Workflow and Workflows
  # The former matches a name, not a value, of the latter
  if (!WorkFlow %in% WorkFlows) { WorkFlow <- WorkFlows[1L] }
  #}
}
#
if (exists("inDirs")) {
  inDirs <- inDirs[dir.exists(inDirs)]
  if (!length(inDirs)) { rm(inDirs) }
}
dfltDir <- !exists("inDirs")
if (dfltDir) {
  inDirs <- dirTbl2[grep("^Search folder ", names(dirTbl2))[1L]]
}
defRt <- dirTbl2[match(sub("/.*", "/", dirTbl2[grep("^Search folder ", names(dirTbl2))]), dirTbl2)]
#
scriptPar <- readr::read_lines(ScriptPath)
scriptPar <- gsub("^###-\\|-### *", "", grep("^###-\\|-### *", scriptPar, value = TRUE))
appNm <- "Start analysis"
dtstNm2 <- gsub(":|\\*|\\?|<|>|\\||/", "-", dtstNm)
updtType <- \(searchDirs, default = NULL, data = inputTbl) {
  vapply(searchDirs, \(dr) {
    if ((!dir.exists(dr)) && (file.exists(dr))) {
      return(data$`Search engine`[match(dr, data$Value)])
    }
    if (is.null(default) || (!default %in% srchSoftOpt)) {
      fls <- list.files(dr)
      tsv2txt <- length(grep("\\.tsv$", fls))/length(grep("\\.txt$", fls))
      default <- c(FALSE,
                   length(grep("\\.log\\.txt$", fls)) > 0L,
                   length(grep("\\.fp-manifest$", fls)) > 0L,
                   length(grep("\\.xlsx$", fls)) > 0L)
      if (!sum(default)) { default[1L] <- TRUE }
      if (sum(default) > 1L) {
        w <- which(default)
        default[w[2L:length(w)]] <- FALSE
      }
      default <- srchSoftOpt[default]
    }
    return(default[1L])
  }, "")
}
if ((!exists("SearchSoft")) || (sum(!SearchSoft %in% names(SearchSoftware))) || (length(SearchSoft) != length(inDirs))) {
  SearchSoft <- updtType(inDirs)
}
nr0 <- length(inDirs)
dataType %<o% setNames(
  if (exists("isDIA") && (length(isDIA) ==  length(SearchSoft))) {
    c("DDA", "DIA")[isDIA+1L]
  } else if (dfltDir) { "DDA" } else {
    vapply(SearchSoft, \(x) {
      switch(x,
             MaxQuant = "detect",           # We parse the mqpar.xml file
             DiaNN = "DIA",                 # For now; right now DiaNN can analyze DDA but not quantitatively
             FragPipe = "detect",           # We parse the workflow file
             `Proteome Discoverer` = "DDA", # We have an old parser but no Load_PSMs_PD source for now
             Spectronaut = "DIA",           # For now, we have an untested parser ...
             alphaDIA = "DIA",              # For now, we have an untested parser ...
             Peaks = "DDA",                 # I hope to add a parser one day...
             Scaffold = "DDA",              # I hope to add a parser one day...
             Sage = "DDA",                  # I hope to add a parser one day...
             SkyLine = "DDA"                # Probably never going to be used: we do have a parser, but do not plan to integrate it in these workflows anytime soon...
      )
    }, "")
  }, inDirs)

inputTbl <- data.frame("Input search results" = rep("", nr0),
                       "Value" = inDirs,
                       "Search engine" = SearchSoft,
                       "Data type" = dataType,
                       "Type" = c("table", "folder")[(SearchSoft %in% c("MaxQuant", "DiaNN", "FragPipe")) + 1L],
                       "Remove" = "",
                       check.names = FALSE,
                       row.names = NULL)
nr0 <- nrow(inputTbl)
rng0 <- 1L:nr0
rng0_Chr <- as.character(rng0)
inputTbl2 <- inputTbl
inputTbl2$`Input search results` <- vapply(rng0, \(i) { #i <- 1L
  id <- paste0("selectMe___", rng0_Chr[i])
  as.character(shiny::actionButton(id, paste0("Select ", inputTbl2$Type[i])))
}, "")
inputSlct <- \(i, data = inputTbl, opt = srchSoft_asDir) {
  stopifnot(nrow(data) > 0L)
  if (missing(i)) { i <- 1L:nrow(data) }
  vapply(i, \(j) { #j <- 2L
    typ <- data$"Type"[j]
    val <- data$"Search engine"[j]
    return(
      if (typ == "table") {
        as.character(shiny::em(val))
      } else {
        paste0("<select id=\"searchSoft___", as.character(j),
               "\" style=\"width:150px;\">", paste0("<option value=\"", opt, "\"",
                                                    c("", " selected")[(opt == val)+1L],
                                                    ">", opt, "</option>", collapse = ""), "</select>")
      }
    )
  }, "")
}
methSlct <- \(i, data = inputTbl, opt = c("DDA", "DIA")) {
  stopifnot(nrow(data) > 0L)
  if (missing(i)) { i <- 1L:nrow(data) }
  vapply(i, \(j) { #j <- 2L
    srch <- data$"Search engine"[j]
    val <- data$"Data type"[j]
    return(
      if (srch %in% c("MaxQuant", "FragPipe")) {
        as.character(shiny::em("detect"))
      } else if (srch %in% c("DiaNN", "Spectronaut", "alphaDIA")) {
        as.character(shiny::em("DIA"))
      } else {
        paste0("<select id=\"acqMeth___", as.character(j),
               "\" style=\"width:100px;\">", paste0("<option value=\"", opt, "\"",
                                                    c("", " selected")[(opt == val)+1L],
                                                    ">", opt, "</option>", collapse = ""), "</select>")
      }
    )
  }, "")
}
inputTbl2$"Search engine" <- inputSlct(1L:nr0)
inputTbl2$"Data type" <- methSlct(1L:nr0)
inputTbl2$Remove <- vapply(paste0("removeMe___", rng0_Chr), \(id) {
  as.character(shiny::actionButton(id, "Remove dataset"))
}, "")
i_rmv <- match("Remove", colnames(inputTbl2))
colnames(inputTbl2)[i_rmv] <- ""
#
ui <- shiny::shinyUI(
  shiny::fluidPage(
    shinyjs::useShinyjs(),
    shinyWidgets::setBackgroundColor( # Doesn't work
      color = c(#"#F8F8FF",
        "#EBEFF7"),
      gradient = "linear",
      direction = "bottom"
    ),
    shinyjs::extendShinyjs(text = jsFun$toggle_full_screen,
                           functions = c("toggleFullScreen")),
    shiny::tags$head(shiny::tags$style(shiny::HTML("table {table-layout: fixed;"))), # So table widths can be properly adjusted!
    shiny::titlePanel(shiny::tag("u", "Start analysis"),
                      appNm),
    shiny::mainPanel(
      shiny::sidebarLayout(
        shiny::sidebarPanel(
          shiny::textInput("Who", "Enter your name?", WhoAmI, "100%"),
          shiny::h5(shiny::em("For traceability only: your name will be written into a tab of the output Excel table created by this workflow, so as to keep a trace of who ran their analysis.")),
          shiny::br(),
          shiny::textInput("dtstNm", "Enter a name for this project or analysis:", dtstNm, "100%"),
          shiny::br(),
          shiny::uiOutput("Workflows"),
          shiny::numericInput("vCPUs", "Number of available vCPUs (threads):", N.clust, 1L,  N.clust, 1L),
          shiny::numericInput("Seed", "Set a seed for reproducible random processes:", mySeed, -Inf, Inf, 1L),
          shiny::br(),
          shiny::br()
        ),
        shiny::mainPanel(
          shiny::br(),
          #shiny::actionButton("indir", "Select input directory"),
          shiny::h4(shiny::strong("INPUTS")),
          shiny::br(),
          shiny::h5("Select output data from a supported search engine:"),
          DT::DTOutput("inDirs"),
          shiny::actionButton("addBtn", shiny::HTML("+ add input<br>folder"), style = "line-height: 1;"),
          shiny::actionButton("addPD", shiny::HTML("+ add Proteome Discoverer<br>PSMs table"), style = "line-height: 1;"),
          shiny::actionButton("addSN", shiny::HTML("+ add Spectronaut<br>PSMs table"), style = "line-height: 1;"),
          shiny::actionButton("addAlphaDIA", shiny::HTML("+ add alphaDIA<br>PSMs table"), style = "line-height: 1;"),
          # shiny::actionButton("addPeaks", shiny::HTML("+ add Peaks<br>PSMs table"), style = "line-height: 1;"),
          # shiny::actionButton("addScaffold", shiny::HTML("+ add Scaffold<br>PSMs table"), style = "line-height: 1;"),
          # shiny::actionButton("addSage", shiny::HTML("+ add Sage<br>PSMs table"), style = "line-height: 1;"),
          # shiny::actionButton("addSL", shiny::HTML("+ add Skyline<br>PSMs table"), style = "line-height: 1;"),
          shiny::br(),
          shiny::em("For MaxQuant, DiaNN and FragPipe, select an output folder containing appropriate data."), shiny::br(),
          shiny::em("---> a MaxQuant .../combined/txt folder containing at least evidence.txt, with a mqpar.xml at the expected relative location."), shiny::br(),
          shiny::em("---> a DiaNN output folder, including the .parquet or .tsv report and the .log.txt file."), shiny::br(),
          shiny::em("---> a FragPipe output folder, including psm.tsv table(s) as well as .workflow and .fp-manifest files."), shiny::br(),
          shiny::em("DDA/DIA parameters and the location of fasta(s) are read from the corresponding parameter file."), shiny::br(), shiny::br(),
          shiny::em("Other software: select directly a PSMs table export, then if applicable select DDA or DIA."), shiny::br(),
          shiny::em("You will be able to add any fastas at a later stage."), shiny::br(),
          shiny::br(),
          shiny::column(4L,
                        shiny::checkboxInput("writeRaws", "Copy raw files to delivery folder?", writeRaws)),
          shiny::column(4L,
                        shiny::checkboxInput("writeSearch", "Copy search results to delivery folder?", writeSearch)),
          shiny::column(4L,
                        shiny::checkboxInput("ProcessedByUs", "Attempt to write interactively a template sample prep text?", ProcessedByUs)),
          shiny::br(),
          if (grepl("_PG_", scrptTypeFull)) {
            shiny::column(4L,
                          shiny::checkboxInput("splitByOrg", "Enforce single species per Protein Group?", splitByOrg))
          },
        )),
      shiny::br(),
      shiny::em("Once you are finished, click "),
      shinyWidgets::actionBttn("saveBtn", "Save", icon = shiny::icon("save"), color = "success", style = "pill"),
      shiny::em(" to continue."),
      shiny::br(),
      shiny::em("Saving is only possible once:"),
      shiny::br(),
      shiny::em(" - a valid dataset name is entered,"),
      shiny::br(),
      shiny::em(" - valid in- and output directories are selected."),
      shiny::br()
    )))
#eval(parse(text = run_App), envir = .GlobalEnv)
slctDataset <- expression({
  dat <- INPUTTBL()
  nr <- nrow(dat)
  rg <- 1L:nr
  drs <- sub("/[^/]+$", "", dat$Value)
  dflt <- drs[i]
  if (any(!length(dflt), is.na(dflt), is.null(dflt), !dir.exists(dflt))) {
    drs0 <- drs[base::setdiff(rg, i)]
    drs0 <- drs0[dir.exists(drs0)]
    dflt <- if (length(drs0)) { rev(drs0)[1L] } else { "C:/" }
  }
  typeTst <- dat$Type[i] == "folder"
  if (typeTst) {
    myInput <- rstudioapi::selectDirectory(paste0("Select ",
                                                  c("", "additional ")[(i > 1L) + 1L],
                                                  "input folder"),
                                           path = dflt)
  } else {
    myInput <- rstudioapi::selectFile(paste0("Select ",
                                             c("", "additional ")[(i > 1L) + 1L],
                                             dat$"Search engine"[i], " input PSMs table"),
                                      path = dflt)
  }
  if (!is.null(myInput)) {
    myTst <- if (typeTst) { dir.exists(myInput) } else { file.exists(myInput) }
    if (myTst) {
      if (myInput %in% dat$Value) {
        warning(paste0("You already selected this ", c("table", "directory")[typeTst+1L], "! Ignoring..."))
      } else {
        dat2 <- INPUTTBL2()
        dat$Value[i] <- dat2$Value[i] <- myInput
        if (typeTst) {
          dat$"Search engine"[i] <- updtType(myInput)
        }
        INPUTTBL(dat)
        assign("inputTbl", dat, envir = .GlobalEnv)
        rng2 <- 1L:nrow(dat2)
        dat2$"Search engine" <- inputSlct(rng2, dat)
        dat2$"Data type" <- methSlct(rng2, dat)
        INPUTTBL2(dat2)
        assign("inputTbl2", dat2, envir = .GlobalEnv)
      }
    }
  } else if (nuRow) { eval(rmvDataSet) }
  output$inDirs <- updt_inDirs()
})
#eval(parse(text = run_App), envir = .GlobalEnv)
srchSoft <- expression({
  #cat("Updating software...\n")
  dat <- INPUTTBL()
  if ("" %in% colnames(dat)) { stop() }
  dat$"Search engine"[i] <- evnt$value
  INPUTTBL(dat)
  assign("inputTbl", dat, envir = .GlobalEnv)
  dat2 <- INPUTTBL2()
  dat2$"Search engine"[i] <- inputSlct(i, dat)
  INPUTTBL2(dat2)
  assign("inputTbl2", dat2, envir = .GlobalEnv)
  output$inDirs <- updt_inDirs()
})
#eval(parse(text = run_App), envir = .GlobalEnv)
rmvDataSet <- expression({
  #cat("Removing dataset...\n")
  dat <- INPUTTBL()
  if ("" %in% colnames(dat)) { stop() }
  nr <- nrow(dat)
  stopifnot(i %in% 1L:nr)
  w <- base::setdiff(1L:nr, i)
  if (length(w)) { # Can't remove all!!!
    dat <- dat[w,]
    INPUTTBL(dat)
    assign("inputTbl", dat, envir = .GlobalEnv)
    dat2 <- INPUTTBL2()[w,]
    nr2 <- nrow(dat2)
    rng2 <- 1L:nr2
    # Re-generate table with IDs from updated row position
    dat2$`Input search results` <- vapply(rng2, \(x) { #i <- 1L
      as.character(shiny::actionButton(paste0("selectMe___", as.character(x)), paste0("Select ", dat2$Type[x])))
    }, "")
    dat2$"Search engine" <- inputSlct(rng2, dat)
    dat2$"Data type" <- methSlct(rng2, dat)
    dat2[[i_rmv]] <- vapply(paste0("removeMe___", as.character(rng2)), \(id) {
      as.character(shiny::actionButton(id, "Remove dataset"))
    }, "")
    INPUTTBL2(dat2)
    assign("inputTbl2", dat2, envir = .GlobalEnv)
    output$inDirs <- updt_inDirs()
  }
})
addDataset <- expression({
  #cat("Adding dataset...\n")
  dat <- INPUTTBL()
  if ("" %in% colnames(dat)) { stop() }
  dat2 <- INPUTTBL2()
  wF <- which(dat$Type == "folder")
  srch <- if (length(wF)) { rev(dat$"Search engine"[wF])[1L] } else { "MaxQuant" }
  nr <- nrow(dat)
  i <- nr+1L
  iChr <- as.character(i)
  ngn <- switch(id,
                addBtn = srch,
                addPD = "Proteome Discoverer",
                addSN = "Spectronaut",
                addAlphaDIA = "alphaDIA",
                addPeaks = "Peaks",
                addScaffold = "Scaffold",
                addSage = "Sage",
                addSL = "Skyline")
  datDflt <- data.frame("Input search results" = "",
                        "Value" = NA_character_,
                        "Search engine" = ngn,
                        "Data type" = "?",
                        "Type" = c("table", "folder")[(id == "addBtn")+1L],
                        "Remove" = "",
                        check.names = FALSE,
                        row.names = NULL)
  dat <- rbind(dat, datDflt)
  INPUTTBL(dat)
  assign("inputTbl", dat, envir = .GlobalEnv)
  datDflt$Value <- ""
  datDflt2 <- datDflt
  datDflt2$"Input search results" <- as.character(shiny::actionButton(paste0("selectMe___", iChr),
                                                                      paste0("Select ", datDflt2$Type)))
  datDflt2$Remove <- as.character(shiny::actionButton(paste0("removeMe___", iChr), "Remove dataset"))
  colnames(datDflt2)[i_rmv] <- ""
  dat2 <- rbind(dat2, datDflt2)
  rng2 <- 1L:nrow(dat2)
  dat2$"Search engine" <- inputSlct(rng2, dat)
  dat2$"Data type" <- methSlct(rng2, dat)
  INPUTTBL2(dat2)
  assign("inputTbl2", dat2, envir = .GlobalEnv)
  output$inDirs <- updt_inDirs()
  nuRow <- TRUE
  eval(slctDataset)
})
acqType <- expression({
  #cat("Updating acquisition type...\n")
  dat <- INPUTTBL()
  if ("" %in% colnames(dat)) { stop() }
  dat$"Data type"[i] <- evnt$value
  INPUTTBL(dat)
  assign("inputTbl", dat, envir = .GlobalEnv)
  dat2 <- INPUTTBL2()
  dat2$"Data type"[i] <- methSlct(i, dat)
  INPUTTBL2(dat2)
  assign("inputTbl2", dat2, envir = .GlobalEnv)
  output$inDirs <- updt_inDirs()
})

#eval(parse(text = run_App), envir = .GlobalEnv)
server <- shiny::shinyServer(\(input, output, session) {
  WHO <- shiny::reactiveVal(WhoAmI)
  USECUST <- shiny::reactiveVal(FALSE)
  DATASETNAME <- shiny::reactiveVal(dtstNm)
  INPUTTBL <- shiny::reactiveVal(inputTbl)
  INPUTTBL2 <- shiny::reactiveVal(inputTbl2)
  # Non-reactive values
  wrkFlws <- setNames(WorkFlows, NULL)
  wrkFlw <- setNames(WorkFlow, NULL)
  #
  # Reactive functions to update UI
  updt_inDirs <- \(reactive = TRUE) {
    if (reactive) { dat2 <- INPUTTBL2() } else { dat2 <- inputTbl2 }
    dat2$Type <- NULL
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
                                         columnDefs = list(list(width = "100px", targets = c(0L, 3L)),
                                                           list(width = "400px", className = "dt-body-left", targets = 1L),
                                                           list(width = "200px", targets = 2L),
                                                           list(width = "75px", targets = 4L)),
                                         scrollX = FALSE))
    dat2 <- DT::formatStyle(dat2,
                            columns = 2L, # Here somehow this is 1:N, not 0:(N-1) as in columnDefs... "Goddamnit! I hate this hacker crap!"
                            `font-size` = "11px",
                            `white-space` = "normal",
                            `word-wrap` = "break-word")
    return(DT::renderDT({ dat2 }, FALSE))
  }
  # Event observers
  shiny::observeEvent(input$dt_event, {
    evnt <- input$dt_event
    id <- evnt$id
    iChr <- sub(".*___", "", id)
    i <- as.integer(iChr)
    root <- sub("___.*", "", id)
    if (evnt$type == "button") {
      # Select input directory or file
      if (root == "selectMe") { nuRow <- FALSE; eval(slctDataset) }
      # Remove a row?
      if (root == "removeMe") { eval(rmvDataSet) }
    }
    if (evnt$type == "select") {
      # Assign row a search software
      if (root == "searchSoft") { eval(srchSoft) }
      # Assign row an acquisition type
      if (root == "acqMeth") { eval(acqType) }
    }
  })
  # Add a new dataset
  sapply(paste0("add", c("Btn", "PD", "SN", "AlphaDIA"#, "Peaks", "Scaffold", "Sage", "SL"
                         )), \(id) {
    shiny::observeEvent(input[[id]], { eval(addDataset) })
  })
  #
  # Initial UI renders
  output$inDirs <- updt_inDirs(reactive = FALSE)
  output$Workflows <- shiny::renderUI({
    lst <- vector("list", 1L)
    lst[[1L]] <- list(shiny::selectInput("Workflow",
                                         "Select data analysis workflow",
                                         wrkFlws,
                                         wrkFlw,
                                         width = "100%"))
    return(lst)
  })
  #
  # Observers
  shiny::observeEvent(input$Who, { WHO(input$Who) })
  shiny::observeEvent(input$Workflow, { assign("WorkFlow", input$Workflow, envir = .GlobalEnv) })
  #
  shiny::observeEvent(input$dtstNm, {
    if (nchar(input$dtstNm)) {
      DATASETNAME(input$dtstNm)
      dat <- INPUTTBL()
      if (length(sum(dir.exists(dat$Value) | file.exists(dat$Value)))) { shinyjs::enable("saveBtn") } else { shinyjs::disable("saveBtn") }
    } else { shinyjs::disable("saveBtn") }
  })
  #
  shiny::observeEvent(input$vCPUs, {
    assign("N.clust", input$vCPUs, envir = .GlobalEnv)
  })
  shiny::observeEvent(input$writeRaws, {
    #updt_OutDr()
    assign("writeRaws", input$writeRaws, envir = .GlobalEnv)
  })
  shiny::observeEvent(input$Seed, {
    #updt_OutDr()
    assign("mySeed", input$Seed, envir = .GlobalEnv)
  })
  shiny::observeEvent(input$writeSearch, {
    assign("writeSearch", input$writeSearch, envir = .GlobalEnv)
  })
  shiny::observeEvent(input$ProcessedByUs, {
    assign("ProcessedByUs", input$ProcessedByUs, envir = .GlobalEnv)
    ObjNm <- "ProcessedByUs"
    if ((scrptType == "withReps") && ReUseAnsw && (ObjNm %in% AllAnsw$Parameter)) {
      AllAnsw <- AllAnsw[AllAnsw$Parameter != ObjNm, , drop = FALSE]
      tmp <- AllAnsw[1L, , drop = FALSE]
      tmp[, c("Parameter", "Message")] <- c(ObjNm, msg)
      tmp$Value <- list(get(ObjNm))
      m <- match(ObjNm, AllAnsw$Parameter)
      if (is.na(m)) { AllAnsw <- rbind(AllAnsw, tmp) } else { AllAnsw[m,] <- tmp }
      assign("AllAnsw", input$AllAnsw, envir = .GlobalEnv)
    }
  })
  shiny::observeEvent(input$splitByOrg, {
    assign("splitByOrg", input$splitByOrg, envir = .GlobalEnv)
  })
  shiny::observeEvent(input$saveBtn, {
    WhoAmI <- WHO()
    if (WhoAmI == "Your name here") { WhoAmI <- NA_character_ }
    assign("WhoAmI", WhoAmI, envir = .GlobalEnv)
    assign("dtstNm", DATASETNAME(), envir = .GlobalEnv)
    assign("WorkFlow", input$Workflow, envir = .GlobalEnv)
    assign("inputTbl", INPUTTBL(), envir = .GlobalEnv)
    assign("inDirs", inputTbl$Value, envir = .GlobalEnv)
    assign("SearchSoft", inputTbl$"Search engine", envir = .GlobalEnv)
    shiny::stopApp()
  })
  shiny::observeEvent(input$cancel, { shiny::stopApp() })
  session$onSessionEnded(\() { shiny::stopApp() })
})
g <- shiny:::.globals
g$appState <- NULL
eval(parse(text = run_App), envir = .GlobalEnv)
shinyCleanup()
#
inDirs <- gsub("/+", "/", inDirs)
#
tst <- gsub("[^A-Za-z0-9]", "", unlist(sapply(c(dtstNm, inDirs), strsplit, "/")))
tst <- sum(vapply(tst, TeachingDemos::char2seed, 1, set = FALSE))
tst2 <- lapply(unlist(strsplit(WhoAmI, " +")), \(x) {
  x <- unlist(strsplit(x, ""))
  return(x[1L:(min(c(2, length(x))))])
})
tst2 <- c(vapply(tst2, \(x) { x[[1L]] }, ""),
          vapply(tst2, \(x) { if (length(x) >= 2L) { x[[2L]] } else { NA } }, ""))
tst2 <- tst2[!is.na(tst2)]
tst2 <- paste(tst2[1L:(min(c(2L, length(tst2))))], collapse = "")
tst3 <- gsub("[a-z, ]", "", dtstNm)
projDir %<o% dirTbl$Path[match("Temporary folder", dirTbl$Folder)]
wd %<o% paste0(projDir, "/", tst2, "_", tst3, "_", tst)
paramDir %<o% paste0(wd, "/_param")
bckpsDir %<o% paste0(wd, "/_backups")
if (!dir.exists(wd)) { dir.create(wd, recursive = TRUE) }
if (!dir.exists(paramDir)) { dir.create(paramDir, recursive = TRUE) }
if (!dir.exists(bckpsDir)) { dir.create(bckpsDir, recursive = TRUE) }
setwd(wd)
#
msg <- c(paste0("Dataset/project name:\n -> ", dtstNm), "",
         paste0("Script path:\n -> ", ScriptPath), "",
         paste0("Input director", c("y", "ies")[(length(inDirs) > 1L) + 1L], ":\n -> ", paste(inDirs, collapse = "\n -> ")), "",
         paste0("Temporary work directory:\n -> ", wd), "",
         paste0("Seed:\n -> ", mySeed), "",
         "The data is processed within the temporary work directory, which is meant to have a short path to avoid issues with saving too long paths.",
         "The script then attempts to copy the files to the final output directory.",
         "If this fails (e.g. because of too long paths), then you can always manually copy the analysis from the temporary folder.")
#cat(paste0(msg, "\n"))
svDialogs::dlg_message(msg, "ok", rstudio = TRUE)
write(c(msg, ""), paste0(wd, "/Dataset details.txt"))
#
WorkFlow <- names(WorkFlows)[match(WorkFlow, WorkFlows)]
#
SearchSoft %<o% setNames(SearchSoftware[SearchSoft],
                         inDirs)
inDirs %<o% inDirs
WhoAmI %<o% WhoAmI
WorkFlow %<o% WorkFlow
#
parSrc %<o% paste0(libPath, "/extdata/Sources/make_check_Cluster.R")
options(stringsAsFactors = FALSE)
options(install.packages.compile.from.source = "never")
#
bckpFlsSrc <- paste0(libPath, "/extdata/Sources/backupFiles.R")
#rstudioapi::documentOpen(bckpFlsSrc)
source(bckpFlsSrc)
#
# We used to save RDS backups with the wrong extension (.RData)
# So we can re-use these potentially, we will detect them and fix the extension. Let's also ensure we are consistent with capitalization of RDS.
fls <- c(list.files(wd, "\\.RData$", ignore.case = TRUE, full.names = TRUE),
         list.files(bckpsDir, "\\.rds$", full.names = TRUE))
if (length(fls)) {
  fls <- data.frame(path = fls)
  fls$basename <- basename(fls$path)
  fls$name <- sub("\\.(RData|rds)$", "", fls$basename, ignore.case = TRUE)
  fls$dir <- dirname(fls$path)
  fls$replname <- paste0(fls$name, ".RDS")
  fls$repl <- paste0(bckpsDir, "/", fls$replname)
  w <- which(fls$name %in% sub("\\.RDS$", "", basename(backupFls)))
  if (length(w)) {
    w1 <- w[file.exists(fls$repl[w])]
    if (length(w1)) { # Necessitated because file.exists("a.RDS") returns TRUE even if the file existing is "a.rds" (different case)
      w1 <- w1[vapply(w1, \(x) {
        fls$replname[x] %in% list.files(fls$dir[x])
      }, TRUE)]
    }
    w2 <- base::setdiff(w, w1)
    if (length(w1)) { unlink(fls$path[w1]) }
    if (length(w2)) { file.rename(fls$path[w2], fls$repl[w2]) }
  }
}
#
data.table::setDTthreads(threads = max(c(round(N.tot*0.95)-1L, 1L)))
#
set.seed(mySeed)
if (renv) {
  if (nuEnv) {
    renv::snapshot(force = TRUE, prompt = FALSE)
  }
}
LocAnalysis %<o% (WorkFlow %in% c("LOCALISATION", "LOCALIZATION"))
IsBioID %<o% (gsub(" |_|-|\\.", "", toupper(WorkFlow)) == "BIOID")
#
# Detect backups and decide whether to keep them
#labelMode <- match(LabelType, c("LFQ", "Isobaric"))
FracMapNm %<o% "Fractions map"
FracMapPath %<o% paste0(paramDir, "/", FracMapNm, ".csv")
intPrtFst %<o% paste0(paramDir, "/Proteins of interest.fasta")
allBckps %<o% data.frame(Full = FracMapPath,
                         Role = "Map of MS files to biological samples")
allBckps$ObjNm <- list("FracMap_reloaded")
if (scrptType == "withReps") {
  ExpMapNm %<o% "Experiment map"
  ExpMapPath %<o% paste0(paramDir, "/", ExpMapNm, ".csv")
  tmpDF <- data.frame(Full = c(ExpMapPath,
                               paste0(paramDir, "/", c("Factors.RData",
                                                       "Parameters.csv"))),
                      Role = c("Experimental structure map",
                               "Experimental factors",
                               "Analysis parameters"))
  tmpDF$ObjNm <- list("ExpMap",
                      c("Factors", "FactorsLevels"),
                      "Param")
  allBckps <- rbind(allBckps, tmpDF)
}
if (scrptType == "noReps") {
  SamplesMapNm %<o% "Samples map"
  SamplesMapPath %<o% paste0(paramDir, "/", SamplesMapNm, ".csv")
  allBckps <- rbind(allBckps,
                    data.frame(Full = c(SamplesMapPath,
                                        paste0(bckpsDir, "/AnalysisParam.RDS")),
                               Role = c("Experimental structure map",
                                        "Analysis parameters"),
                               ObjNm = c("SamplesMap",
                                         "AnalysisParam")))
}
tmpDF <- data.frame(Full = c(intPrtFst,
                             backupFls["evmatch"]),
                    Role = c("FASTA of proteins of special interest",
                             "Matches of peptide sequences to parent proteins"),
                    ObjNm = c("prot.list",
                              "evmatch"))
allBckps <- rbind(allBckps, tmpDF)
# Below: commented because unsafe if the order of search folders changes!
# tmp <- lapply(1L:length(inDirs), \(dir_i) {
#   # No need for MQ, it's faster and easier to just reload and do the minimal processing we do
#   if (SearchSoft[dir_i] %in% c("DIANN", "FRAGPIPE")) {
#     m <- match(SearchSoft[dir_i], c("DIANN", "FRAGPIPE"))
#     psmsBckpFl_i <- paste0(bckpsDir, "/", c("diaNN", "FragPipe")[m], " PSMs converted to MQ-like format_", dir_i, ".RDS")
#     tmpDF <- data.frame(Full = psmsBckpFl_i,
#                         Role = "Processed PSMs",
#                         ObjNm = paste0("ev_", c("DIANN", "FP")[m], "2MQ_", dir_i))
#     return(tmpDF)
#   }
# })
# tmp <- plyr::rbind.fill(tmp)
# allBckps <- rbind(allBckps, tmp)
allBckps$File <- basename(allBckps$Full)

#View(allBckps[!file.exists(allBckps$Full),])
allBckps <- allBckps[file.exists(allBckps$Full),]
reloadedBckps %<o% allBckps[NULL,]
loadInt %<o% FALSE
if (nrow(allBckps)) {
  allBckps$Dir <- dirname(allBckps$Full)
  allBckps$Value <- allBckps$File
  w <- which(allBckps$Dir != bckpsDir)
  if (length(w)) { allBckps$Value[w] <- allBckps$Full[w] }
  allBckps$Value <- paste0(do.call(paste, c(allBckps[, c("Role", "Value")], sep = " (file = ")), ")")
  bckps2Reload %<o% svDialogs::dlg_list(allBckps$Value, allBckps$Value, TRUE,
                                        title = "Backups detected: which should we reload?")$res
  #
  unusedBckps <- allBckps[!allBckps$Value %in% bckps2Reload,]
  if (nrow(unusedBckps)) { # Remove the object if it already exists and we do not want to reload it!
    suppressWarnings(rm(list = unlist(unusedBckps$ObjNm)))
  }
  if (length(bckps2Reload)) {
    cat(" -> Reloading backups...\n")
  }
  allBckps$Reload <- allBckps$Value %in% bckps2Reload
  for (i in 1L:nrow(allBckps)) { #i <- 1L
    ext <- tolower(sub(".*\\.", "", allBckps$File[i]))
    nms <- allBckps$ObjNm[[i]]
    for (nm in nms) {
      if (exists(nm)) {
        # We want to make sure that no invalid version of the object lingers
        rm(list = c(nm))
        if (ext == "fasta") {
          suppressMessages(rm(intProt_reloaded))
        }
      }
    }
    if (allBckps$Reload[i]) {
      if (ext == "fasta") {
        loadInt <- TRUE
        intProt_reloaded <- allBckps$Full[i]
      }
      if (ext == "rdata") {
        try({ base::load(allBckps$Full[i]) })
      }
      if (ext == "rds") { loadFun(allBckps$Full[i]) }
      if (ext == "csv") {
        tmp <- read.csv(allBckps$Full[i], check.names = FALSE)
        areUok <- TRUE
        if (allBckps$Role[i] == "Map of MS files to biological samples") {
          colnames(tmp)[colnames(tmp) == "Raw.file"] <- "Raw file" # Backwards compatibility
          if (sum(!c("Parent sample", "MQ.Exp")#[labelMode]
                  %in% colnames(tmp)) == 2L) {
            warning("Invalid Fractions map reloaded, ignoring...")
            areUok <- FALSE
          }
        }
        if ((allBckps$Role[i] == "Experimental structure map") && (scrptType == "withReps")) {
          # Backwards compatibility
          colnames(tmp)[colnames(tmp) == "Sample.name"] <- "Sample name" 
          colnames(tmp)[colnames(tmp) == "Isobaric.label"] <- "Isobaric label"
          colnames(tmp)[colnames(tmp) == "Isobaric.label.details"] <- "Isobaric label details"
          if (exists("FracMap")) {
            expKl <- c("MQ.Exp", "Parent sample")
            expKl <- base::intersect(expKl, colnames(FracMap))[1L]
          }
        }
        if (areUok) { assign(allBckps$ObjNm[[i]], tmp) }
      }
    }
  }
  cat("    Done!\n")
  .obj <- base::union(unlist(allBckps$ObjNm[allBckps$Reload]), .obj)
  .obj <- base::setdiff(.obj, unlist(allBckps$ObjNm[!allBckps$Reload]))
  reloadedBckps %<o% allBckps[allBckps$Reload,]
}

# Clean-up WD to remove all output folders/files/plots/tables before we start?
drs <- list.dirs(wd, TRUE, FALSE)
protectDirs <- paste0(wd, "/_", c("param", "backups"))
drs <- base::setdiff(drs,
                     c(wd, protectDirs))
if (length(drs)) {
  cleanUpWD <- c(TRUE, FALSE)[match(svDialogs::dlg_message("The work directory isn't empty. Should we remove all output data folders? (parameters will remain, but plots and output tables will be deleted)",
                                                           "yesno")$res,
                                    c("yes", "no"))]
  if (cleanUpWD) {
    for (dr in drs) { #dr <- drs[1L]
      tst <- try(unlink(dr, force = TRUE), silent = TRUE)
      if (inherits(tst, " try-error") || (tst != 0L)) {
        shell(paste0("RMDIR /S /Q \"", dr, "\""), mustWork = FALSE)
      }
      if (inherits(tst, " try-error") || (tst != 0L)) {
        fls <- list.files(dr, full.names = TRUE, recursive = TRUE)
        if (length(fls)) { invisible(lapply(fls, unlink, force = TRUE)) }
        tst <- try(unlink(dr, force = TRUE), silent = TRUE)
        if (inherits(tst, " try-error") || (tst != 0L)) {
          shell(paste0("RMDIR /S /Q \"", dr, "\""), mustWork = FALSE)
        }
      }
    }
  }
}
# Move...
#  - parameters to paramDir
#  - backups to bckpsDir
for (dr in protectDirs) {
  if (!dir.exists(dr)) { dir.create(dr, recursive = TRUE) }
  ls <- list.files(wd, full.names = TRUE, include.dirs = FALSE) # Still includes dirs!!!
  ls <- base::setdiff(ls, list.dirs(wd, full.names = TRUE))
  ls <- grep("\\.(html|xlsx)$", ls, value = TRUE, invert = TRUE)
}

# Re-load fasta of proteins of interest?
if ((!nrow(reloadedBckps)) || (!"FASTA of proteins of special interest" %in% reloadedBckps$Role)) {
  loadInt <- c(TRUE, FALSE)[match(svDialogs::dlg_message("Load a fasta of proteins of interest?", "yesno")$res,
                                  c("yes", "no"))]
  if (loadInt) {
    intFast <- rstudioapi::selectFile(paste0("Select proteins of interest fasta", intPrtFst), path = wd)
    if (!is.null(intFast)) {
      intFast <- sub("^~", normalizePath(Sys.getenv("HOME"), winslash = "/"), intFast)
      if (intFast != intPrtFst) {
        file.copy(intFast, intPrtFst, TRUE)
        cat(paste0("   FYI: a copy of the fasta you provided has been saved at \"", intPrtFst, "\"...\n"))
      }
      if (!exists("fastas")) { fastas <- c() }
      intPrtFst %<o% intPrtFst
    }
  }
}
Reuse_Prot_matches %<o% ("Matches of peptide sequences to parent proteins" %in% reloadedBckps$Role)
#
inDirs_dirs %<o% inDirs[SearchSoft %in% c("MAXQUANT", "DIANN", "FRAGPIPE")]
isDIA %<o% setNames(dataType == "DIA", inDirs)
#
saveImgFun(backupFls["Main"])
