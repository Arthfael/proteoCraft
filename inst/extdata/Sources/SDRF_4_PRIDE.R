# This is an embryo script to write SDRF files for PRIDE submissions.
# For now it is incomplete, and only works for label-free datasets.
# Assumes Trypsin
# Assumes...
# Just...
# Check...
# The output!!!
#
# Check the specs of the SDRF format here:
# https://github.com/bigbio/proteomics-sample-metadata/blob/master/sdrf-proteomics/README.adoc

if (!exists("homePath")) {
  homePath %<o% paste0(normalizePath(Sys.getenv("HOME"), winslash = "/"), "/R/proteoCraft")
}
# For validations, make sure that python is installed and during Configure() make sure the parse_sdrf.exe script is added!!!
#locDirsFl <- paste0(homePath, "/Default_locations.xlsx")
#pyTest <- FALSE
#if (file.exists(locDirsFl)) {
#locDirs <- openxlsx2::read_xlsx(locDirsFl)
#if ("Python" %in% locDirs$Folder) {
pyTest <- try(.pyConfig(), silent = TRUE)
#}
#}
#load_Bckp()

setwd(wd)
sdrfPth <- paste0(wd, "/SDRF.tsv")
myOntDF <- data.frame(Name = c("CellType",
                               "Tissue",
                               "Disease",
                               "DevStages",
                               "MSInstr",
                               "AcqMeth",
                               "QuantMeth",
                               "LabelMeth",
                               "PTMs"),
                      Column = c("characteristics[cell type]",
                                 "characteristics[organism part]",
                                 "characteristics[disease]",
                                 "characteristics[developmental stage]",
                                 "comment[instrument]",
                                 "comment[proteomics data acquisition method]",
                                 NA,
                                 "comment[label]",
                                 "characteristics[enrichment process]"))
myOntDF$myOntology <- paste0("my", myOntDF$Name)

reload_SDRF <- file.exists(sdrfPth)
if (reload_SDRF) {
  auld_SDRF <- read.delim(sdrfPth, sep = "\t", check.names = FALSE)
  filtOnt <- \(ontNm, colNm) {
    if ((!is.na(colNm)) && (colNm %in% colnames(auld_SDRF))) {
      tmp <- unique(auld_SDRF[[colNm]])
      tmp <- tmp[!is.na(tmp)]
      tmp <- tmp[!tolower(tmp) %in% c("unknown", "not available")]
      tmp <- tmp[nchar(tmp) > 0L]
      assign(ontNm, tmp, envir = .GlobalEnv)
    }
  }
  for (i in 1L:nrow(myOntDF)) {
    filtOnt(myOntDF$myOntology[i], myOntDF$Column[i])
  }
}
#
w <- which(c("Organism_Full", "Organism") %in% colnames(db))
if (!exists("tstOrg")) {
  tstOrg <- (length(w) > 0L)
}
if (tstOrg) {
  dbOrgKol <- c("Organism_Full", "Organism")[w[1L]]
  tst <- gsub(" *(\\(|\\[).*", "", db[[dbOrgKol]])
  tst <- aggregate(tst, list(tst), length)
  tst <- tst[order(tst$x, decreasing = TRUE),]
  mainOrg <- tst$Group.1[1L]
} else {
  dbOrgKol <- c()
  mainOrg <- "[UNKNOWN_ORGANISM]"
}
if (!nchar(mainOrg)) {
  mainOrg <- svDialogs::dlg_input("Enter the species of the samples")$res
}
dbOrgKol %<o% dbOrgKol
tstOrg %<o% tstOrg
mainOrg %<o% mainOrg
#
ontoFls <- data.frame(File = paste0(homePath, "/", c("Tissues",
                                                     "Modifications",
                                                     "Diseases",
                                                     "Cell_types",
                                                     "PRIDE",
                                                     "MS_acq_meth",
                                                     "MS_quant_meth",
                                                     "MS_label_meth",
                                                     "MS_models",
                                                     paste0("DevStages_", c("Human",
                                                                            "Mouse",
                                                                            "Zebrafish",
                                                                            "Fly",
                                                                            "Worms"))),
                                    ".csv"))
ontoFls$Name <- sub("\\.csv$", "", basename(ontoFls$File))
ontoFls$Exists <- file.exists(ontoFls$File)
if (sum(!ontoFls$Exists)) {
  proteoCraft::Configure()
  ontoFls$Exists <- file.exists(ontoFls$File)
}
#sum(!ontoFls$Exists)
#View(ontoFls)
isFnd <- setNames(ontoFls$Exists, ontoFls$Name)
if (isFnd["Cell_types"]) {
  tmp <- data.table::fread(ontoFls$File[match("Cell_types", ontoFls$Name)])
  availCellTypes <- sort(unique(tmp$label))
  cellTypeTxt <- " the cell type analyzed"
  if ((!exists("myCellType")) || (!is.character(myCellType)) || (!length(myCellType)) || sum(!myCellType %in% availCellTypes)) {
    myCellType <- c()
    myCellType2 <- "not available"
  } else {
    myCellType2 <- myCellType
  }
  myCellType <- base::intersect(myCellType, availCellTypes)
  availCellTypes <- base::union(myCellType, availCellTypes)
}
if (isFnd["Tissues"]) {
  tmp <- data.table::fread(ontoFls$File[match("Tissues", ontoFls$Name)])
  availTissues <- sort(unique(tmp$label))
  tissueTxt <- " the tissue or organism part analyzed"
  if ((!exists("myTissue")) || (!is.character(myTissue)) || (!length(myTissue)) || sum(!myTissue %in% availTissues)) {
    myTissue <- c()
    myTissue2 <- "not available"
  } else {
    myTissue2 <- myTissue
  }
  myTissue <- base::intersect(myTissue, availTissues)
  availTissues <- base::union(myTissue, availTissues)
}
if (isFnd["Modifications"]) {
  tmp <- data.table::fread(ontoFls$File[match("Modifications", ontoFls$Name)])
  availMods <- sort(unique(tmp$label))
  modsTxt <- " any Post-Translational Modifications which were included in the analysis"
  if ((!exists("myPTMs")) || (!is.character(myPTMs)) || (!length(myPTMs)) || sum(!myPTMs %in% availMods)) {
    myPTMs <- c()
    myPTMs2 <- "not available"
  } else {
    myPTMs2 <- myPTMs
  }
  myPTMs <- base::intersect(myPTMs, availMods)
  availMods <- base::union(myPTMs, availMods)
}
if (isFnd["Diseases"]) {
  tmp <- data.table::fread(ontoFls$File[match("Diseases", ontoFls$Name)])
  availDiseases <- sort(unique(tmp$label))
  diseasesTxt <- " any diseases relevant to the dataset"
  if ((!exists("myDisease")) || (!is.character(myDisease)) || (!length(myDisease)) || sum(!myDisease %in% availDiseases)) {
    myDisease <- c()
    myDisease2 <- "not available"
  } else {
    myDisease2 <- myDisease
  }
  myDisease <- base::intersect(myDisease, availDiseases)
  availDiseases <- base::union(myDisease, availDiseases)
}
if (isFnd["MS_models"]) {
  availInstrDF <- data.table::fread(ontoFls$File[match("MS_models", ontoFls$Name)])
  availInstr <- availInstrDF$Instrument
  Vendors2Instr <- aggregate(availInstrDF$Instrument, list(availInstrDF$Vendor), \(x) { sort(unique(x)) })
  colnames(Vendors2Instr) <- c("Vendor", "Instruments")
  availMSVend <- c("All vendors", sort(Vendors2Instr$Vendor))
  tmp2 <- data.frame(Vendor = "All vendors")
  tmp2$Instruments <- list(sort(unique(unlist(Vendors2Instr$Instruments))))
  Vendors2Instr <- rbind(Vendors2Instr, tmp2)
  MSInstrTxt <- " the Mass Spectrometer model(s) on which the data was acquired"
  if ((!exists("myVendor")) || (!is.character(myVendor)) || sum(!myVendor %in% Vendors2Instr$Vendor)) {
    myVendor <- "All vendors"
  }
  if ((!exists("myMSInstr")) || (!is.character(myMSInstr)) || (!length(myMSInstr)) || sum(!myMSInstr %in% availInstr)) {
    myMSInstr <- if (exists("LCMS_instr") && inherits(LCMS_instr, "list") && ("MS" %in% names(LCMS_instr))) {
      myMSInstr <- base::intersect(availInstr, LCMS_instr$MS)
    } else { c() }
  }
  myMSInstr2 <- myMSInstr
  if (!length(myMSInstr2)) { myMSInstr2 <- "not available" }
  myMSInstr <- base::intersect(myMSInstr, availInstr)
  availInstr <- base::union(myMSInstr, availInstr)
}
if (isFnd["MS_acq_meth"]) {
  tmp <- data.table::fread(ontoFls$File[match("MS_acq_meth", ontoFls$Name)])
  availAcqMeth <- sort(unique(tmp$Name))
  acqMethTxt <- " relevant MS acquisition method(s)"
  if ((!exists("myAcqMeth")) || (!is.character(myAcqMeth)) || (!length(myAcqMeth)) || sum(!myAcqMeth %in% availAcqMeth)) {
    myAcqMeth <- paste0("Data-", c("", "in")[(sum(isDIA) > 0L) + 1L], "dependent acquisition")
  }
  myAcqMeth <- base::intersect(myAcqMeth, availAcqMeth)
  availAcqMeth <- base::union(myAcqMeth, availAcqMeth)
}
if (isFnd["MS_quant_meth"]) {
  tmp <- data.table::fread(ontoFls$File[match("MS_quant_meth", ontoFls$Name)])
  availQuantMeth <- sort(unique(tmp$Name))
  quantMethTxt <- " relevant MS quantification method(s)"
  if ((!exists("myQuantMeth")) || (!is.character(myQuantMeth)) || (!length(myQuantMeth)) || sum(!myQuantMeth %in% availQuantMeth)) {
    if (LabelType %in% c("LFQ", "DIA")) {
      myQuantMeth <- "Label free"
    }
    if (LabelType %in% c("TMT", "TMTpro", "iTRAQ", "iTRAQ", "ICAT")) {
      myQuantMeth <- base::intersect(c(Iso, get(Iso)), quantMethTxt) # Not tested!
    }
    if (LabelType == c("SILAC")) {
      myQuantMeth <- "SILAC"
    }
  }
  myQuantMeth <- base::intersect(myQuantMeth, availQuantMeth)
  availQuantMeth <- base::union(myQuantMeth, availQuantMeth)
}
if (isFnd["MS_label_meth"]) {
  tmp <- data.table::fread(ontoFls$File[match("MS_label_meth", ontoFls$Name)])
  availLabelMeth <- sort(unique(tmp$Name))
  labelMethTxt <- " relevant MS labelling method(s)"
  if ((!exists("myLabelMeth")) || (!is.character(myLabelMeth)) || (!length(myLabelMeth)) || sum(!myLabelMeth %in% availLabelMeth)) {
    if (LabelType %in% c("LFQ", "DIA")) {
      myLabelMeth <- "label free sample"
    }
    if (LabelType %in% c("TMT", "TMTpro", "iTRAQ", "iTRAQ", "ICAT")) {
      myLabelMeth <- base::intersect(c(Iso, get(Iso)), quantMethTxt) # Not tested!
    }
    if (LabelType == c("SILAC")) {
      myLabelMeth <- "SILAC"
    }
    myLabelMeth2 <- "not available"
  } else {
    myLabelMeth2 <- myLabelMeth
  }
  myLabelMeth <- base::intersect(myLabelMeth, availLabelMeth)
  availLabelMeth <- base::union(myLabelMeth, availLabelMeth)
}
myDS1 <- NULL
myDS2 <- ""
appNm <- paste0(dtstNm, " - SDRF editor")
uiA <- shiny::fluidPage(
  shinyjs::useShinyjs(),
  shinyWidgets::setBackgroundColor(
    color = "#E6F7F4",
    gradient = "linear",
    direction = "bottom"),
  shinyjs::extendShinyjs(text = jsFun$toggle_full_screen,
                         functions = c("toggleFullScreen")),
  shiny::titlePanel(shiny::tag("u", "SDRF editor"),
                    appNm),
  shiny::h2(dtstNm),
  shiny::h5("An SDRF file is a controlled vocabulary map of MS runs to biological samples, and can be requested when uploading a dataset to public repositories such as https://www.ebi.ac.uk/pride/"),
  if (!tstOrg) {
    shiny::fluidRow(shiny::column(4L,
                                  shiny::tags$hr(style = "border-color: black;"),
                                  shiny::textInput("Organism",
                                                   "Enter parent organism (ontology = https://www.ebi.ac.uk/ols4/ontologies/NCBITaxon)",
                                                   "Homo sapiens"),
                                  shiny::br()))
  },
  shiny::tags$hr(style = "border-color: black;"),
  shiny::br(),
  shiny::fluidRow(
    if (isFnd["Cell_types"]) {
      shiny::column(4L,
                    shinyWidgets::pickerInput("Cell_type",
                                              paste0("Select", cellTypeTxt),
                                              availCellTypes,
                                              myCellType,
                                              TRUE,
                                              shinyWidgets::pickerOptions(title = "Search me",
                                                                          `live-search` = TRUE,
                                                                          actionsBox = TRUE,
                                                                          deselectAllText = "Clear search",
                                                                          showTick = TRUE)),
                    shiny::br())
    } else {
      shiny::column(4L,
                    shiny::textInput("Cell_type",
                                     paste0("Input", cellTypeTxt, " (ontology = https://www.ebi.ac.uk/ols4/ontologies/CL)"),
                                     myCellType2),
                    shiny::br())
    },
    if (isFnd["Tissues"]) {
      shiny::column(4L,
                    shinyWidgets::pickerInput("Tissue_type",
                                              paste0("Select", tissueTxt),
                                              availTissues,
                                              myTissue,
                                              TRUE,
                                              shinyWidgets::pickerOptions(title = "Search me",
                                                                          `live-search` = TRUE,
                                                                          actionsBox = TRUE,
                                                                          deselectAllText = "Clear search",
                                                                          showTick = TRUE)),
                    shiny::br())
    } else {
      shiny::column(4L,
                    shiny::textInput("Tissue_type",
                                     paste0("Input", tissueTxt, " (ontology = https://www.ebi.ac.uk/ols4/ontologies/BTO)"),
                                     myTissue2),
                    shiny::br())
    },
    if (isFnd["Diseases"]) {
      shiny::column(4L,
                    shinyWidgets::pickerInput("Diseases",
                                              paste0("Select", diseasesTxt),
                                              availDiseases,
                                              myDisease,
                                              TRUE,
                                              shinyWidgets::pickerOptions(title = "Search me",
                                                                          `live-search` = TRUE,
                                                                          actionsBox = TRUE,
                                                                          deselectAllText = "Clear search",
                                                                          showTick = TRUE)),
                    shiny::br())
    } else {
      shiny::column(4L,
                    shiny::textInput("Diseases",
                                     paste0("Input", diseasesTxt, " (ontology = https://www.ebi.ac.uk/ols4/ontologies/DOID)"),
                                     myDisease2),
                    shiny::br())
    },
  ),
  shiny::tags$hr(style = "border-color: black;"),
  shiny::strong("Developmental stage(s)"),
  shiny::uiOutput("myDevStages"),
  shiny::br(),
  shiny::tags$hr(style = "border-color: black;"),
  shiny::br(),
  shiny::fluidRow(
    shiny::column(2L,
                  if (isFnd["MS_models"]) {
                    shinyWidgets::pickerInput("Vendor",
                                              "Select instrument vendor(s)",
                                              availMSVend,
                                              myVendor,
                                              TRUE,
                                              shinyWidgets::pickerOptions(title = "Search me",
                                                                          `live-search` = TRUE,
                                                                          actionsBox = TRUE,
                                                                          deselectAllText = "Clear search",
                                                                          showTick = TRUE))
                  },
                  shiny::uiOutput("myMS_instr"),
                  shiny::br()),
    if (isFnd["MS_acq_meth"]) {
      shiny::column(2L,
                    shinyWidgets::pickerInput("MS_acq_meth",
                                              paste0("Select", acqMethTxt),
                                              availAcqMeth,
                                              myAcqMeth,
                                              TRUE,
                                              shinyWidgets::pickerOptions(title = "Search me",
                                                                          `live-search` = TRUE,
                                                                          actionsBox = TRUE,
                                                                          deselectAllText = "Clear search",
                                                                          showTick = TRUE)),
                    shiny::br())
    } else {
      shiny::column(2L,
                    shiny::textInput("MS_acq_meth",
                                     paste0("Input", acqMethTxt, " (ontology = https://www.ebi.ac.uk/ols4/ontologies/pride)"),
                                     myAcqMeth),
                    shiny::br())
    },
    if (isFnd["MS_quant_meth"]) {
      shiny::column(2L,
                    shinyWidgets::pickerInput("MS_quant_meth",
                                              paste0("Select", quantMethTxt),
                                              availQuantMeth,
                                              myQuantMeth,
                                              TRUE,
                                              shinyWidgets::pickerOptions(title = "Search me",
                                                                          `live-search` = TRUE,
                                                                          actionsBox = TRUE,
                                                                          deselectAllText = "Clear search",
                                                                          showTick = TRUE)),
                    shiny::br())
    } else {
      shiny::column(2L,
                    shiny::textInput("MS_quant_meth",
                                     paste0("Input", quantMethTxt, " (ontology = https://www.ebi.ac.uk/ols4/ontologies/pride)"),
                                     myQuantMeth[1L]),
                    shiny::br())
    },
    if (isFnd["MS_label_meth"]) {
      shiny::column(2L,
                    shinyWidgets::pickerInput("MS_label_meth",
                                              paste0("Select", labelMethTxt),
                                              availLabelMeth,
                                              myLabelMeth,
                                              TRUE,
                                              shinyWidgets::pickerOptions(title = "Search me",
                                                                          `live-search` = TRUE,
                                                                          actionsBox = TRUE,
                                                                          deselectAllText = "Clear search",
                                                                          showTick = TRUE)),
                    shiny::br())
    } else {
      shiny::column(2L,
                    shiny::textInput("MS_label_meth",
                                     paste0("Input", labelMethTxt, " (ontology = https://www.ebi.ac.uk/ols4/ontologies/pride)"),
                                     myLabelMeth2),
                    shiny::br())
    },
    if (isFnd["Modifications"]) {
      shiny::column(2L,
                    shinyWidgets::pickerInput("Modifications",
                                              paste0("Select", modsTxt),
                                              availMods,
                                              myPTMs,
                                              TRUE,
                                              shinyWidgets::pickerOptions(title = "Search me",
                                                                          `live-search` = TRUE,
                                                                          actionsBox = TRUE,
                                                                          deselectAllText = "Clear search",
                                                                          showTick = TRUE)),
                    shiny::br())
    } else {
      shiny::column(2L,
                    shiny::textInput("Modifications",
                                     paste0("Input", modsTxt, " (ontology = https://www.ebi.ac.uk/ols4/ontologies/MOD)"),
                                     myPTMs2),
                    shiny::br())
    },
  ),
  shinyWidgets::actionBttn("saveBtn", "Save", icon = shiny::icon("save"), color = "success", style = "pill"),
  shiny::br(),
  shiny::br()
)
serverA <- \(input, output, session) {
  VENDOR <- shiny::reactiveVal(myVendor)
  MSINSTR <- shiny::reactiveVal(myMSInstr)
  if (!tstOrg) {
    ORGA <- shiny::reactiveVal(mainOrg)
  }
  # MS instrument update function
  updtMSInstr <- \(reactive = TRUE) {
    if (reactive) {
      myVend <- VENDOR()
      myInstr <- MSINSTR()
    } else {
      myVend <- myVendor
      myInstr <- myMSInstr
    }
    availMS <- unlist(Vendors2Instr$Instruments[match(myVend, Vendors2Instr$Vendor)])
    myInstr <- base::intersect(myInstr, availMS)
    shiny::renderUI(
      if (isFnd["MS_models"]) {
        shinyWidgets::pickerInput("MS_instr",
                                  paste0("Select", MSInstrTxt),
                                  availMS,
                                  myInstr,
                                  TRUE,
                                  shinyWidgets::pickerOptions(title = "Search me",
                                                              `live-search` = TRUE,
                                                              actionsBox = TRUE,
                                                              deselectAllText = "Clear search",
                                                              showTick = TRUE))
      } else {
        shiny::textInput("MS_instr",
                         paste0("Input", MSInstrTxt, " (ontology = https://www.ebi.ac.uk/ols4/ontologies/ms/classes/http%253A%252F%252Fpurl.obolibrary.org%252Fobo%252FMS_1000031)"),
                         myMSInstr2)
      }
    )
  }
  updtDevStgs <- \(reactive = TRUE) {
    myOrg <- if (reactive) { ORGA() } else { mainOrg }
    devOnt <- devOntVal <- NA_character_
    if (grepl("^D(\\.|anio)[- _.]?rerio", myOrg)) { devOnt <- "Zebrafish" }
    if (grepl("^D(\\.|rosophila)[- _.]?melanogaster", myOrg)) { devOnt <- "Fly" }
    if (grepl("^M(\\.|us)[- _.]?musculus", myOrg)) { devOnt <- "Mouse" }
    if (grepl("^H(\\.|omo)[- _.]?sapiens", myOrg)) { devOnt <- "Human" }
    if (grepl("^C(\\.|aenorhabditis)[- _.]?elegans", myOrg)) { devOnt <- "Worms" }
    if (!is.na(devOnt)) {
      fl <- paste0(homePath, "/DevStages_", devOnt, ".csv")
      if (file.exists(fl)) {
        dvStgDF <- read.csv(paste0(homePath, "/DevStages_", devOnt, ".csv"))
        opt <- dvStgDF$Name
        if (exists("myDevStages")) {
          myDevStages <- unique(myDevStages)
          myDS1 <- base::intersect(myDevStages, opt)
          myDS2 <- paste(base::setdiff(myDevStages, opt), collapse = "|")
        }
      }
    }
    renderUI(list(list(shiny::fluidRow(
      shiny::column(1L),
      if (!is.na(devOnt)) {
        shiny::column(2L,
                      shinyWidgets::pickerInput("devStages1",
                                                "Select stage(s)...",
                                                opt,
                                                myDS1,
                                                TRUE,
                                                shinyWidgets::pickerOptions(title = "Search me",
                                                                            `live-search` = TRUE,
                                                                            actionsBox = TRUE,
                                                                            deselectAllText = "Clear search",
                                                                            showTick = TRUE)),
                      shiny::br())
      },
      shiny::column(6L,
                    shiny::textInput("devStages2",
                                     paste0("... or manually enter stage(s), separating multiple entries with '|'"),
                                     myDS2,
                                     "100%"))
    ))))
  }
  output$myMS_instr <- updtMSInstr(FALSE)
  output$myDevStages <- updtDevStgs(FALSE)
  if (isFnd["Cell_types"]) {
    shiny::observeEvent(input$Cell_type, {
      cltp <- unique(input$Cell_type)
      tmp <- c(cltp, base::setdiff(availCellTypes, cltp))
      shinyWidgets::updatePickerInput(shiny::getDefaultReactiveDomain(),
                                      "Cell_type",
                                      paste0("Select", cellTypeTxt),
                                      cltp,
                                      tmp)
    })
  }
  if (isFnd["Tissues"]) {
    shiny::observeEvent(input$Tissue_type, {
      tstp <- unique(input$Tissue_type)
      tmp <- c(tstp, base::setdiff(availTissues, tstp))
      shinyWidgets::updatePickerInput(shiny::getDefaultReactiveDomain(),
                                      "Tissue_type",
                                      paste0("Select", tissueTxt),
                                      tstp,
                                      tmp)
    })
  }
  if (isFnd["Modifications"]) {
    shiny::observeEvent(input$Modifications, {
      mds <- unique(input$Modifications)
      tmp <- c(mds, base::setdiff(availMods, mds))
      shinyWidgets::updatePickerInput(shiny::getDefaultReactiveDomain(),
                                      "Modifications",
                                      paste0("Select", modsTxt),
                                      mds,
                                      tmp)
    })
  }
  if (isFnd["Diseases"]) {
    shiny::observeEvent(input$Diseases, {
      dis <- unique(input$Diseases)
      tmp <- c(dis, base::setdiff(availDiseases, dis))
      shinyWidgets::updatePickerInput(shiny::getDefaultReactiveDomain(),
                                      "Diseases",
                                      paste0("Select", diseasesTxt),
                                      dis,
                                      tmp)
    })
  }
  if (isFnd["MS_models"]) {
    shiny::observeEvent(input$Vendor, {
      vnd <- unique(input$Vendor)
      tmp <- if ("All vendors" %in% vnd) {
        vnd <- availMSVend
      } else {
        c(vnd, base::setdiff(availMSVend, vnd))
      }
      VENDOR(vnd)
      if (isFnd["MS_models"]) {
        shinyWidgets::updatePickerInput(shiny::getDefaultReactiveDomain(),
                                        "Vendor",
                                        "Select instrument vendor(s)",
                                        vnd,
                                        tmp)
      }
      #}
      output$myMS_instr <- updtMSInstr()
    })
  }
  shiny::observeEvent(input$MS_instr, {
    instr <- unique(input$MS_instr)
    MSINSTR(instr)
    if (isFnd["MS_models"]) {
      tmp <- c(instr, base::setdiff(availInstr, instr))
      shinyWidgets::updatePickerInput(shiny::getDefaultReactiveDomain(),
                                      "MS_instr",
                                      paste0("Select", MSInstrTxt),
                                      instr,
                                      tmp)
    }
  })
  if (isFnd["MS_acq_meth"]) {
    shiny::observeEvent(input$MS_acq_meth, {
      acqmtd <- unique(input$MS_acq_meth)
      tmp <- c(acqmtd, base::setdiff(availAcqMeth, acqmtd))
      shinyWidgets::updatePickerInput(shiny::getDefaultReactiveDomain(),
                                      "MS_acq_meth",
                                      paste0("Select", acqMethTxt),
                                      acqmtd,
                                      tmp)
    })
  }
  if (isFnd["MS_quant_meth"]) {
    shiny::observeEvent(input$MS_quant_meth, {
      qtmtd <- unique(input$MS_quant_meth)
      tmp <- c(qtmtd, base::setdiff(availQuantMeth, qtmtd))
      shinyWidgets::updatePickerInput(shiny::getDefaultReactiveDomain(),
                                      "MS_quant_meth",
                                      paste0("Select", quantMethTxt),
                                      qtmtd,
                                      tmp)
    })
  }
  if (isFnd["MS_label_meth"]) {
    shiny::observeEvent(input$MS_label_meth, {
      lblmtd <- unique(input$MS_label_meth)
      tmp <- c(lblmtd, base::setdiff(availLabelMeth, lblmtd))
      shinyWidgets::updatePickerInput(shiny::getDefaultReactiveDomain(),
                                      "MS_label_meth",
                                      paste0("Select", labelMethTxt),
                                      lblmtd,
                                      tmp)
    })
  }
  if (!tstOrg) {
    shiny::observeEvent(input$Organism, {
      ORGA(input$Organism)
      output$myDevStages <- updtDevStgs()
    })
  }
  #
  # Save
  shiny::observeEvent(input$saveBtn, {
    if (!tstOrg) {
      assign("mainOrg", unique(input$Organism), envir = .GlobalEnv)
    }
    assign("myCellType", unique(input$Cell_type), envir = .GlobalEnv)
    assign("myTissue", unique(input$Tissue_type), envir = .GlobalEnv)
    assign("myDisease", unique(input$Diseases), envir = .GlobalEnv)
    tmp <- unique(c(input$devStages1,
                    unlist(strsplit(input$devStages2, "\\|"))))
    tmp <- tmp[!is.na(tmp)]
    tmp <- tmp[nchar(tmp) > 0L]
    assign("myDevStages", tmp, envir = .GlobalEnv)
    assign("myVendor", unique(input$Vendor), envir = .GlobalEnv)
    assign("myMSInstr", unique(input$MS_instr), envir = .GlobalEnv)
    assign("myAcqMeth", unique(input$MS_acq_meth), envir = .GlobalEnv)
    assign("myQuantMeth", unique(input$MS_quant_meth), envir = .GlobalEnv)
    assign("myLabelMeth", unique(input$MS_label_meth), envir = .GlobalEnv)
    assign("myPTMs", unique(input$Modifications), envir = .GlobalEnv)
    assign("appRunTest", TRUE, envir = .GlobalEnv)
    shiny::stopApp()
  })
}
appTxtA <- sub("myApp", "myAppA", sub("\\(ui", "(uiA", sub(", server", ", serverA", run_App)))
runKount <- 0L
while ((!runKount) || (!exists("appRunTest"))) {
  g <- shiny:::.globals
  g$appState <- NULL
  eval(parse(text = appTxtA), envir = .GlobalEnv)
  shinyCleanup()
  runKount <- runKount+1L
}
# Update myVendor
tmpVnd <- base::setdiff(availMSVend, "All vendors")
myVendor <- tmpVnd[vapply(tmpVnd, \(x) {
  w <- which(availInstrDF$Vendor == x)
  sum(myMSInstr %in% availInstrDF$Instrument[w])
}, 1L) > 0L]
if (length(myVendor) && (sum(!myVendor %in% c("Bruker Daltonics", "Thermo Fisher Scientific")))) {
  stop("Vendor not yet supported!")
}
# Create duplicates which we will use now to map to our data
myOntologies <- c("mainOrg", myOntDF$myOntology)
for (i in myOntologies) {
  tmp <- unique(get(i))
  tmp <- tmp[tolower(tmp) != "unknown"]
  tmp <- tmp[!is.na(tmp)]
  tmp <- c(tmp, "not available")
  assign(paste0(i, as.character(2L)), tmp)
}
#
if (scrptType == "withReps") {
  Frac.map2 <- Frac.map
}
if (scrptType == "noReps") {
  Frac.map2 <- FracMap
}
reload_SDRF <- exists("auld_SDRF")
if (reload_SDRF) {
  SDRF <- auld_SDRF
  reload_SDRF <- (nrow(SDRF) >= nrow(Frac.map2)) && ("comment[data file]" %in% colnames(SDRF))
}
if (reload_SDRF) {
  tmp <- sub(".*/", "", Frac.map2$`Raw file`)
  g <- grep("\\.d$", tmp)
  if (length(g)) {
    tmp[g] <- paste0(tmp[g], ".zip")
  }
  m <- match(tmp, SDRF$"comment[data file]")
  reload_SDRF <- sum(is.na(m)) == 0L
  if (reload_SDRF) {
    SDRF <- SDRF[m,]
  } else {
    warning("Invalid SDRF backup reloaded, ignoring...")
    reload_SDRF <- FALSE
  }
}
#
Frac.map2 <- Frac.map2[, base::setdiff(colnames(Frac.map2), c("Raw file", "Search", "Unique.Frac.ID"))] # For now - if we start supporting different enzymes this may have to change
#View(Frac.map2)
# I sometimes have set different fraction numbers to the same file in different searches
# This will not do here:
tst <- do.call(paste, c(Frac.map2[, base::setdiff(colnames(Frac.map2), c("Fraction", "PTM-enriched"))], sep = " | "))
tst <- aggregate(1L:length(tst), list(tst), min)
tst <- tst[order(tst$x),]
Frac.map2 <- Frac.map2[tst$x,]
nr <- nrow(Frac.map2)
if (scrptType == "withReps") {
  if (LabelType == "LFQ") {
    myKol <- base::setdiff(colnames(Exp.map), names(Aggregate.list))
    myKol <- base::setdiff(myKol, c("Fractions", "Reference", "MQ.Exp", "Sample.name", "Use", "Ref.Sample.Aggregate"))
    if (length(unique(Exp.map$Experiment)) == 1L) { myKol <- base::setdiff(myKol, "Experiment") }
    tmp <- listMelt(Exp.map$MQ.Exp, 1L:nrow(Exp.map))
    tmp[, myKol] <- Exp.map[tmp$L1, myKol]
    Frac.map2[, myKol] <- tmp[match(Frac.map2$MQ.Exp, tmp$value), myKol]
  }
  if (LabelType == "Isobaric") {
    tmp <- listMelt(Exp.map$MQ.Exp, 1L:nrow(Exp.map), c("MQ.Exp", "ExpRow"))
    tmp <- aggregate(tmp$ExpRow, list(tmp$MQ.Exp), list)
    colnames(tmp) <- c("MQ.Exp", "ExpRow")
    m <- match(Frac.map$MQ.Exp, tmp$MQ.Exp)
    tmp <- tmp[m,]
    tmp$FracRow <- 1L:nrow(tmp)
    tmp <- listMelt(tmp$ExpRow, tmp$FracRow, c("ExpRow", "FracRow"))
    k <- colnames(Frac.map2)
    k <- base::setdiff(k, c("Use", "MQ.Exp"))
    tmp[, k] <- Frac.map2[tmp$FracRow, k]
    k <- colnames(Exp.map)
    k <- grep("^([A-Z][a-z]{2}){2,}$", k, value = TRUE, invert = TRUE)
    k <- base::setdiff(k, c("Fractions", "Ref.Sample.Aggregate", "Use", "MQ.Exp"))
    tmp[, k] <- Exp.map[tmp$ExpRow, k]
    tmp$FracRow <- NULL
    tmp$ExpRow <- NULL
    tmp$`Isobaric label details` <- paste0(IsobarLab, sub("^[A-Za-z]+", "", tmp$`Isobaric label details`))
    # Hard fix
    w <- which(tmp$`Isobaric label details` == "TMT126C")
    if (length(w)) { tmp$`Isobaric label details`[w] <- "TMT126" }
    #
    Frac.map2 <- tmp
  }
}
if (scrptType == "noReps") {
  myKol <- colnames(SamplesMap)
  myKol <- base::setdiff(myKol, c("Fractions", "Reference", "MQ.Exp", "Sample.name", "Use"))
  myKol <- grep("__$", myKol, value = TRUE, invert = TRUE)
  tmp <- listMelt(SamplesMap$Experiment, 1L:nrow(SamplesMap))
  tmp[, myKol] <- SamplesMap[tmp$L1, myKol]
  Frac.map2[, myKol] <- tmp[match(Frac.map2$`Parent sample`, tmp$value), myKol]
}
if (reload_SDRF && (nrow(SDRF) != nrow(Frac.map2))) {
  rm(SDRF)
  reload_SDRF <- FALSE
}
nr <- nrow(Frac.map2) # Update just in case
#
if (!reload_SDRF) {
  SDRF <- data.frame("source name" = paste0("sample ", 1L:nr),
                     "characteristics[organism]" = tolower(mainOrg),
                     check.names = FALSE)
}
if (!"assay name" %in% colnames(SDRF)) { SDRF$"assay name" <- paste0("Run ",  1L:nrow(SDRF)) }
if (!"technology type" %in% colnames(SDRF)) { SDRF$"technology type" <- "proteomic profiling by mass spectrometry" }
if (!"comment[data file]" %in% colnames(SDRF)) {
  SDRF$"comment[data file]" <- sub(".*/", "", Frac.map2$`Raw file`)
  g <- grep("\\.d$", SDRF$"comment[data file]")
  if (length(g)) {
    SDRF$"comment[data file]"[g] <- paste0(SDRF$"comment[data file]"[g], ".zip")
  }
}
if (!"comment[technical replicate]" %in% colnames(SDRF)) {
  SDRF$"comment[technical replicate]" <- 1L # Please note so far none of our workflows support technical replicates!!!
}
if (!"comment[fraction identifier]" %in% colnames(SDRF)) { SDRF$"comment[fraction identifier]" <- Frac.map2$Fraction }
if (!"characteristics[biological replicate]" %in% colnames(SDRF)) {
  SDRF$"characteristics[biological replicate]" <- if ("Replicate" %in% colnames(Frac.map2)) {
    Frac.map2$Replicate
  } else { 1L }
  SDRF$"characteristics[biological replicate]"[is.na(SDRF$"characteristics[biological replicate]")] <- "pooled"
}
# if (!"comment[label]" %in% colnames(SDRF)) {
#   SDRF$"comment[label]" <- "label free" # Change this if doing TMT/SILAC!!!
# }
if (!"comment[cleavage agent details]" %in% colnames(SDRF)) {
  # Only trypsin is supported so far!
  SDRF$"comment[cleavage agent details]" <- #"NT=Trypsin;AC=MS:1001251;CS=(?⇐[KR])(?!P)"
    "NT=Trypsin;AC=MS:1001251"
}
rws <- seq_len(nr)
#
SDRF2 <- SDRF[, c("comment[data file]", "comment[fraction identifier]"), drop = FALSE]
colnames(SDRF2) <- c("MS raw file", "Fraction")
if (LabelType == "Isobaric") {
  SDRF2 <- cbind(Frac.map2[, "Sample name", drop = FALSE],
                 SDRF2)
}
#
wTest0 <- setNames(vapply(1L:nrow(myOntDF), \(i) { #i <- 1L
  x <- max(nchar(c(myOntDF$myOntology[i],
                   get(paste0(myOntDF$myOntology[i], 2))))) + 6L
  x <- if (is.na(x)) { 15L } else { max(c(as.integer(ceiling(x/10))*100L, 30L)) }
  return(x)
}, 1L), myOntDF$Name)
#
myOntDF$Candidate_col_root <- list(c("Cell Type", "Cell type"),
                                   c("Tissue", "Organ"),
                                   c("Disease", "Illness"),
                                   c("Developmental Stage", "Dev. Stage", "Developmental stage", "Dev. stage"),
                                   NA,
                                   NA,
                                   NA,
                                   c(NA, "Isobaric label details")[(LabelType == "Isobaric") + 1L],
                                   "PTM-enriched")
myOntDF$Candidate_col <- lapply(1L:nrow(myOntDF), \(i) { #i <- 8L
  candKols <- myOntDF$Candidate_col_root[[i]]
  candKols <- candKols[!is.na(candKols)]
  if (length(candKols)) {
    candKols <- unique(c(candKols,
                         gsub(" ", "", candKols),
                         gsub(" ", ".", candKols),
                         gsub(" ", "_", candKols),
                         gsub(" ", "-", candKols)))
    candKols <- c(candKols, toupper(candKols), tolower(candKols))
    candKols <- base::intersect(candKols, colnames(Frac.map2))
  }
  if (length(candKols)) {
    candKols <- candKols[vapply(candKols, \(k) { #k <- candKols[1L]
      sum(!unique(Frac.map2[[k]]) %in% c(get(myOntDF$myOntology[i]), get(paste0(myOntDF$myOntology[i], "2"))))
    }, 1L) == 0L]
  }
  return(candKols)
})
ALLIDS <- editOnts <- c()
wNotNA <- which(!is.na(myOntDF$Column))
#paste0("my", myOntDF$Name[wNotNA])
for (i in wNotNA) { #i <- wNotNA[1L]
  nm <- myOntDF$Name[i]
  myOntVal <- get(paste0(myOntDF$myOntology[i], "2"))
  if (length(myOntVal) == 1L) {
    SDRF[[myOntDF$Column[i]]] <- myOntVal
  } else {
    editOnts <- c(editOnts, nm)
    strtVal <- c()
    if (reload_SDRF && (myOntDF$Column[i] %in% colnames(SDRF))) {
      strtVal <- SDRF[[myOntDF$Column[i]]]
    } else {
      if (length(myOntDF$Candidate_col[[i]]) == 1L) {
        strtVal <- Frac.map2[[myOntDF$Candidate_col[[i]]]]
      }
    }
    strtVal <- base::intersect(strtVal, myOntVal)
    if (length(strtVal) != nr) { strtVal <- rep(myOntVal[1L], nr) }
    SDRF2[[nm]] <- shinySelectInput(strtVal,
                                    nm,
                                    myOntVal,
                                    paste0(wTest0[nm], "px"),
                                    FALSE)
    SDRF2[[paste0(nm, "___FD")]] <- shinyFDInput(nm, nr)
    ALLIDS <- c(ALLIDS,
                paste0(nm, "___", rws))
  }
}
idsL <- length(ALLIDS)
#
if (idsL) {
  wTest1 <- vapply(colnames(SDRF2), \(k) { #k <- colnames(SDRF2)[1L]
    if (nchar(k)) {
      if (k %in% names(wTest0)) { x <- wTest0[k] } else {
        k1 <- k
        if (k == "Sample name") { k1 <- "factor value[sample name]" }
        if (k == "MS raw file") { k1 <- "comment[data file]" }
        if (k == "Fraction") { k1 <- "comment[fraction identifier]" }
        if (k1 %in% colnames(SDRF)) {
          x <- if (k == "MS raw file") {
            max(nchar(c(k, sub(".*/", "", SDRF[[k1]]))))*8L + 6L
          } else {
            max(nchar(c(k, SDRF[[k1]])))*8L + 6L
          }
        } else {
          x <- 30L
        }
      }
    } else { x <- 30L }
    return(x)
  }, 1L)
  wTest2 <- sum(wTest1) + 15L + ncol(SDRF2)*5L
  wTest1 <- paste0(as.character(wTest1), "px")
  wTest1 <- aggregate((1L:length(wTest1))-1L, list(wTest1), c)
  wTest1 <- apply(wTest1, 1L, \(x) {
    x2 <- as.integer(x[[2L]])
    list(width = x[[1L]],
         targets = x2,
         names = colnames(SDRF2)[x2+1L])
  })
  g <- grep("___(FD|INCR)$", colnames(SDRF2))
  colnames(SDRF2)[g] <- ""
  appNm <- paste0(dtstNm, " - SDRF editor")
  uiB <- shiny::fluidPage(
    shinyjs::useShinyjs(),
    shinyWidgets::setBackgroundColor( # Doesn't work
      color = c(#"#F8F8FF",
        "#EBEFF7"),
      gradient = "linear",
      direction = "bottom"),
    shinyjs::extendShinyjs(text = jsFun$toggle_full_screen,
                  functions = c("toggleFullScreen")),
    #Dummy, hidden div to load arrow-down icon
    # shiny::tags$div(
    #   class = "container",
    #   style = "display: none;",
    #   shiny::tags$div(
    #     style = "margin-top: 50xp;",
    #     shiny::actionButton(
    #       "add_thing",
    #       label = "do it",
    #       class = "btn-success",
    #       icon = shiny::icon("arrow-down")
    #     )
    #   )
    # ),
    shiny::tags$head(shiny::tags$style(shiny::HTML("table {table-layout: fixed;"))), # So table widths can be properly adjusted!
    shiny::titlePanel(shiny::tag("u", "SDRF editor"),
                      appNm),
    shiny::h2(dtstNm), 
    shiny::h3("Assign controlled vocabulary descriptors to MS runs."),
    shiny::br(),
    shinyWidgets::actionBttn("saveBtn", "Save", icon = shiny::icon("save"), color = "success", style = "pill"),
    shinycssloaders::withSpinner(DT::DTOutput("SDRF_tbl", width = wTest2))
  )
  serverB <- \(input, output, session) {
    # Initialize output table
    SDRF3 <- SDRF # Output table
    #
    # Render dummy table
    output$SDRF_tbl <- DT::renderDT({ SDRF2 },
                                    FALSE,
                                    escape = FALSE,
                                    class = "compact",
                                    selection = "none",
                                    rownames = FALSE,
                                    editable = FALSE,
                                    options = list(dom = "t",
                                                   paging = FALSE,
                                                   ordering = FALSE,
                                                   autoWidth = TRUE,
                                                   columnDefs = wTest1,
                                                   scrollX = FALSE),
                                    # the callback is essential to capture the inputs in each row
                                    callback = htmlwidgets::JS("table.rows().every(function(i, tab, row) {
  var $this = $(this.node());
  $this.attr('id', this.data()[0]);
  $this.addClass('shiny-input-container');
});
Shiny.unbindAll(table.table().node());
Shiny.bindAll(table.table().node());"))
    #
    # Fill down
    sapply(1L:idsL, \(x) { #x <- 1
      id1 <- ALLIDS[x]
      id2 <- paste0(ALLIDS[x], "___FD")
      tmp <- unlist(strsplit(id1, "___"))
      fct <- tmp[[1L]]
      i <- as.integer(tmp[[2L]])
      if (i < nr) {
        shiny::observeEvent(input[[id2]],
                            {
                              x <- input[[id1]]
                              myOntVal <- get(paste0("my", fct, "2"))
                              tp <- typeof(myOntVal)
                              if (typeof(x) != tp) { x <- get(paste0("as.", tp))(x) }
                              for (k in (i+1L):nr) {
                                idK <- paste0(fct, "___", as.character(k))
                                shiny::updateSelectInput(shiny::getDefaultReactiveDomain(),
                                                         idK,
                                                         NULL,
                                                         myOntVal,
                                                         x)
                              }
                            })
        
      }
    })
    # Save
    shiny::observeEvent(input$saveBtn, {
      for (ont in editOnts) {
        typ <- typeof(get(paste0("my", ont, "2")))
        as.Fun <- get(paste0("as.", typ))
        SDRF3[[ont]] <- sapply(rws, \(i) {
          as.Fun(input[[paste0(ont, "___", i)]])
        })
      }
      assign("SDRF3", SDRF3, envir = .GlobalEnv)
      shiny::stopApp()
    })
    #shiny::observeEvent(input$cancel, { shiny::stopApp() })
    session$onSessionEnded(\() { shiny::stopApp() })
  }
  if (exists("SDRF3")) { rm(SDRF3) }
  appTxtB <- sub("myApp", "myAppB", sub("\\(ui", "(uiB", sub(", server", ", serverB", run_App)))
  runKount <- 0L
  while ((!runKount) || (!exists("appRunTest"))) {
    g <- shiny:::.globals
    g$appState <- NULL
    eval(parse(text = appTxtB), envir = .GlobalEnv)
    shinyCleanup()
    runKount <- runKount+1L
  }
  SDRF[, myOntDF$Column[match(editOnts, myOntDF$Name)]] <- SDRF3[, editOnts]
}
#
for (k in myKol) {
  k1 <- tolower(k)
  if (k == "Replicate") { k1 <- "biological replicate" }
  SDRF[[paste0("characteristics[", k1, "]")]] <- Frac.map2[[k]]
  SDRF[[paste0("factor value[", k1, "]")]] <- Frac.map2[[k]]
}
#
# TO DO:
#   For DIA, it is recommended to add a "comment[MS1 scan range]" (example value = "400m/z - 1200m/z")
#   -> get this from the method!!!
#
# Column order matters...
kol1 <- colnames(SDRF)
kol2 <- c("source name",
          grep("^characteristics\\[", kol1, value = TRUE),
          "assay name", "technology type",
          grep("^comment\\[", kol1, value = TRUE),
          grep("^factor value\\[", kol1, value = TRUE))
stopifnot(length(kol1) == length(kol2))
SDRF <- SDRF[, kol2]
if (LabelType == "Isobaric") {
  SDRF$`factor value[isobaric label]` <- NULL
  SDRF$`factor value[isobaric label details]` <- NULL
  SDRF$`characteristics[isobaric label]` <- NULL
  SDRF$`characteristics[isobaric label details]` <- NULL
}
#
#View(SDRF)
#writeClipboard(sdrfPth)
writeExprs <- expression({
  tst <- try({
    write.table(SDRF, sdrfPth, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
  }, silent = TRUE)
})
eval(writeExprs)
while (inherits(tst, "try-error") && grepl("cannot open the connection", tst[1L])) { # We only want this to happen if the file is locked for editing
  eval(writeExprs)
}
#openxlsx2::xl_open(sdrfPth)
#
if (pyTest$out) {
  cat("Validating SDRF file...\n")
  #outFl <- sub("\\.tsv$", "_validation_log.txt", sdrfPth) # Not a bad idea... but it's empty!
  #cmd <- paste0(pyTest$parse_sdrf, " validate-sdrf --use_ols_cache_only --sdrf_file \"", sdrfPth, "\" --out \"", outFl, "\"")
  cmd <- paste0(pyTest$parse_sdrf, " validate-sdrf --use_ols_cache_only --sdrf_file \"", sdrfPth, "\"")
  # NB:
  # I have added the --use_ols_cache_only argument because otherwise this could take forever!
  #cmd <- paste0(pyTest$parse_sdrf, " validate-sdrf-simple --use_ols_cache_only \"", sdrfPth, "\"") # Alternate...
  #cat(cmd)
  #writeClipboard(cmd)
  a <- system(cmd, intern = TRUE)
  #openwd(dirname(sdrfPth))
  if ((length(a) == 1L) && (a %in% c("Everything seems to be fine. Well done.",
                                     "SDRF file is valid!"))) {
    cat(sub("[.!]$", "...", a), "\nbut remember to also check it manually!\n\n")
  } else {
    cat(paste(a, collapse = "\n"), "\n\n")
  }
} else {
  warning("Could not run automated sdrf-pipelines tests of the SDRF. You may need to ")
}
