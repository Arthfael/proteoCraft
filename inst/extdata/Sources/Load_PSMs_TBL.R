# Load and process Proteome Discoverer PSMs export table
#
isDIA_i <- isDIA[inDirs[dir_i]]
psmFls_i <- inDirs[dir_i]
if (SearchSoft[dir_i] == "PROTEOMEDISCOVERER") {
  tmp <- data.table::fread(psmFls_i, integer64 = "numeric", check.names = FALSE, data.table = FALSE)
  lbls <- c("label-free", "TMT0plex", "TMTpro0plex", "TMT2plex", "TMT6to11plex", "TMTpro16plex",
            "iodoTMT0plex", "iodoTMT6plex",
            "aminoxyTMT0plex", "aminoxyTMT6plex",
            "iTRAQ4plex", "iTRAQ8plex")
  labelType_i <- svDialogs::dlg_list(lbls, lbls[1L])$res # Could be SILAC in future, will need to be detected!
  ev_TBL2MQ <- PD_to_MQ(tmp,
                       Isobaric = labelType_i != lbls[1L],
                       Label = labelType_i,
                       filter = TRUE)
}
if (SearchSoft[dir_i] == "SPECTRONAUT") {
  warning("Support for Spectronaut is experimental at the moment: the converter hasn't been tested!")
  ev_TBL2MQ <- SN_to_MQ(psmFls_i,
                        cl = parClust)
}
if (SearchSoft[dir_i] == "ALPHADIA") {
  warning("Support for alphaDIA is experimental at the moment: the converter hasn't been tested!")
  ev_TBL2MQ <- alphaDIA_to_MQ(psmFls_i,
                              cl = parClust)
  
}
if (SearchSoft[dir_i] == "SAGE") {
  stop("SAGE is not supported yet: convertor pending!")
}
if (SearchSoft[dir_i] == "PEAKS") {
  stop("Peaks is not supported yet: convertor pending!")
}
if (SearchSoft[dir_i] == "SCAFFOLD") {
  stop("Scaffold is not supported yet: convertor pending!")
}
#
cat(" -> Done!\n")
ev_i <- ev_TBL2MQ$Evidence
ev_i$Search_ID <- inDirs[dir_i]
mods_i <- ev_DIANN2MQ$PTMs
rawFiles_i <- unique(ev_i$"Raw file path")
rawFiles_i_2 <- sub(".*/", "", rawFiles_i, ignore.case = TRUE)
pat <- if (SearchSoft[dir_i] == "PROTEOMEDISCOVERER") {
  "\\.(raw|mz(X?ML|Data)|MGF)$" # We can be specific here, since we know what file types are currently supported
} else {
  "\\.[^.]+$"
}
rawFiles_i_2 <- sub(pat, "", rawFiles_i_2, ignore.case = TRUE)
fracMap_i <- data.frame("Raw file" = rawFiles_i,
                        "Raw files name" = rawFiles_i_2,
                        "Parent sample" = rawFiles_i_2,
                        "Fraction" = 1L,
                        "Use" = TRUE,
                        check.names = FALSE)
minPepSz_i <- min(nchar(ev_i$Sequence))
missed_i <- max(lengths(strsplit(ev_i$Sequence, "R|K")))-1L
#
# MatMet text template: cannot do this when input is just a PSMs export!
#
searchTxt_i <- "TEMPLATE"
searchOutputs[[dir_i]] <- list(ev = ev_i,
                               Software_param = list(Software = SearchSoft[dir_i],
                                                     MinPepSz = minPepSz_i,
                                                     Missed = missed_i,
                                                     Vers = NA,
                                                     LabelType = labelType_i),
                               PSMsFls = psmFls_i,
                               Mods = mods_i,
                               Fastas = NA,
                               isDIA = isDIA_i,
                               Raw_files = list(Full = rawFiles_i,
                                                Names = rawFiles_i_2),
                               FracMap = fracMap_i,
                               MatMet_txt = searchTxt_i)
