#######################################################
###                                                 ###
### Finalize analysis, move data, cleanup folder... ###
###                                                 ###
#######################################################

# Save session info
dir <- paste0(wd, "/Workflow control")
if (!dir.exists(dir)) { dir.create(dir, recursive = TRUE) }
writeLines(capture.output(sessionInfo()), paste0(dir, "/sessionInfo.txt"))

# Copy script itself and guide to the results there:
if (dirname(ScriptPath) != wd) { file.copy(ScriptPath, wd, overwrite = TRUE) }
file.copy(system.file("extdata", paste0("Guide_to_the_Results_", c("", "no ")[match(scrptType,
                                                                                    c("withReps", "noReps"))],
                                        "Rep.docx"), package = "proteoCraft"), wd, overwrite = TRUE)

## Copy final results to the delivery folder
RPath %<o% as.data.frame(library()$results)
RPath <- normalizePath(RPath$LibPath[match("proteoCraft", RPath$Package)], winslash = "/")
libPath %<o% paste0(RPath, "/proteoCraft")
homePath %<o% paste0(normalizePath(Sys.getenv("HOME"), winslash = "/"), "/R/proteoCraft")
dirLocsFl <- paste0(homePath, "/Default_locations.xlsx")
dirLocs <- openxlsx2::read_xlsx(dirLocsFl)
if (exists("outDir") && (length(outDir) == 1L) && (!is.na(outDir)) && dir.exists(outDir)) {
  dflt <- outDir
} else {
  dflt <- dirLocs$Path[match("Results delivery folder", dirLocs$Folder)]
}
if (!dir.exists(dflt)) { dflt <- wd }
outDir %<o% rstudioapi::selectDirectory("Select data delivery folder",
                                        path = dflt)
outDir <- normalizePath(outDir, winslash = "/") # In case it started e.g. with "~"
ok2Deliver %<o% (exists("outDir") && (length(outDir) == 1L) && (!is.na(outDir)) && dir.exists(outDir))
dataDeliveryOk %<o% FALSE
if (ok2Deliver) {
  Tsts <- list()
  # - 1/ MS files
  dir <- paste0(outDir, "/1_MS_files")
  if (!dir.exists(dir)) { dir.create(dir, recursive = TRUE) }
  if (writeRaws) {
    Tsts$"MS files" <- list()
    xst <- vapply(rawFiles, file.exists, TRUE)
    if (sum(!xst)) {
      if (sum(!xst) == length(rawFiles)) {
        msg <- "None of your MS files could be located. We will not be able to copy them to the delivery folder!"
        Tsts$"MS files" <- 1L
      } else { msg <- "Some of your MS files could be located, they will not be copied to the delivery folder!" }
      warning(msg)
    }
    w <- which(xst)
    ext <- sub(".*\\.", "", rawFiles[w])
    for (xt in unique(ext)) {
      w2 <- which(ext == xt)
      eval(parse(text = paste0("copFun <- fs::", c("file", "dir")[(xt == "d")+1L], "_copy")), envir = .GlobalEnv)
      cat(" - Copying MS raw files to\n\t\t", dir, "\n\n")
      for (fl in rawFiles[w[w2]]) {
        Tsts$"MS files"[[fl]] <- try(copFun(fl, dir, overwrite = FALSE), silent = TRUE)
      }
    }
  } else {
    if (!length(list.files(dir))) {
      file.copy(system.file("extdata", "MS_files.txt", package = "proteoCraft"), dir, overwrite = TRUE)
    }
  }
  # - 2 Input directories
  topSrchDir <- paste0(outDir, "/2_Search(es)")
  if (!dir.exists(topSrchDir)) { dir.create(topSrchDir, recursive = TRUE) }
  Tsts$"Search folder" <- list()
  if (writeSearch) {
    cat(" - Copying search results to\n\t\t", topSrchDir, "\n\n")
    tstFl <- file.exists(inDirs)
    tstDr <- dir.exists(inDirs)
    wDr <- which(tstDr)
    wFl <- which(tstFl & (!tstDr))
    lapply(1L:length(inDirs), \(dir_i) { #dir_i <- 1L #dir_i <- 2L
      rs <- FALSE
      inDir <- inDirs[dir_i]
      destDirOK <- FALSE
      if (dir_i %in% wFl) {
        fl1 <- basename(inDir)
        doYouCopy <- TRUE
        inDirNm <- sub("\\.[^.]+$" , "", sub(".*/" , "", inDir))
        kount <- 0L
        while (!destDirOK) {
          destDir <- paste0(topSrchDir, "/", inDirNm, c("", paste0("v", as.character(kount)))[(kount > 0L)+1L])
          if (dir.exists(destDir)) {
            fls2 <- list.files(destDir, recursive = TRUE, full.names = TRUE) # Does it already contain stuff?
            if (length(fls2)) { # Yes? Then...
              flsTbl2 <- data.frame(File = fls2,
                                    Name = basename(fls2),
                                    Size = base::file.size(fls2))
              fls2 <- flsTbl2$Name
              destDirOK <- fl1 %in% fls2 # All the files should be here...
              if (destDirOK) {
                m12 <- match(fl1, fls2)
                destDirOK <- base::file.size(flsTbl1$File) == base::file.size(flsTbl2$File[m12]) # ... and they should have the same size
              }
              if (!destDirOK) { kount <- kount+1L }
            } else {
              destDirOK <- doYouCopy <- TRUE
            }
          } else { destDirOK <- doYouCopy <- TRUE }
          if (!destDirOK) {
            fs::file_copy(inDir, destDir)
            destDirOK <- TRUE
          }
        }
      }
      if (dir_i %in% wDr) {
        inDirNm <- sub(".*/" , "", inDir)
        fls1 <- list.files(inDir, recursive = TRUE, full.names = TRUE) # Compare with what we want to copy
        doYouCopy <- length(fls1) > 0L
        if (!doYouCopy) {
          warning(paste0("     NB: input directory \"", inDir, "\" is currently empty!\n         did you clear it since starting this analysis?"))
        } else {
          flsTbl1 <- data.frame(File = fls1,
                                Name = basename(fls1),
                                Size = base::file.size(fls1))
          fls1 <- flsTbl1$Name
          kount <- 0L
          while (!destDirOK) {
            destDir <- paste0(topSrchDir, "/", inDirNm, c("", paste0("v", as.character(kount)))[(kount > 0L)+1L])
            if (dir.exists(destDir)) {
              fls2 <- list.files(destDir, recursive = TRUE, full.names = TRUE) # Does it already contain stuff?
              if (length(fls2)) { # Yes? Then...
                flsTbl2 <- data.frame(File = fls2,
                                      Name = basename(fls2),
                                      Size = base::file.size(fls2))
                fls2 <- flsTbl2$Name
                destDirOK <- sum(!fls1 %in% fls2) == 0L # All the files should be here...
                if (destDirOK) {
                  m12 <- match(fls1, fls2)
                  destDirOK <- sum(base::file.size(flsTbl1$File) != base::file.size(flsTbl2$File[m12]),
                                   na.rm = TRUE) == 0L # ... and they should have the same size
                }
                if (!destDirOK) { kount <- kount+1L }
              } else {
                destDirOK <- doYouCopy <- TRUE
              }
            } else { destDirOK <- doYouCopy <- TRUE }
          }
          if (doYouCopy) {
            flsTbl1$New <- paste0(destDir, "/", flsTbl1$Name)
            flsTbl1$NewExists <- file.exists(flsTbl1$New)
            w <- which(!flsTbl1$NewExists)
            if (length(w)) {
              tmpDir <- paste0(outDir, "/tmp_", dir_i)
              if (!dir.exists(tmpDir)) { dir.create(tmpDir, recursive = TRUE) }
              tst <- try(fs::dir_copy(inDir, tmpDir), silent = TRUE)
              rs <- !inherits(Tsts$"Search folder", "try-error")
              if (rs) { file.rename(paste0(tmpDir, "/", inDirNm), destDir) }
            }
          }
        }
      }
      return(rs)
    })
    Tsts$"Search folder - outcome" <- sum(vapply(Tsts$"Search folder", inherits, TRUE, "try-error")) == 0L
    if (Tsts$"Search folder - outcome") {
      tmp <- c(paste0("These are the search engine", c("'s", "s'")[(length(unique(SearchSoft)) > 1L)+1L], " output files."),
               "Please save them to one of your own groups' shares then delete them from here to free up space.",
               "Once this is done please send us a confirmation email.",
               "",
               "Keep these files preciously as you may need to upload them as supporting data for publications.",
               "")
      write(tmp, paste0(topSrchDir, "/Search_results.txt"))
      lapply(1L:length(inDirs), \(dir_i) { #dir_i <- 1L
        tmpDir <- paste0(outDir, "/tmp_", dir_i)
        unlink(tmpDir, TRUE, TRUE)
      })
    }
  } else {
    if (!"Search_results.txt" %in% list.files(topSrchDir)) {
      tmp <- c("Output files from the search(es), as well as details about search parameters, are available from the facility upon request.",
               "")
      write(tmp, paste0(topSrchDir, "/Search_results.txt"))
    }
  }
  #
  # - 3 Post-processing directory
  # - 3a) remove empty directories
  tstDrs <- list.dirs(wd, full.names = TRUE, recursive = TRUE)
  tstDrs2 <- unique(dirname(list.files(wd, full.names = TRUE, recursive = TRUE)))
  tstDrs2 <- unique(unlist(lapply(strsplit(tstDrs2, "/"), \(x) {
    x <- unlist(x) 
    vapply(1L:length(x), \(y) { paste(x[1L:y], collapse = "/") }, "")
  })))
  tstDrs <- base::setdiff(tstDrs, tstDrs2)
  if (length(tstDrs)) { for (dr in tstDrs) { unlink(dr) } } # Remove empty directories
  # - 3b) create final output directory
  g <- grep("^3(\\.[0-9]+)?_", list.dirs(outDir, FALSE, FALSE), value = TRUE)
  kount <- length(g)
  procDir %<o% paste0(outDir, "/3.", kount, "_Post_processing_", Sys.Date())
  tmpDr <- normalizePath(tempdir(), "/")
  tmpDr1 <- paste0(tmpDr, "/_dat")
  if (!dir.exists(tmpDr1)) { dir.create(tmpDr1, recursive = TRUE) }
  # - 3c) most backup files are skipped, except the main backup
  allMyBckps <- list.files(bckpsDir, recursive = TRUE, full.names = TRUE) # Move all backup files out of the way for now
  allMyBckps <- grep("/Backup\\.RDS$", allMyBckps, value = TRUE, invert = TRUE, ignore.case = TRUE) # We do want to export the final Backup.RDS file: it is large, but useful to have
  if (length(allMyBckps)) {
    tmpDr2 <- paste0(tmpDr, "/_bckps")
    if (!dir.exists(tmpDr2)) { dir.create(tmpDr2, recursive = TRUE) }
    allMyBckps2 <- sub(topattern(bckpsDir), tmpDr2, allMyBckps)
    fs::file_move(allMyBckps, allMyBckps2)
  }
  # - 3d) copy analysis results
  cat(" - Copying processing results from\n\t\t", wd, "\n   to\n\t\t", procDir, "\n\n")
  if (dir.exists(procDir)) { unlink(procDir) }
  Tsts$"Data analysis" <- try(fs::dir_copy(wd, tmpDr1, overwrite = FALSE), silent = TRUE)
  if (inherits(Tsts$"Data analysis", "try-error")) {
    warning("Analysis results not copied to destination - usually this is a path length issue.\nYou will have to copy them manually.")
    Tsts$"Data analysis" <- FALSE
  } else {
    tmpDr1a <- paste0(tmpDr1, "/", basename(wd))
    if (is.character(Tsts$"Data analysis") && (Tsts$"Data analysis" == tmpDr1a)) {
      Tsts$"Data analysis" <- file.rename(tmpDr1a, procDir)
      unlink(paste0(procDir, "/.RHistory"))
    } else {
      warning("Analysis results not copied to destination - usually this is a path length issue.\nYou will have to copy them manually.")
      Tsts$"Data analysis" <- FALSE
    }
  }
  # - 3e) move backup files back
  if (length(allMyBckps)) { # Now put them back in their original place
    fs::file_move(allMyBckps2, allMyBckps)
    unlink(tmpDr2)
  }
  dataDeliveryOk <- is.logical(Tsts$"Data analysis") && (!is.na(Tsts$"Data analysis")) && Tsts$"Data analysis"
}
if (dataDeliveryOk) {
  # Re-organize final folder
  fls <- list.files(procDir, full.names = TRUE,
                    recursive = FALSE, include.dirs = FALSE) # Explicit... still doesn't work, I get dirs too...
  fls <- fls[!dir.exists(fls)] # ... so redundant filtering!
  fls <- fls[!grepl(paste0("^", dtstNm, " - .+\\.html$"), basename(fls))]
  fls <- base::setdiff(fls, sub(topattern(wd), procDir, repFl))
  if (length(fls)) {
    procParDir <- paste0(procDir, "/_param")
    if (!dir.exists(procParDir)) { dir.create(procParDir, recursive = TRUE) }
    fs::file_move(fls, paste0(procParDir, "/", basename(fls)))
  }
  #
  #openwd(procDir)
}
# - 4 Cleanup!
if (dataDeliveryOk) {
  cleanUp <- c(TRUE, FALSE)[match(svDialogs::dlg_message("Should we cleanup the temporary folder? (parameter files will remain)", "yesno")$res, c("yes", "no"))]
  if (cleanUp) {
    drs <- list.dirs(wd, recursive = FALSE, full.names = TRUE)
    drs <- drs[!basename(drs) %in% c("_backups", "_param")] # These are not removed! We need them for if we want to rerun!
    if (length(drs)) { unlink(drs, TRUE, TRUE) }
    #openwd(wd)
  }
}

# End logging:
if (scrptType == "withReps") { sink(NULL, type = "message") }
#base::close(logcon)
rm(list = base::setdiff(ls(), .obj))
Script <- readr::read_lines(ScriptPath)
gc()
source(parSrc)
invisible(parallel::parLapply(parClust, 1L:N.clust, \(x) { rm(list = ls());gc() }))
setwd(wd); saveImgFun(backupFls["Main"]) # Leave an ultimate backup in the temporary folder
#loadFun(backupFls["Main"])

# Also save a citations report
if (dataDeliveryOk) { setwd(procDir) } else { setwd(wd) }
invisible(suppressMessages({
  grateful::cite_packages(out.dir = ".", pkgs = "Session", quiet = TRUE)
}))

# Cleanup
locsFl <- paste0(homePath, "/Default_locations.xlsx")
locs <- openxlsx2::read_xlsx(locsFl)
archDirDflt <- locs$Path[match("Archive folder (searches)", locs$Folder)]
archDirDflt <- archDirDflt[dir.exists(archDirDflt)]

#
if (dataDeliveryOk && (length(archDirDflt) == 1L)) {
  inDirs2 <- grep(topattern(archDirDflt), inDirs, value = TRUE, invert = TRUE)
  L <- length(inDirs2)
  inDirs2Arch <- c()
  if (L == 1L) {
    msg <- "Archive input (= search) folder?"
    archiveIndirs <- c(TRUE, FALSE)[match(svDialogs::dlg_message(msg, "yesno")$res, c("yes", "no"))]
    inDirs2Arch <- inDirs2[archiveIndirs]
  }
  if (L > 1L) { 
    msg <- paste0("Which input (= search) folder(s) would you like to archive?")
    opt <- sub(".*/", ".../", inDirs2)
    nc <- max(c(nchar(opt), 200L))
    opt <- vapply(opt, \(x) { paste(c(x, rep(" ", nc-nchar(x))), collapse = "") }, "")
    archiveIndirs <- svDialogs::dlg_list(opt, opt, TRUE, title = msg)$res
    inDirs2Arch <- inDirs2[match(archiveIndirs, opt)]
  }
  if (length(inDirs2Arch)) {
    archDir <- rstudioapi::selectDirectory("Navigate to target group folder in proteomics search archive",
                                           path = archDirDflt)
    projNm <- sub(".*/", "", outDir)
    tst <- grepl(paste0("/", projNm, "$"), archDir)
    if (!tst) { archDir <- paste0(archDir, "/", projNm) }
    if (!dir.exists(archDir)) { dir.create(archDir, recursive = TRUE) }
    lapply(inDirs2Arch, \(inDir) { #inDir <- inDirs2Arch[1L]
      inDirArch <- paste0(archDir, "/", sub(".*/", "", inDir))
      if (!dir.exists(inDirArch)) { dir.create(inDirArch, recursive = TRUE) }
      fls <- list.files(inDir, recursive = TRUE#, all.files = TRUE
      )
      if (length(fls)) { # Checking because we may already have archived...
        source(parSrc)
        parallel::clusterExport(parClust, list("fls", "inDir", "inDirArch"), envir = environment())
        parallel::parLapply(parClust, 1L:length(fls), \(x) { #x <- 1L
          fl <- fls[x]
          oldFl <- paste0(inDir, "/", fl)
          nuFl <- paste0(inDirArch, "/", fl)
          nuDr <- sub("/[^/]+$", "", nuFl)
          if (!dir.exists(nuDr)) { dir.create(nuDr, recursive = TRUE) }
          fs::file_move(oldFl, nuFl)
        })
        write(c(paste0("The data in this folder was archived on ", Sys.Date(), "; its new location is:"),
                paste0("\t", inDirArch),
                ""),
              paste0(inDir, "/Archiving_log.txt"))
        drs <- list.dirs(inDir, recursive = TRUE, full.names = TRUE)
        drs <- base::setdiff(drs, inDir)
        fls <- list.files(inDir, recursive = TRUE)
        if (length(drs) && (length(fls) == 1L) && (fls == "Archiving_log.txt")) {
          for (dr in drs) { unlink(dr, TRUE, TRUE) }
        }
      }
      return(TRUE)
    })
  }
}

# Save final state of the environment
# This is done within the destination folder (outDir) because it will restart the session so has to be done last
# (this will interrupt the script flow so all commands queued after that are gone)
if (dataDeliveryOk) { dr <- procDir } else { dr <- wd }
setwd(dr)
pkgs <- gtools::loadedPackages()
dscrptFl <- paste0(dr, "/DESCRIPTION")
tmp <- paste0(do.call(paste, c(pkgs[, c("Name", "Version")], sep = " (")), ")")
tmp <- paste0("Depends: ", paste(tmp, collapse = ", "))
write(tmp, dscrptFl)
renv::snapshot(force = TRUE, prompt = FALSE, type = "explicit")
if (exists("renv") && renv) { try(renv::deactivate(), silent = TRUE) }
setwd(wd)

# Done!
setwd("..")
