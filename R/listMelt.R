#' listMelt
#'
#' @description 
#' Wrapper function for utils::stack(), allowing much faster and efficient melting of simple lists, i.e. lists where each element is a 1-dimension vector.\cr
#' Supports nested lists through recursive calls, adding one column per list level. Each leaf element must be a one-dimensional atomic vector.\cr
#' 
#' @param List A list.
#' @param Names Names to apply to each element, if missing. Can be convenient in case you want to preserve Name's original non-character data type (e.g. numeric).
#' @param ColNames Column names of the output data frame. Default = c("value", "L1"); note the reverse order compared with classic melt!
#' @param asDT Return a data.table? Logical, default = FALSE
#' 
#' @details
#' This function allows much faster melting than reshape::melt.list(). It supports nested lists through recursive calls, provided that each leaf element is a one-dimensional atomic vector.
#'
#' @returns
#' A data.frame (or data.table if asDT = TRUE). The first column contains the values; subsequent columns identify the corresponding list elements at each nesting level. The default column names are "value", "L1", "L2", etc. Note that the value column comes first, unlike the usual ordering in classic reshape::melt().
#' 
#' @examples
#' temp <- listMelt(strsplit(PG$"Protein IDs", ";"), PG$id, c("Protein accession", "PG id"))
#' 
#' @export

listMelt <- function(List,
                     Names,
                     ColNames,
                     asDT = FALSE,
                     .depth = 0L) {
  #List <- prjcts
  #DefArg(listMelt)
  if (!inherits(List, "list")) { List <- as.list(List) }
  stopifnot(is.logical(asDT),
            length(asDT) == 1L,
            !is.na(asDT))
  toInt <- FALSE
  colTst <- !missing(ColNames)
  if (.depth || (!colTst || is.null(ColNames) || (!length(ColNames)))) {
    ColNames <- c("value", "L1")
  }
  #
  lL <- length(List)
  w <- which(lengths(List) > 0L) # Filter necessary to avoid not only warning for empty elements ("In stack.default(List) : non-vector elements will be ignored"),
  # but also a bug which would cause improper names assignment if the list contains empty elements!!!
  if (!length(w)) {
    List <- data.frame(value = logical(0), L1 = character(0))
    colnames(List) <- ColNames
    if (asDT) { data.table::setDT(List) }
    return(List)
  }
  nmsTst <- !missing(Names)
  if (nmsTst) {
    stopifnot(length(Names) == lL)
    # Important to catch improper usage!!!
  } else {
    if (!is.null(names(List))) {
      Names <- names(List)
    } else {
      Names <- as.character(seq_along(List))
      toInt <- TRUE
    }
  }
  # if (length(Names) != lL) {
  #   Names <- as.character(seq_along(List))
  #   toInt <- TRUE
  # }
  #
  if (!all(vapply(List, \(x) { is.atomic(x) && is.null(dim(x)) }, TRUE))) {
    if (.depth == 0L) { warning("listMelt: nested input list detected!") }
    res <- lapply(seq_along(List), \(i) { #i <- 1L #i <- 2L
      x <- listMelt(List[[i]],
                    .depth = .depth + 1L)
      if (!nrow(x)) { return() }
      x[[paste0("L", .depth + 1L)]] <- Names[i]
      return(x)
    })
    res <- do.call(plyr::rbind.fill, res)
    if (colTst) { # Apply ColNames only if they are the argument values, not automatically-generated defaults 
      stopifnot(length(ColNames) == ncol(res))
      colnames(res) <- ColNames
    }
    if (asDT) { data.table::setDT(res) }
    return(res)
  }
  #
  List <- setNames(List[w], as.character(w))
  #List <- setNames(lapply(List, unlist), names(List)) # Very unsafe! Dropped for now, let's see...
  List <- utils::stack(List)
  Names <- Names[w] # Do NOT forget that filter!
  stopifnot(length(ColNames) == 2L)
  colnames(List) <- c(ColNames[1L], "ind")
  List$ind <- as.integer(List$ind)
  List[[ColNames[2L]]] <- Names[List$ind]
  if (toInt) { List[[ColNames[2L]]] <- as.integer(List[[ColNames[2L]]]) }
  List$ind <- NULL
  if (asDT) { data.table::setDT(List) } # No assignment needed since setDT() converts in place!
  return(List)
}
