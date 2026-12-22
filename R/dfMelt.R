#' dfMelt
#'
#' @description 
#' Wrapper function for utils::stack(), allowing faster melting of data.frames or lists of data.frames!
#' (May involve type conversion if melted columns are of different type.)
#' 
#' WARNING: This function is recursive but in an inverted manner: if dealing with n nested lists of data.frames, it will consider 1 to be the deepest and n the shallowest (for the purpose of default L1-L(n) column names).
#' 
#' @param df A data.frame (matrices get silently converted to data.frame). May also be a list of data.frames, which is then traversed recursively until a data.frame is hit.
#' @param ColNames Column names of the final output data frame. Must be the same length as the final expected data.frame, otherwise this will break. If missing we use as default c("variable", "value"). We add "L1"-"L2"..."L(n)" for nested lists, where "L1" is the most deeply nested list (!!!this is the inverse to standard melt practice!!!)
#' @param id.vars Id variables - column name only, column indices are not supported! If missing, all columns are assumed to be measure variables.
#' @param asDT Return a data.table? Logical, default = FALSE
#' 
#' @details
#' Meant for "matrix-in-a-data.frame", does not handle columns of type list!
#' Should be much faster than reshape::melt.data.frame(), and frees us from this dependency.
#' But this is an in-house solution so may not fully substitute.
#' 
#' @returns
#' A melted (molten?) data.frame.
#' 
#' @examples
#' df <- as.data.frame(matrix(rnorm(1000L), ncol = 10L))
#' df2 <- dfMelt(df)
#' 
#' lst <- list(list(df1 = data.frame(x1 = 1L:3L, nms = paste0("id_", 1L:3L), x2 = 4L:6L, x3 = c("a", "b", "c")),
#'                  df2 = data.frame(x1 = 8L:9L, nms = paste0("id_", 4L:5L), x2 = 10L:11L, x3 = c("d", "e"))),
#'             list(df3 = data.frame(x1 = 10L:11L, nms = paste0("id_", 6L:7L), x2 = 4L:5L, x3 = c("f", "g")),
#'                  df2 = data.frame(x1 = 12L, nms = "id_8", x2 = 6.5, x3 = c("h"))))
#' dfMelt(lst, id.vars = c("x1", "nms"))
#' dfMelt(lst)
#' 
#' @export

dfMelt <- function(df,
                   ColNames,
                   id.vars,
                   asDT = FALSE,
                   .depth = 0L) {
  #DefArg(dfMelt)
  #df <- as.data.frame(matrix(rnorm(1000L), ncol = 10L))
  #df <- temp; ColNames <- c("Label", "Sample", "value"); id.vars <- "Rowname"
  if (missing(id.vars) || is.null(id.vars)) { id.vars <- c() }
  l_IDvars <- length(id.vars)
  colTst <- !missing(ColNames)
  if (.depth || (!colTst || is.null(ColNames) || (!length(ColNames)))) {
    ColNames <- c(id.vars, "variable", "value")
  }
  stopifnot(is.logical(asDT),
            length(asDT) == 1L,
            !is.na(asDT),
            !anyDuplicated(id.vars))
  if (inherits(df, "list")) {
    # If we have a list
    if (.depth == 0L) { warning("dfMelt: list input detected!") }
    w <- if (is.null(names(df))) { seq_along(df) } else { which(is.na(names(df)) | (names(df) == "")) }
    if (length(w)) { names(df)[w] <- as.character(w) }
    res <- lapply(seq_along(df), \(i) { #i <- 1L
      x <- dfMelt(df[[i]],
                  id.vars = id.vars,
                  .depth = .depth + 1L)
      if (!is.null(x)) {
        x[[paste0("L", .depth + 1L)]] <- names(df)[i]
      }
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
  if (is.matrix(df)) { df <- as.data.frame(df) } # Stack needs a data.frame
  stopifnot(is.data.frame(df))
  nc <- ncol(df)
  nr <- nrow(df)
  if ((!nc) || (!nr)) {
    if (!nr) { df <- setNames(as.data.frame(lapply(ColNames, \(x) { logical(0) })), ColNames) }
    if (asDT) { data.table::setDT(df) }
    return(df)
  }
  # Check that we do not have lists in our data.frame column
  stopifnot(all(vapply(df, is.atomic, TRUE)))
  #
  if (l_IDvars) {
    stopifnot(is.character(id.vars),
              sum(!id.vars %in% colnames(df)) == 0L)
    if (!length(base::setdiff(colnames(df), id.vars))) {
      stopifnot(length(ColNames) == nc,
                length(id.vars) == nc)
      colnames(df) <- ColNames
      if (asDT) { data.table::setDT(df) }
      return(df)
    }
    ids <- df[, id.vars, drop = FALSE]
    df <- df[, base::setdiff(colnames(df), id.vars), drop = FALSE]
  }
  nc <- ncol(df) # Update
  df <- utils::stack(df)
  df <- df[, 2L:1L]
  stopifnot(length(ColNames) == l_IDvars + ncol(df))
  colnames(df) <- ColNames[(1L + l_IDvars):length(ColNames)]
  if (l_IDvars) {
    colnames(ids) <- ColNames[1L:l_IDvars]
    rownames(ids) <- NULL
    ids <- ids[rep(seq_len(nrow(ids)), times = nc), , drop = FALSE]
    df <- cbind(ids, df)
  }
  if (asDT) { data.table::setDT(df) } # No assignment needed since setDT() converts in place!
  return(df)
}
