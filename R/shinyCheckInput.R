#' shinyCheckInput
#'
#' @description 
#' Convenience wrapper for shiny::checkboxInput for use in DT data table columns.
#' 
#' @param startVal Starting values of each checkbox.
#' @param root Root of the created input names. Names generated will be of the form "root___i", where i is the 1:n row number.
#' @param width The width of the input, e.g. "40px", or "100\%"; see htmltools::validateCssUnit().\cr Default = "15px"
#' 
#' @examples
#' # Use within a shiny server as below:
#' 
#' server <- function(input, output, session) {
#' 
#'   Table$CheckBox <- shinyCheckInput(Table$UseThisSample)
#' 
#' }
#' 
#' @export

shinyCheckInput <- function(startVal,
                            root = "check",
                            width = "15px") {
  l <- length(startVal)
  stopifnot(l > 0L)
  rg <- seq_len(l)
  ids <- paste0(root, "___", as.character(rg))
  inputs <- vapply(rg, \(i) {
    as.character(shiny::checkboxInput(ids[i],
                                      NULL,
                                      as.logical(startVal[i]),
                                      width))
  }, "")
  inputs
}
