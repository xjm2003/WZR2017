#  package WZR2017
#  estimations of causal effect with outcomes truncated by death
#  realization of "Identification and estimation of causal effects with outcomes truncated by death"
#
#' Display an SACE result.
#'
#' @export
#' @param SACE SACE object, results of PROP_ER, PROP_SM, PROP_NI or Naive
#' 
#' @return Called for its side effect of printing. Returns `NULL` invisibly.
#' 
#' @examples
#' data<-makedata(1000,0,0)
#' sace<-PROP_ER(data)
#' printSACE(sace)
printSACE <- function(SACE) {
    cat("Survivor Average Causal Effect =", SACE$sace)
  if (!is.null(SACE$sace_var)){
    cat("(Standard Error = ", sqrt(SACE$sace_var), ")", sep = "") }
    cat('\n')
}