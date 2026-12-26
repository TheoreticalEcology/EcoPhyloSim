#' @title Rank Abundance Curve
#' @description Plots the rank abundance curve of a simulation result and returns the ranked abundances.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}; only the species matrices (\code{specMat}) and the recorded generations are used.
#' @param which.result Integer or integer vector, determines which results should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used. With several results, e.g. \code{c(18, 19, 20)}, or "all", these results are shown in one plot (see 'Details').
#' @param plot Logical, whether to plot the RAC (default TRUE).
#' @param type Type of plot, "line" (default) or "bar" (only for a single result).
#' @param title String, determining the title of the plot.
#' @details Each species is given a rank according to their abundance (highest = rank 1). Then the species' abundance is plotted in dependency of their rank. It can be used as an indicator for the amount of equally abundant species a community can support. \cr\cr If which.result = "all" or contains several results, these results are shown in one plot. The colors of the lines are plotted as a gradient from blue (first results) to red (end result).
#' @return A data frame with the columns \code{result} (the name of the result in \code{simu$Output}, e.g. "gen1000"), \code{generation}, \code{rank}, \code{abundance} and \code{species}, sorted by ascending rank within each result; with several results, the rows of all results. Returned invisibly if \code{plot = TRUE}. In version 0.3.3, \code{result} was missing, \code{generation} was only added for several results, and the other names began with a capital letter.
#' @seealso \code{\link{sac}} for the species area curve.
#' @family plots
#' @example inst/examples/plotRAC-help.R
#' @export

rac <- function(simu, which.result = NULL, plot = TRUE, type = "line", title = "RAC"){
  checkmate::assert_flag(plot)
  checkmate::assert_choice(type, c("line", "bar"))
  
  simulations <- .whichResults(simu, which.result)
  if (plot && type == "bar" && length(simulations) > 1) stop("type = 'bar' is only possible for a single result")
  
  colfunc <- colorRampPalette(c("blue", "red"))
  cols<-colfunc(length(simulations))
  
  RAC<-list()
  max_abundance<-0
  max_rank<-0
  
  for(i in simulations){
    simu_t <- simu$Output[[i]]
    matrix <- simu_t$specMat
    
    Abundances <- as.data.frame(table(matrix))
    sel <- order(Abundances$Freq, decreasing=TRUE)
    RAC[[i]] <- data.frame(rank = seq(1,length(Abundances$Freq),1), 
                  abundance = Abundances$Freq[sel], species = Abundances$matrix[sel])

    if(max(RAC[[i]]$abundance)>max_abundance) max_abundance<-max(RAC[[i]]$abundance)
    if(max(RAC[[i]]$rank)>max_rank) max_rank<-max(RAC[[i]]$rank)
    
  }
  
  if(plot && type=="bar"){
    barplot(RAC[[i]]$abundance, log="y",ylab="Log Abundance", xlab="Rank", 
             main=title, names.arg = RAC[[i]]$rank)
  }
  if(plot && type=="line"){
    if(length(simulations) == 1){
      graphics::plot(RAC[[i]]$rank, RAC[[i]]$abundance, type="l",log="y",ylab="Log Abundance",
            xlab="Rank", main=title, lwd=2)
    }else{
      for(i in simulations){  
        if(i == simulations[1]){
          graphics::plot(RAC[[i]]$rank, RAC[[i]]$abundance, type="l", log="y", ylab="Log Abundance", 
                xlab="Rank", main=title, col=cols[match(i, simulations)],xlim=c(0, max_rank), ylim=c(1, max_abundance)) 
        }else{
          lines(RAC[[i]]$rank, RAC[[i]]$abundance, type="l", main=title, col=cols[match(i, simulations)])
        }
      }
    }
  }
  out <- .bindRows(RAC[simulations], id = .resultId(simu, simulations))
  if (plot) invisible(out) else out
}




