#' @title Rank Abundance Curve
#' @description Plots the rank abundance curve of a simulation result and returns the ranked abundances.
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}; only the species matrices (\code{specMat}) are used.
#' @param which.result Integer or integer vector, determines which results should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used. With several results, e.g. \code{c(18, 19, 20)}, or "all", these results are shown in one plot (see 'Details').
#' @param plot Logical, whether to plot the RAC (default TRUE). Before version 0.3.3, \code{plot} gave the type of plot; \code{plot = "line"} or \code{"bar"} still works with a deprecation warning.
#' @param type Type of plot, "line" (default) or "bar" (only for a single result).
#' @param title String, determining the title of the plot.
#' @details Each species is given a rank according to their abundance (highest = rank 1). Then the species' abundance is plotted in dependency of their rank. It can be used as an indicator for the amount of equally abundant species a community can support. \cr\cr If which.result = "all" or contains several results, these results are shown in one plot. The colors of the lines are plotted as a gradient from blue (first results) to red (end result).
#' @return A data frame with the columns \code{result} (the name of the result in \code{simu$Output}, e.g. "gen1000"), \code{generation}, \code{Rank}, \code{Abundance} and \code{Species}, sorted by ascending rank within each result; with several results, the rows of all results. Returned invisibly if \code{plot = TRUE}. In version 0.3.3, \code{result} was missing and \code{generation} was only added for several results.
#' @seealso \code{\link{sac}} for the species area curve.
#' @family plots
#' @example inst/examples/plotRAC-help.R
#' @export

rac <- function(simu, which.result = NULL, plot = TRUE, type = "line", title = "RAC"){
  if (is.character(plot)) { # rac(plot = "line") before version 0.3.3 (#212)
    if (!missing(type)) stop("Give the type of plot in 'type', not in 'plot'.", call. = FALSE)
    .warnOnce("rac plot", "rac(plot = \"", plot, "\") is deprecated; use rac(type = \"", plot, "\").")
    type <- plot
    plot <- TRUE
  }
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
    sel <- order(Abundances$Freq, decreasing=T)
    RAC[[i]] <- data.frame(Rank = seq(1,length(Abundances$Freq),1), 
                  Abundance = Abundances$Freq[sel], Species = Abundances$matrix[sel])

    if(max(RAC[[i]]$Abundance)>max_abundance) max_abundance<-max(RAC[[i]]$Abundance)
    if(max(RAC[[i]]$Rank)>max_rank) max_rank<-max(RAC[[i]]$Rank)
    
  }
  
  if(plot && type=="bar"){
    barplot(RAC[[i]]$Abundance, log="y",ylab="Log Abundance", xlab="Rank", 
             main=title, names.arg = RAC[[i]]$Rank)
  }
  if(plot && type=="line"){
    if(length(simulations) == 1){
      graphics::plot(RAC[[i]]$Rank, RAC[[i]]$Abundance, type="l",log="y",ylab="Log Abundance",
            xlab="Rank", main=title, lwd=2)
    }else{
      for(i in simulations){  
        if(i == simulations[1]){
          graphics::plot(RAC[[i]]$Rank, RAC[[i]]$Abundance, type="l", log="y", ylab="Log Abundance", 
                xlab="Rank", main=title, col=cols[match(i, simulations)],xlim=c(0, max_rank), ylim=c(1, max_abundance)) 
        }else{
          lines(RAC[[i]]$Rank, RAC[[i]]$Abundance, type="l", main=title, col=cols[match(i, simulations)])
        }
      }
    }
  }
  # columns result and generation first, also for one result (section 2 of #212)
  id <- data.frame(result = .resultNames(simu, simulations), generation = modelGenerations(simu$Model)[simulations])
  out <- .bindRows(RAC[simulations], id = id)
  if (plot) invisible(out) else out
}




