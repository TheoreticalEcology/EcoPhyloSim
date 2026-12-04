#' @title Rank Abundance Curve
#' @description Plots the Rank Abundance Curve for a given community. 
#' @param simu Simulation output of the class "EcoPhyloSim", usually consisting of several lists. Needs at least the spatial distribution of the species stored in a matrix ($specMat)
#' @param which.result Integer or integer vector, determines which results should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default (NULL), the last result is used. With several results, e.g. \code{c(18, 19, 20)}, or "all", these results are shown in one plot (see 'Details').
#' @param plot Logical, whether to plot the RAC (default TRUE). Before version 0.3.3, \code{plot} gave the type of plot; \code{plot = "line"} or \code{"bar"} still works with a deprecation warning.
#' @param type Type of plot, "line" (default) or "bar" (only for a single result).
#' @param title String, determining the title of the plot.
#' @details Each species is given a rank according to their abundance (highest = rank 1). Then the species' abundance is plotted in dependency of their rank. It can be used as an indicator for the amount of equally abundant species a community can support. \cr\cr If which.result = "all" or contains several results, these results are shown in one plot. The colors of the lines are plotted as a gradient from blue (first results) to red (end result).
#' @return A data frame containing the ranked abundances, sorted by ascending rank; with several results, the rows of all results with a column \code{generation}. Returned invisibly if \code{plot = TRUE}.
#' @example inst/examples/plotRAC-help.R
#' @export

rac <- function(simu, which.result = NULL, plot = TRUE, type = "line", title = "RAC"){
  if (is.character(plot)) { # rac(plot = "line") before version 0.3.3 (#212)
    if (!missing(type)) stop("Give the type of plot in 'type', not in 'plot'.", call. = FALSE)
    warning("rac(plot = \"", plot, "\") is deprecated; use rac(type = \"", plot, "\").", call. = FALSE)
    type <- plot
    plot <- TRUE
  }
  checkmate::assert_flag(plot)
  checkmate::assert_choice(type, c("line", "bar"))
  
  if(is.null(which.result)) which.result = length(simu$Output) 
  
  if(is.null(which.result) == FALSE){
    if(identical(which.result, "all")){
      if(plot && type=="bar")stop("type = 'bar' is not possible for which.result = 'all'")
      simulations <- c(1:length(simu$Output))
    }else{
      if(plot && type=="bar" && length(which.result) > 1) stop("type = 'bar' is only possible for a single result")
      simulations<-which.result
    } 
  }
  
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
  if (length(simulations) == 1) out <- RAC[[simulations]]
  else out <- do.call(rbind, lapply(simulations, function(i) cbind(generation = modelGenerations(simu$Model)[i], RAC[[i]])))
  if (plot) invisible(out) else out
}




