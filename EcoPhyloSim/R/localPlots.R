#' @title Sample Local Plots from a Simulation
#' @description Draws square subplots at random positions in the grid of a simulation result (the metacommunity), as in a field survey, and returns their species, environment and competition traits. Subplots that extend over the edge of the grid continue on the opposite side (torus).
#' @param simu A simulation, an object of class \code{\link[=EcoPhyloSim-class]{EcoPhyloSim}}. It needs the species matrix (\code{specMat}).
#' @param which.result Integer, determines which result should be used. This argument is only useful if your 'generations' argument in \code{\link{createCompletePar}} contains more than one element. By default, the last result is used.
#' @param plotSize Integer or integer vector, edge length(s) of the subplots in grid cells (not their area). Must not exceed the shorter side of the grid.
#' @param nPlots Integer, number of subplots for each element of \code{plotSize}.
#' @param community Logical, determining whether to generate a community table or not. default is FALSE
#' @param plot Logical, determining whether the results should be shown graphically. Default is FALSE.
#' @param nested Logical, determining whether the subplots should be nested (see Details).
#' @param size,n Deprecated names of \code{plotSize} and \code{nPlots}.
#' @return A list with the species matrices of the subplots (subPlots), the corresponding environment (envPlots) and competition trait (compPlots) matrices, the subplot centers (positions) and, if community = TRUE, a community table (communityTable) with plots in rows and species in columns. Returned invisibly if \code{plot = TRUE}.
#' @details If nested == TRUE, the subplots of all sizes in a group start at the same random cell, so that smaller subplots lie within larger ones. If your 'plotSize' argument has the length 5 and your 'nPlots' argument is 2, you get ten subplots: the first five form one group of nested plots and the last five the second group. \cr\cr The positions are drawn with R's random number generator; use \code{set.seed()} for reproducible results.
#' @family plots
#' @family species and traits
#' @example inst/examples/localPlots-help.R
#' @export
localPlots <- function(simu, which.result=NULL, plotSize, nPlots, community = FALSE, plot = FALSE, nested = FALSE, size, n){
  size <- renamedArg(plotSize, size, missing(plotSize), missing(size), "plotSize", "size")
  n <- renamedArg(nPlots, n, missing(nPlots), missing(n), "nPlots", "n")
  checkmate::assert_count(n, positive = TRUE, .var.name = "nPlots")
  if(community == T && length(size) != 1) stop("Community table only possible for same plot sizes")
  
  which.result <- .whichResult(simu, which.result)
  simu <- simu$Output[[which.result]]
  
  
  matrix <- simu$specMat
  checkmate::assert_integerish(size, lower = 1, upper = min(dim(matrix)), any.missing = FALSE, min.len = 1, .var.name = "plotSize")
  env <- simu$envMat
  comp <- simu$compMat
  
  if(plot == T) plotmat <-matrix(0, nrow(matrix), ncol(matrix))
  
  
  subPlots <- list()
  envPlots <- list()
  compPlots <- list()
  positions <- list()
  count <-0

  for(i in 1:n)
  {           
    if(nested == TRUE){
      x = sample(x=1:length(matrix[1,]),size=1)
      y = sample(x=1:length(matrix[,1]),size=1)
    }
    
    for(k in 1:length(size)){
      count <- count + 1
      edge <- size[k] 
      
      if(nested == FALSE){
        x = sample(x=1:length(matrix[1,]),size=1)
        y = sample(x=1:length(matrix[,1]),size=1)      
      }
      
      # Check for boundary issues and implemant warped bounaries if necessary
      if(x+(edge-1) > length(matrix[1,]) && y+(edge-1) <= length(matrix[,1])){
        rsel = c(seq(x,length(matrix[1,])), seq(1,(edge-length(seq(x,length(matrix[1,]))))))
        csel = seq(y,y+(edge-1))
      }
      else if(x+(edge-1) <= length(matrix[1,]) && y+(edge-1) > length(matrix[,1])){
        rsel = seq(x,x+(edge-1)) 
        csel = c(seq(y,length(matrix[,1])),seq(1,(edge-length(seq(y,length(matrix[,1]))))))
      }
      else if(x+(edge-1) > length(matrix[1,]) && y+(edge-1) > length(matrix[,1])){
        rsel = c(seq(x,length(matrix[1,])), seq(1,(edge-length(seq(x,length(matrix[1,]))))))
        csel = c(seq(y,length(matrix[,1])), seq(1,(edge-length(seq(y,length(matrix[,1]))))))
      }
      else{
        rsel = seq(x,x+(edge-1))
        csel = seq(y,y+(edge-1))
      }
      
      
      # rsel indexes columns (x), csel rows (y) of specMat; fixes #151 (non-square grids)
      subPlots[[count]]  <- matrix[csel, rsel]
      envPlots[[count]] <- env[csel, rsel]
      compPlots[[count]] <- comp[csel, rsel]
      
      # TODO: Is this the correct way to calculate the center of a rectangle in a matrix?
      position <- c(rsel[1] + size[k] / 2 - 0.5, csel[1] + size[k] / 2 - 0.5)
      positions[[count]] <- c(wrap_coordinates(position[1], limit=length(matrix[1,])),
                              wrap_coordinates(position[2], limit=length(matrix[,1])))
      
      
      if(plot == T){
        plotmat[csel, rsel] <- 1
        
      }
    }
  }
  
  
  if(community == T)
  {
    plotID <- rep(seq_along(subPlots), times = lengths(subPlots))
    communityTable <- as.data.frame.matrix(table(
      factor(plotID, levels = seq_along(subPlots), labels = paste0("plot", seq_along(subPlots))),
      factor(unlist(subPlots))))
    names(communityTable) <- paste0("s", names(communityTable))
  }
  
  if(plot == T){
    oldpar <- par(mar=c(1,1,1,1))
    on.exit(par(oldpar), add = TRUE)
    .imageGrid(matrix, yaxt='n', xaxt='n', bty="n")
    .imageGrid(plotmat, col=c(rgb(0,0,0,0),rgb(0,0,1,0.7)), add=T)
  } 
  
  out <- if (community) list(subPlots=subPlots, communityTable=communityTable, envPlots=envPlots, compPlots=compPlots, positions=positions)
  else list(subPlots=subPlots, envPlots=envPlots, compPlots=compPlots, positions=positions)
  if (plot) invisible(out) else out
  
}

wrap_coordinates <- function(x, limit) if (x > limit) x - limit else if (x <= 0) limit + x else x
