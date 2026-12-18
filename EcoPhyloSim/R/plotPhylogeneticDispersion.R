#' @title Plot Phylogenetic Dispersion of Several Scenarios
#' @description Plots the p-values of \code{\link{phylogeneticDispersion}} (or of the deprecated \code{\link{calculatePhylogeneticDispersion}}) for several simulations (scenarios) in a grid of panels, e.g. to compare combinations of dispersal, environmental filtering and density dependence.
#' @param pvalues a list with one data frame of \code{\link{phylogeneticDispersion}} per simulation, each with the rows of all plot sizes (e.g. combined with \code{rbind()}) and a single metric, in the order of \code{positions}; or the nested list of the deprecated \code{\link{calculatePhylogeneticDispersion}}: \code{pvalues[[t]][[n]]} is, for result \code{t} and simulation \code{n}, a list named by plot size with a vector of p-values (see \code{\link{pPD.pvalues}}).
#' @param positions List, determines where the plots should be placed and how they should be labeled. The list needs to have the entries x, y, xname, yname and zname (see \code{\link{pPD.positions}} for an example).
#' @param title String, determines the title of the plot
#' @param which.result integer, determines which result should be used. By default (NULL), the last result is used. For data frames, results are the generations in them, in increasing order.
#' @param xmax Float, determines the plot limit (max) of the x axis.
#' @param ymax Float, determines the plot limit (max) of the y axis.
#' @param xmin,ymin deprecated and ignored (they had no effect before either); they will be removed in version 0.4.
#' @param means Integer, determines the number of results which are used to average the results.
#' @details In every subplot the x-axis represents the size of the subplots used in the null models. Hence, it is recommended to compute the p-values for several plot sizes. \cr\cr The which.result argument here is used on the input list of p-values. Hence, which.result = 1 plots the first list slice of the input here. This is not necessarily the first time step of your parameter settings in \code{\link{runSimulationBatch}}.
#' @return No useful value; the function is called for the plot (invisibly, it returns graphical parameters).
#' @family plots
#' @family phylogeny
#' @example /inst/examples/plotPhylogeneticDispersion-help.R
#' @export
#' 
plotPhylogeneticDispersion <- function(pvalues, positions=NULL, title = "P-values", which.result = NULL, xmax = 5.5, ymax = 2.5, xmin = -0.2, ymin = 0.5, means=1){
  if (!missing(xmin) || !missing(ymin))
    .warnOnce("plotPhylogeneticDispersion.xmin", "plotPhylogeneticDispersion(): xmin and ymin are deprecated and ignored; they will be removed in version 0.4.")
  if (is.data.frame(pvalues)) stop("pvalues must be a list with one data frame per simulation, e.g. list(d) for a single one.", call. = FALSE)
  if (is.data.frame(pvalues[[1]])) pvalues <- .pvaluesFromFrames(pvalues) # data frames of phylogeneticDispersion()
  
  if(means > length(pvalues)){
    stop ("Error. Argument 'means' too large for dataset.")
  }
  
  if (is.null(positions)){
    stop("Error. No positions defined.")
  }  
  
  
  xcol <- length(positions$x)
  ycol <- length(positions$y)
  lengths = as.numeric(names(pvalues[[1]][[1]]))
  nlengths = length(lengths)
  lRange <- max(lengths) - min(lengths)
  
  MeanMatZ<-array(NA, dim=c(nlengths,length(pvalues[[1]]), means))
  MeanMatZLow<-array(NA, dim=c(nlengths,length(pvalues[[1]]), means))
  MeanMatZUp<-array(NA, dim=c(nlengths,length(pvalues[[1]]), means))
  
   for(m in 1:means){
     
  if(m == 1){
   if(is.null(which.result)){
     pvaluesT<-pvalues[[length(pvalues)]]
     } else{
       pvaluesT <- pvalues[[which.result]]
     }
     }
    
  if(m != 1){
    if(is.null(which.result)) {
      pvaluesT<-pvalues[[length(pvalues)-(m-1)]]
      } else{
        pvaluesT <- pvalues[[which.result-(m-1)]]
      }
      }
    
  z <- matrix(nrow = nlengths, ncol = length(pvaluesT), 
              dimnames = list(names(pvaluesT[[1]]), names(pvaluesT)))
  zCILOW <- z
  zCIUP <- z
  for (i in 1:length(pvaluesT)){
    z[,i] <- sapply(pvaluesT[[i]], median, na.rm = T)
    zCILOW[,i] <- sapply(pvaluesT[[i]], function(x)quantile(x,0.25, na.rm = T))   
    zCIUP[,i] <- sapply(pvaluesT[[i]], function(x)quantile(x,0.75, na.rm = T))
  }
  
  MeanMatZ[,,m]<-z
  MeanMatZLow[,,m]<-zCILOW
  MeanMatZUp[,,m]<-zCIUP
   }
  
  for(i in 1:nlengths){
    for(k in 1:length(pvaluesT)){
      z[i,k]<-mean(MeanMatZ[i,k,], na.rm = TRUE)
      zCILOW[i,k]<-mean(MeanMatZLow[i,k,], na.rm = TRUE)
      zCIUP[i,k]<-mean(MeanMatZUp[i,k,], na.rm = TRUE)
    }
  }
  
  ColPalet <- colorRampPalette(c("turquoise4", "white", "palevioletred"))
  Cols <- ColPalet(100)
  oldpar<-par()
  
  par(mar=c(0, 3, 0, 0), xpd=TRUE)
  plot(0, type = "n", xlab = "", ylab = "", axes = FALSE, asp = 1,
       xlim = c(0, xmax), ylim = c(0.5, ymax), xaxs = "i", yaxs = "i")
  text(x = median(positions$x/2), y = 1.5*ycol/2 ,  labels= title, cex=1.3)
  
  for(i in 1:length(positions$y)){
    for(j in 1:length(positions$x)){
      
      x <- positions$x[j] / 2
      fitn = positions$zname[j]
      
      disp = positions$yname[i]
      y <- positions$y[i] / 2
      
      k <- length(positions$x)*(i-1) + j
      
      mpv <- mean(z[,k], na.rm = TRUE)
      rect(x - 0.15, y - 0.15, x + 0.15, y + 0.15, col = if (is.nan(mpv)) "grey" else Cols[min(floor(mpv * 100) + 1, 100)], # fixes #195 (no colour for NA or p = 1)
           border = "darkgrey", lwd = 2)
      
      xval <- (lengths - min(lengths)) / lRange *0.3 -0.15
      yval <- z[,k] * 0.3 - 0.15
      yUP <- zCIUP[,k] * 0.3 - 0.15 
      yLOW <- zCILOW[,k] * 0.3 - 0.15
      
      polygon(c(x+xval, rev(x+xval)), c(y+yUP, rev(y+yLOW)), col = "#99999940", border = NA)
      lines(x+xval, y+yval)
      lines(c(x-0.15,x-0.13) , c(y , y ))
      lines(c(x+0.13,x+0.15) , c(y , y ))
    }
  }
  
  text(x = -0.26*min(positions$x), y = positions$y/2, labels = positions$yname , pos = 4) 
  text(x = positions$x/2, y = 1.2*ycol/2, labels =  positions$zname ) 
  text(x = positions$x/2, y = 0,  labels= positions$xname)
  
  barx <- max(positions$x)/2+ min(positions$x)/2
  bary <- mean(positions$y)/2
  barl <- 0.3
  
  # vertical color bar, sized as by fields::colorbar.plot() (#167)
  usr <- par("usr")
  pin <- par("pin")
  dx <- 0.04 * (usr[2] - usr[1])
  ys <- bary + barl * pin[1] * (usr[4] - usr[3]) / pin[2] * seq(-0.5, 0.5, length.out = length(Cols) + 1)
  rect(barx - dx/2, ys[-length(ys)], barx + dx/2, ys[-1], col = Cols, border = NA)
  text(x = barx+0.1 , y = bary + 1.8* barl, labels = "overdispersed" , pos = 4) 
  text(x = barx+0.1 , y = bary, labels = "neutral" , pos = 4) 
  text(x = barx+0.1 , y = bary - 1.8* barl, labels = "underdispersed \n(clustered)", pos = 4) 

  par(mar=oldpar$mar, xpd=oldpar$xpd)
}

# the data frames of phylogeneticDispersion(), one per simulation, as the nested list of
# calculatePhylogeneticDispersion(): out[[t]][[n]][[size]] for generation t and simulation n
.pvaluesFromFrames <- function(frames) {
  if (!all(vapply(frames, function(d) is.data.frame(d) && all(c("generation", "plotSize", "p") %in% names(d)), logical(1))))
    stop("pvalues must be a list of data frames of phylogeneticDispersion(), one per simulation.", call. = FALSE)
  if (any(vapply(frames, function(d) length(unique(d$metric)) > 1, logical(1))))
    stop("The data frames contain several metrics; select one, e.g. with subset(d, metric == \"mpd\").", call. = FALSE)
  gens <- sort(unique(unlist(lapply(frames, `[[`, "generation"))))
  sizes <- sort(unique(unlist(lapply(frames, `[[`, "plotSize"))))
  lapply(gens, function(g) lapply(frames, function(d) {
    d <- d[d$generation == g, ]
    if (!nrow(d)) stop("All simulations need the same generations.", call. = FALSE)
    if (!setequal(unique(d$plotSize), sizes))
      stop("All simulations need the same plot sizes at each generation.", call. = FALSE)
    split(d$p, factor(d$plotSize, levels = sizes))
  }))
}


