# Checks a parameter list as created by createCompletePar(). Called by
# createCompletePar() and runSimulation(), so that lists changed by hand are
# also checked before they reach the C++ code (#118).
checkPar <- function(par) {
  # parameter lists created before negative and positive density dependence were separated,
  # before runs was renamed to generations (#92), before #220 or before airmat was renamed (#111)
  for (old in names(renamedParams)) {
    new <- renamedParams[[old]]
    if (is.null(par[[new]])) par[[new]] <- par[[old]]
    else if (!is.null(par[[old]])) warning("'", old, "' is ignored, as '", new, "' is also given.", call. = FALSE)
    par[[old]] <- NULL
  }
  par$soilmatR <- NULL # never used, removed in version 0.3.3 (#111)
  defaults <- formals(createCompletePar)[c("negativeDDKernel", "negativeDDWidth", "negativeDDResponse", "positiveDD",
                                           "positiveDDCut", "positiveDDKernel", "positiveDDWidth", "traitSpeciationJump",
                                           "traitEvolution", "traitPull")]
  for (n in names(defaults)) if (is.null(par[[n]])) par[[n]] <- defaults[[n]]
  coll <- checkmate::makeAssertCollection()
  checkmate::assert_count(par[["x"]], positive = TRUE, .var.name = "x", add = coll)
  checkmate::assert_count(par[["y"]], positive = TRUE, .var.name = "y", add = coll)
  checkmate::assert_integerish(par[["generations"]], lower = 0, any.missing = FALSE, min.len = 1,
                               sorted = TRUE, .var.name = "generations", add = coll)
  d <- par[["dispersal"]]
  if (!(identical(d, "global") || (checkmate::test_number(d, finite = TRUE) && (d == 0 || d >= 0.5)))) {
    coll$push("Variable 'dispersal': Must be 'global', 0 or a number >= 0.5.")
  }
  checkmate::assert_number(par[["specRate"]], lower = 0, finite = TRUE, .var.name = "specRate", add = coll)
  checkmate::assert_number(par[["negativeDD"]], lower = 0, upper = 1, .var.name = "negativeDD", add = coll)
  checkmate::assert_number(par[["positiveDD"]], lower = 0, upper = 1, .var.name = "positiveDD", add = coll)
  checkmate::assert_number(par[["environment"]], lower = 0, upper = 1, .var.name = "environment", add = coll)
  checkmate::assert_number(par[["nicheWidth"]], lower = .Machine$double.eps, finite = TRUE,
                           .var.name = "nicheWidth", add = coll) # > 0
  checkmate::assert_subset(par[["fitnessActsOn"]], c("mortality", "reproduction", "recruitment", "both"),
                           empty.ok = FALSE, .var.name = "fitnessActsOn", add = coll)
  for (dd in c("negativeDD", "positiveDD")) {
    checkmate::assert_choice(par[[paste0(dd, "Kernel")]], c("absolute", "gaussian", "species"),
                             .var.name = paste0(dd, "Kernel"), add = coll)
    checkmate::assert_number(par[[paste0(dd, "Width")]], lower = .Machine$double.eps, finite = TRUE,
                             .var.name = paste0(dd, "Width"), add = coll) # > 0
    checkmate::assert_int(par[[paste0(dd, "Cut")]], lower = 1, .var.name = paste0(dd, "Cut"), add = coll)
  }
  r <- par[["negativeDDResponse"]]
  if (!(identical(r, "linear") || is.function(r) ||
        (is.null(dim(r)) && checkmate::test_numeric(r, lower = 0, upper = 1, any.missing = FALSE, min.len = 2)))) {
    coll$push("Variable 'negativeDDResponse': Must be 'linear', a function or at least 2 values between 0 and 1.")
  }
  checkmate::assert_int(par[["fitnessBaseMortalityRatio"]], lower = 1,
                        .var.name = "fitnessBaseMortalityRatio", add = coll)
  checkmate::assert_int(par[["seed"]], .var.name = "seed", add = coll)
  checkmate::assert_choice(par[["fission"]], 0:2, .var.name = "fission", add = coll)
  checkmate::assert_count(par[["protracted"]], .var.name = "protracted", add = coll)
  b <- par[["burnIn"]]
  if (identical(b, "NULL")) { b <- NULL; par["burnIn"] <- list(NULL) } # parameter lists stored by runPhylosimAnalysis()
  if (is.list(b)) b <- par[["burnIn"]] <- Filter(Negate(is.null), b) # NULL means the target value
  if (is.list(b) && !is.null(b$runs) && is.null(b$generations)) {
    .warnOnce("burnIn$runs", "'burnIn$runs' is deprecated; use 'burnIn$generations' instead.")
    names(b)[names(b) == "runs"] <- "generations"
    par[["burnIn"]] <- b
  }
  burnInPars <- c("traitSpeciationJump", "traitEvolution", "traitPull")
  checkmate::assert_list(b, null.ok = TRUE, .var.name = "burnIn", add = coll)
  if (is.list(b)) {
    checkmate::assert_names(names(b), "unique", subset.of = c("generations", burnInPars),
                            .var.name = "names(burnIn)", add = coll)
    checkmate::assert_count(b[["generations"]], positive = TRUE, .var.name = "burnIn$generations", add = coll)
  }
  # target values and burn-in values of the trait parameters
  traitPars <- par[burnInPars]
  if (is.list(b)) for (n in intersect(names(b), burnInPars)) traitPars[[paste0("burnIn$", n)]] <- b[[n]]
  for (n in names(traitPars)) {
    v <- traitPars[[n]]
    if (!checkmate::test_numeric(v, lower = 0, upper = 1, any.missing = FALSE) ||
        !length(v) %in% c(1, 3) || !is.null(names(v))) { # names would be ignored (order counts)
      coll$push(paste0("Variable '", n, "': Must be 1 or 3 unnamed values between 0 and 1."))
    }
  }
  checkmate::assert_number(par[["redQueen"]], lower = 0, finite = TRUE, .var.name = "redQueen", add = coll)
  checkmate::assert_number(par[["redQueenStrength"]], lower = 0, finite = TRUE,
                           .var.name = "redQueenStrength", add = coll)
  checkmate::assert_numeric(par[["envLayers"]], lower = 0, upper = 1, any.missing = FALSE, min.len = 1,
                            .var.name = "envLayers", add = coll)
  checkmate::assert_string(par[["scenario"]], null.ok = TRUE, .var.name = "scenario", add = coll)
  if (!checkmate::test_flag(par[["calculateSummaries"]]) &&
      !checkmate::test_choice(par[["calculateSummaries"]], c("descriptive", "legacy"))) {
    coll$push("Variable 'calculateSummaries': Must be TRUE, FALSE, \"descriptive\" or \"legacy\".")
  }
  checkmate::assert_flag(par[["convertToBinaryTree"]], .var.name = "convertToBinaryTree", add = coll)
  checkmate::assert_flag(par[["prunePhylogeny"]], .var.name = "prunePhylogeny", add = coll)
  checkmate::reportAssertions(coll)
  if (!is.null(b)) {
    if (length(b) == 1) message("burnIn changes no parameter, so it has no effect.")
    else if (b[["generations"]] >= max(par[["generations"]])) message("burnIn$generations >= max(generations), so the target values ",
                                                              "are never used.")
  }

  # Conditions that connect several parameters
  x <- par[["x"]]; y <- par[["y"]]
  if (x * y < 2) stop("The grid must have at least 2 cells (x * y >= 2).", call. = FALSE)
  if (!length(par[["envLayers"]]) %in% c(1, x * y)) {
    stop("envLayers must be a single value or have x * y = ", x * y, " values, not ",
         length(par[["envLayers"]]), ".", call. = FALSE)
  }
  if (par[["specRate"]] > x * y) {
    stop("specRate = ", par[["specRate"]], " must not exceed x * y = ", x * y, ".", call. = FALSE)
  }
  # fixes #152 (wider kernels wrap around the torus and count cells repeatedly)
  local <- is.numeric(par[["dispersal"]]) && par[["dispersal"]] > 0
  if (local && 2 * floor(2 * par[["dispersal"]] + 1e-9) + 1 > min(x, y)) {
    stop("dispersal = ", par[["dispersal"]], " is too large for a grid of ", x, " x ", y,
         ": 2 * floor(2 * dispersal) + 1 must not exceed min(x, y) (rounding errors below 1e-9 are ignored).", call. = FALSE)
  }
  for (dd in c("negativeDD", "positiveDD")) {
    cut <- par[[paste0(dd, "Cut")]]
    maxCut <- if (par[[dd]] > 0) (min(x, y) - 1) %/% 2 else min(x, y)
    if (cut > maxCut) {
      stop(dd, "Cut = ", cut, " is too large for a grid of ", x, " x ", y, ": ", dd,
           "Cut must not exceed min(x, y), and 2 * ", dd, "Cut + 1 must not exceed min(x, y) if ", dd,
           " > 0.", call. = FALSE)
    }
  }
  # fixes #98 (reproduction fitness is not implemented in the non-neutral global model)
  actsOn <- fitnessStages(par[["fitnessActsOn"]])
  if (!local && "reproduction" %in% actsOn &&
      (par[["environment"]] > 0 || par[["negativeDD"]] > 0 || par[["positiveDD"]] > 0 ||
       par[["redQueen"]] != 0 || par[["redQueenStrength"]] != 0)) {
    stop("Fitness acting on reproduction is not implemented for global dispersal ",
         "with environment, negativeDD, positiveDD, redQueen or redQueenStrength > 0. ",
         "Use local dispersal (dispersal >= 0.5) or fitnessActsOn = 'mortality' or 'recruitment'.", call. = FALSE)
  }
  # Red Queen changes the fitness on mortality or reproduction only, not of recruits
  if (identical(actsOn, "recruitment") && (par[["redQueen"]] != 0 || par[["redQueenStrength"]] != 0)) {
    stop("redQueen and redQueenStrength have no effect with fitnessActsOn = 'recruitment'; ",
         "add 'mortality' or 'reproduction' to fitnessActsOn.", call. = FALSE)
  }
  # a function is stored as its values, so that the parameters also run in other R sessions
  if (is.function(par[["negativeDDResponse"]])) {
    k <- nrow(getCircularOffsets(par[["negativeDDCut"]]))
    par[["negativeDDResponse"]] <- densityResponseTable(par[["negativeDDResponse"]],
                                                        if (par[["negativeDDKernel"]] == "species") k + 1 else 1001)
  }
  if (is.numeric(par[["negativeDDResponse"]])) {
    if (any(diff(par[["negativeDDResponse"]]) > 1e-12)) {
      message("negativeDDResponse increases with the similarity to the neighbors, i.e. similar neighbors ",
              "increase fitness (use positiveDD for positive density dependence).")
    }
    if (par[["negativeDD"]] == 0) message("negativeDDResponse has no effect, because negativeDD = 0.")
  }
  # Valid, but probably not intended
  w <- par[["nicheWidth"]]
  if (par[["environment"]] > 0 && (w < 0.003 || w > 3)) {
    message("nicheWidth = ", w, " is outside [0.003, 3], so environmental filtering is very weak.")
  }
  for (dd in c("negativeDD", "positiveDD")) {
    width <- par[[paste0(dd, "Width")]]
    if (par[[dd]] > 0 && par[[paste0(dd, "Kernel")]] == "gaussian") {
      if (width > 1) message(dd, "Width = ", width, " is larger than the range of the competition trait [0, 1], ",
                             "so all neighbors count as similar.")
      # approximate standard deviation of the competition trait within species (#220)
      w <- rep_len(par[["traitEvolution"]], 3)[2]
      a <- rep_len(par[["traitPull"]], 3)[2]
      # no message without pull (no stable spread); at most the SD of a uniform trait in [0, 1]
      sdWithin <- if (a > 0) min(w / sqrt(3 * a * (2 - a)), 1 / sqrt(12)) else 0
      if (width < sdWithin / 10) message(dd, "Width = ", width, " is far below the trait differences within species ",
                                         "(about ", signif(sdWithin, 2), "), so almost no neighbor counts as similar.")
    }
  }
  same <- function(s) par[[paste0("negativeDD", s)]] == par[[paste0("positiveDD", s)]]
  if (par[["negativeDD"]] > 0 && par[["positiveDD"]] > 0 && same("Kernel") && same("Cut") &&
      (par[["negativeDDKernel"]] != "gaussian" || same("Width"))) {
    message("negativeDD and positiveDD use the same neighbors and kernel, so they partly offset each other; ",
            "use different kernels, widths or cutoffs to separate them.")
  }
  invisible(par)
}

# Old and new names of renamed parameters
renamedParams <- c(density = "negativeDD", densityCut = "negativeDDCut", runs = "generations",
                   speciationTraitJump = "traitSpeciationJump", airmatR = "envLayers")

# Recorded generations of a simulation; objects created before #92 have runs instead
modelGenerations <- function(model) if (is.null(model$generations)) model$runs else model$generations

# Value of a renamed argument: the old one, with a deprecation warning (once per function), if it was given
renamedArg <- function(new, old, newMissing, oldMissing, newName, oldName, fun = sys.call(-1)[[1]]) {
  if (oldMissing) return(new)
  if (!newMissing) stop("Give only '", newName, "', not also the deprecated '", oldName, "'.", call. = FALSE)
  if (is.call(fun) && identical(fun[[1]], as.name("::"))) fun <- fun[[3]]
  fun <- if ((is.name(fun) || is.character(fun)) && !identical(fun, as.name("FUN"))) # not via do.call() or lapply()
    paste0(" of ", as.character(fun), "()") else ""
  .warnOnce(paste0(oldName, fun), "Argument '", oldName, "'", fun, " is deprecated; use '", newName, "' instead.")
  old
}

# Deprecated argument names of createCompletePar() and their new names (#212)
deprecatedArgs <- c(density = "negativeDD", densityCut = "negativeDDCut", runs = "generations", airmat = "envLayers")

# Parameter list with deprecated argument names of createCompletePar() renamed, with their warnings (#144, #212)
renameDeprecated <- function(params, fun = "runPhylosimAnalysis") {
  params <- as.list(params) # also named vectors, as allowed by prepareForAnalysis()
  for (old in intersect(names(params), names(deprecatedArgs))) {
    new <- deprecatedArgs[[old]]
    params[[new]] <- renamedArg(params[[new]], params[[old]], is.null(params[[new]]), FALSE, new, old, fun)
    params[[old]] <- NULL
  }
  params
}

# fitnessActsOn as a set of stages; "both" means mortality and reproduction
fitnessStages <- function(fitnessActsOn) {
  unique(unlist(lapply(fitnessActsOn, function(f) if (f == "both") c("mortality", "reproduction") else f)))
}

# Values of a user-defined negativeDDResponse at n equally spaced similarities in [0, 1]
densityResponseTable <- function(f, n) {
  tab <- vapply(seq(0, 1, length.out = n), function(S) as.numeric(f(S))[1], numeric(1))
  if (anyNA(tab) || any(tab < 0 | tab > 1)) {
    stop("negativeDDResponse must return values between 0 and 1 for similarities between 0 and 1.", call. = FALSE)
  }
  tab
}
