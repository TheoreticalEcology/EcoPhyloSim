/*
 * Author: Betim Musa 
 * This is the main interface between the phylogeny simulation (written in C++) and R.
 */


#include <Rcpp.h>

#include <iostream>
#include <fstream>
#include <string>
#include <cstring>
#include <algorithm>
#include <cmath>
#include <numeric>
#include "./RandomGen.h"
#include "Individual.h"
#include "Grid.h"
#include "PhylSimModel.h"
#include "Species.h"
#include "debug.h"

using namespace Rcpp;

//' Core phylosim model
//'
//' Low-level engine that runs the actual PhyloSim simulation. This function is called
//' internally by \code{\link{runSimulation}} and is not normally called directly by the
//' user -- most parameters correspond directly to the (user-facing) arguments of
//' \code{\link{createCompletePar}}, but several categorical/continuous parameters there
//' are split here into separate on/off switches and strength values (see the parameter descriptions below).
//' It draws from R's random number generator, so set the seed with \code{set.seed()} before the call.
//'
//' @param x Integer, dimension of the model landscape in x-direction.
//' @param y Integer, dimension of the model landscape in y-direction.
//' @param dispersal Integer, dispersal type: 1 = global dispersal (offspring may colonize
//'   any cell in the lattice with equal probability), 3 = local dispersal with an exponential
//'   kernel whose characteristic distance is \code{dispersalCutoff / 2}. Other values give an error.
//'   \code{\link{runSimulation}} uses 1 for \code{dispersal = "global"} or 0, and 3 otherwise.
//' @param runs Integer vector, the generation(s) at which the simulation state is saved;
//'   values must be >= 0 and must not decrease.
//'   The simulation runs until \code{max(runs)}; if \code{runs} has more than one element,
//'   intermediate states are saved at each value as well.
//' @param specRate Numeric, speciation rate: mean number of speciation events per generation
//'   (the realized number is drawn from a Poisson distribution); must not exceed \code{x * y}.
//' @param dens Logical, whether negative density dependence is active. If \code{FALSE}, it is
//'   disabled (together with \code{env = FALSE} and \code{positiveStrength = 0} this yields the
//'   neutral model). Its strength is set by \code{compStrength}.
//' @param env Logical, whether environmental filtering is active. If \code{FALSE},
//'   environmental filtering is disabled (together with \code{dens = FALSE} and
//'   \code{positiveStrength = 0} this yields the neutral model). The strength of environmental filtering is set by \code{envStrength}.
//' @param neutral Logical, whether the neutral model is used: if TRUE (and \code{redQueen}
//'   and \code{redQueenStrength} are 0), each death is replaced by the offspring of a random
//'   parent without fitness differences. Only used for global dispersal (\code{dispersal = 1}).
//'   \code{\link{runSimulation}} sets it to TRUE when negative and positive density dependence and
//'   environment are all 0.
//'   The neutral trait is computed in every case.
//' @param mort Logical, whether fitness differences among individuals are expressed via
//'   differential mortality. TRUE if \code{fitnessActsOn} includes \code{"mortality"} (also via
//'   \code{"both"}) in \code{\link{createCompletePar}}.
//' @param mortStrength Integer, the fitness-based mortality ratio (must be >= 1); the
//'   higher the value, the stronger fitness differences translate into mortality
//'   differences. Corresponds to \code{fitnessBaseMortalityRatio} in
//'   \code{\link{createCompletePar}}.
//' @param repro Logical, whether fitness differences among individuals are expressed via
//'   differential reproductive output. TRUE if \code{fitnessActsOn} includes \code{"reproduction"}
//'   (also via \code{"both"}) in \code{\link{createCompletePar}}.
//' @param dispersalCutoff Numeric, cutoff distance for the local dispersal kernel (ignored
//'   if \code{dispersal = 1}); individuals only disperse within this distance. The
//'   characteristic distance of the kernel is half of this value (\code{\link{runSimulation}}
//'   sets it to twice the \code{dispersal} argument of \code{\link{createCompletePar}}).
//'   With \code{dispersal = 3}, it must be at least 1, and \code{2 * floor(dispersalCutoff) + 1}
//'   must not exceed \code{min(x, y)}.
//' @param densityCutoff Integer, defines the effective spatial range of the competition /
//'   density-dependence calculation (ignored if \code{dens = FALSE}). Corresponds to
//'   \code{negativeDDCut} in \code{\link{createCompletePar}}. It must be between 1 and \code{min(x, y)}, and
//'   \code{2 * densityCutoff + 1} must not exceed \code{min(x, y)} if \code{dens = TRUE}.
//' @param envStrength Numeric between 0 and 1, strength of the environmental filtering
//'   effect (ignored if \code{env = FALSE}); the higher the value, the stronger the
//'   influence of the environment on individual fitness. Corresponds to \code{environment}
//'   in \code{\link{createCompletePar}}.
//' @param compStrength Numeric between 0 and 1, strength of the negative density-dependence /
//'   competition effect (ignored if \code{dens = FALSE}); the higher the value, the
//'   stronger the influence of negative density dependence on individual fitness. Corresponds
//'   to \code{negativeDD} in \code{\link{createCompletePar}}.
//' @param fission Integer, which fission (speciation) type to use: 0 = none (default),
//'   1 = every second individual of a species becomes part of a new species, 2 = the
//'   species is geographically split into two halves, one of which becomes a new species
//'   (see \code{\link{createCompletePar}}).
//' @param redQueen Numeric, strength of the fitness decline of an aging species.
//' @param redQueenStrength Numeric, strength of the Red Queen effect; values > 0 give a
//'   newly formed species a fitness boost due to its novelty, which vanishes over time.
//' @param protracted Integer, number of generations a new species stays 'incipient' before
//'   turning into a 'good' species (protracted speciation). Default is 0 (point speciation).
//' @param airmatR Numeric vector, the environmental values of the grid, flattened
//'   column-major (length x*y), scaled between 0 and 1, or a single value for the default
//'   gradient. Corresponds to \code{airmat} in
//'   \code{\link{createCompletePar}}.
//' @param soilmatR Numeric vector, a second, optional environmental grid, flattened
//'   column-major (length x * y if \code{airmatR} has this length, or a single value),
//'   analogous to \code{airmatR}. Stored internally per grid
//'   cell but not currently read by any fitness or dispersal calculation, so it has no
//'   effect on simulation output. Retained for potential future use; not currently
//'   exposed as a separate argument in \code{createCompletePar}.
//' @param prunePhylogeny Logical, whether extinct lineages without living descendants are removed from the
//'   phylogeny during the run, which keeps the tree and memory use small; the result contains only the
//'   extant species as tips. If FALSE, the full phylogeny with all species (extinct species as tips) is
//'   returned; its size grows with the run length. See \code{\link{runSimulation}} for the time scale.
//' @param nicheWidth Numeric, standard deviation of the Gaussian environmental niche
//'   (see \code{\link{createCompletePar}}).
//' @param recruit Logical, whether fitness acts on recruitment: the parent of a new individual is
//'   chosen with a probability proportional to its dispersal weight times the fitness of its
//'   offspring in the free cell. Corresponds to \code{"recruitment"} in \code{fitnessActsOn} of
//'   \code{\link{createCompletePar}}.
//' @param densityKernel Integer, how similar neighbors are measured for negative density dependence:
//'   1 = absolute difference of the competition trait, 2 = Gaussian kernel of the difference,
//'   3 = species identity. Corresponds to \code{negativeDDKernel} in \code{\link{createCompletePar}}.
//' @param densityWidth Numeric > 0, width of the Gaussian kernel for negative density dependence (only used if \code{densityKernel = 2}).
//' @param densityTable Experimental. Numeric vector with values between 0 and 1: the term of negative density dependence as a function
//'   of the similarity to the neighbors, on an equally spaced grid from 0 to 1. An empty vector gives
//'   the linear term \code{1 - compStrength * S}. It is \code{negativeDDResponse} of
//'   \code{\link{createCompletePar}}, where a function is stored as such values.
//' @param positiveStrength Experimental. Numeric between 0 and 1, strength of positive density dependence
//'   (\code{positiveDD} in \code{\link{createCompletePar}}); 0 switches it off.
//' @param positiveCutoff Integer >= 1, radius of the neighborhood for positive density dependence;
//'   \code{2 * positiveCutoff + 1} must not exceed \code{min(x, y)} if \code{positiveStrength > 0}.
//' @param positiveKernel Integer, similarity measure for positive density dependence, coded as \code{densityKernel}.
//' @param positiveWidth Numeric > 0, width of the Gaussian kernel for positive density dependence.
//' @param traitSpeciationJump,traitEvolution,traitPull Numeric vectors of length 3 (environment, competition,
//'   neutral trait) with values between 0 and 1: half-widths of the uniform trait jump of a new species (0 = no
//'   jump), half-widths of the uniform trait change at birth and weights of the pull to the species mean at birth.
//'   They correspond to the arguments of the same names in \code{\link{createCompletePar}}.
//' @param burnIn Integer >= 0, number of generations at the start during which the \code{burnIn} trait parameters
//'   are used instead of the trait parameters (0 = no burn-in).
//' @param burnInTraitSpeciationJump,burnInTraitEvolution,burnInTraitPull Values during the burn-in, in the format
//'   of the trait parameters; by default the target values.
//' @param progress Logical, whether a progress bar with the estimated remaining time is printed.
//'   In either case, the run can be interrupted (e.g. with Esc or Ctrl+C) or stopped by a time limit.
//'
//' @return A list with one element per entry in \code{runs}, each containing the raw
//'   simulation output for that generation: \code{Species} (species identity per grid
//'   cell), \code{EnvTrait} (environmental trait per individual), \code{NeutralTrait}
//'   (neutral trait per individual), \code{CompetitionTrait} (competition trait per
//'   individual), \code{Environment} (environmental value per grid cell) and
//'   \code{Phylogeny} (Newick string). \code{\link{runSimulation}} reshapes and renames
//'   these into the final \code{PhyloSim} object (\code{specMat}, \code{traitMat},
//'   \code{neutMat}, \code{compMat}, \code{envMat}, \code{phylogeny}, \code{phyloTXT}).
//' @keywords internal
// [[Rcpp::export]]
List callModel(int x, int y, int dispersal, IntegerVector runs, double specRate, bool dens, bool env, bool neutral,
               bool mort, int mortStrength, bool repro, double dispersalCutoff, int densityCutoff,
               double envStrength, double compStrength, int fission, double redQueen, double redQueenStrength,
               int protracted, NumericVector airmatR, NumericVector soilmatR, bool prunePhylogeny, double nicheWidth,
               bool recruit = false, int densityKernel = 1, double densityWidth = 0.1,
               NumericVector densityTable = NumericVector::create(), double positiveStrength = 0,
               int positiveCutoff = 1, int positiveKernel = 3, double positiveWidth = 0.1,
               NumericVector traitSpeciationJump = NumericVector::create(0, 0, 0),
               NumericVector traitEvolution = NumericVector::create(0.01, 0.01, 0.01),
               NumericVector traitPull = NumericVector::create(0.2, 0.2, 0.2), int burnIn = 0,
               NumericVector burnInTraitSpeciationJump = NumericVector::create(),
               NumericVector burnInTraitEvolution = NumericVector::create(),
               NumericVector burnInTraitPull = NumericVector::create(), bool progress = false) {
#ifdef DEBUG
    std::ofstream debugFile;
    debugFile.open("debug.txt");
    Rcpp::Rcout << "Writing parameters to debug.txt...\n";
    debugFile << "int x = " << x << ";" << std::endl;
    debugFile << "int y = " << y << ";" << std::endl;
    debugFile << "int dispersal = " << dispersal << ";" << std::endl;
    debugFile << "IntegerVector runs = " << runs << ";" << std::endl;
    debugFile << "double specRate = " << specRate << ";" << std::endl;
    debugFile << "bool dens = " << dens << ";" << std::endl;
    debugFile << "bool env = " << env << ";" << std::endl;
    debugFile << "bool neutral = " << neutral << ";" << std::endl;
    debugFile << "bool mort = " << mort << ";" << std::endl;
    debugFile << "int mortStrength = " << mortStrength << ";" << std::endl;
    debugFile << "bool repro = " << repro << ";" << std::endl;
    debugFile << "double dispersalCutoff = " << dispersalCutoff << ";" << std::endl;
    debugFile << "int densityCutoff = " << densityCutoff << ";" << std::endl;
    debugFile << "double envStrength = " << envStrength << ";" << std::endl;
    debugFile << "double compStrength = " << compStrength << ";" << std::endl;
    debugFile << "int fission = " << fission << ";" << std::endl;
    debugFile << "double redQueen = " << redQueen << ";" << std::endl;
    debugFile << "double redQueenStrength = " << redQueenStrength << ";" << std::endl;
    debugFile << "int protracted = " << protracted << ";" << std::endl;
    debugFile << "NumericVector airmatR = " << airmatR << ";" << std::endl;
    debugFile << "airmatR = " << airmatR.begin() <<", " << airmatR.end() << ";" << std::endl;
    debugFile << "NumericVector soilmatR = " << soilmatR << ";" << std::endl;
    debugFile << "soilmatR = " << soilmatR.begin() <<", " << soilmatR.end() << ";" << std::endl;
    debugFile << "double nicheWidth = " << nicheWidth << ";" << std::endl;
    debugFile.close();
#endif

    // fixes #13 (input that would crash R or never finish; the R side checks more in checkPar())
    if (x < 1 || y < 1 || (x == 1 && y == 1)) Rcpp::stop("callModel(): x and y must be >= 1 and x * y >= 2");
    if (dispersal != 1 && dispersal != 3) Rcpp::stop("callModel(): dispersal must be 1 (global) or 3 (local)");
    if (dispersal == 3 && (!(dispersalCutoff >= 1) || std::floor(dispersalCutoff + 1e-9) > (std::min(x, y) - 1) / 2))
        Rcpp::stop("callModel(): dispersalCutoff must be >= 1, and 2 * floor(dispersalCutoff) + 1 must not exceed min(x, y) (rounding errors below 1e-9 are ignored)");
    if (densityCutoff < 1 || densityCutoff > (dens ? (std::min(x, y) - 1) / 2 : std::min(x, y)))
        Rcpp::stop("callModel(): densityCutoff must be >= 1 and <= min(x, y), and 2 * densityCutoff + 1 must not exceed min(x, y) if dens is true");
    if (mort && mortStrength < 1) Rcpp::stop("callModel(): mortStrength must be >= 1");
    if (!(specRate >= 0 && std::isfinite(specRate))) Rcpp::stop("callModel(): specRate must be finite and >= 0");
    if (!(nicheWidth > 0 && std::isfinite(nicheWidth))) Rcpp::stop("callModel(): nicheWidth must be finite and > 0");
    if (densityKernel < 1 || densityKernel > 3) Rcpp::stop("callModel(): densityKernel must be 1, 2 or 3");
    if (!(densityWidth > 0 && std::isfinite(densityWidth))) Rcpp::stop("callModel(): densityWidth must be finite and > 0");
    if (densityTable.length() == 1) Rcpp::stop("callModel(): densityTable must be empty or have length >= 2");
    for (double a : densityTable) if (!(a >= 0 && a <= 1)) Rcpp::stop("callModel(): densityTable values must be between 0 and 1");
    if (!(positiveStrength >= 0 && positiveStrength <= 1)) Rcpp::stop("callModel(): positiveStrength must be between 0 and 1");
    if (positiveKernel < 1 || positiveKernel > 3) Rcpp::stop("callModel(): positiveKernel must be 1, 2 or 3");
    if (!(positiveWidth > 0 && std::isfinite(positiveWidth))) Rcpp::stop("callModel(): positiveWidth must be finite and > 0");
    if (positiveCutoff < 1 || (positiveStrength > 0 && positiveCutoff > (std::min(x, y) - 1) / 2))
        Rcpp::stop("callModel(): positiveCutoff must be >= 1, and 2 * positiveCutoff + 1 must not exceed min(x, y) if positiveStrength > 0");
    auto checkTraitPar = [](NumericVector v, const char *name) {
        if (v.length() != 3) Rcpp::stop("callModel(): %s must have length 3", name);
        for (double a : v) if (!(a >= 0 && a <= 1)) Rcpp::stop("callModel(): %s values must be between 0 and 1", name);
    };
    checkTraitPar(traitSpeciationJump, "traitSpeciationJump");
    checkTraitPar(traitEvolution, "traitEvolution");
    checkTraitPar(traitPull, "traitPull");
    if (runs.length() < 1 || runs[0] < 0) Rcpp::stop("callModel(): runs must have at least one value >= 0");
    for (int i = 1; i < runs.length(); i++) {
        if (runs[i] < runs[i - 1]) Rcpp::stop("callModel(): runs must not decrease");
    }
    R_xlen_t nCells = (R_xlen_t) x * y;
    if (specRate > nCells) Rcpp::stop("callModel(): specRate must not exceed x * y");
    if (burnIn < 0) Rcpp::stop("callModel(): burnIn must be >= 0");
    // without burn-in values, the burn-in uses the target values
    if (burnInTraitSpeciationJump.length() == 0) burnInTraitSpeciationJump = traitSpeciationJump;
    if (burnInTraitEvolution.length() == 0) burnInTraitEvolution = traitEvolution;
    if (burnInTraitPull.length() == 0) burnInTraitPull = traitPull;
    checkTraitPar(burnInTraitSpeciationJump, "burnInTraitSpeciationJump");
    checkTraitPar(burnInTraitEvolution, "burnInTraitEvolution");
    checkTraitPar(burnInTraitPull, "burnInTraitPull");
    if (airmatR.length() != 1 && airmatR.length() != nCells)
        Rcpp::stop("callModel(): airmatR must have length 1 or x * y");
    for (double a : airmatR) if (!(a >= 0 && a <= 1)) Rcpp::stop("callModel(): airmatR values must be between 0 and 1");
    if (soilmatR.length() != 1 && (soilmatR.length() != nCells || airmatR.length() == 1))
        Rcpp::stop("callModel(): soilmatR must have length 1, or length x * y if airmatR has length x * y");


    RNGSync rngSync; // random numbers from the copy of R's generator until the end of this function
    int nRuns = runs.length(); // number of consecutive simulations that are executed sequentially
    int prevNGen = 0;

    std::vector<double> airmat(airmatR.begin(), airmatR.end());
    std::vector<double> soilmat(soilmatR.begin(), soilmatR.end());

    DensityOptions ddOptions;
    ddOptions.recruitment = recruit;
    ddOptions.kernel = densityKernel;
    ddOptions.width = densityWidth;
    ddOptions.table.assign(densityTable.begin(), densityTable.end());
    ddOptions.posStrength = positiveStrength;
    ddOptions.posCutoff = positiveCutoff;
    ddOptions.posKernel = positiveKernel;
    ddOptions.posWidth = positiveWidth;

    Rcpp::List outList = Rcpp::List::create();

    PhylSimModel phylSimModel(x, y, dispersal, runs[nRuns - 1], specRate, dens, env, neutral, mort, mortStrength, repro,
                              dispersalCutoff, densityCutoff, envStrength, compStrength, fission, redQueen,
                              redQueenStrength, protracted, airmat, soilmat, nicheWidth, ddOptions);
    if (dispersal == 1) phylSimModel.m_Global->m_Phylogeny.m_PruneDuringRun = prunePhylogeny;
    else phylSimModel.m_Local->m_Phylogeny.m_PruneDuringRun = prunePhylogeny;
    Landscape *landscape = dispersal == 1 ? static_cast<Landscape *>(phylSimModel.m_Global) : phylSimModel.m_Local;
    // the trait parameters are read at each use and nothing is derived from them, so that they can be switched
    // between generations (burn-in, #133)
    auto setRates = [landscape](NumericVector jump, NumericVector evolution, NumericVector pull) {
        for (int t = 0; t < 3; t++) {
            landscape->m_specJump[t] = jump[t];
            landscape->m_traitEvolution[t] = evolution[t];
            landscape->m_traitPull[t] = pull[t];
        }
    };
    if (burnIn > 0) setRates(burnInTraitSpeciationJump, burnInTraitEvolution, burnInTraitPull);
    else setRates(traitSpeciationJump, traitEvolution, traitPull);
    phylSimModel.m_Progress = progress;


    for (int step = 0; step < nRuns; step++) {

        Rcpp::IntegerVector specOut(x * y);
        Rcpp::NumericVector traitOut(x * y);
        Rcpp::NumericVector envOut(x * y);
        Rcpp::NumericVector neutralOut(x * y);
        Rcpp::NumericVector compOut(x * y);
        Rcpp::CharacterVector phyloOut = "";


        int curNGen = runs[step] - prevNGen;

#ifdef DEBUG
        Rcpp::Rcout << "Run model for " << curNGen << " generations\n";
#endif
        if (burnIn > 0 && burnIn >= prevNGen && burnIn < runs[step]) { // the burn-in ends in this step (once, as runs[step] > burnIn)
            phylSimModel.update(burnIn - prevNGen);
            setRates(traitSpeciationJump, traitEvolution, traitPull);
            phylSimModel.update(runs[step] - burnIn);
        } else phylSimModel.update(curNGen);

        prevNGen = runs[step];

        int indCounter = 0;

        if (dispersal == 1) {
            for (int i = 0; i < x; i++) {
                for (int j = 0; j < y; j++) {
                    specOut[indCounter] = phylSimModel.m_Global->m_Individuals[i][j].m_Species->m_ID;
                    traitOut[indCounter] = phylSimModel.m_Global->m_Individuals[i][j].m_Mean;
                    envOut[indCounter] = phylSimModel.m_Global->m_Environment[i * y + j].first;
                    neutralOut[indCounter] = phylSimModel.m_Global->m_Individuals[i][j].m_NeutralMarker;
                    compOut[indCounter] = phylSimModel.m_Global->m_Individuals[i][j].m_CompetitionMarker;
                    indCounter++;
                }
            }
            if (prunePhylogeny) phylSimModel.m_Global->m_Phylogeny.prunePhylogeny();
            std::string phyloPass("\0");

#ifdef DEBUG
            Rcpp::Rcout << "before writePhylogenyR\nprunePhylogeny: " << prunePhylogeny << "\n";
            // consistency checks -> length, etc
#endif
            phyloPass = phylSimModel.m_Global->m_Phylogeny.writePhylogenyR(1,
                                                                           phylSimModel.m_Global->m_Phylogeny.m_FullPhylogeny,
                                                                           prevNGen);
#ifdef DEBUG
            Rcpp::Rcout << "after writePhylogenyR\n";
#endif
            char *cstr = new char[phyloPass.length() + 1];
            std::strcpy(cstr, phyloPass.c_str());
            phyloOut[0] = cstr;
            delete[] cstr;

        } else {
            for (int i = 0; i < x; i++) {
                for (int j = 0; j < y; j++) {
                    specOut[indCounter] = phylSimModel.m_Local->m_Individuals[i][j].m_Species->m_ID;
                    traitOut[indCounter] = phylSimModel.m_Local->m_Individuals[i][j].m_Mean;
                    envOut[indCounter] = phylSimModel.m_Local->m_Environment[i * y + j].first;
                    neutralOut[indCounter] = phylSimModel.m_Local->m_Individuals[i][j].m_NeutralMarker;
                    compOut[indCounter] = phylSimModel.m_Local->m_Individuals[i][j].m_CompetitionMarker;
                    indCounter++;
                }
            }
            if (prunePhylogeny) phylSimModel.m_Local->m_Phylogeny.prunePhylogeny();

            std::string phyloPass("\0");

            phyloPass = phylSimModel.m_Local->m_Phylogeny.writePhylogenyR(1,
                                                                          phylSimModel.m_Local->m_Phylogeny.m_FullPhylogeny,
                                                                          prevNGen);

            char *cstr = new char[phyloPass.length() + 1];
            std::strcpy(cstr, phyloPass.c_str());
            phyloOut[0] = cstr;
            delete[] cstr;
        }

        Rcpp::List listResults = Rcpp::List::create(Rcpp::Named("Species") = specOut,
                                                    Rcpp::Named("EnvTrait") = traitOut,
                                                    Rcpp::Named("NeutralTrait") = neutralOut,
                                                    Rcpp::Named("CompetitionTrait") = compOut,
                                                    Rcpp::Named("Environment") = envOut,
                                                    Rcpp::Named("Phylogeny") = phyloOut);

        outList.push_back(listResults);
    }
    phylSimModel.finishProgress();

    return outList;
}

// Internal, for tests only: counts how often multinomialDraw() returns each index of weights.
// [[Rcpp::export]]
IntegerVector multinomialDrawCounts(NumericVector weights, int nDraws) {
    RNGSync rngSync;
    RandomGen ran;
    std::vector<double> cumWeights(weights.size());
    std::partial_sum(weights.begin(), weights.end(), cumWeights.begin());
    IntegerVector counts(weights.size());
    for (int i = 0; i < nDraws; i++) counts[ran.multinomialDraw(cumWeights, weights.size())]++;
    return counts;
}

// Internal, for tests only: on an x * y grid with the given environment, environmental traits and competition
// markers of the individuals, draws the parent for the target cell (0-based index x_i * y + y_i) nDraws times
// with GlobalEnvironment::binnedParent() and returns the counts per cell, the number of failed draws, and
// recruitFitness() of each cell for the target cell (0 for the target), to which the counts are proportional.
// [[Rcpp::export]]
List binnedParentCounts(int x, int y, NumericVector environment, NumericVector traits, NumericVector markers,
                        double envStrength, double compStrength, double nicheWidth, int target, int nDraws) {
    DensityOptions ddOptions;
    ddOptions.recruitment = true;
    GlobalEnvironment grid(x, y, 1, false, compStrength > 0, true, false, false, 1, 0.0, 1, 1, 10, envStrength,
                           compStrength, 0, 0, 0, 0, std::vector<double>(environment.begin(), environment.end()),
                           std::vector<double>(1, 1.0), nicheWidth, ddOptions);
    for (int i = 0; i < x * y; i++) {
        grid.m_Individuals[i / y][i % y].m_Mean = traits[i];
        grid.m_Individuals[i / y][i % y].m_CompetitionMarker = markers[i];
    }
    grid.binAllCells();
    RNGSync rngSync;
    IntegerVector counts(x * y);
    int failed = 0;
    for (int i = 0; i < nDraws; i++) {
        int p = grid.binnedParent(target);
        if (p < 0) failed++;
        else counts[p]++;
    }
    NumericVector fitness(x * y);
    for (int i = 0; i < x * y; i++) {
        if (i != target) fitness[i] = grid.recruitFitness(i / y, i % y, target / y, target % y);
    }
    return List::create(Named("counts") = counts, Named("failed") = failed, Named("fitness") = fitness);
}
