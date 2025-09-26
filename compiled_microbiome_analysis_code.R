# Compiled NetCoMi microbiome analysis code
# This file aggregates all R source files from the R/ directory.

# ===== Begin R/NetCoMi-package.R =====

#' NetCoMi: Network Comparison for Microbial Compositional Data
#'
#' NetCoMi offers functions for constructing, analyzing, and comparing
#' microbial association networks as well as dissimilarity-based networks for
#' compositional data. It also includes a function for constructing
#' differential association networks.\cr\cr
#' The main functions are \code{\link{netConstruct}}, \code{\link{netAnalyze}},
#' \code{\link{netCompare}}, and \code{\link{diffnet}}
#'
#' @author
#'   \strong{Maintainer:} Stefanie Peschel \email{stefanie.peschel@@mail.de}\cr\cr
#'   \strong{Acknowledgments:}\cr
#'   \itemize{
#'    \item Anne-Laure Boulesteix, Christian L. Müller, and Martin Depner
#'    (inspiration and theoretical background)
#'    \item Anastasiia Holovchak (package testing and editing)
#'   }
#' @keywords internal
"_PACKAGE"

# ===== End R/NetCoMi-package.R =====

# ===== Begin R/calcGCD.R =====

#' @title Graphlet Correlation Distance (GCD)
#' 
#' @description Computes the Graphlet Correlation Distance (GCD) - a 
#'   graphlet-based distance measure - between two networks.
#'   
#'   Following Yaveroglu et al. (2014), the GCD is defined as
#'   the Euclidean distance of the upper triangle values of the Graphlet 
#'   Correlation Matrices (GCM) of two networks, which are defined by their 
#'   adjacency matrices. 
#'   The GCM of a network is a matrix with Spearman's correlations between 
#'   the network's node orbits (Hocevar and Demsar, 2016). 
#'   
#'   The function considers only orbits for graphlets with up to four nodes. 
#'   Orbit counts are determined using the function \code{\link[orca]{count4}} 
#'   from \code{orca} package.
#'   
#'   Unobserved orbits would lead to NAs in the correlation matrix, which is 
#'   why a row with pseudo counts of 1 is added to the orbit count matrices 
#'   (\code{ocount1} and \code{ocount2}).
#'   
#'   The function is based on R code provided by Theresa Ullmann 
#'   (\url{https://orcid.org/0000-0003-1215-8561}).
#'   
#' @param adja1,adja2 adjacency matrices (numeric) defining the two networks 
#'   between which the GCD shall be calculated.
#' @param orbits numeric vector with integers from 0 to 14 defining the graphlet 
#'   orbits to use for GCD calculation. Minimum length is 2. Defaults to 
#'   c(0, 2, 5, 7, 8, 10, 11, 6, 9, 4, 1), thus excluding redundant orbits such
#'   as the orbit o3. See details.
#'   
#' @details 
#'   By default, only the 11 non-redundant orbits are used. These are grouped 
#'   according to their role: orbit 0 represents the degree, orbits (2, 5, 7) 
#'   represent nodes within a chain, orbits (8, 10, 11) represent nodes in a 
#'   cycle, and orbits (6, 9, 4, 1) represent a terminal node.
#' 
#' @return An object of class \code{gcd} containing the following elements:
#'   \tabular{ll}{
#'   \code{gcd}\tab Graphlet Correlation Distance between the two networks\cr
#'   \code{ocount1, ocount2}\tab Orbit counts \cr
#'   \code{gcm1, gcm2}\tab Graphlet Correlation Matrices
#'   }
#' 
#' @examples 
#' library(phyloseq)
#' 
#' # Load data sets from American Gut Project (from SpiecEasi package)
#' data("amgut2.filt.phy")
#' 
#' # Split data into two groups: with and without seasonal allergies
#' amgut_season_yes <- phyloseq::subset_samples(amgut2.filt.phy, 
#'                                       SEASONAL_ALLERGIES == "yes")
#' amgut_season_no <- phyloseq::subset_samples(amgut2.filt.phy, 
#'                                      SEASONAL_ALLERGIES == "no")
#' 
#' # Make sample sizes equal to ensure comparability
#' n_yes <- phyloseq::nsamples(amgut_season_yes)
#' ids_yes <- phyloseq::get_variable(amgut_season_no, "X.SampleID")[1:n_yes]
#' 
#' amgut_season_no <- phyloseq::subset_samples(amgut_season_no, X.SampleID %in% ids_yes)
#' 
#' # Network construction
#' net <- netConstruct(amgut_season_yes,
#'                     amgut_season_no, 
#'                     filtTax = "highestFreq",
#'                     filtTaxPar = list(highestFreq = 50),
#'                     measure = "pearson",
#'                     normMethod = "clr",
#'                     zeroMethod = "pseudoZO",
#'                     sparsMethod = "thresh",
#'                     thresh = 0.5)
#' 
#' # Get adjacency matrices
#' adja1 <- net$adjaMat1
#' adja2 <- net$adjaMat2
#' 
#' # Network visualization
#' props <- netAnalyze(net)
#' plot(props, rmSingles = TRUE, cexLabels = 1.7)
#' 
#' # Calculate the GCD
#' gcd <- calcGCD(adja1, adja2)
#' 
#' gcd
#' 
#' # Orbit counts
#' head(gcd$ocount1)
#' head(gcd$ocount2)
#' 
#' # GCMs
#' gcd$gcm1
#' gcd$gcm2
#' 
#' # Test Graphlet Correlations for significant differences
#' gcmtest <- testGCM(gcd)
#' 
#' ### Plot heatmaps
#' # GCM 1 (with significance code in the lower triangle)
#' plotHeat(gcmtest$gcm1, 
#'          pmat = gcmtest$pAdjust1,
#'          type = "mixed")
#' 
#' # GCM 2 (with significance code in the lower triangle)
#' plotHeat(gcmtest$gcm2, 
#'          pmat = gcmtest$pAdjust2,
#'          type = "mixed")
#' 
#' # Difference GCM1-GCM2 (with p-values in the lower triangle)
#' plotHeat(gcmtest$diff, 
#'          pmat = gcmtest$pAdjustDiff,
#'          type = "mixed",
#'          textLow = "pmat")
#'   
#' @references
#'   Hocevar T, Demsar J (2016). “Computation of graphlet orbits for nodes and 
#'   edges in sparse graphs.” \emph{Journal of Statistical Software}, 
#'   71, 1–24.\cr\cr
#'   Yaveroglu ON, Malod-Dognin N, Davis D, Levnajic Z, Janjic V, Karapandza R, 
#'   Stojmirovic A, Przulj N (2014). “Revealing the hidden language of complex 
#'   networks.” \emph{Scientific reports}, 4(1), 1–9.
#'   
#' @seealso \code{\link{calcGCM}}, \code{\link{testGCM}}
#' 
#' @export

calcGCD <- function(adja1, adja2,
                    orbits = c(0, 2, 5, 7, 8, 10, 11, 6, 9, 4, 1)) {
  
  if (!is.numeric(orbits)) {
    stop("\"orbits\" vector must be numeric.")
  }
  
  if (length(orbits) < 2) {
    stop("At least two orbits must be selected to compute the GCD.")
  }
  
  if (any(orbits < 0) | any(orbits > 14) | length(orbits) > 15) {
    stop("Only orbits 0 to 14 (from 4-node graphlets) are allowed.")
  }
  
  if (!all(orbits %% 1 == 0)) {
    stop("Elements of \"orbits\" must be whole numbers.")
  }
  
  if (!nrow(adja1) == ncol(adja1)) {
    stop("Numbers of rows and columns of \"adja1\" differ.", 
         "\"adja1\" must be an adjacency matrix.")
  }
  
  if (!nrow(adja2) == ncol(adja2)) {
    stop("Numbers of rows and columns of \"adja2\" differ.", 
         "\"adja2\" must be an adjacency matrix.")
  }
  
  #=============================================================================

  # Compute Graphlet Correlation Matrices
  gcm1List <- calcGCM(adja1)
  gcm2List <- calcGCM(adja2)
  
  gcm1 <- gcm1List$gcm
  gcm2 <- gcm2List$gcm
  
  ocount1 <- gcm1List$ocount
  ocount2 <- gcm2List$ocount
  
  # GC vectors
  corvec1 <- gcm1[upper.tri(gcm1)]
  corvec2 <- gcm2[upper.tri(gcm2)]
  
  # Compute Graphlet Correlation Distance
  gcd <- sqrt(sum((corvec1 - corvec2)^2))

  out <- list(gcd = gcd, 
              ocount1 = ocount1, 
              ocount2 = ocount2, 
              gcm1 = gcm1, 
              gcm2 = gcm2)

  class(out) <- "GCD"
  
  return(out)
}


#' @title Print method for GCD objects
#' 
#' @param x object of class \code{GCD} (returned by to \code{\link{calcGCD}}).
#' @param ... not used.
#' 
#' @method print GCD
#' @rdname print.GCD
#' @export
print.GCD <- function(x, ...) {
  cat("GCD: ", round(x$gcd, 5), "\n")
}


# ===== End R/calcGCD.R =====

# ===== Begin R/calcGCM.R =====

#' @title Graphlet Correlation Matrix (GCM)
#' 
#' @description Computes the Graphlet Correlation Matrix (GCM) of a network, 
#'   given as adjacency matrix.
#'   
#'   The GCM of a network is a matrix with Spearman's correlations between 
#'   the network's node orbits (Hocevar and Demsar, 
#'   2016; Yaveroglu et al., 2014). 
#'   
#'   The function considers only orbits for graphlets with up to four nodes. 
#'   Orbit counts are determined using the function \code{\link[orca]{count4}} 
#'   from \code{orca} package.
#'   
#'   Unobserved orbits would lead to NAs in the correlation matrix, which is 
#'   why a row with pseudo counts of 1 is added to the orbit count matrix 
#'   (\code{ocount}).
#'   
#'   The function is based on R code provided by Theresa Ullmann 
#'   (\url{https://orcid.org/0000-0003-1215-8561}).
#'   
#' @param adja adjacency matrix (numeric) defining the network
#'   for which the GCM should be calculated.
#' @param orbits numeric vector with integers from 0 to 14 defining the graphlet 
#'   orbits to use for GCM calculation. Minimum length is 2. Defaults to 
#'   c(0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11), thus excluding redundant orbits such
#'   as the orbit o3.  
#'   
#' @details 
#'   By default, only the 11 non-redundant orbits are used. These are grouped 
#'   according to their role: orbit 0 represents the degree, orbits (2, 5, 7) 
#'   represent nodes within a chain, orbits (8, 10, 11) represent nodes in a 
#'   cycle, and orbits (6, 9, 4, 1) represent a terminal node.
#'   
#' @return A list with the following elements:
#'   \tabular{ll}{
#'   \code{gcm}\tab Graphlet Correlation Matrix\cr
#'   \code{ocount}\tab Orbit counts
#'   }
#' 
#' @examples 
#' # Load data set from American Gut Project (from SpiecEasi package)
#' data("amgut1.filt")
#' 
#' # Network construction
#' net <- netConstruct(amgut1.filt, 
#'                     filtTax = "highestFreq",
#'                     filtTaxPar = list(highestFreq = 50),
#'                     measure = "pearson",
#'                     normMethod = "clr",
#'                     zeroMethod = "pseudoZO",
#'                     sparsMethod = "thresh",
#'                     thresh = 0.5)
#' 
#' # Get adjacency matrices
#' adja <- net$adjaMat1
#' 
#' # Network visualization
#' props <- netAnalyze(net)
#' plot(props, rmSingles = TRUE, cexLabels = 1.7)
#' 
#' # Calculate Graphlet Correlation Matrix (GCM)
#' gcm <- calcGCM(adja)
#' 
#' gcm
#' 
#' # Plot heatmap of the GCM
#' plotHeat(gcm$gcm)
#'   
#' @references
#'   Hocevar T, Demsar J (2016). “Computation of graphlet orbits for nodes and 
#'   edges in sparse graphs.” \emph{Journal of Statistical Software}, 
#'   71, 1–24.\cr\cr
#'   Yaveroglu ON, Malod-Dognin N, Davis D, Levnajic Z, Janjic V, Karapandza R, 
#'   Stojmirovic A, Przulj N (2014). “Revealing the hidden language of complex 
#'   networks.” \emph{Scientific reports}, 4(1), 1–9.
#'   
#' @seealso \code{\link{calcGCD}}, \code{\link{testGCM}}
#'   
#' @importFrom orca count4
#' 
#' @export

calcGCM <- function(adja, 
                    orbits = c(0, 2, 5, 7, 8, 10, 11, 6, 9, 4, 1)) {
  
  # Install missing packages
  if (!"orca" %in% utils::installed.packages()[,"Package"]) {
    message("Installing missing package: orca\n")
    install.packages("orca", dependencies = TRUE)
  }
  
  if (!is.numeric(orbits)) {
    stop("'orbits' vector must be numeric.")
  }
  
  if (length(orbits) < 2) {
    stop("At least two orbits must be selected to compute the GCD.")
  }
  
  if (any(orbits < 0) | any(orbits > 14) | length(orbits) > 15) {
    stop("Only orbits 0 to 14 (from 4-node graphlets) are allowed.")
  }
  
  if (!all(orbits %% 1 == 0)) {
    stop("Elements of 'orbits' must be whole numbers.")
  }
  
  if (!nrow(adja) == ncol(adja)) {
    stop("Numbers of rows and columns of 'adja' differ.", 
         "'adja' must be an adjacency matrix.")
  }
  
  # Get orbit counts
  ocount <- .getOrbcounts(adja = adja, orbits = orbits)
  
  # A pseudo count of 1 is added to all columns
  # (to avoid NAs in the correlation matrix due to unobserved orbits)
  pseudo <- rep(1, ncol(ocount))
  
  # Pseudo count of 2 is used if all entries of an orb are 1 (no variation)
  for (i in 1:ncol(ocount)) {
    if (all(ocount[, i] == 1)) {
      pseudo[i] <- 2
    }
  }
  
  ocount <- rbind(ocount, pseudo)
  
  # Compute Graphlet Correlation Matrix
  gcm <- suppressWarnings(cor(ocount, method = "spearman"))
  
  out <- list(gcm = gcm, ocount = ocount)
  
  class(out) <- "GCM"
  
  return(out)
}


#' @keywords internal
.getOrbcounts <- function(adja, orbits = 0:14) {
  
  if (all(adja[lower.tri(adja)] == 0)) {
    # Handle adjacency with only zero entries
    ocounts <- matrix(0, nrow = 2, ncol = 15)
    colnames(ocounts) <- paste0("O", 0:14)
    
  } else {
    net <- igraph::graph_from_adjacency_matrix(adja, weighted=T,
                                               mode="undirected", diag=F)
    
    edgelist <- igraph::get.edgelist(net, names = FALSE)
    edgelist <- apply(edgelist, 2, as, Class = "integer")
    
    # Transform into matrix if network consists of one edge only
    
    if (is.vector(edgelist)) {
      edgelist <- t(as.matrix(edgelist))
    }
    
    # Get orbit counts
    ocounts <- orca::count4(edgelist)
  }

  # Select orbits of interest
  orbits <- paste0("O", orbits)
  ocounts <- ocounts[, orbits]
  
  # Fill up count matrix so that nrow equals number of nodes
  nnodes <- ncol(adja)
  
  if (nrow(ocounts) < nnodes) {
    ocounts <- rbind(ocounts, matrix(0, nrow = nnodes-nrow(ocounts), 
                                     ncol = ncol(ocounts)))
  }
  
  rownames(ocounts) <- rownames(adja)
  
  return(ocounts)
}


# ===== End R/calcGCM.R =====

# ===== Begin R/cclasso.R =====

#' @title CCLasso: Correlation inference of Composition data through Lasso method
#'
#' @description Implementation of the CCLasso approach 
#'   \cite{(Fang et al., 2015)}, which is published on GitHub 
#'   \cite{(Fang, 2016)}. The function is extended by a progress message.
#'
#' @param x numeric matrix (\emph{n}x\emph{p}) with samples in rows and 
#'   OTUs/taxa in columns.
#' @param counts logical indicating whether x constains counts or fractions.
#'   Defaults to \code{FALSE} meaning that x contains fractions so that rows
#'   sum up to 1.
#' @param pseudo numeric value giving a pseudo count, which is added to all
#'   counts if \code{counts = TRUE}. Default is 0.5.
#' @param sig numeric matrix giving an initial covariance matrix. If \code{NULL}
#'  (default), \code{diag(rep(1, p))} is used.
#' @param lams numeric vector specifying the tuning parameter sequences. Default
#'   is \code{10^(seq(0, -8, by = -0.01))}.
#' @param K numeric value (integer) giving the folds of crossvalidation.
#'   Defaults to 3.
#' @param kmax numeric value (integer) specifying the maximum iteration for
#'   augmented lagrangian method. Default is 5000.
#' @param verbose logical indicating whether a progress indicator is shown 
#' (\code{TRUE} by default).
#'
#' @return A list containing the following elements:
#' \tabular{ll}{
#'   \code{cov.w}\tab Covariance estimation\cr
#'   \code{cor.w}\tab Correlation estimation\cr
#'   \code{lam}\tab Final tuning parameter}
#'
#' @author
#'   Fang Huaying, Peking University (R code)\cr
#'   Stefanie Peschel (documentation)
#' @references
#'   Fang H, Huang C, Zhao H, Deng M (2015). “CCLasso: correlation inference for 
#'   compositional data through Lasso.” \emph{Bioinformatic}s, 31(19), 
#'   3172–3180.\cr\cr
#'   Fang H (2016). “CCLasso: Correlation Inference for Compositional Data 
#'   through Lasso.” https://github.com/huayingfang/CCLasso.
#'   
#' @import Matrix
#' @export

cclasso <- function(x, counts = F, pseudo = 0.5, sig = NULL,
                    lams = 10^(seq(0, -8, by = -0.01)),
                    K = 3, kmax = 5000, verbose = TRUE) {
  
  # data dimension
  p <- ncol(x);
  n <- nrow(x);
  # Counts or Fractions?
  if (counts) {
    x <- x + pseudo;
    x <- x / rowSums(x);
  }
  # log transformation
  xlog <- log(x);
  # use all data
  vx <- stats::var(xlog);
  # initial value
  res <- list();
  if (is.null(sig)) {
    res$sig <- diag(rep(1, p));
  }
  else {
    res$sig <- sig;
  }
  #-----------------------------------------------------------------------------
  # weight diagonal for loss
  rmean.vx <- rowMeans(vx);
  wd <- 1 / diag(vx - rmean.vx - rep(rmean.vx, each = p) + mean(rmean.vx));
  wd2 <- sqrt(wd);
  #-----------------------------------------------------------------------------
  # preparation for update sigma in augmented lagrange method
  rho <- 1; # needed
  u.f <- eigen(diag(rep(1, p)) - 1 / p)$vectors; # needed
  wd.u <- (t(u.f) %*% (wd * u.f))[-p, -p];
  diag(wd.u) <- diag(wd.u) + rho;
  wd.u.eig <- eigen(wd.u);
  d0.wd <- 2 / outer(wd.u.eig$values, wd.u.eig$values, "+"); # needed
  u0.wd <- wd.u.eig$vectors; # needed
  #-----------------------------------------------------------------------------
  n_lam <- length(lams);
  tol.zero <- 1e-8;
  
  #-----------------------------------------------------------------------------
  # cross validation
  if (n_lam == 1) {
    lamA <- lams[1];
  }
  else {
    tol.loss <- 1e-6;
    loss.old <- Inf;
    k.loss <- n_lam;
    n.b <- floor(n / K);
    # loss <- rep(0, n_lam);
    for (i in 1:n_lam) {
      
      loss.cur <- 0;
      for (k in 1:K) {
        # testing data and training data
        itest <- (n.b * (k-1) + 1):(n.b * k);
        vxk <- stats::var(xlog[itest, ]);
        #
        vx2k <- stats::var(xlog[-itest, ]);
        # for training
        res <- cclasso.sub(vx = vx2k, wd = wd, lam = lams[i],
                           u.f = u.f, u0.wd = u0.wd, d0.wd = d0.wd,
                           sig = res$sig, rho = rho, kmax = kmax);
        # loss cumulation
        res$sig[abs(res$sig) <= tol.zero] <- 0;
        dsig <- res$sig - vxk;
        rmean.dsig <- rowMeans(dsig);
        half.loss <- dsig * rep(wd2, each = p) -
          outer(rmean.dsig, wd2, "*") +
          rep(  (mean(rmean.dsig) - rmean.dsig) * wd2, each = p);
        # loss[i] <- loss[i] + base::norm(half.loss, "F")^2;
        loss.cur <- loss.cur + base::norm(half.loss, "F")^2;
      }
      
      thresh <- tol.loss * max(loss.cur, loss.old, 1)
      if (verbose) {
        
        message("current loss diff.: ", 
                sprintf("%.6f", round(loss.cur - loss.old, 6)), 
                " (breaks if >= ", sprintf("%.6f", round(thresh, 6)),
                ")\r", appendLF=FALSE)
      }
      
      if (loss.cur - loss.old >= thresh) {
        k.loss <- i - 1;
        break;
      }
      else {
        loss.old <- loss.cur;
      }
    }
    # select lambda
    # k.loss <- which.min(loss);
    lamA <- lams[k.loss];
    if (k.loss == 1 || k.loss == n_lam) {
      cat("Warning:", "Tuning (", lamA ,") on boundary!\n");
    }
  }
  
  if (verbose) message("")
  #-----------------------------------------------------------------------------
  
  res <- cclasso.sub(vx = vx, wd = wd, lam = lamA,
                     u.f = u.f, u0.wd = u0.wd, d0.wd = d0.wd,
                     sig = res$sig, rho = rho, kmax = kmax);

  res$sig[abs(res$sig) <= tol.zero] <- 0
  
  #---------
  # Edited by Stefanie Peschel:
  eigres <- eigen(res$sig)$values
  
  if (typeof(eigres) == "complex") {
    eigres <- Re(eigres)
  }
  #---------
    
  if (min(eigres) <= tol.zero) {
    sig.sparse <- abs(res$sig) > tol.zero
    diag(res$sig) <- diag(res$sig) * sign(diag(res$sig))
    res$sig <- as.matrix(Matrix::nearPD(res$sig)$mat) * sig.sparse
  }
  
  # get correlation matrix from covariance matrix
  Is <- sqrt(1 / diag(res$sig));
  cor.w <- Is * res$sig * rep(Is, each = p);
  # remove too small correlation values
  cor.w[abs(cor.w) <= 1e-6] <- 0;
  #
  return(list(cov.w = res$sig, cor.w = cor.w, lam = lamA));
}


# cclasso for only one lambda
cclasso.sub <- function(vx, wd, lam, u.f, u0.wd, d0.wd, sig = NULL,
                        rho = 1, kmax = 5000, x.tol = 1e-6) {
  p <- ncol(vx);
  # initial value
  lam.rho <- lam / rho;
  if (is.null(sig)) {
    sig <- diag(rep(1, p));
  }
  sig2 <- sig;
  LAM <- matrix(0, p, p);
  # loop start
  k <- 0;
  err <- 1;
  while(err > x.tol && k < kmax) {
    # update sigma
    x.sig <- t(u.f) %*% ((sig2  -  vx) - LAM  / rho) %*% u.f;
    x.sig[-p,-p] <- u0.wd %*% ((t(u0.wd) %*% x.sig[-p, -p] %*% u0.wd) *
                                 d0.wd * rho) %*% t(u0.wd);
    sig.new <- vx + u.f %*% x.sig %*% t(u.f);
    # update sigma2
    A <- LAM / rho + sig.new;
    sig2.new <- (A > lam.rho) * (A - lam.rho) +
      (A < -lam.rho) * (A + lam.rho);
    diag(sig2.new) <- diag(A);
    # update Lambda
    LAM <- LAM + rho * (sig.new - sig2.new);
    # calculate error
    err <- max( base::norm(sig.new - sig, "F") / max(1, base::norm(sig)),
                base::norm(sig2.new - sig2, "F") / max(1, base::norm(sig2)));
    # update current value
    sig <- sig.new;
    sig2 <- sig2.new;
    k <- k + 1;
  }
  #
  if (k >= kmax) {
    cat("Warning:", "Maximum ", kmax,
        "iteration while relative error is", err, "\n");
  }
  #
  return(list(sig = sig, k = k));
}



# ===== End R/cclasso.R =====

# ===== Begin R/colToTransp.R =====

#' Adding transparency to a color
#'
#' @param col color vector specified similar to the \code{col} argument in
#'   \code{\link[grDevices]{col2rgb}}
#' @param percent numeric between 0 and 100 giving the level of transparency. 
#'   Defaults to 50.
#'   
#' @examples 
#' # Excepts hexadecimal strings, written colors, or numbers as input
#' colToTransp("#FF0000FF", 50)
#' colToTransp("black", 50)
#' colToTransp(2)
#' 
#' # Different shades of red
#' r80 <- colToTransp("red", 80)
#' r50 <- colToTransp("red", 50)
#' r20 <- colToTransp("red", 20)
#' 
#' barplot(rep(5, 4), col=c("red", r20, r50, r80), names.arg = 1:4)
#' 
#' # Vector as input
#' rain_transp <- colToTransp(rainbow(5), 50)
#' 
#' barplot(rep(5, 5), col = rain_transp, names.arg = 1:5)
#'
#' @importFrom grDevices col2rgb rgb
#' @export

colToTransp <- function(col, percent = 50) {
  stopifnot(is.numeric(percent) && percent <= 100 && percent >= 0)
  
  rgbVal <- grDevices::col2rgb(col)
  
  transpcol <- grDevices::rgb(red = rgbVal[1,], green = rgbVal[2,], 
                              blue = rgbVal[3,], alpha = (100-percent)*255/100, 
                              maxColorValue = 255)
  
  names(transpcol) <- colnames(rgbVal)
  
  return(transpcol)
}


# ===== End R/colToTransp.R =====

# ===== Begin R/createAssoPerm.R =====

#' @title Create and store association matrices for permuted data
#'
#' @description The function creates and returns a matrix with permuted group 
#'   labels and saves association matrices computed for the permuted data to 
#'   an external file.
#'
#' @param x object of class \code{"microNet"} or \code{"microNetProps"} 
#'   (returned by \code{\link[NetCoMi]{netConstruct}} or 
#'   \code{\link[NetCoMi]{netAnalyze}}).
#' @param computeAsso logical indicating whether the association matrices should
#'   be computed. If \code{FALSE}, only the permuted group labels are computed 
#'   and returned.
#' @param nPerm integer indicating the number of permutations.
#' @param cores integer indicating the number of CPU cores used for
#'   permutation tests. If cores > 1, the tests are performed in parallel.
#'   Is limited to the number of available CPU cores determined by
#'   \code{\link[parallel]{detectCores}}. Defaults to 1L (no parallelization).
#' @param seed integer giving a seed for reproducibility of the results.
#' @param permGroupMat an optional matrix with permuted group labels 
#' (with nPerm rows and n1+n2 columns). 
#' @param fileStoreAssoPerm character giving the name of a file to which the 
#'   matrix with associations/dissimilarities of the permuted data is saved. 
#'   Can also be a path.
#' @param append logical indicating whether existing files (given by 
#'   fileStoreAssoPerm and fileStoreCountsPerm) should be extended. 
#'   If \code{TRUE}, a new file is created only if the file is not existing. 
#'   If \code{FALSE}, a new file is created in any case.
#' @param storeCountsPerm logical indicating whether the permuted count matrices
#'   should be saved to an external file. Defaults to \code{FALSE}.
#'   Ignored if \code{fileLoadCountsPerm} is not \code{NULL}.
#' @param fileStoreCountsPerm character vector with two elements giving the 
#'   names of two files storing the permuted count matrices belonging to the 
#'   two groups.
#' @param logFile character string naming the log file to which the current 
#'   iteration number is written. Defaults
#'   to \code{NULL} so that no log file is generated.
#' @param verbose logical. If \code{TRUE} (default), status messages are shown.
#' 
#' @return Invisible object: Matrix with permuted group labels.
#' 
#' @examples 
#' \donttest{
#'   # Load data sets from American Gut Project (from SpiecEasi package)
#'   data("amgut1.filt")
#' 
#'   # Generate a random group vector
#'   set.seed(123456)
#'   group <- sample(1:2, nrow(amgut1.filt), replace = TRUE)
#' 
#'   # Network construction:
#'   amgut_net <- netConstruct(amgut1.filt, group = group,
#'                             measure = "pearson",
#'                             filtTax = "highestVar",
#'                             filtTaxPar = list(highestVar = 30),
#'                             zeroMethod = "pseudoZO", normMethod = "clr")
#' 
#'   # Network analysis:
#'   amgut_props <- netAnalyze(amgut_net, clustMethod = "cluster_fast_greedy")
#' 
#'   # Use 'createAssoPerm' to create "permuted" count and association matrices,
#'   # which can be reused by netCompare() and diffNet()
#'   # Note: 
#'   # createAssoPerm() accepts objects 'amgut_net' and 'amgut_props' as input
#'   
#'   createAssoPerm(amgut_props, nPerm = 100L, 
#'                  computeAsso = TRUE,
#'                  fileStoreAssoPerm = "assoPerm",
#'                  storeCountsPerm = TRUE, 
#'                  fileStoreCountsPerm = c("countsPerm1", "countsPerm2"),
#'                  append = FALSE, seed = 123456)
#'   
#'   # Run netcompare using the stored permutation count matrices 
#'   # (association matrices are still computed within netCompare):
#'   amgut_comp1 <- netCompare(amgut_props, permTest = TRUE, nPerm = 100L, 
#'                             fileLoadCountsPerm = c("countsPerm1", 
#'                                                    "countsPerm2"),
#'                             seed = 123456)
#'                             
#'   # Run netcompare using the stored permutation association matrices:
#'   amgut_comp2 <- netCompare(amgut_props, permTest = TRUE, nPerm = 100L, 
#'                             fileLoadAssoPerm = "assoPerm")
#'   
#'   summary(amgut_comp1)
#'   summary(amgut_comp2)
#'   all.equal(amgut_comp1$properties, amgut_comp2$properties)
#'   
#'   # Run diffnet using the stored permutation count matrices in diffnet()
#'   diff1 <- diffnet(amgut_net, diffMethod = "permute", nPerm = 100L, 
#'                   fileLoadCountsPerm = c("countsPerm1", "countsPerm2"))
#'                   
#'   # Run diffnet using the stored permutation association matrices 
#'   diff2 <- diffnet(amgut_net, diffMethod = "permute", nPerm = 100L, 
#'                   fileLoadAssoPerm = "assoPerm")
#'                  
#'  #plot(diff1)
#'  #plot(diff2)
#'  # Note: Networks are empty (no significantly different associations) 
#'  # for only 100 permutations
#' }
#' @import foreach doSNOW filematrix
#' @importFrom stats sd
#' @importFrom WGCNA randIndex
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @export

createAssoPerm <- function(x,
                           computeAsso = TRUE,
                           nPerm = 1000L,
                           cores = 1L,
                           seed = NULL, 
                           permGroupMat = NULL,
                           fileStoreAssoPerm = "assoPerm",
                           append = TRUE,
                           storeCountsPerm = FALSE,
                           fileStoreCountsPerm = c("countsPerm1", 
                                                   "countsPerm2"),
                           logFile = NULL, 
                           verbose = TRUE) {
  
  # Check input arguments
  args_in <- as.list(environment())
  
  args_out <- .checkArgsCreateAP(args_in)
  
  for (i in 1:length(args_out)) {
    assign(names(args_out)[i], args_out[[i]])
  }
  
  #-----------------------------------------------------------------------------
  if (inherits(x, "microNet")) {
    
    # Parameters used for network construction
    parNC <- x$parameters
    
    assoType <- x$assoType
    xgroups <- x$groups
    matchDesign <- x$matchDesign
    twoNets <- x$twoNets
    callNetConstr <- x$call
    
    count1 <- x$countMat1
    count2 <- x$countMat2
    countsJoint <- x$countsJoint
    
    count_norm1 <- x$normCounts1
    count_norm2 <- x$normCounts2
    
  } else { # class=microNetProps
    
    parNC <- x$paramsNetConstruct
    
    assoType <- x$input$assoType
    xgroups <- x$input$groups 
    matchDesign <- x$input$matchDesign
    twoNets <- x$input$twoNets
    callNetConstr <- x$input$call
    
    count1 <- x$input$countMat1
    count2 <- x$input$countMat2
    countsJoint <- x$input$countsJoint
    
    count_norm1 <- x$input$normCounts1
    count_norm2 <- x$input$normCounts2
  }

  distNet <- ifelse(assoType == "dissimilarity", TRUE, FALSE)

  if (!twoNets) {
    stop("Input contains only a single network.")
  }
  
  #---------------------------------------------------------------------------
  if (!is.null(seed)) set.seed(seed)
  
  # create combined data matrix
  if (assoType == "dissimilarity") {
    n1 <- ncol(count1)
    n2 <- ncol(count2)
    n <- n1 + n2
    nVar <- nrow(count1)
    
    xbind <- cbind(count1, count2)
    
  } else {
    if (parNC$jointPrepro) {
      n1 <- nrow(count_norm1)
      n2 <- nrow(count_norm2)
      nVar <- ncol(count_norm1)
      
      xbind <- rbind(count_norm1, count_norm2)
      
    } else {
      n1 <- nrow(count1)
      n2 <- nrow(count2)
      nVar <- ncol(count1)
      
      xbind <- rbind(count1, count2)
    }
    
    n <- n1 + n2
  }
  
  
  #---------------------------------------
  # create matrix with permuted group labels
  
  if (is.null(permGroupMat)) {
    
    if (verbose) {
      message("Create matrix with permuted group labels ... ", appendLF = FALSE)
    }
    
    perm_group_mat <- .getPermGroupMat(n1 = n1, n2 = n2, n = n, nPerm = nPerm, 
                                         matchDesign = matchDesign)
    
    if (verbose) {
      message("Done.")
    }
    
  } else {
    stopifnot(ncol(permGroupMat) == n)
    
    perm_group_mat <- permGroupMat
  }
  
  #---------------------------------------
  # compute and store association matrices
  
  if (computeAsso) {
    
    stopifnot(is.character(fileStoreAssoPerm))
    stopifnot(length(fileStoreAssoPerm) == 1)
    
    if (append) {
      fmat <- suppressWarnings(try(fm.open(filenamebase = fileStoreAssoPerm), 
                                   silent = TRUE))
      
      if (inherits(fmat, "try-error")) {
        fmat <- fm.create(filenamebase = fileStoreAssoPerm, 
                          nrow = (nVar * nPerm), ncol = (2 * nVar))
        
        if (verbose) {
          message("New files '", 
                  paste0(fileStoreAssoPerm, ".bmat and "),
                  paste0(fileStoreAssoPerm, ".desc.txt created. "))
        }
        
        startIndex <- 0
        
      } else {
        fmat.tmp <- as.matrix(fmat)
        close(fmat)
        
        fmat <- fm.create(filenamebase = fileStoreAssoPerm, 
                          nrow = nrow(fmat.tmp) + (nVar * nPerm), 
                          ncol = (2 * nVar))
        
        fmat[1:nrow(fmat.tmp), 1:(2 * nVar)] <- fmat.tmp
        
        startIndex <- nrow(fmat.tmp)
      }
      
    } else {
      fmat <- fm.create(filenamebase = fileStoreAssoPerm, 
                        nrow = (nVar * nPerm), ncol = (2 * nVar))
      startIndex <- 0
      
      if (verbose) {
        message("Files '", 
                paste0(fileStoreAssoPerm, ".bmat and "),
                paste0(fileStoreAssoPerm, ".desc.txt created. "))
      }
    }
    
    close(fmat)
    
    if (storeCountsPerm) {
      stopifnot(is.character(fileStoreCountsPerm))
      stopifnot(length(fileStoreCountsPerm) == 2)
      
      if (append) {
        fmat_counts1 <- 
          suppressWarnings(try(fm.open(filenamebase = fileStoreCountsPerm[1]), 
                               silent = TRUE))
        
        fmat_counts2 <- 
          suppressWarnings(try(fm.open(filenamebase = fileStoreCountsPerm[2]), 
                               silent = TRUE))
        
        if (inherits(fmat_counts1, "try-error") ||  
            inherits(fmat_counts2, "try-error")) {
          fmat_counts1 <- fm.create(filenamebase = fileStoreCountsPerm[1], 
                                    nrow = (n1 * nPerm), ncol = nVar)
          
          fmat_counts2 <- fm.create(filenamebase = fileStoreCountsPerm[2], 
                                    nrow = (n2 * nPerm), ncol = nVar)
          
          if (verbose) {
            message("New files '", 
                    paste0(fileStoreCountsPerm[1], ".bmat, "),
                    paste0(fileStoreCountsPerm[1], ".desc.txt, "),
                    paste0(fileStoreCountsPerm[2], ".bmat, and "),
                    paste0(fileStoreCountsPerm[2], ".desc.txt created. "))
          }
          
          startIndex_counts1 <- startIndex_counts2 <- 0
          
        } else {
          
          fmat_counts1.tmp <- as.matrix(fmat_counts1)
          fmat_counts2.tmp <- as.matrix(fmat_counts2)
          close(fmat_counts1)
          close(fmat_counts2)
          
          fmat_counts1 <- fm.create(filenamebase = fileStoreCountsPerm[1], 
                                    nrow = nrow(fmat_counts1.tmp) + (n1 * nPerm), 
                                    ncol = nVar)
          
          fmat_counts2 <- fm.create(filenamebase = fileStoreCountsPerm[2], 
                                    nrow = nrow(fmat_counts2.tmp) + (n2 * nPerm), 
                                    ncol = nVar)
          
          fmat_counts1[1:nrow(fmat_counts1.tmp), 1:nVar] <- fmat_counts1.tmp
          fmat_counts2[1:nrow(fmat_counts2.tmp), 1:nVar] <- fmat_counts2.tmp
          
          startIndex_counts1 <- nrow(fmat_counts1.tmp)
          startIndex_counts2 <- nrow(fmat_counts2.tmp)
        }
        
      } else {
        fmat_counts1 <- fm.create(filenamebase = fileStoreCountsPerm[1], 
                                  nrow = (n1 * nPerm), ncol = nVar)
        
        fmat_counts2 <- fm.create(filenamebase = fileStoreCountsPerm[2], 
                                  nrow = (n2 * nPerm), ncol = nVar)
        
        startIndex_counts1 <- startIndex_counts2 <- 0
        
        if (verbose) {
          message("Files '", 
                  paste0(fileStoreCountsPerm[1], ".bmat, "),
                  paste0(fileStoreCountsPerm[1], ".desc.txt, "),
                  paste0(fileStoreCountsPerm[2], ".bmat, and "),
                  paste0(fileStoreCountsPerm[2], ".desc.txt created. "))
        }
      }
      
      close(fmat_counts1)
      close(fmat_counts2)
    }
    
    if (!is.null(seed)) {
      seeds <- sample.int(1e8, size = nPerm)
    } else {
      seeds <- NULL
    }
    
    if (cores > 1) {
      if (parallel::detectCores() < cores) cores <- parallel::detectCores()
      
      if (verbose) {
        message("Starting socket cluster to compute permutation ", 
                "associations in parallel ... ", 
                appendLF = FALSE)
      }
      
      cl <- parallel::makeCluster(cores, outfile = "")
      registerDoSNOW(cl)
      '%do_or_dopar%' <- get('%dopar%')
      
      if (verbose) {
        message("Done.")
      }
      
    } else {
      if (verbose) {
        message("Compute permutation associations ... ")
      }
      '%do_or_dopar%' <- get('%do%')
    }
    
    if (verbose) {
      pb<-txtProgressBar(0, nPerm, style=3)
      
      progress<-function(n) {
        setTxtProgressBar(pb,n)
      }
      
      opts <- list(progress=progress)
    } else {
      opts <- list()
    }
    
    if (!is.null(logFile)) cat("", file=logFile, append=FALSE)
    
    p <- NULL
    propsPerm <- foreach(
      p = 1:nPerm,
      .packages = c(
        "WGCNA",
        "SPRING",
        "SpiecEasi",
        "ccrepe",
        "vegan",
        "LaplacesDemon",
        "propr",
        "DESeq2",
        "filematrix"
      ),
      .export = c(".calcAssociation", "cclasso", "gcoda"),
      .options.snow = opts
    ) %do_or_dopar% {
      
      if (!is.null(logFile)) {
        cat(paste("iteration", p,"\n"),
            file=logFile, append=TRUE)
      }
      
      if (verbose) progress(p)
      
      if (!is.null(seed)) set.seed(seeds[p])
      
      if (assoType == "dissimilarity") {
        count1.tmp <- xbind[ ,which(perm_group_mat[p, ] == 1)]
        count2.tmp <- xbind[ ,which(perm_group_mat[p, ] == 2)]
      } else {
        count1.tmp <- xbind[which(perm_group_mat[p, ] == 1), ]
        count2.tmp <- xbind[which(perm_group_mat[p, ] == 2), ]
      }
      
      if (!parNC$jointPrepro) {
        # zero treatment and normalization necessary if
        # in network construction two count matrices 
        # were given or dissimilarity network is created
        
        suppressMessages(
          count1.tmp <- .zeroTreat(countMat = count1.tmp, 
                                   zeroMethod = parNC$zeroMethod,
                                   zeroParam = parNC$zeroPar, 
                                   needfrac = parNC$needfrac,
                                   needint = parNC$needint, 
                                   verbose = FALSE))
        
        suppressMessages(
          count2.tmp <- .zeroTreat(countMat = count2.tmp, 
                                   zeroMethod = parNC$zeroMethod,
                                   zeroParam = parNC$zeroPar, 
                                   needfrac = parNC$needfrac,
                                   needint = parNC$needint, 
                                   verbose = FALSE))
        
        suppressMessages(
          count1.tmp <- .normCounts(countMat = count1.tmp, 
                                    normMethod = parNC$normMethod,
                                    normParam = parNC$normPar, 
                                    zeroMethod = parNC$zeroMethod,
                                    needfrac = parNC$needfrac, 
                                    verbose = FALSE))
        
        suppressMessages(
          count2.tmp <- .normCounts(countMat = count2.tmp, 
                                    normMethod = parNC$normMethod,
                                    normParam = parNC$normPar, 
                                    zeroMethod = parNC$zeroMethod,
                                    needfrac = parNC$needfrac, 
                                    verbose = FALSE))
      }
      
      if (storeCountsPerm) {
        fmat_counts1 <- fm.open(filenamebase = fileStoreCountsPerm[1])
        fmat_counts2 <- fm.open(filenamebase = fileStoreCountsPerm[2])
        
        fmat_counts1[startIndex_counts1 + (p-1) * n1 + (1:n1), 
                     1:nVar] <- count1.tmp
        
        fmat_counts2[startIndex_counts2 + (p-1) * n2 + (1:n2), 
                     1:nVar] <- count2.tmp
        
        close(fmat_counts1)
        close(fmat_counts2)
      }
      
      assoMat1.tmp <- .calcAssociation(count1.tmp,
                                       measure = parNC$measure,
                                       measurePar = parNC$measurePar,
                                       verbose = FALSE)$assoMat
      assoMat2.tmp <- .calcAssociation(count2.tmp,
                                       measure = parNC$measure,
                                       measurePar = parNC$measurePar,
                                       verbose = FALSE)$assoMat
      
      fmat <- fm.open(filenamebase = fileStoreAssoPerm)
      
      fmat[startIndex + (p-1) * nVar + (1:nVar), 
           1:nVar] <- assoMat1.tmp
      fmat[startIndex + (p-1) * nVar + (1:nVar), 
           nVar + (1:nVar)] <- assoMat2.tmp
      
      close(fmat)
    }
    
    if (verbose) {
      close(pb)
      message("Done.")
    }
    
    
    if (cores > 1) {
      if (verbose) {
        message("Stopping socket cluster ... ", appendLF = FALSE)
      }
      parallel::stopCluster(cl)
      if (verbose) {
        message("Done.")
      }
    } 
    
  }
  
  invisible(perm_group_mat)
}

# ===== End R/createAssoPerm.R =====

# ===== Begin R/diffnet.R =====

#' @title Constructing Differential Networks for Microbiome Data
#'
#' @description Constructs a differential network for objects of class
#'   \code{microNet}. Three methods for identifying differentially associated
#'   taxa are provided: Fisher's z-test, permutation test, discordant method.
#'
#' @details \strong{Permutation procedure:}\cr
#'   The null hypothesis of these tests is defined as
#'   \deqn{H_0: a1_ij - a2_ij = 0,} where \eqn{a1_ij} and \eqn{a2_ij} denote the
#'   association between taxon i and j in group 1 and 2, respectively.\cr
#'   To generate a sampling distribution of the differences under \eqn{H_0},
#'   the group labels are randomly reassigned to the samples while the group
#'   sizes are kept. The associations are then re-estimated for each permuted
#'   data set. The p-values are calculated as the proportion of
#'   "permutation-differences" being larger than the observed difference. A
#'   pseudo-count is added to the numerator and denominator in order to avoid
#'   zero p-values. The p-values should be adjusted for multiple testing.
#'
#' @param x an object of class \code{microNet} (returned by 
#'   \code{\link{netConstruct}}).
#' @param diffMethod character string indicating the method used for determining
#'   differential associations. Possible values are \code{"permute"} (default)
#'   for performing permutation tests according to \cite{Gill et al. (2010)},
#'   \code{"discordant"}, which calls \code{\link[discordant]{discordantRun}}
#'   \cite{(Siska and Kechris, 2016)}, and \code{"fisherTest"} for Fisher's
#'   z-test \cite{(Fisher , 1992)}.
#' @param discordThresh numeric value in [0,1].
#'   Only used for the discordant method. Specifies
#'   a threshold for the posterior probability that a pair of
#'   taxa is differentially correlated between the groups. Taxa pairs with a
#'   posterior above this threshold are connected in the network. Defaults to
#'   0.8.
#' @param n1,n2 integer giving the sample sizes of the two data sets used for 
#'   network construction. Needed for Fisher's z-test if association matrices 
#'   instead of count matrices were used for network construction.
#' @param fisherTrans logical. If \code{TRUE} (default), Fisher-transformed
#'   correlations are used for permutation tests.
#' @param nPerm integer giving the number of permutations for the permutation
#'   tests. Defaults to 1000L.
#' @param permPvalsMethod character indicating the method used for determining
#'   p-values for permutation tests. Currently, "pseudo" is the only available
#'   option (see details).
#' @param cores integer indicating the number of CPU cores used for
#'   permutation tests. If cores > 1, the tests are performed parallel.
#'   Is limited to the number of available CPU cores determined by
#'   \code{\link[parallel]{detectCores}}. Defaults to 1L (no parallelization).
#' @param verbose logical. If \code{TRUE} (default), progress messages are shown.
#' @param logFile a character string defining the name of a log file, which is
#'   created when permutation tests are conducted (therein the current iteration
#'   numbers are stored). Defaults to \code{NULL} so that no file is created.
#' @param seed integer giving a seed for reproducibility of the results.
#' @param alpha numeric value between 0 and 1 giving the significance level.
#'   Significantly different correlations are connected in the network. Defaults
#'   to 0.05.
#' @param adjust character indicating the method used for multiple testing
#'   adjustment for the tests for differentially correlated pairs of taxa.
#'   Possible values are "lfdr" (default) for local
#'   false discovery rate correction (via \code{\link[fdrtool]{fdrtool}}),
#'   "adaptBH" for the adaptive Benjamini-Hochberg method \cite{(Benjamini and
#'   Hochberg, 2000)}, or one of the methods provided by
#'   \code{\link[stats]{p.adjust}}.
#' @param lfdrThresh defines a threshold for the local fdr if "lfdr" is chosen
#'   as method for multiple testing correction. Defaults to 0.2 meaning
#'   that correlations with a corresponding local fdr less than or equal to 0.2
#'   are identified as significant.
#' @param trueNullMethod character indicating the method used for estimating the
#'   proportion of true null hypotheses from a vector of p-values. Used for the
#'   adaptive Benjamini-Hochberg method for multiple testing adjustment (chosen
#'   by \code{adjust = "adaptBH"}). Accepts the provided options of the
#'   \code{method} argument of \code{\link[limma]{propTrueNull}}: "convest"
#'   (default), "lfdr", "mean", and "hist". Can alternatively be "farco" for
#'   the "iterative plug-in method" proposed by \cite{Farcomeni (2007)}.
#' @param pvalsVec vector with p-values used for permutation tests. Can be used
#'   for performing another method for multiple testing adjustment without
#'   executing the complete permutation process again. See the example.
#' @param fileLoadAssoPerm character giving the name (without extension) 
#'   or path of the file storing the "permuted" association/dissimilarity 
#'   matrices that have been exported by setting \code{storeAssoPerm} to 
#'   \code{TRUE}. Only used for permutation tests. Set to \code{NULL} if no 
#'   existing associations should be used.
#' @param fileLoadCountsPerm character giving the name (without extension) 
#'   or path of the file storing the "permuted" count matrices that have been 
#'   exported by setting \code{storeCountsPerm} to \code{TRUE}. 
#'   Only used for permutation tests, and if \code{fileLoadAssoPerm = NULL}. 
#'   Set to \code{NULL} if no existing count matrices should be used.
#' @param storeAssoPerm logical indicating whether the association (or
#'   dissimilarity) matrices for the permuted data should be stored in a file.
#'   The filename is given via \code{fileStoreAssoPerm}. If \code{TRUE}, 
#'   the computed "permutation" association/dissimilarity matrices can be reused
#'   via \code{fileLoadAssoPerm} to save runtime. Defaults to \code{FALSE}.
#' @param fileStoreAssoPerm character giving the file name to store a matrix
#'   containing a matrix with associations/dissimilarities for the permuted 
#'   data. Can also be a path.
#' @param storeCountsPerm logical indicating whether the permuted count matrices
#'   should be stored in an external file. Defaults to \code{FALSE}.
#' @param fileStoreCountsPerm character vector with two elements giving the 
#'   names of two files storing the permuted count matrices belonging to the 
#'   two groups.
#' @param assoPerm only needed for output generated with NetCoMi v1.0.1! A 
#'   list with two elements used for the permutation procedure.
#'   Each entry must contain association matrices for \code{"nPerm"}
#'   permutations. This can be either the \code{"assoPerm"} value as part of the
#'   output returned by \code{diffnet} or \code{\link{netCompare}}. See
#'   the example.
#' @return The function returns an object of class \code{diffnet}. Depending on
#'   the performed test method, the output contains the following
#'   elements:\cr\cr
#'   \strong{Permutation tests:}
#'   \tabular{ll}{
#'   \code{diffMat}\tab matrix with absolute differences of associations that are
#'   significantly different from zero; optional adjacency matrix\cr
#'   \code{diffAdjustMat}\tab matrix with absolute differences of associations 
#'   that are significantly different from zero (after multiple testing 
#'   correction); optional adjacency matrix\cr
#'   \code{pvalsVec}\tab vector with p-values\cr
#'   \code{pAdjustVec}\tab vector with adjusted p-values\cr
#'   \code{pvalsMat}\tab matrix with p-values\cr
#'   \code{pAdjustMat}\tab matrix with adjusted p-values\cr
#'   \code{testStatData}\tab vector with test statistics (absolute differences 
#'   of associations) for the original data\cr
#'   \code{testStatPerm}\tab matrix with test statistics (absolute differences 
#'   of associations) for the permuted data\cr
#'   \code{assoMat1,assoMat2}\tab matrices with estimated associations (of the
#'   original data)}
#'   \strong{Discordant:}
#'   \tabular{ll}{
#'   \code{assoMat1,assoMat2}\tab matrices with estimated correlations\cr
#'   \code{diffMat}\tab adjacency matrix (absolute difference of correlations)\cr
#'   \code{classMat}\tab matrix with classes assigned to a taxa pair\cr
#'   \code{diffProbs}\tab matrix with posterior probabilities that a taxa pair
#'   is differentially correlated between the groups}
#'   \strong{Fisher's z-test:}
#'   \tabular{ll}{
#'   \code{diffMat}\tab matrix with absolute differences of associations that are
#'   significantly different from zero; optional adjacency matrix\cr
#'   \code{diffAdjustMat}\tab matrix with absolute differences of associations 
#'   that are significantly different from zero (after multiple testing 
#'   correction); optional adjacency matrix\cr
#'   \code{pvalsVec}\tab vector with p-values\cr
#'   \code{pAdjustVec}\tab vector with adjusted p-values\cr
#'   \code{pvalsMat}\tab matrix with p-values\cr
#'   \code{pAdjustMat}\tab matrix with adjusted p-values\cr
#'   \code{assoMat1,assoMat2}\tab matrices with estimated associations (of the
#'   original data)}
#'
#' @example man-roxygen/examples/diffnet_ex.R
#'
#' @seealso \code{\link{plot.diffnet}}
#' @references 
#'   Benjamini Y, Hochberg Y (2000). “On the adaptive control of the false 
#'   discovery rate in multiple testing with independent statistics.” 
#'   \emph{Journal of Educational and Behavioral Statistics}, 25(1), 60–83.\cr\cr
#'   Siska C, Kechris K (2016). discordant: The Discordant Method: A Novel 
#'   Approach for Differential Correlation. R package version 1.2.0, 
#'   https://github.com/siskac/discordant.\cr\cr
#'   Farcomeni A (2007). “Some results on the control of the false discovery 
#'   rate under dependence.” \emph{Scandinavian Journal of Statistics}, 
#'   34(2), 275–297.\cr\cr
#'   Fisher RA (1992). “Statistical methods for research workers.” 
#'   \emph{Breakthroughs in Statistics}, 66–70. Springer.\cr\cr
#'   Gill R, Datta S, Datta S (2010). “A statistical framework for differential 
#'   network analysis from microarray data.” \emph{BMC Bioinformatics}, 11, 95.
#'   
#' @importFrom Biobase ExpressionSet
#' @importFrom Rdpack reprompt
#' @importFrom stats p.adjust.methods
#' @importFrom stats pnorm
#' @export

diffnet <- function(x,
                    diffMethod = "permute",
                    discordThresh = 0.8,
                    n1 = NULL,
                    n2 = NULL,
                    fisherTrans = TRUE,
                    nPerm = 1000L,
                    permPvalsMethod = "pseudo",
                    cores = 1L,
                    verbose = TRUE,
                    logFile = NULL,
                    seed = NULL,
                    alpha = 0.05,
                    adjust = "lfdr",
                    lfdrThresh = 0.2,
                    trueNullMethod = "convest",
                    pvalsVec = NULL,
                    fileLoadAssoPerm  = NULL,
                    fileLoadCountsPerm = NULL,
                    storeAssoPerm = FALSE,
                    fileStoreAssoPerm = "assoPerm",
                    storeCountsPerm = FALSE,
                    fileStoreCountsPerm = c("countsPerm1", "countsPerm2"),
                    assoPerm = NULL) {

  # Check input arguments
  argsIn <- as.list(environment())
  
  if (verbose) message("Checking input arguments ... \n", appendLF = FALSE)

  argsOut <- .checkArgsDiffnet(argsIn)
  
  for (i in 1:length(argsOut)) {
    assign(names(argsOut)[i], argsOut[[i]])
  }
  
  if (verbose) message("Done.")
  
  #-----------------------------------------------------------------------------

  countMat1 <- x$countMat1
  countMat2 <- x$countMat2
  countsJoint <- x$countsJoint
  
  normCounts1 <- x$normCounts1
  normCounts2 <- x$normCounts2
  
  assoMat1 <- x$assoEst1
  assoMat2 <- x$assoEst2
  
  if (is.null(n1)) {
    n1 <- nrow(x$normCounts1)
    n2 <- nrow(x$normCounts2)
  }
  
  if (diffMethod == "discordant") {
    
    if (!requireNamespace("discordant", quietly = TRUE)) {
      
      message("Installing missing package 'discordant' ...")
      
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        utils::install.packages("BiocManager")
      }
      
      BiocManager::install("discordant", dependencies = TRUE)
      message("Done.")
      
      message("Check whether installed package can be loaded ...")
      requireNamespace("discordant")
      message("Done.")
    }
    
    if (!is.null(seed)) set.seed(seed)
    
    if (is.null(countsJoint)) {
      combMat <- rbind(countMat1, countMat2)
    } else {
      combMat <- countsJoint
    }
    
    # Create object of class ExpressionSet
    x_expr <- Biobase::ExpressionSet(assayData = t(combMat))
    
    groups <- c(rep(1, nrow(normCounts1)), rep(2, nrow(normCounts2)))
    
    # Transform correlation matrices to vectors
    lowtri <- lower.tri(assoMat1, diag = FALSE)
    corrVector1 <- assoMat1[lowtri]
    corrVector2 <- assoMat2[lowtri]
    vector_names <- .getVecNames(t(assoMat1))
    names(corrVector1) <- vector_names
    names(corrVector2) <- vector_names
    
    # Get classes with probabilities
    discord <- discordant::discordantRun(corrVector1, corrVector2, x_expr)
    
    # Matrix with assigned classes (with highest probabilities)
    classMat <- discord$classMatrix
    classMat[upper.tri(classMat)] <- t(classMat)[upper.tri(t(classMat))]
    diag(classMat) <- 1
    
    # Matrix with probabilities that correlations are different between the groups
    # (equals sum of probabilities for classes 2,3,4,6,7,8)
    diffProbs <- discord$discordPPMatrix
    diffProbs[upper.tri(diffProbs)] <- t(diffProbs)[upper.tri(t(diffProbs))]
    diag(diffProbs) <- 0
    
    diffMat <- abs(assoMat1 - assoMat2)
    diffMat[diffProbs < discordThresh] <- 0
    output <- list(assoMat1 = assoMat1, assoMat2 = assoMat2,
                   diffMat = diffMat, classMat = classMat, 
                   diffProbs = diffProbs)
    
  } else if (diffMethod == "permute") {
    
    matchDesign <- x$matchDesign
    callNetConstr <- x$call
    
    pvalsVecInput <- pvalsVec
    
    if (is.null(pvalsVec)) {
      
      cores <- as.integer(cores)
      
      if (cores > 1) {
        if (parallel::detectCores() < cores) cores <- parallel::detectCores()
      }
      
      permResult <- .permTestDiffAsso(
        countMat1 = countMat1,
        countMat2 = countMat2,
        countsJoint = countsJoint,
        normCounts1 = normCounts1,
        normCounts2 = normCounts2,
        assoMat1 = assoMat1,
        assoMat2 = assoMat2,
        paramsNetConstruct = x$parameters,
        method = "connect.pairs",
        fisherTrans = fisherTrans,
        pvalsMethod = permPvalsMethod,
        adjust = adjust,
        adjust2 = "none",
        alpha = alpha,
        lfdrThresh = lfdrThresh,
        verbose = verbose,
        nPerm = nPerm,
        matchDesign = matchDesign,
        callNetConstr = callNetConstr,
        cores = cores,
        logFile = logFile,
        seed = seed,
        fileLoadAssoPerm = fileLoadAssoPerm,
        fileLoadCountsPerm = fileLoadCountsPerm,
        storeAssoPerm = storeAssoPerm,
        fileStoreAssoPerm = fileStoreAssoPerm,
        storeCountsPerm = storeCountsPerm,
        fileStoreCountsPerm = fileStoreCountsPerm,
        assoPerm = assoPerm
      )
      
      pvalsVec <- permResult$pvalsVec
      pAdjustVec <- permResult$pAdjustVec
      
      testStatData <- permResult$testStatData
      testStatPerm <- permResult$testStatPerm
      
      nExceedsVec <- permResult$nExceedsVec
      
    } else {
      
      # Adjust for multiple testing
      if (verbose & adjust != "none") {
        message("Adjust for multiple testing using '", adjust, "' ... ",
                appendLF = FALSE)
      }
      pAdjustVec <- multAdjust(pvals = pvalsVec, adjust = adjust,
                               trueNullMethod = trueNullMethod, verbose = verbose)
      if (verbose & adjust != "none") message("Done.")
      
      testStatData <- NULL
      testStatPerm <- NULL
      
      nExceedsVec <- NULL
    }
    
    diffMat <- diffAdjustMat <- abs(assoMat1 - assoMat2)
    diffVec <- diffVecAdjust <- diffMat[lower.tri(diffMat)]
    
    # Identify links
    diffVec[pvalsVec > alpha] <- 0
    
    if (adjust == "none") {
      diffVecAdjust <- diffVec
    } else if (adjust == "lfdr") {
      diffVecAdjust[pAdjustVec > lfdrThresh] <- 0
    } else {
      diffVecAdjust[pAdjustVec > alpha] <- 0
    }
    
    diffMat[lower.tri(diffMat)] <- diffVec
    diffMat[upper.tri(diffMat)] <- t(diffMat)[upper.tri(t(diffMat))]
    
    diffAdjustMat[lower.tri(diffAdjustMat)] <- diffVecAdjust
    diffAdjustMat[upper.tri(diffAdjustMat)] <- 
      t(diffAdjustMat)[upper.tri(t(diffAdjustMat))]
    
    pvalsMat <- diffMat
    pvalsMat[lower.tri(pvalsMat)] <- pvalsVec
    pvalsMat[upper.tri(pvalsMat)] <- t(pvalsMat)[upper.tri(t(pvalsMat))]
    
    pAdjustMat <- diffMat
    pAdjustMat[lower.tri(pAdjustMat)] <- pAdjustVec
    pAdjustMat[upper.tri(pAdjustMat)] <- t(pAdjustMat)[upper.tri(t(pAdjustMat))]
    
    output = list()
    
    output[["diffMat"]] <- diffMat
    output[["diffAdjustMat"]] <- diffAdjustMat
    
    output[["pvalsVec"]] <- pvalsVec
    output[["pAdjustVec"]] <- pAdjustVec
    #output[["nExceedsVec"]] <- nExceedsVec
    
    output[["pvalsMat"]] <- pvalsMat
    output[["pAdjustMat"]] <- pAdjustMat
    
    output[["testStatData"]] <- testStatData
    output[["testStatPerm"]] <- testStatPerm
    
    output[["assoMat1"]] <- assoMat1
    output[["assoMat2"]] <- assoMat2
    
  }else { #Fisher's z-test
    
    assoVec1 <- as.vector(assoMat1[lower.tri(assoMat1)])
    assoVec2 <- as.vector(assoMat2[lower.tri(assoMat2)])
    
    assoVec1[assoVec1 == 1] <- 0.9999
    assoVec2[assoVec2 == 1] <- 0.9999
    assoVec1[assoVec1 == -1] <- -0.9999
    assoVec2[assoVec2 == -1] <- -0.9999
    
    z1 <- atanh(assoVec1)
    z2 <- atanh(assoVec2)
    
    diff_z <- (z1 - z2)/sqrt(1/(n1 - 3) + (1/(n2 - 3)))
    
    pvalsVec <- 2 * (1 - pnorm(abs(diff_z)))
    
    # Adjust for multiple testing
    if (verbose & adjust != "none") {
      message("Adjust for multiple testing using '", adjust, "' ... ",
              appendLF = FALSE)
    }
    
    pAdjustVec <- multAdjust(pvals = pvalsVec, adjust = adjust,
                             trueNullMethod = trueNullMethod, verbose = verbose)
    
    if (verbose & adjust != "none") message("Done.")
    
    diffMat <- diffAdjustMat <- abs(assoMat1 - assoMat2)
    diag(diffMat) <- diag(diffAdjustMat) <- 0
    
    diffVec <- diffVecAdjust <- diffMat[lower.tri(diffMat)]
    
    diffVec[pvalsVec > alpha] <- 0
    
    # Identify links
    if (adjust == "none") {
      diffVecAdjust <- diffVec
      
    } else if (adjust == "lfdr") {
      diffVecAdjust[pAdjustVec > lfdrThresh] <- 0
    } else {
      diffVecAdjust[pAdjustVec > alpha] <- 0
    }
    
    diffMat[lower.tri(diffMat)] <- diffVec
    diffMat[upper.tri(diffMat)] <- t(diffMat)[upper.tri(t(diffMat))]
    
    diffAdjustMat[lower.tri(diffAdjustMat)] <- diffVecAdjust
    diffAdjustMat[upper.tri(diffAdjustMat)] <- 
      t(diffAdjustMat)[upper.tri(t(diffAdjustMat))]
    
    
    pvalsMat <- diffMat
    pvalsMat[lower.tri(pvalsMat)] <- pvalsVec
    pvalsMat[upper.tri(pvalsMat)] <- t(pvalsMat)[upper.tri(t(pvalsMat))]
    
    pAdjustMat <- diffMat
    pAdjustMat[lower.tri(pAdjustMat)] <- pAdjustVec
    pAdjustMat[upper.tri(pAdjustMat)] <- t(pAdjustMat)[upper.tri(t(pAdjustMat))]
    
    output <- list()
    
    output[["diffMat"]] <- diffMat
    
    output[["diffAdjustMat"]] <- diffAdjustMat
    
    output[["pvalsVec"]] <- pvalsVec
    output[["pAdjustVec"]] <- pAdjustVec
    #output[["nExceedsVec"]] <- nExceedsVec
    
    output[["pvalsMat"]] <- pvalsMat
    output[["pAdjustMat"]] <- pAdjustMat
    
    output[["assoMat1"]] <- assoMat1
    output[["assoMat2"]] <- assoMat2
    
  }
  
  if (verbose) {
    
    if (diffMethod == "discordant") {
      if (all(diffMat == 0)) {
        message("No differential associations detected.")
      }
      
    } else { # Fisher test or permutation test
      
      if (adjust == "none") {
        if (all(diffMat == 0)) {
          message("No significant differential associations detected.")
        }
      } else {
        if (all(diffAdjustMat == 0)) {
          message("No significant differential associations detected ", 
                  "after multiple testing adjustment.")
        }
      }
    }
  }

  output[["groups"]] <- x$groups
  output[["diffMethod"]] <- diffMethod
  output[["adjusted"]] <- adjust
  output[["call"]] <- match.call()
  
  class(output) <- "diffnet"
  
  return(output)
}






# ===== End R/diffnet.R =====

# ===== Begin R/dot-boottest.R =====

#' @title Bootstrap Procedure for Testing Statistical Significance of
#'   Correlation Values
#'
#' @description Statistical significance of correlations between pairs of
#'   taxonomic units is tested using a bootstrap procedure as proposed by
#'   \cite{Friedman and Alm (2012)}.
#'
#' @param countMat matrix containing microbiome data (read counts) for which
#'   the correlations are calculated (rows represent samples, columns represent
#'   taxa)
#' @param assoMat matrix containing associations that have been estimated for
#'   \code{countMat}.
#' @param nboot number of bootstrap samples.
#' @param measure character specifying the method used for computing the
#'   associations between taxa.
#' @param measurePar list with parameters passed to the function for computing
#'   associations/dissimilarities. See details for the respective functions.
#' @param cores number of CPU cores used for parallelization.
#' @param logFile character defining a log file, where the number of iteration
#'   is stored. If NULL, no log file is created. wherein the current iteration
#'   numbers are stored.
#' @param verbose logical; if \code{TRUE}, the iteration numbers are printed to
#'   the R console
#' @param seed an optional seed for reproducibility of the results.
#' @param assoBoot list with bootstrap association matrices.
#' @return \tabular{ll}{ \code{pvals}\tab calculated p-values\cr
#'   \code{corrMat}\tab estimated correlation matrix}
#' @references
#'   Friedman J, Alm EJ (2012). “Inferring Correlation Networks from Genomic 
#'   Survey Data.” \emph{PLoS Computational Biology}, 8, e1002687.
#' @keywords internal

.boottest <- function(countMat, assoMat, nboot = 1000, measure, measurePar,
                      cores = 4, logFile = NULL, verbose = TRUE, seed = NULL, 
                      assoBoot = NULL) {
  
  if (!is.null(assoBoot) && !is.list(assoBoot) && assoBoot == TRUE) {
    returnAB <- TRUE
  } else {
    returnAB <- FALSE
  }
  
  if (is.null(assoBoot) || !is.list(assoBoot)) {

    if (!is.null(seed)) {
      seeds <- sample.int(1e8, size = nboot)
    } else {
      seeds <- NULL
    }
    
    if (cores > 1) {
      if (parallel::detectCores() < cores) cores <- parallel::detectCores()
      
      cl <- parallel::makeCluster(cores, outfile = "")
      
      doSNOW::registerDoSNOW(cl)
      
      '%do_or_dopar%' <- get('%dopar%')
      
    } else {
      '%do_or_dopar%' <- get('%do%')
    }
    
    if (verbose %in% 2:3) {
      message("")
      pb <- utils::txtProgressBar(0, nboot, style=3)
      progress <- function(n) {
        utils::setTxtProgressBar(pb,n)
      }
      opts <- list(progress=progress)
    } else {
      opts <- list()
    }
    
    if (!is.null(logFile)) cat("", file = logFile, append = FALSE)
    
    #---------------------------------------------------------------------------
    
    b <- NULL
    
    # Run foreach
    
    assoBoot <- foreach(
      b = 1:nboot,
      .packages = c("gtools", "vegan", "LaplacesDemon"),
      .export = c(
        ".calcAssociation",
        "sparcc",
        "cclasso",
        "cclasso.sub",
        "gcoda"
      ),
      .options.snow = opts
    ) %do_or_dopar% {
      
      if (!is.null(seed)) set.seed(seeds[b])
      
      if (verbose %in% 2:3) progress(b)
      
      if (!is.null(logFile)) {
        cat(paste("Iteration", b,"\n"), file=logFile,
            append=TRUE)
      }
      
      count.tmp <- sapply(1:ncol(countMat), function(i) {
        ind <- sample(1:nrow(countMat), nrow(countMat),
                      replace = TRUE)
        countMat[ind, i]
      })
      colnames(count.tmp) <- colnames(countMat)
      
      assoMat.tmp <- .calcAssociation(countMat = count.tmp,
                                      measure = measure,
                                      measurePar = measurePar,
                                      verbose = 0)$assoMat
      
      assoMat.tmp
    }
    #---------------------------------------------------------------------------
    
    if (verbose %in% 2:3) close(pb)
    
    if (cores > 1) parallel::stopCluster(cl)
  }
  
  # create matrices with logicals if bootstrap associations are at least as
  # extreme as associatins of original data
  sample.greater <- lapply(assoBoot, function(x) abs(x) >= abs(assoMat))

  # p values are proportion of associations that are greater or equal
  pvals <- (Reduce('+', sample.greater) + 1) / (nboot + 1)
  dimnames(pvals) <- list(colnames(countMat), colnames(countMat))

  if (returnAB) {
    out <- list(pvals = pvals, assoBoot = assoBoot)
  } else {
    out <- list(pvals = pvals)
  }
  
  return(out)
}






# ===== End R/dot-boottest.R =====

# ===== Begin R/dot-calcAssociation.R =====

#' @title Compute associations between taxa
#'
#' @description Computes associations between taxa or distances between subjects
#'   for a given read count matrix
#'
#' @param countMat numeric read count matrix, where rows are samples and columns
#'   are OTUs/taxa.
#' @param measure character giving the measure used for estimating associations
#'   or dissimilarities
#' @param measurePar optional list with parameters passed to the function for
#'   estimating associations/dissimilarities
#' @param verbose if \code{TRUE}, progress messages are returned.
#'
#' @importFrom stats cor
#' @importFrom WGCNA bicor
#' @importFrom SpiecEasi spiec.easi sparseiCov getOptCov getRefit symBeta
#'   getOptBeta sparcc getOptInd prec2cov
#' @importFrom SPRING SPRING
#' @importFrom vegan vegdist
#' @import mixedCCA
#' @keywords internal 

.calcAssociation <- function(countMat, measure, measurePar, verbose) {
  
  if (measure == "pearson") {
    
    if (is.null(measurePar$use)) measurePar$use <- "complete.obs"
    
    measureOut <- stats::cor(countMat, use = measurePar$use, method = "pearson")
    assoMat <- measureOut
    
  } else if (measure == "spearman") {
    
    if (is.null(measurePar$use)) measurePar$use <- "complete.obs"
    
    measureOut <- stats::cor(countMat, use = measurePar$use, method = "spearman")
    assoMat <- measureOut
    
  } else if (measure == "bicor") {
    
    measurePar$x <- countMat
    measurePar$verbose <- ifelse(verbose == 3, 1, 0)
    if (verbose == 3) {
      message("")
    }
    measureOut <- do.call(WGCNA::bicor, measurePar)
    assoMat <- measureOut
    
  } else if (measure == "sparcc") {
    
    if (is.null(measurePar$inner_iter)) measurePar$inner_iter <- 20
    if (is.null(measurePar$th)) measurePar$th <- 0.1
    if (is.null(measurePar$iter)) measurePar$iter <- 100
    
    measureOut <- SpiecEasi::sparcc(countMat,
                                 inner_iter = measurePar$inner_iter,
                                 th = measurePar$th,
                                 iter = measurePar$iter)
    assoMat <- measureOut$Cor
    
    colnames(assoMat) <- rownames(assoMat) <- colnames(countMat)
    
  } else if (measure == "cclasso") {
    
    measurePar$x <- countMat
    measurePar$counts <- FALSE
    measurePar$pseudo <- 0
    
    measurePar$verbose <- ifelse(verbose == 3, TRUE, FALSE)
    if (verbose == 3) {
      message("")
    }
    
    measureOut <- do.call("cclasso", measurePar)
    assoMat <- measureOut$cor.w
    
  } else if (measure %in% c("reboot", "ccrepe")) {
    
    measurePar$x <- countMat
    measurePar$verbose <- ifelse(verbose == 3, TRUE, FALSE)
    if (verbose == 3) {
      message("")
    }
    
    if (is.null(measurePar$sim.score.args)) {
      measurePar$sim.score.args <- list(method = "pearson")
    }
    
    measureOut <- do.call(ccrepe::ccrepe, measurePar)
    assoMat <- measureOut$sim.score
    diag(assoMat) <- 1
    
  } else if (measure == "spieceasi") {
    
    if (!is.null(measurePar$symBetaMode)) {
      symBetaMode <- measurePar$symBetaMode
      measurePar$symBetaMode <- NULL
    } else {
      symBetaMode <- "ave"
    }
    
    measurePar$data <- countMat
    
    if (is.null(measurePar$method)) measurePar$method <- "mb"
    
    if (verbose == 3) {
      measurePar$verbose <- TRUE
      message("")
    } else {
      measurePar$verbose <- FALSE
    }
    
    measureOut <- do.call(SpiecEasi::spiec.easi, measurePar)
    
    if (measurePar$method == "glasso") {
      secor <- stats::cov2cor(as.matrix(getOptCov(measureOut)))
      assoMat <- secor * SpiecEasi::getRefit(measureOut)
      
    } else if (measurePar$method == "mb") {
      assoMat <- SpiecEasi::symBeta(SpiecEasi::getOptBeta(measureOut), 
                                    mode = symBetaMode)
      
    } else if (measurePar$method == "slr") {
      icov <- measureOut$est$icov[[SpiecEasi::getOptInd(measureOut)]]
      secor <- cov2cor(SpiecEasi::prec2cov(icov))
      assoMat <- as.matrix(secor * SpiecEasi::getRefit(measureOut))
      
    } else {
      stop("SpiecEasi method not supported.")
    }
    
    assoMat <- as.matrix(assoMat)
    
    colnames(assoMat) <- rownames(assoMat) <- colnames(countMat)
    diag(assoMat) <- 1
    
  } else if (measure == "spring") {
    
    if (!is.null(measurePar$symBetaMode)) {
      symBetaMode <- measurePar$symBetaMode
      measurePar$symBetaMode <- NULL
    } else {
      symBetaMode <- "ave"
    }
    
    measurePar$data <- countMat
    
    if (is.null(measurePar$lambdaseq)) measurePar$lambdaseq <- "data-specific"
    
    if (is.null(measurePar$ncores)) measurePar$ncores <- 1

    if (verbose == 3) {
      measurePar$verbose <- TRUE
      message("")
    } else {
      measurePar$verbose <- FALSE
    }
    
    measureOut <- do.call(SPRING::SPRING, measurePar)
    
    opt.K <- measureOut$output$stars$opt.index
    
    assoMat <- as.matrix(SpiecEasi::symBeta(measureOut$output$est$beta[[opt.K]],
                                            mode = symBetaMode))
    
    colnames(assoMat) <- rownames(assoMat) <- colnames(countMat)
    diag(assoMat) <- 1
    
  } else if (measure == "gcoda") {
    
    measurePar$x <- countMat
    measurePar$counts <- FALSE
    measurePar$pseudo <- 0
    
    measurePar$verbose <- ifelse(verbose == 3, TRUE, FALSE)
    if (verbose == 3) {
      message("")
    }
    
    measureOut <- do.call("gcoda", measurePar)
    assoMat <- measureOut$opt.icov
    
    assoLow <- assoMat[lower.tri(assoMat, diag = FALSE)]
    assoUp <- t(assoMat)[lower.tri(assoMat, diag = FALSE)]
    assoMean <- rowMeans(cbind(assoLow, assoUp))
    assoMat <- matrix(0, ncol = ncol(assoMat), nrow = nrow(assoMat))
    assoMat[lower.tri(assoMat, diag = FALSE)] <- assoMean
    assoMat <- t(assoMat)
    assoMat[lower.tri(assoMat, diag = FALSE)] <- assoMean
    
    if (any(abs(assoMat) > 1)) {
      warning("Estimated correlations outside [-1,1] detected ", 
              "(replaced by -1 or 1).")
      assoMat[assoMat < (-1)] <- -1
      assoMat[assoMat > 1] <- 1
    }
    
    colnames(assoMat) <- rownames(assoMat) <- colnames(countMat)
    
  } else if (measure == "propr") {
    
    measurePar$counts <- countMat
    if (is.null(measurePar$metric)) measurePar$metric <- "rho"
    
    measureOut <- suppressMessages(assoMat <- do.call(propr::propr, 
                                                   measurePar))
    assoMat <- measureOut@matrix
    
  } else if (measure == "bray") {
    
    measureOut <- vegan::vegdist(countMat, method = "bray", 
                                 binary = FALSE, diag = FALSE, 
                                 upper = FALSE, na.rm = FALSE)
    assoMat <- as.matrix(measureOut)
    
  } else if (measure == "euclidean") {
    
    measureOut <- vegan::vegdist(countMat, method = "euclidean",
                                 binary = FALSE, diag = FALSE, 
                                 upper = FALSE, na.rm = FALSE)
    assoMat <- as.matrix(measureOut)
    
  } else if (measure %in% c("kld", "jeffrey")) {
    
    assoMat <- matrix(0, ncol = nrow(countMat), nrow = nrow(countMat))
    
    if (is.null(measurePar$base)) measurePar$base <- exp(1)
    
    for (i in 1:nrow(countMat)) {
      j = i + 1
      while(j <= nrow(countMat)) {
        assoMat[i, j] <- LaplacesDemon::KLD(countMat[i, ], countMat[j, ],
                                            base = measurePar$base)$mean.sum.KLD
        j <- j + 1
      }
    }
    
    assoMat[lower.tri(assoMat)] <- t(assoMat)[lower.tri(t(assoMat))]
    
    if (measure == "jeffrey") {
      assoMat <- assoMat * 2
    }
    
    colnames(assoMat) <- rownames(assoMat) <- rownames(countMat)
    diag(assoMat) <- 1
    measureOut <- assoMat
    
  } else if (measure == "jsd") {
    
    assoMat <- matrix(0, ncol = nrow(countMat), nrow = nrow(countMat))
    
    if (is.null(measurePar$base)) measurePar$base <- exp(1)
    
    for (i in 1:nrow(countMat)) {
      j = i + 1
      while(j <= nrow(countMat)) {
        P <- countMat[i, ]
        Q <- countMat[j, ]
        M <- 0.5 * (P + Q)
        
        assoMat[i, j] <- 0.5 * 
          LaplacesDemon::KLD(P, M, base = measurePar$base)$sum.KLD.px.py +
          0.5 * LaplacesDemon::KLD(Q, M, base = measurePar$base)$sum.KLD.px.py
        
        j <- j + 1
      }
    }
    
    assoMat[lower.tri(assoMat)] <- t(assoMat)[lower.tri(t(assoMat))]
    
    colnames(assoMat) <- rownames(assoMat) <- rownames(countMat)
    diag(assoMat) <- 1
    measureOut <- assoMat
    
  } else if (measure == "ckld") {
    assoMat <- matrix(0, ncol = nrow(countMat), nrow = nrow(countMat))
    
    if (is.null(measurePar$base)) measurePar$base <- exp(1)
    
    for (i in 1:nrow(countMat)) {
      j = i + 1
      while(j <= nrow(countMat)) {
        A1 <- mean(countMat[i, ] / countMat[j, ])
        A2 <- mean(countMat[j, ] / countMat[i, ])
        assoMat[i, j] <- ncol(countMat) / 2 * log(A1 * A2,
                                                  base = measurePar$base)
        j <- j + 1
      }
    }
    
    assoMat[lower.tri(assoMat)] <- t(assoMat)[lower.tri(t(assoMat))]
    
    colnames(assoMat) <- rownames(assoMat) <- rownames(countMat)
    diag(assoMat) <- 1
    measureOut <- assoMat
    
  } else if (measure == "aitchison") {
    
    measurePar$x.f <- countMat
    measurePar$mar <- 1
    
    if (is.null(measurePar$base)) measurePar$base <- exp(1)
    
    countMat_clr<- t(do.call(SpiecEasi::clr, measurePar))
    
    assoMat <- as.matrix(vegan::vegdist(countMat_clr, method = "euclidean"))
    measureOut <- assoMat
    
  } else {
    stop("Possible association/dissimilarity measures are: \n", 
         "'pearson', 'spearman', 'bicor', 'sparcc', 'cclasso', 'reboot', 'ccrepe', ", 
         "'bray', 'kld', 'jeffrey', 'jsd', 'aitchison', 'prop', 'spieceasi', ", 
         "'spring', 'gcoda'.")
  }
  
  
  if (any(is.na(assoMat))) {
    assoMat[is.na(assoMat)] <- 0
    warning("Association matrix contains NAs (replaced by zeros).")
  }
  
  return(list(assoMat = assoMat, measureOut = measureOut))
}


# ===== End R/dot-calcAssociation.R =====

# ===== Begin R/dot-calcDiffProps.R =====

#' @keywords internal
.calcDiffProps <- function(adja1,
                            adja2,
                            dissMat1,
                            dissMat2,
                            assoMat1,
                            assoMat2,
                            avDissIgnoreInf,
                            sPathNorm,
                            sPathAlgo,
                            connectivity,
                            normNatConnect,
                            weighted,
                            clustMethod,
                            clustPar,
                            clustPar2,
                            weightClustCoef,
                            hubPar,
                            hubQuant,
                            jaccQuant,
                            lnormFit,
                            weightDeg,
                            normDeg,
                            normBetw,
                            normClose,
                            centrLCC,
                            testJacc = TRUE,
                            jaccTestGreater = FALSE,
                            testRand = TRUE,
                            nPermRand = 1000,
                            gcd,
                            gcdOrb = NULL) {
  
  
  isempty1 <- all(adja1[lower.tri(adja1)] == 0)
  isempty2 <- all(adja2[lower.tri(adja2)] == 0)
  
  # calculate network properties
  props1 <- .calcProps(adjaMat = adja1, dissMat = dissMat1, assoMat = assoMat1, 
                       avDissIgnoreInf = avDissIgnoreInf,
                       sPathNorm = sPathNorm, sPathAlgo = sPathAlgo,
                       connectivity = connectivity,
                       normNatConnect = normNatConnect,
                       weighted = weighted, isempty = isempty1, 
                       clustMethod = clustMethod, clustPar = clustPar, 
                       weightClustCoef = weightClustCoef,
                       hubPar = hubPar, hubQuant = hubQuant, 
                       lnormFit = lnormFit, weightDeg = weightDeg, 
                       normDeg = normDeg, normBetw = normBetw, 
                       normClose = normClose, 
                       centrLCC = centrLCC, graphlet = FALSE,
                       jaccard = TRUE, jaccQuant = jaccQuant)
  
  props2 <- .calcProps(adjaMat = adja2, dissMat = dissMat2, assoMat = assoMat2, 
                       avDissIgnoreInf = avDissIgnoreInf,
                       sPathNorm = sPathNorm, sPathAlgo = sPathAlgo,
                       connectivity = connectivity,
                       normNatConnect = normNatConnect,
                       weighted = weighted, isempty = isempty2, 
                       clustMethod = clustMethod, clustPar = clustPar2, 
                       weightClustCoef = weightClustCoef,
                       hubPar = hubPar, hubQuant = hubQuant, 
                       lnormFit = lnormFit, weightDeg = weightDeg, 
                       normDeg = normDeg, normBetw = normBetw, 
                       normClose = normClose,
                       centrLCC = centrLCC, graphlet = FALSE,
                       jaccard = TRUE, jaccQuant = jaccQuant)
  
  #== differences in network properties ========================================
  
  ### centralities
  diffdeg <- sort(props1$deg - props2$deg[names(props1$deg)])
  diffbetw <- sort(props1$betw - props2$betw[names(props1$betw)])
  diffclose <- sort(props1$close - props2$close[names(props1$close)])
  diffeigen <- sort(props1$eigen - props2$eigen[names(props1$eigen)])
  
  # absolute differences
  absdiffdeg <- abs(props1$deg - props2$deg[names(props1$deg)])
  absdiffbetw <- abs(props1$betw - props2$betw[names(props1$betw)])
  absdiffclose <- abs(props1$close - props2$close[names(props1$close)])
  absdiffeigen <- abs(props1$eigen - props2$eigen[names(props1$eigen)])
  
  #--------------------------------------------------------------------------
  ### Average dissimilarity
  
  avDiss1 <- props1$avDiss
  avDiss2 <- props2$avDiss
  
  avDiss1_lcc <- props1$avDiss_lcc
  avDiss2_lcc <- props2$avDiss_lcc
  
  if (is.na(avDiss1)) {
    avDiss1 <- avDiss1_lcc <- 1
  }
  
  if (is.na(avDiss2)) {
    avDiss2 <- avDiss2_lcc <- 1
  }
  
  diffdiss <- abs(avDiss1 - avDiss2)
  diffdiss_lcc <- abs(avDiss1_lcc - avDiss2_lcc)
  
  #--------------------------------------------------------------------------
  ### Average Path Length (or Mean Distance)
  
  avPath1 <- props1$avPath
  avPath2 <- props2$avPath
  
  avPath1_lcc <- props1$avPath_lcc
  avPath2_lcc <- props2$avPath_lcc
  
  if (is.na(avPath1)) {
    avPath1 <- avPath1_lcc <- 1
  }
  
  if (is.na(avPath2)) {
    avPath2 <- avPath2_lcc <- 1
  }
  
  diffpath <- abs(avPath1 - avPath2)
  diffpath_lcc <- abs(avPath1_lcc - avPath2_lcc)
  
  #--------------------------------------------------------------------------
  ### Clustering coefficient
  
  clustCoef1 <- props1$clustCoef
  clustCoef2 <- props2$clustCoef
  
  clustCoef1_lcc <- props1$clustCoef_lcc
  clustCoef2_lcc <- props2$clustCoef_lcc
  
  if (is.na(clustCoef1)) {
    clustCoef1 <- clustCoef1_lcc <- 0
  }
  
  if (is.na(clustCoef2)) {
    clustCoef2 <- clustCoef2_lcc <- 0
  }
  
  diffclustcoef <- abs(clustCoef1 - clustCoef2)
  diffclustcoef_lcc <- abs(clustCoef1_lcc - clustCoef2_lcc)
  
  #--------------------------------------------------------------------------
  # differential Modularity
  
  if (clustMethod != "none") {
    modul1 <- props1$modul
    modul2 <- props2$modul
    
    modul1_lcc <- props1$modul_lcc
    modul2_lcc <- props2$modul_lcc
    
    diffmod <- abs(modul1 - modul2)
    diffmod_lcc <- abs(modul1_lcc - modul2_lcc)
    
  } else {
    modul1 <- modul2 <- modul1_lcc <- modul2_lcc <- NA
    diffmod <- diffmod_lcc <- NA
  }
  
  #--------------------------------------------------------------------------
  # connectivity
  
  if (connectivity) {
    # vertex connectivity
    diffvertconnect <- abs(props1$vertconnect - props2$vertconnect)
    diffvertconnect_lcc <- abs(props1$vertconnect_lcc - props2$vertconnect_lcc)
    
    # edge connectivity
    diffedgconnect <- abs(props1$edgeconnect - props2$edgeconnect)
    diffedgconnect_lcc <- abs(props1$edgeconnect_lcc - props2$edgeconnect_lcc)
  } else {
    diffvertconnect <- diffvertconnect_lcc <- NA
    diffedgconnect <- diffedgconnect_lcc <- NA
  }
  
  #--------------------------------------------------------------------------
  # natural connectivity
  
  diffnatconnect <- abs(props1$natConnect - props2$natConnect)
  diffnatconnect_lcc <- abs(props1$natConnect_lcc - props2$natConnect_lcc)
  
  #--------------------------------------------------------------------------
  # density (relative number of edges)
  
  diffdensity <- abs(props1$density - props2$density)
  diffdensity_lcc <- abs(props1$density_lcc - props2$density_lcc)
  
  #--------------------------------------------------------------------------
  # positive-to-negative ratio
  
  diffpep <- abs(props1$pep - props2$pep)
  diffpep_lcc <- abs(props1$pep_lcc - props2$pep_lcc)
  
  #--------------------------------------------------------------------------
  # number of connected components
  
  diffncomp <- abs(props1$nComp - props2$nComp)
  
  #--------------------------------------------------------------------------
  # size of the largest connected component
  
  difflccsize <- abs(props1$lccSize - props2$lccSize)
  
  #--------------------------------------------------------------------------
  # relative LCC size
  
  difflccsizerel <- abs(props1$lccSizeRel - props2$lccSizeRel)
  
  #--------------------------------------------------------------------------
  # adjusted Rand index for measuring similarity between two clusterings
  
  clust1 <- props1$clust
  clust2 <- props2$clust
  
  clust1_lcc.tmp <- props1$clust_lcc
  clust2_lcc.tmp <- props2$clust_lcc
  
  c1names <- names(clust1_lcc.tmp)
  c2names <- names(clust2_lcc.tmp)
  uniNames <- union(c1names, c2names)
  
  clust1_lcc <- clust2_lcc <- rep(0, length(uniNames))
  names(clust1_lcc) <- names(clust2_lcc) <- uniNames
  
  clust1_lcc[c1names] <- clust1_lcc.tmp
  clust2_lcc[c2names] <- clust2_lcc.tmp
  
  if (isempty1 || isempty2) {
    randInd <- randInd_lcc <- NA
    
  } else {
    randInd <- c(value = WGCNA::randIndex(table(clust1, clust2), adjust = TRUE), 
                 pval = NA)
    
    randInd_lcc <- c(value = WGCNA::randIndex(table(clust1_lcc, clust2_lcc),
                                              adjust = TRUE), pval = NA)
    
    # significance test for Rand index
    if (testRand) {
      randInd["pval"] <- .sigTestRand(randInd = randInd[1],
                                      nPermRand = nPermRand,
                                      clust1 = clust1, clust2 = clust2)
      
      randInd_lcc["pval"] <- .sigTestRand(randInd = randInd_lcc[1],
                                          nPermRand = nPermRand,
                                          clust1 = clust1_lcc,
                                          clust2 = clust2_lcc)
    }
  }
  
  #--------------------------------------------------------------------------
  # Jaccard Index
  
  jaccDeg <-
    .calcJaccard(props1$topdeg, props2$topdeg, sigTest = testJacc)
  jaccBetw <-
    .calcJaccard(props1$topbetw, props2$topbetw, sigTest = testJacc)
  jaccClose <-
    .calcJaccard(props1$topclose, props2$topclose, sigTest = testJacc)
  jaccEigen <-
    .calcJaccard(props1$topeigen, props2$topeigen, sigTest = testJacc)
  jaccHub <-
    .calcJaccard(props1$hubs, props2$hubs, sigTest = testJacc)
  
  #--------------------------------------------------------------------------
  # Graphlet Correlation Distance (GCD)
  if (gcd) {
    
    gcd <- calcGCD(adja1 = adja1, adja2 = adja2, orbits = gcdOrb)
    
    if (isempty1 || isempty2) {
      gcd_lcc <- gcd
      
    } else {
      adja1_lcc <- props1$adjaMat_lcc
      adja2_lcc <- props2$adjaMat_lcc
      gcd_lcc <- calcGCD(adja1 = adja1_lcc, adja2 = adja2_lcc, orbits = gcdOrb)
    }

    class(gcd) <- class(gcd_lcc) <- "list"
    
  } else {
    gcd <- gcd_lcc <- NULL
  }
  
  #--------------------------------------------------------------------------
  
  output <- list(jaccDeg = jaccDeg,
                 jaccBetw =jaccBetw,
                 jaccClose = jaccClose,
                 jaccEigen = jaccEigen,
                 jaccHub = jaccHub, 
                 randInd = randInd,
                 randIndLCC = randInd_lcc,
                 gcd = gcd,
                 gcdLCC = gcd_lcc,
                 diffsGlobal = list(diffnComp = diffncomp,
                                    diffavDiss = diffdiss,
                                    diffavPath = diffpath,
                                    diffDensity = diffdensity,
                                    diffVertConnect = diffvertconnect,
                                    diffEdgeConnect = diffedgconnect,
                                    diffNatConnect = diffnatconnect,
                                    diffPEP = diffpep,
                                    diffClustCoef = diffclustcoef,
                                    diffModul = diffmod),
                 diffsGlobalLCC = list(difflccSize = difflccsize,
                                       difflccSizeRel = difflccsizerel,
                                       diffavDiss = diffdiss_lcc,
                                       diffavPath = diffpath_lcc,
                                       diffDensity = diffdensity_lcc,
                                       diffVertConnect = diffvertconnect_lcc,
                                       diffEdgeConnect = diffedgconnect_lcc,
                                       diffNatConnect = diffnatconnect_lcc,
                                       diffPEP = diffpep_lcc,
                                       diffClustCoef = diffclustcoef_lcc,
                                       diffModul = diffmod_lcc),
                 diffsCentr = list(diffDeg = diffdeg, 
                                   diffBetw = diffbetw,
                                   diffClose = diffclose, 
                                   diffEigen = diffeigen),
                 absDiffsCentr = list(absDiffDeg = absdiffdeg, 
                                      absDiffBetw = absdiffbetw,
                                      absDiffClose = absdiffclose, 
                                      absDiffEigen = absdiffeigen),
                 props = list(deg1 = props1$deg, 
                              deg2 = props2$deg,
                              betw1 = props1$betw, 
                              betw2 = props2$betw,
                              close1 = props1$close, 
                              close2 = props2$close,
                              eigen1 = props1$eigen, 
                              eigen2 = props2$eigen,
                              hubs1 = props1$hubs, 
                              hubs2 = props2$hubs,
                              nComp1 = props1$nComp,
                              nComp2 = props2$nComp,
                              avDiss1 = avDiss1,
                              avDiss2 = avDiss2,
                              avPath1 = avPath1, 
                              avPath2 = avPath2,
                              density1 = props1$density, 
                              density2 = props2$density,
                              vertConnect1 = props1$vertconnect, 
                              vertConnect2 = props2$vertconnect,
                              edgeConnect1 = props1$edgeconnect, 
                              edgeConnect2 = props2$edgeconnect,
                              natConnect1 = props1$natConnect,
                              natConnect2 = props2$natConnect,
                              pep1 = props1$pep,
                              pep2 = props2$pep,
                              clustCoef1 = clustCoef1, 
                              clustCoef2 = clustCoef2,
                              modularity1 = modul1, 
                              modularity2 = modul2,
                              clust1 = clust1, 
                              clust2 = clust2),
                 propsLCC = list(lccSize1 = props1$lccSize,
                                 lccSize2 = props2$lccSize,
                                 lccSizeRel1 = props1$lccSizeRel,
                                 lccSizeRel2 = props2$lccSizeRel,
                                 avDiss1 = avDiss1_lcc,
                                 avDiss2 = avDiss2_lcc,
                                 avPath1 = avPath1_lcc, 
                                 avPath2 = avPath2_lcc,
                                 density1 = props1$density_lcc, 
                                 density2 = props2$density_lcc,
                                 vertConnect1 = props1$vertconnect_lcc, 
                                 vertConnect2 = props2$vertconnect_lcc,
                                 edgeConnect1 = props1$edgeconnect_lcc, 
                                 edgeConnect2 = props2$edgeconnect_lcc,
                                 natConnect1 = props1$natConnect_lcc,
                                 natConnect2 = props2$natConnect_lcc,
                                 pep1 = props1$pep_lcc,
                                 pep2 = props2$pep_lcc,
                                 clustCoef1 = clustCoef1_lcc, 
                                 clustCoef2 = clustCoef2_lcc,
                                 modularity1 = modul1_lcc, 
                                 modularity2 = modul2_lcc)
  )
  
  return(output)
}

# ===== End R/dot-calcDiffProps.R =====

# ===== Begin R/dot-calcJaccard.R =====

#' @keywords internal
.calcJaccard <- function(group1, group2, sigTest, greater) {
  N <- length(union(group1, group2))
  C <- length(intersect(group1, group2))
  jacc <- ifelse(N>0, C/N, 0)
  p.greater <- NA
  p.less <- NA
  
  if (sigTest) {
    
    if (C==0) {
      s = 0
    } else {
      s <- numeric(C)
      for (x in 0:(C-1)) {
        s[x+1] <- choose(N,x) * 2^(N-x)
      }
    }
    
    # probability for jaccard index being greater than or equal to given value
    p.greater <- 1-(sum(s) / 3^N)
    
    s <- numeric(C+1)
    for (x in 0:(C)) {
      s[x+1] <- choose(N,x) * 2^(N-x)
    }
    # probability for jaccard index being less than or equal to given value
    p.less <- sum(s) / 3^N
    
  }
  
  # p is the propability that the jaccard value differs from what would be
  # expected at random
  output <- c(jacc = jacc, p.greater = p.greater, p.less = p.less)
  
  return(output)
}

# ===== End R/dot-calcJaccard.R =====

# ===== Begin R/dot-calcProps.R =====

#' @title Calculate network properties
#'
#' @description Calculates network properties for a given adjacency matrix
#'
#' @param adjaMat adjacency matrix
#' @param dissMat dissimilarity matrix
#' @param assoMat association matrix
#' @param centrLCC logical indicating whether to compute centralities only 
#'   for the largest connected component (LCC). If \code{TRUE} 
#'   (default), centrality values of disconnected components are zero. 
#' @param avDissIgnoreInf logical indicating whether to ignore infinities when 
#'   calculating the average dissimilarity. If \code{FALSE} (default), infinity 
#'   values are set to 1.
#' @param sPathAlgo character indicating the algorithm used for computing
#'   the shortest paths between all node pairs. \code{\link[igraph]{distances}} 
#'   (igraph) is used for shortest path calculation. 
#'   Possible values are: "unweighted", "dijkstra" (default), "bellman-ford", 
#'   "johnson", or "automatic" (the fastest suitable algorithm is used). The 
#'   shortest paths are needed for the average (shortest) path length and 
#'   closeness centrality.
#' @param sPathNorm logical. If \code{TRUE} (default), shortest paths are 
#'   normalized by average dissimilarity (only connected nodes are considered),  
#'   i.e., a path is interpreted as steps with average dissimilarity. 
#'   If \code{FALSE}, the shortest path is the minimum sum of dissimilarities 
#'   between two nodes.
#' @param normNatConnect logical. If \code{TRUE} (default), the normalized 
#'   natural connectivity is returned.
#' @param weighted logical indicating whether the network is weighted.
#' @param isempty logical indicating whether the network is empty.
#' @param clustMethod character indicating the clustering algorithm. Possible
#'   values are \code{"hierarchical"} for a hierarchical algorithm based on
#'   dissimilarity values, or the clustering methods provided by the igraph
#'   package (see \code{\link[igraph]{communities}} for possible methods).
#'   Defaults to \code{"cluster_fast_greedy"} for association-based networks and
#'   to \code{"hierarchical"} for sample similarity networks.
#' @param clustPar list with parameters passed to the clustering functions.
#'   If hierarchical clustering is used, the parameters are passed to
#'   \code{\link[stats]{hclust}} as well as \code{\link[stats]{cutree}}.
#' @param weightClustCoef logical indicating whether (global) clustering 
#'   coefficient should be weighted (\code{TRUE}, default) or unweighted 
#'   (\code{FALSE}).
#' @param hubPar character vector with one or more elements (centrality 
#'   measures) used for identifying hub nodes. Possible values are \code{degree},
#'   \code{betweenness}, \code{closeness}, and \code{eigenvector}. If multiple
#'   measures are given, hubs are nodes with highest centrality for all selected
#'   measures. See details.
#' @param hubQuant quantile used for determining hub nodes. Defaults to 0.95.
#' @param lnormFit hubs are nodes with a centrality value above the 95\%
#'   quantile of the fitted log-normal distribution (if \code{lnormFit = TRUE})
#'   or of the empirical distribution of centrality values 
#'   (\code{lnormFit = FALSE}; default).
#' @param orbits numeric vector with integers from 0 to 14 defining the graphlet 
#'   orbits.
#' @param weightDeg logical. If \code{TRUE}, the weighted degree is used (see
#'   \code{\link[igraph]{strength}}). Default is \code{FALSE}. 
#'   Is automatically set to \code{TRUE} for a fully connected (dense) network.
#' @param normDeg,normBetw,normClose logical. If \code{TRUE} 
#'   (default for all measures), a normalized version of the respective 
#'   centrality values is returned.
#' @param connectivity logical. If \code{TRUE} (default), edge and vertex 
#'   connectivity are calculated. Might be disabled to reduce execution time.
#' @param graphlet logical. If \code{TRUE} (default), graphlet-based network 
#'   properties are computed: orbit counts of graphlets with 2-4 nodes 
#'   (\code{ocount}) and Graphlet Correlation Matrix (\code{gcm}).
#' @param jaccard shall the Jaccard index be calculated?
#' @param jaccQuant quantile for the Jaccard index
#' @param verbose integer indicating the level of verbosity. Possible values:
#'   \code{"0"}: no messages, \code{"1"}: only important messages,
#'   \code{"2"}(default): all progress messages are shown. Can also be logical.
#'
#' @importFrom igraph graph_from_adjacency_matrix decompose
#' @importFrom stats hclust as.dist cutree qlnorm quantile
#' @importFrom pulsar natural.connectivity
#' @keywords internal

.calcProps <- function(adjaMat,
                       dissMat,
                       assoMat,
                       avDissIgnoreInf,
                       sPathNorm,
                       sPathAlgo,
                       normNatConnect,
                       weighted,
                       isempty,
                       clustMethod,
                       clustPar,
                       weightClustCoef,
                       hubPar,
                       hubQuant,
                       lnormFit,
                       connectivity,
                       graphlet,
                       orbits,
                       weightDeg,
                       normDeg,
                       normBetw,
                       normClose,
                       centrLCC,
                       jaccard = FALSE,
                       jaccQuant = NULL,
                       verbose = 0) {
  
  
  
  #== Create igraph objects and decompose graph ================================
  # Create graph from adjacency matrix
  
  if (verbose == 2) {
    message("Create igraph objects ... ", appendLF = FALSE)
  }
  
  net <- igraph::graph_from_adjacency_matrix(adjaMat, weighted=T,
                                             mode="undirected", diag=F)
  
  nNodes <- ncol(adjaMat)
  
  # decomposed graph
  dg_net <- igraph::decompose(net)
  
  # size and number of the connected components
  dgcount <- unlist(lapply(dg_net, igraph::vcount))
  nComp <- length(dgcount)
  compSize <- t(as.matrix(table(dgcount)))
  compSize <- rbind(as.numeric(colnames(compSize)), compSize[1, ])
  dimnames(compSize) <- list(c("size:", "   #:"), rep("", ncol(compSize)))
  compSize <- compSize[, order(compSize[1,], decreasing = TRUE), drop = FALSE]
  
  if (isempty) {
    emptyvec <- numeric(nNodes)
    names(emptyvec) <- colnames(adjaMat)
    
    output <- list()
    
    output$nComp <- nNodes
    output$compSize<- compSize 
    output$lccNames <- names(emptyvec)[1]
    output$clust <- emptyvec
    output$tree <- NULL
    output$clust_lcc <- emptyvec[1]
    output$tree_lcc <- NULL
    output$deg <- output$deg_unnorm <- emptyvec
    output$betw <- output$betw_unnorm <- emptyvec
    output$close <- output$close_unnorm <- emptyvec
    output$eigen <- emptyvec
    output$lccSize <- 1
    output$lccSizeRel <- 1/nNodes
    output$avDiss <- output$avDiss_lcc <- 1
    output$avPath <- output$avPath_lcc <- 1
    output$vertconnect <- output$vertconnect_lcc <- 0
    output$edgeconnect <- output$edgeconnect_lcc <- 0
    output$natConnect <- output$natConnect_lcc <- 0
    output$clustCoef <- output$clustCoef_lcc <- 0
    output$density <- output$density_lcc <- 0
    output$modul <- output$modul_lcc <- 0
    output$pep <- output$pep_lcc <- 0
    output$hubs <- output$topdeg <- output$topbetw <- output$topclose <- 
      output$topeigen <- character(0)
    
    return(output)
  }
  
  # Largest connected component (LCC)
  indLCC <- which.max(unlist(lapply(dg_net, function(x) length(igraph::V(x)))))
  
  net_lcc <- dg_net[[indLCC]]
  lccSize <- length(igraph::V(net_lcc))
  lccSizeRel <- lccSize / nNodes
  
  # Adjacency of the LCC
  adjaMat_lcc <- as.matrix(igraph::as_adjacency_matrix(net_lcc, attr="weight"))
  diag(adjaMat_lcc) <- 1
  
  # Names of nodes in the LCC
  lccNames <- colnames(adjaMat_lcc)
  
  if (!weighted) {
    dissMat[!is.infinite(dissMat)] <- 1
    diag(dissMat) <- 0
  }
  
  # Dissimilarity of the LCC
  dissMat_lcc <- dissMat[lccNames, lccNames]
  
  #== Graph objects of dissimilarity matrices ==================================
  
  dissMatnoInf <- dissMat
  dissMatnoInf[is.infinite(dissMatnoInf)] <- 0
  
  dissMatnoInf_lcc <- dissMat_lcc
  dissMatnoInf_lcc[is.infinite(dissMatnoInf_lcc)] <- 0
  
  # Whole network
  dissnet <- igraph::graph_from_adjacency_matrix(dissMatnoInf, 
                                                 weighted=T,
                                                 mode="undirected", 
                                                 diag=F)
  
  # LCC
  dissnet_lcc <- igraph::graph_from_adjacency_matrix(dissMatnoInf_lcc, 
                                                     weighted=T,
                                                     mode="undirected", 
                                                     diag=F)
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #== Clustering ============================================================
  
  clust <- clust_lcc <- NULL
  tree <- tree_lcc <- NULL
  
  if (clustMethod != "none") {
    
    if (verbose == 2) {
      message("Compute clustering (", clustMethod, ") ... ", appendLF = FALSE)
    }
    
    if (clustMethod == "hierarchical") {
      
      if (is.null(clustPar$method)) {
        clustPar$method <- "average"
      }
      
      dissMat.tmp <- dissMat
      dissMat.tmp[is.infinite(dissMat.tmp)] <- 1
      
      dissMat_lcc.tmp <- dissMat_lcc
      dissMat_lcc.tmp[is.infinite(dissMat_lcc.tmp)] <- 1
      
      tree <- stats::hclust(stats::as.dist(dissMat.tmp), 
                            method = clustPar$method)
      
      tree_lcc <- stats::hclust(as.dist(dissMat_lcc.tmp), 
                                method = clustPar$method)
      rm(dissMat.tmp, dissMat_lcc.tmp)
      
      if (is.null(clustPar$k) & is.null(clustPar$h)) {
        clustPar$k <- 3
      }
      
      clust <- do.call(stats::cutree, list(tree = tree, 
                                           k = clustPar$k, 
                                           h = clustPar$h))
      
      clust_lcc <- do.call(stats::cutree, list(tree = tree_lcc, 
                                               k = clustPar$k, 
                                               h = clustPar$h))
      
      names(clust) <- rownames(adjaMat)
      names(clust_lcc) <- rownames(adjaMat_lcc)
      
    } else {
      
      if (clustMethod == "cluster_edge_betweenness") {
        clustres <- do.call(getExportedValue("igraph", clustMethod),  
                            c(list(graph = net, weights = E(dissnet)$weight),
                              clustPar))
        
        clustres_lcc <- do.call(getExportedValue("igraph", clustMethod),  
                                c(list(graph = net_lcc, 
                                       weights = E(dissnet_lcc)$weight),
                                  clustPar))
      } else {
        clustres <- do.call(getExportedValue("igraph", clustMethod), 
                            c(list(net), clustPar))
        clustres_lcc <- do.call(getExportedValue("igraph", clustMethod), 
                                c(list(net_lcc), clustPar))
      }
      
      clust <- clustres$membership
      names(clust) <- clustres$names
      
      # LCC
      clust_lcc <- clustres_lcc$membership
      names(clust_lcc) <- clustres_lcc$names
    }
    
    cltab <- table(clust)
    cltab_lcc <- table(clust_lcc)
    
    # cluster 0 assigned to elements in a cluster with only one element
    clust[clust %in% which(cltab == 1)] <- 0
    clust_lcc[clust_lcc %in% which(cltab_lcc == 1)] <- 0
    
    if (verbose == 2) {
      message("Done.")
    }
    
  }
  
  
  #== Shortest paths ===========================================================
  
  if (verbose == 2) {
    message("Compute shortest paths ... ", appendLF = FALSE)
  }
  
  # Whole network
  sPath <- withCallingHandlers(
    igraph::distances(dissnet, algorithm = sPathAlgo),
    warning = function(w) {
      if (grepl("Unweighted algorithm chosen", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  
  # LCC
  sPath_lcc <- withCallingHandlers(
    igraph::distances(dissnet_lcc, algorithm = sPathAlgo),
    warning = function(w) {
      if (grepl("Unweighted algorithm chosen", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #== Average dissimilarity/distance ===========================================

  if (weighted) {
    dissVec <- dissMat[lower.tri(dissMat)]
    dissVec_lcc <- dissMat_lcc[lower.tri(dissMat_lcc)]
    
    if (avDissIgnoreInf) {
      dissVec[is.infinite(dissVec)] <- NA
      dissVec_lcc[is.infinite(dissVec_lcc)] <- NA
    } else {
      dissVec[is.infinite(dissVec)] <- 1
      dissVec_lcc[is.infinite(dissVec_lcc)] <- 1
    }
    
    ### average dissimilarity
    avDiss <- mean(dissVec, na.rm = TRUE)
    if (is.na(avDiss)) avDiss <- 1
    
    avDiss_lcc <- mean(dissVec_lcc, na.rm = TRUE)
    if (is.na(avDiss_lcc)) avDiss_lcc <- 1
    
    # "normalized" shortest paths (units with average dissimilarity)
    if (sPathNorm) {
      sPath <- sPath / avDiss
      sPath_lcc <- sPath_lcc / avDiss_lcc
    }
  } else {
    avDiss <- avDiss_lcc <- 1
  }

  #== global network properties ================================================
  
  if (verbose == 2) {
    message("\nCompute global properties:")
    
    message("Average dissimilarity ... ", appendLF = FALSE)
  }
  
  ### Average shortest path length 
  
  sPathVec <- sPath[lower.tri(sPath)]
  sPathVec[is.infinite(sPathVec)] <- NA
  avPath <- mean(sPathVec, na.rm = TRUE)
  if (is.na(avPath)) avPath <- 1
  
  sPathVec_lcc <- sPath_lcc[lower.tri(sPath_lcc)]
  avPath_lcc <- mean(sPathVec_lcc, na.rm = TRUE)
  if (is.na(avPath_lcc)) avPath_lcc <- 1
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #-------------------------------
  ### Connectivity 
  
  if (verbose == 2) {
    message("Edge / vertex connectivity ... ", appendLF = FALSE)
  }
  
  if (connectivity) {
    # vertex connectivity
    vertconnect <- igraph::vertex_connectivity(net)
    vertconnect_lcc <- igraph::vertex_connectivity(net_lcc)
    
    # edge connectivity
    edgeconnect <- igraph::edge_connectivity(net)
    edgeconnect_lcc <- igraph::edge_connectivity(net_lcc)
  } else {
    vertconnect <- vertconnect_lcc <- NA
    edgeconnect <- edgeconnect_lcc <- NA
  }
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #-------------------------------
  ### Natural connectivity
  
  if (verbose == 2) {
    message("Natural connectivity ... ", appendLF = FALSE)
  }
  
  natConnect <- pulsar::natural.connectivity(adjaMat, norm = normNatConnect)
  natConnect_lcc <- pulsar::natural.connectivity(adjaMat_lcc,
                                                 norm = normNatConnect)
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #-------------------------------
  ### Clustering coefficient
  
  if (verbose == 2) {
    message("Clustering coefficient ... ", appendLF = FALSE)
  }
  
  if (weightClustCoef) {
    # Complete network
    clustCoef.tmp <- igraph::transitivity(net, type = "barrat")
    clustCoef <- mean(clustCoef.tmp, na.rm = TRUE)
    if (is.nan(clustCoef)) clustCoef <- 0
    
    # LCC
    clustCoef.tmp <- igraph::transitivity(net_lcc, type = "barrat")
    clustCoef_lcc <- mean(clustCoef.tmp, na.rm = TRUE)
    if (is.nan(clustCoef_lcc)) clustCoef_lcc <- 0
    
    rm(clustCoef.tmp)
  } else {
    # Complete network
    clustCoef <- igraph::transitivity(net, type = "global")
    if (is.na(clustCoef)) clustCoef <- 0
    
    # LCC
    clustCoef_lcc <- igraph::transitivity(net_lcc, type = "global")
    if (is.na(clustCoef_lcc)) clustCoef_lcc <- 0
  }
  
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #-------------------------------
  ### Modularity
  
  if (verbose == 2) {
    message("Modularity ... ", appendLF = FALSE)
  }
  
  # Complete network
  if (clustMethod != "none") {
    modul <- igraph::modularity(net, (clust+1))
  } else {
    modul <- NA
  }
  
  # LCC
  if (clustMethod != "none") {
    modul_lcc <- igraph::modularity(net_lcc, (clust_lcc+1))
  } else {
    modul_lcc <- NA
  }
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #-------------------------------
  ### Density (relative number of edges)
  
  if (verbose == 2) {
    message("Density ... ", appendLF = FALSE)
  }
  
  density <- igraph::edge_density(net)
  density_lcc <- igraph::edge_density(net_lcc)
  
  if (verbose == 2) {
    message("Done.")
  }
  #-------------------------------
  ### Ratio of positive to negative associations
  
  if (verbose == 2) {
    message("P-N-Ratio ... ", appendLF = FALSE)
  }
  
  # Complete network
  if (is.null(assoMat)) { # no negative dissimilarities possible
    pep <- 100
    pep_lcc <- 100
    
  } else {
    edge_all <- sum(assoMat[lower.tri(assoMat)] != 0)
    edge_pos <- sum(assoMat[lower.tri(assoMat)] > 0)
    pep <- edge_pos / edge_all * 100
    
    # LCC
    assoMat_lcc <- assoMat[rownames(dissMat_lcc), colnames(dissMat_lcc)]
    
    edge_all <- sum(assoMat_lcc[lower.tri(assoMat_lcc)] != 0)
    edge_pos <- sum(assoMat_lcc[lower.tri(assoMat_lcc)] > 0)
    pep_lcc <- edge_pos / edge_all * 100
  }
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #== Centrality measures ======================================================
  
  if (verbose == 2) {
    message("\nCompute centralities:")
    
    message("Degree ... ", appendLF = FALSE)
  }
  
  ### degree
  if (weightDeg) {
    deg <- deg_unnorm <- igraph::strength(net)
    deg_lcc <- strength(net_lcc)
    
  } else {
    deg <- igraph::degree(net, normalized = normDeg)
    deg_unnorm <- igraph::degree(net)
  }
  
  if (centrLCC) {
    deg[!names(deg) %in% lccNames] <- 0
    deg_unnorm[!names(deg_unnorm) %in% lccNames] <- 0
  }
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #-------------------------------
  ### betweenness centrality (based on distances)
  
  if (verbose == 2) {
    message("Betweenness centrality ... ", appendLF = FALSE)
  }
  
  if (centrLCC) {
    betw <- betw_unnorm <- rep(0, ncol(adjaMat))
    names(betw) <- names(betw_unnorm) <- colnames(adjaMat)
    
    betw.tmp <- igraph::betweenness(dissnet_lcc, normalized = normBetw)
    betw_unnorm.tmp <- igraph::betweenness(dissnet_lcc)
    
    betw[names(betw.tmp)] <- betw.tmp
    betw_unnorm[names(betw_unnorm.tmp)] <- betw_unnorm.tmp
    
  } else {
    betw <- igraph::betweenness(dissnet, normalized = normBetw)
    betw_unnorm <- igraph::betweenness(dissnet)
  }
  
  betw[is.nan(betw)] <- 0
  betw_unnorm[is.nan(betw_unnorm)] <- 0
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #-------------------------------
  ### closeness centrality (based on distances)
  
  if (verbose == 2) {
    message("Closeness centrality ... ", appendLF = FALSE)
  }
  
  if (centrLCC) {
    close_unnorm <- rep(0, ncol(adjaMat))
    names(close_unnorm) <- colnames(adjaMat)
    
    sPath_rev <- 1/sPath_lcc
    diag(sPath_rev) <- NA
    
    close_unnorm.tmp <- sapply(1:nrow(sPath_rev), function(i) {
      sum(sPath_rev[i,], na.rm = TRUE)
    })
    names(close_unnorm.tmp) <- lccNames
    close_unnorm[lccNames] <- close_unnorm.tmp
    
    if (normClose) {
      # normalize closeness by n-1 
      close <- close_unnorm / (lccSize - 1)
    } else {
      close <- close_unnorm
    }
    
  } else {
    #if (nComp > 1 && sPathNorm) {
    #warning("Normalized shortest paths depend on average dissimilarity, which
    #may be biased because infinite paths between unconnected nodes are ignored. 
    #Hence, closeness centrality may also be biased and should either be based 
    #on non-normalized shortest paths or be computed only for the LCC.")
    #}
    
    sPath_rev <- 1/sPath
    diag(sPath_rev) <- NA
    
    close_unnorm <- sapply(1:nrow(sPath_rev), function(i) {
      sum(sPath_rev[i,], na.rm = TRUE)
    })
    names(close_unnorm) <- colnames(adjaMat)
    
    if (normClose) {
      # normalize closeness by n-1 
      close <- close_unnorm / (nNodes - 1)
    } else {
      close <- close_unnorm
    }
  }
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #-------------------------------
  ### Eigenvector centrality
  
  if (verbose == 2) {
    message("Eigenvector centrality ... ", appendLF = FALSE)
  }
  
  if (!centrLCC && nComp > 1) {
    
    dgcount[dgcount == 1] <- 0
    
    vnumb <- sum(unlist(dgcount))
    
    ev <- numeric(0)
    
    for (i in seq_along(dg_net)) {
      ev <- c(ev,
              igraph::eigen_centrality(
                dg_net[[i]])$vector * (dgcount[i] / vnumb))
    }
    
    eigen <- ev[colnames(adjaMat)]
    
  } else {
    eigen.tmp <- igraph::eigen_centrality(net_lcc)$vector

    eigen <- numeric(nNodes)
    names(eigen) <- colnames(adjaMat)
    eigen[names(eigen.tmp)] <- eigen.tmp
  }
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #== hubs and Jaccard index ================================================
  
  if (verbose == 2) {
    if (lnormFit) {
      message("\nCompute hubs (based on log-normal quantiles... ", 
              appendLF = FALSE)
    } else {
      message("\nCompute hubs (based on empirical quantiles) ... ", 
              appendLF = FALSE)
    }
    
  }
  
  if (lnormFit) {
    # identify nodes with highest centrality value
    pdeg <- try(MASS::fitdistr(deg_unnorm[deg_unnorm>0], "lognormal")$estimate, 
                silent = TRUE)
    
    if (inherits(pdeg, "try-error")) {
      topdeg <- hubdeg <- NULL
      
    } else {
      hubdeg <- names(deg_unnorm[deg_unnorm > stats::qlnorm(hubQuant, 
                                                            pdeg[1], 
                                                            pdeg[2])])
      
      if (jaccard) {
        topdeg <- names(deg_unnorm[deg_unnorm > stats::qlnorm(jaccQuant, 
                                                              pdeg[1], 
                                                              pdeg[2])])
      } else {
        topdeg <- NULL
      }
    }
    
    pbetw <- try(MASS::fitdistr(betw_unnorm[betw_unnorm>0], 
                                "lognormal")$estimate, 
                 silent = TRUE)
    
    if (inherits(pbetw, "try-error")) {
      topbetw <- hubbetw <- NULL
    } else {
      hubbetw <- names(betw_unnorm[betw_unnorm > stats::qlnorm(hubQuant, 
                                                               pbetw[1], 
                                                               pbetw[2])])
      if (jaccard) {
        topbetw <- names(betw_unnorm[betw_unnorm > stats::qlnorm(jaccQuant, 
                                                                 pbetw[1], 
                                                                 pbetw[2])])
      } else {
        topbetw <- NULL
      }
    }
    
    pclose <- try(MASS::fitdistr(close_unnorm[close_unnorm>0], 
                                 "lognormal")$estimate, 
                  silent = TRUE)
    
    if (inherits(pclose, "try-error")) {
      topclose <- hubclose <- NULL
    } else {
      hubclose <- names(close_unnorm[close_unnorm > stats::qlnorm(hubQuant, 
                                                                  pclose[1], 
                                                                  pclose[2])])
      if (jaccard) {
        topclose <- names(close_unnorm[close_unnorm > stats::qlnorm(jaccQuant, 
                                                                    pclose[1], 
                                                                    pclose[2])])
      } else {
        topclose <- NULL
      }
    }
    
    peigen <- try(MASS::fitdistr(eigen[eigen>0], 
                                 "lognormal")$estimate, 
                  silent = TRUE)
    
    if (inherits(peigen, "try-error")) {
      topeigen <- hubeigen <- NULL
    } else {
      hubeigen <- names(eigen[eigen > stats::qlnorm(hubQuant, 
                                                                  peigen[1], 
                                                                  peigen[2])])
      if (jaccard) {
        topeigen <- names(eigen[eigen > stats::qlnorm(jaccQuant, 
                                                                    peigen[1], 
                                                                    peigen[2])])
      } else {
        topeigen <- NULL
      }
    }
    
  } else {
    hubdeg <- names(deg[deg > quantile(deg, hubQuant)])
    if (jaccard) {
      topdeg <- names(deg[deg > quantile(deg, jaccQuant)])
    } else {
      topdeg <- NULL
    }
    
    hubbetw <- names(betw[betw > quantile(betw, hubQuant)])
    if (jaccard) {
      topbetw <- names(betw[betw > quantile(betw, jaccQuant)])
    } else {
      topbetw <- NULL
    }
    
    hubclose <- names(close[close > quantile(close, hubQuant)])
    if (jaccard) {
      topclose <- names(close[close > quantile(close, jaccQuant)])
    } else {
      topclose <- NULL
    }
    
    hubeigen <- names(eigen[eigen > quantile(eigen, hubQuant)])
    if (jaccard) {
      topeigen <- names(eigen[eigen > quantile(eigen, jaccQuant)])
    } else {
      topeigen <- NULL
    }
  }
  
  ###############
  # identify hub nodes
  hubparams <-  list()
  if ("degree" %in% hubPar) {
    hubparams <- c(hubparams, list(hubdeg))
  }
  if ("betweenness" %in% hubPar) {
    hubparams <- c(hubparams, list(hubbetw))
  }
  if ("closeness" %in% hubPar) {
    hubparams <- c(hubparams, list(hubclose))
  }
  if ("eigenvector" %in% hubPar) {
    hubparams <- c(hubparams, list(hubeigen))
  }
  
  hubs <- Reduce(intersect, hubparams)
  
  if (verbose == 2) {
    message("Done.")
  }
  
  #== Graphlet-based measures ==================================================
  
  if (graphlet) {
    if (verbose == 2) {
      message("Compute GCM ... ", appendLF = FALSE)
    }
    
    graphlet <- calcGCM(adjaMat, orbits = orbits)
    gcmtest <- testGCM(graphlet, verbose = FALSE)
    graphlet$pvals <- gcmtest$pvals1
    graphlet$pAdjust <- gcmtest$pAdjust1
    graphlet <- graphlet[c(2, 1, 3, 4)]
    class(graphlet) <- "GCM"
    
    graphlet_lcc <- calcGCM(adjaMat_lcc, orbits = orbits)
    gcmtest <- testGCM(graphlet_lcc, verbose = FALSE)
    graphlet_lcc$pvals <- gcmtest$pvals1
    graphlet_lcc$pAdjust <- gcmtest$pAdjust1
    graphlet_lcc <- graphlet_lcc[c(2, 1, 3, 4)]
    class(graphlet_lcc) <- "GCM"
    
    if (verbose == 2) {
      message("Done.")
    }
    
  } else {
    graphlet <- graphlet_lcc <- NA
  }
  
  #========================================================================
  
  output <-list(nComp = nComp,
                compSize = compSize,
                lccNames = lccNames,
                clust = clust,
                tree = tree,
                clust_lcc = clust_lcc,
                tree_lcc = tree_lcc,
                deg = deg,
                deg_unnorm = deg_unnorm,
                betw = betw,
                betw_unnorm = betw_unnorm,
                close = close,
                close_unnorm = close_unnorm,
                eigen = eigen,
                lccSize = lccSize,
                lccSizeRel = lccSizeRel,
                avDiss = avDiss,
                avDiss_lcc = avDiss_lcc,
                avPath = avPath,
                avPath_lcc = avPath_lcc,
                vertconnect = vertconnect,
                vertconnect_lcc = vertconnect_lcc,
                edgeconnect = edgeconnect,
                edgeconnect_lcc = edgeconnect_lcc,
                natConnect = natConnect,
                natConnect_lcc = natConnect_lcc,
                clustCoef = clustCoef,
                clustCoef_lcc = clustCoef_lcc,
                density = density,
                density_lcc = density_lcc,
                modul = modul,
                modul_lcc = modul_lcc,
                pep = pep,
                pep_lcc = pep_lcc,
                hubs = hubs,
                topdeg = topdeg,
                topbetw = topbetw,
                topclose = topclose,
                topeigen = topeigen,
                graphlet = graphlet,
                graphlet_lcc = graphlet_lcc,
                adjaMat_lcc = adjaMat_lcc)
  
  return(output)
}


# ===== End R/dot-calcProps.R =====

# ===== Begin R/dot-checkArgsCreateAP.R =====

# Argument checking for function createAssoPerm()

#' @keywords internal

.checkArgsCreateAP <- function(args) {

  # Variable for collecting error messages
  errs <- list()
  errs$nerr <- 0
  #errs$msg <- NULL
  
  #-------------------
  # class
  errs <- .checkArg(cond = inherits(args$x, "microNetProps") | 
                      inherits(args$x, "microNet"), 
                    msg = paste0("\"x\" must be of class \"microNet\" ", 
                                 "or \"microNetProps\" (returned by ", 
                                 "netConstruct() or netAnalyze())."), 
                    errs = errs)
                    
  #-------------------
  # computeAsso
  errs <- .checkArg(cond = is.logical(args$computeAsso), 
                    msg = "\"computeAsso\" must be logical", 
                    errs = errs)
  
  #-------------------
  # nPerm
  errs <- .checkArg(cond = (is.numeric(args$nPerm) & args$nPerm >= 0), 
                    msg = "\"nPerm\" must be an integer >= 0", 
                    errs = errs)
  
  args$nPerm <- as.integer(args$nPerm)
  
  #-------------------
  # cores
  errs <- .checkArg(cond = (is.numeric(args$cores) & args$cores >= 0), 
                    msg = "\"cores\" must be an integer >= 0", 
                    errs = errs)
  
  args$cores <- as.integer(args$cores) 
  
  #-------------------
  # seed
  if (!is.null(args$seed)) {
    errs <- .checkArg(cond = is.numeric(args$seed), 
                      msg = "\"seed\" must be numeric (is interpreted as integer)", 
                      errs = errs)
    
    args$seed <- as.integer(args$seed) 
  }

  #-------------------
  # fileStoreAssoPerm
  errs <- .checkArg(cond = is.character(args$fileStoreAssoPerm), 
                    msg = "\"fileStoreAssoPerm\" must be of type character", 
                    errs = errs)
  
  errs <- .checkArg(cond = length(args$fileStoreAssoPerm) == 1, 
                    msg = "\"fileStoreAssoPerm\" must be of length 1", 
                    errs = errs)
  
  #-------------------
  # append
  errs <- .checkArg(cond = is.logical(args$append), 
                    msg = "\"append\" must be logical", 
                    errs = errs)
  
  #-------------------
  # storeCountsPerm
  errs <- .checkArg(cond = is.logical(args$storeCountsPerm), 
                    msg = "\"storeCountsPerm\" must be logical", 
                    errs = errs)
  
  #-------------------
  # fileStoreCountsPerm
  if (args$storeCountsPerm) {
    errs <- .checkArg(cond = is.character(args$fileStoreCountsPerm), 
                      msg = "\"fileStoreCountsPerm\" must be of type character", 
                      errs = errs)
    
    errs <- .checkArg(cond = length(args$fileStoreCountsPerm) == 2, 
                      msg = "\"fileStoreCountsPerm\" must be of length 2", 
                      errs = errs)
  }
  
  #-------------------
  # logFile
  if (!is.null(args$logFile)) {
    errs <- .checkArg(cond = is.character(args$logFile), 
                      msg = "\"logFile\" must be of type character", 
                      errs = errs)
  }
  
  #-------------------
  # verbose
  errs <- .checkArg(cond = is.logical(args$verbose), 
                    msg = "\"verbose\" must be logical", 
                    errs = errs)
  
  #-----------------------------------------------------------------------------
  
  if (errs$nerr > 0) {
    # Get function call of netCompare()
    fn_call <- sys.call(-1)
    fn_call <- utils::capture.output(fn_call)
    
    # Remove white space
    fn_call <- gsub("\\s+", " ", fn_call)
    
    # Enumerate only for more than one errors
    if (errs$nerr == 1) {
      errvec <- paste0(errs$msg, collapse = "\n")
    } else {
      errvec <- paste0(1:errs$nerr, ": ", errs$msg, collapse = "\n")
    }
    
    # Temporarily change allowed length of messages
    tmp <- options("warning.length")
    options(warning.length = 5000L)
    stop("\nin ", fn_call , "\n", errvec, call.=FALSE)
    options(warning.length = tmp$warning.length)
  }
  
  return(args)
}





# ===== End R/dot-checkArgsCreateAP.R =====

# ===== Begin R/dot-checkArgsDiffnet.R =====

# Argument checking for function diffnet()

#' @keywords internal

.checkArgsDiffnet <- function(args) {
  
  # Variable for collecting error messages
  errs <- list()
  errs$nerr <- 0
  #errs$msg <- NULL
  
  #-------------------
  # x
  errs <- 
    .checkArg(cond = inherits(args$x, "microNet"), 
              msg = paste0("\"x\" must be of class \"microNet\" returned by ", 
                           "netConstruct()."), 
              errs = errs)
  
  if (args$x$assoType == "dissimilarity") {
    stop("Differential network not implemented for dissimilarity-based ", 
         "networks.")
  }
  
  if (is.null(args$x$assoMat2)) {
    stop("\"x\" is a single network. Differential network cannot be computed.")
  }
  
  #-------------------
  # diffMethod
  choices <- c("discordant", "permute", "fisherTest")
  
  args$diffMethod <- try(match.arg(args$diffMethod, choices), silent = TRUE)
  
  if (inherits(args$diffMethod, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("diffMethod", choices), 
                errs = errs)
  }
  
  if (args$diffMethod == "permute" && args$x$parameters$dataType != "counts") {
    stop(paste0("Permutation test only possible if count matrices were used ", 
                "for network construction. Use Fisher test instead."))
  }
  
  if (args$diffMethod == "discordant" && 
      args$x$parameters$dataType != "counts") {
    stop(paste0("Discordant method only possible if count matrices were used ", 
                "for network construction. Use Fisher test instead."))
  }
  
  #-------------------
  # discordThresh
  errs <- 
    .checkArg(cond = is.numeric(args$discordThresh) & 
                length(args$discordThresh) == 1 & 
                args$discordThresh[1] >= 0 & args$discordThresh[1] <= 1, 
              msg = "\"discordThresh\" must be a numeric value in [0, 1].", 
              errs = errs)
  
  #-------------------
  # n1, n2
  if (args$diffMethod == "fisherTest" && 
      args$x$parameters$dataType != "counts") {
    errs <- 
      .checkArg(is.numeric(args$n1) & length(args$n1) == 1 &
                  is.numeric(args$n2) & length(args$n2) == 1,
                msg = paste0("\"n1\" and \"n2\" must be single numeric values ", 
                             "(needed because count matrices are missing)."), 
                errs = errs)
  }

  if (!is.null(args$n1)) {
    args$n1 <- as.integer(args$n1)
  }
  
  if (!is.null(args$n2)) {
    args$n2 <- as.integer(args$n2)
  }
  
  #-------------------
  # fisherTrans
  errs <- .checkArg(cond = is.logical(args$fisherTrans), 
                    msg = "\"fisherTrans\" must be logical.", 
                    errs = errs)
  #-------------------
  # nPerm
  errs <- .checkArg(cond = is.numeric(args$nPerm) & length(args$nPerm) == 1 &
                      args$nPerm[1] >= 0, 
                    msg = paste0("\"nPerm\" must be a single numeric value ", 
                                 "(is interpreted as integer)."), 
                    errs = errs)
  
  args$nPerm <- as.integer(args$nPerm) 
  
  #-------------------
  # permPvalsMethod
  if (args$permPvalsMethod != "pseudo") args$permPvalsMethod <- "pseudo"
  
  #-------------------
  # cores
  errs <- .checkArg(cond = (is.numeric(args$cores) & args$cores >= 0), 
                    msg = "\"cores\" must be an integer >= 0.", 
                    errs = errs)
  
  args$cores <- as.integer(args$cores)  
  
  #-------------------
  # verbose
  if (args$verbose %in% c(0,1)) {
    args$verbose <- as.logical(args$verbose)
    
  } else {
    errs <- 
      .checkArg(cond = is.logical(args$verbose) & length(args$verbose) == 1, 
                msg = "\"verbose\" must be logical.", 
                errs = errs)
  }
  
  #-------------------
  # logFile
  if (!is.null(args$logFile)) {
    errs <- 
      .checkArg(cond = is.character(args$logFile) & length(args$logFile) == 1, 
                msg = "\"logFile\" must be logical.", 
                errs = errs)
  }
  
  #-------------------
  # seed
  if (!is.null(args$seed)) {
    errs <- .checkArg(cond = is.numeric(args$seed), 
                      msg = "\"seed\" must be an integer >= 0.", 
                      errs = errs)
    
    args$seed <- as.integer(args$seed) 
  }
  
  #-------------------
  # alpha
  errs <- 
    .checkArg(cond = is.numeric(args$alpha) & length(args$alpha) == 1 & 
                args$alpha[1] >= 0, 
              msg = "\"alpha\" must be a numeric value in [0, 1].", 
              errs = errs)
  
  if (is.numeric(args$alpha) & length(args$alpha) == 1 & args$alpha > 1) {
    args$alpha <- args$alpha / 100
    message("\"alpha\" transformed to ", args$alpha, ".")
  }
  
  #-------------------
  # adjust
  choices <- c(p.adjust.methods, "lfdr", "adaptBH")
  
  args$adjust <- try(match.arg(args$adjust, choices), silent = TRUE)
  
  if (inherits(args$adjust, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("adjust", choices), 
                errs = errs)
  }
  
  #-------------------
  # lfdrThresh
  errs <- 
    .checkArg(cond = is.numeric(args$lfdrThresh) & 
                length(args$lfdrThresh) == 1 & 
                args$lfdrThresh[1] >= 0 & args$lfdrThresh[1] <= 1, 
              msg = "\"lfdrThresh\" must be a numeric value in [0, 1].", 
              errs = errs)
  
  #-------------------
  # trueNullMethod
  choices <- c("convest", "lfdr", "mean", "hist", "farco")
  
  args$trueNullMethod <- try(match.arg(args$trueNullMethod, choices), 
                             silent = TRUE)
  
  if (inherits(args$trueNullMethod, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("trueNullMethod", choices), 
                errs = errs)
  }
  
  #-------------------
  # pvalsVec
  
  #-------------------
  # fileLoadAssoPerm
  if (!is.null(args$fileLoadAssoPerm)) {
    errs <- .checkArg(cond = is.character(args$fileLoadAssoPerm), 
                      msg = "\"fileLoadAssoPerm\" must be of type character.", 
                      errs = errs)
    
    errs <- .checkArg(cond = length(args$fileLoadAssoPerm) == 1, 
                      msg = "\"fileLoadAssoPerm\" must be of length 1.", 
                      errs = errs)
  }
  
  #-------------------
  # fileLoadCountsPerm
  
  if (!is.null(args$fileLoadCountsPerm)) {
    errs <- .checkArg(cond = is.character(args$fileLoadCountsPerm), 
                      msg = "\"fileLoadCountsPerm\" must be of type character.", 
                      errs = errs)
    
    errs <- .checkArg(cond = length(args$fileLoadCountsPerm) == 2, 
                      msg = "\"fileLoadCountsPerm\" must be of length 2.", 
                      errs = errs)
  }
  
  #-------------------
  # storeAssoPerm
  errs <- .checkArg(cond = is.logical(args$storeAssoPerm), 
                    msg = "\"storeAssoPerm\" must be logical.", 
                    errs = errs)
  
  #-------------------
  # fileStoreAssoPerm
  if (args$storeAssoPerm) {
    errs <- .checkArg(cond = is.character(args$fileStoreAssoPerm), 
                      msg = "\"fileStoreAssoPerm\" must be of type character.", 
                      errs = errs)
    
    errs <- .checkArg(cond = length(args$fileStoreAssoPerm) == 1, 
                      msg = "\"fileStoreAssoPerm\" must be of length 1.", 
                      errs = errs)
  }
  
  #-------------------
  # storeCountsPerm
  errs <- .checkArg(cond = is.logical(args$storeCountsPerm), 
                    msg = "\"storeCountsPerm\" must be logical.", 
                    errs = errs)
  
  #-------------------
  # fileStoreCountsPerm
  if (args$storeCountsPerm) {
    errs <- .checkArg(cond = is.character(args$fileStoreCountsPerm), 
                      msg = "\"fileStoreCountsPerm\" must be of type character.", 
                      errs = errs)
    
    errs <- .checkArg(cond = length(args$fileStoreCountsPerm) == 2, 
                      msg = "\"fileStoreCountsPerm\" must be of length 2.", 
                      errs = errs)
  }
  
  #-----------------------------------------------------------------------------
  # Install limma package
  
  if (args$diffMethod != "discordant" && args$adjust == "adaptBH" && 
      !requireNamespace("limma", quietly = TRUE)) {
    
    message("Installing missing package \"limma\" ...")
    
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      utils::install.packages("BiocManager")
    }
    
    BiocManager::install("limma", dependencies = TRUE)
    message("Done.")
    
    message("Check whether installed package can be loaded ...")
    requireNamespace("limma")
    message("Done.")
  }
  
  #-----------------------------------------------------------------------------
  if (errs$nerr > 0) {
    # Get function call of netCompare()
    fn_call <- sys.call(-1)
    fn_call <- utils::capture.output(fn_call)
    
    # Remove white space
    fn_call <- gsub("\\s+", " ", fn_call)
    
    # Enumerate only for more than one errors
    if (errs$nerr == 1) {
      errvec <- paste0(errs$msg, collapse = "\n")
    } else {
      errvec <- paste0(1:errs$nerr, ": ", errs$msg, collapse = "\n")
    }
    
    # Temporarily change allowed length of messages
    tmp <- options("warning.length")
    options(warning.length = 5000L)
    stop("\nin ", fn_call , "\n", errvec, call.=FALSE)
    options(warning.length = tmp$warning.length)
  }
  
  return(args)
}

# ===== End R/dot-checkArgsDiffnet.R =====

# ===== Begin R/dot-checkArgsNetAna.R =====

# Argument checking for function netAnalyze()

#' @keywords internal

.checkArgsNetAna <- function(args) {
  
  # Variable for collecting error messages
  errs <- list()
  errs$nerr <- 0
  #errs$msg <- NULL
  
  #-------------------
  # class
  errs <- 
    .checkArg(cond = inherits(args$net, "microNet"), 
              msg = paste0("\"net\" must be of class \"microNet\" returned by ", 
                           "netConstruct()."), 
              errs = errs)
  
  #-------------------
  # centrLCC
  errs <- 
    .checkArg(cond = is.logical(args$centrLCC), 
              msg = "\"centrLCC\" must be logical.", 
              errs = errs)
  
  #-------------------
  # avDissIgnoreInf
  errs <- 
    .checkArg(cond = is.logical(args$avDissIgnoreInf), 
              msg = "\"avDissIgnoreInf\" must be logical.", 
              errs = errs)
  
  #-------------------
  # sPathAlgo
  choices <- c("automatic", "unweighted", "dijkstra", "bellman-ford",  
               "johnson")
  
  args$sPathAlgo <- try(match.arg(args$sPathAlgo, choices), silent = TRUE)
  
  if (inherits(args$sPathAlgo, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("sPathAlgo", choices), 
                errs = errs)
  }
  
  #-------------------
  # sPathNorm
  errs <- 
    .checkArg(cond = is.logical(args$sPathNorm), 
              msg = "\"sPathNorm\" must be logical.", 
              errs = errs)
  
  #-------------------
  # normNatConnect
  errs <- 
    .checkArg(cond = is.logical(args$normNatConnect), 
              msg = "\"normNatConnect\" must be logical.", 
              errs = errs)
  
  #-------------------
  # clustMethod
  
  if (is.null(args$clustMethod)) {
    if (args$net$assoType == "dissimilarity") {
      args$clustMethod <- "hierarchical"
    } else {
      args$clustMethod <- "cluster_fast_greedy"
    }
    
  } else {
    choices <- c("none", 
                 "hierarchical",
                 "cluster_edge_betweenness",
                 "cluster_fast_greedy",
                 "cluster_leading_eigen",
                 "cluster_louvain",
                 "cluster_optimal",
                 "cluster_spinglass",
                 "cluster_walktrap")
    
    args$clustMethod <- try(match.arg(args$clustMethod, choices), silent = TRUE)
    
    if (inherits(args$clustMethod, "try-error")) {
      errs <- 
        .checkArg(cond = FALSE, 
                  msg = .getMatchArgTxt("clustMethod", choices), 
                  errs = errs)
    }
  }
  
  #-------------------
  # clustPar
  if (!is.null(args$clustPar)) {
    errs <- 
      .checkArg(cond = is.list(args$clustPar), 
                msg = "\"clustPar\" must be a list", 
                errs = errs)
  }

  #-------------------
  # clustPar2
  if (is.null(args$clustPar2)) {
    args$clustPar2 <- args$clustPar
    
  } else {
    errs <- 
      .checkArg(cond = is.list(args$clustPar2), 
                msg = "\"clustPar2\" must be a list", 
                errs = errs)
  }
  
  #-------------------
  # weightClustCoef
  errs <- 
    .checkArg(cond = is.logical(args$weightClustCoef), 
              msg = "\"weightClustCoef\" must be logical.", 
              errs = errs)
  
  #-------------------
  # hubPar
  choices <- c("degree", "betweenness", "closeness", "eigenvector")
  
  args$hubPar <- try(match.arg(args$hubPar, choices, several.ok = TRUE), 
                     silent = TRUE)
  
  if (inherits(args$hubPar, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("hubPar", choices), 
                errs = errs)
  }

  #-------------------
  # hubQuant
  errs <- 
    .checkArg(cond = is.numeric(args$hubQuant) & length(args$hubQuant) == 1 & 
                args$hubQuant[1] >= 0 & args$hubQuant[1] <= 1, 
              msg = "\"hubQuant\" must be a single numeric value in [0,1]", 
              errs = errs)

  #-------------------
  # lnormFit
  errs <- 
    .checkArg(cond = is.logical(args$lnormFit), 
              msg = "\"lnormFit\" must be logical.", 
              errs = errs)
  
  #-------------------
  # weightDeg
  errs <- 
    .checkArg(cond = is.logical(args$weightDeg), 
              msg = "\"weightDeg\" must be logical.", 
              errs = errs)
  
  #-------------------
  # normDeg
  errs <- 
    .checkArg(cond = is.logical(args$normDeg), 
              msg = "\"normDeg\" must be logical.", 
              errs = errs)
  
  #-------------------
  # normBetw
  errs <- 
    .checkArg(cond = is.logical(args$normBetw), 
              msg = "\"normBetw\" must be logical.", 
              errs = errs)
  
  #-------------------
  # normClose
  errs <- 
    .checkArg(cond = is.logical(args$normClose), 
              msg = "\"normClose\" must be logical.", 
              errs = errs)
  
  #-------------------
  # normEigen
  
  if (lifecycle::is_present(args$normEigen)) {
    if (isTRUE(args$normEigen)) {
      lifecycle::deprecate_soft(
        "1.2.0",
        "netAnalyze(normEigen)",
        details = "netAnalyze() will always behave as if normEigen=TRUE were used (due to changes in igraph)."
      )
    } else {
      lifecycle::deprecate_warn(
        "1.2.0",
        "netAnalyze(normEigen = 'always as if TRUE')",
        details = "Normalization is always performed (due to changes in igraph)."
      )
    }
  }
  
  #-------------------
  # connectivity
  errs <- 
    .checkArg(cond = is.logical(args$connectivity), 
              msg = "\"connectivity\" must be logical.", 
              errs = errs)
  
  #-------------------
  # graphlet
  errs <- 
    .checkArg(cond = is.logical(args$graphlet), 
              msg = "\"graphlet\" must be logical.", 
              errs = errs)
  
  if (args$graphlet) {
    #-------------------
    # orbits
    errs <- 
      .checkArg(cond = is.numeric(args$orbits), 
                msg = "\"orbits\" vector must be numeric.", 
                errs = errs)
    
    errs <- 
      .checkArg(length(args$orbits) >= 2 & 
                  length(args$orbits) <= 15 &
                  all(args$orbits %in% 0:14), 
                msg = "Only orbits 0 to 14 (from 4-node graphlets) are allowed.", 
                errs = errs)
    
    #-------------------
    # gcmHeat
    errs <- 
      .checkArg(cond = is.logical(args$gcmHeat), 
                msg = "\"gcmHeat\" must be logical.", 
                errs = errs)
    
    #-------------------
    # gcmHeatLCC
    errs <- 
      .checkArg(cond = is.logical(args$gcmHeatLCC), 
                msg = "\"gcmHeatLCC\" must be logical.", 
                errs = errs)
  }


  #-------------------
  # verbose
  errs <- .checkArg(cond = is.logical(args$verbose) | 
                      (is.numeric(args$verbose) & args$verbose %in% c(0:2)), 
                    msg = "\"verbose\" must be logical or a value in 0:2.", 
                    errs = errs)
  
  args$verbose <- as.numeric(args$verbose)
  
  #-----------------------------------------------------------------------------
  if (errs$nerr > 0) {
    # Get function call of netCompare()
    fn_call <- sys.call(-1)
    fn_call <- utils::capture.output(fn_call)
    
    # Remove white space
    fn_call <- gsub("\\s+", " ", fn_call)
    
    # Enumerate only for more than one errors
    if (errs$nerr == 1) {
      errvec <- paste0(errs$msg, collapse = "\n")
    } else {
      errvec <- paste0(1:errs$nerr, ": ", errs$msg, collapse = "\n")
    }
    
    # Temporarily change allowed length of messages
    tmp <- options("warning.length")
    options(warning.length = 5000L)
    stop("\nin ", fn_call , "\n", errvec, call.=FALSE)
    options(warning.length = tmp$warning.length)
  }
  
  return(args)
}





# ===== End R/dot-checkArgsNetAna.R =====

# ===== Begin R/dot-checkArgsNetComp.R =====

# Argument checking for function netCompare()

#' @keywords internal

.checkArgsNetComp <- function(args) {
  
  # Variable for collecting error messages
  errs <- list()
  errs$nerr <- 0
  #errs$msg <- NULL
  
  #-------------------
  # class
  errs <- .checkArg(cond = inherits(args$x, "microNetProps"), 
                    msg = paste0("\"x\" must be of class \"microNetProps\" ", 
                                 "(returned by netAnalyze())"), 
                    errs = errs)
  
  #-------------------
  # permTest
  errs <- .checkArg(cond = is.logical(args$permTest), 
                    msg = "\"permTest\" must be logical", 
                    errs = errs)
  
  #-------------------
  # gcd
  errs <- .checkArg(cond = is.logical(args$gcd), 
                    msg = "\"gcd\" must be logical", 
                    errs = errs)
  
  if (args$gcd) {
    #-------------------
    # gcdOrb
    errs <- 
      .checkArg(cond = is.numeric(args$gcdOrb), 
                msg = "\"gcdOrb\" vector must be numeric.", 
                errs = errs)
    
    errs <- 
      .checkArg(length(args$gcdOrb) >= 2 & 
                  length(args$gcdOrb) <= 15 &
                  all(args$gcdOrb %in% 0:14), 
                msg = "Only gcdOrb 0 to 14 (from 4-node graphlets) are allowed.", 
                errs = errs)
  }
  
  #-------------------
  # verbose
  errs <- .checkArg(cond = is.logical(args$verbose), 
                    msg = "\"verbose\" must be logical", 
                    errs = errs)
  
  #-------------------
  # storeAssoPerm
  errs <- .checkArg(cond = is.logical(args$storeAssoPerm), 
                    msg = "\"storeAssoPerm\" must be logical", 
                    errs = errs)
  
  #-------------------
  # storeCountsPerm
  errs <- .checkArg(cond = is.logical(args$storeCountsPerm), 
                    msg = "\"storeCountsPerm\" must be logical", 
                    errs = errs)
  
  #-------------------
  # returnPermProps
  errs <- .checkArg(cond = is.logical(args$returnPermProps), 
                    msg = "\"returnPermProps\" must be logical", 
                    errs = errs)
  
  #-------------------
  # returnPermCentr
  errs <- .checkArg(cond = is.logical(args$returnPermCentr), 
                    msg = "\"returnPermCentr\" must be logical", 
                    errs = errs)
  
  #-------------------
  # lnormFit
  if (!is.null(args$lnormFit)) {
    errs <- .checkArg(cond = is.logical(args$lnormFit), 
                      msg = "\"lnormFit\" must be logical", 
                      errs = errs)
  }
  
  #-------------------
  # jaccQuant
  errs <- .checkArg(cond = (args$jaccQuant >= 0 & args$jaccQuant <= 1), 
                    msg = "\"jaccQuant\" must be in [0,1]", 
                    errs = errs)
  
  #-------------------
  # nPerm
  errs <- .checkArg(cond = (is.numeric(args$nPerm) & args$nPerm >= 0), 
                    msg = "\"nPerm\" must be an integer >= 0", 
                    errs = errs)

  args$nPerm <- as.integer(args$nPerm)
  
  #-------------------
  # adjust
  args$adjust <- match.arg(args$adjust, c(p.adjust.methods, "lfdr", "adaptBH"))
  
  #-------------------
  # trueNullMethod
  args$trueNullMethod <- match.arg(args$trueNullMethod, c("convest", "lfdr", 
                                                          "mean", "hist", 
                                                          "farco"))
  
  #-------------------
  # nPermRand
  errs <- .checkArg(cond = (is.numeric(args$nPermRand) & args$nPermRand >= 0), 
                    msg = "\"nPermRand\" must be an integer >= 0", 
                    errs = errs)
  
  args$nPermRand <- as.integer(args$nPermRand)
  
  #-------------------
  # cores
  errs <- .checkArg(cond = (is.numeric(args$cores) & args$cores >= 0), 
                    msg = "\"cores\" must be an integer >= 0", 
                    errs = errs)
  
  args$cores <- as.integer(args$cores)  
  
  #-------------------
  # logFile
  if (!is.null(args$logFile)) {
    errs <- .checkArg(cond = is.character(args$logFile), 
                      msg = "\"logFile\" must be of type character", 
                      errs = errs)
  }
  
  #-------------------
  # storeCountsPerm
  if (args$permTest) {
    errs <- .checkArg(cond = args$x$paramsNetConstruct$dataType == "counts", 
                      msg = paste0("Permutation tests only possible if count ", 
                                   "tables were used for network construction."), 
                      errs = errs)
    
    #-------------------
    # fileLoadAssoPerm
    if (!is.null(args$fileLoadAssoPerm)) {
      errs <- .checkArg(cond = is.character(args$fileLoadAssoPerm), 
                        msg = "\"fileLoadAssoPerm\" must be of type character", 
                        errs = errs)
      
      errs <- .checkArg(cond = length(args$fileLoadAssoPerm) == 1, 
                        msg = "\"fileLoadAssoPerm\" must be of length 1", 
                        errs = errs)
    }
    
    #-------------------
    # fileLoadCountsPerm
    if (!is.null(args$fileLoadCountsPerm)) {
      errs <- .checkArg(cond = is.character(args$fileLoadCountsPerm), 
                        msg = "\"fileLoadCountsPerm\" must be of type character", 
                        errs = errs)
      
      errs <- .checkArg(cond = length(args$fileLoadCountsPerm) == 2, 
                        msg = "\"fileLoadCountsPerm\" must be of length 2", 
                        errs = errs)
    }
    
    #-------------------
    # fileStoreCountsPerm
    if (args$storeCountsPerm) {
      errs <- .checkArg(cond = is.character(args$fileStoreCountsPerm), 
                        msg = "\"fileStoreCountsPerm\" must be of type character", 
                        errs = errs)
      
      errs <- .checkArg(cond = length(args$fileStoreCountsPerm) == 2, 
                        msg = "\"fileStoreCountsPerm\" must be of length 2", 
                        errs = errs)
    }
    
    #-------------------
    # fileStoreAssoPerm
    if (args$storeAssoPerm) {
      errs <- .checkArg(cond = is.character(args$fileStoreAssoPerm), 
                        msg = "\"fileStoreAssoPerm\" must be of type character", 
                        errs = errs)
      
      errs <- .checkArg(cond = length(args$fileStoreAssoPerm) == 1, 
                        msg = "\"fileStoreAssoPerm\" must be of length 1", 
                        errs = errs)
    }
    
    #-------------------
    # assoPerm
    if (!is.null(args$assoPerm)) {
      errs <- .checkArg(cond = (is.list(args$assoPerm) & 
                                  length(args$assoPerm) == 2), 
                        msg = "\"assoPerm\" must be a list of length 2", 
                        errs = errs)
    }
    
    #-------------------
    # dissPerm
    if (!is.null(args$dissPerm)) {
      errs <- .checkArg(cond = (is.list(args$dissPerm) & 
                                  length(args$dissPerm) == 2), 
                        msg = "\"dissPerm\" must be a list of length 2", 
                        errs = errs)
    }
  }
  
  if (errs$nerr > 0) {
    # Get function call of netCompare()
    fn_call <- sys.call(-1)
    fn_call <- utils::capture.output(fn_call)
    
    # Remove white space
    fn_call <- gsub("\\s+", " ", fn_call)
    
    # Enumerate only for more than one errors
    if (errs$nerr == 1) {
      errvec <- paste0(errs$msg, collapse = "\n")
    } else {
      errvec <- paste0(1:errs$nerr, ": ", errs$msg, collapse = "\n")
    }
    
    # Temporarily change allowed length of messages
    tmp <- options("warning.length")
    options(warning.length = 5000L)
    stop("\nin ", fn_call , "\n", errvec, call.=FALSE)
    options(warning.length = tmp$warning.length)
  }
  
  return(args)
}

# ===== End R/dot-checkArgsNetComp.R =====

# ===== Begin R/dot-checkArgsNetConst.R =====

# Argument checking for function netConstruct()

#' @keywords internal

.checkArgsNetConst <- function(args) {
  
  # Variable for collecting error messages
  errs <- list()
  errs$nerr <- 0
  #errs$msg <- NULL
  
  #-------------------
  # class
  classes <- c("matrix", "phyloseq", "TreeSummarizedExperiment", 
               "SummarizedExperiment")
  
  errs <- 
    .checkArg(cond = inherits(args$data, classes), 
              msg = paste0("\"data\" must inherit from one of the classes: ",
                           paste(classes, collapse = ", "), "."), 
              errs = errs)
  
  if (!is.null(args$data2)) {
    errs <- 
      .checkArg(cond = inherits(args$data2, classes), 
                msg = paste0("\"data2\" must inherit from one of the classes: ",
                             paste(classes, collapse = ", "), "."), 
                errs = errs)
  }
  
  #-------------------
  # dataType
  
  choices <- c("counts", "association", "correlation", "partialCorr",
               "condDependence", "proportionality", "dissimilarity")
  
  args$dataType <- try(match.arg(args$dataType, choices), silent = TRUE)
  
  if (inherits(args$dataType, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("dataType", choices), 
                errs = errs)
  }
  
  if (args$dataType == "counts") {
    #-------------------
    # measure
    
    choices <- c("pearson",
                 "spearman",
                 "bicor",
                 "sparcc",
                 "cclasso",
                 "ccrepe",
                 "propr",
                 "spieceasi",
                 "spring",
                 "gcoda",
                 "euclidean",
                 "bray",
                 "kld",
                 "ckld",
                 "jeffrey",
                 "jsd",
                 "aitchison")
    
    args$measure <- try(match.arg(args$measure, choices), silent = TRUE)
    
    if (inherits(args$measure, "try-error")) {
      errs <- 
        .checkArg(cond = FALSE, 
                  msg = .getMatchArgTxt("measure", choices), 
                  errs = errs)
    }
    
    #-------------------
    # Set assoType
    args$assoType <-
      if (args$measure %in% c("pearson", "spearman", "bicor", "sparcc",
                              "cclasso", "ccrepe")) {
        "correlation"
      } else if (args$measure %in% c("propr")) {
        "proportionality"
      } else if (args$measure %in% c("spieceasi", "spring", "gcoda")) {
        "condDependence"
      } else if (args$measure %in% c("euclidean", "kld", "jeffrey", "jsd",
                                     "ckld", "aitchison", "bray")) {
        "dissimilarity"
      }
  } else {
    args$measure <- "none"
    args$assoType <- args$dataType
  }
  
  #-------------------
  # Set distNet
  args$distNet <- ifelse(args$assoType == "dissimilarity", TRUE, FALSE)
  
  #-------------------
  # matchDesign
  if (!is.null(args$matchDesign)) {
    errs <- 
      .checkArg(cond = is.numeric(args$matchDesign) & 
                  length(args$matchDesign) == 2, 
                msg = paste0("\"matchDesign\" must a numeric vector ", 
                             "of length 2."), 
                errs = errs)
  }
  
  #-------------------
  # measurePar
  if (!is.null(args$measurePar)) {
    errs <- 
      .checkArg(cond = is.list(args$measurePar), 
                msg = paste0("\"measurePar\" must be a list."), 
                errs = errs)
  }
  
  #-------------------
  # jointPrepro
  if (!is.null(args$jointPrepro)) {
    errs <- 
      .checkArg(cond = is.logical(args$jointPrepro), 
                msg = paste0("\"jointPrepro\" must be logical."), 
                errs = errs)
  }
  
  #-------------------
  # filtTax
  
  choices <- c("totalReads", "relFreq", "numbSamp",
               "highestVar", "highestFreq", "none")
  
  args$filtTax <- try(match.arg(args$filtTax, choices, several.ok = TRUE), 
                      silent = TRUE)
  
  if (inherits(args$filtTax, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("filtTax", choices), 
                errs = errs)
  }
  
  if (args$filtTax[1] != "none") {
    choices <- c( "totalReads", "relFreq", "numbSamp", 
                  "highestVar", "highestFreq")
    
    names(args$filtTaxPar) <- try(match.arg(names(args$filtTaxPar), choices, 
                                            several.ok = TRUE), 
                                  silent = TRUE)
    
    if (inherits(names(args$filtTaxPar), "try-error")) {
      errs <- 
        .checkArg(cond = FALSE, 
                  msg = .getMatchArgTxt("filtTaxPar", choices), 
                  errs = errs)
    }
  }
  
  #-------------------
  # filtSamp
  
  choices <- c("totalReads", "numbTaxa", "highestFreq",
               "none")
  
  args$filtSamp <- try(match.arg(args$filtSamp, choices, several.ok = TRUE), 
                       silent = TRUE)
  
  if (inherits(args$filtSamp, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("filtSamp", choices), 
                errs = errs)
  }
  
  if (args$filtSamp[1] != "none") {
    choices <- c( "totalReads", "numbTaxa", "highestFreq")
    
    names(args$filtSampPar) <- try(match.arg(names(args$filtSampPar), choices, 
                                             several.ok = TRUE), 
                                   silent = TRUE)
    
    if (inherits(names(args$filtSampPar), "try-error")) {
      errs <- 
        .checkArg(cond = FALSE, 
                  msg = .getMatchArgTxt("filtSampPar", choices), 
                  errs = errs)
    }
  }
  
  
  #-------------------
  # Check filtSamp and matchDesign
  
  if ((!"none" %in% args$filtSamp) && !is.null(args$matchDesign)) {
    stop("Filtering samples is not possible for matched subjects.")
    
    errs <- 
      .checkArg(cond = FALSE, 
                msg = paste0("Filtering samples is not possible ", 
                             "for matched subjects."), 
                errs = errs)
  }
  
  #-------------------
  # zeroMethod
  
  choices <- c("none", "pseudo", "pseudoZO", "multRepl", "alrEM", "bayesMult")
  
  args$zeroMethod <- try(match.arg(args$zeroMethod, choices), silent = TRUE)
  
  if (inherits(args$zeroMethod, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("zeroMethod", choices), 
                errs = errs)
  }
  
  if (!is.null(args$zeroPar)) {
    errs <- 
      .checkArg(cond = is.list(args$zeroPar), 
                msg = paste0("\"zeroPar\" must be a list."), 
                errs = errs)
  }
  
  #-------------------
  # normMethod
  
  choices <- c("none", "fractions", "TSS", "CSS", "COM", 
               "rarefy", "VST", "clr", "mclr")
  
  args$normMethod <- try(match.arg(args$normMethod, choices), silent = TRUE)
  
  if (inherits(args$normMethod, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("normMethod", choices), 
                errs = errs)
  }
  
  if (!is.null(args$normPar)) {
    errs <- 
      .checkArg(cond = is.list(args$normPar), 
                msg = paste0("\"normPar\" must be a list."), 
                errs = errs)
  }
  
  #-------------------
  # sparsMethod
  
  choices <- c("none", "t-test", "bootstrap",
               "threshold", "softThreshold", "knn")
  
  args$sparsMethod <- try(match.arg(args$sparsMethod, choices), silent = TRUE)
  
  if (inherits(args$sparsMethod, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("sparsMethod", choices), 
                errs = errs)
  }
  
  #-------------------
  # threshold
  if (args$sparsMethod == "threshold") {
    errs <- 
      .checkArg(cond = is.numeric(args$thresh), 
                msg = paste0("\"thresh\" must be numeric."), 
                errs = errs)
  }
  
  #-------------------
  # alpha
  if (args$sparsMethod %in% c("t-test", "bootstrap")) {
    errs <- 
      .checkArg(cond = is.numeric(args$alpha), 
                msg = paste0("\"alpha\" must be numeric."), 
                errs = errs)
  }
  
  #-------------------
  # adjust
  if (args$sparsMethod %in% c("t-test", "bootstrap")) {
    choices <- c(p.adjust.methods, "lfdr", "adaptBH")
    
    args$adjust <- try(match.arg(args$adjust, choices), silent = TRUE)
    
    if (inherits(args$adjust, "try-error")) {
      errs <- 
        .checkArg(cond = FALSE, 
                  msg = .getMatchArgTxt("adjust", choices), 
                  errs = errs)
    }
  }
  
  #-------------------
  # trueNullMethod
  if (args$adjust == "adaptBH") {
    choices <- c("farco", "lfdr", "mean", "hist", "convest")
    
    args$trueNullMethod <- try(match.arg(args$trueNullMethod, choices), 
                               silent = TRUE)
    
    if (inherits(args$trueNullMethod, "try-error")) {
      errs <- 
        .checkArg(cond = FALSE, 
                  msg = .getMatchArgTxt("trueNullMethod", choices), 
                  errs = errs)
    }
  }
  
  #-------------------
  # lfdrThresh
  if (args$adjust == "lfdr") {
    errs <- 
      .checkArg(cond = is.numeric(args$lfdrThresh), 
                msg = paste0("\"lfdrThresh\" must be numeric."), 
                errs = errs)
  }
  
  if (args$sparsMethod == "bootstrap") {
    #-------------------
    # nboot
    errs <- 
      .checkArg(cond = is.numeric(args$nboot) & args$nboot >= 0, 
                msg = paste0("\"nboot\" must be a non-negative integer."), 
                errs = errs)
    
    args$nboot <- as.integer(args$nboot)
    
    #-------------------
    # assoBoot
    if (!is.null(args$assoBoot)) {
      errs <- 
        .checkArg(cond = is.logical(args$assoBoot) | is.list(args$assoBoot), 
                  msg = paste0("\"assoBoot\" must be either a numeric list or ", 
                               "logical value."), 
                  errs = errs)
    }

    #-------------------
    # cores
    errs <- .checkArg(cond = (is.numeric(args$cores) & args$cores >= 0), 
                      msg = "\"cores\" must be a non-negative integer.", 
                      errs = errs)
    
    args$cores <- as.integer(args$cores)  
    
    args$cores <- min(args$cores, parallel::detectCores())
    
    #-------------------
    # logFile
    if (!is.null(args$logFile)) {
      errs <- .checkArg(cond = is.character(args$logFile), 
                        msg = "\"logFile\" must be a character.", 
                        errs = errs)
    }
  }
  
  
  if (args$sparsMethod == "softThreshold") {
    #-------------------
    # softThreshType
    
    choices <- c("signed", "unsigned", "signed hybrid")
    
    args$softThreshType <- try(match.arg(args$softThreshType, choices), 
                               silent = TRUE)
    
    if (inherits(args$softThreshType, "try-error")) {
      errs <- 
        .checkArg(cond = FALSE, 
                  msg = .getMatchArgTxt("softThreshType", choices), 
                  errs = errs)
    }
    
    #-------------------
    # softThreshPower
    if (!is.null(args$softThreshPower)) {
      errs <- .checkArg(cond = is.numeric(args$softThreshPower), 
                        msg = "\"softThreshPower\" must be numeric.", 
                        errs = errs)
      
      errs <- .checkArg(cond = length(args$softThreshPower) %in% 1:2, 
                        msg = "\"softThreshPower\" must have length 1 or 2.", 
                        errs = errs)
    }
    
    #-------------------
    # softThreshCut
    errs <- .checkArg(cond = is.numeric(args$softThreshCut), 
                      msg = "\"softThreshCut\" must be numeric.", 
                      errs = errs)
    errs <- .checkArg(cond = args$softThreshCut >= 0 & 
                        args$softThreshCut <= 1, 
                      msg = "\"softThreshCut\" must be in [0, 1].", 
                      errs = errs)
  }
  
  
  if (args$sparsMethod == "knn") {
    #-------------------
    # kNeighbor
    errs <- .checkArg(cond = is.numeric(args$kNeighbor), 
                      msg = "\"kNeighbor\" must be an integer.", 
                      errs = errs)
    
    args$kNeighbor <- as.integer(args$kNeighbor) 
    
    #-------------------
    # knnMutual
    errs <- .checkArg(cond = is.logical(args$knnMutual), 
                      msg = "\"knnMutual\" must be logical.", 
                      errs = errs)
  }
  
  #-------------------
  # dissFunc
  
  if (!is.function(args$dissFunc)) {
    choices <- c("signed", "unsigned", "signedPos", "TOMdiss")
    
    args$dissFunc <- try(match.arg(args$dissFunc, choices), 
                         silent = TRUE)
    
    if (inherits(args$dissFunc, "try-error")) {
      errs <- 
        .checkArg(cond = FALSE, 
                  msg = .getMatchArgTxt("dissFunc", choices), 
                  errs = errs)
    }
  }
  
  #-------------------
  # dissFuncPar
  if (!is.null(args$dissFuncPar)) {
    errs <- .checkArg(cond = is.list(args$dissFuncPar), 
                      msg = "\"dissFuncPar\" must be a list.", 
                      errs = errs)
  }
  
  #-------------------
  # simFunc
  if (!is.null(args$simFunc)) {
    errs <- .checkArg(cond = is.function(args$simFunc), 
                      msg = "\"simFunc\" must be a function.", 
                      errs = errs)
  }
  
  #-------------------
  # simFuncPar
  if (!is.null(args$simFuncPar)) {
    errs <- .checkArg(cond = is.list(args$simFuncPar), 
                      msg = "\"simFuncPar\" must be a list.", 
                      errs = errs)
  }
  
  #-------------------
  # scaleDiss
  errs <- .checkArg(cond = is.logical(args$scaleDiss), 
                    msg = "\"scaleDiss\" must be logical.", 
                    errs = errs)
  
  #-------------------
  # weighted
  errs <- .checkArg(cond = is.logical(args$weighted), 
                    msg = "\"weighted\" must be logical.", 
                    errs = errs)
  
  #-------------------
  # verbose
  errs <- .checkArg(cond = is.logical(args$verbose) | 
                      (is.numeric(args$verbose) & args$verbose %in% c(0:3)), 
                    msg = "\"verbose\" must be logical or a value in 0:3.", 
                    errs = errs)
  
  args$verbose <- as.numeric(args$verbose)
  
  #-------------------
  # seed
  
  if (!is.null(args$seed)) {
    errs <- 
      .checkArg(cond = is.numeric(args$seed), 
                msg = "\"seed\" must be numeric (is interpreted as integer)", 
                errs = errs)
    
    args$seed <- as.integer(args$seed) 
  }
  
  #-----------------------------------------------------------------------------
  if (errs$nerr > 0) {
    # Get function call of netCompare()
    fn_call <- sys.call(-1)
    fn_call <- utils::capture.output(fn_call)
    
    # Remove white space
    fn_call <- gsub("\\s+", " ", fn_call)
    
    # Enumerate only for more than one errors
    if (errs$nerr == 1) {
      errvec <- paste0(errs$msg, collapse = "\n")
    } else {
      errvec <- paste0(1:errs$nerr, ": ", errs$msg, collapse = "\n")
    }
    
    # Temporarily change allowed length of messages
    tmp <- options("warning.length")
    options(warning.length = 5000L)
    stop("\nin ", fn_call , "\n", errvec, call.=FALSE)
    options(warning.length = tmp$warning.length)
  }
  
  return(args)
}





# ===== End R/dot-checkArgsNetConst.R =====

# ===== Begin R/dot-checkArgsPlotDiff.R =====

# Argument checking for function plot.diffnet()
#' @keywords internal
.checkArgsPlotDiff<- function(args) {
  
  # Variable for collecting error messages
  errs <- list()
  errs$nerr <- 0
  #errs$msg <- NULL
  
  #-------------------
  # class
  errs <- 
    .checkArg(cond = inherits(args$x, "diffnet"), 
              msg = paste0("\"x\" must be of class \"diffnet\" returned by ", 
                           "diffnet()."), 
              errs = errs)
  
  #-------------------
  # layout
  if (is.null(args$layout)) {
    args$layout <- "spring"
    
  } else {
    layout.tmp <- try(match.fun(args$layout), silent = TRUE)
    
    if (inherits(layout.tmp, "try-error")) {
      if (!is.matrix(args$layout)) {
        errs <- 
          .checkArg(cond = args$layout %in% c("spring", "circle", "groups"), 
                    msg = paste0("\"layout\" must be one of: \"spring\", ", 
                                 "\"circle\", \"groups\"."), 
                    errs = errs)
      }
    } else {
      args$layout <- layout.tmp
    }
  }
  
  #-------------------
  # adjusted
  errs <- .checkArg(cond = is.logical(args$adjusted), 
                    msg = "\"adjusted\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # repulsion
  errs <- .checkArg(cond = is.numeric(args$repulsion) & 
                      length(args$repulsion) == 1, 
                    msg = "\"repulsion\" must be a single numeric value.", 
                    errs = errs)
  
  #-------------------
  # shortenLabels
  choices <- c("intelligent", "simple", "none")
  
  args$shortenLabels <- try(match.arg(args$shortenLabels, choices), 
                            silent = TRUE)
  
  if (inherits(args$shortenLabels, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("shortenLabels", choices), 
                errs = errs)
  }
  
  #-------------------
  # labelLength
  labelLength <- args$labelLength
  
  errs <- .checkArg(cond = is.numeric(labelLength) & length(labelLength) == 1, 
                    msg = "\"labelLength\" must be a single numeric value.", 
                    errs = errs)
  
  if (is.numeric(labelLength) & length(labelLength) == 1) {
    if (!is.integer(labelLength)) {
      if (labelLength %% 1 != 0) {
        warning("Argument \"labelLength\" coerced to integer.")
      }
      labelLength <-  as.integer(labelLength)
    }
  }
  
  args$labelLength <- labelLength
  
  #-------------------
  # labelPattern
  if (!is.null(args$labelPattern)) {
    errs <- 
      .checkArg(cond = is.vector(args$labelPattern) & 
                  length(args$labelPattern) %in% c(3, 5), 
                msg = "\"labelPattern\" must be a vector of length 3 or 5.", 
                errs = errs)
  }
  
  if (!is.null(args$charToRm)) {
    errs <- .checkArg(cond = is.vector(args$charToRm), 
                      msg = "\"charToRm\" must be a vector.", 
                      errs = errs)
  }
  
  #-------------------
  # labelScale
  errs <- .checkArg(cond = is.logical(args$labelScale) & 
                      length(args$labelScale) == 1, 
                    msg = "\"labelScale\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # labelFont
  errs <- .checkArg(cond = is.numeric(args$labelFont) & 
                      length(args$labelFont) == 1, 
                    msg = "\"labelFont\" must be a single numeric value.", 
                    errs = errs)
  
  #-------------------
  # rmSingles
  errs <- .checkArg(cond = is.logical(args$rmSingles) & 
                      length(args$rmSingles) == 1, 
                    msg = "\"rmSingles\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # nodeTransp
  errs <- .checkArg(cond = is.numeric(args$nodeTransp) & 
                      length(args$nodeTransp) == 1, 
                    msg = "\"nodeTransp\" must be a single numeric value.", 
                    errs = errs)
  
  errs <- .checkArg(cond = args$nodeTransp >= 0 & args$nodeTransp <= 100, 
                    msg = "\"nodeTransp\" must be in [0, 100].", 
                    errs = errs)
  
  #-------------------
  # edgeTransp
  errs <- .checkArg(cond = is.numeric(args$edgeTransp) & 
                      length(args$edgeTransp) == 1, 
                    msg = "\"edgeTransp\" must be a single numeric value.", 
                    errs = errs)
  
  errs <- .checkArg(cond = args$edgeTransp >= 0 & args$edgeTransp <= 100, 
                    msg = "\"edgeTransp\" must be in [0, 100].", 
                    errs = errs)
  
  #-------------------
  # borderWidth
  errs <- .checkArg(cond = is.numeric(args$borderWidth) & 
                      length(args$borderWidth) == 1 &
                      args$borderWidth[1] > 0, 
                    msg = "\"borderWidth\" must be a positive numeric value.", 
                    errs = errs)
  
  #-------------------
  # edgeWidth
  errs <- .checkArg(cond = is.numeric(args$edgeWidth) & 
                      length(args$edgeWidth) == 1 &
                      args$edgeWidth[1] >= 0, 
                    msg = paste0("\"edgeWidth\" must be a single ", 
                                 "numeric value >= 0."), 
                    errs = errs)
  
  #-------------------
  # edgeFilter
  choices <- c("none", "highestDiff")
  
  args$edgeFilter <- try(match.arg(args$edgeFilter, choices), 
                         silent = TRUE)
  
  if (inherits(args$edgeFilter, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("edgeFilter", choices), 
                errs = errs)
  }
  
  #-------------------
  # legend
  errs <- .checkArg(cond = is.logical(args$legend) & 
                      length(args$legend) == 1, 
                    msg = "\"legend\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  #legendGroupnames
  if (!is.null(args$legendGroupnames)) {
    errs <- .checkArg(cond = is.character(args$legendGroupnames) & 
                        length(args$legendGroupnames) == 2, 
                      msg = paste0("\"legendGroupnames\" must be a character ", 
                                   "vector of length 2."), 
                      errs = errs)
  }
  
  #-------------------
  #legendTitle
  if (!is.null(args$legendTitle)) {
    errs <- 
      .checkArg(cond = is.character(args$legendTitle) & 
                  length(args$legendTitle) == 1, 
                msg = paste0("\"legendTitle\" must be a single character ", 
                             "vector."), 
                errs = errs)
  }
  
  #-------------------
  #legendArgs
  if (!is.null(args$legendArgs)) {
    errs <- .checkArg(cond = is.list(args$legendArgs), 
                      msg = "\"legendArgs\" must be a list.", 
                      errs = errs)
  }
  #-------------------
  # cex
  errs <- .checkArg(cond = is.numeric(args$cexLegend) & 
                      length(args$cexLegend) == 1, 
                    msg = "\"cexLegend\" must be a single numeric value.", 
                    errs = errs)
  
  errs <- .checkArg(cond = is.numeric(args$cexNodes) & 
                      length(args$cexNodes) == 1, 
                    msg = "\"cexNodes\" must be a single numeric value.", 
                    errs = errs)
  
  errs <- .checkArg(cond = is.numeric(args$cexLabels) & 
                      length(args$cexLabels) == 1, 
                    msg = "\"cexLabels\" must be a single numeric value.", 
                    errs = errs)
  
  errs <- .checkArg(cond = is.numeric(args$cexTitle) & 
                      length(args$cexTitle) == 1, 
                    msg = "\"cexTitle\" must be a single numeric value.", 
                    errs = errs)
  
  
  # mar
  errs <- .checkArg(cond = is.numeric(args$mar) & length(args$mar) == 4, 
                    msg = "\"mar\" must be a numeric vector of length 4.", 
                    errs = errs)
  
  #-----------------------------------------------------------------------------
  if (errs$nerr > 0) {
    # Get function call of netCompare()
    fn_call <- sys.call(-1)
    fn_call <- utils::capture.output(fn_call)
    
    # Remove white space
    fn_call <- gsub("\\s+", " ", fn_call)
    
    # Enumerate only for more than one errors
    if (errs$nerr == 1) {
      errvec <- paste0(errs$msg, collapse = "\n")
    } else {
      errvec <- paste0(1:errs$nerr, ": ", errs$msg, collapse = "\n")
    }
    
    # Temporarily change allowed length of messages
    tmp <- options("warning.length")
    options(warning.length = 5000L)
    stop("\nin ", fn_call , "\n", errvec, call.=FALSE)
    options(warning.length = tmp$warning.length)
  }
  
  return(args)
  
}

# ===== End R/dot-checkArgsPlotDiff.R =====

# ===== Begin R/dot-checkArgsPlotHeat.R =====

# Argument checking for function plotHeat()

#' @keywords internal

.checkArgsPlotHeat <- function(args) {
  if (!(is.matrix(args$mat) & is.numeric(args$mat))) {
    stop("\"mat\" must be a numeric matrix.")
  }
  
  if (!is.null(args$pmat)) {
    if (!(is.matrix(args$pmat) & is.numeric(args$pmat))) {
      stop("\"pmat\" must be a numeric matrix.")
    }
    
    if (is.null(dimnames(args$pmat)) || 
        !all.equal(rownames(args$pmat), rownames(args$mat)) ||
        !all.equal(colnames(args$pmat), colnames(args$mat))) {
      stop("Dimnames of \"mat\" and \"pmat\" must be equal.")
    }
  }
  
  args$type <- match.arg(args$type, c("mixed", "full", "lower", "upper"))
  
  args$textUpp <- match.arg(args$textUpp, 
                            c("mat", "sigmat", "pmat", "code", "none"))
  
  args$textLow <- match.arg(args$textLow, 
                            c("mat", "sigmat", "pmat", "code", "none"))
  
  if (args$type %in% c("mixed", "full", "upper")) {
    if (args$textUpp %in% c("pmat", "code", "sigmat") & is.null(args$pmat)) {
      stop("\"pmat\" is missing.")
    }
  }
  
  if (args$type %in% c("mixed", "lower")) {
    if (args$textLow %in% c("pmat", "code", "sigmat") & is.null(args$pmat)) {
      stop("\"pmat\" is missing.")
    }
  }
  
  choices <- c("circle", "square", "ellipse", "number", 
               "shade", "color", "pie")
  args$methUpp <- match.arg(args$methUpp, choices)
  args$methLow <- match.arg(args$methLow, choices)
  
  if (!is.logical(args$diag)) {
    stop("\"diag\" must be logical.")
  }
  
  if (!is.character(args$title)) {
    stop("\"title\" must be a character value.")
  }
  
  if (!(is.numeric(args$mar) & length(args$mar) == 4)) {
    stop("\"mar\" must be a numeric vector with 4 elements.")
  }
  
  args$labPos <- match.arg(args$labPos, c("lt", "ld", "td", "d", "n"))
  
  if (args$labPos == "d") {
    args$diag <- TRUE
  } else if (args$labPos == "ld" && args$type != "lower") {
    stop("type should be \"lower\" if labPos is \"ld\".")
  } else if (args$labPos == "td" && args$type != "upper") {
    stop("type should be \"upper\" if labPos is \"td\".")
  }
  
  if (!is.numeric(args$labCex)) {
    stop("\"labCex\" must be numeric.")
  }
  
  if (!is.numeric(args$textCex)) {
    stop("\"textCex\" must be numeric.")
  }
  
  if (!is.numeric(args$textFont)) {
    stop("\"textFont\" must be numeric.")
  }
  
  if (!is.numeric(args$digits)) {
    stop("\"digits\" must be an integer value.")
  }
  
  args$digits <- as.integer(args$digits)
  
  args$legendPos <- match.arg(args$legendPos, c("r", "b", "n"))
  
  # Sequential and diverging palettes from RColorBrewer function
  sequential <- c("Blues", "BuGn", "BuPu", "GnBu", "Greens", "Greys", 
                  "Oranges", "OrRd", "PuBu", "PuBuGn", "PuRd", "Purples", 
                  "RdPu", "Reds", "YlGn", "YlGnBu", "YlOrBr", "YlOrRd")
  
  diverging <- c("BrBG", "PiYG", "PRGn", "PuOr", "RdBu", "RdGy", "RdYlBu", 
                 "RdYlGn", "Spectral")
  
  if (!is.null(args$colorPal)) {
    args$colorPal <- match.arg(args$colorPal, c(sequential, diverging))
  }
  
  if (!is.logical(args$addWhite)) {
    stop("\"addWhite\" must be logical.")
  }
  
  if (!is.numeric(args$nCol)) {
    stop("\"nCol\" must be an integer value.")
  }
  
  args$nCol <- as.integer(args$nCol)
  
  if (!is.null(args$colorLim) && 
      (!is.numeric(args$colorLim) | length(args$colorLim) != 2)) {
    stop("\"colorLim\" must be a numeric vector of length 2.")
  }
  
  if (!is.logical(args$revCol)) {
    stop("\"revCol\" must be logical.")
  }
  
  if (!is.null(args$argsUpp) && !is.list(args$argsUpp)) {
    stop("\"argsUpp\" must be a list.")
  }
  
  if (!is.null(args$argsLow) && !is.list(args$argsLow)) {
    stop("\"argsLow\" must be a list.")
  }
  
  return(args)
}
# ===== End R/dot-checkArgsPlotHeat.R =====

# ===== Begin R/dot-checkArgsPlotMNP.R =====

# Argument checking for function plot.microNetProps()

#' @keywords internal

.checkArgsPlotMNP <- function(args) {
  
  # Variable for collecting error messages
  errs <- list()
  errs$nerr <- 0
  #errs$msg <- NULL
  
  #-------------------
  # class
  if (!inherits(args$x, "microNetProps")) {
    stop("\"x\" must be of class \"microNetProps\" returned by netAnalyze().")
  }
  
  twoNets <- args$x$input$twoNets
  
  #-------------------
  # layout
  
  layout <- args$layout
  
  if (is.null(layout)) {
    layout <- "spring"
    
  } else {
    
    layout.tmp <- try(match.fun(layout), silent = TRUE)
    
    if (inherits(layout.tmp, "try-error")) {
      if (is.matrix(layout)) {
        if (!any(rownames(layout) %in% rownames(args$x$input$adjaMat1))) {
          warning("Rownames of layout matrix do not match node names.")
        }
      } else if (is.list(layout)) {
        errs <- .checkArg(cond = length(layout) == 2, 
                          msg = paste0("\"layout\" must have length 2."), 
                          errs = errs)
        
        if (!any(rownames(layout[[1]]) %in% rownames(args$x$input$adjaMat1))) {
          warning("Rownames of layout matrix do not match node names.")
        }
        
        if (!is.null(layout[[2]])) {
          if (!any(rownames(layout[[2]]) %in% rownames(args$x$input$adjaMat2))) {
            warning("Rownames of layout matrix do not match node names.")
          }
        }
        
      } else {
        errs <- .checkArg(cond = layout %in% c("spring", "circle", "groups"), 
                          msg = paste0("\"layout\" must be one of: \"spring\", ", 
                                       "\"circle\", \"groups\"."), 
                          errs = errs)
      }
    } else {
      layout <- layout.tmp
    }
  }
  args$layout <- layout
  
  #-------------------
  # sameLayout
  errs <- .checkArg(cond = is.logical(args$sameLayout), 
                    msg = "\"sameLayout\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # layoutGroup
  if (args$sameLayout & twoNets) {
    errs <- .checkArg(cond = args$layoutGroup %in% c(1,2, "union"), 
                      msg = paste0("\"layoutGroup\" must be one of: 1, 2, ",
                                   "\"union\"."), 
                      errs = errs)
  }
  
  #-------------------
  # repulsion
  errs <- .checkArg(cond = is.numeric(args$repulsion) & 
                      length(args$repulsion) == 1, 
                    msg = "\"repulsion\" must be a single numeric value.", 
                    errs = errs)
  
  #-------------------
  # groupNames
  if (!is.null(args$groupNames)) {
    errs <- 
      .checkArg(cond = is.vector(args$groupNames) & 
                  length(args$groupNames) == 2, 
                msg = "\"groupNames\" must be a vector with two elements.", 
                errs = errs)
  }
  
  #-------------------
  # groupsChanged
  errs <- .checkArg(cond = is.logical(args$groupsChanged) & 
                      length(args$groupsChanged) == 1, 
                    msg = "\"groupsChanged\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # labels
  
  #-------------------
  # shortenLabels
  choices <- c("intelligent", "simple", "none")
  
  args$shortenLabels <- try(match.arg(args$shortenLabels, choices), 
                            silent = TRUE)
  
  if (inherits(args$shortenLabels, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("shortenLabels", choices), 
                errs = errs)
  }
  
  #-------------------
  # labelLength
  labelLength <- args$labelLength
  
  errs <- .checkArg(cond = is.numeric(labelLength) & length(labelLength) == 1, 
                    msg = "\"labelLength\" must be a single numeric value.", 
                    errs = errs)
  
  if (is.numeric(labelLength) & length(labelLength) == 1) {
    if (!is.integer(labelLength)) {
      if (labelLength %% 1 != 0) {
        warning("Argument \"labelLength\" coerced to integer.")
      }
      labelLength <-  as.integer(labelLength)
    }
  }
  
  args$labelLength <- labelLength
  
  #-------------------
  # labelPattern
  if (!is.null(args$labelPattern)) {
    errs <- 
      .checkArg(cond = is.vector(args$labelPattern) & 
                  length(args$labelPattern) %in% c(3, 5), 
                msg = "\"labelPattern\" must be a vector of length 3 or 5.", 
                errs = errs)
  }
  
  #-------------------
  # charToRm
  if (!is.null(args$charToRm)) {
    errs <- .checkArg(cond = is.vector(args$charToRm), 
                      msg = "\"charToRm\" must be a vector.", 
                      errs = errs)
  }
  
  #-------------------
  # labelScale
  errs <- .checkArg(cond = is.logical(args$labelScale) & 
                      length(args$labelScale) == 1, 
                    msg = "\"labelScale\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # labelFont
  errs <- .checkArg(cond = is.numeric(args$labelFont) & 
                      length(args$labelFont) == 1, 
                    msg = "\"labelFont\" must be a single numeric value.", 
                    errs = errs)
  
  #-------------------
  # labelFile
  if (!is.null(args$labelFile)) {
    errs <- .checkArg(cond = is.character(args$labelFile) & 
                        length(args$labelFile) == 1, 
                      msg = "\"labelFile\" must be a single character value.", 
                      errs = errs)
  }
  
  #-------------------
  # nodeFilter
  choices <- c("none", "highestConnect", "highestDegree", "highestBetween",
               "highestClose", "highestEigen", "clustTaxon", "clustMin", 
               "names")
  
  args$nodeFilter <- try(match.arg(args$nodeFilter, choices), 
                         silent = TRUE)
  
  if (inherits(args$nodeFilter, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("nodeFilter", choices), 
                errs = errs)
  }
  
  #-------------------
  # nodeFilterPar
  
  if (args$nodeFilter %in% c("highestConnect", "clustMin",
                             "highestDegree", "highestBetween",
                             "highestClose", "highestEigen")) {
    
    errs <- .checkArg(cond = is.numeric(args$nodeFilterPar) & 
                        length(args$nodeFilterPar) == 1, 
                      msg = "\"nodeFilterPar\" must be a single numeric value.", 
                      errs = errs)
    
  } else if (args$nodeFilter == "clustTaxon") {
    errs <- .checkArg(cond = is.vector(args$nodeFilterPar) & 
                        is.character(args$nodeFilterPar), 
                      msg = "\"nodeFilterPar\" must be a character vector.", 
                      errs = errs)
  }
  
  #-------------------
  # rmSingles
  if (args$rmSingles[1] == TRUE) {
    args$rmSingles <- "all"
    
  } else if (args$rmSingles[1] == FALSE) {
    args$rmSingles <- "none"
    
  } else {
    choices <- c("all", "inboth", "none")
    
    args$rmSingles <- try(match.arg(args$rmSingles, choices), 
                          silent = TRUE)
    
    if (inherits(args$rmSingles, "try-error")) {
      errs <- 
        .checkArg(cond = FALSE, 
                  msg = .getMatchArgTxt("rmSingles", choices), 
                  errs = errs)
    }
  }
  
  #-------------------
  # nodeSize
  choices <- c("fix", "hubs", "degree", "betweenness", "closeness",
               "eigenvector", "counts", "normCounts", "TSS", "fractions", 
               "CSS", "COM", "rarefy", "VST", "clr", "mclr")
  
  args$nodeSize <- try(match.arg(args$nodeSize, choices), 
                       silent = TRUE)
  
  if (inherits(args$nodeSize, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("nodeSize", choices), 
                errs = errs)
  }
  
  #-------------------
  # normPar
  if (!is.null(args$normPar)) {
    errs <- .checkArg(cond = is.list(args$normPar), 
                      msg = "\"normPar\" must be a list.", 
                      errs = errs)
  }
  
  #-------------------
  # nodeSizeSpread
  errs <- .checkArg(cond = is.numeric(args$nodeSizeSpread) & 
                      length(args$nodeSizeSpread) == 1 &
                      args$nodeSizeSpread[1] >= 0, 
                    msg = "\"nodeSizeSpread\" must be a numeric value >= 0.", 
                    errs = errs)
  
  #-------------------
  # nodeColor
  if (!is.null(args$nodeColor)) {
    nodeColor.tmp <- try(match.arg(args$nodeColor,
                                   choices = c("cluster", "feature", 
                                               "colorVec")),
                         silent = TRUE)
    
    if (inherits(nodeColor.tmp, "try-error")) {
      if (!is.character(args$nodeColor)) {
        errs <- 
          .checkArg(cond = FALSE, 
                    msg = paste0("Possible values for \"nodeColor\" are: \n", 
                                 "\"cluster\", \"feature\", \"colorVec\", ", 
                                 "or a character defining a color."), 
                    errs = errs)
      }
    } else {
      args$nodeColor <- nodeColor.tmp
    }
  }
  
  #-------------------
  # colorVec
  
  #-------------------
  # featVecCol
  if (!is.null(args$featVecCol)) {
    errs <- .checkArg(cond = is.vector(args$featVecCol) | 
                        is.factor(args$featVecCol), 
                      msg = "\"featVecCol\" must be a vector.", 
                      errs = errs)
  }
  
  #-------------------
  # sameFeatCol
  errs <- .checkArg(cond = is.logical(args$sameFeatCol) & 
                      length(args$sameFeatCol) == 1, 
                    msg = "\"sameFeatCol\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # sameClustCol
  errs <- .checkArg(cond = is.logical(args$sameClustCol) & 
                      length(args$sameClustCol) == 1, 
                    msg = "\"sameClustCol\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # sameColThresh
  sameColThresh <- args$sameColThresh
  
  errs <- .checkArg(cond = is.numeric(sameColThresh) & 
                      length(sameColThresh) == 1, 
                    msg = "\"sameColThresh\" must be a single numeric value.", 
                    errs = errs)
  
  if (!is.integer(sameColThresh)) {
    if (sameColThresh %% 1 != 0) {
      warning("Argument \"sameColThresh\" coerced to integer.")
    }
    sameColThresh <-  as.integer(sameColThresh)
  }
  args$sameColThresh <- sameColThresh
  
  #-------------------
  # nodeShape
  errs <- 
    .checkArg(cond = all(args$nodeShape %in% c("circle", "square", 
                                               "triangle", "diamond")), 
              msg = paste0("\"nodeShape\" must have values in: ", 
                           "\"circle\", \"square\", \"triangle\", \"diamond\""), 
              errs = errs)
  
  #-------------------
  # featVecShape
  if (!is.null(args$featVecShape)) {
    errs <- 
      .checkArg(cond = is.vector(args$featVecShape) | 
                  is.factor(args$featVecShape), 
                msg = "\"featVecShape\" must be a vector.", 
                errs = errs)
  }
  
  
  #-------------------
  # nodeTransp
  errs <- .checkArg(cond = is.numeric(args$nodeTransp) & 
                      length(args$nodeTransp) == 1, 
                    msg = "\"nodeTransp\" must be a single numeric value.", 
                    errs = errs)
  
  errs <- .checkArg(cond = args$nodeTransp >= 0 & args$nodeTransp <= 100, 
                    msg = "\"nodeTransp\" must be in [0, 100].", 
                    errs = errs)
  
  #-------------------
  # borderWidth
  errs <- 
    .checkArg(cond = is.numeric(args$borderWidth) & 
                length(args$borderWidth) == 1 &
                args$borderWidth[1] > 0, 
              msg = "\"borderWidth\" must be a positive numeric value.", 
              errs = errs)
  
  #-------------------
  # borderCol
  errs <- 
    .checkArg(cond = (is.numeric(args$borderCol) | 
                        is.character(args$borderCol)) & 
                length(args$borderCol) == 1, 
              msg = paste0("\"borderCol\" must be a single numeric or ", 
                           "character value."), 
              errs = errs)
  
  #-------------------
  # highlightHubs
  errs <- .checkArg(cond = is.logical(args$highlightHubs) & 
                      length(args$highlightHubs) == 1, 
                    msg = "\"highlightHubs\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # hubTransp
  if (!is.null(args$hubTransp)) {
    errs <- .checkArg(cond = is.numeric(args$hubTransp) & 
                        length(args$hubTransp) == 1, 
                      msg = "\"hubTransp\" must be a single numeric value.", 
                      errs = errs)
    
    errs <- .checkArg(cond = args$hubTransp >= 0 & args$hubTransp <= 100, 
                      msg = "\"hubTransp\" must be in [0, 100].", 
                      errs = errs)
  }
  
  #-------------------
  # hubLabelFont
  if (!is.null(args$hubLabelFont)) {
    errs <- .checkArg(cond = is.numeric(args$hubLabelFont) & 
                        length(args$hubLabelFont) == 1, 
                      msg = "\"hubLabelFont\" must be a single numeric value.", 
                      errs = errs)
  }
  
  #-------------------
  # hubBorderWidth
  if (!is.null(args$hubBorderWidth)) {
    errs <- .checkArg(cond = is.numeric(args$hubBorderWidth) & 
                        length(args$hubBorderWidth) == 1 &
                        args$hubBorderWidth[1] > 0, 
                      msg = paste0("\"hubBorderWidth\" must be a positive ", 
                                   "numeric value."), 
                      errs = errs)
  }
  
  #-------------------
  # hubBorderCol
  errs <- 
    .checkArg(cond = (is.numeric(args$hubBorderCol) | 
                        is.character(args$hubBorderCol)) & 
                length(args$hubBorderCol) == 1, 
              msg = paste0("\"hubBorderCol\" must be a single numeric or ", 
                           "character value."), 
              errs = errs)
  
  #-------------------
  # edgeFilter
  choices <- c("none", "threshold", "highestWeight")
  
  args$edgeFilter <- try(match.arg(args$edgeFilter, choices), 
                         silent = TRUE)
  
  if (inherits(args$edgeFilter, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("edgeFilter", choices), 
                errs = errs)
  }
  
  #-------------------
  # edgeFilterPar
  if (args$edgeFilter %in% c("threshold", "highestWeight")) {
    errs <- .checkArg(cond = is.numeric(args$edgeFilterPar) & 
                        length(args$edgeFilterPar) == 1 &
                        args$edgeFilterPar[1] >= 0, 
                      msg = paste0("\"edgeFilterPar\" must be a single ", 
                                   "numeric value >= 0."), 
                      errs = errs)
  }
  
  #-------------------
  # edgeInvisFilter
  choices <- c("none", "threshold", "highestWeight")
  
  args$edgeInvisFilter <- try(match.arg(args$edgeInvisFilter, choices), 
                              silent = TRUE)
  
  if (inherits(args$edgeInvisFilter, "try-error")) {
    errs <- 
      .checkArg(cond = FALSE, 
                msg = .getMatchArgTxt("edgeInvisFilter", choices), 
                errs = errs)
  }
  
  #-------------------
  # edgeInvisPar
  if (args$edgeInvisFilter %in% c("threshold", "highestWeight")) {
    errs <- .checkArg(cond = is.numeric(args$edgeInvisPar) & 
                        length(args$edgeInvisPar) == 1 &
                        args$edgeInvisPar[1] >= 0, 
                      msg = paste0("\"edgeInvisPar\" must be a single ", 
                                   "numeric value >= 0."), 
                      errs = errs)
  }
  #-------------------
  # edgeWidth
  errs <- .checkArg(cond = is.numeric(args$edgeWidth) & 
                      length(args$edgeWidth) == 1 &
                      args$edgeWidth[1] >= 0, 
                    msg = paste0("\"edgeWidth\" must be a single ", 
                                 "numeric value >= 0."), 
                    errs = errs)
  
  #-------------------
  # negDiffCol
  if (!is.null(args$colorNegAsso)) {
    warning("Name of \"colorNegAsso\" changed to \"negDiffCol\"")
    args$negDiffCol <- args$colorNegAsso
    args$colorNegAsso <- NULL
  }
  
  errs <- .checkArg(cond = is.logical(args$negDiffCol) & 
                      length(args$negDiffCol) == 1, 
                    msg = "\"negDiffCol\" must be a single logical value.", 
                    errs = errs)
  
  #-------------------
  # posCol
  if (!is.null(args$posCol)) {
    errs <- 
      .checkArg(cond = length(args$posCol) %in% 1:2, 
                msg = paste0("\"posCol\" must have one or two elements."), 
                errs = errs)
  }
  
  #-------------------
  # negCol
  if (!is.null(args$negCol)) {
    errs <- 
      .checkArg(cond = length(args$negCol) %in% 1:2, 
                msg = paste0("\"negCol\" must have one or two elements."), 
                errs = errs)
  }
  
  #-------------------
  # cut
  if (!is.null(args$cut)) {
    errs <- .checkArg(cond = is.numeric(args$cut) & 
                        length(args$cut) %in% 1:2, 
                      msg = paste0("\"cut\" must be numeric with one or two ", 
                                   "elements."), 
                      errs = errs)
  }
  
  #-------------------
  # edgeTranspLow
  errs <- .checkArg(cond = is.numeric(args$edgeTranspLow) & 
                      length(args$edgeTranspLow) == 1, 
                    msg = "\"edgeTranspLow\" must be a single numeric value.", 
                    errs = errs)
  
  errs <- .checkArg(cond = args$edgeTranspLow >= 0 & args$edgeTranspLow <= 100, 
                    msg = "\"edgeTranspLow\" must be in [0, 100].", 
                    errs = errs)
  
  #-------------------
  # edgeTranspHigh
  errs <- .checkArg(cond = is.numeric(args$edgeTranspHigh) & 
                      length(args$edgeTranspHigh) == 1, 
                    msg = "\"edgeTranspHigh\" must be a single numeric value.", 
                    errs = errs)
  
  errs <- .checkArg(cond = args$edgeTranspHigh >= 0 & 
                      args$edgeTranspHigh <= 100, 
                    msg = "\"edgeTranspHigh\" must be in [0, 100].", 
                    errs = errs)
  #-------------------
  # cexNodes
  errs <- .checkArg(cond = is.numeric(args$cexNodes) & 
                      length(args$cexHubs) == 1, 
                    msg = "\"cexNodes\" must be a single numeric value.", 
                    errs = errs)
  
  #-------------------
  # cexHubs
  errs <- .checkArg(cond = is.numeric(args$cexHubs) & 
                      length(args$cexHubs) == 1, 
                    msg = "\"cexHubs\" must be a single numeric value.", 
                    errs = errs)
  
  #-------------------
  # cexLabels
  errs <- .checkArg(cond = is.numeric(args$cexLabels) & 
                      length(args$cexLabels) == 1, 
                    msg = "\"cexLabels\" must be a single numeric value.", 
                    errs = errs)
  
  #-------------------
  # cexHubLabels
  if (!is.null(args$cexHubLabels)) {
    errs <- 
      .checkArg(cond = is.numeric(args$cexHubLabels) & 
                  length(args$cexHubLabels) == 1, 
                msg = "\"cexHubLabels\" must be a single numeric value.", 
                errs = errs)
  }
  
  #-------------------
  # cexTitle
  errs <- .checkArg(cond = is.numeric(args$cexTitle) & 
                      length(args$cexTitle) == 1, 
                    msg = "\"cexTitle\" must be a single numeric value.", 
                    errs = errs)
  
  #-------------------
  # showTitle
  if (is.null(args$showTitle)) {
    if (twoNets) {
      args$showTitle <- TRUE
    } else {
      args$showTitle <- FALSE
    }
  } else {
    errs <- .checkArg(cond = is.logical(args$showTitle) & 
                        length(args$showTitle) == 1, 
                      msg = "\"showTitle\" must be a single logical value.", 
                      errs = errs)
  }
  
  #-------------------
  # title1
  if (!is.null(args$title1)) {
    errs <- .checkArg(cond = is.character(args$title1) & 
                        length(args$title1) == 1, 
                      msg = "\"title1\" must be a single character value.", 
                      errs = errs)
  }
  
  #-------------------
  # title2
  if (!is.null(args$title2)) {
    errs <- .checkArg(cond = is.character(args$title2) & 
                        length(args$title2) == 1, 
                      msg = "\"title2\" must be a single character value.", 
                      errs = errs)
  }
  
  #-------------------
  # mar
  errs <- .checkArg(cond = is.numeric(args$mar) & length(args$mar) == 4, 
                    msg = "\"mar\" must be a numeric vector of length 4.", 
                    errs = errs)
  
  #-------------------
  # doPlot
  errs <- .checkArg(cond = is.logical(args$doPlot) & length(args$doPlot) == 1, 
                    msg = "\"doPlot\" must be a single logical value.", 
                    errs = errs)
  
  
  #-----------------------------------------------------------------------------
  if (errs$nerr > 0) {
    # Get function call of netCompare()
    fn_call <- sys.call(-1)
    fn_call <- utils::capture.output(fn_call)
    
    # Remove white space
    fn_call <- gsub("\\s+", " ", fn_call)
    
    # Enumerate only for more than one errors
    if (errs$nerr == 1) {
      errvec <- paste0(errs$msg, collapse = "\n")
    } else {
      errvec <- paste0(1:errs$nerr, ": ", errs$msg, collapse = "\n")
    }
    
    # Temporarily change allowed length of messages
    tmp <- options("warning.length")
    options(warning.length = 5000L)
    
    stop("\nin ", fn_call , "\n", errvec, call.=FALSE)
    
    options(warning.length = tmp$warning.length)
  }
  
  return(args)
}


# ===== End R/dot-checkArgsPlotMNP.R =====

# ===== Begin R/dot-checkPackNetConst.R =====

#' @keywords internal
# Check whether packages needed for the current netConstruct() run 
# are available.

.checkPackNetConst <- function(measure, zeroMethod, normMethod, 
                               sparsMethod, adjust) {
  
  needpack <- character()
  
  if (measure == "ccrepe") {
    needpack <- c(needpack, "ccrepe")
  } else if (measure == "propr") {
    needpack <- c(needpack, "propr")
  } else if (measure %in% c("kld", "jeffrey", "jsd")) {
    needpack <- c(needpack, "LaplacesDemon")
  }
  
  if (zeroMethod %in% c("multRepl", "alrEM", "bayesMult")) {
    needpack <- c(needpack, "zCompositions")
  }
  
  if (normMethod == "CSS") {
    needpack <- c(needpack, "metagenomeSeq")
  } else if (normMethod == "VST") {
    needpack <- c(needpack, "DESeq2")
  } 
  
  if (sparsMethod %in% c("t-test", "bootstrap") && adjust == "adaptBH") {
    needpack <- c(needpack, "limma")
    
  } else if (sparsMethod == "knn") {
    needpack <- c(needpack, "cccd")
  }
  
  instpack <- needpack[!needpack %in% utils::installed.packages()[,"Package"]]
  
  if (length(instpack) != 0) {
    
    if (length(instpack) > 1) {
      message("Installing missing packages: ", 
              paste0(instpack[1:(length(instpack)-1)], ", ", 
                     instpack[length(instpack)]))
    } else {
      message("Installing missing package: ", instpack)
    }
    
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      utils::install.packages("BiocManager")
    }
    
    BiocManager::install(pkgs = instpack, dependencies = TRUE)
    
    message("Done.")
    
    message("Check whether installed package(s) can be loaded ...")
    
    for (pack in instpack) {
      requireNamespace(pack)
    }
    
    message("Done.")
  }
  
}

# ===== End R/dot-checkPackNetConst.R =====

# ===== Begin R/dot-checkPlausNetConst.R =====

#' @keywords internal
# Plausibility checking for arguments of netConstruct()

.checkPlausNetConst <- function(dataType,
                               assoType,
                               data2,
                               measure,
                               normMethod,
                               zeroMethod,
                               sparsMethod,
                               dissFunc,
                               sampleSize,
                               verbose) {

  # set to TRUE, if a measure or normMethod needs fractions or integer as input:
  needfrac <- FALSE
  needint <- FALSE
  
  #-----------------------------------------------------------------------------
  # warnings regarding compositionality
  if (measure %in% c("kld", "jsd", "jeffrey")) {
    if (verbose > 0) {
      message("Attention! ", 
              "The chosen measure is not robust to compositional effects.\n")
    }
  }
  
  if (measure %in% c("pearson", "spearman", "bicor")) {
    if (!normMethod %in% c("VST", "clr", "mclr")) {
      if (verbose > 0) {
        message("Attention! The chosen combination of association measure ", 
                "and normalization is not robust to compositional effects.\n")
      }
    }
  }
  
  if (measure %in% c("bray", "euclidean")) {
    if (!normMethod %in% c("VST", "clr", "mclr")) {
      if (verbose > 0) {
        message("Attention! The chosen combination of dissimilarity measure ",
                "and normalization is not robust to compositional effects.\n")
      }
    }
  }
  
  #-----------------------------------------------------------------------------
  # exception handling - normalization and zero replacement
  
  msg <- character(0)
  
  if (dataType == "counts") {
    
    if (measure %in% c("sparcc", "spring", "spieceasi")) {
      if (zeroMethod != "none") {
        zeroMethod <- "none"
        msg <- c(msg, paste0("Zero handling included in \"", measure, "\"."))
      }
      
      if (normMethod != "none") {
        normMethod <- "none"
        msg <- c(msg, paste0("Normalization ignored for measure \"",
                             measure, "\"."))
      }
      
      #-------------------------------------------------------------------------
    } else if (measure %in% c("cclasso", "gcoda")) {
      if (zeroMethod == "none") {
        zeroMethod <- "multRepl"
        msg <- c(msg, paste0("Zero replacement needed for measure \"",
                             measure, "\". \"multRepl\" used."))
      }
      
      if (!normMethod %in% c("none", "fractions")) {
        msg <- c(msg, paste0("Normalization ignored for measure \"",
                             measure, "\"."))
      }
      
      if (zeroMethod %in% c("pseudo", "pseudoZO")) {
        normMethod <- "fractions"
      } else {
        normMethod <- "none"
        needfrac <- TRUE
      }
      
      #-------------------------------------------------------------------------
    } else if (measure %in% c("aitchison", "ckld")) {
      if (zeroMethod == "none") {
        zeroMethod <- "multRepl"
        msg <- c(msg, paste0("Zero replacement needed for measure \"",
                             measure, "\". \"multRepl\" used."))
      }
      
      if (!normMethod %in% c("fractions")) {
        msg <- c(msg, paste0("Counts normalized to fractions for measure \"",
                             measure, "\"."))
      }
      
      if (zeroMethod %in% c("pseudo", "pseudoZO")) {
        normMethod <- "fractions"
      } else {
        normMethod <- "none"
        needfrac <- TRUE
      }
      
      #-------------------------------------------------------------------------
    } else if (measure == "ccrepe") {
      if (normMethod != "fractions") {
        msg <- c(msg, 
                 paste0("Measure \"", measure, "\" needs fractions as input. ",
                        "\"normMethod\" changed to \"fractions\"."))
      }
      if (zeroMethod %in% c("none", "pseudo", "pseudoZO")) {
        normMethod <- "fractions"
      } else {
        normMethod <- "none"
        needfrac <- TRUE
      }
      
      #-------------------------------------------------------------------------
    } else if (measure %in% c("propr")) {
      
      if (zeroMethod == "none") {
        zeroMethod <- "multRepl"
        msg <- c(msg, paste0("Zero replacement needed for measure \"",
                             measure, "\". \"", zeroMethod, "\" used."))
      }
      
      if (normMethod != "none") {
        normMethod <- "none"
        msg <- c(msg, paste0("Normalization ignored for measure \"",
                             measure, "\"."))
      }
      
      #-------------------------------------------------------------------------
    } else if (measure %in% c("kld", "jeffrey", "jsd")) {
      
      if (zeroMethod == "none") {
        if (normMethod %in% c("VST", "rarefy")) {
          zeroMethod <- "pseudoZO"
        } else {
          zeroMethod <- "multRepl"
        }
        msg <- c(msg, paste0("Zero replacement needed for measure \"",
                             measure, "\". \"", zeroMethod, "\" used."))
      }
      
    }
    
    #-------------------------------------------------------------------------
    #-------------------------------------------------------------------------
    if (normMethod %in% c("TSS", "fractions") & 
        !zeroMethod %in% c("none", "pseudo", "pseudoZO")) {
      normMethod <- "none"
      needfrac <- TRUE
    }
    
    if (normMethod %in% c("VST", "rarefy") & !zeroMethod %in% c("none")) {
      needint <- TRUE
    }
    
    if (normMethod == "clr") {
      if (zeroMethod == "none") {
        zeroMethod <- "multRepl"
        msg <- c(msg, 
                 paste0("Zero replacement needed for clr transformation. \"",
                        zeroMethod, "\" used."))
      }
      
      needfrac <- TRUE
    }
    
    if (measure %in% c("spring", "spieceasi", "gcoda")) {
      if (sparsMethod != "none") {
        sparsMethod <- "none"
        msg <- c(msg, paste0("Sparsification included in \"", measure, "\"."))
      }
      
    }
    
  }
  
  #-----------------------------------------------------------------------------
  # exception handling: sparsification and transformation
  
  if (assoType == "dissimilarity") {
    if (!sparsMethod %in% c("none", "threshold", "knn")) {
      stop(
        "Sparsification method \"", sparsMethod,
        "\" not implemented for dissimilarities.
        Possible options are: \"none\", \"threshold\", and \"knn\"."
      )
    }
    
  }

  if (assoType != "dissimilarity" & sparsMethod == "knn") {
    stop("Sparsification method \"knn\" is only available for dissimilarity ", 
         "networks.")
  }

  if (assoType == "proportionality") {
    if (!sparsMethod %in% c("none", "threshold")) {
      stop(
        "Edge selection method \"", sparsMethod,
        "\" not implemented for proportionality.
        Possible options are: \"none\" and \"threshold\"."
      )
    }
  }
  
  if (dataType != "counts") {
    if (sparsMethod == "t-test") {
      if (is.null(sampleSize)) {
        stop("Sample size needed (argument \"sampleSize\") for sparsification ",
             "via Student's t-test if dataType is not \"counts\".")
      }
      
      stopifnot(is.vector(sampleSize))
      
      if (is.null(data2)) {
        if (length(sampleSize) > 1) {
          warning("Length of \"sampleSize\" > 1. ", 
                  "Only the first element is taken.")
          sampleSize <- sampleSize[1]
        }
      } else {
        stopifnot(length(sampleSize) == 2)
      }
    }
    
    if (sparsMethod == "bootstrap" & dataType != "counts") {
      stop("Count matrix needed for bootstrapping.")
    }
    
  }
  
  if (sparsMethod == "softThreshold") {
    if (assoType != "correlation") {
      stop("Sparsification method \"softThreshold\" ", 
           "only possible for correlations.")
    }
    
    if (dissFunc != "TOMdiss") {
      dissFunc <- "TOMdiss"
      msg <- c(msg, paste0("Only TOM dissimilarity (dissFunc = \"TOMdiss\") ",
                           "possible for soft thresholding."))
    }
  }
  
  if (length(msg) != 0 & verbose > 0) {
    msg_new <- as.vector(rbind(msg, rep("\n", length(msg))))
    message("Infos about changed arguments:")
    message(msg_new)
    
  }
  
  #-----------------------------------------------------------------------------
  
  output <- list(
    zeroMethod = zeroMethod,
    normMethod = normMethod,
    sparsMethod = sparsMethod,
    dissFunc = dissFunc,
    sampleSize = sampleSize,
    needfrac = needfrac,
    needint = needint
  )
}

# ===== End R/dot-checkPlausNetConst.R =====

# ===== Begin R/dot-filterFunctions.R =====

#' @keywords internal
.filterEdges <- function(adja, assoEst, dissEst, edgeFilter, edgeFilterPar) {
  if (edgeFilter == "threshold") {
    
    if (is.null(dissEst)) { # if association network
      assoEst <- assoEst[rownames(adja), colnames(adja)]
      
      adja[abs(assoEst) < edgeFilterPar] <- 0
      
    } else { # if dissimilarity network
      dissEst <- dissEst[rownames(adja), colnames(adja)]
      
      adja[dissEst > edgeFilterPar] <- 0
    }
    
  } else if (edgeFilter == "highestWeight") {
    
    adjaSort <- sort(adja[lower.tri(adja)], decreasing = TRUE)
    
    if (edgeFilterPar > length(adjaSort)) {
      stop(paste0("'edgeFilterPar' must be smaller than maximum number ", 
                  "of edges (", length(adjaSort), ")."))
    }
    
    adja[adja < adjaSort[edgeFilterPar]] <- 0
  }
  
  return(adja)
}

#' @keywords internal
.filterNodes <- function(adja, nodeFilter, nodeFilterPar, layout,
                         degree, between, close, eigen, cluster) {
  
  adja.alltax <- adja
  
  if (!is.null(layout) & is.matrix(layout)) {
    keep <- colnames(adja)[which(colnames(adja) %in% rownames(layout))]
    
  } else if (nodeFilter != "none") {
    
    if (nodeFilter == "highestConnect") {
      adja.tmp <- adja
      
      diag(adja.tmp) <- 0
      conct <- Matrix::rowSums(abs(adja.tmp))
      
      conct <- names(sort(conct))[1:nodeFilterPar]
      keep <- colnames(adja)[which(colnames(adja) %in% conct)]
      
    } else if (nodeFilter == "highestDegree") {
      sel <- names(sort(degree, decreasing = TRUE)[1:nodeFilterPar])
      keep <- colnames(adja)[which(colnames(adja) %in% sel)]
      
    } else if (nodeFilter == "highestBetween") {
      sel <- names(sort(between, decreasing = TRUE)[1:nodeFilterPar])
      
      keep <- colnames(adja)[which(colnames(adja) %in% sel)]
      
    } else if (nodeFilter == "highestClose") {
      sel <- names(sort(close, decreasing = TRUE)[1:nodeFilterPar])
      
      keep <- colnames(adja)[which(colnames(adja) %in% sel)]
      
    } else if (nodeFilter == "highestEigen") {
      sel <- names(sort(eigen, decreasing = TRUE)[1:nodeFilterPar])
      
      keep <- colnames(adja)[which(colnames(adja) %in% sel)]
      
    } else if (nodeFilter == "clustTaxon") {
      stopifnot(all(nodeFilterPar %in% colnames(adja)))
      
      selClust <- cluster[nodeFilterPar]
      keep <- names(cluster[cluster %in% selClust])
      #keep <- names(cluster) %in% selnodes
      
    } else if (nodeFilter == "clustMin") {
      clusttab <- table(cluster)
      selclust <- names(clusttab[clusttab >= nodeFilterPar & 
                                   names(clusttab) != 0])
      
      keep <- names(cluster[cluster %in% selclust])
      
    } else if (nodeFilter == "names") {
      stopifnot(all(nodeFilterPar %in% colnames(adja)))
      keep <- colnames(adja)[which(colnames(adja) %in% nodeFilterPar)]
    }
    
  } else {
    keep <- colnames(adja)
  }
  
  # names_alltaxa <- matrix(NA, nrow = ncol(adja.alltax1), ncol = 2)
  # names_alltaxa[, 1] <- colnames(adja.alltax1)
  # names_alltaxa[, 2] <- colnames(x$input$adja1)
  # rownames(names_alltaxa) <- names_alltaxa[,1]
  #
  # unitnames <- union(colnames(adja), colnames(adja2))
  # names_selected_taxa <- matrix(NA, nrow = length(unitnames), ncol = 2)
  # names_selected_taxa[, 1] <- unitnames
  # names_selected_taxa[, 2] <- names_alltaxa[unitnames, 2]
  # rownames(names_alltaxa) <- NULL
  #
  # if (labelsToFile == "all") {
  #   write.matrix(names_alltaxa, file="taxalabels.txt")
  # } else if (labelsToFile == "selected") {
  #   write.matrix(names_selected_taxa, file="taxalabels.txt")
  # }
  #
  #
  # colnames(names_alltaxa) <- colnames(names_selected_taxa) <- c("shortened", 
  #                                                               "original")
  #
  # taxalabels <- list(all_taxa = names_alltaxa, 
  #                    selected_taxa = names_selected_taxa)
  
  rm(adja.alltax)
  
  return(keep = keep)
  
}


#' @keywords internal
.filterSamples <- function(countMat, filter, filterParam) {
  
  countMat_orig <- countMat
  
  if ("highestFreq" %in% filter) {
    highestFreq <-
      ifelse(is.null(filterParam$highestFreq),
             100,
             filterParam$highestFreq)
    highestFreq <- min(nrow(countMat), highestFreq)
    
    if (length(filter) > 1) {
      stop('Filter method "highestFreq" not comparable with other ', 
           'filter methods.')
    }
    names_highFreq <- names(sort(Matrix::rowSums(countMat), 
                                 decreasing = TRUE)[1:highestFreq])
    #rmRows <- which(!rownames(countMat) %in% names_highFreq)
    keepRows <- names_highFreq
    
  } else {
    
    if ("totalReads" %in% filter) {
      totalReads <-
        ifelse(is.null(filterParam$totalReads),
               1000,
               filterParam$totalReads)
      idx_totalreads <- which(Matrix::rowSums(countMat) >= totalReads)
    } else {
      idx_totalreads <- 1:nrow(countMat)
    }
    
    if ("numbTaxa" %in% filter) {
      numbTaxa <- ifelse(is.null(filterParam$numbTaxa), 
                         0.1, 
                         filterParam$numbTaxa)
      stopifnot(numbTaxa > 0)
      if (numbTaxa < 1) {
        numbTaxa <- round(numbTaxa * nrow(countMat))
      }
      
      idx_numbTaxa = numeric(0)
      
      for (i in 1:nrow(countMat)) {
        if (length(which(!countMat[i,] == 0)) >= numbTaxa) {
          idx_numbTaxa <- append(idx_numbTaxa, i)
        }
      }
    } else {
      idx_numbTaxa <- 1:nrow(countMat)
    }
    
    keepRows <- rownames(countMat[intersect(idx_totalreads, idx_numbTaxa), ])
  }
  
  return(keepRows)
}


#' @keywords internal
.filterTaxa <- function(countMat, filter, filterParam) {
  
  countMat_orig <- countMat
  #---------------------------------------------------------------------------
  # filter taxa of interest
  
  if ("highestVar" %in% filter) {
    highestVar <-
      ifelse(is.null(filterParam$highestVar),
             100,
             filterParam$highestVar)
    
    highestVar <- min(ncol(countMat), highestVar)
    
    if (length(filter) > 1) {
      stop('Filter method "highestVar" not comparable with other ', 
           'filter methods.')
    }
    var_taxa <- apply(countMat, 2, var)
    keepCols <- names(sort(var_taxa, decreasing = TRUE)[1:highestVar])
    
    #countMat <- countMat[, names_highvar]
    
  } else if ("highestFreq" %in% filter) {
    highestFreq <-
      ifelse(is.null(filterParam$highestFreq),
             100,
             filterParam$highestFreq)
    
    highestFreq <- min(ncol(countMat), highestFreq)
    
    if (length(filter) > 1) {
      stop('Filter method "highestFreq" not comparable with other ', 
           'filter methods.')
    }
    keepCols <- names(sort(Matrix::colSums(countMat), 
                           decreasing = TRUE)[1:highestFreq])
    #countMat <- countMat[, names_highFreq]
    
  } else {
    if ("relFreq" %in% filter) {
      relFreq <-
        ifelse(is.null(filterParam$relFreq),
               0.01,
               filterParam$relFreq)
      idx_relfreq <- which(Matrix::colSums(countMat) >= 
                             sum(Matrix::colSums(countMat)) * relFreq)
    } else {
      idx_relfreq <- 1:ncol(countMat)
    }
    
    
    if ("totalReads" %in% filter) {
      totalReads <-
        ifelse(is.null(filterParam$totalReads),
               1000,
               filterParam$totalReads)
      idx_totalreads <- which(Matrix::colSums(countMat) >= totalReads)
    } else {
      idx_totalreads <- 1:ncol(countMat)
    }
    
    if ("numbSamp" %in% filter) {
      numbSamp <- ifelse(is.null(filterParam$numbSamp), 0.1, 
                         filterParam$numbSamp)
      
      stopifnot(numbSamp > 0)
      
      if (numbSamp < 1) {
        numbSamp <- round(numbSamp * nrow(countMat))
      }
      
      idx_numbSamp = numeric(0)
      
      for (i in 1:ncol(countMat)) {
        if (length(which(!countMat[, i] == 0)) >= numbSamp) {
          idx_numbSamp <- append(idx_numbSamp, i)
        }
      }
    } else {
      idx_numbSamp <- 1:ncol(countMat)
    }
    
    keepCols <- colnames(countMat[, intersect(intersect(idx_relfreq,
                                                        idx_totalreads), 
                                              idx_numbSamp)])
  }
  
  #rmCols <- which(!colnames(countMat_orig) %in% colnames(countMat))
  
  return(keepCols)
}

# ===== End R/dot-filterFunctions.R =====

# ===== Begin R/dot-getClustCols.R =====

#' @keywords internal
.getClustCols <- function(clust1, clust2, adja1, adja2, kept1, kept2, isempty1,
                           isempty2, colorVec, sameClustCol, sameColThresh,
                           twoNets) {
  
  if (twoNets) {
    clust1 <- clust1[kept1]
    clust2 <- clust2[kept2]
    
    #-----------------------------------------
    # Ensure that cluster names are numbers
    if (!isempty1) {
      noclust1 <- which(clust1 %in% c(0, NA))
      clusttab <- table(clust1)
      cnames <- names(clusttab)
      cnames <- cnames[cnames != "0"]
      for (i in 1:length(cnames)) {
        clust1[clust1 == cnames[i]] <- i
      }
    }
    
    if (!isempty2) {
      noclust2 <- which(clust2 %in% c(0, NA))
      
      clusttab <- table(clust2)
      cnames <- names(clusttab)
      cnames <- cnames[cnames != "0"]
      for (i in 1:length(cnames)) {
        clust2[clust2 == cnames[i]] <- i
      }
    }
    #-----------------------------------------
    
    if (!(isempty1 | isempty2)) {
      
      clustcols <- grDevices::rainbow(max(clust1) + max(clust2))
      
      if (!is.null(colorVec)) {
        clustcols <- clustcols[!clustcols %in% colorVec]
        clustcols <- c(colorVec, clustcols)
      }
      
      if (sameClustCol) {
        nc1 <- max(clust1)
        nc2 <- max(clust2)
        clustcol1 <- clust1
        clustcol2 <- clust2
        
        cl1 <- 1:nc1
        cl2 <- 1:nc2
        
        matchmat <- matrix(0, nrow = nc1, ncol = nc2)
        
        for (i in 1:nc1) {
          matchmat[i, ] <- sapply(1:nc2, function(x) {
            length( intersect(names(clust1[clust1 == i]),
                              names(clust2[clust2 == x])))
          })
        }
        
        maxgreater <- max(matchmat) >= sameColThresh
        
        i = 1
        while(maxgreater) {
          ismax <- which(matchmat == max(matchmat), arr.ind = TRUE)[1,]
          clustcol1[clust1 == ismax[1]] <- clustcols[i]
          clustcol2[clust2 == ismax[2]] <- clustcols[i]
          matchmat[ismax[1], ] <- 0
          matchmat[, ismax[2]] <- 0
          cl1 <- cl1[cl1 != ismax[1]]
          cl2 <- cl2[cl2 != ismax[2]]
          
          maxgreater <- max(matchmat) >= sameColThresh
          i = i+1
        }
        
        for (c in cl1) {
          clustcol1[clust1 == c] <- clustcols[i]
          i = i+1
        }
        for (c in cl2) {
          clustcol2[clust2 == c] <- clustcols[i]
          i = i+1
        }
        
        if (!is.null(colorVec) && (i-1) > length(colorVec)) {
          
          warning(i-1, " colors needed but 'colorVec' has only length ", 
                  length(colorVec), 
                  ". Missing colors are filled up with colors from rainbow().")
          
        }
        
        clustcol1[noclust1] <- "grey80"
        clustcol2[noclust2] <- "grey80"
        
      } else {
        
        clustcols <- c("grey80", clustcols)
        
        nc1 <- max(clust1)
        clust1 <- clust1 + 1
        
        clust2 <- clust2 + nc1 + 1
        clust2[noclust2] <- 1
        
        clustcol1 <- clustcols[clust1]
        clustcol2 <- clustcols[clust2]
      }
      
    } else {
      
      if (isempty1) {
        clustcol1 <- rep("grey80", ncol(adja1))
        
      } else {
        clust1 <- clust1
        nc1 <- max(clust1)
        
        clustcols <- grDevices::rainbow(nc1)
        
        if (length(noclust1) != 0) {
          clustcols <- c("grey80", clustcols)
          clust1 <- clust1 + 1
        }
        clustcol1 <- clustcols[clust1]
        names(clustcol1) <- names(clust1)
      }
      
      if (isempty2) {
        clustcol2 <- rep("grey80", ncol(adja2))
      } else {
        clust2 <- clust2
        nc2 <- max(clust2)
        
        clustcols <- grDevices::rainbow(nc2)
        
        if (length(noclust2) != 0) {
          clustcols <- c("grey80", clustcols)
          clust2 <- clust2 + 1
        }
        clustcol2 <- clustcols[clust2]
        names(clustcol2) <- names(clust2)
      }
    }
    names(clustcol1) <- names(clust1)
    names(clustcol2) <- names(clust2)
    
  } else {
    clust1 <- clust1[kept1]
    
    if (!is.null(clust1)) {
      noclust <- which(clust1 == 0)
      
      clusttab <- table(clust1)
      cnames <- names(clusttab)
      cnames <- cnames[cnames != "0"]
      for (i in 1:length(cnames)) {
        clust1[clust1 == cnames[i]] <- i
      }
      
      clustcols <- grDevices::rainbow(max(clust1))
      
      if (!is.null(colorVec)) {
        if (length(colorVec) < max(clust1)) {
          warning("'colorVec' too short (number of clusters = ", 
                  max(clust1), ").")
        }
        clustcols <- clustcols[!clustcols %in% colorVec]
        clustcols <- c(colorVec, clustcols)
      }
      if (length(noclust) != 0) {
        clustcols <- c("grey80", clustcols)
        clust1 <- clust1 + 1
      }
      clustcol1 <- clustcols[clust1]
      names(clustcol1) <- names(clust1)

    } else {
      warning('No clusterings determined.')
      
      clust1 <- NULL
      
      clustcol1 <- rep("grey40", ncol(adja1))
    }
    
    clustcol2 <- NULL
    
  }
  
  
  return(list(clustcol1 = clustcol1, clustcol2 = clustcol2))
}

# ===== End R/dot-getClustCols.R =====

# ===== Begin R/dot-getNodeSize.R =====

#' @keywords internal
.getNodeSize <- function(nodeSize, normPar, nodeSizeSpread, adja, countMat, 
                          normCounts, assoType, kept, cexNodes, cexHubs, hubs, 
                          highlightHubs, degree, between,  close, eigen) {
  
  getsize <- function(x, nodeSizeSpread, cexNodes) {
    (x - min(x)) / (max(x) - min(x)) * nodeSizeSpread + cexNodes
  }
  
  if (nodeSize == "fix") {
    nodeSize <- (7*exp(-ncol(adja)/80)+1) * cexNodes
    
    if (cexNodes != cexHubs & highlightHubs) {
      nodeSize.tmp <- nodeSize
      hubSize <- (7*exp(-ncol(adja)/80)+1) * cexHubs
      
      hubs <- hubs[hubs %in% colnames(adja)]
      
      nodeSize <- rep(nodeSize.tmp, ncol(adja))
      nodeSize[match(hubs, rownames(adja))] <- hubSize
    }
    
  } else if (nodeSize == "degree") {
    degree <- abs(degree[kept])
    nodeSize <- getsize(degree, nodeSizeSpread, cexNodes)
    
  } else if (nodeSize == "betweenness") {
    between <- abs(between[kept])
    nodeSize <- getsize(between, nodeSizeSpread, cexNodes)
    
  } else if (nodeSize == "closeness") {
    close <- abs(close[kept])
    nodeSize <- getsize(close, nodeSizeSpread, cexNodes)
    
  } else if (nodeSize == "eigenvector") {
    
    eigen <- abs(eigen[kept])
    nodeSize <- getsize(eigen, nodeSizeSpread, cexNodes)
    
  } else if (nodeSize == "counts") {
    
    if (is.null(countMat)) {
      stop("Count matrix must be available for node sizes based on counts.")
    }
    
    if (assoType != "dissimilarity") {
      absfreq <- apply(countMat, 2, stats::median)[kept]
    } else {
      absfreq <- apply(countMat, 1, stats::median)[kept]
    }
    
    names(absfreq) <- colnames(adja)
    absfreq <- absfreq[colnames(adja)]
    
    nodeSize <- absfreq/max(absfreq) * nodeSizeSpread * cexNodes + 1
    
  } else if (nodeSize == "normCounts") {
    
    if (assoType != "dissimilarity") {
      normCounts_sum <- colSums(normCounts)[kept]
      
    } else { # dissimilarity network
      normCounts_sum <- rowSums(normCounts)[kept]
      warning("Node sizes based on normalized counts not meaningful ", 
              "for dissimilarity networks.")
    }
    
    nodeSize <- getsize(normCounts_sum, nodeSizeSpread, cexNodes)
  } else if (nodeSize %in% c("TSS", "fractions", "CSS", "COM", "rarefy", "VST", 
                             "clr", "mclr")) {
    if (is.null(countMat)) {
      stop("Count matrix must be available for node sizes based on ", 
           "normalized counts.")
    }
    
    if (nodeSize == "clr") {
      if (any(countMat == 0)) countMat <- countMat + 1
    }
    
    normCounts <- .normCounts(countMat, normMethod = nodeSize, 
                              normParam = normPar, zeroMethod = "none", 
                              needfrac = FALSE, verbose = FALSE)
    
    if (assoType != "dissimilarity") { 
      normCounts_sum <- colSums(normCounts)[kept]
      
    } else { # dissimilarity network
      normCounts_sum <- rowSums(normCounts)[kept]
      warning("Node sizes based on normalized counts not meaningful ", 
              "for dissimilarity networks.")
    }
    
    nodeSize <- getsize(normCounts_sum, nodeSizeSpread, cexNodes)
    
  }
  
  return(nodeSize)
  
}

# ===== End R/dot-getNodeSize.R =====

# ===== Begin R/dot-getPermGroupMat.R =====

#' @keywords internal
.getPermGroupMat <- function(n1, n2, n, nPerm, matchDesign) {
  
  # group vector: n1 samples in group1 and n2 samples in group 2
  groupvec <- c(rep(1, n1), rep(2, n2))
  
  if (is.null(matchDesign)) {

    # maximum number of permutations
    maxcomb <- choose(n, n1)
    
    if (maxcomb < nPerm) {
      tmp <- ifelse(maxcomb < 500, " (not recommended).", ".")
      stop(paste0("Possible number of permutations is smaller than 'nPerm'. ",
                  "Either increase sample size or set 'nPerm' to ", 
                  maxcomb, tmp))
    }
    
    if (maxcomb == nPerm) {
      
      # matrix with all possible permutations / combinations
      # (each column gives indices of samples in group 1)
      combmat <- utils::combn(n, n1)
      
      # matrix with permuted group labels (each column belongs to a sample)
      perm_group_mat <- matrix(NA, nrow = maxcomb, ncol = n)
      
      for (i in 1:maxcomb) {
        perm_group_mat[i, combmat[,i]] <- 1
        perm_group_mat[i, -combmat[,i]] <- 2
      }
      
      
    } else {
      perm_group_mat <- t(sapply(1:(nPerm + 10), function(x) sample(groupvec)))
      
      perm_group_mat <- .cleanPermMat(perm_group_mat, groupvec)
      
      iter <- 0
      
      while (nrow(perm_group_mat) < nPerm) {
        perm_group_mat <- rbind(perm_group_mat, sample(groupvec))
        
        perm_group_mat <- .cleanPermMat(perm_group_mat, groupvec)
        
        iter <- iter + 1
        
        if (iter == 100000) {
          stop(paste0("Unique matrix with permuted group labels ",
                      "could not be computed within 100000 iterations."))
        }
      }
    }
    
  } else {

    # size of matching sets
    set_size <- sum(matchDesign)
    
    # number of sets
    n_sets <- n / set_size
    
    maxcomb <- .getMaxCombMatch(matchDesign, n = n)
    
    if (maxcomb < nPerm) {
      tmp <- ifelse(maxcomb < 500, 
                    " (not recommended).", 
                    " to perform an exact permutation test.")
      
      stop(paste0("Possible number of permutations for this match design ", 
                  "is smaller than 'nPerm'. ",
                  "Either increase sample size or set 'nPerm' to ", 
                  maxcomb, tmp))
      
    } else {
      
      exact <- ifelse(nPerm == maxcomb, TRUE, FALSE)

      # group vector corresponding to matching design
      groups_orig <- rep(c(rep(1, matchDesign[1]), 
                           rep(2, matchDesign[2])), 
                         n_sets)
      
      perm_func <- function(x) {
        groups_perm <- NULL
        
        for (i in 1:n_sets) {
          groups_perm <- c(groups_perm, 
                           sample(c(rep(1, matchDesign[1]),
                                    rep(2, matchDesign[2]))))
        }
        
        # shuffled groups belonging to original group 1 
        groups_perm1 <- groups_perm[groups_orig == 1]
        
        # shuffled groups belonging to original group 2
        groups_perm2 <- groups_perm[groups_orig == 2]
        
        c(groups_perm1, groups_perm2)
      }
      
      perm_group_mat <- t(sapply(1:(nPerm + 10), perm_func))
      
      perm_group_mat <- .cleanPermMat(perm_group_mat, groupvec, exact = exact)
      
      iter <- 0
      
      while (nrow(perm_group_mat) < nPerm) {
        groups_perm <- NULL
        
        for (i in 1:n_sets) {
          groups_perm <- c(groups_perm, 
                           sample(c(rep(1, matchDesign[1]),
                                    rep(2, matchDesign[2]))))
        }
        
        # shuffled groups belonging to original group 1 
        groups_perm1 <- groups_perm[groups_orig == 1]
        
        # shuffled groups belonging to original group 2
        groups_perm2 <- groups_perm[groups_orig == 2]
        
        perm_group_mat <- rbind(perm_group_mat, c(groups_perm1, groups_perm2))
        perm_group_mat <- .cleanPermMat(perm_group_mat, groupvec, exact = exact)
        
        iter <- iter + 1
        if (iter == 100000) {
          stop(paste0("Unique matrix with permuted group labels ",
                      "could not be computed within 100000 iterations. ",
                      "Consider increasing \"nPerm\"."))
        }
      }
    }
  }
  
  perm_group_mat <- perm_group_mat[1:nPerm, ]
  
  return(perm_group_mat)
}


# ===== End R/dot-getPermGroupMat.R =====

# ===== Begin R/dot-getVecNames.R =====

#' @title Function for Generating Vector Names
#'
#' @description The function generates names for a vector that contains elements
#'   of the lower triangle of a matrix. The R code has been copied from
#'   \code{getNames} (not exported function of the \code{discordant} package)
#'   and changed such that the names are generated by columns (and not by rows
#'   as in the original function, which produces implausible results).
#'
#' @param x symmetric matrix for which the column and row names should be
#'   returned as a vector
#' @keywords internal   

.getVecNames <- function(x) {
  
  temp <- matrix(NA, nrow = nrow(x), ncol = nrow(x))
  
  diag <- lower.tri(temp, diag = FALSE)
  
  temp[diag] <- rep(1, sum(diag == TRUE))
  
  namesMatrix <- NULL
  
  for (i in 1:dim(temp)[2]) {
    outputCol <- temp[, i]
    index <- which(is.na(outputCol) == FALSE)
    
    if (length(index) > 0) {
      tempMatrix <- cbind(rownames(x)[index],
                          rep(rownames(x)[i], length(index)))
      namesMatrix <- rbind(namesMatrix, tempMatrix)
    }
  }
  
  vector_names <- apply(namesMatrix, 1, function(k) paste(k[1],
                                                          "_", k[2], sep = ""))
  return(vector_names)
}



# ===== End R/dot-getVecNames.R =====

# ===== Begin R/dot-normCounts.R =====

#' @keywords internal
.normCounts <- function(countMat, normMethod, normParam, zeroMethod, needfrac,
                        verbose) {
  
  if (normMethod == "none") {
    countMat_norm <- countMat
    if (needfrac) {
      attributes(countMat_norm)$scale <- "fractions"
      if (verbose %in% 2:3) message("Counts normalized by total sum scaling.")
    } else {
      attributes(countMat_norm)$scale <- "counts"
    }
    
    return(countMat_norm)
  }
  
  
  if (normMethod %in% c("rarefy", "VST") & 
      attributes(countMat)$scale != "integer") {
    countMat.tmp <- countMat
    countMat <- apply(countMat.tmp, 2, as.integer)
    rownames(countMat) <- rownames(countMat.tmp)
  }
  
  #-----------------------------------------------------------------------------
  if (normMethod %in% c("fractions", "TSS")) {
    
    if (attributes(countMat)$scale != "fractions") {
      countMat_norm <- t(apply(countMat, 1, function(x) x/sum(x)))
      attributes(countMat_norm)$scale <- "fractions"
    }else {
      countMat_norm <- countMat
    }
    
    if (verbose %in% 2:3) message("Counts normalized by total sum scaling.")
    
  } else if (normMethod == "CSS") {
    
    normParam$obj <- t(countMat)
    if (is.null(normParam$p)) normParam$p <- 0.75
    if (is.null(normParam$sl)) normParam$sl <- 100
    
    if (verbose %in% 2:3) {
      message("Execute cumNormMat(){metagenomeSeq} ... ",
              appendLF = FALSE)
    }
    countMat_norm <- t(do.call(metagenomeSeq::cumNormMat, normParam))
    if (verbose %in% 2:3) message("Done.")
    
    attributes(countMat_norm)$scale <- "CSS normalized"
    
  } else if (normMethod == "COM") {
    
    if (verbose %in% 2:3) {
      message("Normalize counts by common sum scaling ... ",
              appendLF = FALSE)
    }
    
    countMat_norm <- t(apply(countMat, 1, function(x) {
      (x * min(rowSums(countMat)) / sum(x))
    }))
    
    if (verbose %in% 2:3) message("Done.")
    
    attributes(countMat_norm)$scale <- "COM normalized"
    
  } else if (normMethod == "rarefy") {
    
    normParam$x <- countMat
    if (is.null(normParam$sample)) {
      normParam$sample <- min(Matrix::rowSums(countMat))
    }
    
    if (verbose %in% 2:3) {
      message("Execute rrarefy(){vegan} ... ", appendLF = FALSE)
    }
    
    countMat_norm <- do.call(vegan::rrarefy, normParam)
    
    if (verbose %in% 2:3) message("Done.")
    
    attributes(countMat_norm)$scale <- "rarefied"
    
  } else if (normMethod == "VST") {
    
    normParam$object <- t(countMat)
    
    if (verbose %in% 2:3) {
      message("Execute varianceStabilizingTransformation(){DESeq2} ... ",
              appendLF = FALSE)
    }
    if (zeroMethod == "none") {
      countMat_norm_t <- try(do.call(DESeq2::varianceStabilizingTransformation,
                                     normParam), silent = TRUE)
      
      if (inherits(countMat_norm_t, "try-error")) {
        stop("Every variable contains at least one zero. ",
             "VST normalization not possible without zero replacement.")
      }
      
    } else {
      countMat_norm_t <- do.call(DESeq2::varianceStabilizingTransformation, 
                                 normParam)
    }
    
    countMat_norm <- t(countMat_norm_t)
    rm(countMat_norm_t)
    
    if (verbose %in% 2:3) message("Done.")
    
    attributes(countMat_norm)$scale <- "VST normalized"
    
  } else if (normMethod == "clr") {
    
    normParam$x.f <- countMat
    normParam$mar <- 1
    if (is.null(normParam$base)) normParam$base <- exp(1)
    
    if (verbose %in% 2:3) {
      message("Execute clr(){SpiecEasi} ... ", appendLF = FALSE)
    }
    
    countMat_norm <- t(do.call(SpiecEasi::clr, normParam))
    
    if (verbose %in% 2:3) message("Done.")
    
    attributes(countMat_norm)$scale <- "clr transformed"
    
  } else if (normMethod == "mclr") {
    
    normParam$dat <- countMat
    
    if (verbose %in% 2:3) {
      message("Execute mclr(){SPRING} ... ", appendLF = FALSE)
    }
    
    countMat_norm <- do.call(SPRING::mclr, normParam)
    
    if (verbose %in% 2:3) message("Done.")
    
    attributes(countMat_norm)$scale <- "mclr transformed"
    
  } else {
    warning("No normalization conducted. ",
            "'normMethod' must be one of 'none', 'fractions', 'TSS', ", 
            "'CSS', 'COM', 'rarefy', 'VST', 'clr', 'mclr'.")
  }
  
  return(countMat_norm)
}

# ===== End R/dot-normCounts.R =====

# ===== Begin R/dot-permTestDiffAsso.R =====

#' @title Permutation Tests for Determining Differential Associations
#'
#' @description The function implements procedures to test whether pairs of taxa
#'   are differentially associated, whether a taxon is differentially associated
#'   to all other taxa, or whether two networks are differentially associated
#'   between two groups as proposed  by \cite{Gill et al.(2010)}.
#'
#' @param countMat1,countMat2 matrices containing microbiome data (read counts)
#'   of group 1 and group 2 (rows represent samples and columns taxonomic units,
#'   respectively).
#' @param countsJoint joint count matrices before preprocessing
#' @param normCounts1,normCounts2 normalized count matrices.
#' @param assoMat1,assoMat2 association matrices corresponding to the two count
#'   matrices. The associations must have been estimated from the count matrices
#'   \code{countMat1} and \code{countMat2}.
#' @param paramsNetConstruct parameters used for network construction.
#' @param method character vector indicating the tests to be performed. Possible
#'   values are \code{"connect.pairs"} (differentially correlated taxa pairs),
#'   \code{"connect.variables"} (one taxon to all other) and
#'   \code{"connect.network"} (differentially connected networks). By default,
#'   all three tests are conducted.
#' @param fisherTrans logical indicating whether the correlation values should
#'   be Fisher-transformed.
#' @param pvalsMethod currently only \code{"pseudo"} is available, where 1 is
#'   added to the number of permutations and the permutation test statistics
#'   being more extreme than the observed one in order to avoid zero p-values.
#' @param adjust multiple testing adjustment for the tests for differentially
#'   correlated pairs of taxa; possible values are "lfdr" (default) for local
#'   false discovery rate correction (via \code{\link[fdrtool]{fdrtool}}) or one
#'   of the methods provided by \code{\link[stats]{p.adjust}}
#' @param adjust2 multiple testing adjustment for the tests if a taxa pair is
#'   differentially correlated to all other taxa; possible methods are those
#'   provided by \code{\link[stats]{p.adjust}} (a few hundred tests are
#'   necessary for the local fdr correction)
#' @param trueNullMethod character indicating the method used for estimating the
#'   proportion of true null hypotheses from a vector of p-values. Used for the
#'   adaptive Benjamini-Hochberg method for multiple testing adjustment (chosen
#'   by \code{adjust = "adaptBH"}).
#' @param alpha significance level
#' @param lfdrThresh defines a threshold for the local fdr if "lfdr" is chosen
#'   as method for multiple testing correction; defaults to 0.2, which means
#'   that correlations with a corresponding local fdr less than or equal to 0.2
#'   are identified as significant
#' @param nPerm number of permutations
#' @param matchDesign Numeric vector with two elements specifying an optional 
#'   matched-group (i.e. matched-pair) design, which is used for the permutation 
#'   tests in \code{\link{netCompare}} and \code{\link{diffnet}}. \code{c(1,1)} 
#'   corresponds to a matched-pair design. A 1:2 matching, for instance, is 
#'   defined by \code{c(1,2)}, which means that the first sample of group 1 is 
#'   matched to the first two samples of group 2 and so on. 
#'   The appropriate order of samples must be ensured. If 
#'   \code{NULL}, the group memberships are shuffled randomly while group sizes
#'   identical to the original data set are ensured.
#' @param callNetConstr call inherited from \code{netConstruct()}.
#' @param cores number of CPU cores (permutation tests are executed parallel)
#' @param verbose if \code{TRUE}, status messages and numbers of SparCC
#'   iterations are printed
#' @param logFile character string naming the log file within which the current
#'   iteration number is stored
#' @param seed an optional seed for reproducibility of the results
#' @param fileLoadAssoPerm  character giving the name (without extenstion) 
#'   or path of the file storing the "permuted" association/dissimilarity 
#'   matrices that have been exported by setting \code{storeAssoPerm} to 
#'   \code{TRUE}. Only used for permutation tests. Set to \code{NULL} if no 
#'   existing associations should be used.
#' @param fileLoadCountsPerm character giving the name (without extenstion) 
#'   or path of the file storing the "permuted" count matrices that have been 
#'   exported by setting \code{storeCountsPerm} to \code{TRUE}. 
#'   Only used for permutation tests, and if \code{fileLoadAssoPerm = NULL}. 
#'   Set to \code{NULL} if no existing count matrices should be used.
#' @param storeAssoPerm logical indicating whether the association (or
#'   dissimilarity) matrices for the permuted data should be stored in a file.
#'   The filename is given via \code{fileStoreAssoPerm}. If \code{TRUE}, 
#'   the computed "permutation" association/dissimilarity matrices can be reused
#'   via \code{fileLoadAssoPerm} to save runtime. Defaults to \code{FALSE}.
#' @param fileStoreAssoPerm character giving the file name to store a matrix
#'   containing a matrix with associations/dissimilarities for the permuted 
#'   data. Can also be a path.
#' @param storeCountsPerm logical indicating whether the permuted count matrices
#'   should be stored in an external file. Defaults to \code{FALSE}.
#' @param fileStoreCountsPerm character vector with two elements giving the 
#'   names of two files storing the permuted count matrices belonging to the 
#'   two groups.
#' @param assoPerm not used anymore.
#' @references
#'   Gill R, Datta S, Datta S (2010). “A statistical framework for differential 
#'   network analysis from microarray data.” \emph{BMC Bioinformatics}, 
#'   11, 95.\cr\cr
#'   Knijnenburg TA, Wessels LF, Reinders MJ, Shmulevich I (2009). “Fewer 
#'   permutations, more accurate P-values.” \emph{Bioinformatics}, 25(12), 
#'   i161–i168.
#'
#' @seealso \code{\link{diffnet}}
#' @keywords internal

.permTestDiffAsso <- function(countMat1, countMat2, countsJoint,
                               normCounts1, normCounts2,
                               assoMat1, assoMat2, 
                               paramsNetConstruct,
                               method = c("connect.pairs", 
                                          "connect.variables",
                                          "connect.network"), 
                               fisherTrans = TRUE,
                               pvalsMethod = "pseudo",
                               adjust = "lfdr", 
                               adjust2 = "holm",
                               trueNullMethod = "convest", 
                               alpha = 0.05,
                               lfdrThresh = 0.2, 
                               nPerm = 1000,
                               matchDesign = NULL, 
                               callNetConstr = NULL,
                               cores = 4,
                               verbose = TRUE, 
                               logFile = "log.txt",
                               seed = NULL, 
                               fileLoadAssoPerm  = NULL,
                               fileLoadCountsPerm = NULL,
                               storeAssoPerm = FALSE,
                               fileStoreAssoPerm = "assoPerm",
                               storeCountsPerm = FALSE,
                               fileStoreCountsPerm = c("countsPerm1", 
                                                       "countsPerm2"),
                               assoPerm = NULL) {
  
  measure <- paramsNetConstruct$measure
  measurePar <- paramsNetConstruct$measurePar
  zeroMethod <- paramsNetConstruct$zeroMethod
  zeroPar <- paramsNetConstruct$zeroPar
  needfrac <- paramsNetConstruct$needfrac
  needint <- paramsNetConstruct$needint
  normMethod <- paramsNetConstruct$normMethod
  normPar <- paramsNetConstruct$normPar
  jointPrepro <- paramsNetConstruct$jointPrepro

  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  if (jointPrepro) {
    n1 <- nrow(normCounts1)
    n2 <- nrow(normCounts2)
    
    xbind <- rbind(normCounts1, normCounts2)
    
  } else {
    n1 <- nrow(countMat1)
    n2 <- nrow(countMat2)
    
    xbind <- rbind(countMat1, countMat2)
  }
  
  n <- n1 + n2
  nVar <- ncol(assoMat1)
  
  #_____________________________________________________
  
  if (!is.null(fileLoadAssoPerm)) {
    stopifnot(is.character(fileLoadAssoPerm))
    stopifnot(length(fileLoadAssoPerm) == 1)
    
    fmat <- fm.open(filenamebase = fileLoadAssoPerm, 
                    readonly = TRUE)
    
    if (!(dim(fmat)[1] == nVar * nPerm && dim(fmat)[2] == nVar * 2)) {
      stop("fileLoadAssoPerm has wrong dimensions. 'nPerm' might be set ", 
           "incorrectly (must equal the number of permutation matrices in ", 
           "'fileLoadAssoPerm').")
    }
    
    close(fmat)
    
  } else if (!is.null(fileLoadCountsPerm)) {
    stopifnot(is.character(fileLoadCountsPerm))
    stopifnot(length(fileLoadCountsPerm) == 2)
    
    fmat_counts1 <- fm.open(filenamebase = fileLoadCountsPerm[1], 
                            readonly = TRUE)
    
    fmat_counts2 <- fm.open(filenamebase = fileLoadCountsPerm[2], 
                            readonly = TRUE)
    
    if (!(nrow(fmat_counts1) == nPerm * n1 && 
          ncol(fmat_counts1) == nVar)) {
      stop("fileLoadCountsPerm has wrong dimensions. 'nPerm' might be set ", 
           "incorrectly (must equal the number of permutation matrices in ", 
           "'fileLoadCountsPerm').")
    }
    
    if (!(nrow(fmat_counts2) == nPerm * n2 && 
          ncol(fmat_counts2) == nVar)) {
      stop("fileLoadCountsPerm has wrong dimensions. 'nPerm' might be set ", 
           "incorrectly (must equal the number of permutation matrices in ", 
           "'fileLoadCountsPerm').")
    }
    
    close(fmat_counts1)
    close(fmat_counts2)
    
  } else {
    perm_group_mat <- .getPermGroupMat(n1 = n1, n2 = n2, n = n, nPerm = nPerm, 
                                         matchDesign = matchDesign)
  }
  
  #-----------------
  if (storeCountsPerm) {
    stopifnot(is.character(fileStoreCountsPerm))
    stopifnot(length(fileStoreCountsPerm) == 2)
    
    fmat_counts1 <- fm.create(filenamebase = fileStoreCountsPerm[1], 
                              nrow = (n1 * nPerm), ncol = nVar)
    fmat_counts2 <- fm.create(filenamebase = fileStoreCountsPerm[2], 
                              nrow = (n2 * nPerm), ncol = nVar)
    
    if (verbose) {
      message("Files '", 
              paste0(fileStoreCountsPerm[1], ".bmat, "),
              paste0(fileStoreCountsPerm[1], ".desc.txt, "),
              paste0(fileStoreCountsPerm[2], ".bmat, and "),
              paste0(fileStoreCountsPerm[2], ".desc.txt created. "))
    }
    
    close(fmat_counts1)
    close(fmat_counts2)
  }
  
  #-----------------
  if (storeAssoPerm) {
    stopifnot(is.character(fileStoreAssoPerm))
    stopifnot(length(fileStoreAssoPerm) == 1)
    
    fmat = fm.create(filenamebase = fileStoreAssoPerm, 
                     nrow = (nVar * nPerm), ncol = (2 * nVar))
    
    if (verbose) {
      message("Files '", 
              paste0(fileStoreAssoPerm, ".bmat and "),
              paste0(fileStoreAssoPerm, ".desc.txt created. "))
    }
    
    close(fmat)
  }
  
  #_____________________________________________________
  # generate teststatistics for permutated data
  
  if (!is.null(seed)) {
    seeds <- sample.int(1e8, size = nPerm)
  }
  
  if (verbose) message("Execute permutation tests ... ")
  
  if (cores > 1) {
    cl <- parallel::makeCluster(cores, outfile = "")
    doSNOW::registerDoSNOW(cl)
    if (!is.null(logFile)) cat("", file=logFile, append=FALSE)
    '%do_or_dopar%' <- get('%dopar%')
  } else {
    '%do_or_dopar%' <- get('%do%')
  }
  
  if (verbose) {
    pb <- utils::txtProgressBar(0, nPerm, style=3)
    
    progress <- function(n) {
      utils::setTxtProgressBar(pb,n)
    }
    
    opts <- list(progress=progress)
  } else {
    opts <- list()
  }
  
  p <- NULL
  
  #-----------------------------------------------------------------------------
  # Run foreach
  
  result <- foreach(
    p = 1:nPerm,
    .packages = c("filematrix"),
    .export = c(
      ".calcAssociation",
      "cclasso",
      "gcoda",
      ".diffConnectPairs",
      ".diffConnectVariables",
      ".diffConnectNetwork",
      ".getVecNames"
    ),
    .options.snow = opts
  ) %do_or_dopar% {
    
    
    if (!is.null(logFile)) {
      cat(paste("Iteration", p,"\n"),
          file=logFile, append=TRUE)
    }
    
    if (verbose) progress(p)
    
    if (!is.null(seed)) set.seed(seeds[p])
    
    if (!is.null(assoPerm)) {
      # load permutation association matrices (old version)
      assoMat1.tmp <- assoPerm[[1]][[p]]
      assoMat2.tmp <- assoPerm[[2]][[p]]
      count1.tmp <- count2.tmp <- NULL
      dimnames(assoMat1.tmp) <- dimnames(assoMat1)
      dimnames(assoMat2.tmp) <- dimnames(assoMat2)
      
    } else if (!is.null(fileLoadAssoPerm )) {
      
      fmat <- fm.open(filenamebase = fileLoadAssoPerm, 
                      readonly = TRUE)
      
      # load permutation asso/diss matrices
      assoMat1.tmp <- fmat[(p-1) * nVar + (1:nVar), 
                           1:nVar]
      assoMat2.tmp <- fmat[(p-1) * nVar + (1:nVar), 
                           nVar + (1:nVar)]
      
      dimnames(assoMat1.tmp) <- dimnames(assoMat1)
      dimnames(assoMat2.tmp) <- dimnames(assoMat2)
      
      count1.tmp <- count2.tmp <- NULL
      
      close(fmat)
      
    } else {
      
      if (!is.null(fileLoadCountsPerm)) {
        
        fmat_counts1 <- fm.open(filenamebase = 
                                  fileLoadCountsPerm[1], 
                                readonly = TRUE)
        
        fmat_counts2 <- fm.open(filenamebase = 
                                  fileLoadCountsPerm[2], 
                                readonly = TRUE)
        
        # load permutation count matrices
        count1.tmp <- 
          fmat_counts1[(p-1) * n1 + (1:n1), 1:nVar]
        
        count2.tmp <- 
          fmat_counts2[(p-1) * n2 + (1:n2), 1:nVar]
        
        close(fmat_counts1)
        close(fmat_counts2)
        
      } else {
        # generate permutation count matrices
        
        count1.tmp <- 
          xbind[which(perm_group_mat[p, ] == 1), ]
        
        count2.tmp <- 
          xbind[which(perm_group_mat[p, ] == 2), ]
        
        if (!jointPrepro) {
          # zero treatment and normalization necessary if
          # in network construction two count matrices 
          # were given or dissimilarity network is created
          
          suppressMessages(
            count1.tmp <- .zeroTreat(countMat = count1.tmp, 
                                     zeroMethod = zeroMethod,
                                     zeroParam = zeroPar, 
                                     needfrac = needfrac,
                                     needint = needint, 
                                     verbose = FALSE))
          
          suppressMessages(
            count2.tmp <- .zeroTreat(countMat = count2.tmp, 
                                     zeroMethod = zeroMethod,
                                     zeroParam = zeroPar, 
                                     needfrac = needfrac,
                                     needint = needint, 
                                     verbose = FALSE))
          
          suppressMessages(
            count1.tmp <- .normCounts(countMat = count1.tmp, 
                                      normMethod = normMethod,
                                      normParam = normPar, 
                                      zeroMethod = zeroMethod,
                                      needfrac = needfrac, 
                                      verbose = FALSE))
          
          suppressMessages(
            count2.tmp <- .normCounts(countMat = count2.tmp, 
                                      normMethod = normMethod,
                                      normParam = normPar, 
                                      zeroMethod = zeroMethod,
                                      needfrac = needfrac, 
                                      verbose = FALSE))
        }
        
        if (storeCountsPerm) {
          fmat_counts1 <- fm.open(filenamebase = 
                                    fileStoreCountsPerm[1])
          
          fmat_counts2 <- fm.open(filenamebase = 
                                    fileStoreCountsPerm[2])
          
          fmat_counts1[(p-1) * n1 + (1:n1), 
                       1:nVar] <- count1.tmp
          fmat_counts2[(p-1) * n2 + (1:n2), 
                       1:nVar] <- count2.tmp
          
          close(fmat_counts1)
          close(fmat_counts2)
        }
      }
      
      assoMat1.tmp <- .calcAssociation(count1.tmp,
                                       measure = measure,
                                       measurePar = measurePar,
                                       verbose = FALSE)$assoMat
      
      assoMat2.tmp <- .calcAssociation(count2.tmp,
                                       measure = measure,
                                       measurePar = measurePar,
                                       verbose = FALSE)$assoMat
      
      dimnames(assoMat1.tmp) <- dimnames(assoMat1)
      dimnames(assoMat2.tmp) <- dimnames(assoMat2)
      
      if (storeAssoPerm) {
        fmat <- fm.open(filenamebase = fileStoreAssoPerm)
        
        fmat[(p-1) * nVar + (1:nVar), 
             1:nVar] <- assoMat1.tmp
        fmat[(p-1) * nVar + (1:nVar), 
             nVar + (1:nVar)] <- assoMat2.tmp
        
        close(fmat)
      }
    }
    
    returnlist <- list()
    
    # teststatistics for simulated data
    if ("connect.pairs" %in% method) {
      connectPairs <- .diffConnectPairs(assoMat1.tmp,
                                         assoMat2.tmp,
                                         fisherTrans)
      returnlist[["connectPairs"]] <- connectPairs
    }
    if ("connect.variables" %in% method) {
      connectVariables <- .diffConnectVariables(assoMat1.tmp,
                                                 assoMat2.tmp,
                                                 nVar,
                                                 fisherTrans)
      returnlist[["connectVariables"]] <- connectVariables
    }
    if ("connect.network" %in% method) {
      connectNetwork <- .diffConnectNetwork(assoMat1.tmp,
                                             assoMat2.tmp,
                                             nVar,
                                             fisherTrans)
      returnlist[["connectNetwork"]] <- connectNetwork
    }
    
    returnlist
  }
  #-----------------------------------------------------------------------------
  
  if (cores > 1) parallel::stopCluster(cl)
  
  #____________________________________________________
  
  output <- list()
  
  if (verbose) close(pb) 
  
  # Define whether permutation test is exact or approximative
  if (is.null(matchDesign)) {
    if (nPerm == choose(n, n1)) {
      exact <- TRUE
    } else {
      exact <- FALSE
    }
  } else {
    if (nPerm == .getMaxCombMatch(matchDesign = matchDesign, n = n)) {
      exact <- TRUE
    } else {
      exact <- FALSE
    }
  }
  
  if ("connect.pairs" %in% method) {
    
    # test statistic for original data
    connectPairsOrig <- .diffConnectPairs(assoMat1, assoMat2, fisherTrans)
    
    # test statistics for simulated data
    connectPairs <- matrix(NA, nPerm, length(connectPairsOrig),
                           dimnames = list(1:nPerm, names(connectPairsOrig)))
    
    for (i in 1:nPerm) {
      connectPairs[i, ] <- result[[i]]$connectPairs
    }
    
    if (pvalsMethod == "pseudo") {
      
      if (exact) {
        # Exact permutation test
        pvalsVec <- sapply(1:ncol(connectPairs), function(i) {
          sum(connectPairs[, i] >= connectPairsOrig[i]) / nPerm
        })
        
      } else {
        # Approximated p-values
        pvalsVec <- sapply(1:ncol(connectPairs), function(i) {
          (sum(connectPairs[, i] >= connectPairsOrig[i]) + 1) / (nPerm + 1)
        })
      }
      
    } #else {
    #   pvalsVec <- calc_perm_pvals(tstatPerm = connectPairs,
    #                               tstatObs = connectPairsOrig,
    #                               nExceed = nExceed, ADalpha = 0.05)
    # }
    
    names(pvalsVec) <- names(connectPairsOrig)
    
    output[["pvalsVec"]] <- pvalsVec
    
    # adjust for multiple testing
    if (verbose & adjust != "none") {
      message("Adjust for multiple testing using '", adjust, "' ... ",
              appendLF = FALSE)
    }
    
    pAdjust <- multAdjust(pvals = pvalsVec, adjust = adjust,
                          trueNullMethod = trueNullMethod, verbose = verbose)
    
    if (verbose & adjust != "none") message("Done.")
    
    output[["pAdjustVec"]] <- pAdjust
    
    mat.tmp <- assoMat1
    mat.tmp[lower.tri(mat.tmp)] <- pvalsVec
    mat.tmp[upper.tri(mat.tmp)] <- t(mat.tmp)[upper.tri(t(mat.tmp))]
    pvalsMat <- mat.tmp
    
    output[["pvalsMat"]] <- pvalsMat
    
    if (adjust == "none") {
      output[["pAdjustMat"]] <- NULL
    } else {
      mat.tmp[lower.tri(mat.tmp)] <- output[["pAdjustVec"]]
      mat.tmp[upper.tri(mat.tmp)] <- t(mat.tmp)[upper.tri(t(mat.tmp))]
      output[["pAdjustMat"]] <- mat.tmp
    }
    
    output[["testStatData"]] <- connectPairsOrig
    
    output[["testStatPerm"]] <- connectPairs
    
  }
  
  if ("connect.variables" %in% method) {
    
    connectVariablesOrig <- .diffConnectVariables(assoMat1, assoMat2, nVar, 
                                                   fisherTrans)
    
    connectVariables <- matrix(NA, nPerm, length(connectVariablesOrig),
                               dimnames = list(1:nPerm,
                                               names(connectVariablesOrig)))
    
    for (i in 1:nPerm) {
      connectVariables[i, ] <- result[[i]]$connectVariables
    }
    
    if (exact) {
      # Exact permutation test
      pvalsConnectVariables <-
        sapply(1:ncol(connectVariables), function(i) {
          sum(connectVariables[, i] >= connectVariablesOrig[i]) / nPerm
        })
      
    } else {
      # Approximated p-values
      pvalsConnectVariables <-
        sapply(1:ncol(connectVariables), function(i) {
          (sum(connectVariables[, i] >= connectVariablesOrig[i]) + 1) / 
            (nPerm + 1)
        })
    }

    names(pvalsConnectVariables) <- names(connectVariablesOrig)
    
    output[["pvalsConnectVariables"]] <- pvalsConnectVariables
    
    # adjust for multiple testing
    if (adjust2 == "none") {
      output[["pAdjustConnectVariables"]] <- NULL
      
    } else if (adjust == "lfdr") {
      lfdr <- fdrtool::fdrtool(pvalsConnectVariables, statistic = "pvalue", 
                               plot = FALSE)$lfdr
      output[["pAdjustConnectVariables"]] <- lfdr
      
    } else {
      p.adj <- p.adjust(pvalsConnectVariables, adjust2)
      output[["pAdjustConnectVariables"]] <- p.adj
    }
    
  }
  
  if ("connect.network" %in% method) {
    connectNetworkOrig <- .diffConnectNetwork(assoMat1, assoMat2, nVar, 
                                               fisherTrans)
    
    connectNetwork <- numeric(nPerm)
    
    for (i in 1:nPerm) {
      connectNetwork[i] <- result[[i]]$connectNetwork
    }
    
    if (exact) {
      # Exact permutation test
      pvalConnectNetwork <- sum(connectNetwork >= connectNetworkOrig)/ nPerm
      
    } else {
      # Approximated p-values
      pvalConnectNetwork <- (sum(connectNetwork >= connectNetworkOrig) + 1) / 
        (nPerm + 1)
    }
    
    
    output[["pvalConnectNetwork"]] <- pvalConnectNetwork
  }
  
  return(output)
}



# calculate test statistic for differential connectivity for all variable pairs
.diffConnectPairs <- function(assoMat1, assoMat2, fisherTrans = TRUE) {
  
  # transform distance matrix to vector
  diag <- lower.tri(assoMat1, diag = FALSE)
  distvec1 <- assoMat1[diag]
  distvec2 <- assoMat2[diag]
  names(distvec1) <- names(distvec2) <- .getVecNames(assoMat1)
  
  if (fisherTrans) {
    # Fisher transformation of correlation coefficients
    z1 <- atanh(distvec1)
    z2 <- atanh(distvec2)
    diff <- abs(z1 - z2)
  } else {
    diff <- abs(distvec1 - distvec2)
  }
  return(diff)
}


# calculate test statistic for difference in connectivity between a single
# variable and all other variables
.diffConnectVariables <- function(assoMat1, assoMat2, nVar, fisherTrans = TRUE) {
  
  if (fisherTrans) {
    # Fisher transformation of correlation coefficients
    Z1 <- atanh(assoMat1)
    Z2 <- atanh(assoMat2)
    
    # build matrix with absolute differences of z-values
    diff <- abs(Z1 - Z2)
    diag(diff) <- 0
    
  } else {
    diff <- abs(assoMat1 - assoMat2)
  }
  
  ### test statistic
  d_vec <- numeric(nVar)
  
  # calculate test statistics for all variables
  for (i in 1:nVar) {
    d_vec[i] <- sum(diff[i, -i]) / (nVar - 1)
  }
  
  names(d_vec) <- colnames(assoMat1)
  return(d_vec)
}


# calculate test statistic for difference in connectivity for the whole network
.diffConnectNetwork <- function(assoMat1, assoMat2, nVar, fisherTrans = TRUE) {
  
  if (fisherTrans) {
    # Fisher transformation of correlation coefficients
    Z1 <- atanh(assoMat1)
    Z2 <- atanh(assoMat2)
    
    # build matrix with absolute differences of z-values
    diff <- abs(Z1 - Z2)
    diag(diff) <- 0
  } else {
    diff <- abs(assoMat1 - assoMat2)
  }
  
  # test statistic
  d <- (sum(diff) - sum(diag(diff))) / (nVar * (nVar-1))
  return(d)
}



# ===== End R/dot-permTestDiffAsso.R =====

# ===== Begin R/dot-sparsify.R =====

#' @keywords internal
.sparsify <- function(assoMat,
                      countMat,
                      sampleSize,
                      measure,
                      measurePar,
                      assoType,
                      sparsMethod,
                      thresh,
                      alpha,
                      adjust,
                      lfdrThresh,
                      trueNullMethod,
                      nboot,
                      assoBoot = NULL,
                      softThreshType,
                      softThreshPower,
                      softThreshCut,
                      kNeighbor,
                      knnMutual,
                      cores,
                      verbose,
                      logFile = NULL,
                      seed = NULL) {
  
  if (sparsMethod == "threshold") {
    
    assoNew <- assoMat
    
    if (assoType == "dissimilarity") {
      if (thresh < 0) warning("'thresh' smaller than 0. No edges selected.")
      assoNew[assoNew > thresh] <- Inf
      
    } else {
      if (thresh > 1) warning("'thresh' not in [0,1]. No edges selected.")
      if (thresh < 0) warning("'thresh' not in [0,1]. All edges selected.")
      assoNew[abs(assoNew) < thresh] <- 0
    }
    
  } else if (sparsMethod %in% c("t-test", "bootstrap")) {   #hypothesis testing
    
    assoVec <- assoMat[lower.tri(assoMat)]
    
    if (sparsMethod == "t-test") {
      
      if (is.null(countMat)) {
        df <- sampleSize - 2
      } else {
        df <- nrow(countMat) - 2
      }
      
      tstat <- (assoVec * sqrt(df)) / sqrt(1 - assoVec^2)
      pvals <- 2 * (1 - stats::pt(abs(tstat), df))
      pvals[pvals] <- 1
      
    } else {   #bootstrap procedure
      
      if (is.null(countMat)) {
        stop("Count matrix needed for sparsification via bootstrapping.")
      }
      
      bootOut <- .boottest(countMat = countMat,
                           assoMat = assoMat,
                           nboot = nboot,
                           measure = measure,
                           measurePar = measurePar,
                           cores = cores,
                           logFile = logFile,
                           verbose = verbose,
                           seed = seed,
                           assoBoot = assoBoot)
      
      pvalsBoot <- bootOut$pvals
    
      pvals <- pvalsBoot[lower.tri(pvalsBoot)]
      
      assoBoot <- bootOut$assoBoot
    }
    
    # adjust for multiple testing and identify links
    if (adjust == "none") {
      assoVec[pvals > alpha] <- 0
      
    } else {
      
      if (verbose %in% 2:3) {
        message("\nAdjust for multiple testing via '", adjust, "' ... ",
                appendLF = FALSE)
      }
      
      verb.tmp <- ifelse(verbose == 3, TRUE, FALSE)
      pvals.adj <- multAdjust(pvals = pvals, adjust = adjust,
                              trueNullMethod = trueNullMethod,
                              verbose = verb.tmp)
      
      if (verbose %in% 2:3) {
        message("Done.")
      }
      
      assoVec[pvals.adj > alpha] <- 0
    }
    
    assoNew <- assoMat
    assoNew[lower.tri(assoNew)] <- assoVec
    assoNew[upper.tri(assoNew)] <- t(assoNew)[upper.tri(t(assoNew))]
    
  } else if (sparsMethod == "softThreshold") {
    
    if (softThreshType == "signed") {
      simMat <- 0.5 + 0.5 * assoMat
    } else if (softThreshType == "unsigned") {
      simMat <- abs(assoMat)
    } else {
      simMat <- assoMat
      simMat[simMat < 0] <- 0
    }
    
    # power for soft thresholding
    if (is.null(softThreshPower)) {
      
      diag(assoMat) <- 0
      
      verboseTmp <- ifelse(verbose == 3, 5, 2)
      
      params <- list(simMat,
                     dataIsExpr = FALSE,
                     networkType = softThreshType,
                     RsquaredCut = softThreshCut,
                     verbose = verboseTmp,
                     corOptions = list(use = 'p',
                                       nThreads = 1))
      
      if (verbose == 3) {
        softthresh1 <- .suppress_warnings(do.call(WGCNA::pickSoftThreshold, 
                                                  params), 
                           startsWith, "executing")
        
      } else {
        invisible(capture.output(
          softthresh1 <- .suppress_warnings(do.call(WGCNA::pickSoftThreshold, 
                                                    params), 
                                            startsWith, "executing")
        ))
      }
      
      power <-  softthresh1$powerEstimate
      
      if (is.na(power)) {
        message(paste0("\n No soft-thresholding power with R^2 above ", 
                       softThreshCut, ". Power set to 1."))
        power <- 1
      }
      
      if (verbose >= 2) {
        message("\n Estimated soft-thresholding power: ", power)
      }
      
      
    } else {
      power <- softThreshPower
    }
    
    assoNew <- simMat^power
    
  } else if (sparsMethod == "knn") {
    
    knngraph <- cccd::nng(dx = assoMat, k = kNeighbor, mutual = knnMutual)
    knnMat <- as.matrix(igraph::as_adjacency_matrix(knngraph))
    
    if (!knnMutual) {
      knnMat.tmp <- knnMat
      for (i in 1:nrow(knnMat)) {
        knnMat[i, ] <- knnMat.tmp[i, ] | knnMat.tmp[, i]
        knnMat[, i] <- knnMat[i, ]
      }
    }
    
    assoNew <- assoMat
    assoNew[knnMat == 0] <- Inf
    diag(assoNew) <- 0
    
  } else {
    assoNew <- assoMat
  }
  
  #-----------------------------------
  if (sparsMethod != "softThreshold") {
    power <- NULL
    simMat <- NULL
  }
  
  output <- list(assoNew = assoNew,
                 power = power,
                 simMat = simMat,
                 assoBoot = assoBoot)
  
  return(output)
}


# ===== End R/dot-sparsify.R =====

# ===== Begin R/dot-zeroTreat.R =====

#' @keywords internal
.zeroTreat <- function(countMat, zeroMethod, zeroParam, 
                       needfrac, needint, verbose) {
  
  if (zeroMethod == "none") {
    countMat_repl <- countMat
    attributes(countMat_repl)$scale <- "counts"
    
  } else if (all(countMat != 0)) {
    message("Data contains no zeros.")
    countMat_repl <- countMat
    attributes(countMat_repl)$scale <- "counts"
    
  } else if (zeroMethod =="pseudo") {
    
    if (is.null(zeroParam$pseudocount)) {
      zeroParam$pseudocount <- 1
    }
    
    countMat_repl <- countMat + zeroParam$pseudocount
    
    if (verbose %in% 2:3) {
      message("Pseudo count of ", zeroParam$pseudocount, " added.")
    } 
    
    if (needint) {
      if (zeroParam$pseudocount != 1) {
        message("Counts coerced to integer mode (needed for normalization ", 
                "method). \nConsider using unit pseudo counts for zero ", 
                "treatment: \n'zeroMethod = pseudo', ", 
                "zeroPar = list(pseudocount = 1)")
      }
      countMat.tmp <- ceiling(countMat_repl)
      countMat_repl <- apply(countMat.tmp, 2, as.integer)
      rownames(countMat_repl) <- rownames(countMat.tmp)
      
      attributes(countMat_repl)$scale <- "integer"
      
    } else {
      attributes(countMat_repl)$scale <- "pseudo-counts"
    }
    
  } else if (zeroMethod =="pseudoZO") {
    
    if (is.null(zeroParam$pseudocount)) {
      zeroParam$pseudocount <- 1
    }
    
    countMat_repl <- countMat
    
    countMat_repl[countMat_repl == 0] <- zeroParam$pseudocount
    
    countMat_repl <- countMat + zeroParam$pseudocount
    
    if (verbose %in% 2:3) {
      message("Zero counts replaced by ", zeroParam$pseudocount)
    } 
    
    if (needint) {
      if (zeroParam$pseudocount != 1) {
        message("Counts coerced to integer mode (needed for normalization ", 
                "method). \nConsider using unit pseudo counts for zero ", 
                "treatment: \n'zeroMethod = pseudo', ", 
                "zeroPar = list(pseudocount = 1)")
      }
      countMat.tmp <- ceiling(countMat_repl)
      countMat_repl <- apply(countMat.tmp, 2, as.integer)
      rownames(countMat_repl) <- rownames(countMat.tmp)
      
      attributes(countMat_repl)$scale <- "integer"
      
    } else {
      attributes(countMat_repl)$scale <- "pseudo-counts"
    }
    
  } else {
    
    rsums <- Matrix::rowSums(countMat)
    
    if (needfrac || needint) {
      countMat <- t(apply(countMat, 1, function(x) x/sum(x)))
    }
    
    if (zeroMethod == "multRepl") {
      # each zero is replaced by the same small amount (epsilon)
      
      zeroParam$X <- countMat
      if (is.null(zeroParam$label)) zeroParam$label <- 0
      
      if (is.null(zeroParam$dl)) {
        zeroParam$dl <- rep(0.001, ncol(countMat))
      } else if (is.numeric(zeroParam$dl)) {
        zeroParam$dl <- rep(zeroParam$dl, ncol(countMat))
      }
      
      if (is.null(zeroParam$z.warning)) {
        zeroParam$z.warning <- 1
      }
      
      if (verbose %in% 2:3) message("Execute multRepl() ... ", appendLF = FALSE)
      
      countMat_repl <- as.matrix(do.call(zCompositions::multRepl, zeroParam))
      
      if (verbose %in% 2:3) message("Done.")
      
      
    } else if (zeroMethod == "alrEM") {
      
      if (is.null(zeroParam$label)) zeroParam$label <- 0
      
      if (is.null(zeroParam$dl)) {
        dl <- 0.001
        zeroParam$dl <- rep(dl, ncol(countMat))
      } else if (is.numeric(zeroParam$dl)) {
        dl <- zeroParam$dl
        zeroParam$dl <- rep(dl, ncol(countMat))
      } else if (is.vector(zeroParam)) {
        dl <- zeroParam$dl[1]
      }
      
      if (is.null(zeroParam$ini.cov)) zeroParam$ini.cov <- "multRepl"
      
      zeroParam$suppress.print <- ifelse(verbose == 3, FALSE, TRUE)
      
      # number of zeros in each row
      nzeros <- apply(countMat, 1, function(x) sum(x == 0))
      
      if (all(nzeros > 0)) {
        minzeropos <- which(nzeros == min(nzeros))
        
        # multiplicative zero replacement in row with minimum number of zeros
        # to minimize covariance distortion
        rowminz <- countMat[minzeropos, ]
        nz <- sum(rowminz == 0)
        rowminz <- (1 - nz * dl) * rowminz
        rowminz[rowminz == 0] <- dl
        
        zeroParam$X <- rbind(countMat, rowminz)
        
        if (verbose %in% 2:3) message("Execute lrEM() ... ", appendLF = FALSE)
        if (verbose == 3) message("")
        
        countMat_repl <- as.matrix(do.call(zCompositions::lrEM, zeroParam))
        countMat_repl <- countMat_repl[-nrow(countMat_repl), ]
        
        if (verbose %in% 2:3) message("Done.")
        
      } else {
        zeroParam$X <- countMat
        if (verbose %in% 2:3) message("Execute lrEM() ... ", appendLF = FALSE)
        if (verbose == 3) message("")
        countMat_repl <- as.matrix(do.call(zCompositions::lrEM, zeroParam))
        if (verbose %in% 2:3) message("Done.")
      }
      
    } else if (zeroMethod == "bayesMult") {
      zeroParam$output <- "prop"
      if (is.null(zeroParam$method)) zeroParam$method <- "GBM"
      
      if (zeroParam$method == "GBM") {
        # GBM does not work if the data set contains taxa with a positive number 
        # of read counts in only one sample
        nonzerocols <- apply(countMat, 2, function(x) sum(x > 0))
        
        if (any(nonzerocols <= 1)) {
          torm <- which(nonzerocols <= 1)
          zeroParam$X <- countMat[, -torm]
          warning('Taxa with only one positive observation removed
                  (needed for bayesian zero replacement method "GBM".')
          
        } else {
          zeroParam$X <- countMat
        }
        
      } else {
        zeroParam$X <- countMat
      }
      
      zeroParam$suppress.print <- ifelse(verbose == 3, FALSE, TRUE)
      
      if (verbose %in% 2:3) message("Execute cmultRepl() ... ", 
                                    appendLF = FALSE)
      if (verbose == 3) message("")
      
      countMat_repl <- 
        tryCatch(do.call(zCompositions::cmultRepl, zeroParam),
                 error=function(e) {
                   print(paste("Function for zero replacement caused an error:", 
                               e))
                 })
      
      if (verbose %in% 2:3) message("Done.")
      
      countMat_repl <- as.matrix(countMat_repl)
      
    } 
    
    if (needfrac) {
      attributes(countMat_repl)$scale <- "fractions"
      
    } else if (needint) {
      countMat.tmp <- ceiling(countMat_repl * rsums)
      countMat_repl <- apply(countMat.tmp, 2, as.integer)
      rownames(countMat_repl) <- rownames(countMat.tmp)
      
      attributes(countMat_repl)$scale <- "integer"
      
      message("Counts coerced to integer mode (for normalization method). ",
              "Consider using 'zeroMethod = pseudo'.")
      
    } else {
      attributes(countMat_repl)$scale <- "pseudo-counts"
    }
    
    dimnames(countMat_repl) <- dimnames(countMat)
    attributes(countMat_repl)$rowsums <- rsums
  }
  
  
  return(countMat_repl)
}




# ===== End R/dot-zeroTreat.R =====

# ===== Begin R/editLabels.R =====

#' @title Edit labels
#'
#' @description Function for editing node labels, i.e., shortening to a certain
#'   length and removing unwanted characters.\cr\cr
#'   The function is used by NetCoMi's plot functions 
#'   \code{\link{plot.microNetProps}} and \code{\link{plot.diffnet}}.
#'   
#' @details Consider a vector with three bacteria names: "Streptococcus1", 
#'   "Streptococcus2", and "Streptomyces".\cr\cr
#'   
#'   \code{shortenLabels = "simple"} with \code{labelLength = 6}
#'    leads to shortened labels: 
#'   "Strept", "Strept", and "Strept", which are not distinguishable. \cr\cr
#'   
#'   \code{shortenLabels = "intelligent"} with 
#'   \code{labelPattern = c(5, "'", 3)} leads to shortened labels:
#'   "Strep'coc", "Strep'coc", are "Strep'myc", where the first two are not 
#'   distinguishable.
#'   
#'   \code{shortenLabels = "intelligent"} with 
#'   \code{labelPattern = c(5, "'", 3, "'", 3)} leads to shortened labels:
#'   "Strep'coc'1", "Strep'coc'2", and "Strep'myc", from which the original
#'   labels can be inferred.\cr\cr
#'   
#'   The intelligent approach is as follows:\cr\cr 
#'   First, labels are shortened to the 
#'   defined length (argument \code{labelLength}). The \code{labelPattern} is 
#'   then applied to all duplicated labels. For each group of duplicates, 
#'   the third label part starts at the letter where two or more labels are 
#'   different for the first time. 
#'   The five-part pattern (if given) applies if a group of 
#'   duplicates consists of more than two labels and if the shortened labels are 
#'   not unique after applying the three-part pattern. Then, the fifth part 
#'   starts at the letter where all labels are different for the first time.
#'   \cr\cr  A message is printed if the returned labels are not unique.
#'
#' @param x character vector with node labels.
#' @param shortenLabels character indicating how to shorten the labels. 
#'   Available options are:
#'   \describe{
#'   \item{\code{"intelligent"}}{Elements of \code{charToRm} are removed,
#'   labels are shortened to length \code{labelLength}, and duplicates are
#'   removed using \code{labelPattern}.}
#'   \item{\code{"simple"}}{Elements of \code{charToRm} are  removed and labels
#'   are shortened to length \code{labelLength}.}
#'   \item{\code{"none"}}{Labels are not shortened.} }
#' @param labelLength integer defining the length to which labels shall
#'   be shortened if \code{shortenLabels} is used. Defaults to 6.
#' @param labelPattern vector of three or five elements, which is used if 
#'   argument \code{shortenLabels} is set to \code{"intelligent"}. 
#'   If cutting a label to length \code{labelLength} leads to duplicates, 
#'   the label is shortened according to \code{labelPattern}, 
#'   where the first entry gives the length of the first part, 
#'   the second entry is used a separator, and the third entry
#'   is the length of the third part. If \code{labelPattern} has five elements 
#'   and the shortened labels are still not unique, 
#'   the fourth element serves as further separator, and the fifth element gives
#'   the length of the last label part. Defaults to c(4, "'", 3, "'", 3). 
#'   See details for an example.
#' @param addBrack logical indicating whether to add a closing square bracket. 
#'   If \code{TRUE}, a "]" is added if the first part contains a "[".
#' @param charToRm character vector giving one or more patterns to remove from 
#'   the labels.
#' @param verbose logical. If \code{TRUE}, the function is allowed to return 
#'   messages.
#'
#' @return Character vector with edited labels.
#'
#' @examples
#' labels <- c("Salmonella", 
#'             "Clostridium", "Clostridiales(O)", 
#'             "Ruminococcus", "Ruminococcaceae(F)", 
#'             "Enterobacteriaceae", "Enterococcaceae",
#'             "[Bacillus] alkalinitrilicus",
#'             "[Bacillus] alkalisediminis",
#'             "[Bacillus] oceani")
#' 
#' # Use the "simple" method to shorten labels
#' editLabels(labels, shortenLabels = "simple", labelLength = 6)
#' # -> Original labels cannot be inferred from shortened labels
#' 
#' # Use the "intelligent" method to shorten labels with three-part pattern
#' editLabels(labels, shortenLabels = "intelligent", labelLength = 6,
#'            labelPattern = c(6, "'", 4))
#' # -> [Bacillus] alkalinitrilicus and [Bacillus] alkalisediminis not 
#' #    distinguishable
#' 
#' # Use the "intelligent" method to shorten labels with five-part pattern
#' editLabels(labels, shortenLabels = "intelligent", labelLength = 6,
#'            labelPattern = c(6, "'", 3, "'", 3))
#' 
#' # Same as before but no brackets are added
#' editLabels(labels, shortenLabels = "intelligent", labelLength = 6, 
#'            addBrack = FALSE, labelPattern = c(6, "'", 3, "'", 3))
#' 
#' # Remove character pattern(s) (can also be a vector with multiple patterns)
#' labels <- c("g__Faecalibacterium", "g__Clostridium", "g__Eubacterium", 
#'             "g__Bifidobacterium", "g__Bacteroides")
#'             
#' editLabels(labels, charToRm = "g__")
#' 
#' @export

editLabels <- function(x, 
                       shortenLabels = c("intelligent", "simple", "none"),
                       labelLength = 6, 
                       labelPattern = NULL,
                       addBrack = TRUE,
                       charToRm = NULL,
                       verbose = TRUE) {
  labels <- x
  
  shortenLabels <- match.arg(shortenLabels)
  
  stopifnot(is.numeric(labelLength) & labelLength >= 0)
  
  stopifnot(is.logical(addBrack))
  
  stopifnot(is.logical(verbose))
  
  # Define label pattern
  if (is.null(labelPattern)) {
    labelPattern <- c(4, "'", 3, "'", 3)
  } else {
    stopifnot(length(labelPattern) %in% c(3, 5))
  }
  
  # Intelligent approach
  if (shortenLabels == "intelligent") {
    
    for (char in charToRm) {
      labels <- gsub(char, "", labels)
    }
    
    labels[labels == ""] <- "-"
    shortlabels <- substring(labels, 1,labelLength)
    
    dupli <- which(duplicated(shortlabels))
    
    # find duplicates in variable names
    while(length(dupli) > 0) {
      lpat <- length(labelPattern)
      
      ind <- which(shortlabels == shortlabels[dupli[1]])
      dupnames <- strsplit(labels[ind], "")
      
      # Turn two consecutive numbers into double-digit numbers
      for (i in seq_along(dupnames)) {
        dupnames[[i]] <- .sing2doubDigit(dupnames[[i]])
      }
      
      # Make length of duplicate names equal
      lvec <- unlist(lapply(dupnames, length))
      l <- max(lvec)
      if (min(lvec) != max(lvec)) {
        for (i in 1:length(dupnames)) {
          if (lvec[i] < l) {
            dupnames[[i]] <- c(dupnames[[i]], rep(" ", l-lvec[i]))
          }
        }
      }
      
      pos <- .firstUnequalElement(dupnames)
      first_unequal <- pos$first_unequal
      all_unequal <- pos$all_unequal
      if (first_unequal == all_unequal) lpat <- 3
      
      cut1 <- as.numeric(labelPattern[1])
      cut2 <- as.numeric(labelPattern[3])
      cut2 <- min(cut2, l - first_unequal + 1)
      
      if (lpat == 5) {
        cut3 <- as.numeric(labelPattern[5])
        cut3 <- min(cut3, l - all_unequal + 1)
      } else {
        cut3 <- 0
      }
      
      
      if (first_unequal > length(dupnames[[1]])) {
        shortlabels[ind] <- substring(labels[ind], 1, cut1)
        
      } else {
        for (k in 1:length(dupnames)) {
          str1 <- paste(dupnames[[k]][1:min(cut1, (first_unequal-1))], collapse = "")
          str2 <- labelPattern[2]
          str3 <- paste(dupnames[[k]][first_unequal:(first_unequal+cut2-1)], 
                        collapse = "")
          
          if (lpat == 5) {
            str4 <- labelPattern[4]
            str5 <- paste(dupnames[[k]][all_unequal:(all_unequal+cut3-1)], 
                          collapse = "")
          }
          
          if (addBrack) {
            # Add "]" if str1 contains "["
            if (grepl("\\[", str1)) {
              if (grep("\\]", dupnames[[k]]) < first_unequal) {
                str1 <- paste0(str1, "]")
              }
            }
          }
          
          # Ignore str3 if empty
          str3spl <- strsplit(str3, "")[[1]]
          
          if (all(grepl(" ", str3spl))) {
            shortlabels[ind[k]] <- str1
            
          } else {
            if (lpat == 5) {
              
              # Ignore str5 if empty
              str5spl <- strsplit(str5, "")[[1]]
              
              if (!all(grepl(" ", str5spl))) {
                shortlabels[ind[k]] <- paste0(str1, str2, str3, str4, str5)
              } else {
                shortlabels[ind[k]] <- paste0(str1, str2, str3)
              }
              
            } else {
              shortlabels[ind[k]] <- paste0(str1, str2, str3)
            }
          }
          
        }
      }
      
      dupli <- dupli[!dupli %in% ind]
    }
    
    if (any(duplicated(shortlabels)) & verbose) {
      message("Shortened labels could not be made unique.")
    }
    
    labels <- shortlabels
    
    # Simple approach
  } else if (shortenLabels == "simple") {
    
    for (char in charToRm) {
      labels <- gsub(char, "", labels)
    }
    
    labels[labels == ""] <- "-"
    labels <- substr(labels, 1, labelLength)
    
    # Only unwanted characters removed, no shortening
  } else if (!is.null(charToRm)) {
    
    for (char in charToRm) {
      labels <- gsub(char, "", labels)
    }
    
  }
  
  return(labels)
}



# ===== End R/editLabels.R =====

# ===== Begin R/gcoda.R =====

#' @title gCoda: conditional dependence network inference for compositional data
#'
#' @description A parallelized implementation of the gCoda approach 
#'   \cite{(Fang et al., 2017)}, published on GitHub \cite{(Fang, 2016)}.
#'
#' @param x numeric matrix (\emph{n}x\emph{p}) with samples in rows and OTUs/taxa in
#'   columns.
#' @param counts logical indicating whether x constains counts or fractions.
#'   Defaults to \code{FALSE} meaning that x contains fractions so that rows
#'   sum up to 1.
#' @param pseudo numeric value giving a pseudo count, which is added to all
#'   counts if \code{counts = TRUE}. Default is 0.5.
#' @param lambda.min.ratio numeric value specifying lambda(max) / lambda(min).
#'   Defaults to 1e-4.
#' @param nlambda numberic value (integer) giving the of tuning parameters.
#'   Defaults to 15.
#' @param ebic.gamma numeric value specifying the gamma value of EBIC.
#'   Defaults to 0.5.
#' @param cores integer indicating the number of CPU cores used for computation. 
#'   Defaults to 1L. For \code{cores} > 1L, \code{\link[foreach]{foreach}} is 
#'   used for parallel execution.
#' @param verbose logical indicating whether a progress indicator is shown 
#' (\code{TRUE} by default). 
#'
#' @return A list containing the following elements:
#' \tabular{ll}{
#'   \code{lambda}\tab lambda sequence for compuation of EBIC score\cr
#'   \code{nloglik}\tab negative log likelihood for lambda sequence\cr
#'   \code{df}\tab number of edges for lambda sequence\cr
#'   \code{path}\tab sparse pattern for lambda sequence\cr
#'   \code{icov}\tab inverse covariance matrix for lambda sequence\cr
#'   \code{ebic.score}\tab EBIC score for lambda sequence\cr
#'   \code{refit}\tab sparse pattern with best EBIC score\cr
#'   \code{opt.icov}\tab inverse covariance matrix with best EBIC score\cr
#'   \code{opt.lambda}\tab lambda with best EBIC score}
#'
#' @author
#'   Fang Huaying, Peking University (R-Code and documentation)\cr
#'   Stefanie Peschel (Parts of the documentation; Parallelization)
#' @references
#'   Fang H (2016). “gCoda: conditional dependence network inference for 
#'   compositional data.” https://github.com/huayingfang/gCoda.\cr\cr
#'   Fang H, Huang C, Zhao H, Deng M (2017). “gCoda: Conditional Dependence 
#'   Network Inference for Compositional Data.” 
#'   \emph{Journal of Computational Biology}, 24(7), 699–708.
#'
#' @export

gcoda <- function(x, counts = F, pseudo = 0.5, lambda.min.ratio = 1e-4,
                  nlambda = 15, ebic.gamma = 0.5, cores = 1L, verbose = TRUE) {
  
  # Counts or fractions?
  if (counts) {
    x <- x + pseudo
    x <- x / Matrix::rowSums(x)
  }
  n <- nrow(x)
  p <- ncol(x)
  # Log transformation for compositional data
  S <- var(log(x) - Matrix::rowMeans(log(x)))
  # Generate lambda via lambda.min.ratio and nlambda
  lambda.max <- max(max(S - diag(p)), -min(S - diag(p)))
  lambda.min <- lambda.min.ratio * lambda.max
  lambda <- exp(seq(log(lambda.max), log(lambda.min), length = nlambda))
  
  # Compute solution paths for gcoda
  icov <- diag(p)
  if (cores > 1) {
    cl <- parallel::makeCluster(cores)
    #snow::clusterExport(cl, c("S", "icov", "lambda"), envir = environment())
    doSNOW::registerDoSNOW(cl)
    '%do_or_dopar%' <- get('%dopar%')
    if (verbose) message("Start parallel foreach loop ...")
  } else {
    '%do_or_dopar%' <- get('%do%')
  }
  
  if (verbose) {
    pb <- utils::txtProgressBar(0,nlambda,style=3)
    progress <- function(n) {
      setTxtProgressBar(pb,n)
    }
    
    opts <- list(progress=progress)
  } else {
    opts <- list()
  }
  
  fit.tmp <- foreach(i = 1:nlambda, .export = c("gcoda_sub", "obj_gcoda"), 
                     .noexport = "x", .options.snow = opts) %do_or_dopar% {
                       
                       if (verbose) progress(i)
                       
                       
                       outlist <- list()
                       
                       out.gcoda <- gcoda_sub(A = S, iSig = icov, 
                                              lambda = lambda[i])
                       icov <- out.gcoda$iSig
                       
                       outlist[["nloglik"]] <- out.gcoda$nloglik
                       outlist[["icov"]] <- icov
                       outlist[["path"]] <- 0 + (abs(icov) > 1e-6)
                       diag(outlist[["path"]]) <- 0
                       outlist[["df"]] <- sum(outlist[["path"]]) / 2
                       
                       outlist
                     }
  
  if (verbose) close(pb)
  
  if (verbose & cores > 1) {
    message("Stopping socket cluster ... ", appendLF = FALSE)
  }
  
  if (cores > 1) parallel::stopCluster(cl)
  
  if (verbose & cores > 1) {
    message("Done.")
  }
  
  
  # Store fit result for gcoda via a series of lambda
  fit <- list()
  fit$lambda <- lambda
  fit$nloglik <- rep(0, nlambda)
  fit$df <- rep(0, nlambda)
  fit$path <- list()
  fit$icov <- list()
  
  for (i in 1:nlambda) {
    fit$nloglik[i] <- fit.tmp[[i]]$nloglik
    fit$df[i] <- fit.tmp[[i]]$df
    fit$path[[i]] <- fit.tmp[[i]]$path
    fit$icov[[i]] <- fit.tmp[[i]]$icov
  }
  
  #####################################
  # Continue if edge density is too small
  imax <- nlambda + 15
  emin <- p * (p - 1) / 2 * 0.618
  
  if (fit$df[i] <= emin && i <= imax && lambda[i] > 1e-6 && verbose) {
    message("\nEdge density too small. Continuing ...")
  }
  
  while(fit$df[i] <= emin && i <= imax && lambda[i] > 1e-6) {
    if (verbose) message("nlambda = ", i, " ... Going on ...\r",appendLF=FALSE)
    lambda <- c(lambda, lambda[i]/2)
    i <- i + 1
    fit$lambda[i] <- lambda[i]
    out.gcoda <- gcoda_sub(A = S, iSig = icov, lambda = lambda[i])
    icov <- out.gcoda$iSig
    fit$nloglik[i] <- out.gcoda$nloglik
    fit$icov[[i]] <- icov
    fit$path[[i]] <- 0 + (abs(icov) > 1e-6)
    diag(fit$path[[i]]) <- 0
    fit$df[i] <- sum(fit$path[[i]]) / 2
  }
  
  if (verbose) message("")
  # Compute EBIC score for lambda selection
  fit$ebic.score <- n * fit$nloglik + log(n) * fit$df +
    4 * ebic.gamma * log(p) * fit$df
  fit$opt.index <- which.min(fit$ebic.score)
  fit$refit <- fit$path[[fit$opt.index]]
  fit$opt.icov <- fit$icov[[fit$opt.index]]
  fit$opt.lambda <- fit$lambda[fit$opt.index]
  return(fit)
}


#-------------------------------------------------------------------------------
# Optimization for gcoda with given lambda
gcoda_sub <- function(A, iSig = NULL, lambda = 0.1, tol_err = 1e-4,
                      k_max = 100) {
  p <- ncol(A)
  if (is.null(iSig)) {
    iSig <- diag(p)
  }
  
  err <- 1
  k <- 0
  fval_cur <- Inf
  
  while(err > tol_err && k < k_max) {
    iSig_O <- Matrix::rowSums(iSig)
    iS_iSig <- 1 / sum(iSig_O)
    iSig_O2 <- iSig_O * iS_iSig
    A_iSig_O2 <- Matrix::rowSums(A * rep(iSig_O2, each = p))
    A2 <- A - A_iSig_O2 - rep(A_iSig_O2, each = p) +
      sum(iSig_O2 * A_iSig_O2) + iS_iSig
    iSig2 <- huge::huge(x = A2, lambda = lambda, method = "glasso", 
                        verbose = FALSE)$icov[[1]]
    
    fval_new <- obj_gcoda(iSig = iSig2, A = A, lambda = lambda)
    xerr <- max(abs(iSig2 - iSig) / (abs(iSig2) + 1))
    err <- min(xerr, abs(fval_cur - fval_new)/(abs(fval_new) + 1))
    
    k <- k + 1
    iSig <- iSig2
    fval_cur <- fval_new
  }
  nloglik <- fval_cur - lambda * sum(abs(iSig))
  
  if (k >= k_max) {
    cat("WARNING of gcoda_sub:\n", "\tMaximum Iteration:", k_max,
        "&& Relative error:", err, "!\n")
  }
  
  return(list(iSig = iSig, nloglik = nloglik))
}
#----------------------------------------
# Objective function value of gcoda (negative log likelihood + penalty)
obj_gcoda <- function(iSig, A, lambda) {
  p <- ncol(A)
  iSig_O <- Matrix::rowSums(iSig)
  S_iSig <- sum(iSig_O)
  nloglik <- - log(det(iSig)) + sum(iSig * A) + log(S_iSig) -
    sum(iSig_O * Matrix::rowSums(A * rep(iSig_O, each = p))) / S_iSig
  pen <- lambda * sum(abs(iSig))
  return(nloglik + pen)
}

#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------

# ===== End R/gcoda.R =====

# ===== Begin R/helpers.R =====

#' @keywords internal
.firstUnequalElement <- function(x) {
  m <- matrix(unlist(x), nrow = length(x), byrow = TRUE)
  
  duplsum <- apply(m, 2, function(v) {
    sum(duplicated(v) | duplicated(v, fromLast = TRUE))
  })
  
  first_unequal <- which(duplsum < nrow(m))[1]
  
  all_unequal <- which(duplsum == 0)[1]
  
  return(list(first_unequal = first_unequal, all_unequal = all_unequal))
}


#-------------------------------------------------------------------------------
#' @keywords internal
# Turn two consecutive numbers in a vector into one element with 
# double-digit number. Used in editLabels().
.sing2doubDigit <- function(string) {
  
  trues <- suppressWarnings({!is.na(as.numeric(string))})
  
  ptrues <- which(trues)
  
  torm <- NULL
  
  if (sum(trues) > 1) {
    for (i in 1:(length(ptrues) - 1)) {
      if ((ptrues[i] + 1) == ptrues[i + 1]) {
        string[ptrues[i]] <- paste0(string[ptrues[i]], string[ptrues[i + 1]])
        torm <- c(torm, ptrues[i + 1])
      }
    }
    
    string <- string[-torm]
  }

  return(string)
}

#-------------------------------------------------------------------------------
#' @keywords internal
.sigTestRand <- function(randInd, nPermRand, clust1, clust2) {
  randPerm <- numeric(nPermRand)
  
  for (i in 1:nPermRand) {
    clust1.tmp <- gtools::permute(clust1)
    clust2.tmp <- gtools::permute(clust2)
    randPerm[i] <- WGCNA::randIndex(table(clust1.tmp, clust2.tmp), 
                                    adjust = TRUE)
  }
  
  randMean <- mean(randPerm)
  randSD <- sd(randPerm)
  
  normRandPerm <- (randPerm - randMean) / randSD
  normRand <- (randInd[1] - randMean) / randSD
  
  pval <-  (sum(normRandPerm >= abs(normRand)) + 
              sum(normRandPerm <= -abs(normRand))) / nPermRand
  
  return(pval)
}


#-------------------------------------------------------------------------------
#' @keywords internal
# R code from match.arg()
# Used in functions for argument checking
.getMatchArgTxt <- function(arg, choices) {
  sprintf(
    ngettext(
      length(chs <- unique(choices[nzchar(choices)])),
      paste0("\"", arg, "\" should be %s."),
      paste0("\"", arg, "\" should be one of: %s.")
    ),
    paste(dQuote(chs), collapse = ", ")
  )
}

#-------------------------------------------------------------------------------
#' @keywords internal
# Check condition and add error to 'errs' if not fulfilled 
.checkArg <- function(cond, msg, errs) {
  if (!cond) {
    errs$nerr <- errs$nerr + 1
    errs$msg <- c(errs$msg, msg)
  }
  return(errs)
}

#-------------------------------------------------------------------------------
#' @keywords internal
# Compute empirical permutation p-value.
# Used in netCompare()
.calcPermPval <- function(tstat, tstatPerm, nPerm, exact) {
  if (exact) {
    sum(tstatPerm >= tstat) / nPerm
  } else {
    (sum(tstatPerm >= tstat) + 1) / (nPerm + 1)
  }
  
}

#-------------------------------------------------------------------------------
#' @keywords internal
# Function for creating significance codes
# Used in summary.microNetComp
.getSigCode <- function(x, code = c("***", "**", "*", ".", " "), 
                        addSpace = TRUE) {
  
  nc <- max(nchar(code))
  
  if (x > 0.1) {
    out <- code[5]
    
  } else {
    if (x <= 0.001) {
      out <- code[1]
    } else if (x <= 0.01) {
      out <- code[2]
    } else if (x <= 0.05) {
      out <- code[3]
    } else if (x <= 0.1) {
      out <- code[4]
    } 
    
    if (addSpace) {
      while(nchar(out) < nc) {
        out <- paste0(out, " ")
      }
    }
  }
  
  return(out)
}

#-------------------------------------------------------------------------------
#' @keywords internal
# Make permutation group matrix unique and remove original group vector
# Used in .getPermGroupMat
.cleanPermMat <- function(perm_group_mat, groupvec, exact = FALSE) {
  perm_group_mat <- unique.matrix(perm_group_mat)
  
  if (!exact) {
    # Remove original group vector from permutations (if existent)
    origInPerm <- sapply(1:nrow(perm_group_mat),
                         function(i) {
                           identical(perm_group_mat[i, ], groupvec)
                         })
    
    if (any(origInPerm)) {
      perm_group_mat <- perm_group_mat[!origInPerm, ]
    }
  }
  
  return(perm_group_mat)
}


#-------------------------------------------------------------------------------
#' @keywords internal
# Get the maximum number of permutations for matched set designs
# Used in .getPermGroupMat
.getMaxCombMatch <- function(matchDesign, n) {
  # size of matching sets
  set_size <- sum(matchDesign)
  
  # number of sets
  n_sets <- n / set_size
  
  # possible combinations within each set
  possib <- factorial(matchDesign[1] + matchDesign[2]) / 
    (factorial(matchDesign[1]) * factorial(matchDesign[2]))
  
  # maximum number of permutations
  maxcomb <- possib^n_sets
  
  return(maxcomb)
}


#-------------------------------------------------------------------------------
#' @keywords internal
#' @importFrom rlang as_function
# Based on a function provided by Antoine Fabri (alias moodymudskipper):
# https://stackoverflow.com/a/55182432/697473
# Example:
# sqrt(-1)
# .suppress_warnings(sqrt(-1), startsWith, "N")
# .suppress_warnings(sqrt(-1), startsWith, prefix = "N")

.suppress_warnings <- function(.expr, .f, ...) {
  eval.parent(
    substitute(
      withCallingHandlers( .expr, warning = function (w) {
        cm   <- conditionMessage(w)
        
        cond <- if(is.character(.f)) {
          grepl(.f, cm)
        } else {
          rlang::as_function(.f)(cm, ...)
        }
        
        if (cond) invokeRestart("muffleWarning")   
      })
    )
  )
}




#-------------------------------------------------------------------------------
#' @keywords internal
#' @importFrom graphics rect
# Add rectangles to a GCM heatmap with all orbs
# Used in netAnalyze()
.addOrbRect <- function() {
  graphics::rect(xleft   = c( 0.5,  1.5, 4.5,  7.5),
                 ybottom = c(11.5,  7.5, 4.5,  0.5),
                 xright  = c( 1.5,  4.5, 7.5, 11.5),
                 ytop    = c(10.5, 10.5, 7.5,  4.5),
                 lwd = 2, xpd = NA)
}

# ===== End R/helpers.R =====

# ===== Begin R/installNetCoMiPacks.R =====

#' @title Install all packages used within NetCoMi
#'
#' @description This function installs the R packages used in NetCoMi not listed
#'   as dependencies or imports in NetCoMi's description file. These are 
#'   optional packages only needed in certain network construction settings.\cr
#'   
#'   \code{BiocManager::\link[BiocManager]{install}} is used for installation 
#'   since it installs or updates Bioconductor as well as CRAN packages.\cr
#'   
#'   Installed CRAN packages:
#'   \itemize{
#'   \item cccd
#'   \item LaplacesDemon
#'   \item propr
#'   \item zCompositions
#'   }
#'   
#'   Installed Bioconductor packages:
#'   \itemize{
#'   \item ccrepe
#'   \item DESeq2
#'   \item discordant
#'   \item limma
#'   \item metagenomeSeq
#'   }
#'   
#'   If not installed via this function, the packages are installed by the 
#'   respective NetCoMi functions when needed.
#'
#' @param onlyMissing logical. If \code{TRUE} (default), 
#'   \code{\link[utils]{installed.packages}} is used to read out the packages
#'   installed in the given library and only missing packages are installed. If
#'   \code{FALSE}, all packages are installed or updated (if already installed).
#' @param lib character vector giving the library directories where to install 
#'   missing packages. If \code{NULL}, the first element of 
#'   \code{\link{.libPaths}} is used.
#' @param ... Additional arguments used by \code{\link[BiocManager]{install}} or
#'   \code{\link[utils]{install.packages}}.
#' 
#' @export

installNetCoMiPacks <- function(onlyMissing = TRUE, lib = NULL, ...) {
  
  stopifnot(is.logical(onlyMissing))
  
  if (is.null(lib)) lib <- .libPaths()[1]
  
  needpack <- c("cccd", "ccrepe", "DESeq2", "discordant", "LaplacesDemon", 
                "limma", "metagenomeSeq", "propr", "zCompositions")
  
  if (onlyMissing) {
    instpack <- needpack[!needpack %in% utils::installed.packages()[,"Package"]]
  } else {
    instpack <- needpack
  }
  
  if (length(instpack) != 0) {
    
    if ("propr" %in% instpack) {
      if (!requireNamespace("devtools", quietly = TRUE)) {
        install.packages("devtools")
      }
      message("Installing package 'propr' from GitHub...")
      devtools::install_github("tpq/propr")
      instpack <- setdiff(instpack, "propr")
    }
    
    if (length(instpack) > 1) {
      message("Installing packages using BiocManager: ", 
              paste0(instpack[1:(length(instpack)-1)], ", "), 
              instpack[length(instpack)])
    } else {
      message("Installing package using BiocManager: ", instpack)
    }
    
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      utils::install.packages("BiocManager")
    }
    
    BiocManager::install(pkgs = instpack, lib = lib, ...)  
    
    message("Done.")
    message("Check whether installed package(s) can be loaded ...")
    
    for (pack in instpack) {
      requireNamespace(pack)
    }
    
    message("Done.")
    
  } else {
    message("All packages already installed.")
  }
  
}
# ===== End R/installNetCoMiPacks.R =====

# ===== Begin R/multAdjust.R =====

#' Multiple testing adjustment
#'
#' The functions adjusts a vector of p-values for multiple testing
#'
#' @param pvals numeric vector with p-values
#' @param adjust character specifying the method used for adjustment.
#'   Can be \code{"lfdr"}, \code{"adaptBH"}, or one of the methods provided by
#'   \code{\link[stats]{p.adjust}}.
#' @param trueNullMethod character indicating the method used for estimating the
#'   proportion of true null hypotheses from a vector of p-values. Used for the
#'   adaptive Benjamini-Hochberg method for multiple testing adjustment (chosen
#'   by \code{adjust = "adaptBH"}). Accepts the provided options of the
#'   \code{method} argument of \code{\link[limma]{propTrueNull}}:
#'   \code{"convest"}(default), \code{"lfdr"}, \code{"mean"}, and \code{"hist"}.
#'   Can alternatively be \code{"farco"} for
#'   the "iterative plug-in method" proposed by \cite{Farcomeni (2007)}.
#' @param pTrueNull proportion of true null hypothesis used for the adaptBH 
#'   method. If \code{NULL}, the proportion is computed using the method 
#'   defined via \code{trueNullMethod}.
#' @param verbose if \code{TRUE}, progress messages are returned.
#'
#' @references
#'   Farcomeni A (2007). “Some results on the control of the false discovery 
#'   rate under dependence.” \emph{Scandinavian Journal of Statistics}, 
#'   34(2), 275–297.
#'
#' @importFrom fdrtool fdrtool
#' @importFrom stats p.adjust
#' @export

multAdjust <- function(pvals, 
                       adjust = "adaptBH", 
                       trueNullMethod = "convest", 
                       pTrueNull = NULL, 
                       verbose = FALSE) {
  
  # Check input arguments
  
  if (!is.numeric(pvals)) {
    stop('Argument "pvals" must be a numeric vector.')
  }
  
  adjust <- match.arg(adjust, c(p.adjust.methods, "lfdr", "adaptBH"))
  
  trueNullMethod <- match.arg(trueNullMethod, c("farco", "lfdr", "mean",
                                                "hist", "convest"))
  
  if (!is.logical(verbose)) {
    stop('Argument "verbose" must be logical.')
  }
  
  #-----------------------------------------------------------------------------
  
  if (adjust == "lfdr") {
    
    if (verbose) {
      message("")
      message("Execute fdrtool() ...")
    }
    
    pAdjust <- fdrtool::fdrtool(pvals, statistic = "pvalue", plot = FALSE,
                                verbose = verbose)$lfdr
    names(pAdjust) <- names(pvals)
    
  } else if (adjust == "adaptBH") {
    
    m <- length(pvals)
    ind <- m:1
    o <- order(pvals, decreasing = TRUE)
    ro <- order(o)
    
    if (is.null(pTrueNull)) {
      if (trueNullMethod == "farco") {
        R <- 0
        iter <- TRUE
        
        while(iter) {
          pTrueNull <- 1- (R/m)  # proportion of true null hypotheses
          pAdjust <- pmin(1, cummin(m * pTrueNull / ind * pvals[o]))[ro]
          R_new <- length(which(pAdjust < 0.05))
          iter <- R_new != R  # stop iteration if R_new==R
          R <- R_new
        }
        
        if (verbose) {
          message("\n Proportion of true null hypotheses: ", round(pTrueNull, 2))
        }
        
      } else {
        # trueNullMethod must be one of "lfdr", "mean", "hist", or "convest"
        pTrueNull <- limma::propTrueNull(pvals, method = trueNullMethod)
        if (verbose) {
          message("\n Proportion of true null hypotheses: ", round(pTrueNull, 2))
        }
      }
    }

    pAdjust <- pmin(1, cummin(m * pTrueNull / ind * pvals[o]))[ro]
    
    names(pAdjust) <- names(pvals)
    
  } else {
    pAdjust <- stats::p.adjust(pvals, adjust)
  }
  
  return(pAdjust)
}

# ===== End R/multAdjust.R =====

# ===== Begin R/netAnalyze.R =====

#' @title Microbiome Network Analysis
#'
#' @description Determine network properties for objects of class
#'   \code{microNet}.
#'   
#' @usage netAnalyze(net,
#'            # Centrality related:
#'            centrLCC = TRUE,
#'            weightDeg = FALSE,
#'            normDeg = TRUE,
#'            normBetw = TRUE,
#'            normClose = TRUE,
#'            normEigen = deprecated(),
#'            
#'            # Cluster related:
#'            clustMethod = NULL,
#'            clustPar = NULL,
#'            clustPar2 = NULL,
#'            weightClustCoef = TRUE,
#'            
#'            # Hub related:
#'            hubPar = "eigenvector",
#'            hubQuant = 0.95,
#'            lnormFit = FALSE,
#'            
#'            # Graphlet related:
#'            graphlet = TRUE,
#'            orbits = c(0, 2, 5, 7, 8, 10, 11, 6, 9, 4, 1),
#'            gcmHeat = TRUE,
#'            gcmHeatLCC = TRUE,
#'            
#'            # Further arguments:
#'            avDissIgnoreInf = FALSE,
#'            sPathAlgo = "dijkstra",
#'            sPathNorm = TRUE,
#'            normNatConnect = TRUE,
#'            connectivity = TRUE,
#'            verbose = 1
#'            )
#'   
#' @details 
#' \strong{Definitions:}\cr
#'   \describe{
#'   \item{(Connected) Component}{Subnetwork where any two nodes are connected 
#'   by a path.}
#'   \item{Number of components}{Number of connected components. Since a single 
#'   node is connected to itself by the trivial path, each single node is a 
#'   component.}
#'   \item{Largest connected component (LCC)}{The connected component with 
#'   highest number of nodes.}
#'   \item{Shortest paths}{Computed using \code{\link[igraph]{distances}}. The 
#'   algorithm is defined via \code{sPathAlgo}. Normalized shortest paths (if 
#'   \code{sPathNorm} is \code{TRUE}) are calculated by dividing the shortest 
#'   paths by the average dissimilarity (see below).}
#'   }
#'   \strong{Global network properties:}\cr
#'   \describe{
#'   \item{Relative LCC size}{= (# nodes in the LCC) / (# nodes in the complete 
#'   network)}
#'   \item{Clustering Coefficient}{The weighted (global) clustering coefficient 
#'   is the arithmetic mean of the local clustering coefficient defined by 
#'   Barrat et al. (computed by \code{\link[igraph]{transitivity}} with 
#'   type = "barrat"), where NAs are ignored. \cr 
#'   The unweighted (global) clustering coefficient is computed using 
#'   \code{\link[igraph]{transitivity}} with type = "global".}
#'   \item{Modularity}{The modularity score for the determined clustering is 
#'   computed using \code{\link[igraph]{modularity.igraph}}.}
#'   \item{Positive edge percentage}{Percentage of edges with positive estimated
#'   association of the total number of edges.}
#'   \item{Edge density}{Computed using \code{\link[igraph]{edge_density}}.}
#'   \item{Natural connectivity}{Computed using 
#'   \code{\link[pulsar]{natural.connectivity}}. The "norm" parameter is 
#'   defined by \code{normNatConnect}.}
#'   \item{Vertex / Edge connectivity}{Computed using 
#'   \code{\link[igraph]{vertex_connectivity}} and 
#'   \code{\link[igraph]{edge_connectivity}}. Both equal zero for a 
#'   disconnected network.}
#'   \item{Average dissimilarity}{Computed as the mean of dissimilarity values 
#'   (lower triangle of \code{dissMat}). By \code{avDissIgnoreInf} is specified 
#'   whether to ignore infinite dissimilarities. The average dissimilarity of an
#'   empty network is 1.}
#'   \item{Average path length}{Computed as the mean of shortest paths 
#'   (normalized or unnormalized). The av. path length of an empty network is 1.}
#'   }
#'   \strong{Clustering algorithms:}\cr
#'   \describe{
#'   \item{Hierarchical clustering}{Based on dissimilarity values. Computed 
#'   using \code{\link[stats]{hclust}} and \code{\link[stats]{cutree}}.}
#'   \item{cluster_optimal}{Modularity optimization. See 
#'   \code{\link[igraph]{cluster_optimal}}.}
#'   \item{cluster_fast_greedy}{Fast greedy modularity optimization. See 
#'   \code{\link[igraph]{cluster_fast_greedy}}.}
#'   \item{cluster_louvain}{Multilevel optimization of modularity. See 
#'   \code{\link[igraph]{cluster_louvain}}.}
#'   \item{cluster_edge_betweenness}{Based on edge betweenness. Dissimilarity
#'   values are used. See \code{\link[igraph]{cluster_edge_betweenness}}.}
#'   \item{cluster_leading_eigen}{Based on leading eigenvector of the community
#'   matrix. See \code{\link[igraph]{cluster_leading_eigen}}.}
#'   \item{cluster_spinglass}{Find communities via spin-glass model and 
#'   simulated annealing. See \code{\link[igraph]{cluster_spinglass}}.}
#'   \item{cluster_walktrap}{Find communities via short random walks. See
#'   \code{\link[igraph]{cluster_walktrap}}.}
#'   }
#'   \strong{Hubs:}\cr
#'   Hubs are nodes with highest centrality values for one or more
#'   centrality measures. The "highest values" regarding a centrality
#'   measure are defined as values lying above a certain quantile (defined by
#'   \code{hubQuant}) either of the empirical distribution of the centralities 
#'   (if \code{lnormFit = FALSE}) or of the fitted log-normal distribution 
#'   (if \code{lnormFit = TRUE}; \code{\link[MASS]{fitdistr}} is used for 
#'   fitting). The quantile is set using \code{hubQuant}.\cr
#'   If \code{clustPar} contains multiple measures, the centrality values of a 
#'   hub node must be above the given quantile for all measures at the same time.
#'   \cr\cr
#'   \strong{Centrality measures:}\cr
#'   Via \code{centrLCC} is decided whether centralities should be calculated 
#'   for the whole network or only for the largest connected component. In the 
#'   latter case (\code{centrLCC = FALSE}), nodes outside the LCC have a 
#'   centrality value of zero.
#'   \describe{
#'   \item{Degree}{The unweighted degree (normalized and unnormalized) is 
#'   computed using \code{\link[igraph]{degree}}, and the weighted degree 
#'   using \code{\link[igraph]{strength}}.}
#'   \item{Betweenness centrality}{The unnormalized and normalized betweenness 
#'   centrality is computed using \code{\link[igraph]{betweenness}}.}
#'   \item{Closeness centrality}{Unnormalized: closeness = sum(1/shortest paths)
#'   \cr Normalized: closeness_unnorm = closeness / (# nodes – 1)}
#'   \item{Eigenvector centrality}{If \code{centrLCC == FALSE} and the network 
#'   consists of more than one components: The eigenvector centrality (EVC) is 
#'   computed for each component separately (using 
#'   \code{\link[igraph]{eigen_centrality}}) and scaled according to component 
#'   size to overcome the fact that nodes in smaller components have a higher 
#'   EVC. If \code{normEigen == TRUE}, the EVC values are divided by the maximum 
#'   EVC value. EVC of single nodes is zero.\cr\cr
#'   Otherwise, the EVC is computed for the LCC using 
#'   \code{\link[igraph]{eigen_centrality}} (scale argument is set according to 
#'   \code{normEigen}).}
#'   }
#'   \strong{Graphlet-based properties:}\cr
#'   \describe{
#'   \item{Orbit counts}{Count of node orbits in graphlets with 2 to 4 nodes. 
#'   See Hocevar and Demsar (2016) for details. The \code{\link[orca]{count4}} 
#'   function from \code{orca} package is used for orbit counting.
#'   }
#'   \item{Graphlet Correlation Matrix (GCM)}{Matrix with Spearman's 
#'   correlations between the network's (non-redundant) node orbits 
#'   (Yaveroglu et al., 2014).}
#'   }
#'   By default, only the 11 non-redundant orbits are used. These are grouped 
#'   according to their role: orbit 0 represents the degree, orbits (2, 5, 7) 
#'   represent nodes within a chain, orbits (8, 10, 11) represent nodes in a 
#'   cycle, and orbits (6, 9, 4, 1) represent a terminal node.
#'
#' @param net object of class \code{microNet} (returned by 
#'   \code{\link{netConstruct}}).
#' @param centrLCC logical indicating whether to compute centralities only 
#'   for the largest connected component (LCC). If \code{TRUE} 
#'   (default), centrality values of disconnected components are zero. 
#' @param avDissIgnoreInf logical indicating whether to ignore infinities when 
#'   calculating the average dissimilarity. If \code{FALSE} (default), infinity 
#'   values are set to 1.
#' @param sPathAlgo character indicating the algorithm used for computing
#'   the shortest paths between all node pairs. \code{\link[igraph]{distances}} 
#'   (igraph) is used for shortest path calculation. 
#'   Possible values are: "unweighted", "dijkstra" (default), "bellman-ford", 
#'   "johnson", or "automatic" (the fastest suitable algorithm is used). The 
#'   shortest paths are needed for the average (shortest) path length and 
#'   closeness centrality.
#' @param sPathNorm logical. If \code{TRUE} (default), shortest paths are 
#'   normalized by average dissimilarity (only connected nodes are considered),  
#'   i.e., a path is interpreted as steps with average dissimilarity. 
#'   If \code{FALSE}, the shortest path is the minimum sum of dissimilarities 
#'   between two nodes.
#' @param normNatConnect logical. If \code{TRUE} (default), the normalized 
#'   natural connectivity is returned.
#' @param clustMethod character indicating the clustering algorithm. Possible
#'   values are \code{"hierarchical"} for a hierarchical algorithm based on
#'   dissimilarity values, or the clustering methods provided by the igraph
#'   package (see \code{\link[igraph]{communities}} for possible methods).
#'   Defaults to \code{"cluster_fast_greedy"} for association-based networks and
#'   to \code{"hierarchical"} for sample similarity networks.
#' @param clustPar list with parameters passed to the clustering functions.
#'   If hierarchical clustering is used, the parameters are passed to
#'   \code{\link[stats]{hclust}} and \code{\link[stats]{cutree}} (default is 
#'   \code{list(method = "average", k = 3)}.
#' @param clustPar2 same as \code{clustPar} but for the second network. 
#'   If \code{NULL} and \code{net} contains two networks,
#'   \code{clustPar} is used for the second network as well.
#' @param weightClustCoef logical indicating whether (global) clustering 
#'   coefficient should be weighted (\code{TRUE}, default) or unweighted 
#'   (\code{FALSE}).
#' @param hubPar character vector with one or more elements (centrality 
#'   measures) used for identifying hub nodes. Possible values are \code{degree},
#'   \code{betweenness}, \code{closeness}, and \code{eigenvector}. If multiple
#'   measures are given, hubs are nodes with highest centrality for all selected
#'   measures. See details.
#' @param hubQuant quantile used for determining hub nodes. Defaults to 0.95.
#' @param lnormFit hubs are nodes with a centrality value above the 95\%
#'   quantile of the fitted log-normal distribution (if \code{lnormFit = TRUE})
#'   or of the empirical distribution of centrality values 
#'   (\code{lnormFit = FALSE}; default).
#' @param weightDeg logical. If \code{TRUE}, the weighted degree is used (see
#'   \code{\link[igraph]{strength}}). Default is \code{FALSE}. 
#'   Is automatically set to \code{TRUE} for a fully connected (dense) network.
#' @param normDeg,normBetw,normClose,normEigen logical. If \code{TRUE} 
#'   (default for all measures), a normalized version of the respective 
#'   centrality values is returned.
#' @param connectivity logical. If \code{TRUE} (default), edge and vertex 
#'   connectivity are calculated. Might be disabled to reduce execution time.
#' @param graphlet logical. If \code{TRUE} (default), graphlet-based network 
#'   properties are computed: orbit counts as defined by \code{orbits} 
#'   and the corresponding Graphlet Correlation Matrix (\code{gcm}).
#' @param orbits numeric vector with integers from 0 to 14 defining the orbits 
#'   used for calculating the GCM. Minimum length is 2. 
#'   Defaults to c(0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11), 
#'   thus excluding redundant orbits such as the orbit o3.
#' @param gcmHeat logical indicating if a heatmap of the GCM(s) should be 
#'   plotted. Default is \code{TRUE}.
#' @param gcmHeatLCC logical. The GCM heatmap is plotted for the LCC if 
#'   \code{TRUE} (default) and for the whole network if \code{FALSE}. 
#' @param verbose integer indicating the level of verbosity. Possible values:
#'   \code{"0"}: no messages, \code{"1"}: only important messages,
#'   \code{"2"}(default): all progress messages are shown. Can also be logical.
#'
#' @return An object of class \code{microNetProps} containing the following
#'   elements: \tabular{ll}{
#'   \code{lccNames1, lccNames2}\tab Names of nodes in the largest connected 
#'   component(s).\cr
#'   \code{compSize1, compSize2}\tab Matrix/matrices with component sizes (1st 
#'   row: sizes; 2nd row: number of components with the respective size)\cr
#'   \code{clustering}\tab Determined clusters in the whole network (and 
#'   corresponding trees if hierarchical clustering is used)\cr
#'   \code{clusteringLCC}\tab Clusters (and optional trees) of the
#'   largest connected component.\cr
#'   \code{centralities}\tab Centrality values\cr
#'   \code{hubs}\tab Names of hub nodes\cr
#'   \code{globalProps}\tab Global network properties of the whole network.\cr
#'   \code{globalPropsLCC}\tab Global network properties of the largest 
#'   component.\cr
#'   \code{graphlet}\tab Graphlet-based properties (orbit counts and GCM).\cr
#'   \code{graphletLCC}\tab Graphlet-based properties of the largest connected 
#'   component.\cr
#'   \code{paramsProperties}\tab Given parameters used for network analysis\cr
#'   \code{paramsNetConstruct}\tab Parameters used for network construction 
#'   (inherited from \code{\link{netConstruct}}).\cr
#'   \code{input}\tab Input inherited from \code{\link{netConstruct}}.\cr
#'   \code{isempty}\tab Indicates whether network(s) is/are empty.
#'   }
#'
#' @example man-roxygen/examples/netAnalyze_ex.R
#'
#' @seealso \code{\link{netConstruct}} for network construction,
#'   \code{\link{netCompare}} for network comparison,
#'   \code{\link{diffnet}} for constructing differential networks,
#'   \code{\link{plot.microNetProps}} for the plot method, and
#'   \code{\link{summary.microNetProps}} for the summary method.
#'   
#' @references
#'   Hocevar T, Demsar J (2016). “Computation of graphlet orbits for nodes and 
#'   edges in sparse graphs.” \emph{Journal of Statistical Software}, 
#'   71, 1–24.\cr\cr
#'   Yaveroglu ON, Malod-Dognin N, Davis D, Levnajic Z, Janjic V, Karapandza R, 
#'   Stojmirovic A, Przulj N (2014). “Revealing the hidden language of complex 
#'   networks.” \emph{Scientific reports}, 4(1), 1–9.
#'   
#' @import igraph
#' @importFrom MASS fitdistr
#' @importFrom graphics layout text rect
#' @importFrom lifecycle deprecated deprecate_soft deprecate_warn is_present
#' @export

netAnalyze <- function(net,
                       centrLCC = TRUE,
                       weightDeg = FALSE,
                       normDeg = TRUE,
                       normBetw = TRUE,
                       normClose = TRUE,
                       normEigen = deprecated(),
                       clustMethod = NULL,
                       clustPar = NULL,
                       clustPar2 = NULL,
                       weightClustCoef = TRUE,
                       hubPar = "eigenvector",
                       hubQuant = 0.95,
                       lnormFit = FALSE,
                       graphlet = TRUE,
                       orbits = c(0, 2, 5, 7, 8, 10, 11, 6, 9, 4, 1),
                       gcmHeat = TRUE,
                       gcmHeatLCC = TRUE,
                       avDissIgnoreInf = FALSE,
                       sPathAlgo = "dijkstra",
                       sPathNorm = TRUE,
                       normNatConnect = TRUE,
                       connectivity = TRUE,
                       verbose = 1) {
  
  # Check input arguments
  argsIn <- as.list(environment())

  if (verbose == 2) message("Checking input arguments ... ", appendLF = FALSE)
  
  argsOut <- .checkArgsNetAna(argsIn)
  
  for (i in 1:length(argsOut)) {
    assign(names(argsOut)[i], argsOut[[i]])
  }
  
  if (verbose == 2) message("Done.")
  
  x <- net

  twoNets <- x$twoNets
  groups <- x$groups
  adja1 <- x$adjaMat1
  
  #=============================================================================
  
  isempty1 <- all(adja1[lower.tri(adja1)] == 0)
  isempty2 <- NULL
  if (!twoNets & isempty1) stop("Network is empty.")
  
  if (all(adja1[lower.tri(adja1)] > 0) & !weightDeg) {
    if (verbose > 0) {
      message(paste0('Weighted degree used (unweighted degree not meaningful ',
                     'for a fully connected network).'))
    }
    
    weightDeg <- TRUE
  }
  
  
  if (twoNets) {
    adja2 <- x$adjaMat2
    
    isempty2 <- all(adja2[lower.tri(adja2)] == 0)
    if (isempty1 & isempty2) 
      stop("There are no connected nodes in both networks.")
    
    if (all(adja2[lower.tri(adja2)] > 0) & !weightDeg) {
      if (verbose > 0) {
        message(paste0('Weighted degree used (unweighted degree not meaningful ',
                       'for a fully connected network).'))
      }
      weightDeg <- TRUE
    }
  }
  
  if (weightDeg && normDeg) {
    normDeg <- FALSE
    if (verbose > 0) {
      message("Argument 'normDeg' set to FALSE")
      message("(no normalization implemented for weighted degree).")
    } 
  }
  
  if (verbose == 2 && twoNets) {
    message("Compute network properties for group 1 ...")
  }
  
  props1 <- .calcProps(adjaMat = adja1,
                       dissMat = x$dissMat1,
                       assoMat = x$assoMat1,
                       centrLCC = centrLCC,
                       avDissIgnoreInf = avDissIgnoreInf,
                       sPathNorm = sPathNorm,
                       sPathAlgo = sPathAlgo,
                       normNatConnect = normNatConnect,
                       weighted = x$parameters$weighted,
                       isempty = isempty1,
                       clustMethod = clustMethod,
                       clustPar = clustPar,
                       weightClustCoef = weightClustCoef,
                       hubPar = hubPar,
                       hubQuant = hubQuant,
                       lnormFit = lnormFit,
                       connectivity = connectivity,
                       graphlet = graphlet,
                       orbits = orbits,
                       weightDeg = weightDeg,
                       normDeg = normDeg,
                       normBetw = normBetw,
                       normClose = normClose,
                       verbose = verbose)
  
  props2 <- NULL
  
  if (twoNets) {
    if (verbose == 2) {
      message("__________________________________________")
      message("Compute network properties for group 2 ...")
    }
    
    props2 <- .calcProps(adjaMat = adja2,
                         dissMat = x$dissMat2,
                         assoMat = x$assoMat2,
                         centrLCC = centrLCC,
                         avDissIgnoreInf = avDissIgnoreInf,
                         sPathNorm = sPathNorm,
                         sPathAlgo = sPathAlgo,
                         normNatConnect = normNatConnect,
                         weighted = x$parameters$weighted,
                         isempty = isempty2,
                         clustMethod = clustMethod,
                         clustPar = clustPar2,
                         weightClustCoef = weightClustCoef,
                         hubPar = hubPar,
                         hubQuant = hubQuant,
                         lnormFit = lnormFit,
                         connectivity = connectivity,
                         graphlet = graphlet,
                         orbits = orbits,
                         weightDeg = weightDeg,
                         normDeg = normDeg,
                         normBetw = normBetw,
                         normClose = normClose,
                         verbose = verbose)
  }
  
  #=============================================================================
  # Plot GCM(s)
  
  if (graphlet && gcmHeat) {
    opar <- par() 
    
    if (twoNets) {
      mat <- matrix(c(1, 2, 3, 3), nrow = 2, ncol = 2, byrow = TRUE)

      graphics::layout(mat = mat)
      
      gobj1 <- if (gcmHeatLCC) props1$graphlet_lcc else props1$graphlet
      gobj2 <- if (gcmHeatLCC) props2$graphlet_lcc else props2$graphlet
      
      plotHeat(mat = gobj1$gcm,
               pmat = gobj1$pAdjust,
               type = "mixed",
               title = "GCM1", 
               colorLim = c(-1, 1),
               mar = c(0, 0, 2, 0))
      .addOrbRect()
      
      plotHeat(mat = gobj2$gcm,
               pmat = gobj2$pAdjust,
               type = "mixed",
               title = "GCM2", 
               colorLim = c(-1, 1),
               mar = c(0, 0, 2, 0))
      .addOrbRect()
      
      gcmtest <- testGCM(gobj1, gobj2, verbose = FALSE)
      
      plotHeat(mat = gcmtest$diff, 
               pmat = gcmtest$pAdjustDiff,
               type = "mixed", 
               title = "Differences between GCs (GCM1-GCM2)",
               mar = c(0, 0, 2, 0))
      
      .addOrbRect()

      graphics::text(14, 1, "Significance codes:\n***: 0.001;  **: 0.01;  *: 0.05", 
           xpd = NA, pos = 4)

      par(mfrow = opar$mfrow)
      
    } else {
      gobj1 <- if (gcmHeatLCC) props1$graphlet_lcc else props1$graphlet
      
      plotHeat(mat = gobj1$gcm,
               pmat = gobj1$pAdjust,
               type = "mixed",
               title = "GCM", 
               colorLim = c(-1, 1),
               mar = c(2, 0, 2, 0))
      
      .addOrbRect()
      
      graphics::text(6, -0.2, 
           "Significance codes:  ***: 0.001;  **: 0.01;  *: 0.05", xpd = NA)
    }
  }
  
  #=============================================================================
  output <- list()
  
  output$lccNames1 <- props1$lccNames
  
  output$compSize1 <- props1$compSize
  
  if (twoNets) {
    output$lccNames2 <- props2$lccNames
    output$compSize2 <- props2$compSize
  }
  
  output$clustering <- list(clust1 = props1$clust,
                            clust2 = props2$clust,
                            tree1 = props1$tree,
                            tree2 = props2$tree)
  
  output$clusteringLCC <- list(clust1 = props1$clust_lcc,
                               clust2 = props2$clust_lcc,
                               tree1 = props1$tree_lcc,
                               tree2 = props2$tree_lcc)
  
  output$centralities <- list(degree1 = props1$deg,
                              degree2 = props2$deg,
                              between1 = props1$betw,
                              between2 = props2$betw,
                              close1 = props1$close,
                              close2 = props2$close,
                              eigenv1 = props1$eigen,
                              eigenv2 = props2$eigen)
  
  output$hubs <- list(hubs1 = props1$hubs, hubs2 = props2$hubs)
  
  output$globalProps <- list(nComp1 = props1$nComp,
                             nComp2 = props2$nComp,
                             avDiss1 = props1$avDiss,
                             avDiss2 = props2$avDiss,
                             avPath1 = props1$avPath,
                             avPath2 = props2$avPath,
                             clustCoef1 = props1$clustCoef,
                             clustCoef2 = props2$clustCoef,
                             modularity1 = props1$modul,
                             modularity2 = props2$modul,
                             vertConnect1 = props1$vertconnect,
                             vertConnect2 = props2$vertconnect,
                             edgeConnect1 = props1$edgeconnect,
                             edgeConnect2 = props2$edgeconnect,
                             natConnect1 = props1$natConnect,
                             natConnect2 = props2$natConnect,
                             density1 = props1$density,
                             density2 = props2$density,
                             pep1 = props1$pep,
                             pep2 = props2$pep)
  
  output$globalPropsLCC <- list(lccSize1 = props1$lccSize, 
                                lccSize2 = props2$lccSize,
                                lccSizeRel1 = props1$lccSizeRel,
                                lccSizeRel2 = props2$lccSizeRel,
                                avDiss1 = props1$avDiss_lcc,
                                avDiss2 = props2$avDiss_lcc,
                                avPath1 = props1$avPath_lcc,
                                avPath2 = props2$avPath_lcc,
                                clustCoef1 = props1$clustCoef_lcc,
                                clustCoef2 = props2$clustCoef_lcc,
                                modularity1 = props1$modul_lcc,
                                modularity2 = props2$modul_lcc,
                                vertConnect1 = props1$vertconnect_lcc,
                                vertConnect2 = props2$vertconnect_lcc,
                                edgeConnect1 = props1$edgeconnect_lcc,
                                edgeConnect2 = props2$edgeconnect_lcc,
                                natConnect1 = props1$natConnect_lcc,
                                natConnect2 = props2$natConnect_lcc,
                                density1 = props1$density_lcc,
                                density2 = props2$density_lcc,
                                pep1 = props1$pep_lcc,
                                pep2 = props2$pep_lcc)
  
  if (graphlet) {
    output$graphlet <- list(ocount1 = props1$graphlet$ocount,
                            ocount2 = props2$graphlet$ocount,
                            gcm1 = props1$graphlet$gcm,
                            gcm2 = props2$graphlet$gcm,
                            pvals1 = props1$graphlet$pvals,
                            pvals2 = props2$graphlet$pvals,
                            pAdjust1 = props1$graphlet$pAdjust,
                            pAdjust2 = props2$graphlet$pAdjust)
    
    output$graphletLCC <- list(ocount1 = props1$graphlet_lcc$ocount,
                            ocount2 = props2$graphlet_lcc$ocount,
                            gcm1 = props1$graphlet_lcc$gcm,
                            gcm2 = props2$graphlet_lcc$gcm,
                            pvals1 = props1$graphlet_lcc$pvals,
                            pvals2 = props2$graphlet_lcc$pvals,
                            pAdjust1 = props1$graphlet_lcc$pAdjust,
                            pAdjust2 = props2$graphlet_lcc$pAdjust)
  }
  
  output$paramsProperties <- list(centrLCC = centrLCC,
                                  avDissIgnoreInf = avDissIgnoreInf,
                                  sPathNorm = sPathNorm,
                                  sPathAlgo = sPathAlgo,
                                  normNatConnect = normNatConnect,
                                  connectivity = connectivity,
                                  clustMethod = clustMethod,
                                  clustPar = clustPar,
                                  clustPar2 = clustPar2,
                                  weightClustCoef = weightClustCoef,
                                  hubPar = hubPar,
                                  hubQuant = hubQuant,
                                  lnormFit = lnormFit,
                                  weightDeg = weightDeg,
                                  normDeg = normDeg,
                                  normBetw = normBetw,
                                  normClose = normClose)
  
  output$paramsNetConstruct <- x$parameters
  
  output$input <- list(assoMat1 = x$assoMat1,
                       assoMat2 = x$assoMat2,
                       dissMat1 = x$dissMat1,
                       dissMat2 = x$dissMat2,
                       simMat1 = x$simMat1,
                       simMat2 = x$simMat2,
                       adjaMat1 = x$adjaMat1,
                       adjaMat2 = x$adjaMat2,
                       assoEst1 = x$assoEst1,
                       assoEst2 = x$assoEst2,
                       dissEst1 = x$dissEst1,
                       dissEst2 = x$dissEst2,
                       dissScale1 = x$dissScale1,
                       dissScale2 = x$dissScale2,
                       countMat1 = x$countMat1,
                       countMat2 = x$countMat2,
                       countsJoint = x$countsJoint,
                       normCounts1 = x$normCounts1,
                       normCounts2 = x$normCounts2,
                       twoNets = twoNets,
                       groups = groups,
                       matchDesign = x$matchDesign,
                       assoType = x$assoType,
                       softThreshPower = x$softThreshPower,
                       sampleSize = x$sampleSize,
                       weighted = x$parameters$weighted, 
                       call = x$call)
  
  output$isempty <- list(isempty1 = isempty1, isempty2 = isempty2)
  
  class(output) <- "microNetProps"
  return(output)
}



# ===== End R/netAnalyze.R =====

# ===== Begin R/netAnalyze_methods.R =====

#' @title Summary Method for Objects of Class microNetProps
#' @description  The main results returned by \code{\link{netAnalyze}} are
#'   printed in a well-arranged format.
#'
#' @param object object of class \code{microNetProps} (returned by 
#'   \code{\link{netAnalyze}}).
#' @param groupNames character vector with two elements giving the group names
#'   corresponding to the two networks. If \code{NULL}, the names are adopted
#'   from \code{object}. Ignored if \code{object} contains a single network.
#' @param showCompSize logical. If \code{TRUE}, the component sizes are printed.
#' @param showGlobal logical. If \code{TRUE}, global network properties for the 
#'   whole network are printed.
#' @param showGlobalLCC logical. If \code{TRUE}, global network properties for 
#'   the largest connected component are printed. If the network is connected 
#'   (number of components is 1) the global properties are printed only once 
#'   (if one of the arguments \code{showGlobal} and \code{showGlobalLCC}) is 
#'   \code{TRUE}.
#' @param showCluster logical. If \code{TRUE}, the cluster(s) are printed.
#' @param clusterLCC logical. If \code{TRUE}, clusters are printed only for the
#'   largest connected component. Defaults to \code{FALSE} (whole network).
#' @param showHubs logical. If \code{TRUE}, the detected hubs are printed.
#' @param showCentr character vector indicating for which centrality measures
#'   the results shall be printed. Possible values are "all", "degree",
#'   "betweenness", "closeness", "eigenvector" and "none".
#' @param numbNodes integer indicating for how many nodes the centrality
#'   values shall be printed. Defaults to 10L for a single network and 5L for 
#'   two networks. Thus, in case of a single network, the first 10 
#'   nodes with highest centrality value of the specific centrality measure
#'   are shown. If \code{object} contains two networks, for each centrality 
#'   measure a splitted matrix is shown where the upper part contains the 
#'   highest values of the first group, and the lower part the highest values of 
#'   the second group.
#' @param digits integer giving the number of decimal places to which the 
#'   results are rounded. Defaults to 5L.
#' @param ... not used.
#'
#' @seealso \code{\link{netConstruct}}, \code{\link{netAnalyze}}
#'
#' @method summary microNetProps
#' @rdname summarize.microNetProps
#' @export

summary.microNetProps <- function(object, 
                                  groupNames = NULL,
                                  showCompSize = TRUE,
                                  showGlobal = TRUE,
                                  showGlobalLCC = TRUE,
                                  showCluster = TRUE,
                                  clusterLCC = FALSE,
                                  showHubs = TRUE,
                                  showCentr = "all", 
                                  numbNodes = NULL,
                                  digits = 5L,
                                  ...) {
  
  #-----------------------------------------------------------------------------
  # Check input arguments
  
  if (!inherits(object, "microNetProps")) {
    stop('"object" must be of class "microNetProps".')
  }
  
  twonets <- object$input$twoNets
  
  if (twonets) {
    if (is.null(groupNames)) {
      group1 <- paste0("group '" , object$input$groups[1], "'")
      group2 <- paste0("group '" , object$input$groups[2], "'")
      
    } else {
      
      if (!length(groupNames) == 2) {
        stop('Length of "groupNames" must be 2.')
      }
      
      group1 <- groupNames[1]
      group2 <- groupNames[2]
    }
    
  } else {
    group1 <- group2 <- NULL
  }
  
  showCentr <- match.arg(showCentr, choices = c("all", "none", "degree",
                                                "betweenness", "closeness",
                                                "eigenvector"),
                         several.ok = TRUE)
  
  if ("none" %in% showCentr) stopifnot(length(showCentr) == 1)
  
  
  if (is.null(numbNodes)) {
    numbNodes <- ifelse(twonets, 5L, 10L)
    
  } else {
    stopifnot(is.numeric(numbNodes))
    stopifnot(numbNodes >= 1)
    
    numbNodes <- min(as.integer(numbNodes), length(object$centralities$degree1))
  }
  
  stopifnot(is.logical(showCompSize))
  stopifnot(is.logical(showGlobal))
  stopifnot(is.logical(showGlobalLCC))
  stopifnot(is.logical(showCluster))
  stopifnot(is.logical(clusterLCC))
  
  digits <- as.integer(digits)
  stopifnot(digits >= 0)
  
  #=============================================================================
  # Global network properties
  
  nComp1 <- object$globalProps$nComp1
  nComp2 <- ifelse(twonets, object$globalProps$nComp2, 1)
  
  if (nComp1 == 1 && nComp2 == 1) {
    is_disconnected <- FALSE
  } else {
    is_disconnected <- TRUE
  }
  
  if (!showGlobal & !showGlobalLCC) {
    showGlob <- showGlobLCC <- FALSE
    
  } else if (!is_disconnected) {
    showGlob <- showGlobLCC <- TRUE
    
  } else {
    showGlob <- showGlobal
    showGlobLCC <- showGlobalLCC
  }
  
  #-----------------------------------------------------------------------------
  # Whole network
  
  if (showGlob) {
    glob_rnames <- c("Number of components", 
                     "Clustering coefficient",
                     "Modularity",
                     "Positive edge percentage",
                     "Edge density",
                     "Natural connectivity")
    
    glob_names <- c("nComp", 
                    "clustCoef", 
                    "modularity", 
                    "pep", 
                    "density", 
                    "natConnect")
    
    if (is.na(object$globalProps$modularity1)) {
      # exclude modularity
      glob_rnames <- glob_rnames[-3]
      glob_names <- glob_names[-3]
    } 
    
    if (twonets) {
      glob_probs <-
        as.data.frame(matrix(0, nrow = length(glob_rnames),
                             ncol = 2, dimnames = list(glob_rnames,
                                                       c(group1, group2))
        ))
      
    } else {
      glob_probs <- 
        as.data.frame(matrix(0,  nrow = length(glob_rnames), 
                             ncol = 1, dimnames = list(glob_rnames, " ")))
    }
    
    for (i in 1:length(glob_names)) {
      glob_probs[i, 1] <- 
        round(as.numeric(object$globalProps[paste0(glob_names[i], 1)]), 
              digits = digits)
    }
    
    if (twonets) {
      for (i in 1:length(glob_names)) {
        glob_probs[i, 2] <- 
          round(as.numeric(object$globalProps[paste0(glob_names[i], 2)]), 
                digits = digits)
      }
    }
    
  } else {
    glob_probs <- NULL
  }
  
  #-----------------------------------------------------------------------------
  # LCC
  if (showGlobLCC) {
    glob_rnames_lcc <- c("Relative LCC size",
                         "Clustering coefficient",
                         "Modularity",
                         "Positive edge percentage",
                         "Edge density",
                         "Natural connectivity",
                         "Vertex connectivity",
                         "Edge connectivity",
                         "Average dissimilarity*",
                         "Average path length**")
    
    glob_names_lcc <-c("lccSizeRel",
                       "clustCoef",
                       "modularity",
                       "pep",
                       "density",
                       "natConnect",
                       "vertConnect",
                       "edgeConnect",
                       "avDiss",
                       "avPath")
    
    if (is.na(object$globalProps$modularity1)) {
      # exclude modularity
      glob_rnames_lcc <- glob_rnames_lcc[-3]
      glob_names_lcc <- glob_names_lcc[-3]
      
      if (is.na(object$globalPropsLCC$vertConnect1)) {
        # exclude connectivity measures
        glob_rnames_lcc <- glob_rnames_lcc[-c(6,7)]
        glob_names_lcc <- glob_names_lcc[-c(6,7)]
      } 
    } else if (is.na(object$globalPropsLCC$vertConnect1)) {
      # exclude connectivity measures
      glob_rnames_lcc <- glob_rnames_lcc[-c(7,8)]
      glob_names_lcc <- glob_names_lcc[-c(7,8)]
    }
    
    if (twonets) {
      glob_probs_lcc <- 
        as.data.frame(matrix(0, nrow = length(glob_rnames_lcc), 
                             ncol = 2, 
                             dimnames = list(glob_rnames_lcc,
                                             c(group1, group2))))
    } else {
      glob_probs_lcc <- 
        as.data.frame(matrix(0, nrow = length(glob_rnames_lcc), 
                             ncol = 1, 
                             dimnames = list(glob_rnames_lcc, " ")))
    }
    
    for (i in 1:length(glob_names_lcc)) {
      glob_probs_lcc[i, 1] <- round(as.numeric(
        object$globalPropsLCC[paste0(glob_names_lcc[i], 1)]), digits = digits)
    }
    
    if (twonets) {
      for (i in 1:length(glob_names_lcc)) {
        glob_probs_lcc[i, 2] <- round(as.numeric(
          object$globalPropsLCC[paste0(glob_names_lcc[i], 2)]), digits = digits)
      }
      
    }
    
  } else {
    glob_probs_lcc <- NULL
  }
  
  #-----------------------------------------------------------------------------
  # Combine for connected networks (with only one component)
  
  if (!is_disconnected & showGlob) {
    glob_probs <- rbind(glob_probs[1, , drop = FALSE], 
                        glob_probs_lcc[-1, , drop = FALSE])
  } 
  
  #=============================================================================
  # clustering
  
  if (showCluster) {
    clust <- list()
    if (clusterLCC) {
      clusttab1 <- table(object$clusteringLCC$clust1)
    } else {
      clusttab1 <- table(object$clustering$clust1)
    }
    
    clust1 <- matrix(0, nrow = 2, ncol = length(clusttab1), 
                     dimnames = list(c("name:", "   #:"),
                                     rep("", length(clusttab1))))
    clust1[1, ] <- as.numeric(names(clusttab1))
    clust1[2, ] <- clusttab1
    
    clust[[1]] <- clust1
    if (twonets) {
      if (clusterLCC) {
        clusttab2 <- table(object$clusteringLCC$clust2)
      } else {
        clusttab2 <- table(object$clustering$clust2)
      }
      
      clust2 <- matrix(0, nrow = 2, ncol = length(clusttab2), 
                       dimnames = list(c("name:", "   #:"),
                                       rep("", length(clusttab2))))
      clust2[1, ] <- as.numeric(names(clusttab2))
      clust2[2, ] <- clusttab2
      clust[[2]] <- clust2
    }
    
  } else {
    clust <- NULL
  }
  
  #=============================================================================
  # hubs
  
  if (showHubs) {
    if (twonets) {
      hubs1 <- sort(object$hubs$hubs1)
      hubs2 <- sort(object$hubs$hubs2)
      
      if (length(hubs1) != length(hubs2)) {
        diff <- length(hubs1) - length(hubs2)
        if (diff > 0) {
          hubs2 <- c(hubs2, rep("", diff))
        } else {
          hubs1 <- c(hubs1, rep("", abs(diff)))
        }
      } 
      
      hubmat <- cbind(hubs1, hubs2)
      
      dimnames(hubmat) <- list(rep("", nrow(hubmat)),
                               c(group1, group2))
      hubs <- as.data.frame(hubmat)
    } else {
      hubmat <- as.matrix(sort(object$hubs$hubs1))
      dimnames(hubmat) <- list(rep("", nrow(hubmat)), "")
      hubs <- hubmat
    }
    
  } else {
    hubs <- NULL
  }
  
  #=============================================================================
  # centrality measures
  
  top_centr <- NULL
  
  if (showCentr[1] != "none") {
    
    l <- length(object$centralities$degree1)
    
    centr_names1 <- c("degree1", "between1", "close1", "eigenv1")
    centr_names2 <- c("degree2", "between2", "close2", "eigenv2")
    centr_names <- c("degree", "betweenness", "closeness", "eigenvector")
    
    top_centr_names <- list()
    
    for (i in 1:length(centr_names1)) {
      top_centr_names[[centr_names1[i]]] <- 
        names(sort(object$centralities[[centr_names1[i]]], 
                   decreasing = TRUE))[1:min(numbNodes, l)]
    }
    
    if (twonets) {
      for (i in 1:length(centr_names2)) {
        top_centr_names[[centr_names2[i]]] <- 
          names(sort(object$centralities[[centr_names2[i]]], 
                     decreasing = TRUE))[1:min(numbNodes, l)]
      }
    }
    
    top_centr <- list()
    
    for (i in 1:length(centr_names)) {
      if (any(c("all", centr_names[i]) %in% showCentr)) {
        
        cn1 <- centr_names1[i]
        cn2 <- centr_names2[i]
        
        if (twonets) {
          mat1 <-
            as.data.frame(matrix(
              0,
              nrow = numbNodes ,
              ncol = 2,
              dimnames = list(top_centr_names[[cn1]],
                              c(group1, group2))
            ))
          
        } else {
          mat1 <-
            as.data.frame(matrix(
              0,
              nrow = numbNodes ,
              ncol = 1,
              dimnames = list(top_centr_names[[cn1]],
                              " ")
            ))
        }
        
        mat1[, 1] <-
          round(object$centralities[[cn1]][top_centr_names[[cn1]]],
                digits = digits)
        
        
        if (twonets) {
          mat1[, 2] <-
            round(object$centralities[[cn2]][top_centr_names[[cn1]]],
                  digits = digits)
          
          mat2 <-
            as.data.frame(matrix(
              0,
              nrow = numbNodes ,
              ncol = 2,
              dimnames = list(top_centr_names[[cn2]],
                              c(group1, group2))
            ))
          
          mat2[, 1] <-
            round(object$centralities[[cn1]][top_centr_names[[cn2]]],
                  digits = digits)
          
          mat2[, 2] <-
            round(object$centralities[[cn2]][top_centr_names[[cn2]]],
                  digits = digits)
          
          rnames <- c(rownames(mat1), "", rownames(mat2))
          
          mat.tmp <- rbind(mat1, c("______","______"), 
                           mat2, make.row.names = FALSE)
          
          mat <- cbind(rnames, mat.tmp)
          
          colnames(mat) <- c(" ", colnames(mat)[2:3])
        } else {
          mat <- mat1
        }
        
        top_centr[[cn1]] <- mat
      }
    }
  }
  
  #============================================================
  # Component sizes
  
  if (showCompSize) {
    if (twonets) {
      compSize <- list(object$compSize1, object$compSize2)
      names(compSize) <- c(group1, group2)
    } else {
      compSize <- object$compSize1
    }
  } else {
    compSize <- NULL
  }
  
  out <- list(glob_probs = glob_probs,
              glob_probs_lcc = glob_probs_lcc,
              clust = clust,
              hubs = hubs,
              central = top_centr,
              group1 = group1,
              group2 = group2,
              is_disconnected = is_disconnected,
              compSize = compSize,
              clusterLCC = clusterLCC,
              paramsProperties = object$paramsProperties,
              twoNets = object$input$twoNets,
              call = object$call)
  
  class(out) <-  "summary.microNetProps"
  
  return(out)
}


#' @title Print Summary for objects of class \code{microNetProps}
#'
#' @param x object of class \code{summary.microNetProps} (returned by 
#'   to \code{\link{summary.microNetProps}}).
#' @param ... not used.
#'
#' @method print summary.microNetProps
#'
#' @rdname summarize.microNetProps
#' @export
print.summary.microNetProps <- function(x, ...) {
  
  if (!is.null(x$compSize)) {
    cat("\nComponent sizes\n")
    
    if (is.list(x$compSize)) {
      cat("```````````````\n")
      cat(names(x$compSize)[1], ":", sep = "")
      print(x$compSize[[1]])
      cat(names(x$compSize)[2], ":", sep = "")
      print(x$compSize[[2]])
    } else {
      cat("```````````````")
      print(x$compSize)
    }
  }
  
  #-----------------------------------------------------------------------------
  # Global properties
  
  showGlob <- !(is.null(x$glob_probs) & is.null(x$glob_probs_lcc))
  
  if (showGlob) {
    cat("______________________________")
    cat("\nGlobal network properties\n")
    cat("`````````````````````````\n")
  }
  
  if (!is.null(x$glob_probs_lcc) & x$is_disconnected) {
    cat("Largest connected component (LCC):\n")
    print(x$glob_probs_lcc)
    
    if (!is.null(x$glob_probs)) {
      cat("\n")
    }
  }
  
  if (!is.null(x$glob_probs)) {
    cat("Whole network:\n")
    print(x$glob_probs)
  }
  
  if (showGlob) {
    cat("-----\n")
    cat("*: Dissimilarity = 1 - edge weight")
    
    if (x$paramsProperties$sPathNorm) {
      cat("\n**: Path length = Units with average dissimilarity\n")
    } else {
      cat("\n**: Path length = Sum of dissimilarities along the path\n")
    }
  }
  
  #-----------------------------------------------------------------------------
  # Cluster
  
  if (!is.null(x$clust)) {
    if (ncol(x$clust[[1]]) != 0) {
      cat("\n______________________________")
      if (x$is_disconnected & x$clusterLCC) {
        cat("\nClusters")
        cat("\n- In the LCC")
        cat(paste0("\n- Algorithm: ", x$paramsProperties$clustMethod, "\n"))
        cat(paste(replicate(13+nchar(x$paramsProperties$clustMethod), "`"), 
                  collapse = ""), "\n")
        
      } else {
        cat("\nClusters")
        cat("\n- In the whole network")
        cat(paste0("\n- Algorithm: ", x$paramsProperties$clustMethod, "\n"))
        cat(paste(replicate(13+nchar(x$paramsProperties$clustMethod), "`"), 
                  collapse = ""), "\n")
      } 
      
      if (length(x$clust) == 2) {
        cat(x$group1, ":", sep = "")
        print(x$clust[[1]])
        cat("\n", x$group2, ":", sep = "")
        print(x$clust[[2]])
      } else {
        print(x$clust[[1]])
      }
    }
  }
  
  #-----------------------------------------------------------------------------
  # Hubs
  if (!is.null(x$hubs)) {
    cat("\n______________________________")
    cat("\nHubs\n")
    cat("- In alphabetical/numerical order")
    
    if (x$paramsProperties$lnormFit) {
      cat("\n- Based on log-normal quantiles of centralities\n")
    } else {
      cat("\n- Based on empirical quantiles of centralities\n")
    }
    
    if (nrow(x$hubs) == 0) {
      cat("```````````````````````````````````````````````\n")
      cat("No hubs detected.")
    } else if (ncol(x$hubs) == 2) {
      cat("```````````````````````````````````````````````\n")
      print(x$hubs, row.names = FALSE, quote = FALSE)
    } else {
      cat("```````````````````````````````````````````````")
      print(x$hubs, quote = FALSE)
    }
  }
  
  #-----------------------------------------------------------------------------
  # Centralities
  
  if (!is.null(x$central)) {
    show_rownames <- !x$twoNets
    
    cat("\n______________________________")
    
    if (x$is_disconnected && x$paramsProperties$centrLCC) {
      cat("\nCentrality measures")
      cat("\n- In decreasing order")
      cat("\n- Centrality of disconnected components is zero\n")
      cat("````````````````````````````````````````````````")
    } else {
      cat("\nCentrality measures")
      cat("\n- In decreasing order")
      cat("\n- Computed for the complete network\n")
      cat("````````````````````````````````````")
    }
    
    if (!is.null(x$central$degree1)) {
      
      if (x$paramsProperties$weightDeg) {
        cat("\nDegree (weighted):\n")
      } else if (x$paramsProperties$normDeg) {
        cat("\nDegree (normalized):\n")
      } else {
        cat("\nDegree (unnormalized):\n")
      }
      
      print(x$central$degree1, row.names = show_rownames)
    }
    
    if (!is.null(x$central$between1)) {
      
      if (x$paramsProperties$normBetw) {
        cat("\nBetweenness centrality (normalized):\n")
      } else {
        cat("\nBetweenness centrality (unnormalized):\n")
      }
      
      print(x$central$between1, row.names = show_rownames)
    }
    
    if (!is.null(x$central$close1)) {
      
      if (x$paramsProperties$normBetw) {
        cat("\nCloseness centrality (normalized):\n")
      } else {
        cat("\nCloseness centrality (unnormalized):\n")
      }
      
      print(x$central$close1, row.names = show_rownames)
    }
    
    if (!is.null(x$central$eigenv1)) {
      
      if (x$paramsProperties$normBetw) {
        cat("\nEigenvector centrality (normalized):\n")
      } else {
        cat("\nEigenvector centrality (unnormalized):\n")
      }
      
      print(x$central$eigenv1, row.names = show_rownames)
    }
    
  }
}

# ===== End R/netAnalyze_methods.R =====

# ===== Begin R/netCompare.R =====

#' @title Group Comparison of Network Properties
#'
#' @description Calculate and compare network properties for microbial networks
#'   using Jaccard's index, the Rand index, the Graphlet Correlation Distance, 
#'   and permutation tests.
#'
#' @param x object of class \code{microNetProps} (returned by 
#'   \code{\link[NetCoMi]{netAnalyze}}).
#' @param permTest logical. If \code{TRUE}, a permutation test is conducted 
#'   to test centrality measures and global network properties for group
#'   differences. Defaults to \code{FALSE}. May lead to a considerably increased
#'   execution time!
#' @param jaccQuant numeric value between 0 and 1 specifying the quantile 
#'   used as threshold to identify the most central nodes for each centrality
#'   measure. The resulting sets of nodes are used to calculate Jaccard's index
#'   (see details). Default is 0.75.
#' @param lnormFit logical indicating whether a log-normal distribution should
#'   be fitted to the calculated centrality values for determining Jaccard's
#'   index (see details). If \code{NULL} (default), the value is adopted
#'   from the input, i.e., equals the method used for determining hub nodes.
#' @param testRand logical. If \code{TRUE}, a permutation test is conducted 
#'   for the adjusted Rand index (with H0: ARI = 0). Execution time may be 
#'   increased for large networks.
#' @param nPermRand integer giving the number of permutations used for testing 
#'   the adjusted Rand index for being significantly different from zero. 
#'   Ignored if \code{testRand = FALSE}. Defaults to 1000L.
#' @param gcd logical. If \code{TRUE} (default), the Graphlet Correlation 
#'   Distance (GCD) is computed.
#' @param gcdOrb numeric vector with integers from 0 to 14 defining the orbits 
#'   used for calculating the GCD. Minimum length is 2. 
#'   Defaults to c(0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11), 
#'   thus excluding redundant orbits such as the orbit o3.
#' @param verbose logical. If \code{TRUE} (default), status messages are shown.
#' @param nPerm integer giving the number of permutations if 
#'   \code{permTest = TRUE}. Default is 1000L.
#' @param adjust character indicating the method used for multiple testing
#'   adjustment of the permutation p-values. Possible values are \code{"lfdr"}
#'   (default) for local false discovery rate correction (via
#'   \code{\link[fdrtool]{fdrtool}}), \code{"adaptBH"} for the adaptive
#'   Benjamini-Hochberg method \cite{(Benjamini and Hochberg, 2000)},  or one of
#'   the methods provided by \code{\link[stats]{p.adjust}} (see
#'   \code{p.adjust.methods()}).
#' @param trueNullMethod character indicating the method used for estimating the
#'   proportion of true null hypotheses from a vector of p-values. Used for the
#'   adaptive Benjamini-Hochberg method for multiple testing adjustment (chosen
#'   by \code{adjust = "adaptBH"}). Accepts the provided options of the
#'   \code{method} argument of \code{\link[limma]{propTrueNull}}:
#'   \code{"convest"}(default), \code{"lfdr"}, \code{"mean"}, and \code{"hist"}.
#'   Can alternatively be \code{"farco"} for the "iterative plug-in method"
#'   proposed by \cite{Farcomeni (2007)}.
#' @param cores integer indicating the number of CPU cores used for
#'   permutation tests. If cores > 1, the tests are performed in parallel.
#'   Is limited to the number of available CPU cores determined by
#'   \code{\link[parallel]{detectCores}}. Defaults to 1L (no parallelization).
#' @param logFile character string naming the log file to which the current 
#'   iteration number is written (if permutation tests are performed). Defaults
#'   to \code{NULL} so that no log file is generated.
#' @param seed integer giving a seed for reproducibility of the results.
#' @param fileLoadAssoPerm character giving the name or path (without file 
#'   extension)  of the file containing the "permuted" association/dissimilarity 
#'   matrices that was generated by setting \code{storeAssoPerm} to 
#'   \code{TRUE}. Only used for permutation tests. If \code{NULL}, no 
#'   existing associations are used. 
#' @param fileLoadCountsPerm character giving the name or path (without file 
#'   extension)  of the file containing the "permuted" count matrices that was 
#'   generated by setting \code{storeCountsPerm} to \code{TRUE}. 
#'   Only used for permutation tests, and if \code{fileLoadAssoPerm = NULL}. 
#'   If \code{NULL}, no existing count matrices are used.
#' @param storeAssoPerm logical indicating whether the association/dissimilarity 
#'   matrices for the permuted data should be saved to a file.
#'   The file name is given via \code{fileStoreAssoPerm}. If \code{TRUE}, 
#'   the computed "permutation" association/dissimilarity matrices can be reused
#'   via \code{fileLoadAssoPerm} to save runtime. Defaults to \code{FALSE}.
#'   Ignored if \code{fileLoadAssoPerm} is not \code{NULL}.
#' @param fileStoreAssoPerm character giving the name of a file to which the 
#'   matrix with associations/dissimilarities of the permuted data is saved. 
#'   Can also be a path.
#' @param storeCountsPerm logical indicating whether the permuted count matrices
#'   should be saved to an external file. Defaults to \code{FALSE}.
#'   Ignored if \code{fileLoadCountsPerm} is not \code{NULL}.
#' @param fileStoreCountsPerm character vector with two elements giving the 
#'   names of two files storing the permuted count matrices belonging to the 
#'   two groups.
#' @param returnPermProps logical. If \code{TRUE}, the global properties and 
#'   their absolute differences for the permuted data are returned.
#' @param returnPermCentr logical. If \code{TRUE}, the centralities and 
#'   their absolute differences for the permuted data are returned.
#' @param assoPerm only needed for output generated with NetCoMi v1.0.1! A list 
#'   with two elements used for the permutation procedure.
#'   Each entry must contain association matrices for \code{"nPerm"}
#'   permutations. This can be the \code{"assoPerm"} value as part of the
#'   output either returned by \code{diffnet} or \code{\link{netCompare}}. 
#' @param dissPerm only needed for output generated with NetCoMi v1.0.1! 
#'   Usage analog to \code{assoPerm} if a dissimilarity measure has been used 
#'   for network construction.
#' @details
#'   \strong{Permutation procedure:}\cr
#'   Used for testing centrality measures and global network properties for
#'   group differences.\cr
#'   The null hypothesis of the tests is defined as
#'   \deqn{H_0: c1_i - c2_i = 0,} where \eqn{c1_i} and
#'   \eqn{c2_i} denote the centrality values of taxon i in group 1 and 2,
#'   respectively.\cr
#'   To generate a sampling distribution of the differences under \eqn{H_0},
#'   the group labels are randomly reassigned to the samples while the group
#'   sizes are kept. The associations are then re-estimated for each permuted
#'   data set. The p-values are calculated as the proportion of
#'   "permutation-differences" being larger than or equal to the observed 
#'   difference. In non-exact tests, a pseudo-count is added to the numerator 
#'   and denominator to avoid p-values of zero. Several methods for adjusting 
#'   the p-values for multiplicity are available.
#'
#'   \strong{Jaccard's index:}\cr
#'   Jaccard's index expresses for each centrality measure how equal the sets of
#'   most central nodes are among the two networks.\cr
#'   These sets are defined as nodes with a centrality value above a defined
#'   quantile (via \code{jaccQuant}) either of the empirical distribution of the
#'   centrality values (\code{lnormFit = FALSE}) or of a fitted log-normal
#'   distribution (\code{lnormFit = TRUE}).\cr
#'   The index ranges from 0 to 1, where 1 means the sets of most central nodes
#'   are exactly equal in both networks and 0 indicates that the
#'   most central nodes are completely different.\cr
#'   The index is calculated as suggested by \cite{Real and Vargas (1996)}.
#'   \cr\cr
#'   \strong{Rand index:}\cr
#'   The Rand index is used to express whether the determined clusterings are
#'   equal in both groups. The adjusted Rand index (ARI) ranges from -1 to 1,
#'   where 1 indicates that the two clusterings are exactly equal. The expected
#'   index value for two random clusterings is 0. The implemented test procedure
#'   is in accordance with the explanations in \cite{Qannari et al. (2014)},
#'   where a p-value below the alpha levels means that ARI is significantly
#'   higher than expected for two random clusterings.
#'   \cr\cr
#'   \strong{Graphlet Correlation Distance:}\cr
#'   A graphlet-based distance measure, which is defined as the Euclidean 
#'   distance of the upper triangle values of the Graphlet Correlation 
#'   Matrices (GCM) of two networks \cite{(Yaveroglu et al., 2014)}.
#'   The GCM of a network is a matrix with Spearman's correlations between the 
#'   network's node orbits \cite{(Hocevar and Demsar, 2016)}.
#'   See \code{\link{calcGCD}} for details.
#'   
#' @return Object of class \code{microNetComp} with the following
#'   elements:\cr
#'   \tabular{ll}{
#'   \code{jaccDeg,jaccBetw,jaccClose,jaccEigen}\tab Values of Jaccard's index
#'   for the centrality measures\cr
#'   \code{jaccHub}\tab Jaccard index for the sets of hub nodes\cr
#'   \code{randInd}\tab Adjusted Rand index\cr
#'   \code{randIndLCC}\tab Adjusted Rand index for the largest connected 
#'   component (LCC)\cr
#'   \code{gcd}\tab Graphlet Correlation Distance (object of class \code{gcd} 
#'   returned by \code{\link{calcGCD}})\cr
#'   \code{gcdLCC}\tab Graphlet Correlation Distance for the LCC\cr
#'   \code{properties}\tab List with calculated network properties\cr
#'   \code{propertiesLCC}\tab List with calculated network properties of the 
#'   LCC\cr
#'   \code{diffGlobal}\tab Vectors with differences of global properties\cr
#'   \code{diffGlobalLCC}\tab Vectors with differences of global properties for
#'   the LCC\cr
#'   \code{diffCent}\tab Vectors with differences of the centrality values\cr
#'   \code{countMatrices}\tab The two count matrices returned
#'   by \code{netConstruct}\cr
#'   \code{assoMatrices}\tab The two association matrices returned
#'   by \code{netConstruct}\cr
#'   \code{dissMatrices}\tab The two dissimilarity matrices returned
#'   by \code{netConstruct}\cr
#'   \code{adjaMatrices}\tab The two adjacency matrices returned
#'   by \code{netConstruct}\cr
#'   \code{groups}\tab Group names returned by \code{netConstruct}\cr
#'   \code{paramsProperties}\tab Parameters used for network analysis
#'   }
#'   \strong{Additional output if permutation tests are conducted:}
#'  \tabular{ll}{
#'  \code{pvalDiffGlobal}\tab P-values of the tests for differential global
#'  properties\cr
#'  \code{pvalDiffGlobalLCC}\tab P-values of the tests for differential
#'  global properties in the LCC\cr
#'  \code{pvalDiffCentr}\tab P-values of the tests for differential centrality
#'  values\cr
#'  \code{pvalDiffCentrAdjust}\tab Adjusted p-values of the tests for
#'  differential centrality values\cr
#'  \code{permDiffGlobal}\tab \code{nPerm} x 10 matrix containing the absolute 
#'  differences of the ten global network properties (computed for the whole 
#'  network) for all \code{nPerm} permutations\cr
#'  \code{permDiffGlobalLCC}\tab \code{nPerm} x 11 matrix containing the 
#'  absolute differences of the eleven global network properties (computed for 
#'  the LCC) for all \code{nPerm} permutations\cr
#'  \code{permDiffCentr}\tab List with absolute differences of the four 
#'  centrality measures for all \code{nPerm} permutations. Each list contains 
#'  a \code{nPerm} x \code{nNodes} matrix.
#'  }
#' @example man-roxygen/examples/netCompare_ex.R
#'
#' @seealso \code{\link{summary.microNetComp}}, \code{\link{netConstruct}},
#'   \code{\link{netAnalyze}}
#' @references 
#'   Benjamini Y, Hochberg Y (2000). “On the adaptive control of the false 
#'   discovery rate in multiple testing with independent statistics.” 
#'   \emph{Journal of Educational and Behavioral Statistics}, 25(1), 60–83.\cr\cr
#'   Farcomeni A (2007). “Some results on the control of the false discovery 
#'   rate under dependence.” \emph{Scandinavian Journal of Statistics}, 
#'   34(2), 275–297.\cr\cr
#'   Gill R, Datta S, Datta S (2010). “A statistical framework for differential 
#'   network analysis from microarray data.” \emph{BMC Bioinformatics}, 
#'   11, 95.\cr\cr
#'   Hocevar T, Demsar J (2016). “Computation of graphlet orbits for nodes and 
#'   edges in sparse graphs.” \emph{Journal of Statistical Software}, 
#'   71, 1–24.\cr\cr
#'   Qannari EM, Courcoux P, Faye P (2014). “Significance test of the adjusted 
#'   Rand index. Application to the free sorting task.” 
#'   \emph{Food Quality and Preference}, 32, 93–97.\cr\cr
#'   Real R, Vargas JM (1996). “The Probabilistic Basis of Jaccard's Index of 
#'   Similarity.” \emph{Systematic Biology}, 45, 380–385.\cr\cr
#'   Yaveroglu ON, Malod-Dognin N, Davis D, Levnajic Z, Janjic V, Karapandza R, 
#'   Stojmirovic A, Przulj N (2014). “Revealing the hidden language of complex 
#'   networks.” \emph{Scientific reports}, 4(1), 1–9.
#'
#' @import foreach doSNOW filematrix
#' @importFrom stats sd
#' @importFrom WGCNA randIndex
#' @importFrom utils txtProgressBar setTxtProgressBar
#' @export

netCompare <- function(x,
                       permTest = FALSE,
                       jaccQuant = 0.75,
                       lnormFit = NULL,
                       testRand = TRUE,
                       nPermRand = 1000L,
                       gcd = TRUE,
                       gcdOrb = c(0, 2, 5, 7, 8, 10, 11, 6, 9, 4, 1),
                       verbose = TRUE,
                       nPerm = 1000L,
                       adjust = "adaptBH",
                       trueNullMethod = "convest",
                       cores = 1L,
                       logFile = NULL,
                       seed = NULL, 
                       fileLoadAssoPerm  = NULL,
                       fileLoadCountsPerm = NULL,
                       storeAssoPerm = FALSE,
                       fileStoreAssoPerm = "assoPerm",
                       storeCountsPerm = FALSE,
                       fileStoreCountsPerm = c("countsPerm1", "countsPerm2"),
                       returnPermProps = FALSE,
                       returnPermCentr = FALSE,
                       assoPerm = NULL, dissPerm = NULL) {
  
  # Check input arguments
  argsIn <- as.list(environment())
  
  if (verbose) message("Checking input arguments ... ", appendLF = FALSE)
  
  argsOut <- .checkArgsNetComp(argsIn)
  
  for (i in 1:length(argsOut)) {
    assign(names(argsOut)[i], argsOut[[i]])
  }
  
  if (verbose) message("Done.")
  
  #-----------------------------------------------------------------------------
  
  # Parameters used for network construction
  parNC <- x$paramsNetConstruct
  
  # Parameters used for network analysis
  parNA <- x$paramsProperties
  
  assoType <- x$input$assoType
  distNet <- ifelse(assoType == "dissimilarity", TRUE, FALSE)
  
  xgroups <- x$input$groups
  matchDesign <- x$input$matchDesign
  sampleSize <- x$input$sampleSize
  twoNets <- x$input$twoNets
  callNetConstr <- x$input$call
  
  if (is.null(lnormFit)) {
    lnormFit <- parNA$lnormFit
  }
  
  count1 <- x$input$countMat1
  count2 <- x$input$countMat2
  countsJoint <- x$input$countsJoint
  
  count_norm1 <- x$input$normCounts1
  count_norm2 <- x$input$normCounts2
  
  assoMat1 <- x$input$assoMat1
  assoMat2 <- x$input$assoMat2
  
  dissMat1 <- x$input$dissMat1
  dissMat2 <- x$input$dissMat2
  
  adja1 <- x$input$adjaMat1
  adja2 <- x$input$adjaMat2
  
  #---------------------------------------------------------------------------
  
  if (!twoNets) {
    stop("Network comparison not possible because a single network
                    has been constructed.")
  }
  
  if (all(adja1[upper.tri(adja1)] == 0)) {
    stop(paste0("Network properties cannot be compared because network of group'",
                xgroups[1], "' is empty."))
  }
  
  if (all(adja2[upper.tri(adja2)] == 0)) {
    stop(paste0("Network properties cannot be compared because network of group'",
                xgroups[2], "' is empty."))
  }
  
  #---------------------------------------------------------------------------
  # Calculate and compare network properties
  
  if (!is.null(seed)) set.seed(seed)
  
  if (permTest & verbose) message("Calculate network properties ... ",
                                  appendLF = FALSE)
  
  props <- .calcDiffProps(adja1 = adja1, adja2 = adja2,
                          dissMat1 = dissMat1, dissMat2 = dissMat2,
                          assoMat1 = assoMat1, assoMat2 = assoMat2,
                          avDissIgnoreInf = parNA$avDissIgnoreInf,
                          sPathNorm = parNA$sPathNorm,
                          sPathAlgo = parNA$sPathAlgo,
                          connectivity = parNA$connectivity,
                          normNatConnect = parNA$normNatConnect,
                          weighted = parNC$weighted,
                          clustMethod = parNA$clustMethod,
                          clustPar = parNA$clustPar,
                          clustPar2 = parNA$clustPar2,
                          weightClustCoef = parNA$weightClustCoef,
                          hubPar = parNA$hubPar,
                          hubQuant = parNA$hubQuant,
                          jaccQuant = jaccQuant,
                          lnormFit = lnormFit,
                          weightDeg = parNA$weightDeg,
                          normDeg = parNA$normDeg,
                          normBetw = parNA$normBetw,
                          normClose = parNA$normClose,
                          centrLCC = parNA$centrLCC,
                          testRand = testRand,
                          nPermRand = nPermRand,
                          gcd = gcd, gcdOrb = gcdOrb)
  
  if (permTest & verbose) message("Done.")
  
  callArgs <- argsIn
  callArgs$x <- NULL
  
  output <- list(jaccDeg = props$jaccDeg,
                 jaccBetw = props$jaccBetw,
                 jaccClose = props$jaccClose,
                 jaccEigen = props$jaccEigen,
                 jaccHub = props$jaccHub,
                 randInd = props$randInd,
                 randIndLCC = props$randIndLCC,
                 gcd = props$gcd,
                 gcdLCC = props$gcdLCC,
                 diffGlobal = props$diffsGlobal,
                 diffGlobalLCC = props$diffsGlobalLCC,
                 diffCentr = props$diffsCentr,
                 properties = props$props,
                 propertiesLCC = props$propsLCC,
                 countMatrices = list(count1 = count1,
                                      count2 = count2),
                 assoMatrices = list(assoMat1 = assoMat1,
                                     assoMat2 = assoMat2),
                 dissMatrices = list(dissMat1 = dissMat1,
                                     dissMat2 = dissMat2),
                 adjaMatrices = list(adja1 = adja1,
                                     adja2 = adja2),
                 groups = list(group1 = xgroups[1],
                               group2 = xgroups[2]),
                 paramsProperties = x$paramsProperties,
                 call = match.call(), 
                 callArgs = callArgs)
  
  #-----------------------------------------------------------------------------
  # Generate test statistics for the permuted data
  
  if (permTest) {
    
    if (!is.null(seed)) set.seed(seed)
    
    if (assoType == "dissimilarity") {
      n1 <- ncol(count1)
      n2 <- ncol(count2)
      n <- n1 + n2
      xbind <- cbind(count1, count2)
      
    } else {
      if (parNC$jointPrepro) {
        n1 <- nrow(count_norm1)
        n2 <- nrow(count_norm2)
        
        xbind <- rbind(count_norm1, count_norm2)
        
      } else {
        n1 <- nrow(count1)
        n2 <- nrow(count2)
        
        xbind <- rbind(count1, count2)
      }
      
      n <- n1 + n2
    }
    
    
    nVar = ncol(adja1)
    
    #---------------------------------------------------------------------------
    # Load permutation association matrices
    
    if (!is.null(fileLoadAssoPerm)) {
      
      if (storeAssoPerm && identical(fileLoadAssoPerm, fileStoreAssoPerm)) {
        storeAssoPerm <- FALSE
      }
      
    } else if (!is.null(fileLoadCountsPerm)) {
      
      if (storeCountsPerm && identical(fileLoadCountsPerm, 
                                       fileStoreCountsPerm)) {
        storeCountsPerm <- FALSE
      }
      
    } else {
      perm_group_mat <- .getPermGroupMat(n1 = n1, n2 = n2, n = n,
                                         nPerm = nPerm,
                                         matchDesign = matchDesign)
    }
    
    #-----------------
    # Store permutation count matrices
    
    if (storeCountsPerm) {
      fmat_counts1 <- fm.create(filenamebase = fileStoreCountsPerm[1], 
                                nrow = (n1 * nPerm), ncol = nVar)
      fmat_counts2 <- fm.create(filenamebase = fileStoreCountsPerm[2], 
                                nrow = (n2 * nPerm), ncol = nVar)
      
      if (verbose) {
        message("Files '", 
                paste0(fileStoreCountsPerm[1], ".bmat, "),
                paste0(fileStoreCountsPerm[1], ".desc.txt, \n  "),
                paste0(fileStoreCountsPerm[2], ".bmat, and "),
                paste0(fileStoreCountsPerm[2], ".desc.txt created. "))
      }
      
      close(fmat_counts1)
      close(fmat_counts2)
    }
    
    #-----------------
    # Store permutation association matrices
    
    if (storeAssoPerm) {
      fmat = fm.create(filenamebase = fileStoreAssoPerm, 
                       nrow = (nVar * nPerm), ncol = (2 * nVar))
      
      if (verbose) {
        message("Files '", 
                paste0(fileStoreAssoPerm, ".bmat and "),
                paste0(fileStoreAssoPerm, ".desc.txt created. "))
      }
      
      close(fmat)
    }
    
    #---------------------------------------------------------------------------
    # Run permutation tests
    
    if (verbose) message("Execute permutation tests ... ")
    
    if (!is.null(seed)) {
      seeds <- sample.int(1e8, size = nPerm)
    } else {
      seeds <- NULL
    }
    
    if (cores > 1) {
      if (parallel::detectCores() < cores) cores <- parallel::detectCores()
      
      cl <- parallel::makeCluster(cores, outfile = "")
      
      doSNOW::registerDoSNOW(cl)
      
      '%do_or_dopar%' <- get('%dopar%')
      
    } else {
      '%do_or_dopar%' <- get('%do%')
    }
    
    if (verbose) {
      pb <- utils::txtProgressBar(0, nPerm, style=3)
      
      progress <- function(n) {
        utils::setTxtProgressBar(pb,n)
      }
      
      opts <- list(progress=progress)
    } else {
      opts <- list()
    }
    
    if (!is.null(logFile)) cat("", file=logFile, append=FALSE)
    
    p <- NULL
    
    propsPerm <- foreach(
      p = 1:nPerm,
      .packages = c("filematrix"),
      .export = c(
        ".calcAssociation",
        ".calcDiffProps",
        ".calcJaccard",
        ".calcProps",
        ".getOrbcounts",
        ".normCounts",
        ".scaleDiss",
        ".sparsify",
        ".transToDiss",
        ".transToSim",
        ".transToAdja",
        ".zeroTreat",
        "calcGCD",
        "calcGCM",
        "cclasso",
        "gcoda",
        "multAdjust"
      ),
      .options.snow = opts
      
    ) %do_or_dopar% {
      
      if (!is.null(logFile)) {
        cat(paste("iteration", p, "\n"), file = logFile, append = TRUE)
      }
      
      if (verbose) progress(p)
      
      if (!is.null(seed)) set.seed(seeds[p])
      
      if (!is.null(assoPerm)) {
        # Load permutation association matrices (old version)
        assoMat1.tmp <- assoPerm[[1]][[p]]
        assoMat2.tmp <- assoPerm[[2]][[p]]
        count1.tmp <- count2.tmp <- NULL
        
      } else if (!is.null(dissPerm)) {
        # Load permutation dissimilarity matrices (old version)
        assoMat1.tmp <- dissPerm[[1]][[p]]
        assoMat2.tmp <- dissPerm[[2]][[p]]
        count2.tmp <- count2.tmp <- NULL
        
      } else if (!is.null(fileLoadAssoPerm)) {
        fmat <- fm.open(filenamebase = fileLoadAssoPerm, readonly = TRUE)
        
        # Load permutation asso/diss matrices
        assoMat1.tmp <- fmat[(p - 1) * nVar + (1:nVar), 1:nVar]
        assoMat2.tmp <- fmat[(p - 1) * nVar + (1:nVar), nVar + (1:nVar)]
        
        dimnames(assoMat1.tmp) <- dimnames(assoMat1)
        dimnames(assoMat2.tmp) <- dimnames(assoMat2)
        
        count1.tmp <- count2.tmp <- NULL
        
        close(fmat)
        
      } else {
        if (!is.null(fileLoadCountsPerm)) {
          fmat_counts1 <- fm.open(filenamebase = fileLoadCountsPerm[1],
                                  readonly = TRUE)
          
          fmat_counts2 <- fm.open(filenamebase =  fileLoadCountsPerm[2],
                                  readonly = TRUE)
          
          # load permutation count matrices
          count1.tmp <- fmat_counts1[(p - 1) * n1 + (1:n1), 1:nVar]
          
          count2.tmp <- fmat_counts2[(p - 1) * n2 + (1:n2), 1:nVar]
          
          close(fmat_counts1)
          close(fmat_counts2)
          
        } else {
          # Generate permutation count matrices
          if (assoType == "dissimilarity") {
            count1.tmp <- xbind[, which(perm_group_mat[p,] == 1)]
            count2.tmp <- xbind[, which(perm_group_mat[p,] == 2)]
            
          } else {
            count1.tmp <- xbind[which(perm_group_mat[p,] == 1),]
            count2.tmp <- xbind[which(perm_group_mat[p,] == 2),]
          }
          
          if (!parNC$jointPrepro) {
            # Zero treatment and normalization necessary if two count matrices
            # were used for network construction or
            # dissimilarity network is created
            
            suppressMessages(
              count1.tmp <- .zeroTreat(countMat = count1.tmp,
                                       zeroMethod = parNC$zeroMethod,
                                       zeroParam = parNC$zeroPar,
                                       needfrac = parNC$needfrac,
                                       needint = parNC$needint,
                                       verbose = FALSE)
            )
            
            suppressMessages(
              count2.tmp <- .zeroTreat(countMat = count2.tmp,
                                       zeroMethod = parNC$zeroMethod,
                                       zeroParam = parNC$zeroPar,
                                       needfrac = parNC$needfrac,
                                       needint = parNC$needint,
                                       verbose = FALSE)
            )
            
            suppressMessages(
              count1.tmp <- .normCounts(countMat = count1.tmp,
                                        normMethod = parNC$normMethod,
                                        normParam = parNC$normPar,
                                        zeroMethod = parNC$zeroMethod,
                                        needfrac = parNC$needfrac,
                                        verbose = FALSE)
            )
            
            suppressMessages(
              count2.tmp <- .normCounts(countMat = count2.tmp,
                                        normMethod = parNC$normMethod,
                                        normParam = parNC$normPar,
                                        zeroMethod = parNC$zeroMethod,
                                        needfrac = parNC$needfrac,
                                        verbose = FALSE)
            )
          }
          
          if (storeCountsPerm) {
            # Store permutation count matrices
            fmat_counts1 <- fm.open(filenamebase = fileStoreCountsPerm[1])
            
            fmat_counts2 <- fm.open(filenamebase = fileStoreCountsPerm[2])
            
            fmat_counts1[(p - 1) * n1 + (1:n1),  1:nVar] <- count1.tmp
            fmat_counts2[(p - 1) * n2 + (1:n2),  1:nVar] <- count2.tmp
            
            close(fmat_counts1)
            close(fmat_counts2)
          }
        }
        
        assoMat1.tmp <- .calcAssociation(count1.tmp,
                                         measure = parNC$measure,
                                         measurePar = parNC$measurePar,
                                         verbose = FALSE)$assoMat
        
        assoMat2.tmp <- .calcAssociation(count2.tmp,
                                         measure = parNC$measure,
                                         measurePar = parNC$measurePar,
                                         verbose = FALSE)$assoMat
        
        if (storeAssoPerm) {
          fmat <- fm.open(filenamebase = fileStoreAssoPerm)
          
          fmat[(p - 1) * nVar + (1:nVar), 1:nVar] <- assoMat1.tmp
          fmat[(p - 1) * nVar + (1:nVar), nVar + (1:nVar)] <- assoMat2.tmp
          
          close(fmat)
        }
      }
      
      #----------------------------------------------------
      
      if (distNet && parNC$scaleDiss) {
        assoMat1.tmp <- .scaleDiss(assoMat1.tmp)
        assoMat2.tmp <- .scaleDiss(assoMat1.tmp)
      }
      
      #----------------------------------------------------
      # Sparsification and transformation
      
      if (parNC$sparsMethod == "softThreshold") {
        if (length(parNC$softThreshPower) < 2) {
          power1 <- power2 <- parNC$softThreshPower
        } else {
          power1 <- parNC$softThreshPower[1]
          power2 <- parNC$softThreshPower[2]
        }
        
        if (length(parNC$softThreshCut) < 2) {
          stcut1 <- stcut2 <- parNC$softThreshCut
        } else {
          stcut1 <- parNC$softThreshCut[1]
          stcut2 <- parNC$softThreshCut[2]
        }
      }
      
      sparsReslt <- .sparsify(assoMat = assoMat1.tmp,
                              countMat = count1.tmp,
                              sampleSize = n1,
                              measure = parNC$measure,
                              measurePar = parNC$measurePar,
                              assoType = assoType,
                              sparsMethod = parNC$sparsMethod,
                              thresh = parNC$thresh[1],
                              alpha = parNC$alpha[1],
                              adjust = parNC$adjust,
                              lfdrThresh = parNC$lfdrThresh,
                              trueNullMethod = parNC$trueNullMethod,
                              nboot = parNC$nboot,
                              softThreshType = parNC$softThreshType,
                              softThreshPower = power1,
                              softThreshCut = stcut1,
                              kNeighbor = parNC$kNeighbor,
                              knnMutual = parNC$knnMutual,
                              cores = 1L,
                              verbose = FALSE)
      
      if (distNet) {
        dissMat1.tmp <- sparsReslt$assoNew
        assoMat1.tmp <- NULL
        
      } else {
        assoMat1.tmp <- sparsReslt$assoNew
        dissMat1.tmp <- .transToDiss(x = assoMat1.tmp,
                                     dissFunc = parNC$dissFunc,
                                     dissFuncPar = parNC$dissFuncPar)
      }
      
      simMat1.tmp <- .transToSim(x = dissMat1.tmp,
                                 simFunc = parNC$simFunc,
                                 simFuncPar = parNC$simFuncPar)
      
      adja1.tmp <- .transToAdja(x = simMat1.tmp, weighted = parNC$weighted)
      
      # Network 2
      sparsReslt <- .sparsify(assoMat = assoMat2.tmp,
                              countMat = count2.tmp,
                              sampleSize = n2,
                              measure = parNC$measure,
                              measurePar = parNC$measurePar,
                              assoType = assoType,
                              sparsMethod = parNC$sparsMethod,
                              thresh = parNC$thresh[2],
                              alpha = parNC$alpha[2],
                              adjust = parNC$adjust,
                              lfdrThresh = parNC$lfdrThresh,
                              trueNullMethod = parNC$trueNullMethod,
                              nboot = parNC$nboot,
                              softThreshType = parNC$softThreshType,
                              softThreshPower = power2,
                              softThreshCut = stcut2,
                              kNeighbor = parNC$kNeighbor,
                              knnMutual = parNC$knnMutual,
                              cores = 1L,
                              verbose = FALSE)
      
      if (distNet) {
        dissMat2.tmp <- sparsReslt$assoNew
        assoMat2.tmp <- NULL
        
      } else {
        assoMat2.tmp <- sparsReslt$assoNew
        
        dissMat2.tmp <- .transToDiss(x = assoMat2.tmp,
                                     dissFunc = parNC$dissFunc,
                                     dissFuncPar = parNC$dissFuncPar)
      }
      
      simMat2.tmp <- .transToSim(x = dissMat2.tmp,
                                 simFunc = parNC$simFunc,
                                 simFuncPar = parNC$simFuncPar)
      
      adja2.tmp <- .transToAdja(x = simMat2.tmp, weighted = parNC$weighted)
      
      dimnames(adja1.tmp) <- dimnames(adja1)
      dimnames(adja2.tmp) <- dimnames(adja2)
      dimnames(assoMat1.tmp) <- dimnames(assoMat1)
      dimnames(assoMat2.tmp) <- dimnames(assoMat2)
      dimnames(dissMat1.tmp) <- dimnames(dissMat1)
      dimnames(dissMat2.tmp) <- dimnames(dissMat2)
      
      #----------------------------------------------------
      # Compute network properties
      prop.tmp <- .calcDiffProps(adja1 = adja1.tmp,
                                 adja2 = adja2.tmp,
                                 dissMat1 = dissMat1.tmp,
                                 dissMat2 = dissMat2.tmp,
                                 assoMat1 = assoMat1.tmp,
                                 assoMat2 = assoMat2.tmp,
                                 avDissIgnoreInf = parNA$avDissIgnoreInf,
                                 sPathNorm = parNA$sPathNorm,
                                 sPathAlgo = parNA$sPathAlgo,
                                 connectivity = parNA$connectivity,
                                 normNatConnect = parNA$normNatConnect,
                                 weighted = parNC$weighted,
                                 clustMethod = parNA$clustMethod,
                                 clustPar = parNA$clustPar,
                                 clustPar2 = parNA$clustPar2,
                                 weightClustCoef = parNA$weightClustCoef,
                                 hubPar = parNA$hubPar,
                                 hubQuant = parNA$hubQuant,
                                 jaccQuant = jaccQuant,
                                 lnormFit = lnormFit,
                                 weightDeg = parNA$weightDeg,
                                 normDeg = parNA$normDeg,
                                 normBetw = parNA$normBetw,
                                 normClose = parNA$normClose,
                                 centrLCC = parNA$centrLCC,
                                 nPermRand = nPermRand,
                                 testJacc = FALSE,
                                 testRand = FALSE,
                                 gcd = gcd,
                                 gcdOrb = gcdOrb)
      
      out <- list(diffsGlobal = NULL,
                  diffsGlobalLCC = NULL,
                  absDiffsCentr = NULL)
      
      for (i in c("diffavDiss",
                  "diffavPath",
                  "diffDensity",
                  "diffVertConnect",
                  "diffEdgeConnect",
                  "diffNatConnect",
                  "diffPEP",
                  "diffClustCoef",
                  "diffModul")) {
        
        out$diffsGlobal[[i]] <- prop.tmp$diffsGlobal[[i]]
        out$diffsGlobalLCC[[i]] <- prop.tmp$diffsGlobalLCC[[i]]
      }
      
      out$diffsGlobal[["diffnComp"]] <- 
        prop.tmp$diffsGlobal$diffnComp
      
      out$diffsGlobalLCC[["difflccSize"]] <- 
        prop.tmp$diffsGlobalLC$difflccSize
      
      out$diffsGlobalLCC[["difflccSizeRel"]] <- 
        prop.tmp$diffsGlobalLC$difflccSizeRel
      
      out$absDiffsCentr <- prop.tmp$absDiffsCentr
      
      out$props <- prop.tmp$props
      out$propsLCC <- prop.tmp$propsLCC
      
      out$gcd <- prop.tmp$gcd$gcd
      out$gcdLCC <- prop.tmp$gcdLCC$gcd
      
      out
    }
    
    if (verbose) {
      # close progress bar
      close(pb)  
      if (cores > 1) {
        # stop cluster
        message("Stopping socket cluster ... ", appendLF = FALSE)
      }
    }
    
    if (cores > 1) parallel::stopCluster(cl)
    
    if (verbose) {
      message("Done.")
    }
    
    
    if (verbose) {
      message("Calculating p-values ... ", appendLF = FALSE)
    }
    
    #---------------------------------------------------------------------------
    # Create matrices with differences
    
    # Matrices for differences in global properties
    
    globNames <- c("avDiss", "avPath", "Density", "VertConnect", "EdgeConnect",
                   "NatConnect", "PEP", "ClustCoef", "Modul")
    globNamesDiff <- paste0("diff", globNames)
    
    namesWhole <- c("diffnComp", globNamesDiff)
    namesLCC <- c("difflccSize", "difflccSizeRel",
                  globNamesDiff)
    
    permDiffsGlobal <- matrix(0, nrow = nPerm, ncol = length(namesWhole))
    permDiffsGlobal_lcc <- matrix(0, nrow = nPerm, ncol = length(namesLCC))
    
    colnames(permDiffsGlobal) <- namesWhole
    colnames(permDiffsGlobal_lcc) <- namesLCC
    
    #----------------------------------------------
    # Matrices for differences in centralities
    
    absDiffsPermDeg <- absDiffsPermBetw <-
      absDiffsPermClose <- absDiffsPermEigen <-
      permDeg1 <- permDeg2 <- permBetw1 <- permBetw2 <-
      permClose1 <- permClose2 <- permEigen1 <- permEigen2 <-
      matrix(0, nrow = nPerm, ncol = ncol(adja1))
    
    #----------------------------------------------
    for (b in 1:nPerm) {
      # Store differences in global properties
      for (i in 1:9) {
        permDiffsGlobal[b,globNamesDiff[i]] <-
          as.numeric(propsPerm[[b]]$diffsGlobal[globNamesDiff[i]])
        
        permDiffsGlobal_lcc[b,globNamesDiff[i]] <-
          as.numeric(propsPerm[[b]]$diffsGlobalLC[globNamesDiff[i]])
      }
      
      permDiffsGlobal[b, "diffnComp"] <-
        as.numeric(propsPerm[[b]]$diffsGlobal["diffnComp"])
      
      permDiffsGlobal_lcc[b, "difflccSize"] <- 
        as.numeric(propsPerm[[b]]$diffsGlobalLCC["difflccSize"])
      
      permDiffsGlobal_lcc[b, "difflccSizeRel"] <- 
        as.numeric(propsPerm[[b]]$diffsGlobalLCC["difflccSizeRel"])
      
      # Store differences in centralities
      absDiffsPermDeg[b,]   <- propsPerm[[b]]$absDiffsCentr$absDiffDeg
      absDiffsPermBetw[b,]  <- propsPerm[[b]]$absDiffsCentr$absDiffBetw
      absDiffsPermClose[b,] <- propsPerm[[b]]$absDiffsCentr$absDiffClose
      absDiffsPermEigen[b,] <- propsPerm[[b]]$absDiffsCentr$absDiffEigen
      
      permDeg1[b, ]  <- propsPerm[[b]]$props$deg1
      permDeg2[b, ]  <- propsPerm[[b]]$props$deg2
      permBetw1[b, ]  <- propsPerm[[b]]$props$betw1
      permBetw2[b, ]  <- propsPerm[[b]]$props$betw2
      permClose1[b, ] <- propsPerm[[b]]$props$close1
      permClose2[b, ] <- propsPerm[[b]]$props$close2
      permEigen1[b, ] <- propsPerm[[b]]$props$eigen1
      permEigen2[b, ] <- propsPerm[[b]]$props$eigen2
    }
    
    # Save as list
    permDiffsCentr <- list(degree = absDiffsPermDeg,
                           between = absDiffsPermBetw,
                           close = absDiffsPermClose,
                           eigen = absDiffsPermEigen)
    
    permPropsCentr1 <- list(degree = permDeg1, 
                            between = permBetw1,
                            close = permClose1,
                            eigen = permEigen1)
    
    permPropsCentr2 <- list(degree = permDeg2, 
                            between = permBetw2,
                            close = permClose2,
                            eigen = permEigen2)
    
    #---------------------------------------------------------------------------
    # Create matrices for global properties of the permuted data
    
    permPropsGlobal1 <- matrix(0, nrow = nPerm, ncol = 10)
    permPropsGlobal1_lcc <- matrix(0, nrow = nPerm, ncol = 11)
    
    permPropsGlobal2 <- matrix(0, nrow = nPerm, ncol = 10)
    permPropsGlobal2_lcc <- matrix(0, nrow = nPerm, ncol = 11)
    
    propnames <- c("avDiss", "avPath", "Density", "VertConnect", 
                   "EdgeConnect", "NatConnect", "PEP", "ClustCoef", 
                   "Modul")
    propnames2 <- c("avDiss", "avPath", "density", "vertConnect", 
                    "edgeConnect", "natConnect", "pep", "clustCoef", 
                    "modularity")
    
    colnames(permPropsGlobal1) <- c("nComp", propnames)
    colnames(permPropsGlobal2) <- c("nComp", propnames)
    
    colnames(permPropsGlobal1_lcc) <- c("lccSize", "lccSizeRel", propnames)
    colnames(permPropsGlobal2_lcc) <- c("lccSize", "lccSizeRel", propnames)
    
    for (i in 1:9) {
      for (b in 1:nPerm) {
        permPropsGlobal1[b,i] <- 
          as.numeric(propsPerm[[b]]$props[paste0(propnames2[i], 1)])
        
        permPropsGlobal2[b,i] <- 
          as.numeric(propsPerm[[b]]$props[paste0(propnames2[i], 2)])
        
        permPropsGlobal1_lcc[b,i] <- 
          as.numeric(propsPerm[[b]]$propsLCC[paste0(propnames2[i], 1)])
        
        permPropsGlobal2_lcc[b,i] <- 
          as.numeric(propsPerm[[b]]$propsLCC[paste0(propnames2[i], 2)])
      }
    }
    
    
    for (b in 1:nPerm) {
      permPropsGlobal1[b, "nComp"] <- 
        as.numeric(propsPerm[[b]]$props["nComp1"])
      
      permPropsGlobal2[b, "nComp"] <- 
        as.numeric(propsPerm[[b]]$props["nComp2"])
      
      permPropsGlobal1_lcc[b, "lccSize"] <- 
        as.numeric(propsPerm[[b]]$propsLCC["lccSize1"])
      
      permPropsGlobal2_lcc[b, "lccSize"] <- 
        as.numeric(propsPerm[[b]]$propsLCC["lccSize2"])
      
      permPropsGlobal1_lcc[b, "lccSizeRel"] <- 
        as.numeric(propsPerm[[b]]$propsLCC["lccSizeRel1"])
      
      permPropsGlobal2_lcc[b, "lccSizeRel"] <- 
        as.numeric(propsPerm[[b]]$propsLCC["lccSizeRel2"])
    }
    
    #---------------------------------------------------------------------------
    # Store GCD values
    
    if (gcd) {
      gcdPerm <- gcdPermLCC <- numeric(nPerm)
      
      for (b in 1:nPerm) {
        gcdPerm[b] <- propsPerm[[b]]$gcd
        gcdPermLCC[b] <- propsPerm[[b]]$gcdLCC
      }
    }
    
    #---------------------------------------------------------------------------
    # Compute p-values
    
    # Define whether permutation test is exact or approximative
    if (is.null(x$input$matchDesign)) {
      if (nPerm == choose(n, n1)) {
        exact <- TRUE
      } else {
        exact <- FALSE
      }
    } else {
      if (nPerm == .getMaxCombMatch(matchDesign = x$input$matchDesign, n = n)) {
        exact <- TRUE
      } else {
        exact <- FALSE
      }
    }
    
    #------------------------------
    # P-values for the global properties
    
    pvalnames <- paste0("pval", globNames)
    
    pvalDiffGlobal <-  pvalDiffGlobalLCC <- list()
    
    pvalDiffGlobal[["pvalnComp"]] <- 
      .calcPermPval(tstat = props$diffsGlobal[["diffnComp"]],
                    tstatPerm = permDiffsGlobal[, "diffnComp"],
                    nPerm = nPerm, exact = exact)
    
    
    pvalDiffGlobalLCC[["pvallccSize"]] <-
      .calcPermPval(tstat = props$diffsGlobalLCC[["difflccSize"]],
                    tstatPerm = permDiffsGlobal_lcc[, "difflccSize"],
                    nPerm = nPerm, exact = exact)
    
    pvalDiffGlobalLCC[["pvallccSizeRel"]] <-
      .calcPermPval(tstat = props$diffsGlobalLCC[["difflccSizeRel"]],
                    tstatPerm = permDiffsGlobal_lcc[, "difflccSizeRel"],
                    nPerm = nPerm, exact = exact)
    
    for (i in seq_along(pvalnames)) {
      pvalDiffGlobal[[pvalnames[i]]] <-
        .calcPermPval(tstat = props$diffsGlobal[[globNamesDiff[i]]],
                      tstatPerm = permDiffsGlobal[, globNamesDiff[i]],
                      nPerm = nPerm, exact = exact)
      
      pvalDiffGlobalLCC[[pvalnames[i]]] <-
        .calcPermPval(tstat = props$diffsGlobalLCC[[globNamesDiff[i]]],
                      tstatPerm = permDiffsGlobal_lcc[, globNamesDiff[i]],
                      nPerm = nPerm, exact = exact)
    }
    
    #------------------------------
    # P-values for the centralities
    
    pvalDiffDeg <- sapply(1:ncol(adja1), function(i) {
      .calcPermPval(tstat = props$absDiffs$absDiffDeg[i],
                    tstatPerm = absDiffsPermDeg[, i],
                    nPerm = nPerm, exact = exact)})
    
    pvalDiffBetw <- sapply(1:ncol(adja1), function(i) {
      .calcPermPval(tstat = props$absDiffs$absDiffBetw[i],
                    tstatPerm = absDiffsPermBetw[, i],
                    nPerm = nPerm, exact = exact)})
    
    pvalDiffClose <- sapply(1:ncol(adja1), function(i) {
      .calcPermPval(tstat = props$absDiffs$absDiffClose[i],
                    tstatPerm = absDiffsPermClose[, i],
                    nPerm = nPerm, exact = exact)})
    
    pvalDiffEigen <- sapply(1:ncol(adja1), function(i) {
      .calcPermPval(tstat = props$absDiffs$absDiffEigen[i],
                    tstatPerm = absDiffsPermEigen[, i],
                    nPerm = nPerm, exact = exact)})
    
    names(pvalDiffDeg) <- names(pvalDiffBetw) <- 
      names(pvalDiffClose) <- names(pvalDiffEigen) <- colnames(adja1)
    
    #------------------------------
    # P-value for the GCD
    if (gcd) {
      pvalGCD <- .calcPermPval(props$gcd$gcd, gcdPerm,
                               nPerm = nPerm, exact = exact)
      
      pvalGCDLCC <- .calcPermPval(props$gcdLCC$gcd, gcdPermLCC,
                                  nPerm = nPerm, exact = exact)
    }
    #------------------------------
    
    if (verbose) message("Done.")
    
    if (verbose & adjust != "none") {
      message("Adjust for multiple testing using '", adjust, "' ... ",
              appendLF = FALSE)
    }
    
    # Adjust for multiple testing
    
    if (adjust == "adaptBH" && !requireNamespace("limma", quietly = TRUE)) {
      
      message("Installing missing package 'limma' ...")
      
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        utils::install.packages("BiocManager")
      }
      
      BiocManager::install("limma", dependencies = TRUE)
      message("Done.")
      
      message("Check whether installed package can be loaded ...")
      requireNamespace("limma")
      message("Done.")
    }
    
    pAdjustDiffDeg <- multAdjust(pvals = pvalDiffDeg, adjust = adjust,
                                 trueNullMethod = trueNullMethod,
                                 verbose = FALSE)
    
    pAdjustDiffBetw <- multAdjust(pvals = pvalDiffBetw, adjust = adjust,
                                  trueNullMethod = trueNullMethod,
                                  verbose = FALSE)
    
    pAdjustDiffClose <- multAdjust(pvals = pvalDiffClose, adjust = adjust,
                                   trueNullMethod = trueNullMethod,
                                   verbose = FALSE)
    
    pAdjustDiffEigen <- multAdjust(pvals = pvalDiffEigen, adjust = adjust,
                                   trueNullMethod = trueNullMethod,
                                   verbose = FALSE)
    
    if (verbose & adjust != "none") message("Done.")
    
    output$pvalDiffGlobal <- pvalDiffGlobal 
    
    output$pvalDiffGlobalLCC <- pvalDiffGlobalLCC
    
    output$pvalDiffCentr <- list(pvalDiffDeg = pvalDiffDeg,
                                 pvalDiffBetw = pvalDiffBetw,
                                 pvalDiffClose = pvalDiffClose,
                                 pvalDiffEigen = pvalDiffEigen)
    
    output$pvalDiffCentrAdjust <- list(pAdjustDiffDeg = pAdjustDiffDeg,
                                       pAdjustDiffBetw = pAdjustDiffBetw,
                                       pAdjustDiffClose = pAdjustDiffClose,
                                       pAdjustDiffEigen = pAdjustDiffEigen)
    
    if (returnPermProps) {
      output$permPropsGlobal1 <- permPropsGlobal1
      output$permPropsGlobal2 <- permPropsGlobal2
      output$permPropsGlobalLCC1 <- permPropsGlobal1_lcc
      output$permPropsGlobalLCC2 <- permPropsGlobal2_lcc
      output$permDiffGlobal <- permDiffsGlobal
      output$permDiffGlobalLCC <- permDiffsGlobal_lcc
    }
    
    if (returnPermCentr) {
      output$permPropsCentr1 <- permPropsCentr1
      output$permPropsCentr2 <- permPropsCentr2
      output$permDiffCentr <- permDiffsCentr
    }
    
    if (gcd) {
      output$gcd$pval <- pvalGCD
      output$gcd$gcdPerm <- gcdPerm
      
      output$gcdLCC$pval <- pvalGCDLCC
      output$gcdLCC$gcdPerm <- gcdPermLCC
      
      # Reorder
      output$gcd <- output$gcd[c("gcd", "pval", "gcdPerm", "ocount1",
                                 "ocount2", "gcm1", "gcm2")]
      
      output$gcdLCC <- output$gcdLCC[c("gcd", "pval", "gcdPerm", "ocount1",
                                       "ocount2", "gcm1", "gcm2")]
    }
  }
  
  class(output) <- "microNetComp"
  return(output)
}





# ===== End R/netCompare.R =====

# ===== Begin R/netCompare_methods.R =====

#' @title Summary Method for Objects of Class microNetComp
#' @description  The main results returned by \code{\link{netCompare}} are
#'   printed in a well-arranged format.
#'
#' @param object object of class \code{microNetComp} returned by 
#'   \code{\link{netCompare}}.
#' @param groupNames character vector with two elements giving the group names
#'   for the two networks. If \code{NULL}, the names are adopted
#'   from \code{object}.
#' @param showCentr character vector indicating which centrality measures
#'   should be included in the summary. Possible values are "all", "degree",
#'   "betweenness", "closeness", "eigenvector" and "none".
#' @param numbNodes integer indicating for how many nodes the centrality
#'   values shall be printed. Defaults to 10 meaning that the first 10 taxa
#'   with highest absolute group difference of the specific centrality
#'   measure are shown.
#' @param showGlobal logical. If \code{TRUE}, global network properties for the 
#'   whole network are printed.
#' @param showGlobalLCC logical. If \code{TRUE}, global network properties for 
#'   the largest connected component are printed. If the network is connected 
#'   (number of components is 1) the global properties are printed only once 
#'   (if one of the arguments \code{showGlobal} and \code{showGlobalLCC}) is 
#'   \code{TRUE}.
#' @param showJacc logical. If \code{TRUE}, the Jaccard index is printed.
#' @param showRand logical. If \code{TRUE}, the adjusted Rand index (if 
#'   existent) is returned. 
#' @param showGCD logical. If \code{TRUE}, the Graphlet Correlation Distance 
#'   (if existent) is printed.
#' @param pAdjust logical. The permutation p-values (if existent) are adjusted 
#'   if \code{TRUE} (default) and not adjusted if \code{FALSE}.
#' @param digits integer giving the number of decimal places to which the 
#'   results are rounded. Defaults to 3L. 
#' @param digitsPval integer giving the number of decimal places to which the 
#'   p-values are rounded. Defaults to 6L.
#' @param ... not used.
#'
#' @seealso \code{\link{netCompare}}
#'
#' @method summary microNetComp
#' @rdname summarize.microNetComp
#' @export

summary.microNetComp <- function(object, 
                                 groupNames = NULL, 
                                 showCentr = "all", 
                                 numbNodes = 10L, 
                                 showGlobal = TRUE,
                                 showGlobalLCC = TRUE,
                                 showJacc = TRUE,
                                 showRand = TRUE,
                                 showGCD = TRUE,
                                 pAdjust = TRUE,
                                 digits = 3L, 
                                 digitsPval = 6L,
                                 ...) {
  
  #-----------------------------------------------------------------------------
  # Check input arguments
  
  if (!inherits(object, "microNetComp")) {
    stop('"object" must be of class "microNetComp".')
  }
  
  showCentr <- match.arg(showCentr, choices = c("all", "none", "degree", 
                                                "betweenness", "closeness", 
                                                "eigenvector"),
                         several.ok = TRUE)
  
  if ("none" %in% showCentr) stopifnot(length(showCentr) == 1)
  
  stopifnot(is.logical(showGlobal))
  stopifnot(is.logical(showGlobalLCC))
  stopifnot(is.logical(showJacc))
  stopifnot(is.logical(showRand))
  stopifnot(is.logical(showGCD))
  stopifnot(is.logical(pAdjust))
  
  stopifnot(is.numeric(numbNodes))
  numbNodes <- as.integer(numbNodes)
  stopifnot(numbNodes >= 1)
  numbNodes <- min(numbNodes, length(object$diffCentr$diffDeg))
  
  stopifnot(is.numeric(digits))
  digits <- as.integer(digits)
  
  stopifnot(is.numeric(digitsPval))
  digitsPval <- as.integer(digitsPval)
  
  if (is.null(groupNames)) {
    group1 <- paste0("group '" , object$groups$group1, "'")
    group2 <- paste0("group '" , object$groups$group2, "'")
    
  } else {
    if (!length(groupNames) == 2) {
      stop('Length of "groupNames" must be 2.')
    }
    group1 <- groupNames[1]
    group2 <- groupNames[2]
  }
  
  #=============================================================================
  # Jaccard index
  
  if (showJacc) {
    jacc <- numeric(5)
    p.greater <- p.less <- numeric(5)
    sig.greater <- sig.less <- character(5)
    
    tmp <- c("jaccDeg", "jaccBetw", "jaccClose", "jaccEigen", "jaccHub")
    
    for (i in 1:5) {
      jacc[i] <- round(object[[tmp[i]]]["jacc"], digits)
      
      p.greater[i] <- round(object[[tmp[i]]]["p.greater"], digitsPval)
      
      p.less[i] <- round(object[[tmp[i]]]["p.less"], digitsPval)
      
      sig.greater[i] <- .getSigCode(p.greater[i])
      
      sig.less[i] <- .getSigCode(p.less[i])
      
    }
    
    jaccmat <- data.frame(jacc, p.less, sig.less, p.greater, sig.greater)
    
    rownames(jaccmat) <- c("degree", "betweenness centr.", "closeness centr.", 
                           "eigenvec. centr.", "hub taxa")
    
    colnames(jaccmat) <- c("Jacc", "  P(<=Jacc)", "   ", "P(>=Jacc)", "  ")
    
  } else {
    jaccmat <- NULL
  }
  
  #=============================================================================
  # Rand index
  
  if (showRand) {
    rand <- matrix(0, nrow = 1, ncol = 2,
                   dimnames = list("", c("ARI", "      p-value")))
    rand <- as.data.frame(rand)
    
    rand[1,1] <- round(object$randInd[1], digits)
    rand[1,2] <- round(object$randInd[2], digitsPval)
    
    if (is.na(object$randInd[2])) {
      # no p-value computed
      rand <- matrix(0, nrow = 1, ncol = 2,
                     dimnames = list("ARI", 
                                     c("wholeNet", "      LCC")))
      rand <- as.data.frame(rand)
      
      rand[1, 1] <- round(object$randInd[1], digits)
      rand[1, 2] <- round(object$randIndLCC[1], digits)
      
    } else {
      rand <- matrix(0, nrow = 2, ncol = 2,
                     dimnames = list(c("ARI", "p-value"),
                                     c("wholeNet", "      LCC")))
      rand <- as.data.frame(rand)
      
      rand[1, 1] <- round(object$randInd[1], digits)
      rand[1, 2] <- round(object$randIndLCC[1], digits)
      rand[2, 1] <- round(object$randInd[2], digitsPval)
      rand[2, 2] <- round(object$randIndLCC[2], digitsPval)
    }
  } else {
    rand <- NULL
  }
  
  #=============================================================================
  # Graphlet Correlation Distance

  if (showGCD & !is.null(object$gcd)) {
    if (is.null(object$gcd$pval)) {
      gcd <- matrix(0, nrow = 1, ncol = 2,
                    dimnames = list("GCD", 
                                    c("wholeNet", "      LCC")))
      gcd <- as.data.frame(gcd)
      
      gcd[1, 1] <- round(object$gcd$gcd, digits)
      gcd[1, 2] <- round(object$gcdLCC$gcd, digits)
      
    } else {
      gcd <- matrix(0, nrow = 2, ncol = 4,
                    dimnames = list(c("GCD", "p-value"), 
                                    c("wholeNet", " ", 
                                      "      LCC", " ")))
      gcd <- as.data.frame(gcd)
      
      gcd[1, 1] <- round(object$gcd$gcd, digits)
      gcd[1, 2] <- " "
      gcd[1, 3] <- round(object$gcdLCC$gcd, digits)
      gcd[1, 4] <- " "
      
      
      gcd[2, 1] <- round(object$gcd$pval, digitsPval)
      gcd[2, 2] <- .getSigCode(object$gcd$pval)
      gcd[2, 3] <- round(object$gcdLCC$pval, digitsPval)
      gcd[2, 4] <- .getSigCode(object$gcdLCC$pval)
      
    }



    
  } else {
    gcd <- NULL
  }
  
  #=============================================================================
  # Global network properties
  
  if (object$properties$nComp1 == 1 && object$properties$nComp1 == 1) {
    is_disconnected <- FALSE
  } else {
    is_disconnected <- TRUE
  }
  
  if (!showGlobal & !showGlobalLCC) {
    showGlob <- showGlobLCC <- FALSE
    
  } else if (!is_disconnected) {
    showGlob <- showGlobLCC <- TRUE
    
  } else {
    showGlob <- showGlobal
    showGlobLCC <- showGlobalLCC
  }
  
 
  # Check if p-values for global properties are given
  if (is.null(object$pvalDiffGlobal)) {
    showGlobPvals <- FALSE
  } else {
    showGlobPvals <- TRUE
  }
  
  #-----------------------------------------------------------------------------
  # Whole network
  
  if (showGlob) {
    glob_rnames <- c("Number of components", 
                     "Clustering coefficient",
                     "Modularity",
                     "Positive edge percentage",
                     "Edge density",
                     "Natural connectivity")
    
    glob_names <- c("nComp", "clustCoef", "modularity", "pep", "density", 
                    "natConnect")
    
    glob_names2 <- c("nComp", "ClustCoef", "Modul", "PEP", "Density", 
                     "NatConnect")
    
    if (is.na(object$properties$modularity1)) {
      # exclude modularity
      glob_rnames <- glob_rnames[-3]
      glob_names <- glob_names[-3]
      glob_names2 <- glob_names2[-3]
    } 

    if (showGlobPvals) {
      propdiffs <- matrix(0, nrow = length(glob_rnames), ncol = 5,
                          dimnames = list(glob_rnames,
                                          c(group1, paste0("  ",
                                                           group2),
                                            "   abs.diff.",
                                            "    p-value", " ")))
      propdiffs <- as.data.frame(propdiffs)
      
    } else {
      propdiffs <- matrix(0, nrow = length(glob_rnames), ncol = 3,
                          dimnames = list(glob_rnames,
                                          c(group1, paste0("  ",
                                                           group2),
                                            "   difference")))
      propdiffs <- as.data.frame(propdiffs)
    }
    
    for (i in 1:length(glob_names)) {
      propdiffs[i,1] <- 
        round(as.numeric(object$properties[paste0(glob_names[i], 1)]), 
              digits)
      
      propdiffs[i,2] <- 
        round(as.numeric(object$properties[paste0(glob_names[i],2)]), digits)
      
      propdiffs[i,3] <- 
        round(object$diffGlobal[[paste0("diff", glob_names2[i])]], digits)
      
      if (showGlobPvals) {
        propdiffs[i,4] <- 
          round(object$pvalDiffGlobal[[paste0("pval", glob_names2[i])]], 
                digitsPval)
        
        propdiffs[i,5] <- 
          .getSigCode(object$pvalDiffGlobal[[paste0("pval", glob_names2[i])]])
      }
    }
    
  } else {
    propdiffs <- NULL
  }
  
  #-----------------------------------------------------------------------------
  # LCC
  
  if (showGlobLCC) {
    glob_rnames_lcc <- c("Relative LCC size",
                         "Clustering coefficient",
                         "Modularity",
                         "Positive edge percentage",
                         "Edge density",
                         "Natural connectivity",
                         "Vertex connectivity",
                         "Edge connectivity",
                         "Average dissimilarity*",
                         "Average path length**")
    
    glob_names_lcc <-c("lccSizeRel",
                       "clustCoef",
                       "modularity",
                       "pep",
                       "density",
                       "natConnect",
                       "vertConnect",
                       "edgeConnect",
                       "avDiss",
                       "avPath")
    
    glob_names_lcc2 <- c("lccSizeRel",
                         "ClustCoef",
                         "Modul",
                         "PEP",
                         "Density",
                         "NatConnect",
                         "VertConnect",
                         "EdgeConnect",
                         "avDiss",
                         "avPath")
    
    
    if (is.na(object$properties$modularity1)) {
      # exclude modularity
      glob_rnames_lcc <- glob_rnames_lcc[-3]
      glob_names_lcc <- glob_names_lcc[-3]
      glob_names_lcc2 <- glob_names_lcc2[-3]
      
      if (is.na(object$propertiesLCC$vertConnect1)) {
        # exclude connectivity measures
        glob_rnames_lcc <- glob_rnames_lcc[-c(6, 7)]
        glob_names_lcc <- glob_names_lcc[-c(6, 7)]
        glob_names_lcc2 <- glob_names_lcc2[-c(6, 7)]
      } 
      
    } else if (is.na(object$propertiesLCC$vertConnect1)) {
      # exclude connectivity measures
      glob_rnames_lcc <- glob_rnames_lcc[-c(7, 8)]
      glob_names_lcc <- glob_names_lcc[-c(7, 8)]
      glob_names_lcc2 <- glob_names_lcc2[-c(7, 8)]
    }

    if (showGlobPvals) {
      propdiffs_lcc <- matrix(0, nrow = length(glob_rnames_lcc), 
                              ncol = 5,
                              dimnames = list(glob_rnames_lcc,
                                              c(group1, paste0("  ",
                                                               group2),
                                                "   abs.diff.",
                                                "    p-value", " ")))
      propdiffs_lcc <- as.data.frame(propdiffs_lcc)
      
    } else {
      propdiffs_lcc <- matrix(0, nrow = length(glob_rnames_lcc), 
                              ncol = 3,
                              dimnames = list(glob_rnames_lcc,
                                              c(group1, paste0("  ",
                                                               group2),
                                                "   difference")))
      propdiffs_lcc <- as.data.frame(propdiffs_lcc)
    }
    
    for (i in 1:length(glob_names_lcc)) {
      propdiffs_lcc[i, 1] <-
        round(as.numeric(object$propertiesLCC[paste0(glob_names_lcc[i], 1)]),
              digits)
      
      propdiffs_lcc[i, 2] <-
        round(as.numeric(object$propertiesLCC[paste0(glob_names_lcc[i], 2)]),
              digits)
      
      propdiffs_lcc[i, 3] <-
        round(object$diffGlobalLCC[[paste0("diff", glob_names_lcc2[i])]],
              digits)
      
      if (showGlobPvals) {
        propdiffs_lcc[i, 4] <-
          round(object$pvalDiffGlobalLCC[[paste0("pval", glob_names_lcc2[i])]],
                digitsPval)
        propdiffs_lcc[i, 5] <-
          .getSigCode(object$pvalDiffGlobalLCC[[paste0("pval",
                                                   glob_names_lcc2[i])]])
      }
    }
  } else {
    propdiffs_lcc <- NULL
  }
  
  #-----------------------------------------------------------------------------
  # Combine for connected networks (with only one component)
  
  if (!is_disconnected & showGlob) {
    propdiffs <- rbind(propdiffs[1, , drop = FALSE], 
                       propdiffs_lcc[-1, , drop = FALSE])
  } 
  
  #============================================================
  # centrality measures
  
  topProps <- NULL
  if (showCentr[1] != "none") {
    topDegNames <- names(sort(abs(object$diffCentr$diffDeg), 
                              decreasing = TRUE))[1:numbNodes]
    topBetwNames <- names(sort(abs(object$diffCentr$diffBetw), 
                               decreasing = TRUE))[1:numbNodes]
    topCloseNames <- names(sort(abs(object$diffCentr$diffClose), 
                                decreasing = TRUE))[1:numbNodes]
    topEigenNames <- names(sort(abs(object$diffCentr$diffEigen), 
                                decreasing = TRUE))[1:numbNodes]
    
    cols <- ifelse(is.null(object$pvalDiffCentr), 3, 5)
    if (cols == 3) {
      cnames <- c(group1, group2, "abs.diff.")
    } else {
      if (pAdjust) {
        cnames <- c(group1, group2, "abs.diff.", "adj.p-value", " ")
      } else {
        cnames <- c(group1, group2, "abs.diff.", "p-value", " ")
      }
      
    }
    
    # degree
    if (any(c("all", "degree") %in% showCentr)) {
      topDeg <- matrix(0, nrow = numbNodes, ncol = cols,
                       dimnames = list(topDegNames, cnames))
      topDeg <- as.data.frame(topDeg)
      
      topDeg[, 1] <-
        round(object$properties$deg1[topDegNames], digits)
      
      topDeg[, 2] <-
        round(object$properties$deg2[topDegNames], digits)
      
      topDeg[, 3] <-
        round(abs(object$diffCentr$diffDeg[topDegNames]), digits)
      
      if (cols == 5) {
        if (pAdjust) {
          topDeg[, 4] <-
            round(object$pvalDiffCentrAdjust$pAdjustDiffDeg[topDegNames],
                  digitsPval)
        } else {
          topDeg[, 4] <-
            round(object$pvalDiffCentr$pvalDiffDeg[topDegNames],
                  digitsPval)
        }
        topDeg[, 5] <-
          sapply(1:numbNodes, function(i) {
            .getSigCode(topDeg[, 4][i])
          })
      }
    } else {
      topDeg <- NULL
    }
    
    
    # betweenness centrality
    if (any(c("all", "betweenness") %in% showCentr)) {
      topBetw <- matrix(0,
                        nrow = numbNodes,
                        ncol = cols,
                        dimnames = list(topBetwNames, cnames))
      topBetw <- as.data.frame(topBetw)
      
      topBetw[, 1] <-
        round(object$properties$betw1[topBetwNames], digits)
      
      topBetw[, 2] <-
        round(object$properties$betw2[topBetwNames], digits)
      
      topBetw[, 3] <-
        round(abs(object$diffCentr$diffBetw[topBetwNames]), digits)
      
      if (cols == 5) {
        if (pAdjust) {
          topBetw[, 4] <-
            round(object$pvalDiffCentrAdjust$pAdjustDiffBetw[topBetwNames],
                  digitsPval)
          
        } else {
          topBetw[, 4] <-
            round(object$pvalDiffCentr$pvalDiffBetw[topBetwNames],
                  digitsPval)
          
        }
        topBetw[, 5] <- sapply(1:numbNodes, function(i) {
          .getSigCode(topBetw[, 4][i])
        })
      }
    } else {
      topBetw <- NULL
    }
    
    # closeness centrality
    if (any(c("all", "closeness") %in% showCentr)) {
      topClose <- matrix(0, nrow = numbNodes, ncol = cols,
                         dimnames = list(topCloseNames, cnames))
      topClose <- as.data.frame(topClose)
      
      topClose[, 1] <-
        round(object$properties$close1[topCloseNames], digits)
      
      topClose[, 2] <-
        round(object$properties$close2[topCloseNames], digits)
      
      topClose[, 3] <-
        round(abs(object$diffCentr$diffClose[topCloseNames]), digits)
      
      if (cols == 5) {
        if (pAdjust) {
          topClose[, 4] <-
            round(object$pvalDiffCentrAdjust$pAdjustDiffClose[topCloseNames],
                  digitsPval)
        } else {
          topClose[, 4] <-
            round(object$pvalDiffCentr$pvalDiffClose[topCloseNames],
                  digitsPval)
        }
        topClose[, 5] <- sapply(1:numbNodes, function(i) {
          .getSigCode(topClose[, 4][i])})
      }
    } else {
      topClose <- NULL
    }
    
    # eigenvector centrality
    if (any(c("all", "eigenvector") %in% showCentr)) {
      topEigen <- matrix(0, nrow = numbNodes, ncol = cols,
                         dimnames = list(topEigenNames, cnames))
      topEigen <- as.data.frame(topEigen)
      
      topEigen[, 1] <-
        round(object$properties$eigen1[topEigenNames], digits)
      
      topEigen[, 2] <-
        round(object$properties$eigen2[topEigenNames], digits)
      
      topEigen[, 3] <-
        round(abs(object$diffCentr$diffEigen[topEigenNames]), digits)
      
      if (cols == 5) {
        if (pAdjust) {
          topEigen[, 4] <-
            round(object$pvalDiffCentrAdjust$pAdjustDiffEigen[topEigenNames],
                  digitsPval)
        } else {
          topEigen[, 4] <-
            round(object$pvalDiffCentr$pvalDiffEigen[topEigenNames],
                  digitsPval)
        }
        topEigen[, 5] <-
          sapply(1:numbNodes, function(i) {
            .getSigCode(topEigen[, 4][i])
          })
      }
    } else {
      topEigen <- NULL
    }
    
    topProps <- list(topDeg = topDeg,
                     topBetw = topBetw,
                     topClose = topClose,
                     topEigen = topEigen)
  }
  
  out <- list(jaccmat = jaccmat,
              propdiffs = propdiffs,
              propdiffs_lcc = propdiffs_lcc,
              showGlobPvals = showGlobPvals,
              rand = rand,
              gcd = gcd,
              properties = object$properties,
              topProps = topProps,
              pvalDiffCentr = object$pvalDiffCentr,
              is_disconnected = is_disconnected,
              paramsProperties = object$paramsProperties,
              call = object$call,
              callArgs = object$callArgs)
  
  class(out) <- "summary.microNetComp"
  
  return(out)
}



#' @title Print Summary for objects of class \code{microNetComp}
#'
#' @param x object of class \code{summary.microNetComp} (returned by 
#'   \code{\link{summary.microNetComp}}).
#' @param ... not used.
#'
#' @method print summary.microNetComp
#'
#' @rdname summarize.microNetComp
#' @export
print.summary.microNetComp <- function(x, ...) {
  cat("\nComparison of Network Properties\n")
  cat("----------------------------------")
  
  cat("\nCALL: \n")
  dput(x$call, control = NULL)
  
  showGlob <- !(is.null(x$propdiffs) & is.null(x$propdiffs_lcc))
  
  if (showGlob) {
    cat("\n______________________________")
    cat("\nGlobal network properties\n")
    cat("`````````````````````````\n")
  }

  if (!is.null(x$propdiffs_lcc) & x$is_disconnected) {
    cat("Largest connected component (LCC):\n")
    print(x$propdiffs_lcc)
    cat("\n")
  }
  
  if (!is.null(x$propdiffs)) {
    cat("Whole network:\n")
    print(x$propdiffs)
  }
  
  if (showGlob) {
    cat("-----\n")
    
    if (x$showGlobPvals) {
      cat("p-values: one-tailed test with null hypothesis diff=0\n")
    }
    
    cat(" *: Dissimilarity = 1 - edge weight\n")
    
    if (x$paramsProperties$sPathNorm) {
      cat("**: Path length = Units with average dissimilarity\n")
    } else {
      cat("**: Path length = Sum of dissimilarities along the path\n")
    }
  }

  if (!is.null(x$jaccmat)) {
    cat("\n______________________________")
    cat("\nJaccard index (similarity betw. sets of most central nodes)\n")
    cat("```````````````````````````````````````````````````````````\n")
    print(x$jaccmat)
    cat("-----\n")
    cat("Jaccard index in [0,1] (1 indicates perfect agreement)\n")
  }

  if (!is.null(x$rand)) {
    cat("\n______________________________")
    cat("\nAdjusted Rand index (similarity betw. clusterings)\n")
    cat("``````````````````````````````````````````````````\n")
    print(x$rand)
    cat("-----\n")
    cat("ARI in [-1,1] with ARI=1: perfect agreement betw. clusterings
                   ARI=0: expected for two random clusterings\n")
    
    if (nrow(x$rand) == 2) {
      nPerm <- x$callArgs$nPermRand
      cat("p-value: permutation test (n=", nPerm, 
          ") with null hypothesis ARI=0\n", sep = "")
    }
  }
  
  if (!is.null(x$gcd)) {
    cat("\n______________________________")
    cat("\nGraphlet Correlation Distance\n")
    cat("`````````````````````````````\n")
    print(x$gcd)
    cat("-----\n")
    cat("GCD >= 0 (GCD=0 indicates perfect agreement between GCMs)\n")
    if (nrow(x$gcd) == 2) {
      cat("p-value: permutation test with null hypothesis GCD=0\n")
    }
  } 
  
  if (!is.null(x$topProps)) {
    cat("\n______________________________")
    if (x$is_disconnected && x$paramsProperties$centrLCC) {
      cat("\nCentrality measures")
      cat("\n- In decreasing order")
      cat("\n- Centrality of disconnected components is zero\n")
      cat("````````````````````````````````````````````````")
    } else {
      cat("\nCentrality measures")
      cat("\n- In decreasing order")
      cat("\n- Computed for the whole network\n")
      cat("````````````````````````````````````")
    }
    
    
    if (!is.null(x$topProps$topDeg)) {
      if (x$paramsProperties$weightDeg) {
        cat("\nDegree (weighted):\n")
      } else if (x$paramsProperties$normDeg) {
        cat("\nDegree (normalized):\n")
      } else {
        cat("\nDegree (unnormalized):\n")
      }
      print(x$topProps$topDeg)
    }
    
    if (!is.null(x$topProps$topBetw)) {
      if (x$paramsProperties$normBetw) {
        cat("\nBetweenness centrality (normalized):\n")
      } else {
        cat("\nBetweenness centrality (unnormalized):\n")
      }
      print(x$topProps$topBetw)
    }
    
    if (!is.null(x$topProps$topClose)) {
      if (x$paramsProperties$normBetw) {
        cat("\nCloseness centrality (normalized):\n")
      } else {
        cat("\nCloseness centrality (unnormalized):\n")
      }
      print(x$topProps$topClose)
    }
    
    if (!is.null(x$topProps$topEigen)) {
      if (x$paramsProperties$normBetw) {
        cat("\nEigenvector centrality (normalized):\n")
      } else {
        cat("\nEigenvector centrality (unnormalized):\n")
      }
      print(x$topProps$topEigen)
    }
    
  }
  
  cat("\n_________________________________________________________\n")
  cat("Significance codes: ***: 0.001, **: 0.01, *: 0.05, .: 0.1\n")
}

# ===== End R/netCompare_methods.R =====

# ===== Begin R/netConstruct.R =====

#' @title Constructing Networks for Microbiome Data
#'
#' @description Construct microbial association networks and dissimilarity-based 
#' networks (where nodes are subjects) from compositional count data.
#'   
#' @usage netConstruct(data,
#'              data2 = NULL,
#'              dataType = "counts",
#'              group = NULL,
#'              matchDesign = NULL,
#'              taxRank = NULL,
#'              
#'              # Association/dissimilarity measure:
#'              measure = "spieceasi",
#'              measurePar = NULL,
#'              
#'              # Preprocessing:
#'              jointPrepro = NULL,
#'              filtTax = "none",
#'              filtTaxPar = NULL,
#'              filtSamp = "none",
#'              filtSampPar = NULL,
#'              zeroMethod = "none",
#'              zeroPar = NULL,
#'              normMethod = "none",
#'              normPar = NULL,
#'              
#'              # Sparsification:
#'              sparsMethod = "t-test",
#'              thresh = 0.3,
#'              alpha = 0.05,
#'              adjust = "adaptBH",
#'              trueNullMethod = "convest",
#'              lfdrThresh = 0.2,
#'              nboot = 1000L,
#'              assoBoot = NULL,
#'              cores = 1L,
#'              logFile = "log.txt",
#'              softThreshType = "signed",
#'              softThreshPower = NULL,
#'              softThreshCut = 0.8,
#'              kNeighbor = 3L,
#'              knnMutual = FALSE,
#'              
#'              # Transformation:
#'              dissFunc = "signed",
#'              dissFuncPar = NULL,
#'              simFunc = NULL,
#'              simFuncPar = NULL,
#'              scaleDiss = TRUE,
#'              weighted = TRUE,
#'              
#'              # Further arguments:
#'              sampleSize = NULL,
#'              verbose = 2,
#'              seed = NULL
#'              )
#'
#' @details The object returned by \code{netConstruct} can either be passed to
#'   \code{\link{netAnalyze}} for network analysis, or to
#'   \code{\link{diffnet}} to construct a differential network from the
#'   estimated associations.
#'   \cr
#'   The function enables the construction of either a \strong{single network} 
#'   or \strong{two networks}. The latter can be compared using the function
#'   \code{\link{netCompare}}. 
#'   \cr\cr
#'   The network(s) can either be based on \strong{associations} (correlation,
#'   partial correlation / conditional dependence, proportionality) or 
#'   \strong{dissimilarities}. Several measures are available, respectively, 
#'   to estimate associations or dissimilarities using \code{netConstruct}. 
#'   Alternatively, a pre-generated association or dissimilarity matrix is 
#'   accepted as input to start the workflow (argument \code{dataType} must be 
#'   set appropriately). 
#'   Depending on the measure, network nodes are either taxa or subjects: 
#'   In association-based networks nodes are taxa, whereas in 
#'   dissimilarity-based networks nodes are subjects.
#'   \cr
#'   \cr
#'   In order to perform a \strong{network comparison}, the following options 
#'   for constructing two networks are available:
#'   \enumerate{
#'     \item Passing the combined count matrix to \code{data} and a group 
#'     vector to \code{group} (of length \code{nrow(data)} for association 
#'     networks and of length \code{ncol(data)} for dissimilarity-based 
#'     networks).
#'     \item Passing the count data for group 1 to \code{data} (matrix or
#'     phyloseq object) and the count data for group 2 to \code{data2} (matrix 
#'     or phyloseq object). For association networks, the column names must 
#'     match, and for dissimilarity networks the row names.
#'     \item Passing an association/dissimilarity matrix for group 1 to 
#'     \code{data} and an association/dissimilarity matrix for group 2 to 
#'     \code{data2}.
#'   }
#'   \cr
#'   \strong{Group labeling:}\cr 
#'   If two networks are generated, the network belonging to \code{data} 
#'   is always denoted by "group 1" and the network belonging to \code{data2} 
#'   by "group 2".\cr
#'   If a group vector is used for splitting the data into two groups, the group
#'   names are assigned according to the order of group levels. If \code{group}
#'   contains the levels 0 and 1, for instance, "group 1" is assigned to level 0
#'   and "group 2" is assigned to level 1. \cr
#'   In the network plot, group 1 is shown on the left and group 2 on the 
#'   right if not defined otherwise (see \code{\link{plot.microNetProps}}).
#'   \cr\cr
#'   \strong{Association measures}
#'   \tabular{ll}{
#'   Argument \tab Function\cr
#'   \code{"pearson"}\tab \code{\link[stats]{cor}} \cr
#'   \code{"spearman"}\tab \code{\link[stats]{cor}} \cr
#'   \code{"bicor"}\tab \code{\link[WGCNA]{bicor}} \cr
#'   \code{"sparcc"}\tab \code{\link[SpiecEasi]{sparcc}} \cr
#'   \code{"cclasso"}\tab \code{\link[NetCoMi]{cclasso}} \cr
#'   \code{"ccrepe"}\tab \code{\link[ccrepe]{ccrepe}} \cr
#'   \code{"spieceasi"}\tab \code{\link[SpiecEasi]{spiec.easi}} \cr
#'   \code{"spring"}\tab \code{\link[SPRING]{SPRING}} \cr
#'   \code{"gcoda"}\tab \code{\link[NetCoMi]{gcoda}} \cr
#'   \code{"propr"}\tab \code{\link[propr]{propr}}}
#'   \cr
#'   \strong{Dissimilarity measures}
#'   \tabular{lll}{
#'   Argument \tab Function \tab Measure\cr
#'   \code{"euclidean"} \tab \code{\link[vegan]{vegdist}} \tab
#'   Euclidean distance \cr
#'   \code{"bray"}\tab \code{\link[vegan]{vegdist}} \tab
#'   Bray-Curtis  dissimilarity \cr
#'   \code{"kld"}\tab \code{\link[LaplacesDemon]{KLD}} \tab
#'   Kullback-Leibler divergence \cr
#'   \code{"jeffrey"}\tab \code{\link[LaplacesDemon]{KLD}} \tab
#'   Jeffrey divergence\cr
#'   \code{"jsd"}\tab \code{\link[LaplacesDemon]{KLD}} \tab
#'   Jensen-Shannon divergence \cr
#'   \code{"ckld"}\tab \code{\link[base]{log}} \tab
#'   Compositional Kullback-Leibler divergence \cr
#'   \code{"aitchison"}\tab \code{\link[vegan]{vegdist}},
#'   \code{\link[robCompositions]{cenLR}}\tab
#'   Aitchison distance}
#'   Definitions:\cr
#'   \describe{
#'   \item{Kullback-Leibler divergence:}{Since KLD is not symmetric,
#'   0.5 * (KLD(p(x)||p(y)) + KLD(p(y)||p(x))) is returned.}
#'   \item{Jeffrey divergence:}{Jeff = KLD(p(x)||p(y)) + KLD(p(y)||p(x))}
#'   \item{Jensen-Shannon divergence:}{JSD = 0.5 KLD(P||M) + 0.5 KLD(Q||M),
#'   where P=p(x), Q=p(y), and M=0.5(P+Q).}
#'   \item{Compositional Kullback-Leibler divergence:}{cKLD(x,y) =
#'   p/2 * log(A(x/y) * A(y/x)), where A(x/y) is the arithmetic mean of the
#'   vector of ratios x/y.}
#'   \item{Aitchison distance:}{Euclidean distance of the clr-transformed data.}
#'   }\cr
#'   \strong{Methods for zero replacement}
#'   \tabular{lll}{
#'   Argument \tab Method \tab Function\cr
#'   \code{"none"} \tab No zero replacement (only available if no zero
#'   replacement is needed for the chosen normalization method and 
#'   association/dissimilarity measure).\tab -\cr
#'   \code{"pseudo"} \tab A pseudo count (defined by \code{pseudocount} as 
#'   optional element of \code{zeroPar}) is added to all counts. A unit zero 
#'   count is used by default.\tab -\cr
#'   \code{"pseudoZO"} \tab A pseudo count (defined by \code{pseudocount} as 
#'   optional element of \code{zeroPar}) is added to zero counts only. 
#'   A unit zero count is used by default.\tab -\cr
#'   \code{"multRepl"} \tab Multiplicative simple replacement \tab
#'  \code{\link[zCompositions:multRepl]{multRepl}}\cr
#'   \code{"alrEM"} \tab Modified EM alr-algorithm 
#'   \tab \code{\link[zCompositions:lrEM]{lrEM}}\cr
#'   \code{"bayesMult"} \tab Bayesian-multiplicative replacement\tab
#'   \code{\link[zCompositions:cmultRepl]{cmultRepl}}\cr
#'   }
#'   \strong{Normalization methods}
#'   \tabular{lll}{
#'   Argument \tab Method \tab Function\cr
#'   \code{"TSS"} \tab Total sum scaling \tab t(apply(countMat, 1, function(x)
#'   x/sum(x)))\cr
#'   \code{"CSS"} \tab Cumulative sum scaling \tab
#'   \code{\link[metagenomeSeq]{cumNormMat}}\cr
#'   \code{"COM"} \tab Common sum scaling \tab
#'   t(apply(countMat, 1, function(x) x * min(rowSums(countMat)) / sum(x)))\cr
#'   \code{"rarefy"} \tab Rarefying \tab \code{\link[vegan:rarefy]{rrarefy}}\cr
#'   \code{"VST"} \tab Variance stabilizing transformation\tab
#'   \code{\link[DESeq2]{varianceStabilizingTransformation}}\cr
#'   \code{"clr"} \tab Centered log-ratio transformation\tab
#'   \code{\link[SpiecEasi]{clr}}\cr
#'   \code{"mclr"} \tab Modified central log ratio transformation\tab
#'   \code{\link[SPRING]{mclr}}
#'   }
#'   These methods (except for rarefying) are described in
#'   \cite{Badri et al.(2020)}.
#'   \cr\cr
#'   \strong{Transformation methods}\cr
#'   Functions used for transforming associations into dissimilarities:
#'   \tabular{ll}{
#'   Argument \tab Function\cr
#'   \code{"signed"} \tab sqrt(0.5 * (1 - x))\cr
#'   \code{"unsigned"} \tab sqrt(1 - x^2)\cr
#'   \code{"signedPos"} \tab  diss <- sqrt(0.5 * (1-x))\cr
#'     \tab diss[x < 0] <- 0\cr
#'   \code{"TOMdiss"} \tab \code{\link[WGCNA:TOMsimilarity]{TOMdist}}
#'   }
#' @param data data set from which the network is built. Can be a numeric  
#'   matrix (samples in rows, OTUs/ASVs in columns) or an object of the classes: 
#'   \code{\link[phyloseq:phyloseq-class]{phyloseq}},
#'   \code{\link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}},
#'   \code{\link[TreeSummarizedExperiment:TreeSummarizedExperiment-class]{TreeSummarizedExperiment}}.
#'   Can also be an association 
#'   or dissimilarity matrix (\code{dataType} must be set accordingly).
#' @param data2 optional data set for constructing a second 
#'   network (belonging to group 2). Accepted input is the same as for 
#'   \code{data}.
#' @param dataType character indicating the data type. Defaults to "counts",
#'   which means that \code{data} (and data2) is a count matrix or object of
#'   class \code{phyloseq}, \code{SummarizedExperiment}, or 
#'   \code{TreeSummarizedExperiment}. Further options are "association",
#'   "correlation", "partialCorr" (partial correlation), "condDependence"
#'   (conditional dependence), "proportionality", and "dissimilarity".
#' @param group optional binary vector used for splitting the data into two
#'   groups. If \code{group} is \code{NULL} (default) and \code{data2} is not 
#'   set, a single network is constructed. See 'Details.'
#' @param matchDesign Numeric vector with two elements specifying an optional 
#'   matched-group (i.e. matched-pair) design, which is used for the permutation 
#'   tests in \code{\link{netCompare}} and \code{\link{diffnet}}. \code{c(1,1)} 
#'   corresponds to a matched-pair design. A 1:2 matching, for instance, is 
#'   defined by \code{c(1,2)}, which means that the first sample of group 1 is 
#'   matched to the first two samples of group 2 and so on. 
#'   The appropriate order of samples must be ensured. If 
#'   \code{NULL}, the group memberships are shuffled randomly while group sizes
#'   identical to the original data set are ensured. 
#' @param measure character specifying the method used for either computing the
#'   associations between taxa or dissimilarities between subjects.
#'   Ignored if \code{data} is not a count matrix (if \code{dataType} is not set
#'   to \code{"counts"}). Available measures are:
#'   \code{"pearson"}, \code{"spearman"}, \code{"bicor"}, \code{"sparcc"},
#'   \code{"cclasso"}, \code{"ccrepe"}, \code{"spieceasi"} (default),
#'   \code{"spring"}, \code{"gcoda"} and \code{"propr"} as association measures,
#'   and \code{"euclidean"}, \code{"bray"}, \code{"kld"}, \code{"jeffrey"},
#'   \code{"jsd"}, \code{"ckld"}, and \code{"aitchison"} as dissimilarity
#'   measures. Parameters are set via \code{measurePar}.
#' @param measurePar list with parameters passed to the function for computing
#'   associations/dissimilarities. See 'Details' for the respective functions. 
#'   For SpiecEasi or SPRING as association measure, an additional list element
#'   "symBetaMode" is accepted to define the "mode" argument of 
#'   \code{\link[SpiecEasi]{symBeta}}.
#' @param jointPrepro logical indicating whether data preprocessing (filtering,
#'   zero treatment, normalization) should be done for the combined data sets,
#'   or each data set separately. Ignored if a single network is constructed.
#'   Defaults to \code{TRUE} if \code{group} is given, and to \code{FALSE} if
#'   \code{data2} is given. Joint preprocessing is not possible for 
#'   dissimilarity networks. 
#' @param filtTax character indicating how taxa shall be filtered. Possible
#'   options are:
#'   \describe{
#'   \item{\code{"none"}}{Default. All taxa are kept.}
#'   \item{\code{"totalReads"}}{Keep taxa with a total number
#'   of reads of at least x.}
#'   \item{\code{"relFreq"}}{Keep taxa whose number of reads is at
#'   least x\% of the total number of reads.}
#'   \item{\code{"numbSamp"}}{Keep taxa observed in at least x samples.}
#'   \item{\code{"highestVar"}}{Keep the x taxa with highest variance.}
#'   \item{\code{"highestFreq"}}{Keep the x taxa with highest frequency.}
#'   }
#'   Except for "highestVar" and "highestFreq", different filter methods can be
#'   combined. The values x are set via \code{filtTaxPar}.
#' @param filtTaxPar list with parameters for the filter methods given by
#'   \code{filtTax}. Possible list entries are: \code{"totalReads"} (int),
#'   \code{"relFreq"} (value in [0,1]), \code{"numbSamp"} (int),
#'   \code{"highestVar"} (int), \code{"highestFreq"} (int).
#' @param filtSamp character indicating how samples shall be filtered. Possible
#'   options are: \describe{
#'   \item{\code{"none"}}{Default. All samples are kept.}
#'   \item{\code{"totalReads"}}{Keep samples with a total number of reads of at
#'   least x.}
#'   \item{\code{"numbTaxa"}}{Keep samples for which at least
#'   x taxa are observed.}
#'   \item{\code{"highestFreq"}}{Keep the x samples with highest frequency.}}
#'   Except for "highestFreq", different filter methods can be
#'   combined. The values x are set via \code{filtSampPar}.
#' @param filtSampPar list with parameters for the filter methods given by
#'   \code{filtSamp}. Possible list entries are: \code{"totalReads"} (int),
#'   \code{"numbTaxa"} (int), \code{"highestFreq"} (int).
#' @param taxRank character indicating the taxonomic rank at which the network 
#'   should be constructed. Only used if data (and data 2) is a phyloseq object. 
#'   The given rank must match one of the column names of the taxonomy table 
#'   (the \code{@tax_table} slot of the phyloseq object). Taxa names of the 
#'   chosen taxonomic rank must be unique (consider using the function 
#'   \code{\link{renameTaxa}} to make them unique). If a phyloseq object is 
#'   given and \code{taxRank = NULL}, the row names of the OTU table are used 
#'   as node labels.
#' @param zeroMethod character indicating the method used for zero replacement.
#'   Possible values are: \code{"none"} (default), \code{"pseudo"}, 
#'   \code{"pseudoZO"}, \code{"multRepl"}, \code{"alrEM"}, \code{"bayesMult"}. 
#'   See 'Details'. The corresponding parameters are set via \code{zeroPar}. 
#'   \code{zeroMethod} is ignored if the approach for
#'   calculating the associations/dissimilarity includes zero handling.
#'   Defaults to \code{"multRepl"} or \code{"pseudo"} (depending on the expected
#'   input of the normalization function and measure) if zero replacement is
#'   required.
#' @param zeroPar list with parameters passed to the function for zero
#'   replacement (\code{zeroMethod}). See the help page of the respective
#'   function for details. If \code{zeroMethod} is \code{"pseudo"} or 
#'   \code{"pseudoZO"}, the pseudo count can be specified via 
#'   \code{zeroPar = list(pseudocount = x)} (where x is numeric).
#' @param normMethod character indicating the normalization method (to
#'   make counts of different samples comparable). Possible options are:
#'   \code{"none"} (default), \code{"TSS"} (or \code{"fractions"}), \code{"CSS"},
#'   \code{"COM"}, \code{"rarefy"}, \code{"VST"}, \code{"clr"}, and 
#'   \code{"mclr"}. See 'Details'. The corresponding parameters are set via 
#'   \code{normPar}.
#' @param normPar list with parameters passed to the function for normalization
#'   (defined by \code{normMethod}).
#' @param sparsMethod character indicating the method used for sparsification
#'   (selected edges that are connected in the network). Available methods are:
#'   \describe{
#'   \item{\code{"none"}}{Leads to a fully connected network}
#'   \item{\code{"t-test"}}{Default. Associations being significantly different 
#'   from zero are selected using Student's t-test. Significance level and 
#'   multiple testing adjustment is specified via \code{alpha} and 
#'   \code{adjust}. \code{sampleSize} must be set if \code{dataType} is not 
#'   "counts".}
#'   \item{\code{"bootstrap"}}{Bootstrap procedure as described in
#'   \cite{Friedman and Alm (2012)}. Corresponding arguments are
#'   \code{nboot}, \code{cores}, and \code{logFile}. Data type must be 
#'   "counts".}
#'   \item{\code{"threshold"}}{Selected are taxa
#'   pairs with an absolute association/dissimilarity greater than or equal to
#'   the threshold defined via \code{thresh}.}
#'   \item{\code{"softThreshold"}}{Soft thresholding method according to
#'   \cite{Zhang and Horvath (2005)} available in the
#'   \code{\link[WGCNA:pickSoftThreshold]{WGCNA}} package. Corresponding
#'   arguments are \code{softThreshType}, \code{softThreshPower}, and
#'   \code{softThreshCut}.}
#'   \item{\code{"knn"}}{Construct a k-nearest neighbor or mutual k-nearest
#'   neighbor graph using \code{\link[cccd]{nng}}. Corresponding
#'   arguments are \code{kNeighbor}, and \code{knnMutual}. Available for 
#'   dissimilarity networks only.}}
#' @param thresh numeric vector with one or two elements defining the threshold 
#'   used for sparsification if \code{sparsMethod} is set to \code{"threshold"}. 
#'   If two networks are constructed and one value is given, it is used 
#'   for both groups. Defaults to 0.3.
#' @param alpha numeric vector with one or two elements indicating the 
#'   significance level. Only used if Student's t-test or bootstrap
#'   procedure is used as sparsification method. If two networks are constructed 
#'   and one value is given, it is used for both groups. Defaults to 0.05.
#' @param adjust character indicating the method used for multiple testing
#'   adjustment (if Student's t-test or bootstrap procedure is used for edge
#'   selection). Possible values are \code{"lfdr"} (default) for local
#'   false discovery rate correction (via \code{\link[fdrtool]{fdrtool}}),
#'   \code{"adaptBH"} for the adaptive Benjamini-Hochberg method
#'   \cite{(Benjamini and Hochberg, 2000)}, or one of the methods provided by
#'   \code{\link[stats]{p.adjust}} (see \code{p.adjust.methods()}.
#' @param trueNullMethod character indicating the method used for estimating the
#'   proportion of true null hypotheses from a vector of p-values. Used for the
#'   adaptive Benjamini-Hochberg method for multiple testing adjustment (chosen
#'   by \code{adjust = "adaptBH"}). Accepts the provided options of the
#'   \code{method} argument of \code{\link[limma]{propTrueNull}}:
#'   \code{"convest"}(default), \code{"lfdr"}, \code{"mean"}, and \code{"hist"}.
#'   Can alternatively be \code{"farco"} for
#'   the "iterative plug-in method" proposed by \cite{Farcomeni (2007)}.
#' @param lfdrThresh numeric vector with one or two elements defining the 
#'   threshold(s) for local FDR correction (if \code{adjust = "locfdr"}). 
#'   Defaults to 0.2 meaning that associations with a
#'   corresponding local FDR less than or equal to 0.2 are identified as
#'   significant. If two networks are constructed and one value is given, it is 
#'   used for both groups.
#' @param nboot integer indicating the number of bootstrap samples, if
#'   bootstrapping is used as sparsification method.
#' @param assoBoot logical or list. Only relevant for bootstrapping. 
#'   Set to \code{TRUE} if a list (\code{assoBoot}) with bootstrap association 
#'   matrices should be returned. Can also be a list with bootstrap 
#'   association matrices, which are used for sparsification. See the example.
#' @param cores integer indicating the number of CPU cores used for
#'   bootstrapping. If cores > 1, bootstrapping is performed parallel.
#'   \code{cores} is limited to the number of available CPU cores determined by
#'   \code{\link[parallel]{detectCores}}. Then, core arguments of the function 
#'   used for association estimation (if provided) should be set to 1.
#' @param logFile character defining a log file to which the iteration numbers 
#'   are stored if bootstrapping is used for sparsification. The file is written 
#'   to the current working directory. Defaults to \code{"log.txt"}. 
#'   If\code{ NULL}, no log file is created.
#' @param softThreshType character indicating the method used for transforming
#'   correlations into similarities if soft thresholding is used as sparsification
#'   method (\code{sparsMethod = "softThreshold"}). Possible values are
#'   \code{"signed"}, \code{"unsigned"}, and \code{"signed hybrid"} (according
#'   to the available options for the argument \code{type} of
#'   \code{\link[WGCNA]{adjacency}} from \code{WGCNA} package).
#' @param softThreshPower numeric vector with one or two elements defining the 
#'   power for soft thresholding. Only used if
#'   \code{edgeSelect = "softThreshold"}. If two networks are constructed and 
#'   one value is given, it is used for both groups. If no power is set, it is 
#'   computed using \code{\link[WGCNA]{pickSoftThreshold}}, where the argument
#'   \code{softThreshCut} is needed in addition.
#' @param softThreshCut numeric vector with one or two elements (each between 0 
#'   and 1) indicating the desired minimum scale free topology fitting index 
#'   (corresponds to the argument "RsquaredCut" in 
#'   \code{\link[WGCNA]{pickSoftThreshold}}). Defaults to 0.8.
#'   If two networks are constructed and one value is given, it is 
#'   used for both groups.
#' @param kNeighbor integer specifying the number of neighbors if the k-nearest
#'   neighbor method is used for sparsification. Defaults to 3L.
#' @param knnMutual logical used for k-nearest neighbor sparsification. If
#'   \code{TRUE}, the neighbors must be mutual. Defaults to \code{FALSE}.
#' @param dissFunc method used for transforming associations into 
#'   dissimilarities. Can be a character with one of the following values: 
#'   \code{"signed"}(default), \code{"unsigned"}, \code{"signedPos"}, 
#'   \code{"TOMdiss"}.
#'   Alternatively, a function is accepted with the association matrix as first
#'   argument and optional further arguments, which can be set via
#'   \code{dissFuncPar}. Ignored for dissimilarity measures. See 'Details.'
#' @param dissFuncPar optional list with parameters if a function is passed to
#'   \code{dissFunc}.
#' @param simFunc function for transforming dissimilarities into
#'   similarities. Defaults to f(x)=1-x for dissimilarities in [0,1], and
#'   f(x)=1/(1 + x) otherwise.
#' @param simFuncPar optional list with parameters for the function passed to
#'   \code{simFunc}.
#' @param scaleDiss logical. Indicates whether dissimilarity values should be
#'   scaled to [0,1] by (x - min(dissEst)) / (max(dissEst) - min(dissEst)),
#'   where dissEst is the matrix with estimated dissimilarities.
#'   Defaults to \code{TRUE}.
#' @param weighted logical. If \code{TRUE}, similarity values are used as
#'   adjacencies. \code{FALSE} leads to a binary adjacency matrix whose entries
#'   equal 1 for (sparsified) similarity values > 0, and 0 otherwise.
#' @param sampleSize numeric vector with one or two elements giving the number 
#'   of samples that have been used for computing the association matrix. 
#'   Only needed if an association matrix
#'   is given instead of a count matrix and if, in addition, Student's t-test is
#'   used for edge selection. If two networks are constructed and one value is 
#'   given, it is used for both groups.
#' @param verbose integer indicating the level of verbosity. Possible values:
#'   \code{"0"}: no messages, \code{"1"}: only important messages,
#'   \code{"2"}(default): all progress messages, \code{"3"} messages returned 
#'   by external functions are shown in addition. Can also be logical.
#' @param seed integer giving a seed for reproducibility of the results.
#' @return An object of class \code{microNet} containing the following elements:
#'   \tabular{ll}{
#'   \code{edgelist1, edgelist2}\tab Edge list with the following columns:
#'   \itemize{
##'  \item \code{v1}, \code{v2}: names of adjacent nodes/vertices
##'  \item \code{asso}: estimated association (only for association networks)
##'  \item \code{diss}: dissimilarity
##'  \item \code{sim}: similarity (only for unweighted networks)
##'  \item \code{adja}: adjacency (equals similarity for 
#'   weighted networks)
##'  }\cr
#'   \code{assoMat1, assoMat2}\tab Sparsified associations (\code{NULL} for
#'   dissimilarity based networks)\cr
#'   \code{dissMat1, dissMat2}\tab Sparsified dissimilarities (for association
#'   networks, these are the sparsified associations transformed into
#'   dissimilarities)\cr
#'   \code{simMat1, simMat2}\tab Sparsified similarities\cr
#'   \code{adjaMat1, adjaMat2}\tab Adjacency matrices\cr
#'   \code{assoEst1, assoEst2}\tab Estimated associations (\code{NULL} for
#'   dissimilarity based networks)\cr
#'   \code{dissEst1, dissEst2}\tab Estimated dissimilarities (\code{NULL} for
#'   association networks)\cr
#'   \code{dissScale1, dissScale2}\tab Scaled dissimilarities (\code{NULL} for
#'   association networks)\cr
#'   \code{assoBoot1, assoBoot2}\tab List with association matrices for the 
#'   bootstrap samples. Returned if bootstrapping is used for 
#'   sparsification and \code{assoBoot} is \code{TRUE}.\cr
#'   \code{countMat1, countMat2}\tab Count matrices after filtering but before
#'   zero replacement and normalization. Only returned if \code{jointPrepro}
#'   is \code{FALSE} or for a single network.\cr
#'   \code{countsJoint}\tab Joint count matrix after filtering but before
#'   zero replacement and normalization. Only returned if \code{jointPrepro}
#'   is \code{TRUE}.\cr
#'   \code{normCounts1, normCounts2}\tab Count matrices after zero handling and
#'   normalization\cr
#'   \code{measureOut1, measureOut2}\tab Output returned by the function used 
#'   for association or dissimilarity estimation (defined via `measure`).\cr
#'   \code{groups}\tab Names of the factor levels according to which the groups
#'   have been built\cr
#'   \code{softThreshPower}\tab Determined (or given) power for
#'   soft-thresholding.\cr
#'   \code{assoType}\tab Data type (either given by \code{dataType} or
#'   determined from \code{measure})\cr
#'   \code{twoNets}\tab Indicates whether two networks have been constructed\cr
#'   \code{parameters}\tab Parameters used for network construction}
#'
#' @example man-roxygen/examples/netConstruct_ex.R
#' 
#' @seealso \code{\link{netAnalyze}} for analyzing the constructed
#'   network(s), \code{\link{netCompare}} for network comparison,
#'   \code{\link{diffnet}} for constructing differential networks.
#' @references
#'   Badri M, Kurtz ZD, Bonneau R, Mueller CL (2020). “Shrinkage improves 
#'   estimation of microbial associations under different normalization methods.” 
#'   \emph{NAR Genomics and Bioinformatics}, 2(4).\cr\cr
#'   Benjamini Y, Hochberg Y (2000). “On the adaptive control of the false 
#'   discovery rate in multiple testing with independent statistics.” 
#'   \emph{Journal of Educational and Behavioral Statistics}, 25(1), 60–83.\cr\cr
#'   Farcomeni A (2007). “Some results on the control of the false discovery rate 
#'   under dependence.” \emph{Scandinavian Journal of Statistics}, 34(2), 
#'   275–297.\cr\cr
#'   Friedman J, Alm EJ (2012). “Inferring Correlation Networks from Genomic 
#'   Survey Data.” \emph{PLoS Computational Biology}, 8, e1002687.\cr\cr
#'   Langfelder P, Horvath S (2008). “WGCNA: an R package for weighted 
#'   correlation network analysis.” \emph{BMC Bioinformatics}, 9(1), 559.\cr\cr
#'   Zhang B, Horvath S (2005). “A General Framework for Weighted Gene 
#'   Co-Expression Network Analysis.” 
#'   \emph{Statistical Applications in Genetics and Molecular Biology}, 4, 17.
#' @importFrom Rdpack reprompt
#' @importFrom vegan vegdist rrarefy
#' @importFrom Matrix nearPD colSums rowSums
#' @importFrom stats var complete.cases pt
#' @importFrom SPRING SPRING mclr
#' @importFrom utils capture.output install.packages installed.packages
#' @importFrom WGCNA pickSoftThreshold TOMdist
#' @importFrom SummarizedExperiment assay assays rowData rowData<-
#' @import phyloseq mia
#' @export

netConstruct <- function(data,
                         data2 = NULL,
                         dataType = "counts",
                         group = NULL,
                         matchDesign = NULL,
                         taxRank = NULL,
                         measure = "spieceasi",
                         measurePar = NULL,
                         jointPrepro = NULL,
                         filtTax = "none",
                         filtTaxPar = NULL,
                         filtSamp = "none",
                         filtSampPar = NULL,
                         zeroMethod = "none",
                         zeroPar = NULL,
                         normMethod = "none",
                         normPar = NULL,
                         sparsMethod = "t-test",
                         thresh = 0.3,
                         alpha = 0.05,
                         adjust = "adaptBH",
                         trueNullMethod = "convest",
                         lfdrThresh = 0.2,
                         nboot = 1000L,
                         assoBoot = NULL,
                         cores = 1L,
                         logFile = "log.txt",
                         softThreshType = "signed",
                         softThreshPower = NULL,
                         softThreshCut = 0.8,
                         kNeighbor = 3L,
                         knnMutual = FALSE,
                         dissFunc = "signed",
                         dissFuncPar = NULL,
                         simFunc = NULL,
                         simFuncPar = NULL,
                         scaleDiss = TRUE,
                         weighted = TRUE,
                         sampleSize = NULL,
                         verbose = 2,
                         seed = NULL) {
  
  # Check input arguments
  argsIn <- as.list(environment())
  
  # Initialize variables (to pass devtools check)
  assoType <- distNet <- needfrac <- needint <- NULL
  
  if (verbose %in% 2:3) {
    message("Checking input arguments ... ", 
            appendLF = FALSE)
  }
  
  argsOut <- .checkArgsNetConst(argsIn)
  
  for (i in 1:length(argsOut)) {
    assign(names(argsOut)[i], argsOut[[i]])
  }
  
  if (verbose %in% 2:3) message("Done.")
  
  #-----------------------------------------------------------------------------
  
  if (dataType =="counts") {
    
    if (inherits(data, "phyloseq")) {
      
      otutab <- phyloseq::otu_table(data)
      
      if (!is.null(taxRank)) {
        taxtab <- as(tax_table(data), "matrix")
      }
      
      if (attributes(otutab)$taxa_are_rows) {
        data <- t(as(otutab, "matrix"))
      } else {
        data <- as(otutab, "matrix")
      }
      
      if (!is.null(taxRank)) {
        
        if (!taxRank %in% colnames(taxtab)) {
          stop('Argument "taxRank" must match column names of the taxonomy ', 
               'table:\n', paste(colnames(taxtab), collapse = ", "))
        }
        
        if (any(duplicated(taxtab[, taxRank]))) {
          stop(paste0("Taxa names of chosen taxonomic rank must be unique. ",
                      "Consider using NetCoMi's function renameTaxa()."))
        }
        colnames(data) <- taxtab[, taxRank]
      }
      
    } else if (inherits(data, c("SummarizedExperiment", 
                                "TreeSummarizedExperiment"))) {
      
      assay.type <- "counts"
      
      if (!assay.type %in% names(assays(data))) {
        stop("assays(data) must contain an element named 'counts'.")
      }
      
      # Abundance table
      counttab <- t(as.matrix(assay(data, assay.type)))
      
      if (!is.null(taxRank)) {
        
        if (is.null(rowData(data)) || ncol(rowData(data)) == 0) {
          stop("rowData(data) must be non-empty if taxRank is given.")
        }
        
        # Taxonomy table
        taxtab <- as.matrix(rowData(data))
        
        if (!taxRank %in% colnames(taxtab)) {
          stop('Argument "taxRank" must match column names of the taxonomy ', 
               'table:\n', paste(colnames(taxtab), collapse = ", "))
        }
        
        if (any(duplicated(taxtab[, taxRank]))) {
          stop(paste0("Taxa names of chosen taxonomic rank must be unique. ",
                      "Consider using NetCoMi's function renameTaxa()."))
        }
        colnames(counttab) <- taxtab[, taxRank]
      }
      
      data <- counttab
    }
    
    if (is.null(rownames(data))) {
      message("Row names are numbered because sample names were missing.\n")
      rownames(data) <- 1:nrow(data)
    }
    
    if (is.null(colnames(data))) {
      message("Column names are numbered because taxa names were missing.\n")
      colnames(data) <- 1:ncol(data)
    }
    
    if (identical(colnames(data), rownames(data))) {
      warning(paste0("Row names and column names of 'data' are equal. ",
                     "Ensure 'data' is a count matrix."))
    }
    
    if (!is.null(data2)) {
      if (inherits(data2, "phyloseq")) {
        
        otutab <- phyloseq::otu_table(data2)
        
        if (!is.null(taxRank)) {
          taxtab <- as(tax_table(data2), "matrix")
        }
        
        if (attributes(otutab)$taxa_are_rows) {
          data2 <- t(as(otutab, "matrix"))
        } else {
          data2 <- as(otutab, "matrix")
        }
        
        if (!is.null(taxRank)) {
          if (!taxRank %in% colnames(taxtab)) {
            stop('Argument "taxRank" must match column names of the taxonomy ', 
                 'table:\n', paste(colnames(taxtab), collapse = ", "))
          }
          
          if (any(duplicated(taxtab[, taxRank]))) {
            stop(paste0("Taxa names of chosen taxonomic rank must be unique. ",
                        "Consider using NetCoMi's function renameTaxa()."))
          }
          colnames(data2) <- taxtab[, taxRank]
        }
        
      } else if (inherits(data2, c("SummarizedExperiment", 
                                  "TreeSummarizedExperiment"))) {
        
        assay.type <- "counts"
        
        if (!assay.type %in% names(assays(data2))) {
          stop("assays(data2) must contain an element named 'counts'.")
        }
        
        # Abundance table
        counttab <- t(as.matrix(assay(data2, assay.type)))
        
        if (!is.null(taxRank)) {
          
          if (is.null(rowData(data2)) || ncol(rowData(data2)) == 0) {
            stop("rowData(data2) must be non-empty if taxRank is given.")
          }
          
          # Taxonomy table
          taxtab <- as.matrix(rowData(data2))
          
          if (!taxRank %in% colnames(taxtab)) {
            stop('Argument "taxRank" must match column names of the taxonomy ', 
                 'table:\n', paste(colnames(taxtab), collapse = ", "))
          }
          
          if (any(duplicated(taxtab[, taxRank]))) {
            stop(paste0("Taxa names of chosen taxonomic rank must be unique. ",
                        "Consider using NetCoMi's function renameTaxa()."))
          }
          colnames(counttab) <- taxtab[, taxRank]
        }
        
        data2 <- counttab
      }
      
      if (is.null(rownames(data2))) {
        message("Row names of 'data2' are numbered because sample names ", 
                "were missing.\n")
        rownames(data2) <- 1:nrow(data2)
      }
      
      if (is.null(colnames(data2))) {
        message("Column names of 'data2' are numbered because taxa names ", 
                "were missing.\n")
        colnames(data2) <- 1:ncol(data2)
      }
      
      if (identical(colnames(data2), rownames(data2))) {
        warning(paste0("Row names and column names of 'data2' are equal. ",
                       "Ensure 'data2' is a count matrix."))
      }
    }
    
  } else {
    # Catch the case that row and column names are missing
    
    if (xor(is.null(rownames(data)), is.null(colnames(data))) || 
        !identical(rownames(data), colnames(data))) {
      stop("Row and column names must match.")
    }
    
    if (is.null(rownames(data))) {
      message("Row and columns names of 'data' missing. ", 
              "Numbers are used instead.")
      rownames(data) <- colnames(data) <- 1:nrow(data)
    }
    
    
    if (!is.null(data2)) {
      if (xor(is.null(rownames(data2)), is.null(colnames(data2))) || 
          !identical(rownames(data2), colnames(data2))) {
        stop("Row and column names must match.")
      }
      
      if (is.null(rownames(data2))) {
        message("Row and columns names of 'data2' missing. ", 
                "Numbers are used instead.")
        rownames(data2) <- colnames(data2) <- 1:nrow(data2)
      }
    }
  }
  
  #-----------------------------------------------------------------------------
  # check whether arguments are compatible and change if necessary
  
  plausCheck <- .checkPlausNetConst(dataType = dataType, assoType = assoType,
                             data2 = data2, measure = measure,
                             normMethod = normMethod, zeroMethod = zeroMethod,
                             sparsMethod = sparsMethod, dissFunc = dissFunc,
                             sampleSize = sampleSize, verbose = verbose)

  for (i in 1:length(plausCheck)) {
    assign(names(plausCheck)[i], plausCheck[[i]])
  }

  #-----------------------------------------------------------------------------
  # install missing packages
  
  .checkPackNetConst(measure = measure,
                     zeroMethod = zeroMethod,
                     normMethod = normMethod,
                     sparsMethod = sparsMethod,
                     adjust = adjust)
  
  #-----------------------------------------------------------------------------
  # set seed
  
  if (!is.null(seed)) set.seed(seed)
  
  #-----------------------------------------------------------------------------
  # set 'jointPrepro'
  
  # shall two networks be constructed?
  twoNets <- ifelse(is.null(data2) & is.null(group), FALSE, TRUE)
  
  if (twoNets) {
    if (!is.null(group) && !is.null(data2)) {
      stop("Only one of the arguments 'group' and 'data2' may be defined.")
    }
    
    if (!is.null(group)) {
      if (is.null(jointPrepro)) {
        if (distNet) {
          jointPrepro <- FALSE
        } else {
          jointPrepro <- TRUE
        }
      }
    } else if (!is.null(data2) && is.null(jointPrepro)) {
      jointPrepro <- FALSE
    }
    
    if (jointPrepro && distNet) {
      stop("'jointPrepro' is TRUE but data must be normalized separately ", 
           "for dissimilarity measures.")
    }
    
    #--------------------------------
    # set parameters needed for sparsification
    
    if (length(thresh) == 1) thresh <- c(thresh, thresh)
    if (length(alpha) == 1) alpha <- c(alpha, alpha)
    if (length(lfdrThresh) == 1) lfdrThresh <- c(lfdrThresh, lfdrThresh)
    if (length(softThreshPower) == 1) softThreshPower <- c(softThreshPower, 
                                                           softThreshPower)
    if (length(softThreshCut) == 1) softThreshCut <- c(softThreshCut, 
                                                       softThreshCut)
    if (length(sampleSize) == 1) sampleSize <- c(sampleSize, sampleSize)
    
  }
  
  #=============================================================================
  #=============================================================================
  # data preprocessing
  
  # if data contains counts:
  if (dataType == "counts") {
    
    if (!(filtTax[1] == "none" & filtSamp[1] == "none") & verbose %in% 1:3) {
      message("Data filtering ...")
    }
    
    # coerce data to numeric
    countMat1 <-  t(apply(data, 1, function(x) as.numeric(x)))
    colnames(countMat1) <- colnames(data)
    
    if (!is.null(data2)) {
      countMat2 <-  t(apply(data2, 1, function(x) as.numeric(x)))
      colnames(countMat2) <- colnames(data2)
    }
    #---------------------------------------------------------------------------
    
    countMatJoint <- countsJointOrig <- NULL
    
    if (twoNets) {
      if (!is.null(group)) {
        
        # remove NAs
        if (distNet) {
          if (!(is.vector(group) || is.factor(group))) {
            stop("'group' must be of type vector or factor.")
          }
          
          if (length(group) != ncol(countMat1)) {
            stop("Length of 'group' must match the number of columns of 'data'.")
          }
          
          group <- as.numeric(group)
          
          if (is.null(names(group))) {
            names(group) <- colnames(countMat1)
            
          } else {
            if (!all(colnames(countMat1) %in% names(group))) {
              stop("Names of 'group' must match column names of 'data'.")
            }
          }
          
          # remove samples NAs
          if (any(is.na(countMat1))) {
            countMat1 <- countMat1[complete.cases(countMat1), , drop = FALSE]
            if (verbose %in% 1:3) message("Samples with NAs removed.")
          }
          
        } else { # assoNet
          
          if (!(is.vector(group) || is.factor(group))) {
            stop("'group' must be of type vector or factor.")
          }
          
          if (length(group) != nrow(countMat1)) {
            stop("Length of 'group' must match the number of rows of 'data'.")
          }
          
          if (is.character(group)) {
            group <- as.factor(group)
          }
          
          group <- as.numeric(group)
          
          if (is.null(names(group))) {
            names(group) <- rownames(countMat1)
            
          } else {
            if (!all(rownames(countMat1) %in% names(group))) {
              stop("Names of 'group' must match column names of 'data'.")
            }
          }
          
          # remove samples with NAs (group has to be adapted)
          if (any(is.na(countMat1))) {
            if (!is.null(matchDesign)) {
              stop("Data set contains NAs. ", 
                   "Cannot be removed if a matched-group design is used.")
            }
            
            data_tmp <- cbind(countMat1, group)
            data_tmp <- data_tmp[complete.cases(data_tmp), , drop = FALSE]
            countMat1 <- data_tmp[, 1:(ncol(countMat1))]
            group <- data_tmp[, ncol(data_tmp)]
            
            if (verbose %in% 1:3) message("Samples with NAs removed.")
          }
          
          if (!is.null(matchDesign)) {
            if (! (matchDesign[2] / matchDesign[1]) == 
                (table(group)[2] / table(group)[1])) {
              stop("Group vector not consistent with matched-group design.")
            }
          }
          
        }
        
        #-----------------------------------------------------------------------
        # split or join data sets according to 'jointPrepro'
        
        if (jointPrepro) {
          countMatJoint  <- countMat1
          countMat2 <- NULL
          
        } else {
          if (distNet) {
            splitcount <- split(as.data.frame(t(countMat1)), as.factor(group))
            
            if (length(splitcount) != 2)
              stop("Argument 'group' has to be binary.")
            
            groups <- names(splitcount)
            
            countMat1 <- t(as.matrix(splitcount[[1]]))
            countMat2 <- t(as.matrix(splitcount[[2]]))
            
          } else { # assonet
            splitcount <- split(as.data.frame(countMat1), as.factor(group))
            
            if (length(splitcount) != 2)
              stop("Argument 'group' has to be binary.")
            
            groups <- names(splitcount)
            
            countMat1 <- as.matrix(splitcount[[1]])
            countMat2 <- as.matrix(splitcount[[2]])
          }
        }
        
      } else { # data2 given
        groups <- c("1", "2")
        
        if (distNet) {
          if (!identical(colnames(countMat1), colnames(countMat2))) {
            if (!all(rownames(countMat1) %in% rownames(countMat2))) {
              if (verbose > 0) message("Intersection of samples selected.")
            }
            sel <- intersect(rownames(countMat1), rownames(countMat2))
            
            if (length(sel) == 0) stop("Data sets contain different samples")
            
            countMat1 <- countMat1[sel, , drop = FALSE]
            countMat2 <- countMat2[sel, , drop = FALSE]
          }
          
          # remove samples with NAs
          if (any(is.na(countMat1)) || any(is.na(countMat2))) {
            if (verbose %in% 1:3) message("Samples with NAs removed.")
            keep <- intersect(which(complete.cases(countMat1)),
                              which(complete.cases(countMat2)))
            countMat1 <- countMat1[keep, , drop = FALSE]
            countMat2 <- countMat2[keep, , drop = FALSE]
          }
          
        } else { #assoNet
          if (!identical(colnames(countMat1), colnames(countMat2))) {
            if (!all(colnames(countMat1) %in% colnames(countMat2))) {
              if (verbose > 0) message("Intersection of taxa selected.")
            }
            
            sel <- intersect(colnames(countMat1), colnames(countMat2))
            
            if (length(sel) == 0) stop("Data sets contain different taxa.")
            
            countMat1 <- countMat1[ , sel, drop = FALSE]
            countMat2 <- countMat2[ , sel, drop = FALSE]
          }
          
          # remove samples with NAs
          if (any(is.na(countMat1)) || any(is.na(countMat2))) {
            if (!is.null(matchDesign)) {
              stop("Data contain NAs. ", 
                   "Cannot be removed if a matched-group design is used.")
            }
            
            if (verbose %in% 1:3) message("Samples with NAs removed.")
            countMat1 <- countMat1[complete.cases(countMat1), , drop = FALSE]
            countMat2 <- countMat2[complete.cases(countMat2), , drop = FALSE]
          }
          
          if (!is.null(matchDesign)) {
            if (! (matchDesign[2] / matchDesign[1]) == 
                (nrow(countMat2) / nrow(countMat1))) {
              stop("Sample sizes not consistent with matched-group design.")
            }
          }
        }
        
        # join data sets if 'jountPrepro' is TRUE
        if (jointPrepro) {
          
          # Remove duplicates in sample names
          if (any(rownames(countMat2) %in% rownames(countMat1))) {
            if (verbose %in% 1:3) {
              message("\"*\" Added to duplicated sample names in group 2.")
            }
            dupidx <- which(rownames(countMat2) %in% rownames(countMat1))
            rownames(countMat2)[dupidx] <- 
              paste0(rownames(countMat2)[dupidx], "*")
          }
          
          countMatJoint <- rbind(countMat1, countMat2)
          
          n1 <- nrow(countMat1)
          n2 <- nrow(countMat2)
        }
      }
      
      
    } else { # single network
      
      if (any(is.na(data))) {
        if (verbose %in% 1:3) message("Samples with NAs removed.")
        data <- data[complete.cases(data), , drop = FALSE]
      }
      
      countMatJoint <- countMat1
      countMat2 <- NULL
    }
    
    #---------------------------------------------------------------------------
    # sample filtering
    
    if (!twoNets || jointPrepro) {
      keepRows <- .filterSamples(countMat = countMatJoint, filter = filtSamp,
                                 filterParam = filtSampPar)
      
      if (length(keepRows) == 0) {
        stop("No samples remaining after filtering.")
      }
      
      if (length(keepRows) != nrow(countMatJoint)) {
        n_old <- nrow(countMatJoint)
        countMatJoint <- countMatJoint[keepRows, , drop = FALSE]
        if (!distNet) group <- group[keepRows]
        
        if (verbose %in% 2:3) {
          message(n_old - nrow(countMatJoint), " samples removed.")
        }
      }
      
    } else {
      n_old1 <- nrow(countMat1)
      n_old2 <- nrow(countMat2)
      
      keepRows1 <- .filterSamples(countMat = countMat1, filter = filtSamp,
                                  filterParam = filtSampPar)
      
      keepRows2 <- .filterSamples(countMat = countMat2, filter = filtSamp,
                                  filterParam = filtSampPar)
      
      if (distNet) {
        keepRows <- intersect(keepRows1, keepRows2)
        countMat1 <- countMat1[keepRows, , drop = FALSE]
        countMat2 <- countMat2[keepRows, , drop = FALSE]
        
        if (n_old1 - nrow(countMat1) != 0 && verbose %in% 2:3) {
          message(n_old1 - nrow(countMat1),
                  " samples removed in each data set.")
        } 
        
        if (length(keepRows) == 0) {
          stop("No samples remaining after filtering and building the ",
               "intercept of the remaining samples.")
        }
        
      } else {
        countMat1 <- countMat1[keepRows1, , drop = FALSE]
        countMat2 <- countMat2[keepRows2, , drop = FALSE]
        
        if (n_old1 - nrow(countMat1) != 0 || n_old2 - nrow(countMat2)) {
          if (verbose %in% 2:3) {
            message(n_old1 - nrow(countMat1),
                    " samples removed in data set 1.")
            message(n_old2 - nrow(countMat2),
                    " samples removed in data set 2.")
          }
        }
      }
      
      if (length(keepRows1) == 0) {
        stop("No samples remaining in group 1 after filtering.")
      }
      
      if (length(keepRows2) == 0) {
        stop("No samples remaining in group 2 after filtering.")
      }
      
    }
    
    
    #---------------------------------------------------------------------------
    # taxa filtering
    
    if (!twoNets || jointPrepro) {
      keepCols <- .filterTaxa(countMat = countMatJoint, filter = filtTax,
                              filterParam = filtTaxPar)
      
      if (length(keepCols) != ncol(countMatJoint)) {
        p_old <- ncol(countMatJoint)
        countMatJoint <- countMatJoint[, keepCols, drop = FALSE]
        if (verbose %in% 2:3) message(p_old - ncol(countMatJoint),
                                      " taxa removed.")
        if (distNet) group <- group[keepCols]
      }
      
      if (length(keepCols) == 0) {
        stop("No taxa remaining after filtering.")
      }
      
    } else {
      p_old1 <- ncol(countMat1)
      p_old2 <- ncol(countMat2)
      keepCols1 <- .filterTaxa(countMat = countMat1, filter = filtTax,
                               filterParam = filtTaxPar)
      keepCols2 <- .filterTaxa(countMat = countMat2,  filter = filtTax,
                               filterParam = filtTaxPar)
      
      if (!distNet) {
        keepCols <- intersect(keepCols1, keepCols2)
        countMat1 <- countMat1[, keepCols, drop = FALSE]
        countMat2 <- countMat2[, keepCols, drop = FALSE]
        
        if (length(keepCols) == 0) {
          stop("No taxa remaining after filtering and building the intercept ",
               "of the remaining taxa.")
        }
        
        if (p_old1 - dim(countMat1)[2] != 0 && verbose %in% 2:3) {
          message(p_old1 - dim(countMat1)[2],
                  " taxa removed in each data set.")
        }
        
      } else {
        countMat1 <- countMat1[, keepCols1, drop = FALSE]
        countMat2 <- countMat2[, keepCols2, drop = FALSE]
        
        if (p_old1 - dim(countMat1)[2] != 0 || p_old2 - dim(countMat2)[2]!= 0) {
          if (verbose %in% 2:3) {
            message(p_old1 - dim(countMat1)[2],
                    " taxa removed in data set 1.")
            message(p_old2 - dim(countMat2)[2],
                    " taxa removed in data set 2.")
          }
        }
      }
      
      if (length(keepCols1) == 0) {
        stop("No samples remaining in group 1 after filtering.")
      }
      
      if (length(keepCols2) == 0) {
        stop("No samples remaining in group 2 after filtering.")
      }
    }
    
    #---------------------------------------------------------------------------
    # remove samples with zero overall sum
    
    rmZeroSum <- function(countMat, group, matchDesign) {
      rs <- Matrix::rowSums(countMat)
      if (any(rs == 0)) {
        rmRows <- which(rs == 0)
        
        if (!is.null(matchDesign)) {
          stop(paste0("The following samples have an overall sum of zero ",
                      "but cannot be removed if a matched-group design is used: "),
               paste0(rmRows, sep = ","))
        }
        
        countMat <- countMat[-rmRows, , drop = FALSE]
        if (!is.null(group) & !distNet & length(rmRows)!=0) {
          group <- group[-rmRows]
        }
      }
      return(list(countMat = countMat, group = group))
    }
    
    if (!twoNets || jointPrepro) {
      n_old <- nrow(countMatJoint)
      
      rmZeroSum_res <- rmZeroSum(countMatJoint, group = group, 
                                 matchDesign = matchDesign)
      countMatJoint <- rmZeroSum_res$countMat
      group <- rmZeroSum_res$group
      
      if (verbose %in% 2:3 && n_old != nrow(countMatJoint)) {
        message(paste(n_old - nrow(countMatJoint), 
                      "rows with zero sum removed."))
      }
      
    } else {
      n_old1 <- nrow(countMat1)
      n_old2 <- nrow(countMat2)
      
      countMat1 <- rmZeroSum(countMat1, group = group, 
                             matchDesign = matchDesign)$countMat
      
      countMat2 <- rmZeroSum(countMat2, group = group, 
                             matchDesign = matchDesign)$countMat
      
      
      if (distNet) {
        keep <- intersect(rownames(countMat1), rownames(countMat2))
        countMat1 <- countMat1[keep, , drop = FALSE]
        countMat2 <- countMat2[keep, , drop = FALSE]
        
        if (verbose %in% 2:3 && n_old1 != nrow(countMat1)) {
          message(paste(n_old1 - nrow(countMat1), 
                        "rows with zero sum removed in both groups."))
        }
        
      } else {
        if (verbose %in% 2:3) {
          if (n_old1 != nrow(countMat1)) {
            message(paste(n_old1 - nrow(countMat1), 
                          "rows with zero sum removed in group 1."))
          }
          
          if (n_old2 != nrow(countMat2)) {
            message(paste(n_old2 - nrow(countMat2), 
                          "rows with zero sum removed in group 2."))
          }
        }
      }
    }
    
    #---------------------------------------------------------------------------
    # message with remaining samples and taxa
    if (!twoNets || jointPrepro) {
      if (verbose %in% 1:3) message(ncol(countMatJoint), " taxa and ",
                                    nrow(countMatJoint), " samples remaining.")
      
    } else {
      if (verbose %in% 1:3) {
        message(ncol(countMat1), " taxa and ", nrow(countMat1),
                " samples remaining in group 1.")
        message(ncol(countMat2), " taxa and ", nrow(countMat2),
                " samples remaining in group 2.")
      }
    }
    
    #---------------------------------------------------------------------------
    # store original counts and sample sizes
    
    if (twoNets) {
      if (jointPrepro) {
        countsJointOrig <- countMatJoint
        attributes(countsJointOrig)$scale <- "counts"
        
        if (!is.null(data2)) {
          n1 <- sum(rownames(countMatJoint) %in% rownames(countMat1))
          n2 <- sum(rownames(countMatJoint) %in% rownames(countMat2))
        }
        
        countsOrig1 <- countsOrig2 <- NULL
      } else {
        countsOrig1 <- countMat1
        countsOrig2 <- countMat2
        attributes(countsOrig1)$scale <- "counts"
        attributes(countsOrig2)$scale <- "counts"
      }
      
    } else {
      countsOrig1 <- countMatJoint
      attributes(countsOrig1)$scale <- "counts"
      countsOrig2 <- NULL
    }
    
    #---------------------------------------------------------------------------
    # zero treatment
    if (zeroMethod != "none") {
      if (!twoNets || jointPrepro) {
        if (verbose %in% 2:3) message("\nZero treatment:")
        countMatJoint <- .zeroTreat(countMat = countMatJoint, 
                                    zeroMethod = zeroMethod, 
                                    zeroParam = zeroPar, 
                                    needfrac = needfrac, 
                                    needint = needint, 
                                    verbose = verbose)
      } else {
        if (verbose %in% 2:3) message("\nZero treatment in group 1:")
        countMat1 <- .zeroTreat(countMat = countMat1, 
                                zeroMethod = zeroMethod, zeroParam = zeroPar, 
                                needfrac = needfrac, needint = needint, 
                                verbose = verbose)
        
        if (verbose %in% 2:3) message("\nZero treatment in group 2:")
        countMat2 <- .zeroTreat(countMat = countMat2, 
                                zeroMethod = zeroMethod, zeroParam = zeroPar, 
                                needfrac = needfrac, needint = needint, 
                                verbose = verbose)
      }
    } else {
      attributes(countMat1)$scale <- "counts"
      if (!is.null(countMat2)) {
        attributes(countMat2)$scale <- "counts"
      }
      if (!is.null(countMatJoint)) {
        attributes(countMatJoint)$scale <- "counts"
      }
    }
    
    #---------------------------------------------------------------------------
    # normalization
    
    
    if (!twoNets || jointPrepro) {
      if (verbose %in% 2:3 & (normMethod != "none" || needfrac)) {
        message("\nNormalization:")
      }
      countMatJoint <- .normCounts(countMat = countMatJoint, 
                                   normMethod = normMethod,
                                   normParam = normPar, 
                                   zeroMethod = zeroMethod,
                                   needfrac = needfrac, 
                                   verbose = verbose)
      
      if (!twoNets) {
        counts1 <- countMatJoint
        counts2 <- NULL
        
        groups <- NULL
        sampleSize <- nrow(counts1)
      }
      
    } else {
      if (verbose %in% 2:3 & (normMethod != "none" || needfrac)) {
        message("\nNormalization in group 1:")
      }
      countMat1 <- .normCounts(countMat = countMat1, normMethod = normMethod,
                               normParam = normPar, zeroMethod = zeroMethod,
                               needfrac = needfrac, verbose = verbose)
      
      if (verbose %in% 2:3 & (normMethod != "none" || needfrac)) {
        message("\nNormalization in group 2:")
      }
      countMat2 <- .normCounts(countMat = countMat2, normMethod = normMethod,
                               normParam = normPar, zeroMethod = zeroMethod,
                               needfrac = needfrac, verbose = verbose)
    }
    
    #---------------------------------------------------------------------------
    if (twoNets) {
      
      if (jointPrepro) {
        
        if (!is.null(group)) {
          splitcount <- split(as.data.frame(countMatJoint), as.factor(group))
          
          if (length(splitcount) != 2)
            stop("Argument 'group' has to be binary.")
          
          groups <- names(splitcount)
          
          counts1 <- as.matrix(splitcount[[1]])
          counts2 <- as.matrix(splitcount[[2]])
          
          sampleSize <- c(nrow(counts1), nrow(counts2))
          
          rm(countMatJoint, countMat1)
        } else {
          counts1 <- countMatJoint[1:n1, , drop = FALSE]
          counts2 <- countMatJoint[(n1+1):(n1+n2), , drop = FALSE]
          
          sampleSize <- c(nrow(counts1), nrow(counts2))
        }
      } else {
        counts1 <- countMat1
        counts2 <- countMat2
        
        if (distNet) {
          keep <- intersect(rownames(counts1), rownames(counts2))
          counts1 <- counts1[keep, , drop = FALSE]
          counts2 <- counts2[keep, , drop = FALSE]
        }else {
          keep <- intersect(colnames(counts1), colnames(counts2))
          counts1 <- counts1[ , keep, drop = FALSE]
          counts2 <- counts2[ , keep, drop = FALSE]
        }
      }
      
    } else { # single network
      rm(countMat1, countMatJoint)
    }
    
    #===========================================================================
    #===========================================================================
    # association / dissimilarity estimation
    
    if (verbose %in% 2:3) {
      if (distNet) {
        txt.tmp <- "dissimilarities"
      } else {
        txt.tmp <- "associations"
      }
      message("\nCalculate '", measure, "' ", txt.tmp, " ... ", 
              appendLF = FALSE)
    }
    
    calcAssoRes <- .calcAssociation(countMat = counts1, measure = measure,
                                    measurePar = measurePar, verbose = verbose)
    
    measureOut1 <- calcAssoRes$measureOut
    assoMat1 <- calcAssoRes$assoMat
    
    if (verbose %in% 2:3) message("Done.")
    
    
    if (twoNets) {
      
      if (verbose %in% 2:3) {
        message("\nCalculate ", txt.tmp, " in group 2 ... ",
                appendLF = FALSE)
      }
      
      calcAssoRes <- .calcAssociation(countMat = counts2, measure = measure,
                                   measurePar = measurePar, verbose = verbose)
      
      measureOut2 <- calcAssoRes$measureOut
      assoMat2 <- calcAssoRes$assoMat
      
      if (verbose %in% 2:3) message("Done.")
      
    } else {
      measureOut2 <- assoMat2 <- NULL
    }
    
  } else {
    assoMat1 <- data
    assoMat2 <- data2
    measureOut1 <- measureOut2 <- NULL
    counts1 <- counts2 <- NULL
    countsJointOrig <- NULL
    countsOrig1 <- countsOrig2 <- NULL
    groups <- NULL
  }
  
  if (distNet) {
    
    dissEst1 <- assoMat1
    
    if (any(is.infinite(dissEst1)) & scaleDiss) {
      scaleDiss <- FALSE
      warning("Dissimilarity matrix contains infinite values and cannot be ", 
              "scaled to [0,1].")
    }
    
    if (scaleDiss) {
      assoUpper <- assoMat1[upper.tri(assoMat1)]
      
      if (length(assoUpper) == 1) {
        warning("Network consists of only two nodes.")
        assoMat1[1,2] <- assoMat1[2,1] <- 1
        
      } else {
        assoMat1 <- (assoMat1 - min(assoUpper)) / 
          (max(assoUpper) - min(assoUpper))
        
        diag(assoMat1) <- 0
      }
    }
    
    dissScale1 <- assoMat1
    
    if (verbose %in% 2:3) {
      if (sparsMethod != "none") {
        message("\nSparsify dissimilarities via '", sparsMethod, "' ... ",
                appendLF = FALSE)
      }
    }
    
    sparsReslt <- .sparsify(assoMat = assoMat1,
                            countMat = counts1,
                            sampleSize = sampleSize[1],
                            measure = measure,
                            measurePar = measurePar,
                            assoType = assoType,
                            sparsMethod = sparsMethod,
                            thresh = thresh[1],
                            alpha = alpha[1],
                            adjust = adjust,
                            lfdrThresh = lfdrThresh[1],
                            trueNullMethod = trueNullMethod,
                            nboot = nboot,
                            assoBoot = assoBoot,
                            softThreshType = softThreshType,
                            softThreshPower = softThreshPower[1],
                            softThreshCut = softThreshCut[1],
                            cores = cores,
                            logFile = logFile,
                            kNeighbor = kNeighbor,
                            knnMutual = knnMutual,
                            verbose = verbose,
                            seed = seed)
    
    if (verbose %in% 2:3 & sparsMethod != "none") message("Done.")
    
    assoMat1 <- NULL
    assoEst1 <- NULL
    dissMat1 <- sparsReslt$assoNew
    power1 <- sparsReslt$power
    simMat1 <- .transToSim(x = dissMat1, simFunc = simFunc, 
                            simFuncPar = simFuncPar)
    adjaMat1 <- .transToAdja(x = simMat1, weighted = weighted)
    
    if (twoNets) {
      dissEst2 <- assoMat2
      
      if (scaleDiss) {
        assoUpper <- assoMat2[upper.tri(assoMat2)]
        
        if (length(assoUpper) == 1) {
          warning("Network consists of only two nodes.")
          assoMat2[1,2] <- assoMat2[2,1] <- 1
          
        } else {
          assoMat2 <- (assoMat2 - min(assoUpper)) / 
            (max(assoUpper) - min(assoUpper))
          
          diag(assoMat2) <- 0
        }
        
      }
      dissScale2 <- assoMat2
      
      if (verbose %in% 2:3) {
        if (sparsMethod != "none") {
          message("\nSparsify dissimilarities in group 2 ... ",
                  appendLF = FALSE)
        }
      }
      
      sparsReslt <- .sparsify(assoMat = assoMat2,
                              countMat = counts2,
                              sampleSize = sampleSize[2],
                              measure = measure,
                              measurePar = measurePar,
                              assoType = assoType,
                              sparsMethod = sparsMethod,
                              thresh = thresh[2],
                              alpha = alpha[2],
                              adjust = adjust,
                              lfdrThresh = lfdrThresh[2],
                              trueNullMethod = trueNullMethod,
                              nboot = nboot,
                              assoBoot = assoBoot,
                              softThreshType = softThreshType,
                              softThreshPower = softThreshPower[2],
                              softThreshCut = softThreshCut[2],
                              cores = cores,
                              logFile = logFile,
                              kNeighbor = kNeighbor,
                              knnMutual = knnMutual,
                              verbose = verbose,
                              seed = seed)
      
      if (verbose %in% 2:3 & sparsMethod != "none") message("Done.")
      
      assoMat2 <- NULL
      assoEst2 <- NULL
      dissMat2 <- sparsReslt$assoNew
      power2 <- sparsReslt$power
      simMat2 <- .transToSim(x = dissMat2, simFunc = simFunc,
                              simFuncPar = simFuncPar)
      adjaMat2 <- .transToAdja(x = simMat2, weighted = weighted)
      
    } else {
      dissEst2 <- dissScale2 <- assoMat2 <- assoEst2 <- dissMat2 <-
        power2 <- simMat2 <- adjaMat2 <- NULL
    }
    
    assoBoot1 <- assoBoot2 <- NULL
    
  } else { # association network
    if (verbose %in% 2:3) {
      if (sparsMethod != "none") {
        message("\nSparsify associations via '", sparsMethod, "' ... ",
                appendLF = FALSE)
      }
    }
    
    sparsReslt <- .sparsify(assoMat = assoMat1,
                            countMat = counts1,
                            sampleSize = sampleSize[1],
                            measure = measure,
                            measurePar = measurePar,
                            assoType = assoType,
                            sparsMethod = sparsMethod,
                            thresh = thresh[1],
                            alpha = alpha[1],
                            adjust = adjust,
                            lfdrThresh = lfdrThresh[1],
                            trueNullMethod = trueNullMethod,
                            nboot = nboot,
                            assoBoot = assoBoot,
                            softThreshType = softThreshType,
                            softThreshPower = softThreshPower[1],
                            softThreshCut = softThreshCut[1],
                            cores = cores,
                            logFile = logFile,
                            kNeighbor = kNeighbor,
                            knnMutual = knnMutual,
                            verbose = verbose,
                            seed = seed)
    
    if (verbose %in% 2:3 & sparsMethod != "none") message("Done.")
    assoEst1 <- assoMat1
    assoMat1 <- sparsReslt$assoNew
    power1 <- sparsReslt$power
    dissEst1 <- dissScale1 <- NULL
    
    dissMat1 <- .transToDiss(x = assoMat1, dissFunc = dissFunc,
                              dissFuncPar = dissFuncPar)
    
    if (sparsMethod == "softThreshold") {
      simMat1 <- sparsReslt$simMat
      adjaMat1 <- assoMat1
      assoBoot1 <- NULL
      
    } else {
      simMat1 <- .transToSim(x = dissMat1, simFunc = simFunc,
                              simFuncPar = simFuncPar)
      
      adjaMat1 <- .transToAdja(x = simMat1, weighted = weighted)
      
      if (sparsMethod == "bootstrap" && !is.null(assoBoot) && 
          !is.list(assoBoot) && assoBoot == TRUE) {
        assoBoot1 <- sparsReslt$assoBoot
      } else {
        assoBoot1 <- NULL
      }
    }
    
    if (twoNets) {
      if (verbose %in% 2:3) {
        if (sparsMethod != "none") {
          message("\nSparsify associations in group 2 ... ",
                  appendLF = FALSE)
        }
      }
      
      sparsReslt <- .sparsify(assoMat = assoMat2,
                              countMat = counts2,
                              sampleSize = sampleSize[2],
                              measure = measure,
                              measurePar = measurePar,
                              assoType = assoType,
                              sparsMethod = sparsMethod,
                              thresh = thresh[2],
                              alpha = alpha[2],
                              adjust = adjust,
                              lfdrThresh = lfdrThresh[2],
                              trueNullMethod = trueNullMethod,
                              nboot = nboot,
                              assoBoot = assoBoot,
                              softThreshType = softThreshType,
                              softThreshPower = softThreshPower[2],
                              softThreshCut = softThreshCut[2],
                              cores = cores,
                              logFile = logFile,
                              kNeighbor = kNeighbor,
                              knnMutual = knnMutual,
                              verbose = verbose,
                              seed = seed)
      
      if (verbose %in% 2:3 & sparsMethod != "none") message("Done.")
      assoEst2 <- assoMat2
      assoMat2 <- sparsReslt$assoNew
      power2 <- sparsReslt$power
      dissEst2 <- dissScale2 <- NULL
      
      dissMat2 <- .transToDiss(x = assoMat2, dissFunc = dissFunc,
                                dissFuncPar = dissFuncPar)
      
      if (sparsMethod == "softThreshold") {
        simMat2 <- sparsReslt$simMat
        adjaMat2 <- assoMat2
        assoBoot2 <- NULL
        
      } else {
        simMat2 <- .transToSim(x = dissMat2, simFunc = simFunc,
                                simFuncPar = simFuncPar)
        
        adjaMat2 <- .transToAdja(x = simMat2, weighted = weighted)
        
        if (sparsMethod == "bootstrap" && !is.null(assoBoot) && 
            !is.list(assoBoot) && assoBoot == TRUE) {
          assoBoot2 <- sparsReslt$assoBoot
        } else {
          assoBoot2 <- NULL
        }
      }
      
    } else {
      dissEst2 <- dissScale2 <- assoMat2 <- assoEst2 <- dissMat2 <-
        power2 <- simMat2 <- adjaMat2 <- assoBoot2 <- NULL
    }
    
  }
  
  #=============================================================================
  # Check if networks are empty
  
  diag_indices <- diag(nrow(adjaMat1))
  isempty1 <- all(adjaMat1[!diag_indices] == 0)
  
  if (isempty1 && verbose > 0) {
    message("\nNetwork 1 has no edges.")
  }
  
  if (twoNets) {
    isempty2 <- all(adjaMat2[!diag_indices] == 0)
    
    if (isempty2 && verbose > 0) {
      message("Network 2 has no edges.")
    }
  }
  
  #=============================================================================
  # Create edge list
  
  if (isempty1) {
    edgelist1 <- NULL
    
  } else {
    g <- igraph::graph_from_adjacency_matrix(adjaMat1, weighted = TRUE,
                                     mode = "undirected", diag = FALSE)
    
    edgelist1 <- data.frame(igraph::as_edgelist(g))
    colnames(edgelist1) <- c("v1", "v2")
    
    if (!is.null(assoMat1)) {
      edgelist1$asso <- sapply(1:nrow(edgelist1), function(i) {
        assoMat1[edgelist1[i, 1], edgelist1[i, 2]]
      })
    }
    
    edgelist1$diss <- sapply(1:nrow(edgelist1), function(i) {
      dissMat1[edgelist1[i, 1], edgelist1[i, 2]]
    })
    
    if (all(adjaMat1 %in% c(0,1))) {
      edgelist1$sim <-sapply(1:nrow(edgelist1), function(i) {
        simMat1[edgelist1[i, 1], edgelist1[i, 2]]
      })
    }
    
    edgelist1$adja <- sapply(1:nrow(edgelist1), function(i) {
      adjaMat1[edgelist1[i, 1], edgelist1[i, 2]]
    })
  }
  
  if (twoNets && !isempty2) {
    g <- igraph::graph_from_adjacency_matrix(adjaMat2, weighted = TRUE, 
                                     mode = "undirected", diag = FALSE)
    
    edgelist2 <- data.frame(igraph::as_edgelist(g))
    colnames(edgelist2) <- c("v1", "v2")
    
    if (!is.null(assoMat2)) {
      edgelist2$asso <- sapply(1:nrow(edgelist2), function(i) {
        assoMat2[edgelist2[i, 1], edgelist2[i, 2]]
      })
    }
    
    edgelist2$diss <- sapply(1:nrow(edgelist2), function(i) {
      dissMat2[edgelist2[i, 1], edgelist2[i, 2]]
    })
    
    if (all(adjaMat2 %in% c(0, 1))) {
      edgelist2$sim <- sapply(1:nrow(edgelist2), function(i) {
        simMat2[edgelist2[i, 1], edgelist2[i, 2]]
      })
    }
    
    edgelist2$adja <- sapply(1:nrow(edgelist2), function(i) {
      adjaMat2[edgelist2[i, 1], edgelist2[i, 2]]
    })
  } else {
    edgelist2 <- NULL
  }
  
  #=============================================================================
  output <- list()
  
  output$edgelist1 <- edgelist1
  output$edgelist2 <- edgelist2
  output$assoMat1 <- assoMat1
  output$assoMat2 <- assoMat2
  output$dissMat1 <- dissMat1
  output$dissMat2 <- dissMat2
  output$simMat1 <- simMat1
  output$simMat2 <- simMat2
  output$adjaMat1 <- adjaMat1
  output$adjaMat2 <- adjaMat2
  
  output$assoEst1 <- assoEst1
  output$assoEst2 <- assoEst2
  output$dissEst1 <- dissEst1
  output$dissEst2 <- dissEst2
  output$dissScale1 <- dissScale1
  output$dissScale2 <- dissScale2
  
  output$assoBoot1 <- assoBoot1
  output$assoBoot2 <- assoBoot2
  
  output$countMat1 <- countsOrig1
  output$countMat2 <- countsOrig2
  if (!is.null(countsJointOrig)) output$countsJoint <- countsJointOrig
  output$normCounts1 <- counts1
  output$normCounts2 <- counts2
  output$measureOut1 <- measureOut1
  output$measureOut2 <- measureOut2
  
  output$groups <- groups
  output$matchDesign <- matchDesign
  output$sampleSize <- sampleSize
  output$softThreshPower <- list(power1 = power1, 
                                 power2 = power2) # calculated power
  output$assoType <- assoType
  output$twoNets <- twoNets
  
  output$parameters <- list(
    dataType = dataType,
    group = group,
    filtTax = filtTax,
    filtTaxPar = filtTaxPar,
    filtSamp = filtSamp,
    filtSampPar = filtSampPar,
    jointPrepro = jointPrepro,
    zeroMethod = zeroMethod,
    zeroPar = zeroPar,
    needfrac = needfrac,
    needint = needint,
    normMethod = normMethod,
    normPar = normPar,
    measure = measure,
    measurePar = measurePar,
    sparsMethod = sparsMethod,
    thresh = thresh,
    adjust = adjust,
    trueNullMethod = trueNullMethod,
    alpha = alpha,
    lfdrThresh = lfdrThresh,
    nboot = nboot,
    softThreshType = softThreshType,
    softThreshPower = softThreshPower,
    softThreshCut = softThreshCut,
    kNeighbor = kNeighbor,
    knnMutual = knnMutual,
    dissFunc = dissFunc,
    dissFuncPar = dissFuncPar,
    simFunc = simFunc,
    simFuncPar = simFuncPar,
    scaleDiss = scaleDiss,
    weighted = weighted,
    sampleSize = sampleSize
  )
  
  output$call = match.call()
  
  class(output) <- "microNet"
  return(output)
  
}

# ===== End R/netConstruct.R =====

# ===== Begin R/plot.diffNet.R =====

#' Plot method for objects of class diffnet
#'
#' @param x object of class \code{diffnet} (returned by 
#'   \code{\link{diffnet}}) containing the adjacency matrix, whose entries are 
#'   absolute differences between associations.
#' @param adjusted logical indicating whether the adjacency matrix based on 
#'   adjusted p-values should be used. Defaults to \code{TRUE}. If \code{FALSE}, 
#'   the adjacency matrix is based on non-adjusted p-values. Ignored 
#'   for the discordant method.
#' @param layout indicates the layout used for defining node positions. Can be
#'   a character with one of the layouts provided by
#'   \code{\link[qgraph]{qgraph}}: \code{"spring"}(default), \code{"circle"},
#'   or \code{"groups"}. Alternatively, the layouts provided by igraph (see
#'   \code{\link[igraph:layout_]{layout_}}) are accepted (must be given as
#'   character, e.g. \code{"layout_with_fr"}). Can also be a matrix with row
#'   number equal to the  number of nodes and two columns corresponding to the x
#'   and y coordinate.
#' @param repulsion positive numeric value indicating the strength of repulsive
#'   forces in the "spring" layout. Nodes are placed closer together for smaller
#'   values and further apart for higher values. See the \code{repulsion}
#'   argument of \code{\link[qgraph]{qgraph}}.
#' @param labels defines the node labels. Can be a character vector with an
#'   entry for each node. If \code{FALSE}, no labels are plotted. Defaults to
#'   the row/column names of the association matrices.
#'   Ignored if node labels are defined via \code{labels}. NetCoMi's function 
#'   \code{\link{editLabels}()} is used for label editing.
#'   Available options are:
#'   \describe{
#'   \item{\code{"intelligent"}}{Elements of \code{charToRm} are removed,
#'   labels are shortened to length \code{labelLength}, and duplicates are
#'   removed using \code{labelPattern}.}
#'   \item{\code{"simple"}}{Elements of \code{charToRm} are  removed and labels
#'   are shortened to length \code{labelLength}.}
#'   \item{\code{"none"}}{Default. Original dimnames of the adjacency matrices 
#'   are used.} }
#' @param shortenLabels character indicating how to shorten the labels. 
#'   Available options are:
#'   \describe{
#'   \item{\code{"intelligent"}}{Elements of \code{charToRm} are removed,
#'   labels are shortened to length \code{labelLength}, and duplicates are
#'   removed using \code{labelPattern}.}
#'   \item{\code{"simple"}}{Elements of \code{charToRm} are  removed and labels
#'   are shortened to length \code{labelLength}.}
#'   \item{\code{"none"}}{Default. Labels are not shortened.} }
#' @param labelLength integer defining the length to which labels shall
#'   be shortened if \code{shortenLabels} is set to \code{"simple"} or 
#'   \code{"intelligent"}. Defaults to 6.
#' @param labelPattern vector of three or five elements, which is used if 
#'   argument \code{shortenLabels} is set to \code{"intelligent"}. 
#'   If cutting a label to length \code{labelLength} leads to duplicates, 
#'   the label is shortened according to \code{labelPattern}, 
#'   where the first entry gives the length of the first part, 
#'   the second entry is used a separator, and the third entry
#'   is the length of the third part. If \code{labelPattern} has five elements 
#'   and the shortened labels are still not unique, 
#'   the fourth element serves as further separator, and the fifth element gives
#'   the length of the last label part. Defaults to c(5, "'", 3, "'", 3).
#'   If the data contains, for example, three bacteria "Streptococcus1",
#'   "Streptococcus2" and "Streptomyces", they are by default shortened to 
#'   "Strep'coc'1", "Strep'coc'2", and "Strep'myc".
#' @param charToRm vector with characters to remove from node names. Ignored if
#'   labels are given via \code{labels}.
#' @param labelScale logical. If \code{TRUE}, node labels are scaled according 
#'   to node size
#' @param labelFont integer defining the font of node labels. Defaults to 1.
#' @param rmSingles logical. If \code{TRUE}, unconnected nodes are removed.
#' @param nodeColor character or numeric value specifying node colors. Can also
#'   be a vector with a color for each node.
#' @param nodeTransp an integer between 0 and 100 indicating the transparency of
#'   node colors. 0 means no transparency, 100 means full transparency. Defaults
#'   to 60.
#' @param borderWidth numeric specifying the width of node borders. Defaults to
#'   1.
#' @param borderCol character specifying the color of node borders. Defaults to
#'   "gray80"
#' @param edgeFilter character indicating whether and how edges should be
#'   filtered. Possible values are \code{"none"} (all edges are shown) and
#'   \code{"highestDiff"} (the first x edges with highest absolute difference
#'   are shown). x is defined by \code{edgeFilterPar}.
#' @param edgeFilterPar numeric value specifying the "x" in \code{edgeFilter}.
#' @param edgeWidth numeric specifying the edge width. See argument
#'   \code{"edge.width"} of \code{\link[qgraph]{qgraph}}.
#' @param edgeTransp an integer between 0 and 100 indicating the transparency of
#'   edge colors. 0 means no transparency (default), 100 means full transparency.
#' @param edgeCol character vector specifying the edge colors. Must be of length
#'   6 for the discordant method (default: c("hotpink", "aquamarine", "red",
#'   "orange", "green", "blue")) and of lengths 9 for permutation tests and
#'   Fisher's z-test (default: c("chartreuse2", "chartreuse4", "cyan",
#'   "magenta", "orange", "red", "blue", "black", "purple")).
#' @param title optional character string for the main title.
#' @param legend logical. If \code{TRUE}, a legend is plotted.
#' @param legendPos either a character specifying the legend's position or a 
#'   numeric vector with two elements giving the x and y coordinates of the 
#'   legend. See the description of the x and y arguments of 
#'   \code{\link[graphics]{legend}} for details.
#' @param legendGroupnames a vector with two elements giving the group names
#'   shown in the legend.
#' @param legendTitle character specifying the legend title.
#' @param legendArgs list with further arguments passed to 
#'   \code{\link[graphics]{legend}}.
#' @param cexNodes numeric scaling node sizes. Defaults to 1.
#' @param cexLabels numeric scaling node labels. Defaults to 1.
#' @param cexTitle numeric scaling the title. Defaults to 1.2.
#' @param cexLegend numeric scaling the legend size. Defaults to 1.
#' @param mar a numeric vector of the form c(bottom, left, top, right) defining
#'   the plot margins. Works similar to the \code{mar} argument in
#'   \code{\link[graphics]{par}}. Defaults to c(2,2,4,6).
#' @param ... further arguments being passed to \code{\link[qgraph]{qgraph}}.
#' @param repulsion integer specifying repulse radius in the spring layout; for
#'   a value lower than 1, nodes are placed further apart
#' @seealso \code{\link{diffnet}}, \code{\link{netConstruct}}
#' @importFrom qgraph qgraph
#' @method plot diffnet
#' @export

plot.diffnet <- function(x,
                         adjusted = TRUE,
                         layout = NULL,
                         repulsion = 1,
                         labels = NULL,
                         shortenLabels = "none",
                         labelLength = 6,
                         labelPattern = c(5, "'", 3, "'", 3),
                         charToRm = NULL,
                         labelScale = TRUE,
                         labelFont = 1,
                         rmSingles = TRUE,
                         nodeColor = "gray90",
                         nodeTransp = 60,
                         borderWidth = 1,
                         borderCol = "gray80",
                         edgeFilter = "none",
                         edgeFilterPar = NULL,
                         edgeWidth = 1,
                         edgeTransp = 0,
                         edgeCol = NULL,
                         title = NULL,
                         legend = TRUE,
                         legendPos = "topright",
                         legendGroupnames = NULL,
                         legendTitle = NULL,
                         legendArgs = NULL,
                         cexNodes = 1,
                         cexLabels = 1,
                         cexTitle = 1.2,
                         cexLegend = 1,
                         mar = c(2,2,4,6),
                         ...) {
  
  # Check input arguments
  argsIn <- as.list(environment())
  
  argsOut <- .checkArgsPlotDiff(argsIn)
  
  for (i in 1:length(argsOut)) {
    assign(names(argsOut)[i], argsOut[[i]])
  }
  
  #-----------------------------------------------------------------------------
  corrMat1 <- x$assoMat1
  corrMat2 <- x$assoMat2
  
  isAdjust <- FALSE
  
  if (is.null(x$diffAdjustMat)) {
    diffMat <- x$diffMat
    
  } else {
    if (adjusted) {
      diffMat <- x$diffAdjustMat
      
      if (x$adjusted != "none") {
        isAdjust <- TRUE
      }

    } else {
      diffMat <- x$diffMat
    }
  }
  
  if (all(diffMat == 0)) {
    if (isAdjust) {
      stop("There are no differential correlations to plot ",
           "(after multiple testing adjustment).")
    } else {
      stop("There are no differential correlations to plot.")
    }
  }
  
  if (edgeFilter != "none") {
    
    if (edgeFilter == "highestDiff") {
      diffabssort <- sort(abs(diffMat[lower.tri(diffMat)]), decreasing = TRUE)
      cutval <- diffabssort[edgeFilterPar]
      diffMat[diffMat < cutval] <- 0
    }
    
  }
  
  if (rmSingles) {
    corrMat1.orig <- corrMat1
    corrMat2.orig <- corrMat2
    diffMat.orig <- diffMat
    
    zeros <- sapply(1:nrow(diffMat), function(i) { all(diffMat[i, ] == 0) })
    names(zeros) <- colnames(diffMat)
    
    
    if (any(zeros)) {
      torm <- which(zeros == TRUE)
    } else {
      torm <- NULL
    }
    
    if (length(torm) != 0) corrMat1 <- corrMat1[-torm, -torm]
    if (length(torm) != 0) corrMat2 <- corrMat2[-torm, -torm]
    if (length(torm) != 0) diffMat <- diffMat[-torm, -torm]
    
    kept <- colnames(diffMat.orig)[which(colnames(diffMat.orig) %in% 
                                           colnames(diffMat))]
    
  }
  
  if (legend) {
    if (is.null(legendTitle)) {
      legendTitle = "Associations"
    }
    if (is.null(legendGroupnames)) {
      
      legtitle1 <- paste0("group '" , x$groups[1], "'" )
      legtitle2 <- paste0("group '" , x$groups[2], "'" )
      
    } else {
      stopifnot(is.vector(legendGroupnames))
      stopifnot(length(legendGroupnames) == 2)
      legtitle1 <- legendGroupnames[1]
      legtitle2 <- legendGroupnames[2]
    }
  }
  
  #=============================================================================
  # define edge colors
  
  if (x$diffMethod == "discordant") {
    
    # create color matrix
    if (is.null(edgeCol)) {
      edgeCol <- c("hotpink", "aquamarine", "red", "orange", "green", "blue")
    } else {
      stopifnot(length(edgeCol) == 6)
    }
    
    if (edgeTransp > 0) {
      colVec <- colToTransp(colVec, edgeTransp)
    }
    
    classMat <- x$classMat
    edgeColMat <- classMat
    
    for (i in 1:nrow(edgeColMat)) {
      for (j in 1:ncol(edgeColMat)) {
        if (classMat[i,j] %in% c(1,5,9)) edgeColMat[i,j] <- "black"
        if (classMat[i,j] == 2) edgeColMat[i,j] <- edgeCol[3]
        if (classMat[i,j] == 3) edgeColMat[i,j] <- edgeCol[5]
        if (classMat[i,j] == 4) edgeColMat[i,j] <- edgeCol[1]
        if (classMat[i,j] == 6) edgeColMat[i,j] <- edgeCol[6]
        if (classMat[i,j] == 7) edgeColMat[i,j] <- edgeCol[2]
        if (classMat[i,j] == 8) edgeColMat[i,j] <- edgeCol[4]
      }
    }
    
    
  } else {
    
    if (is.null(edgeCol)) {
      edgeCol <- c("chartreuse2", "chartreuse4", "cyan", "magenta", "orange",
                   "red", "blue", "black", "purple")
    } else {
      stopifnot(length(edgeCol) == 9)
    }
    
    
    # transform correlation matrices to vectors
    lowtri <- lower.tri(corrMat1, diag = FALSE)
    corrVec1 <- corrMat1[lowtri]
    corrVec2 <- corrMat2[lowtri]
    vector_names <- .getVecNames(t(corrMat1))
    names(corrVec1) <- vector_names
    names(corrVec2) <- vector_names
    
    colVec <- rep("black", length(corrVec1))
    if (any(corrVec1==0) || any(corrVec2 == 0)) {
      colVec[corrVec1 > 0 & corrVec2 > 0] <- edgeCol[1]
      colVec[corrVec1 > 0 & corrVec2 == 0] <- edgeCol[2]
      colVec[corrVec1 > 0 & corrVec2 < 0] <- edgeCol[3]
      colVec[corrVec1 < 0 & corrVec2 > 0] <- edgeCol[4]
      colVec[corrVec1 < 0 & corrVec2 == 0] <- edgeCol[5]
      colVec[corrVec1 < 0 & corrVec2 < 0] <- edgeCol[6]
      colVec[corrVec1 == 0 & corrVec2 > 0] <- edgeCol[7]
      colVec[corrVec1 == 0 & corrVec2 == 0] <- edgeCol[8]
      colVec[corrVec1 == 0 & corrVec2 < 0] <- edgeCol[9]
    } else {
      edgeCol <- edgeCol[c(1,3,4,6)]
      colVec[corrVec1 > 0 & corrVec2 > 0] <- edgeCol[1]
      colVec[corrVec1 > 0 & corrVec2 < 0] <- edgeCol[2]
      colVec[corrVec1 < 0 & corrVec2 > 0] <- edgeCol[3]
      colVec[corrVec1 < 0 & corrVec2 < 0] <- edgeCol[4]
    }
    
    if (edgeTransp > 0) {
      colVec <- colToTransp(colVec, edgeTransp)
    }
    
    edgeColMat <- corrMat1
    edgeColMat[lower.tri(edgeColMat)] <- colVec
    edgeColMat <- t(edgeColMat)
    edgeColMat[lower.tri(edgeColMat)] <- colVec
  }
  
  
  
  if (rmSingles) {
    edgeColMat <- edgeColMat[kept, kept]
  }
  
  #=============================================================================
  
  nodeSize <- (7*exp(-ncol(diffMat)/80)+1) * cexNodes
  
  if (is.null(title)) {
    main <- "Differential network"
  } else if (title == FALSE) {
    main <- ""
  } else {
    stopifnot(is.character(title))
    main <- title
  }
  
  #=============================================================================
  # rename taxa
  
  if (is.null(labels)) {
    
    labelsout <- editLabels(rownames(diffMat), 
                            shortenLabels = shortenLabels,
                            labelLength = labelLength,
                            labelPattern = labelPattern,
                            addBrack = TRUE,
                            charToRm = charToRm,
                            verbose = FALSE)
    
  } else if (is.logical(labels)) {
    labelsout <- labels
  } else {
    labelsout <- labels[kept]
  }
  
  #=============================================================================
  # node colors
  if (nodeTransp > 0) {
    nodeColor <- colToTransp(nodeColor, nodeTransp)
  }
  
  #=============================================================================
  
  
  q <- qgraph(diffMat, layout = layout, color = nodeColor,
              label.scale = labelScale, labels = labelsout,
              label.font = labelFont, label.cex = cexLabels, vsize = nodeSize,
              border.color = borderCol, border.width = borderWidth,
              edge.color = edgeColMat, edge.width = edgeWidth,
              repulsion = repulsion, mar = mar, ...)
  
  if (legend) {
    
    leg_args <- as.list(legendArgs)
    
    if (is.character(legendPos)) {
      leg_args$x <- legendPos
      leg_args$y <- NULL
    } else {
      if (length(legendPos) != 2 || !is.numeric(legendPos)) {
        stop("'legendPos' must be either a character value or a numeric vector ",
             "with two elements.")
      }
      leg_args$x <- legendPos[1]
      leg_args$y <- legendPos[2]
    }
    
    if (x$diffMethod %in% c("discordant")) {
      
      leg_args$legend <- c(legtitle1, 0, 0, "-", "-", "+", "+", 
                           legtitle2, "-", "+", 0, "+", 0, "-")
      leg_args$col <- c("#FFFFFF00", edgeCol, rep("#FFFFFF00", 7))
      leg_args$lty <- c(rep(1,7), rep(-1,7))
      leg_args$pch <- c(rep(-1, 7), rep(20,7))
      
    } else {
      if (length(edgeCol) == 9) {
        
        leg_args$legend <- c(legtitle1, "+", "+", "+", "-", "-", "-", 0, 0, 0, 
                             legtitle2, "+", 0, "-", "+", 0, "-", "+", 0, "-")
        leg_args$col <- c("#FFFFFF00", edgeCol, rep("#FFFFFF00", 10))
        leg_args$lty <- c(rep(1,10), rep(-1,10))
        leg_args$pch <- c(rep(-1, 10), rep(20,10))
        
      } else {
        leg_args$legend <- c(legtitle1, "+", "+", "-", "-", 
                             legtitle2, "+", "-", "+", "-")
        leg_args$col <- c("#FFFFFF00", edgeCol, rep("#FFFFFF00", 5))
        leg_args$lty <- c(rep(1,5), rep(-1,5))
        leg_args$pch <- c(rep(-1, 5), rep(20,5))
      }
    }
    
    leg_args$cex <- cexLegend
    leg_args$title <- legendTitle
    leg_args$ncol <- 2
    if (is.null(leg_args$lwd)) leg_args$lwd <- 2
    
    do.call("legend", leg_args)
  }
  
  if (main != "") {
    title(main = list(main, cex = cexTitle ))
  }
  
  lay <- q$layout
  rownames(lay) <- colnames(diffMat)
  invisible(lay)
  
}


# ===== End R/plot.diffNet.R =====

# ===== Begin R/plot.microNetProps.R =====

#' @title Plot Method for microNetProps Objects
#'
#' @description Plotting objects of class \code{microNetProps}.
#'
#' @aliases plot plot.microNetProps
#' @usage \method{plot}{microNetProps}(x,
#'   layout = "spring",
#'   sameLayout = FALSE,
#'   layoutGroup = "union",
#'   repulsion = 1,
#'   groupNames = NULL,
#'   groupsChanged = FALSE,
#'   labels = NULL,
#'   shortenLabels = "none",
#'   labelLength = 6L,
#'   labelPattern = c(5, "'", 3, "'", 3),
#'   charToRm = NULL,
#'   labelScale = TRUE,
#'   labelFont = 1,
#'   labelFile = NULL,
#'
#'   # Nodes:
#'   nodeFilter = "none",
#'   nodeFilterPar = NULL,
#'   rmSingles = "none",
#'   nodeSize = "fix",
#'   normPar = NULL,
#'   nodeSizeSpread = 4,
#'   nodeColor = "cluster",
#'   colorVec = NULL,
#'   featVecCol = NULL,
#'   sameFeatCol = TRUE,
#'   sameClustCol = TRUE,
#'   sameColThresh = 2L,
#'   nodeShape = NULL,
#'   featVecShape = NULL,
#'   nodeTransp = 60,
#'   borderWidth = 1,
#'   borderCol = "gray80",
#'
#'   # Hubs:
#'   highlightHubs = TRUE,
#'   hubTransp = NULL,
#'   hubLabelFont = NULL,
#'   hubBorderWidth = NULL,
#'   hubBorderCol = "black",
#'
#'   # Edges:
#'   edgeFilter = "none",
#'   edgeFilterPar = NULL,
#'   edgeInvisFilter = "none",
#'   edgeInvisPar = NULL,
#'   edgeWidth = 1,
#'   negDiffCol = TRUE,
#'   posCol = NULL,
#'   negCol = NULL,
#'   cut = NULL,
#'   edgeTranspLow = 0,
#'   edgeTranspHigh = 0,
#'
#'   # Additional arguments:
#'   cexNodes = 1,
#'   cexHubs = 1.2,
#'   cexLabels = 1,
#'   cexHubLabels = NULL,
#'   cexTitle = 1.2,
#'   showTitle = NULL,
#'   title1 = NULL,
#'   title2 = NULL,
#'   mar = c(1, 3, 3, 3),
#'   doPlot = TRUE,
#'   ...)
#'
#' @param x  object of class \code{microNetProps}
#' @param layout  indicates the layout used for defining node positions. Can be
#'   a character with one of the layouts provided by
#'   \code{\link[qgraph]{qgraph}}: \code{"spring"} (default), \code{"circle"},
#'   or \code{"groups"}. Alternatively, the layouts provided by igraph (see
#'   \code{\link[igraph:layout_]{layout_}} are accepted (must be given as
#'   character, e.g. \code{"layout_with_fr"}). Can also be a matrix with row
#'   number equal to the number of nodes and two columns corresponding to the x
#'   and y coordinate.
#' @param sameLayout logical. Indicates whether the same layout should be used
#'   for both networks. Ignored if \code{x} contains only one network. See
#'   argument \code{layoutGroup}.
#' @param layoutGroup  numeric or character. Indicates the group, where the 
#'   layout is taken from if argument \code{sameLayout} is \code{TRUE}. 
#'   The layout is computed for group 1 (and adopted for group 2) if set to "1" 
#'   and it is computed for group 2 if set to "2". Can alternatively be set to
#'   "union" (default) to compute a union of both layouts, where the nodes are 
#'   placed as optimal as possible equally for both networks. 
#' @param repulsion positive numeric value indicating the strength of repulsive
#'   forces in the "spring" layout. Nodes are placed closer together for smaller
#'   values and further apart for higher values. See the \code{repulsion}
#'   argument of \code{\link[qgraph]{qgraph}}.
#' @param groupNames character vector with two entries naming the groups to
#'   which the networks belong. Defaults to the group names returned by 
#'   \code{\link{netConstruct}}: If the data set is split according to a group
#'   variable, its factor levels (in increasing order) are used. Ignored if
#'   arguments \code{title1} and \code{title2} are set or if a single network is
#'   plotted.
#' @param groupsChanged logical. Indicates the order in which the networks are
#'   plotted. If \code{TRUE}, the order is exchanged. See details. Defaults to
#'   \code{FALSE}.
#' @param labels defines the node labels. Can be a named character vector, which 
#'   is used for both groups (then, the adjacency matrices in \code{x} must 
#'   contain the same variables). 
#'   Can also be a list with two named vectors (names must match the row/column 
#'   names of the adjacency matrices). If \code{FALSE}, no labels are plotted. 
#'   Defaults to the row/column names of the adjacency matrices.
#' @param shortenLabels character indicating how to shorten node labels. 
#'   Ignored if node labels are defined via \code{labels}. NetCoMi's function 
#'   \code{\link{editLabels}()} is used for label editing.
#'   Available options are:
#'   \describe{
#'   \item{\code{"intelligent"}}{Elements of \code{charToRm} are removed,
#'   labels are shortened to length \code{labelLength}, and duplicates are
#'   removed using \code{labelPattern}.}
#'   \item{\code{"simple"}}{Elements of \code{charToRm} are  removed and labels
#'   are shortened to length \code{labelLength}.}
#'   \item{\code{"none"}}{Default. Original dimnames of the adjacency matrices 
#'   are used.} }
#' @param labelLength integer defining the length to which labels shall
#'   be shortened if \code{shortenLabels} is set to \code{"simple"} or 
#'   \code{"intelligent"}. Defaults to 6.
#' @param labelPattern vector of three or five elements, which is used if 
#'   argument \code{shortenLabels} is set to \code{"intelligent"}. 
#'   If cutting a label to length \code{labelLength} leads to duplicates, 
#'   the label is shortened according to \code{labelPattern}, 
#'   where the first entry gives the length of the first part, 
#'   the second entry is used a separator, and the third entry
#'   is the length of the third part. If \code{labelPattern} has five elements 
#'   and the shortened labels are still not unique, 
#'   the fourth element serves as further separator, and the fifth element gives
#'   the length of the last label part. Defaults to c(5, "'", 3, "'", 3).
#'   If the data contains, for example, three bacteria "Streptococcus1",
#'   "Streptococcus2" and "Streptomyces", they are by default shortened to 
#'   "Strep'coc'1", "Strep'coc'2", and "Strep'myc".
#' @param charToRm vector with characters to remove from node names. Ignored if
#'   labels are given via \code{labels}.
#' @param labelScale logical. If \code{TRUE}, node labels are scaled according 
#'   to node size
#' @param labelFont integer defining the font of node labels. Defaults to 1.
#' @param labelFile optional character of the form "<file name>.txt" naming a 
#'   file where the original and renamed node labels are stored. The file is 
#'   stored into the current working directory.
#' @param nodeFilter character indicating whether and how nodes should be
#'   filtered. Possible values are:
#'   \describe{
#'   \item{\code{"none"}}{Default. All nodes are plotted.}
#'   \item{\code{"highestConnect"}}{x nodes with highest connectivity (sum of
#'   edge weights) are plotted.}
#'   \item{\code{"highestDegree"}, \code{"highestBetween"}, 
#'   \code{"highestClose"}, \code{"highestEigen"}}{x nodes with highest
#'   degree/betweenness/closeness/eigenvector centrality are plotted.}
#'   \item{\code{"clustTaxon"}}{Only nodes belonging the same cluster as to
#'   variables that are given as character vector via  \code{nodeFilterPar}.}
#'   \item{\code{"clustMin"}}{Plotted are only nodes belonging to clusters with
#'   a minimum number of nodes of x.}
#'   \item{\code{"names"}}{Character vector with variable names to be 
#'   plotted}}\cr
#'   Necessary parameters (e.g. "x") are given via the argument
#'   \code{nodeFilterPar}.
#' @param nodeFilterPar parameters needed for the filtering method defined by
#'   \code{nodeFilter}.
#' @param rmSingles character value indicating how to handle unconnected nodes.
#'   Possible values are \code{"all"} (all single nodes are deleted),
#'   \code{"inboth"} (only nodes that are unconnected in both networks are
#'   removed) or \code{"none"} (default; no nodes are removed). Cannot be set to
#'   \code{"all"}, if the same layout is used for both networks.
#' @param nodeSize  character indicating how node sizes should be determined.
#'   Possible values are: \describe{
#'   \item{\code{"fix"}}{Default. All nodes have same size (hub size can be
#'   defined separately via \code{cexHubs}).}
#'   \item{\code{"degree"}, \code{"betweenness"}, \code{"closeness"},
#'   \code{"eigenvector"}}{Size scaled according to node's centrality}
#'   \item{\code{"counts"}}{Size scaled according to the sum of counts (of
#'   microbes or samples, depending on what nodes express).}
#'   \item{\code{"normCounts"}}{Size scaled according to the sum of normalized
#'   counts (of microbes or samples), which are exported by
#'   \code{netConstruct}.}
#'   \item{\code{"TSS", "fractions", "CSS", "COM", "rarefy", "VST", "clr", 
#'   "mclr"}}{Size scaled according to the sum of normalized
#'   counts. Available are the same options as for \code{normMethod} in
#'   \code{\link{netConstruct}}. Parameters are set via \code{normPar}.}
#'   }
#' @param normPar list with parameters passed to the function for normalization
#'   if \code{nodeSize} is set to a normalization method. Used analogously to
#'   \code{normPar} of \code{\link{netConstruct}()}.
#' @param nodeSizeSpread positive numeric value indicating the spread of node
#'   sizes. The smaller the value, the more similar are the node sizes. Node 
#'   sizes are calculated by: (x - min(x)) / (max(x) - min(x)) * nodeSizeSpread 
#'   + cexNodes. For \code{nodeSizeSpread = 4} (default) and 
#'   \code{cexNodes = 1}, node sizes range from 1 to 5.
#' @param nodeColor a character specifying the node colors. Possible values are
#'   \code{"cluster"} (colors according to determined clusters),
#'   \code{"feature"} (colors according to node's features defined by
#'   \code{featVecCol}), \code{"colorVec"} (the vector \code{colorVec}). For the
#'   former two cases, the colors can be specified via \code{colorVec}. If
#'   \code{colorVec} is not defined, the \code{rainbow} function from
#'   \code{grDevices} package  is used. Also accepted is a character value
#'   defining a color, which is used for all nodes. If \code{NULL}, "grey40" is
#'   used for all nodes.
#' @param colorVec a vector or list with two vectors used to specify node 
#'   colors. Different usage depending on the "nodeColor" argument:
#'   \describe{
#'   \item{\code{nodeColor = "cluster"}}{\code{colorVec} must be a vector. 
#'   Depending on the \code{sameClustCol} argument, the colors are used only in 
#'   one or both networks. If the vector is not long enough, a warning is 
#'   returned and colors from \code{rainbow()} are used for the remaining 
#'   clusters.}
#'   \item{\code{nodeColor = "feature"}}{Defines a color for each level of 
#'   \code{featVecCol}. Can be a list with two vectors used for the two networks 
#'   (for a single network, only the first element is used) or a vector, which 
#'   is used for both groups if two networks are plotted.}
#'   \item{\code{nodeColor = "colorVec"}}{\code{colorVec} defines a color for 
#'   each node implying that its names must match the node's names (which is 
#'   also ensured if names match the colnames of the original count matrix). 
#'   Can be a list with two vectors used for the two networks (for a single 
#'   network, only the first element is used) or a vector, which is used for 
#'   both groups if two networks are plotted.}}
#' @param featVecCol  a vector with a feature for each node. Used for coloring
#'   nodes if \code{nodeColor} is set to \code{"feature"}. Is coerced to a
#'   factor. If \code{colorVec} is given, its length must be larger than or
#'   equal to the number of feature levels.
#' @param sameFeatCol logical indicating whether the same color should be used 
#'   for same features in both networks (only used if two networks are plotted, 
#'   \code{nodeColor = "feature"}, and no color vector/list is given (via 
#'   \code{featVecCol})).
#' @param sameClustCol if TRUE (default) and two networks are plotted, clusters
#'   having at least \code{sameColThresh} nodes in common have the same color.
#'   Only used if \code{nodeColor} is set to \code{"cluster"}.
#' @param sameColThresh indicates how many nodes a cluster must have in common
#'   in the two groups to have the same color. See argument \code{sameClustCol}.
#'   Defaults to 2.
#' @param nodeShape character vector specifying node shapes. Possible values
#'   are \code{"circle"} (default), \code{"square"}, \code{"triangle"}, and
#'   \code{"diamond"}. If \code{featVecShape} is not \code{NULL}, the length of
#'   \code{nodeShape} must equal the number of factor levels given by
#'   \code{featVecShape}. Then, each shape is assigned to one factor level (in
#'   increasing order). If \code{featVecShape} is \code{NULL}, the first shape
#'   is used for all nodes. See the example.
#' @param featVecShape a vector with a feature for each node. If not \code{NULL},
#'   a different node shape is used for each feature. Is coerced to factor mode.
#'   The maximum number of factor levels is 4 corresponding to the four possible
#'   shapes defined via \code{nodeShape}.
#' @param nodeTransp an integer between 0 and 100 indicating the transparency of
#'   node colors. 0 means no transparency, 100 means full transparency. Defaults
#'   to 60.
#' @param borderWidth numeric specifying the width of node borders. Defaults to
#'   1.
#' @param borderCol character specifying the color of node borders. Defaults to
#'   "gray80"
#' @param highlightHubs logical indicating if hubs should be highlighted. If
#'   \code{TRUE}, the following features can be defined separately for hubs:
#'   transparency (by \code{hubTransp}), label font (by \code{hubLabelFont}),
#'   border width (by \code{hubBorderWidth}), and border color (by
#'   \code{hubBorderCol}).
#' @param hubTransp numeric between 0 and 100 specifying the color transparency
#'   of hub nodes. See argument \code{nodeTransp}. Defaults to
#'   \code{0.5*nodeTransp}. Ignored if \code{highlightHubs} is \code{FALSE}.
#' @param hubLabelFont integer specifying the label font of hub nodes. Defaults
#'   to \code{2*labelFont}. Ignored if \code{highlightHubs} is \code{FALSE}.
#' @param hubBorderWidth numeric specifying the border width of hub nodes.
#'   Defaults to \code{2*borderWidth}. Ignored if \code{highlightHubs} is
#'   \code{FALSE}.
#' @param hubBorderCol character specifying the border color of hub nodes.
#'   Defaults to \code{"black"}. Ignored if \code{highlightHubs} is 
#'   \code{FALSE}.
#' @param edgeFilter character specifying how edges are filtered. 
#'   Possible values are:
#'   \describe{
#'   \item{\code{"none"}}{Default. All edges are plotted.}
#'   \item{\code{"threshold"}}{For association networks, only edges 
#'   corresponding to an absolute association >= x are plotted. For 
#'   dissimilarity networks, only edges corresponding to a dissimilarity <= x 
#'   are plotted. The behavior is similar to that of sparsification via threshold 
#'   in netConstruct().}
#'   \item{\code{"highestWeight"}}{The first x edges with highest edge weight 
#'   are plotted.} 
#'   }
#'   x is defined by \code{edgeFilterPar}, respectively.
#' @param edgeFilterPar numeric specifying the "x" in \code{edgeFilter}.
#' @param edgeInvisFilter similar to \code{edgeFilter} but the edges are removed
#'   only after computing the layout so that edge removal does not influence the
#'   layout. Defaults to \code{"none"}.
#' @param edgeInvisPar numeric specifying the "x" in \code{edgeInvisFilter}.
#' @param edgeWidth numeric specifying the edge width. See argument
#'   \code{"edge.width"} of \code{\link[qgraph]{qgraph}}.
#' @param negDiffCol logical indicating if edges with a negative corresponding
#'   association should be colored different. If \code{TRUE} (default), argument
#'   \code{posCol} is used for edges with positive association and \code{negCol}
#'   for those with negative association. If \code{FALSE} and for dissimilarity
#'   networks, only \code{posCol} is used.
#' @param posCol vector (character or numeric) with one or two elements
#'   specifying the color of edges with positive weight and also for edges with
#'   negative weight if \code{negDiffCol} is set to \code{FALSE}. The first
#'   element is used for edges with weight below \code{cut} and the second for
#'   edges with weight above \code{cut}. If a single value is given, it is used
#'   for both cases. Defaults to \code{c("#009900", "darkgreen")}.
#' @param negCol vector (character or numeric) with one or two elements
#'   specifying the color of edges with negative weight. The first
#'   element is used for edges with absolute weight below \code{cut} and the
#'   second for edges with absolute weight above \code{cut}. If a single value
#'   is given, it is used for both cases. Ignored if \code{negDiffCol} is
#'   \code{FALSE}. Defaults to \code{c("red", "#BF0000")}.
#' @param cut defines the \code{"cut"} parameter of 
#'   \code{\link[qgraph]{qgraph}}. Can
#'   be either a numeric value (is used for both groups if two networks are
#'   plotted) or vector of length two. The default is set analogous to that in
#'   \code{\link[qgraph]{qgraph}}: "0 for graphs with less then 20 nodes. For
#'   larger graphs the cut value is automatically chosen to be equal to the
#'   maximum of the 75th quantile of absolute edge strengths or the edge
#'   strength corresponding to 2n-th edge strength (n being the number of
#'   nodes.)" If two networks are plotted, the mean of the two determined cut 
#'   parameters is used so that edge thicknesses are comparable.
#' @param edgeTranspLow numeric value between 0 and 100 specifying the
#'   transparency of edges with weight below \code{cut}. The higher this value,
#'   the higher the transparency.
#' @param edgeTranspHigh analogous to \code{edgeTranspLow}, but used for edges
#'   with weight ABOVE \code{cut}.
#' @param cexNodes numeric scaling node sizes. Defaults to 1.
#' @param cexHubs numeric scaling hub sizes. Only used if \code{nodeSize} is set
#'   to \code{"hubs"}.
#' @param cexLabels numeric scaling node labels. Defaults to 1. If set to 0, no
#'   node labels are plotted. 
#' @param cexHubLabels numeric scaling the node labels of hub nodes. Equals 
#'   \code{cexLabels} by default. Ignored, if \code{highlightHubs = FALSE}.
#' @param cexTitle numeric scaling title(s). Defaults to 1.2.
#' @param showTitle if \code{TRUE}, a title is shown for each network, which is
#'   either defined via \code{groupNames}, or \code{title1} and \code{title2}.
#'   Defaults to \code{TRUE} if two networks are plotted and \code{FALSE} for
#'   a single network.
#' @param title1 character giving a title for the first network.
#' @param title2 character giving a title for the second network (if existing).
#' @param mar a numeric vector of the form c(bottom, left, top, right) defining
#'   the plot margins. Works similar to the \code{mar} argument in
#'   \code{\link[graphics]{par}}. Defaults to c(1,3,3,3).
#' @param doPlot logical. If \code{FALSE}, the network plot is suppressed. 
#'   Useful for saving the output (e.g., the layout) without plotting.
#' @param ... further arguments being passed to \code{\link[qgraph]{qgraph}}, 
#'   which is used for network plotting.
#'
#' @return Returns (invisibly) a list with the following elements: \tabular{ll}{
#'   \code{q1,q2}\tab the qgraph object(s)\cr
#'   \code{layout}\tab layout(s) specifying node positions\cr
#'   \code{nodecolor}\tab one or two vectors with node colors (one for each 
#'   group) \cr
#'   \code{labels}\tab one or two vectors with node labels}
#'
#' @example man-roxygen/examples/plot.microNetProps_ex.R
#'
#' @importFrom  qgraph qgraph
#' @importFrom graphics par title
#' @importFrom grDevices rainbow
#' @importFrom stats quantile
#' @importFrom WGCNA labels2colors
#' @importFrom utils write.table
#' @method plot microNetProps
#' @export

plot.microNetProps <- function(x,
                               layout = "spring",
                               sameLayout = FALSE,
                               layoutGroup = "union",
                               repulsion = 1,
                               groupNames = NULL,
                               groupsChanged = FALSE,
                               labels = NULL,
                               shortenLabels = "none",
                               labelLength = 6L,
                               labelPattern = c(5, "'", 3, "'", 3),
                               charToRm = NULL,
                               labelScale = TRUE,
                               labelFont = 1,
                               labelFile = NULL,
                               #nodes
                               nodeFilter = "none",
                               nodeFilterPar = NULL,
                               rmSingles = "none",
                               nodeSize = "fix",
                               normPar = NULL,
                               nodeSizeSpread = 4,
                               nodeColor = "cluster",
                               colorVec = NULL,
                               featVecCol = NULL,
                               sameFeatCol = TRUE,
                               sameClustCol = TRUE,
                               sameColThresh = 2L,
                               nodeShape = NULL,
                               featVecShape = NULL,
                               nodeTransp = 60,
                               borderWidth = 1,
                               borderCol = "gray80",
                               #hubs
                               highlightHubs = TRUE,
                               hubTransp = NULL,
                               hubLabelFont = NULL,
                               hubBorderWidth = NULL,
                               hubBorderCol = "black",
                               #edges
                               edgeFilter = "none",
                               edgeFilterPar = NULL,
                               edgeInvisFilter = "none",
                               edgeInvisPar = NULL,
                               edgeWidth = 1,
                               negDiffCol = TRUE,
                               posCol = NULL,
                               negCol = NULL,
                               cut = NULL,
                               edgeTranspLow = 0,
                               edgeTranspHigh = 0,
                               cexNodes = 1,
                               cexHubs = 1.2,
                               cexLabels = 1,
                               cexHubLabels = NULL,
                               cexTitle = 1.2,
                               showTitle = NULL,
                               title1 = NULL,
                               title2 = NULL,
                               mar = c(1, 3, 3, 3),
                               doPlot = TRUE,
                               ...) {

  argsIn <- as.list(environment())
  
  argsOut <- .checkArgsPlotMNP(argsIn)

  for (i in 1:length(argsOut)) {
    assign(names(argsOut)[i], argsOut[[i]])
  }
  
  xgroups <- x$input$groups
  isempty1 <- x$isempty$isempty1
  isempty2 <- x$isempty$isempty2
  
  # if twoNets==TRUE, two networks are plotted
  twoNets <- x$input$twoNets
  
  if (twoNets & !is.null(xgroups)) {
    deletespace <- function(name) {
      if (grepl(" ", strsplit(name, "")[[1]])[1]) {
        gname <- strsplit(name, "")[[1]]
        name <- paste(gname[-1], collapse = "")
      }
      name
    }
    xgroups[1] <- deletespace(xgroups[1])
    xgroups[2] <- deletespace(xgroups[2])
  }
  
  opar <- par()
  
  adja1_orig <- x$input$adjaMat1
  
  #=============================================================================
  # Edge and node filtering
  
  dissMat1 <- if (is.null(x$input$dissEst1)) {
    NULL
  } else {
    x$input$dissMat1
  }
  
  adja1 <- .filterEdges(adja = adja1_orig, 
                        assoEst = x$input$assoMat1,
                        dissEst = dissMat1,
                        edgeFilter = edgeFilter,
                        edgeFilterPar = edgeFilterPar)
  
  keep1 <- .filterNodes(adja = adja1, nodeFilter = nodeFilter,
                        nodeFilterPar = nodeFilterPar, layout = layout,
                        degree = x$centralities$degree1,
                        between = x$centralities$between1,
                        close = x$centralities$close1,
                        eigen = x$centralities$eigenv1,
                        cluster = x$clustering$clust1)
  
  if (twoNets) {
    
    adja2_orig <- x$input$adjaMat2
    
    dissMat2 <- if (is.null(x$input$dissEst2)) {
      NULL
    } else {
      x$input$dissMat2
    }
    
    adja2 <- .filterEdges(adja = adja2_orig, 
                          assoEst = x$input$assoMat2,
                          dissEst = dissMat2,
                          edgeFilter = edgeFilter,
                          edgeFilterPar = edgeFilterPar)
    
    keep2 <- .filterNodes(adja = adja2_orig, nodeFilter = nodeFilter,
                          nodeFilterPar = nodeFilterPar, layout = layout,
                          degree = x$centralities$degree2,
                          between = x$centralities$between2,
                          close = x$centralities$close2,
                          eigen = x$centralities$eigenv2,
                          cluster = x$clustering$clust2)
    
    if (length(keep1) == 0 & length(keep2) == 0) {
      stop("No nodes remaining in both networks after node filtering.")
    }
    
    if (sameLayout) {
      keep.tmp <- union(keep1, keep2)
      keep <- colnames(adja1)[colnames(adja1) %in% keep.tmp]
      adja1 <- adja1[keep, keep]
      adja2 <- adja2[keep, keep]
    } else {
      adja1 <- adja1[keep1, keep1]
      adja2 <- adja2[keep2, keep2]
    }
    
  } else {
    if (length(keep1) == 0) {
      stop("No nodes remaining after node filtering.")
    }
    adja1 <- adja1[keep1, keep1]
    adja2 <- NULL
    adja2_orig <- NULL
  }
  
  
  if (rmSingles != "none") {
    adja1.tmp <- adja1
    
    diag(adja1.tmp) <- 0
    
    zeros1 <- sapply(1:nrow(adja1.tmp), function(i) { 
      all(adja1.tmp[i, ] == 0) })
    
    names(zeros1) <- colnames(adja1.tmp)
    
    if (any(zeros1 == TRUE)) {
      torm1 <- which(zeros1 == TRUE)
    } else {
      torm1 <- NULL
    }
    
    if (twoNets) {
      adja2.tmp <- adja2
      
      diag(adja2.tmp) <- 0
      
      zeros2 <- sapply(1:nrow(adja2.tmp), function(i) { 
        all(adja2.tmp[i, ] == 0) })
      
      names(zeros2) <- colnames(adja2.tmp)
      
      if (any(zeros1 == TRUE)) {
        torm2 <- which(zeros2 == TRUE)
      } else {
        torm2 <- NULL
      }
      
      torm_both <- intersect(torm1, torm2)
      
      if (rmSingles == "inboth" & length(torm_both) != 0) {
        adja1 <- adja1.tmp[-torm_both, -torm_both]
        adja2 <- adja2.tmp[-torm_both, -torm_both]
        
      } else if (rmSingles == "all") {
        if (sameLayout) {
          if (length(torm_both) != 0) {
            warning('Argument "rmSingles" set to "inboth"', 
                    ' due to the same layout.')
            adja1 <- adja1.tmp[-torm_both, -torm_both]
            adja2 <- adja2.tmp[-torm_both, -torm_both]
          }
        } else {
          if (length(torm1) != 0) adja1 <- adja1.tmp[-torm1, -torm1]
          if (length(torm2) != 0) adja2 <- adja2.tmp[-torm2, -torm2]
          
        }
      }
      
      isempty1 <- all(adja1[upper.tri(adja1)] == 0)
      isempty2 <- all(adja2[upper.tri(adja2)] == 0)
      
    } else {
      if (length(torm1) != 0) adja1 <- adja1.tmp[-torm1, -torm1]
      isempty1 <- all(adja1[upper.tri(adja1)] == 0)
      isempty2 <- NULL
      if (isempty1) stop("Network is empty and cannot be plotted.")
    }
  }
  
  kept1 <- which(colnames(adja1_orig) %in% colnames(adja1))
  kept2 <- which(colnames(adja2_orig) %in% colnames(adja2))
  
  #==========================================================================
  # Node colors
  
  if (nodeColor == "cluster") {
    
    if (!is.null(colorVec)) {
      
      if (is.list(colorVec)) {
        stop("'colorVec' must be a vector if clusters are used for node colors.
             Consider setting 'sameColThresh' to a high value.")
      }
      
      stopifnot(is.vector(colorVec))
    }
    
    clust1 <- x$clustering$clust1
    clust2 <- x$clustering$clust2
    
    if (!(is.null(clust1) & is.null(clust2))) {
      clustcolors <- .getClustCols(clust1 = clust1, clust2 = clust2,
                                    adja1 = adja1, adja2 = adja2,
                                    kept1 = kept1, kept2 = kept2,
                                    isempty1 = isempty1, isempty2 = isempty2,
                                    colorVec = colorVec,
                                    sameClustCol = sameClustCol,
                                    sameColThresh = sameColThresh,
                                    twoNets = twoNets)
      nodecol1 <- clustcolors$clustcol1
      nodecol2 <- clustcolors$clustcol2
      
    } else {
      message('No clusterings determined.')
      nodecol1 <- rep("grey40", ncol(adja1))
      if (twoNets) {
        nodecol2 <- rep("grey40", ncol(adja2))
      } else {
        nodecol2 <- NULL
      }
    }
    
  } else if (nodeColor == "feature") {
    featVecCol <- as.factor(featVecCol)
    stopifnot(all(colnames(adja1) %in% names(featVecCol)))
    
    if (is.null(colorVec)) {
      if (sameFeatCol) {
        colorVec1 <- colorVec2 <- grDevices::rainbow(length(levels(featVecCol)))
      } else {
        cols <- grDevices::rainbow(2 * length(levels(featVecCol)))
        colorVec1 <- cols[seq.int(1L, length(cols), 2L)]
        colorVec2 <- cols[seq.int(2L, length(cols), 2L)]
      }
      
    } else {
      if (is.list(colorVec)) {
        stopifnot(length(colorVec) == 2)
        colorVec1 <- colorVec[[1]]
        colorVec2 <- colorVec[[2]]
        
        if (length(colorVec1) < length(levels(featVecCol)) || 
            length(colorVec2) < length(levels(featVecCol))) {
          stop("Length of color vector(s) (argument 'colorVec') shorter than
               number of levels of 'featVecCol'.")
        }
        
      } else {
        if (length(colorVec) < length(levels(featVecCol))) {
          stop(paste("Argument 'featVecCol' has", length(levels(featVecCol)),
                     "levels but 'colorVec' has only length ", 
                     length(colorVec)))
        }
        
        colorVec1 <- colorVec2 <- colorVec
      }
    }
    
    feature1 <- featVecCol[colnames(adja1)]
    nodecol1 <- character(length(feature1))
    
    for (i in seq_along(levels(feature1))) {
      nodecol1[feature1 == levels(feature1)[i]] <- colorVec1[i]
    }
    
    nodecol2 <- NULL
    
    if (twoNets) {
      stopifnot(all(colnames(adja2) %in% names(featVecCol)))
      
      feature2 <- featVecCol[colnames(adja2)]
      nodecol2 <- character(length(feature2))
      
      for (i in seq_along(levels(feature2))) {
        nodecol2[feature2 == levels(feature2)[i]] <- colorVec2[i]
      }
    }
    
  } else if (nodeColor == "colorVec") {
    
    if (is.list(colorVec)) {
      stopifnot(length(colorVec) == 2)
      colorVec1 <- colorVec[[1]]
      colorVec2 <- colorVec[[2]]
      
    } else {
      colorVec1 <- colorVec2 <- colorVec
    }
    
    stopifnot(all(colnames(adja1) %in% names(colorVec1)))
    nodecol1 <- colorVec1[colnames(adja1)]
    
    nodecol2 <- NULL
    
    if (twoNets) {
      stopifnot(all(colnames(adja2) %in% names(colorVec2)))
      nodecol2 <- colorVec2[colnames(adja2)]
    }
    
  } else if (is.character(nodeColor)) {
    nodecol1 <- rep(nodeColor, ncol(adja1))
    nodecol2 <- NULL
    if (twoNets) {
      nodecol2 <- rep(nodeColor, ncol(adja2))
    }
    
  } else {
    nodecol1 <- rep("grey40", ncol(adja1))
    if (twoNets) {
      nodecol2 <- rep("grey40", ncol(adja2))
    }
    
  }
  
  if (nodeTransp > 0) {
    nodecol1 <- colToTransp(nodecol1, nodeTransp)
    if (twoNets) {
      nodecol2 <- colToTransp(nodecol2, nodeTransp)
    }
  }
  
  #==========================================================================
  # Node shapes
  
  if (is.null(featVecShape)) {
    if (is.null(nodeShape)) {
      nodeShape1 <- nodeShape2 <- "circle"
    } else {
      nodeShape2 <- nodeShape2 <- nodeShape[1]
    }
    
  } else {
    stopifnot(all(colnames(adja1) %in% names(featVecShape)))
    
    shape_fact <- as.factor(featVecShape)
    nlevel <- length(levels(shape_fact))
    
    if (nlevel > 4) {
      stop("Argument 'featVecShape' may at most have four factor levels.")
    }
    
    if (is.null(nodeShape)) {
      nodeShape <- c("circle", "square", "triangle", "diamond")
      
    } else {
      if (length(nodeShape) < nlevel) {
        stop(paste("Argument 'nodeShape' must have length", nlevel,
                   "because 'featVecShape' has", nlevel, "levels."))
      }
    }
    
    shapeVec <- as.character(featVecShape)
    names(shapeVec) <- names(featVecShape)
    
    for (i in 1:nlevel) {
      shapeVec[featVecShape == levels(shape_fact)[i]] <- nodeShape[i]
    }
    
    nodeShape1 <- shapeVec[colnames(adja1)]
    
    if (twoNets) {
      stopifnot(all(colnames(adja2) %in% names(featVecShape)))
      nodeShape2 <- shapeVec[colnames(adja2)]
    }
  }
  
  #==========================================================================
  # Node sizes
  
  if (!is.numeric(nodeSize)) {
    if (is.null(x$input$countMat1)) {
      counts.tmp <- x$input$countsJoint
    } else {
      counts.tmp <- x$input$countMat1
    }
    nodeSize1 <- .getNodeSize(nodeSize = nodeSize, normPar = normPar,
                               nodeSizeSpread = nodeSizeSpread,
                               adja = adja1, countMat = counts.tmp,
                               normCounts = x$input$normCounts1,
                               assoType = x$input$assoType, kept = kept1,
                               cexNodes = cexNodes, cexHubs = cexHubs,
                               hubs = x$hubs$hubs1, 
                               highlightHubs = highlightHubs,
                               degree = x$centralities$degree1,
                               between = x$centralities$between1,
                               close = x$centralities$close1,
                               eigen = x$centralities$eigenv1)
    if (twoNets) {
      if (is.null(x$input$countMat2)) {
        counts.tmp <- x$input$countsJoint
      } else {
        counts.tmp <- x$input$countMat2
      }
      nodeSize2 <- .getNodeSize(nodeSize = nodeSize, normPar = normPar,
                                 nodeSizeSpread = nodeSizeSpread,
                                 adja = adja2, countMat = counts.tmp,
                                 normCounts = x$input$normCounts2, 
                                 assoType = x$input$assoType, kept = kept2,
                                 cexNodes = cexNodes, cexHubs = cexHubs,
                                 hubs = x$hubs$hubs2, 
                                 highlightHubs = highlightHubs,
                                 degree = x$centralities$degree2,
                                 between = x$centralities$between2,
                                 close = x$centralities$close2,
                                 eigen = x$centralities$eigenv2)
    }
    rm(counts.tmp)
  }
  
  #===============================================
  # Border colors and fonts
  
  border1 <- rep(borderCol, nrow(adja1))
  labelFont1 <- rep(labelFont, nrow(adja1))
  borderWidth1 <- rep(borderWidth, nrow(adja1))
  
  if (highlightHubs) {
    if (is.null(hubLabelFont)) {
      hubLabelFont <- labelFont * 2
    }
    if (is.null(hubBorderWidth)) {
      hubBorderWidth <- borderWidth * 2
    }
    if (is.null(hubTransp)) {
      hubTransp <- nodeTransp / 2
    }
    
    hubs1 <- x$hubs$hubs1
    hubs1 <- hubs1[hubs1 %in% colnames(adja1)]
    
    border1[match(hubs1, rownames(adja1))] <- hubBorderCol
    labelFont1[match(hubs1, rownames(adja1))] <- hubLabelFont
    borderWidth1[match(hubs1, rownames(adja1))] <- hubBorderWidth
    
    if (nodeTransp != hubTransp) {
      hubcol1 <- colToTransp(nodecol1, hubTransp)
      nodecol1[rownames(adja1) %in% hubs1] <- 
        hubcol1[rownames(adja1) %in% hubs1]
    }
    
  }
  
  if (twoNets) {
    border2 <- rep(borderCol, nrow(adja2))
    labelFont2 <- rep(labelFont, nrow(adja2))
    borderWidth2 <- rep(borderWidth, nrow(adja2))
    
    if (highlightHubs) {
      hubs2 <- x$hubs$hubs2
      hubs2 <- hubs2[hubs2 %in% colnames(adja2)]
      
      border2[match(hubs2, rownames(adja2))] <- hubBorderCol
      labelFont2[match(hubs2, rownames(adja2))] <- hubLabelFont
      borderWidth2[match(hubs2, rownames(adja2))] <- hubBorderWidth
      
      if (nodeTransp != hubTransp) {
        hubcol2 <- colToTransp(nodecol2, hubTransp)
        nodecol2[rownames(adja2) %in% hubs2] <- 
          hubcol2[rownames(adja2) %in% hubs2]
      }
    }
  }
  
  #==========================================================================
  # Title
  
  if (showTitle) {
    if (twoNets) {
      if (is.null(title1) || is.null(title2)) {
        if (is.null(groupNames)) {
          main1 = paste0("group '" , xgroups[1], "'" )
          main2 = paste0("group '" , xgroups[2], "'" )
        } else {
          stopifnot(length(groupNames) == 2)
          
          main1 = as.character(groupNames[1])
          main2 = as.character(groupNames[2])
        }
      } else {
        main1 <- title1
        main2 <- title2
      }
    } else {
      if (is.null(title1)) {
        main1 <- ""
        warning('Argument "showTitle" is TRUE, but no title was defined.')
      } else {
        main1 <- title1
      }
    }
    
  }
  
  #==========================================================================
  # Define cut parameter for qgraph()
  
  if (!is.null(cut) & (length(cut) == 1)) {
    stopifnot(is.numeric(cut))
    cut1 <- cut2 <- cut
  } else if (!is.null(cut) & (length(cut) == 2)) {
    stopifnot(is.numeric(cut))
    cut1 <- cut[1]
    cut2 <- cut[2]
  } else {
    weights1 <- adja1[upper.tri(adja1)]
    weights1 <- weights1[abs(weights1) > 0]
    nNodes1 <- ncol(adja1)
    
    if (twoNets) {
      weights2 <- adja2[upper.tri(adja2)]
      weights2 <- weights2[abs(weights2) > 0]
      nNodes2 <- ncol(adja2)
    } else {
      weights2 <- 0
      nNodes2 <- 1
    }
    
    if (length(weights1) > (3 * nNodes1) || length(weights2) > (3 * nNodes2)) {
      cut1 <- max(sort(abs(weights1), decreasing = TRUE)[2 * nNodes1],
                  quantile(abs(weights1), 0.75))
      cut2 <- ifelse(twoNets, 
                     max(sort(abs(weights2), decreasing = TRUE)[2 * nNodes2],
                         quantile(abs(weights2), 0.75)), 0)
      
      
    } else if (length(weights1) > 1 || length(weights2) > 1) {
      cut1 <- quantile(abs(weights1), 0.75)
      cut2 <- ifelse(twoNets, quantile(abs(weights2), 0.75), 0)
      
    } else {
      cut1 <- 0
      cut2 <- 0
    }
    
    if (twoNets) {
      cut1 <- cut2 <- mean(c(cut1, cut2))
    }
    
  }
  
  #==========================================================================
  # Layout
  
  if (twoNets & sameLayout & layoutGroup == "union") {
    graph1 <- igraph::graph_from_adjacency_matrix(adja1, weighted = TRUE)
    graph2 <- igraph::graph_from_adjacency_matrix(adja2, weighted = TRUE)
    
    graph_u <- igraph::union(graph1, graph2)
    
    # element-wise minimum of edge weights
    E(graph_u)$weight <- pmin(E(graph_u)$weight_1, 
                              E(graph_u)$weight_2, 
                              na.rm = TRUE) 
    
    graph_u <- igraph::delete_edge_attr(graph_u, "weight_1")
    graph_u <- igraph::delete_edge_attr(graph_u, "weight_2")
    
    if (is.function(layout)) {
      lay1 <- layout(graph_u)
      
    } else {
      adja_u <- as.matrix(as_adjacency_matrix(graph_u, attr = "weight",
                                              sparse = T))
      
      lay1 <- qgraph(adja_u, color = nodecol1, layout = layout, 
                     vsize = nodeSize1, labels = colnames(adja1),
                     label.scale = labelScale, 
                     border.color = border1, border.width = borderWidth1,
                     label.font = labelFont1, label.cex = cexLabels,
                     edge.width = edgeWidth, repulsion = repulsion, cut = cut1,
                     shape = nodeShape1, DoNotPlot = TRUE, ...)$layout
    }
    
    rownames(lay1) <- rownames(adja1)
    lay2 <- lay1
    
  } else {
    # Group 1
    if (is.matrix(layout)) {
      lay1 <- layout
      
    } else if (is.list(layout)) {
      lay1 <- layout[[1]]
      
    } else if (is.function(layout)) {
      gr <- graph_from_adjacency_matrix(adja1, mode = "undirected",
                                        weighted = TRUE, diag = FALSE)
      lay1 <- layout(gr)
      rownames(lay1) <- colnames(adja1)
    } else {
      lay1 <- qgraph(adja1, color = nodecol1, layout = layout, vsize = nodeSize1,
                     labels = colnames(adja1),label.scale = labelScale,
                     border.color = border1, border.width = borderWidth1,
                     label.font = labelFont1, label.cex = cexLabels,
                     edge.width = edgeWidth, repulsion = repulsion, cut = cut1,
                     DoNotPlot = TRUE, shape = nodeShape1, ...)$layout
      rownames(lay1) <- rownames(adja1)
    }
    lay2 <- NULL
    
    #--------------------------------------------
    # Group 2
    
    if (twoNets) {
      if (is.matrix(layout)) {
        lay2 <- layout
        
      } else if (is.list(layout)) {
        lay2 <- layout[[2]]
        
      } else if (is.function(layout)) {
        gr <- igraph::graph_from_adjacency_matrix(adja2, mode = "undirected",
                                                  weighted = TRUE, diag = FALSE)
        
        lay2 <- layout(gr)
        rownames(lay2) <- colnames(adja2)
        
      } else {
        lay2 <- qgraph(adja2,
                       color = nodecol2,
                       layout = layout,
                       vsize = nodeSize2,
                       labels = colnames(adja2),
                       label.scale = labelScale,
                       border.color = border2,
                       border.width = borderWidth2,
                       label.font = labelFont2,
                       label.cex = cexLabels,
                       edge.width = edgeWidth,
                       repulsion = repulsion,
                       cut = cut2,
                       DoNotPlot = TRUE,
                       shape = nodeShape2,
                       ... )$layout
        
        rownames(lay2) <- rownames(adja2)
        
      }
      
      if (sameLayout) {
        if (layoutGroup == 1) {
          lay2 <- lay1
        } else {
          lay1 <- lay2
        }
      }
    }
  }
  
  #==========================================================================
  # Edge colors
  
  if (is.null(posCol)) {
    poscol1 <- "#009900"
    poscol2 <- "darkgreen"
  } else {
    if (length(posCol) == 2) {
      poscol1 <- posCol[1]
      poscol2 <- posCol[2]
    } else {
      poscol1 <- poscol2 <- posCol
    }
    
  }
  
  if (is.null(negCol)) {
    negcol1 <- "red"
    negcol2 <- "#BF0000"
  } else if (negCol == FALSE) {
    negcol1 <- poscol1
    negcol2 <- poscol2
  } else {
    if (length(negCol) == 2) {
      negcol1 <- negCol[1]
      negcol2 <- negCol[2]
    } else {
      negcol1 <- negcol2 <- negCol
    }
  }
  
  if (edgeTranspLow > 0) {  # transparency for values below cut
    poscol1 <- colToTransp(poscol1, edgeTranspLow)
    negcol1 <- colToTransp(negcol1, edgeTranspLow)
  }
  
  if (edgeTranspHigh > 0) {  # transparency for values above cut
    poscol2 <- colToTransp(poscol2, edgeTranspHigh)
    negcol2 <- colToTransp(negcol2, edgeTranspHigh)
  }
  
  if (!is.null(x$input$assoEst1)) {
    assoMat1 <- x$input$assoEst1
  } else {
    assoMat1 <- x$input$dissScale1
  }
  
  #--------------------------------------------
  # Edge colors (group 1)
  
  if (x$input$assoType == "dissimilarity") {
    assoMat1 <- x$input$dissEst1
  } else {
    assoMat1 <- x$input$assoEst1
  }
  
  if (negDiffCol) {
    colmat1 <- matrix(NA, ncol(assoMat1), ncol(assoMat1), 
                      dimnames = dimnames(assoMat1))
    colmat1[assoMat1 < 0] <- negcol1
    colmat1[assoMat1 >= 0] <- poscol1
    
    colmat1 <- colmat1[kept1, kept1]
    
    colmat1[abs(adja1) >= cut1 & colmat1 == poscol1] <- poscol2
    colmat1[abs(adja1) >= cut1 & colmat1 == negcol1] <- negcol2
    
  } else {
    colmat1 <- matrix(poscol1, ncol(assoMat1), ncol(assoMat1), 
                      dimnames = dimnames(assoMat1))
    colmat1 <- colmat1[kept1, kept1]
    colmat1[abs(adja1) >= cut1 & colmat1 == poscol1] <- poscol2
  }
  
  #--------------------------------------------
  
  # # plot dissimilarity values instead of similarities
  # if (plotdiss) {
  #   adja1 <- 1-adja1
  #   adja1[adja1 == 1] <- 0
  #   
  #   adja2 <- 1-adja2
  #   adja2[adja2 == 1] <- 0
  # }
  
  #--------------------------------------------
  # Labels (group 1)
  
  labels1.orig <- rownames(adja1)
  
  if (is.null(labels) || (is.logical(labels) && labels == TRUE)) {
    
    labels1 <- editLabels(rownames(adja1), 
                          shortenLabels = shortenLabels,
                          labelLength = labelLength, 
                          labelPattern = labelPattern,
                          addBrack = TRUE,
                          charToRm = charToRm,
                          verbose = FALSE)
    
  } else if (is.logical(labels) && labels == FALSE) {
    labels1 <- labels
    
  } else if (is.list(labels)) {
    stopifnot(all(colnames(adja1) %in% names(labels[[1]])))
    labels1 <- labels[[1]][colnames(adja1)]
    
  } else if (is.vector(labels)) {
    stopifnot(all(colnames(adja1) %in% names(labels)))
    labels1 <- labels[colnames(adja1)]
    
  } else {
    stop("Argument 'labels' must be either a named vector with a label for each 
         node, or a list of length 2 naming the nodes in each network.")
  }
  
  #--------------------------------------------
  # Label size (group 1)
  
  if (!is.null(labels) && is.logical(labels) && labels == FALSE) {
    cexLabels1 <- 0
    
  } else {
    if (highlightHubs) {
      if (is.null(cexHubLabels)) {
        cexHubLabels <- cexLabels
      }
      
      cexLabels1 <- rep(cexLabels, length(labels1))
      cexLabels1[match(hubs1, rownames(adja1))] <- cexHubLabels
      
    } else {
      cexLabels1 <- cexLabels
    }
    
    if (any(cexLabels1 == 0)) {
      labels1[cexLabels1 == 0] <- ""
    }
  }
  
  #--------------------------------------------
  # Filter edges without influencing the layout (group 1)
  
  if (edgeInvisFilter != "none") {
    adja1 <- .filterEdges(adja1, 
                          assoEst = x$input$assoMat1,
                          dissEst = dissMat1,
                          edgeFilter = edgeInvisFilter,
                          edgeFilterPar = edgeInvisPar)
  }
  
  #==========================================================================
  if (twoNets) {
    # Edge colors (group 2)
    
    if (x$input$assoType == "dissimilarity") {
      assoMat2 <- x$input$dissEst2
    } else {
      assoMat2 <- x$input$assoEst2
    }
    
    
    if (negDiffCol) {
      colmat2 <- matrix(NA, ncol(assoMat2), ncol(assoMat2),
                        dimnames = dimnames(assoMat2))
      
      colmat2[assoMat2 < 0] <- negcol1
      colmat2[assoMat2 >= 0] <- poscol1
      
      colmat2 <- colmat2[kept2, kept2]
      
      colmat2[abs(adja2) >= cut2 & colmat2 == poscol1] <- poscol2
      colmat2[abs(adja2) >= cut2 & colmat2 == negcol1] <- negcol2
      
    } else {
      colmat2 <- matrix(poscol1, ncol(assoMat2), ncol(assoMat2),
                        dimnames = dimnames(assoMat2))
      
      colmat2 <- colmat2[kept2, kept2]
      colmat2[abs(adja2) >= cut2 & colmat2 == poscol1] <- poscol2
    }
    
    #--------------------------------------------
    # Labels (group 2)
    labels2.orig <- rownames(adja2)
    
    if (is.null(labels) || (is.logical(labels) && labels == TRUE)) {
      labels2 <- editLabels(rownames(adja2), 
                            shortenLabels = shortenLabels,
                            labelLength = labelLength, 
                            labelPattern = labelPattern,
                            addBrack = TRUE,
                            charToRm = charToRm,
                            verbose = FALSE)
      
    } else if (is.logical(labels) && labels == FALSE) {
      labels2 <- labels
      
    } else if (is.list(labels)) {
      stopifnot(all(colnames(adja2) %in% names(labels[[2]])))
      labels2 <- labels[[2]][colnames(adja2)]
      
    } else if (is.vector(labels)) {
      stopifnot(all(colnames(adja2) %in% names(labels)))
      labels2 <- labels[colnames(adja2)]
    }
    
    # store label names to file
    if (!is.null(labelFile) && !is.logical(labels)) {
      stopifnot(is.character(labelFile))
      
      labelMat <- cbind(labels1, labels1.orig)
      labelMat <- rbind(c("Renamed", "Original"), labelMat)
      labelMat <- rbind(c(" ", " "), labelMat)
      labelMat <- rbind(c("Network 1:", " "), labelMat)
      
      dframe <- data.frame(labelMat, stringsAsFactors=FALSE)
      
      # apply format over each column for alignment
      if (shortenLabels != "none") {
        formWidth <- max(suppressWarnings(sum(as.numeric(labelPattern), 
                                              na.rm = TRUE)),
                         labelLength) + 4
      } else {
        formWidth <- 12
      }
      
      dframe <- apply(dframe, 2, format, width = formWidth)
      
      utils::write.table(dframe, labelFile, quote=FALSE, row.names=FALSE, 
                         col.names = FALSE, append = FALSE)
      
      labelMat <- cbind(labels2, labels2.orig)
      labelMat <- rbind(c("Renamed", "Original"), labelMat)
      labelMat <- rbind(c(" ", " "), labelMat)
      labelMat <- rbind(c("Network 2:", " "), labelMat)
      labelMat <- rbind(c(" ", " "), labelMat)
      
      dframe <- data.frame(labelMat, stringsAsFactors=FALSE)
      
      # apply format over each column for alignment
      dframe <- apply(dframe, 2, format, width = formWidth)
      
      utils::write.table(dframe, labelFile, quote=FALSE, row.names=FALSE,
                         col.names = FALSE, append = TRUE)
    }
    
    #--------------------------------------------
    # Label size (group 2)
    
    if (!is.null(labels) && is.logical(labels) && labels == FALSE) {
      cexLabels2 <- 0
      
    } else {
      if (highlightHubs) {
        cexLabels2 <- rep(cexLabels, length(labels2))
        cexLabels2[match(hubs2, rownames(adja2))] <- cexHubLabels
        
      } else {
        cexLabels2 <- cexLabels
      }
      
      if (any(cexLabels2 == 0)) {
        labels2[cexLabels2 == 0] <- ""
      }
    }
    
    #--------------------------------------------
    # Filter edges without influencing the layout (group 2)
    
    if (edgeInvisFilter != "none") {
      adja2 <- .filterEdges(adja2, 
                            assoEst = x$input$assoMat2,
                            dissEst = dissMat2,
                            edgeFilter = edgeInvisFilter,
                            edgeFilterPar = edgeInvisPar)
    }
    
  } else { #single network
    
    # store label names to file
    if (!is.null(labelFile) && !is.logical(labels)) {
      stopifnot(is.character(labelFile))
      
      labelMat <- cbind(labels1, labels1.orig)
      labelMat <- rbind(c("Renamed", "Original"), labelMat)
      
      dframe <- data.frame(labelMat, stringsAsFactors=FALSE)
      
      # apply format over each column for alignment
      if (shortenLabels != "none") {
        formWidth <- max(suppressWarnings(sum(as.numeric(labelPattern), 
                                              na.rm = TRUE)),
                         labelLength) + 4
      } else {
        formWidth <- 12
      }
      dframe <- apply(dframe, 2, format, width = formWidth)
      
      utils::write.table(dframe, labelFile, quote=FALSE, row.names=FALSE, 
                         col.names = FALSE, append = FALSE)
    }
  }
  
  #=============================================================================
  # Plot network(s)
  
  if (twoNets) {
    par(mfrow = c(1,2), xpd=NA)
    
    if (groupsChanged) {
      q2 <- qgraph(adja2,
                   color = nodecol2,
                   layout = lay2,
                   vsize = nodeSize2,
                   labels = labels2,
                   label.scale = labelScale,
                   border.color = border2,
                   border.width = borderWidth2,
                   label.font = labelFont2,
                   label.cex = cexLabels2,
                   edge.width = edgeWidth,
                   edge.color = colmat2,
                   repulsion = repulsion,
                   cut = cut2,
                   mar = mar,
                   shape = nodeShape2,
                   DoNotPlot = !doPlot,
                   ...)
      
      if (showTitle & doPlot) title(main = list(main2, cex = cexTitle))
    }
    
    q1 <- qgraph(adja1,
                 color = nodecol1,
                 layout = lay1,
                 vsize = nodeSize1,
                 labels = labels1,
                 label.scale = labelScale,
                 border.color = border1,
                 border.width = borderWidth1,
                 label.font = labelFont1,
                 label.cex = cexLabels1,
                 edge.width = edgeWidth,
                 edge.color = colmat1,
                 repulsion = repulsion,
                 cut = cut1,
                 mar = mar,
                 shape = nodeShape1,
                 DoNotPlot = !doPlot,
                 ...)
    
    if (showTitle & doPlot) title(main = list(main1, cex = cexTitle))
    
    if (!groupsChanged) {
      q2 <- qgraph(adja2,
                   color = nodecol2,
                   layout = lay2,
                   vsize = nodeSize2,
                   labels = labels2,
                   label.scale = labelScale,
                   border.color = border2,
                   border.width = borderWidth2,
                   label.font = labelFont2,
                   label.cex = cexLabels2,
                   edge.width = edgeWidth,
                   edge.color = colmat2,
                   repulsion = repulsion,
                   cut = cut2,
                   mar = mar,
                   shape = nodeShape2,
                   DoNotPlot = !doPlot,
                   ...)
      
      if (showTitle & doPlot) title(main = list(main2, cex = cexTitle))
    }
    
    #---------------------------------------------
  } else {
    par(xpd=NA)
    
    q1 <- qgraph(adja1,
                 color = nodecol1,
                 layout = lay1,
                 vsize = nodeSize1,
                 labels = labels1,
                 label.scale = labelScale,
                 border.color = border1,
                 border.width = borderWidth1,
                 label.font = labelFont1,
                 label.cex = cexLabels1,
                 edge.width = edgeWidth,
                 edge.color = colmat1,
                 repulsion = repulsion,
                 cut = cut1,
                 mar = mar,
                 shape = nodeShape1,
                 DoNotPlot = !doPlot,
                 ...)
    
    if (showTitle & doPlot) title(main = list(main1, cex = cexTitle))
    
    q2 <- NULL
    
    labels2 <- NULL
  }
  
  layout.out <- list(layout1 = lay1, layout2 = lay2)
  nodecol.out <- list(nodecol1 = nodecol1, nodecol2 = nodecol2)
  labels.out <- list(labels1 = labels1, labels2 = labels2)
  
  
  output <- list(q1 = q1, q2 = q2, layout = layout.out,
                 nodecolor = nodecol.out, labels = labels.out)
  
  #------------------------------------------------------------------
  #------------------------------------------------------------------
  
  par(mfrow = opar$mfrow, mar = opar$mar, xpd = opar$xpd)
  
  invisible(output)
}


# ===== End R/plot.microNetProps.R =====

# ===== Begin R/plotHeat.R =====

#' @title Create a heatmap with p-values
#' 
#' @description A function to draw heatmaps with the option to use p-values 
#'   or significance codes as cell text. It allows to draw a mixed heatmap with 
#'   different cell text (values, p-values, or significance code) in the lower 
#'   and upper triangle. The function \code{\link[corrplot]{corrplot}} is used 
#'   for plotting the heatmap.
#' 
#' @param mat numeric matrix with values to be plotted.
#' @param pmat optional matrix with p-values.
#' @param type character defining the type of the heatmap. Possible values are:
#'   \describe{
#'   \item{\code{"full"}}{Default. The cell text specified via \code{textUpp} is 
#'   used for the whole heatmap.}
#'   \item{\code{"mixed"}}{Different cell text is used for the upper and lower
#'   triangle. The upper triangle is specified via \code{textUpp} and the lower 
#'   triangle via \code{textLow}.}
#'   \item{\code{"upper"}}{Only the upper triangle is plotted. The text is 
#'   specified via \code{textUpp}.}
#'   \item{\code{"lower"}}{Only the lower triangle is plotted. The text is 
#'   specified via \code{textLow}.}
#'   }
#' @param textUpp character specifying the cell text either for the 
#'   full heatmap (if \code{type} is "full") or for the upper triangle (if 
#'   \code{type} is "mixed" or "upper"). Default is "mat". Possible values are:
#'   \describe{
#'   \item{\code{"mat"}}{Cells contain the values in the matrix given by 
#'   \code{mat}}
#'   \item{\code{"sigmat"}}{Same as "mat" but insignificant values (and cells) 
#'   are blank.}
#'   \item{\code{"pmat"}}{Cells contain the p-values given by \code{p-mat}.}
#'   \item{\code{"code"}}{Cells contain significance codes corresponding to the 
#'   p-values given by \code{p-mat}. The following coding is used: 
#'   "***: 0.001;  **: 0.01;  *: 0.05".}
#'   \item{\code{"none"}}{No cell text is plotted.}
#'   }
#' @param textLow same as \code{textUpp} but for the lower triangle 
#'   (if \code{type} is "mixed" or "lower"). Default is "code".
#' @param methUpp character specifying how values are represented in the 
#'   full heatmap (if \code{type} is "full") or in the upper triangle (if 
#'   \code{type} is "mixed" or "upper"). 
#'   Possible values are: "circle", "square", "ellipse", "number", 
#'   "shade", "color" (default), "pie". The method is passed to the 
#'   \code{method} argument of \code{\link[corrplot]{corrplot}}.
#' @param methLow same es \code{methUpp} but for the lower triangle.
#' @param diag logical. If \code{TRUE} (default), the diagonal is printed. 
#'   If \code{FALSE} and \code{type} is "full" or "mixed", the diagonal cells 
#'   are white. If \code{FALSE} and \code{type} is "upper" or "lower", only the 
#'   non-diagonal cells are printed.
#' @param title character giving the title.
#' @param mar vector specifying the plot margins. 
#'   See \code{\link[graphics]{par}}. Default is c(0, 0, 1, 0).
#' @param labPos character defining the label position. Possible values are:
#'   "lt"(left and top, default), 
#'   "ld"(left and diagonal; \code{type} must be "lower"), 
#'   "td"(top and diagonal; \code{type} must be "upper"), 
#'   "d"(diagonal only), "n"(no labels). Passed to 
#'   \code{\link[corrplot]{corrplot}} argument \code{tl.pos}.
#' @param labCol label color. Default is "gray40". Passed to 
#'   \code{\link[corrplot]{corrplot}} argument \code{tl.col}.
#' @param labCex numeric defining the label size. Default is 1.1. Passed to 
#'   \code{\link[corrplot]{corrplot}} argument \code{tl.cex}.
#' @param textCol color of the cell text (values, p-values, and code). Default 
#'   is "black".
#' @param textCex numeric defining the text size. Default is 1. Currently only 
#'   works for types "mat" and "code".
#' @param textFont numeric defining the text font. Default is 1. Currently only 
#'   works for type "mat". 
#' @param digits integer defining the number of decimal places used for 
#'   matrix values and p-values.
#' @param legendPos position of the color legend. Possible values are: 
#'   "r"(right; default), "b"(bottom), "n"(no legend).
#' @param colorPal character specifying the color palette used for cell coloring 
#'   if \code{color} is not set. Available are the sequential and diverging 
#'   color palettes from \code{\link[RColorBrewer]{RColorBrewer}}:
#'   \describe{
#'   \item{Sequential:}{"Blues", "BuGn", "BuPu", "GnBu", "Greens", "Greys", 
#'   "Oranges", "OrRd", "PuBu", "PuBuGn", "PuRd", "Purples", "RdPu", "Reds", 
#'   "YlGn", "YlGnBu", "YlOrBr", "YlOrRd"}
#'   \item{Diverging:}{"BrBG", "PiYG", "PRGn", "PuOr", "RdBu", "RdGy", "RdYlBu", 
#'   "RdYlGn", "Spectral"}
#'   }
#'   By default, "RdBu" is used if the first value of \code{colorLim} is 
#'   negative and "YlOrRd" otherwise.
#' @param addWhite logical. If \code{TRUE}, white is added to the color palette.
#'   (first element for sequential palettes and middle element for diverging 
#'   palettes). For a diverging palette, \code{nCol} should be set to an odd 
#'   number so that the middle color is white. 
#' @param nCol integer defining the number of colors to which the color palette 
#'   should be interpolated. Default is 51L. 
#'   \code{\link[grDevices]{colorRamp}} is used for color interpolation.
#' @param colorLim numeric vector with two values defining the color limits. 
#'   The first element of the color vector is assigned to the lower limit and 
#'   the last element of the color vector to the upper limit. Default is 
#'   c(0,1) if the values of \code{mat} are in [0,1], c(-1,1) if the values are 
#'   in [-1,1], and the minimum and maximum values otherwise.
#' @param revCol logical. If \code{TRUE}, the reversed color vector is used. 
#'   Default is \code{FALSE}. Ignored if \code{color} is given.
#' @param color an optional vector with colors used for cell coloring.
#' @param bg background color of the cells. Default is "white".
#' @param argsUpp optional list of arguments passed to 
#'   \code{\link[corrplot]{corrplot}}. Arguments set within \code{plotHeat()} 
#'   are overwritten by arguments in the list. Used for the 
#'   full heatmap if \code{type} is "full" and for the upper triangle if 
#'   \code{type} is "mixed" or "upper".
#' @param argsLow same as \code{argsUpp} but for the lower triangle 
#'   (if \code{type} is "mixed" or "lower").
#' 
#' @return Invisible list with two elements \code{argsUpper} and 
#'   \code{argsLower} containing the \code{\link[corrplot]{corrplot}} 
#'   arguments used for the upper and lower triangle of the heatmap.
#'   
#' @examples 
#' # Load data sets from American Gut Project (from SpiecEasi package)
#' data("amgut2.filt.phy")
#' 
#' # Split data into two groups: with and without seasonal allergies
#' amgut_season_yes <- phyloseq::subset_samples(amgut2.filt.phy, 
#'                                       SEASONAL_ALLERGIES == "yes")
#' amgut_season_no <- phyloseq::subset_samples(amgut2.filt.phy, 
#'                                      SEASONAL_ALLERGIES == "no")
#' 
#' # Sample sizes
#' phyloseq::nsamples(amgut_season_yes)
#' phyloseq::nsamples(amgut_season_no)
#' 
#' # Make sample sizes equal to ensure comparability
#' n_yes <- phyloseq::nsamples(amgut_season_yes)
#' 
#' amgut_season_no <- phyloseq::subset_samples(amgut_season_no, X.SampleID %in% 
#'                                      get_variable(amgut_season_no, 
#'                                      "X.SampleID")[1:n_yes])
#' 
#' # Network construction
#' amgut_net <- netConstruct(data = amgut_season_yes,
#'                           data2 = amgut_season_no,
#'                           measure = "pearson",
#'                           filtTax = "highestVar",
#'                           filtTaxPar = list(highestVar = 50),
#'                           zeroMethod = "pseudoZO", 
#'                           normMethod = "clr",
#'                           sparsMethod = "thresh",
#'                           thresh = 0.4,
#'                           seed = 123456)
#' 
#' # Estimated and sparsified associations of group 1
#' plotHeat(amgut_net$assoEst1, textUpp = "none", labCex = 0.6)
#' plotHeat(amgut_net$assoMat1, textUpp = "none", labCex = 0.6)
#' 
#' # Compute graphlet correlation matrices and perform significance tests
#' adja1 <- amgut_net$adjaMat1
#' adja2 <- amgut_net$adjaMat2
#' 
#' gcm1 <- calcGCM(adja1)
#' gcm2 <- calcGCM(adja2)
#' 
#' gcmtest <- testGCM(obj1 = gcm1, obj2 = gcm2)
#' 
#' # Mixed heatmap of GCM1 and significance codes
#' plotHeat(mat = gcmtest$gcm1, 
#'          pmat = gcmtest$pAdjust1,
#'          type = "mixed", 
#'          textLow = "code")
#' 
#' # Mixed heatmap of GCM2 and p-values (diagonal disabled)
#' plotHeat(mat = gcmtest$gcm1, 
#'          pmat = gcmtest$pAdjust1,
#'          diag = FALSE,
#'          type = "mixed", 
#'          textLow = "pmat")
#' 
#' # Mixed heatmap of differences (GCM1 - GCM2) and significance codes
#' plotHeat(mat = gcmtest$diff, 
#'          pmat = gcmtest$pAdjustDiff,
#'          type = "mixed", 
#'          textLow = "code",
#'          title = "Differences between GCMs (GCM1 - GCM2)",
#'          mar = c(0, 0, 2, 0))
#' 
#' # Heatmap of differences (insignificant values are blank)
#' plotHeat(mat = gcmtest$diff, 
#'          pmat = gcmtest$pAdjustDiff,
#'          type = "full", 
#'          textUpp = "sigmat")
#' 
#' # Same as before but with higher significance level
#' plotHeat(mat = gcmtest$diff, 
#'          pmat = gcmtest$pAdjustDiff,
#'          type = "full", 
#'          textUpp = "sigmat",
#'          argsUpp = list(sig.level = 0.1))
#' 
#' # Heatmap of absolute differences
#' # (different position of labels and legend)
#' plotHeat(mat = gcmtest$absDiff, 
#'          type = "full", 
#'          labPos = "d",
#'          legendPos = "b")
#' 
#' # Mixed heatmap of absolute differences 
#' # (different methods, text options, and color palette)
#' plotHeat(mat = gcmtest$absDiff,
#'          type = "mixed",
#'          textLow = "mat",
#'          methUpp = "number",
#'          methLow = "circle",
#'          labCol = "black",
#'          textCol = "gray50",
#'          textCex = 1.3,
#'          textFont = 2,
#'          digits = 1L,
#'          colorLim = range(gcmtest$absDiff),
#'          colorPal = "Blues",
#'          nCol = 21L,
#'          bg = "darkorange",
#'          addWhite = FALSE)
#' 
#' # Mixed heatmap of differences 
#' # (different methods, text options, and color palette)
#' plotHeat(mat = gcmtest$diff,
#'          type = "mixed",
#'          textLow = "none",
#'          methUpp = "number",
#'          methLow = "pie",
#'          textCex = 1.3,
#'          textFont = 2,
#'          digits = 1L,
#'          colorLim = range(gcmtest$diff),
#'          colorPal = "PiYG",
#'          nCol = 21L,
#'          bg = "gray80")
#' 
#' # Heatmap of differences with given color vector
#' plotHeat(mat = gcmtest$diff, 
#'          nCol = 21L,
#'          color = grDevices::colorRampPalette(c("blue", "white", "orange"))(31))
#'   
#' 
#' @importFrom corrplot corrplot
#' @importFrom grDevices colorRampPalette
#' @importFrom RColorBrewer brewer.pal
#' @export

plotHeat <- function(mat, 
                     pmat = NULL,
                     type = "full",
                     textUpp = "mat",
                     textLow = "code",
                     methUpp = "color",
                     methLow = "color",
                     diag = TRUE,
                     title = "",
                     mar = c(0, 0, 1, 0),
                     labPos = "lt",
                     labCol = "gray40",
                     labCex = 1.1,
                     textCol = "black",
                     textCex = 1,
                     textFont = 1,
                     digits = 2L,
                     legendPos = "r",
                     colorPal = NULL,
                     addWhite = TRUE,
                     nCol = 51L,
                     colorLim = NULL,
                     revCol = FALSE,
                     color = NULL,
                     bg = "white",
                     argsUpp = NULL,
                     argsLow = NULL) {
  
  # Check input arguments
  argsIn <- as.list(environment())
  
  argsOut <- .checkArgsPlotHeat(argsIn)
  
  for (i in 1:length(argsOut)) {
    assign(names(argsOut)[i], argsOut[[i]])
  }
  
  #-----------------------------------------------------------------------------
  # Colors
  
  # Sequential and diverging palettes from RColorBrewer function
  sequential <- c("Blues", "BuGn", "BuPu", "GnBu", "Greens", "Greys", 
                  "Oranges", "OrRd", "PuBu", "PuBuGn", "PuRd", "Purples", 
                  "RdPu", "Reds", "YlGn", "YlGnBu", "YlOrBr", "YlOrRd")
  
  diverging <- c("BrBG", "PiYG", "PRGn", "PuOr", "RdBu", "RdGy", "RdYlBu", 
                 "RdYlGn", "Spectral")
  
  # Set color limits
  if (is.null(colorLim)) {
    mrange <- range(mat)
    
    if (mrange[1] >= -1 & mrange[2] <= 1) {
      if (min(mat) < 0) {
        colorLim <- c(-1, 1)
        
      } else {
        colorLim <-  c(0, 1)
      }
    } else {
      colorLim <- mrange
    }
  }
  
  if (is.null(color)) {
    
    # Use diverging colors if mat in [-1, 1] and sequential colors otherwise
    if (is.null(colorPal)) {
      if (colorLim[1] < 0) {
        colorPal <- "RdBu"
        
      } else {
        colorPal <-  "YlOrRd"
      }
    }
    
    if (colorPal %in% diverging) {
      # Get colors of chosen palette
      color <- RColorBrewer::brewer.pal(n = 11, name = colorPal)
      
      # Replace middle color by white
      if (addWhite) color[6] <- "#FFFFFF"
      
      # Interpolate color vector to nCol colors
      color <- grDevices::colorRampPalette(color)(nCol)
      
    } else {
      
      # Get colors of chosen palette
      color <- RColorBrewer::brewer.pal(n = 9, name = colorPal)
      
      # Replace first color by white
      if (addWhite) color[1] <- "#FFFFFF"
      
      # Interpolate color vector to nCol colors
      color <- grDevices::colorRampPalette(color)(nCol)
    }
    
    # Revert color vector
    if (revCol) color <- rev(color)
  }
  
  #-----------------------------------------------------------------------------
  # Set arguments for the different text options
  argsValues <- list(corr = mat,
                     addCoef.col = textCol,
                     number.cex = textCex,
                     number.font = textFont,
                     insig = "n",
                     number.digits = digits)
  
  if (type == "mixed" && !diag) {
    diag(argsValues$corr) <- 0
    argsValues$p.mat <- matrix(0, nrow = nrow(mat), ncol = ncol(mat))
    dimnames(argsValues$p.mat) <- dimnames(mat)
    diag(argsValues$p.mat) <- 1
    argsValues$sig.level <- 0.9
    argsValues$insig <- "blank"
  }
  
  argsSigVals <- list(corr = mat,
                      p.mat = pmat, 
                      insig ='blank',
                      addCoef.col = textCol, 
                      number.cex = textCex,
                      number.font = textFont,
                      number.digits = digits,
                      sig.level = 0.05)
  
  argsPvals <- list(corr = mat,
                    p.mat = pmat,
                    insig = 'p-value',
                    sig.level = -1,
                    pch.col = textCol,
                    pch.cex = textCex,
                    number.cex = textCex,
                    number.font = textFont,
                    number.digits = digits)
  
  argsCode <- list(corr = mat,
                   p.mat = pmat,
                   sig.level = c(0.001, 0.01, 0.05),
                   insig = "label_sig",
                   pch.cex = textCex,
                   pch.col = textCol)
  
  argsNone <- list(corr = mat)
  
  # Arguments added in all cases
  argsAdd <- list(order = "original",
                  tl.pos = labPos,
                  tl.col = labCol,
                  tl.cex = labCex,
                  cl.pos = legendPos,
                  col = color,
                  bg = bg,
                  is.corr = FALSE,
                  col.lim = colorLim,
                  title = title, 
                  mar = mar)
  
  # If TRUE, the upper triangle is plotted first
  upperFirst <- TRUE
  
  #-----------------------------------------------------------------------------
  # Arguments for the upper triangle
  
  argsUpper <- NULL
  
  if (type %in% c("mixed", "full", "upper")) {
    argsUpper <- switch (textUpp,
                         "mat" = argsValues, 
                         "pmat" = argsPvals, 
                         "code" = argsCode, 
                         "sigmat" = argsSigVals, 
                         "none" = argsNone)
    
    argsUpper$method <- methUpp
    
    argsUpper <- append(argsUpper, argsAdd)
    
    argsUpper$type <- switch(type,
                             "mixed" = "upper",
                             "full" = "full",
                             "upper" = "upper")
    
    if (type %in% c("full", "upper") && !diag) {
      argsUpper$diag <- FALSE
      
    } else if (type == "mixed") {
      if (textUpp == "mat") {
        argsUpper$add <- TRUE
        upperFirst <- FALSE
      }
    }
    
    # Append and replace arguments by user-defined arguments
    if (!is.null(argsUpp)) {
      argsUpper <- append(argsUpper, 
                          argsUpp[!names(argsUpp) %in% names(argsUpper)])
      argsUpper[names(argsUpp)] <- argsUpp
    }
    
  }
  
  #-----------------------------------------------------------------------------
  # Arguments for the lower triangle
  
  argsLower <- NULL
  
  if (type %in% c("mixed", "lower")) {
    argsLower <- switch (textLow,
                         "mat" = argsValues, 
                         "pmat" = argsPvals, 
                         "code" = argsCode, 
                         "sigmat" = argsSigVals, 
                         "none" = argsNone)
    
    argsLower$method <- methLow
    
    argsLower <- append(argsLower, argsAdd)
    
    argsLower$type <- "lower"
    
    if (type == "mixed") {
      if (textUpp != "mat") {
        argsLower$add <- TRUE
      }
      
    } else if (!diag) {
      argsLower$diag <- FALSE
    }
    
    # Append and replace arguments by user-defined arguments
    if (!is.null(argsLow)) {
      argsLower <- append(argsLower, 
                          argsLow[!names(argsLow) %in% names(argsLower)])
      argsLower[names(argsLow)] <- argsLow
    }
  }
  
  #-----------------------------------------------------------------------------
  # Plot the heatmaps
  if (type %in% c("mixed", "full", "upper")) {
    argsFirst <- if (upperFirst) argsUpper else argsLower
    
    .suppress_warnings(base::do.call(corrplot, args = argsFirst), 
                       startsWith, 
                       "col.lim interval ")
    
  }
  
  if (type %in% c("mixed", "lower")) {
    argsSec <- if (upperFirst) argsLower else argsUpper
    
    .suppress_warnings(base::do.call(corrplot, args = argsSec), 
                       startsWith, 
                       "col.lim interval ")
  }
  
  output <- list(argsUpper = argsUpper, argsLower = argsLower)
  
  invisible(output)
}






# ===== End R/plotHeat.R =====

# ===== Begin R/renameTaxa.R =====

#' @title Rename taxa
#'
#' @description Function for renaming taxa in a taxonomy table, which can be 
#'   given as matrix or phyloseq object. \cr\cr
#'   It comes with functionality for making unknown 
#'   and unclassified taxa unique and substituting them by the next higher known
#'   taxonomic level, e.g., an unknown genus "g__" can automatically be renamed 
#'   to "1_Streptococcaceae(F)".
#'   User-defined patterns determine the format of known and substituted names. 
#'   Unknown names (e.g., NAs) and unclassified taxa can be 
#'   handled separately. Duplicated names within one or more chosen ranks can 
#'   also be made unique by numbering them consecutively.
#'
#' @param taxtab taxonomy table (matrix containing the taxonomic names; columns 
#'   must be taxonomic ranks). Can also be an object of the classes: 
#'   \code{\link[phyloseq:phyloseq-class]{phyloseq}},
#'   \code{\link[SummarizedExperiment:SummarizedExperiment-class]{SummarizedExperiment}},
#'   \code{\link[TreeSummarizedExperiment:TreeSummarizedExperiment-class]{TreeSummarizedExperiment}}.
#' @param pat character specifying the pattern of new taxonomic names if the 
#'   current name is KNOWN.
#'   See the examples and default value for a demo. 
#'   Possible space holders are:
#'   \describe{
#'   \item{\code{<name>}}{Taxonomic name (either the original or replaced one)}
#'   \item{\code{<rank>}}{Taxonomic rank in lower case}
#'   \item{\code{<Rank>}}{Taxonomic rank with first letter in upper case}
#'   \item{\code{<r>}}{Abbreviated taxonomic rank in lower case}
#'   \item{\code{<R>}}{Abbreviated taxonomic rank in upper case}
#'   }
#' @param substPat character specifying the pattern of new taxonomic names if the 
#'   current name is UNKNOWN. The current name is substituted by the next higher 
#'   existing name. 
#'   Possible space holders (in addition to that of \code{pat}):
#'   \describe{
#'   \item{\code{<subst_name>}}{Substituted taxonomic name (next higher existing 
#'   name)}
#'   \item{\code{<subst_rank>}}{Taxonomic rank of substitute name in lower case}
#'   \item{\code{<subst_Rank>}}{Taxonomic rank of substitute name with first letter 
#'   in upper case}
#'   \item{\code{<subst_r>}}{Abbreviated taxonomic rank of substitute name in 
#'   lower case}
#'   \item{\code{<subst_R>}}{Abbreviated taxonomic rank of substitute name in 
#'   upper case}
#'   }
#' @param unknown character vector giving the labels of unknown taxa, without 
#'   leading rank label (e.g., "g_" or "g__" for genus level). If 
#'   \code{numUnknown = TRUE}, unknown names are replaced by a number.
#' @param numUnknown logical. If \code{TRUE}, a number is assigned to all 
#'   unknown taxonomic names (defined by \code{unknown}) to make them unique.
#' @param unclass character vector giving the label of unclassified taxa, 
#'   without leading rank label (e.g., "g_" or "g__" for genus level). If 
#'   \code{numUnclass = TRUE}, a number is added to the names of unclassified 
#'   taxa. Note that unclassified taxa and unknown taxa get a separate numbering 
#'   if \code{unclass} is set. To replace all unknown and unclassified taxa by 
#'   numbers, add "unclassified" (or the appropriate counterpart) to 
#'   \code{unknown} and set \code{unclass} to \code{NULL}.
#' @param numUnclass logical. If \code{TRUE}, a number is assigned to all 
#'   unclassified taxa (defined by \code{unclass}) to make them unique. 
#'   The pattern is defined via \code{numUnclassPat}.
#' @param numUnclassPat character defining the pattern used for numbering 
#'   unclassified taxa. Must include a space holder for the name ("<name>") and
#'   one for the number ("<num>"). Default is "<name><num>" resulting e.g., in
#'   "unclassified1".
#' @param numDupli character vector giving the ranks that should be made unique 
#'   by adding a number. Elements must match column names. The pattern is 
#'   defined via \code{numDupliPat}.
#' @param numDupliPat character defining the pattern used for numbering 
#'   duplicated names (if \code{numDupli} is given). Must include a space holder 
#'   for the name ("<name>") and one for the number ("<num>"). 
#'   Default is "<name><num>" resulting e.g., in "Ruminococcus1".
#' @param ranks character vector giving rank names used for renaming the 
#'   taxa. If \code{NULL}, the functions tries to automatically set rank names
#'   based on common usage.
#' @param ranksAbb character vector giving abbreviated rank names, which are 
#'   directly used for the place holders <r>, <subst_r>, <R>, and <subst_R> 
#'   (the former two in lower case and the latter two in upper case). 
#'   If \code{NULL}, the first letter of the rank names is used.
#' @param ignoreCols numeric vector with columns to be ignored. Names remain
#'   unchanged for these columns. Columns containing \code{NA}s are ignored 
#'   automatically only if \code{ignoreCols = NULL}. 
#'   Note: length of \code{ranks} and \code{ranksAbb} must 
#'   match the number of non-ignored columns.
#' @return Renamed taxonomy table (matrix or phyloseq object, depending on the 
#'   input).
#'
#' @examples
#' #--- Load and edit data -----------------------------------------------------
#' 
#' library(phyloseq)
#' data("GlobalPatterns")
#' global <- subset_taxa(GlobalPatterns, Kingdom == "Bacteria")
#' taxtab <- global@tax_table@.Data[1:10, ]
#' 
#' # Add some unclassified taxa
#' taxtab[c(2,3,5), "Species"] <- "unclassified"
#' taxtab[c(2,3), "Genus"] <- "unclassified"
#' taxtab[2, "Family"] <- "unclassified"
#' 
#' # Add some blanks
#' taxtab[7, "Genus"] <- " "
#' taxtab[7:9, "Species"] <- " "
#' 
#' # Add taxon that is unclassified up to Kingdom
#' taxtab[9, ] <- "unclassified"
#' taxtab[9, 1] <- "Unclassified"
#' 
#' # Add row names
#' rownames(taxtab) <- paste0("OTU", 1:nrow(taxtab))
#' 
#' print(taxtab)
#' 
#' #--- Example 1 (default setting) --------------------------------------------
#' 
#' # Example 1 (default setting)
#' # - Known names are replaced by "<r>_<name>"
#' # - Unknown names are replaced by "<r>_<name>_<subst_r>_<subst_name>"
#' # - Unclassified taxa have separate numbering
#' # - Ranks are taken from column names
#' # - e.g., unknown genus -> "g_1_f_Streptococcaceae"
#' 
#' renamed1 <- renameTaxa(taxtab)
#' renamed1
#' 
#' #--- Example 2 --------------------------------------------------------------
#' # - Use phyloseq object (subset of class clostridia to decrease runtime)
#' 
#' global_sub <- subset_taxa(global, Class == "Clostridia")
#' 
#' renamed2 <- renameTaxa(global_sub)
#' tax_table(renamed2)[1:5, ]
#' 
#' #--- Example 3 --------------------------------------------------------------
#' # - Known names remain unchanged
#' # - Substituted names are indicated by their rank in brackets
#' # - Pattern for numbering unclassified taxa changed
#' # - e.g., unknown genus -> "Streptococcaceae (F)"
#' # - Note: Numbering of unknowns is not shown because "<name>" is not 
#' #   included in "substPat"
#' 
#' renamed3 <- renameTaxa(taxtab, numUnclassPat = "<name>_<num>",
#'                          pat = "<name>", 
#'                          substPat = "<subst_name> (<subst_R>)")
#' renamed3
#' 
#' #--- Example 4 --------------------------------------------------------------
#' # - Same as before but numbering shown for unknown names
#' # - e.g., unknown genus -> "1 Streptococcaceae (F)"
#' 
#' renamed4 <- renameTaxa(taxtab, numUnclassPat = "<name>_<num>",
#'                          pat = "<name>", 
#'                          substPat = "<name> <subst_name> (<subst_R>)")
#' renamed4
#' 
#' #--- Example 5 --------------------------------------------------------------
#' # - Same numbering for unkown names and unclassified taxa
#' # - e.g., unknown genus -> "1_Streptococcaceae(F)"
#' # - Note: We get a warning here because "Unclassified" (with capital U) 
#' #   are not included in "unknown" but occur in the data
#' 
#' renamed5 <- renameTaxa(taxtab, unclass = NULL,
#'                          unknown = c(NA, " ", "unclassified"), 
#'                          pat = "<name>", 
#'                          substPat = "<name>_<subst_name>(<subst_R>)")
#' renamed5
#' 
#' #--- Example 6 --------------------------------------------------------------
#' # - Same as before, but OTU9 is now renamed correctly
#' 
#' renamed6 <- renameTaxa(taxtab, unclass = NULL,
#'                          unknown = c(NA, " ", "unclassified", "Unclassified"),
#'                          pat = "<name>", 
#'                          substPat = "<name>_<subst_name>(<subst_R>)")
#' renamed6
#' 
#' #--- Example 7 --------------------------------------------------------------
#' # - Add "(<Rank>: unknown)" to unknown names
#' # - e.g., unknown genus -> "1 Streptococcaceae (Genus: unknown)"
#' 
#' renamed7 <- renameTaxa(taxtab, unclass = NULL,
#'                          unknown = c(NA, " ", "unclassified", "Unclassified"),
#'                          pat = "<name>", 
#'                          substPat = "<name> <subst_name> (<Rank>: unknown)")
#' renamed7
#' 
#' #--- Example 8 --------------------------------------------------------------
#' # - Do not substitute unknowns and unclassified taxa by higher ranks
#' # - e.g., unknown genus -> "1"
#' 
#' renamed8 <- renameTaxa(taxtab, 
#'                          pat = "<name>", substPat = "<name>")
#' renamed8
#' 
#' #--- Example 9 --------------------------------------------------------------
#' # - Error if ranks cannot be automatically determined 
#' #   from column names or taxonomic names
#' 
#' taxtab_noranks <- taxtab
#' colnames(taxtab_noranks) <- paste0("Rank", 1:ncol(taxtab))
#' head(taxtab_noranks)
#' 
#' \dontrun{
#' renamed9 <- renameTaxa(taxtab_noranks, 
#'                          pat = "<name>", 
#'                          substPat = "<name>_<subst_name>(<subst_R>)")
#' }
#' 
#' # Ranks can either be given via "ranks" ... 
#' (ranks <- colnames(taxtab))
#' 
#' renamed9 <- renameTaxa(taxtab_noranks, 
#'                          pat = "<name>", 
#'                          substPat = "<name>_<subst_name>(<subst_R>)",
#'                          ranks = ranks)
#' renamed9
#' 
#' # ... or "ranksAbb" (we now use the lower case within "substPat")
#' (ranks <- substr(colnames(taxtab), 1, 1))
#' 
#' renamed9 <- renameTaxa(taxtab_noranks, 
#'                          pat = "<name>", 
#'                          substPat = "<name>_<subst_name>(<subst_r>)",
#'                          ranksAbb = ranks)
#' renamed9
#' 
#' #--- Example 10 -------------------------------------------------------------
#' # - Make names of ranks "Family" and "Order" unique by adding numbers to 
#' #   duplicated names
#' 
#' renamed10 <- renameTaxa(taxtab, 
#'                           pat = "<name>", 
#'                           substPat = "<name>_<subst_name>(<subst_R>)",
#'                           numDupli = c("Family", "Order"))
#' renamed10
#' 
#' any(duplicated(renamed10[, "Family"]))
#' any(duplicated(renamed10[, "Order"]))
#'
#' @importFrom phyloseq tax_table
#' @export

renameTaxa <- function(taxtab, 
                       pat = "<r>_<name>",
                       substPat = "<r>_<name>_<subst_r>_<subst_name>",
                       unknown = c(NA, "", " ", "__"),
                       numUnknown = TRUE,
                       unclass = c("unclassified", "Unclassified"),
                       numUnclass = TRUE,
                       numUnclassPat = "<name><num>",
                       numDupli = NULL,
                       numDupliPat = "<name><num>",
                       ranks = NULL, ranksAbb = NULL, 
                       ignoreCols = NULL) {
  
  stopifnot(is.character(pat))
  stopifnot(is.character(substPat))
  stopifnot(is.logical(numUnknown))
  stopifnot(is.logical(numUnclass))
  
  if (inherits(taxtab, "phyloseq")) {
    
    tax <- as.matrix(taxtab@tax_table@.Data)
    
  } else if (inherits(taxtab, c("SummarizedExperiment", 
                                "TreeSummarizedExperiment"))) {
    
    if (is.null(rowData(taxtab)) || ncol(rowData(taxtab)) == 0) {
      stop("rowData(taxtab) must be non-empty.")
    }
    
    tax <- as.matrix(rowData(taxtab))
    
  } else {
    tax <- as.matrix(taxtab)
  }
  
  # Input check for numUnclass and numDupli
  
  if (numUnclass) {
    if (!grepl("<name>", numUnclassPat)) {
      stop('Argument "numUnclassPat" must contain a space holder "<name>".')
    }
    if (!grepl("<num>", numUnclassPat)) {
      stop('Argument "numUnclassPat" must contain a space holder "<num>".')
    }
  }
  
  if (!is.null(numDupli)) {
    if (!all(numDupli %in% colnames(tax))) {
      stop('Ranks given with "numDupli" must match column names of ' ,
           'taxonomy table.')
    }
    
    if (!grepl("<name>", numDupliPat)) {
      stop('Argument "numDupliPat" must contain a space holder "<name>".')
    }
    
    if (!grepl("<num>", numDupliPat)) {
      stop('Argument "numDupliPat" must contain a space holder "<num>".')
    }
  }
  
  # Remove columns to ignore
  if (!is.null(ignoreCols)) {
    if (is.character(ignoreCols)) {
      ignoreCols <- which(colnames(tax) %in% ignoreCols)
    }
    
  } else {
    # Ignore columns that contain NAs only
    ignore.tmp <- which(apply(tax, 2, function(x) all(is.na(x))))
    
    if (length(ignore.tmp) == 1) {
      message(paste0("Column ", ignore.tmp, 
                     " contains NAs only and is ignored."))
      ignoreCols <- ignore.tmp
      
    } else if (length(ignore.tmp) > 1) {
      message(paste0("Columns ", ignore.tmp, 
                     " contain NAs only and are ignored."))
      ignoreCols <- ignore.tmp
    }
  }
  
  tax_orig <- tax
  
  if (!is.null(ignoreCols)) {
    tax <- tax_orig[, -ignoreCols]
    
  } 
  
  # Define ranks
  nranks <- ncol(tax)
  
  ranks.tmp <- c("Life", "Domain", "Kingdom", "Phylum", "Class", "Order", 
                 "Family", "Genus", "Species")
  ranksAbb.tmp <- substr(tolower(ranks.tmp), 1, 1)
  
  missRanks <- missRanksAbb <- FALSE
  
  if (is.null(ranks)) {
    if (any(ranks.tmp %in% colnames(tax) | 
            tolower(ranks.tmp) %in% colnames(tax))) {
      ranks <- colnames(tax)
      
    } else {
      
      repl <- 0
      ranks <- rep(NA, ncol(tax))
      
      for (r in seq_along(ranks.tmp)) {
        sel <- grep(paste0(ranksAbb.tmp, "_")[r], t(tax)) %% nranks
        
        if (length(sel) != 0) {
          sel <- sel[1]
          if (sel == 0) sel <- nranks
          ranks[sel] <- ranks.tmp[r]
          repl <- repl + 1
        }
      }
      
      if (repl != nranks) {
        missRanks <- TRUE
        
      } 
    }
    
  } else {
    if (length(ranks) != nranks) {
      stop("Length of 'ranks' does not match number of columns")
    }
  }
  
  
  if (is.null(ranksAbb)) {
    if (missRanks) {
      missRanksAbb <- TRUE
    } else {
      ranksAbb <- substr(tolower(ranks), 1, 1)
    }
    
  } else {
    if (length(ranksAbb) != nranks) {
      stop("Length of 'ranksAbb' does not match number of columns")
    }
  }
  
  # Stop if full rank names are not given but needed
  if (missRanks && (grepl("<rank>", pat) | 
                    grepl("<Rank>", pat))) {
    stop("Ranks could not be determined but are needed for the given pattern. ", 
         "Please provide 'ranks'")
  }
  
  if (missRanks && (grepl("<rank>", substPat) | 
                    grepl("<Rank>", substPat) | 
                    grepl("<subst_rank>", substPat) | 
                    grepl("<subst_Rank>", substPat))) {
    stop("Ranks could not be determined but are needed for the given ", 
         "substitute pattern. Please provide 'ranks'")
  }
  
  # Stop if abbreviated rank names are not given but needed
  if (missRanksAbb && (grepl("<r>", pat) | 
                       grepl("<R>", pat))) {
    stop("Abbreviated ranks could not be determined but are needed for the ", 
         "given pattern. Please provide 'ranks' or 'ranksAbb'.")
  }
  
  if (missRanksAbb && (grepl("<r>", substPat) | 
                       grepl("<R>", substPat) | 
                       grepl("<subst_r>", substPat) | 
                       grepl("<subst_R>", substPat))) {
    stop("Ranks could not be determined but are needed for the given ", 
         "substitute pattern. Please provide 'ranks' or 'ranksAbb'.")
  }
  
  
  for (r in seq_along(ranksAbb.tmp)) {
    tax <- gsub(paste0(ranksAbb.tmp[r], "__"), "", tax)
    tax <- gsub(paste0(ranksAbb.tmp[r], "_"), "", tax)
  }
  
  #-----------------------------------------------------------------------------
  ### Make labels unique
  
  unknownMat <- matrix(data = FALSE, nrow = nrow(tax), ncol  = nranks)
  dimnames(unknownMat) <- dimnames(tax)
  
  # Add number to unclassified taxa
  if (!is.null(unclass)) {
    
    if (numUnclass) {
      # Split pattern
      pat.tmp <- unlist(strsplit(numUnclassPat, "<"))
      pat.tmp <- unlist(strsplit(pat.tmp, ">"))
      numUnclassPat <- pat.tmp
      
      for (c in 1:nranks) {
        # Detect unclassified taxa
        isunclass <- tax[, c] %in% unclass
        
        if (sum(isunclass) > 0) {
          # Replace names according to pattern
          tmp <- matrix(rep(numUnclassPat, 
                            each = sum(isunclass)), nrow = sum(isunclass))
          tmp[tmp == "name"] <- tax[isunclass, c]
          tmp[tmp == "num"] <- 1:sum(isunclass)
          
          tax[isunclass, c] <- apply(tmp, 1, paste, collapse="")
          
          unknownMat[isunclass, c] <- TRUE
        }
      }
    }
    
  } else {
    if (any(grepl("unclass", tax, ignore.case = TRUE))) {
      unclassname <- unique(tax[grep("unclass", tax, ignore.case = TRUE)])
      
      if (!all(unclassname %in% unknown)) {
        unclassname <- unclassname[!unclassname %in% unknown]
        warning(paste0('Taxonomy table contains unclassified taxa. ',
                       'Consider adding "', unclassname, 
                       '" to argument "unknown".'))
      }
    }
  }
  
  # Replace unknowns by number
  if (numUnknown) {
    for (c in 1:nranks) {
      
      # Add a number if the rank is unknown
      isunknown <- tax[, c] %in% unknown
      
      if (sum(isunknown) > 0) {
        tax[isunknown, c] <- 1:sum(isunknown)
        unknownMat[isunknown, c] <- TRUE
      }
    }
  }
  
  # Make duplicates unique
  if (!is.null(numDupli)) {
    # Split pattern
    pat.tmp <- unlist(strsplit(numDupliPat, "<"))
    pat.tmp <- unlist(strsplit(pat.tmp, ">"))
    numDupliPat <- pat.tmp
    
    for (c in seq_along(numDupli)) {
      tax.tmp <- tax[, numDupli[c]]
      dupli <- table(tax.tmp)[table(tax.tmp) > 1]
      
      if (length(dupli) > 0) {
        for (d in seq_along(dupli)) {
          # Replace names according to pattern
          tmp <- matrix(rep(numDupliPat, each = dupli[d]), nrow = dupli[d])
          tmp[tmp == "name"] <- names(dupli[d])
          tmp[tmp == "num"] <- 1:dupli[d]
          
          tax.tmp[tax.tmp == names(dupli[d])] <- apply(tmp, 1, paste, 
                                                       collapse="")
        }
        
        tax[, numDupli[c]] <- tax.tmp
      }
    }
  }
  
  #-----------------------------------------------------------------------------
  
  pat.tmp <- unlist(strsplit(pat, "<"))
  pat.tmp <- unlist(strsplit(pat.tmp, ">"))
  pat <- pat.tmp
  
  pat.tmp <- unlist(strsplit(substPat, "<"))
  pat.tmp <- unlist(strsplit(pat.tmp, ">"))
  substPat <- pat.tmp
  
  for (i in 1:nrow(tax)) {
    
    for (r in nranks:1) {
      name <- tax[i, r]
      isunknown <- unknownMat[i, r]
      usesubst <- NA
      
      if (isunknown) {
        usesubst <- TRUE
        
        # Which ranks are known?
        knownr <- which(!unknownMat[i, ])
        
        if (length(knownr) == 0) {
          # If all ranks are unknown, take name of the highest rank
          sr <- 1
          if (r == 1) usesubst <- FALSE
          
        } else {
          # Select last known rank
          sr <- knownr[length(knownr)]
        }
        
      } else {
        usesubst <- FALSE
      }
      
      # Assign the right pattern
      if (usesubst) {
        patout <- substPat
      } else {
        patout <- pat
      }
      
      
      patout[patout == "r"] <- tolower(ranksAbb[r])
      patout[patout == "R"] <- toupper(ranksAbb[r])
      patout[patout == "rank"] <- tolower(ranks[r])
      patout[patout == "Rank"] <- paste0(toupper(substr(ranks[r], 1, 1)), 
                                         substr(ranks[r], 2, 
                                                nchar(ranks[r])))
      patout[patout == "name"] <- name
      
      if (usesubst) {
        patout[patout == "subst_r"] <- tolower(ranksAbb[sr])
        patout[patout == "subst_R"] <- toupper(ranksAbb[sr])
        patout[patout == "subst_rank"] <- tolower(ranks[sr])
        patout[patout == "subst_Rank"] <- paste0(toupper(substr(ranks[sr], 1, 1)), 
                                                 substr(ranks[sr], 2, 
                                                        nchar(ranks[sr])))
        patout[patout == "subst_name"] <- tax[i, sr]
      }
      
      taxname <- paste(patout, collapse = "")
      
      tax[i, r] <- taxname
    }
  }
  
  if (!is.null(ignoreCols)) {
    taxout <- tax_orig
    taxout[, (1:ncol(tax_orig))[-ignoreCols]] <- tax
  } else {
    taxout <- tax
  }
  
  if (inherits(taxtab, "phyloseq")) {
    phyloseq::tax_table(taxtab) <- phyloseq::tax_table(taxout)
    taxout <- taxtab
  } 
  
  if (inherits(taxtab, c("SummarizedExperiment", 
                         "TreeSummarizedExperiment"))) {
    rowData(taxtab) <- taxout 
    taxout <- taxtab
  }
  
  return(taxout)
}





# ===== End R/renameTaxa.R =====

# ===== Begin R/testGCM.R =====

#' @title Test GCM(s) for statistical significance
#' 
#' @description The function tests whether graphlet correlations (entries of 
#'   the GCM) are significantly different from zero.\cr\cr
#'   If two GCMs are given, the graphlet correlations of the two networks are 
#'   tested for being significantly different, i.e., Fishers z-test 
#'   is performed to test if the absolute differences between graphlet 
#'   correlations are significantly different from zero. 
#' @param obj1 object of class \code{GCM} or \code{GCD} returned by
#'   \code{\link{calcGCM}} or \code{\link{calcGCD}}. See details.
#' @param obj2 optional object of class \code{GCM} returned by 
#'   \code{\link{calcGCM}}. See details.
#' @param adjust character indicating the method used for multiple testing
#'   adjustment.
#'   Possible values are "lfdr" (default) for local
#'   false discovery rate correction (via \code{\link[fdrtool]{fdrtool}}),
#'   "adaptBH" for the adaptive Benjamini-Hochberg method \cite{(Benjamini and
#'   Hochberg, 2000)}, or one of the methods provided by
#'   \code{\link[stats]{p.adjust}}.
#' @param lfdrThresh defines a threshold for the local fdr if "lfdr" is chosen
#'   as method for multiple testing correction. Defaults to 0.2 meaning
#'   that differences with a corresponding local fdr less than or equal to 0.2
#'   are identified as significant.
#' @param trueNullMethod character indicating the method used for estimating the
#'   proportion of true null hypotheses from a vector of p-values. Used for the
#'   adaptive Benjamini-Hochberg method for multiple testing adjustment (chosen
#'   by \code{adjust = "adaptBH"}). Accepts the provided options of the
#'   \code{method} argument of \code{\link[limma]{propTrueNull}}: "convest"
#'   (default), "lfdr", "mean", and "hist". Can alternatively be "farco" for
#'   the "iterative plug-in method" proposed by \cite{Farcomeni (2007)}.
#' @param alpha numeric value between 0 and 1 giving the desired significance 
#'   level.
#' @param verbose logical. If \code{TRUE} (default), progress messages 
#'   are printed.
#'   
#' @details
#'   By applying Student's t-test to the Fisher-transformed correlations, 
#'   all entries of the GCM(s) are tested for being 
#'   significantly different from zero:\cr\cr
#'   H0:  gc_ij = 0  vs.  H1: gc_ij != 0,\cr\cr
#'   with gc_ij being the graphlet correlations.\cr\cr
#'   
#'   If both GCMs are given or \code{obj1} is of class \code{GCD}, the absolute
#'   differences between graphlet correlations are tested for being different 
#'   from zero using Fisher's z-test. The hypotheses are:\cr\cr
#'   H0: |d_ij| = 0 vs. H1: |d_ij| > 0,\cr\cr
#'   where d_ij = gc1_ij - gc2_ij
#' @return A list with the following elements:
#'   \tabular{ll}{
#'   \code{gcm1}\tab Graphlet Correlatoin Matrix GCM1\cr
#'   \code{pvals1}\tab Matrix with p-values (H0: gc1_ij = 0)\cr
#'   \code{padjust1}\tab Matrix with adjusted p-values\cr
#'   }
#'   \cr
#'   Additional elements if two GCMs are given:
#'   \tabular{ll}{
#'   \code{gcm2}\tab Graphlet Correlatoin Matrix GCM2\cr
#'   \code{pvals2}\tab Matrix with p-values (H0: gc2_ij = 0)\cr
#'   \code{padjust2}\tab Matrix with adjusted p-values\cr
#'   \code{diff}\tab Matrix with differences between graphlet correlations 
#'   (GCM1 - GCM2)\cr
#'   \code{absDiff}\tab Matrix with absolute differences between graphlet 
#'   correlations (|GCM1 - GCM2|)\cr
#'   \code{pvalsDiff}\tab Matrix with p-values (H0: |gc1_ij - gc2_ij| = 0)\cr
#'   \code{pAdjustDiff}\tab Matrix with adjusted p-values\cr
#'   \code{sigDiff}\tab Same as \code{diff}, but non-significant differences 
#'   are set to zero.\cr
#'   \code{sigAbsDiff}\tab Same as \code{absDiff}, but non-significant 
#'   values are set to zero.
#'   }
#' 
#' @examples 
#' # See help page of calcGCD()
#' ?calcGCD
#' 
#' @export

testGCM <- function(obj1, 
                    obj2 = NULL,
                    adjust = "adaptBH",
                    lfdrThresh = 0.2,
                    trueNullMethod = "convest",
                    alpha = 0.05,
                    verbose = TRUE) {
  
  if (!(inherits(obj1, "GCM") | inherits(obj1, "GCD"))) {
    stop("\"obj1\" must be of class \"GCM\" or \"GCD\" returned by ", 
         "calcGCM() or calcGCD().")
  }
  
  if (!is.null(obj2)) {
    if (!(inherits(obj2, "GCM"))) {
      stop("\"obj2\" must be of class \"GCM\" returned by calcGCM().")
    }
  }
  
  adjust <- match.arg(adjust, c(p.adjust.methods, "lfdr", "adaptBH"))
  
  if (!is.numeric(lfdrThresh) | length(lfdrThresh) != 1 | lfdrThresh > 1 |
      lfdrThresh < 0) {
    stop("\"lfdrThresh\" must be a numeric value in [0, 1].")
  }
  
  trueNullMethod <- match.arg(trueNullMethod, 
                              c("convest", "lfdr", "mean", "hist", "farco"))
  
  if (!is.numeric(alpha) | length(alpha) != 1 | alpha < 0 | alpha > 1) {
    stop("\"alpha\" must be a numeric value in [0, 1].")
  }
  
  stopifnot(is.logical(verbose))
  
  #-----------------------------------------------------------------------------
  # Initialize variables
  
  if (inherits(obj1, "GCD")) {
    gcm1 <- obj1$gcm1
    n1 <- nrow(obj1$ocount1)
    
    gcm2 <- obj1$gcm2
    n2 <- nrow(obj1$ocount2)
    
  } else {
    gcm1 <- obj1$gcm
    n1 <- nrow(obj1$ocount)
    
    if (!is.null(obj2)) {
      gcm2 <- obj2$gcm
      
      n2 <- nrow(obj2$ocount)
      
    } else {
      gcm2 <- n2 <- NULL
    }
  }
  
  # Matrix for p-values
  pMat <- gcm1
  pMat[,] <- 1
  
  #-----------------------------------------------------------------------------
  # Test GCM1
  
  if (verbose) {
    message("Perform Student's t-test for GCM1 ... ")
  }
  
  corvec1 <- gcm1[lower.tri(gcm1)]
  
  df <- n1 - 2
  
  tstat <- (corvec1 * sqrt(df)) / sqrt(1 - corvec1^2)
  
  pVec1 <- 2 * (1 - stats::pt(abs(tstat), df))
  
  pVec1[pVec1 > 1] <- 1
  
  pvals1 <- pMat
  pvals1[lower.tri(pvals1)] <- pVec1
  pvals1[upper.tri(pvals1)] <- t(pvals1)[upper.tri(t(pvals1))]
  
  out <- list()
  
  out$gcm1 <- gcm1
  out$pvals1 <- pvals1
  
  if (adjust != "none") {
    
    if (verbose) {
      message(" Adjust for multiple testing ... ")
    }
    
    paVec1 <- multAdjust(pvals = pVec1, 
                         adjust = adjust,
                         trueNullMethod = "lfdr",
                         verbose = verbose)
    
    pAdjust1 <- pMat
    pAdjust1[lower.tri(pAdjust1)] <- paVec1
    pAdjust1[upper.tri(pAdjust1)] <- t(pAdjust1)[upper.tri(t(pAdjust1))]
    
    out$pAdjust1 <- pAdjust1
  }
  
  if (verbose) message("Done.")
  
  #-----------------------------------------------------------------------------
  # Test GCM2
  
  if (!is.null(gcm2)) {
    
    if (verbose) {
      message("\nPerform Student's t-test for GCM2 ... ")
    }
    
    corvec2 <- gcm2[lower.tri(gcm2)]
    
    df <- n2 - 2
    
    tstat <- (corvec2 * sqrt(df)) / sqrt(1 - corvec2^2)
    
    pVec2 <- 2 * (1 - stats::pt(abs(tstat), df))
    
    pVec2[pVec2 > 1] <- 1
    
    pvals2 <- pMat
    pvals2[lower.tri(pvals2)] <- pVec2
    pvals2[upper.tri(pvals2)] <- t(pvals2)[upper.tri(t(pvals2))]
    
    out$gcm2 <- gcm2
    out$pvals2 <- pvals2
    
    if (adjust != "none") {
      if (verbose) {
        message(" Adjust for multiple testing ... ")
      }
      
      paVec2 <- multAdjust(pvals = pVec2, 
                           adjust = adjust,
                           trueNullMethod = trueNullMethod, 
                           verbose = verbose)
      
      pAdjust2 <- pMat
      pAdjust2[lower.tri(pAdjust2)] <- paVec2
      pAdjust2[upper.tri(pAdjust2)] <- t(pAdjust2)[upper.tri(t(pAdjust2))]
      
      out$pAdjust2 <- pAdjust2
    }
    
    if (verbose) message("Done.")
  } 
  
  #-----------------------------------------------------------------------------
  # Test GCM1 - GCM2 for significance
  
  if (!is.null(gcm2)) {
    
    if (verbose) {
      message("\nTest GCM1 and GCM2 for differences ... ")
    }
    
    # Avoid extreme z values
    corvec1[corvec1 > 0.9999] <- 0.9999
    corvec2[corvec2 > 0.9999] <- 0.9999
    corvec1[corvec1 < -0.9999] <- -0.9999
    corvec2[corvec2 < -0.9999] <- -0.9999
    
    # z-transform correlations
    z1 <- atanh(corvec1)
    z2 <- atanh(corvec2)
    
    diff_z <- (z1 - z2)/sqrt(1/(n1 - 3) + (1/(n2 - 3)))
    
    pDiffVec <- 2 * (1 - pnorm(abs(diff_z)))
    
    pvalsDiff <- pMat
    pvalsDiff[lower.tri(pvalsDiff)] <- pDiffVec
    pvalsDiff[upper.tri(pvalsDiff)] <- t(pvalsDiff)[upper.tri(t(pvalsDiff))]
    
    # Matrix with differences in correlations
    diffs <- gcm1 - gcm2
    absDiffs <- abs(gcm1 - gcm2)
    diag(diffs) <- diag(absDiffs) <-0
    
    out$diff <- diffs
    out$absDiff <- absDiffs
    out$pvalsDiff <- pvalsDiff
    
    # Adjust for multiple testing
    if (adjust != "none") {
      
      if (verbose) {
        message(" Adjust for multiple testing ... ")
      }
      
      pAdjustVec <- multAdjust(pvals = pDiffVec, 
                               adjust = adjust,
                               trueNullMethod = trueNullMethod, 
                               verbose = verbose)
      
      # Matrix with adjusted p-values
      pAdjustDiff <- pMat
      pAdjustDiff[lower.tri(pAdjustDiff)] <- pAdjustVec
      pAdjustDiff[upper.tri(pAdjustDiff)] <- 
        t(pAdjustDiff)[upper.tri(t(pAdjustDiff))]
      
      out$pAdjustDiff <- pAdjustDiff
      
      pvalsDiff <- pAdjustDiff
    }
    
    sigDiffs <- diffs
    sigDiffs[pvalsDiff > alpha] <- 0
    
    sigAbsDiffs <- absDiffs
    sigAbsDiffs[pvalsDiff > alpha] <- 0
    
    out$sigDiff <- sigDiffs
    out$sigAbsDiff <- sigAbsDiffs
    
    if (verbose) message("Done.")
  }
  
  return(out)
}




# ===== End R/testGCM.R =====

# ===== Begin R/transform.R =====

.transToDiss <- function(x, dissFunc, dissFuncPar = NULL) {
  
  if (is.function(dissFunc)) {
    dissMat <- do.call(dissFunc, c(list(x), dissFuncPar))
    return(dissMat)
    
  } else if (dissFunc %in% c("signed", "unsigned", "signedPos")) {
    
    xvec <- x[lower.tri(x)]
    
    if (dissFunc == "signed") {
      dissvec <- sqrt(0.5 * (1-xvec))
    } else if (dissFunc == "unsigned") {
      dissvec <- sqrt(1-xvec^2)
    } else {
      dissvec <- sqrt(0.5 * (1-xvec))
      dissvec[xvec < 0] <- Inf
    }
    
    dissMat <- x
    dissMat[lower.tri(dissMat)] <- dissvec
    dissMat[upper.tri(dissMat)] <- t(dissMat)[upper.tri(t(dissMat))]
    dissMat[x == 0] <- Inf
    diag(dissMat) <- 0
    
  } else if (dissFunc == "TOMdiss") {
    if (is.null(dissFuncPar)) {
      dissFuncPar$TOMType <- ifelse(any(x<0), "signed", "unsigned")
      dissFuncPar$verbose <- 0
    }
    diag(x) <- 0
    dissMat <- do.call(WGCNA::TOMdist, c(list(adjMat = x), dissFuncPar))
    dissMat[dissMat == 1] <- Inf
    dimnames(dissMat) <- dimnames(x)
    
  } else {
    stop("Argument 'dissFunc' not specified correctly.")
  }
  return(dissMat)
}


.transToSim <- function(x, simFunc, simFuncPar = NULL) {
  if (is.function(simFunc)) {
    simMat <- do.call(simFunc, c(list(x), simFuncPar))
    return(simMat)
    
  } else {
    x.tmp <- x[upper.tri(x)]
    x.tmp <- x[!is.infinite(x)]
    if (all(x.tmp <= 1)) {
      simMat <- 1-x
      simMat[x == Inf] <- 0
      
    } else {
      simMat <- 1 / (1 + x)
    }
    
  }
  
  return(simMat)
}


.transToAdja <- function(x, weighted) {
  adjaMat <- x
  
  if (!weighted) {
    adjaMat[adjaMat != 0] <- 1
  }
  return(adjaMat)
}


.scaleDiss <- function(x) {
  xUpper <- x[upper.tri(x)]
  xScale <- (x - min(xUpper)) / (max(xUpper) - min(xUpper)  + 1)
  diag(xScale) <- 0
  xScale
}


# ===== End R/transform.R =====

