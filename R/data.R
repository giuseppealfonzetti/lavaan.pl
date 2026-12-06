#' The Law School Admission Test (LSAT), Section VI
#'
#' The LSAT is a classical example in educational testing for measuring ability
#' traits. This test was designed to measure a single latent ability scale.
#'
#' @format A data frame with 1000 rows and 5 binary columns (`y1` to `y5`).
#' @source Part of the data set given in Bock and Lieberman (1970).
#' @references
#' Bartholomew, D., Steel, F., Moustaki, I., & Galbraith, J. (2002).
#' *The Analysis and Interpretation of Multivariate Data for Social Scientists*.
#' London: Chapman and Hall.
#'
#' Bock, R., & Lieberman, M. (1970). Fitting a response model for \eqn{n}
#' dichotomously scored items. *Psychometrika*, 35, 179--197.
#' @examples
#' str(LSAT)
"LSAT"

#' 25 Personality Items Representing 5 Factors
#'
#' Twenty-five personality self-report items taken from the International
#' Personality Item Pool (IPIP) and collected as part of the Synthetic Aperture
#' Personality Assessment (SAPA) project, together with three demographic
#' variables (`gender`, `education`, and `age`).
#'
#' @format A data frame with 2236 complete-case rows and 28 columns.
#' @details Unlike `psych::bfi`, this data set retains only complete cases
#'   across all variables.
#' @note The `bfi` data set should not be confused with the Big Five Inventory
#'   (BFI) of John, Donahue, and Kentle (1991).
#' @source International Personality Item Pool (Goldberg, 1999) and the SAPA
#'   project (Revelle, Wilt, & Rosenthal, 2010, <https://www.sapa-project.org/>).
#' @references
#' Goldberg, L. R. (1999). A broad-bandwidth, public domain, personality
#' inventory measuring the lower-level facets of several five-factor models. In
#' I. Mervielde, I. Deary, F. De Fruyt, & F. Ostendorf (Eds.), *Personality
#' Psychology in Europe* (Vol. 7). Tilburg University Press.
#'
#' Revelle, W., Wilt, J., & Rosenthal, A. (2010). Individual differences in
#' cognition: New methods for examining the personality-cognition link. In A.
#' Gruszka, G. Matthews, & B. Szymura (Eds.), *Handbook of Individual
#' Differences in Cognition*. Springer.
#'
#' Revelle, W., Condon, D. M., Wilt, J., French, J. A., Brown, A., & Elleman,
#' L. G. (2016). Web and phone based data collection using planned missing
#' designs. In N. G. Fielding, R. M. Lee, & G. Blank (Eds.), *The SAGE Handbook
#' of Online Research Methods* (2nd ed.). Sage Publications.
#' @examples
#' str(bfi)
"bfi"
