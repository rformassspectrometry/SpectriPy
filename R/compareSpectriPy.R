#' @title Spectra similarity calculations using Python's matchms library
#'
#' @name compareSpectriPy
#'
#' @description
#'
#' The `compareSpectriPy()` function allows to calculate spectral similarity
#' scores using the `calculate_scores()` function of the Python
#' [matchms.similarity](https://matchms.readthedocs.io/en/latest/api/matchms.similarity.html).
#' module.
#'
#' **Note**: *SpectriPy* version >= 1.1.3 follows the changes introduced in
#' *matchms* version 0.32, where the `ModifiedCosine` method was replaced by
#' `ModifiedCosineGreedy` and `ModifiedCosineHungarian`.
#'
#' Selection and configuration of the algorithm can be performed with one of the
#' *parameter* objects/functions:
#'
#' - `CosineGreedy()`: calculate the *cosine similarity score* between
#'   spectra. The score is calculated by finding the best possible matches
#'   between peaks of two spectra. Two peaks are considered a potential match if
#'   their m/z ratios lie within the given `tolerance`. The underlying peak
#'   assignment problem is here solved in a *greedy* way. This can perform
#'   notably faster, but does occasionally deviate slightly from a fully correct
#'   solution (as with the `CosineHungarian` algorithm). In practice this
#'   will rarely affect similarity scores notably, in particular for smaller
#'   tolerances. The algorithm can be configured with parameters `tolerance`,
#'   `mz_power` and `intensity_power`, `noise_cutoff`, `remove_precursor` and
#'   `offset_to_precursor` (see parameter description for more details). The
#'   last 3 parameters were introduced with *matchms* version 1.0.
#'   See also
#'   [matchms CosineGreedy](https://matchms.readthedocs.io/en/latest/api/matchms.similarity.CosineGreedy.html) for more information.
#'
#' - `CosineHungarian()`: calculate the *cosine similarity score* as with
#'   `CosineGreedy`, but using the Hungarian algorithm to find the best
#'   matching peaks between the compared spectra. The algorithm can be
#'   configured with parameters `tolerance`, `mz_power` and `intensity_power`,
#'   `noise_cutoff`, `remove_precursor` and `offset_to_precursor`
#'   (see parameter description for more details). See also
#'   [matchms CosingHungarian](https://matchms.readthedocs.io/en/latest/api/matchms.similarity.CosineHungarian.html) for more information.
#'
#' - `ModifiedCosineGreedy()`: calculate an approximate modified cosine score;
#'   the modified cosine score aims at quantifying the similarity between two
#'   mass spectra. The score is calculated by finding the best possible matches
#'   between peaks of two spectra. This implementation solves the peak
#'   assignment in a greedy way and is therefore an approximation. Two peaks are
#'   considered a potential match if their m/z ratios lie within the given
#'   `tolerance`, or if their m/z ratios lie within the tolerance once a
#'   mass shift is applied. The mass shift is simply the difference in
#'   precursor-m/z between the two spectra.
#'   See also [matchms ModifiedCosineGreedy](https://matchms.readthedocs.io/en/stable/api/matchms.similarity.html#matchms.similarity.ModifiedCosineGreedy) for more information.
#'
#' - `ModifiedCosineHungarian()`: calculate exact modified cosine score between
#'   mass spectra. The modified cosine score quantifies similarity between two
#'   mass spectra with optional precursor-based mass shift. The mass shift is
#'   simply the difference in precursor-m/z between the two spectra.
#'   See also [matchms ModifiedCosineHungarian](https://matchms.readthedocs.io/en/stable/api/matchms.similarity.html#matchms.similarity.ModifiedCosineHungarian) for more information.
#'
#' - `NeutralLossesCosine()`: The neutral losses cosine score aims at
#'   quantifying the similarity between two mass spectra. The score is
#'   calculated by finding the best possible matches between peaks of two
#'   spectra. Two peaks are considered a potential match if their m/z ratios lie
#'   within the given `tolerance` once a mass shift is applied. The mass shift
#'   is the difference in precursor-m/z between the two spectra. See also
#'   [matchms NeutralLossesCosine](https://matchms.readthedocs.io/en/latest/api/matchms.similarity.NeutralLossesCosine.html) for more information.
#'
#' - `FingerprintSimilarity()`: Calculate similarity between molecules based
#'   on their fingerprints. For this similarity measure to work, fingerprints
#'   are expected to be derived by running *add_fingerprint()*. See also
#'   [matchms FingerprintSimilarity](https://matchms.readthedocs.io/en/latest/api/matchms.similarity.FingerprintSimilarity.html) for more information.
#'
#' @note
#'
#' Parameters and algorithms are named as originally defined in the *matchms*
#' library (i.e. all parameters in *snake_case* while *CamelCase* is used
#' for the algorithms.
#'
#' @param x A [Spectra::Spectra()] object.
#'
#' @param y A [Spectra::Spectra()] object to compare against. If missing,
#'   spectra similarities are calculated between all spectra in `x`.
#'
#' @param param One of the parameter classes listed above (such as
#'   `CosineGreedy`) defining the similarity scoring function in Python
#'   and its parameters.
#'
#' @param tolerance `numeric(1)`: tolerated differences in the peaks' m/z. Peaks
#'   with m/z differences `<= tolerance` are considered matching.
#'
#' @param mz_power `numeric(1)`: the power to raise m/z to in the cosine
#'   function. The default is 0, in which case the peak intensity products will
#'   not depend on the m/z ratios.
#'
#' @param ignore_peaks_above_precursor For `NeutralLossesCosine()`:
#'   **deprecated** `logical(1)`: if `TRUE` (the default), peaks with m/z
#'   values larger than the precursor m/z are ignored. This parameter is
#'   replaced with `remove_precursor`. The value of parameter
#'   `ignore_peaks_above_precursor` is passed to the `remove_precursor`
#'   parameter.
#'
#' @param intensity_power `numeric(1)`: the power to raise intensity to in the
#'   cosine function. The default is 1.
#'
#' @param noise_cutoff `numeric(1)` with the minimum relative intensity for a
#'   peak to be considered. Default is `noise_cutoff = 0.01`.
#'
#' @param remove_precursor `logical(1)` whether to remove
#'   peaks with m/z values larger than the precursor m/z (plus
#'   `offset_to_precursor`). Default is `remove_precursor = TRUE`.
#'
#' @param offset_to_precursor `numeric(1)` defining the
#'   offset to add to the precursor m/z when removing peaks (see parameter
#'   `remove_precursor`). Defaults to `offset_to_precursor = -1.6`.
#'
#' @param ... ignored.
#'
#' @return `compareSpectriPy()` Returns a `numeric` matrix with the scores,
#'   with the number of rows equal to `length(x)` and the number of columns
#'   equal to `length(y)`.
#'
#' @author Carolin Huber, Michael Witting, Johannes Rainer, Helge Hecht,
#'   Marilyn De Graeve
#'
#' @seealso [Spectra::compareSpectra()] in the *Spectra* package for pure R
#'   implementations of spectra similarity calculations.
#'
#' @export
#'
#' @examples
#'
#' library(Spectra)
#' ## Create some example Spectra.
#' DF <- DataFrame(
#'     msLevel = c(2L, 2L, 2L),
#'     name = c("Caffeine", "Caffeine", "1-Methylhistidine"),
#'     precursorMz = c(195.0877, 195.0877, 170.0924)
#' )
#' DF$intensity <- list(
#'     c(340.0, 416, 2580, 412),
#'     c(388.0, 3270, 85, 54, 10111),
#'     c(3.407, 47.494, 3.094, 100.0, 13.240)
#' )
#' DF$mz <- list(
#'     c(135.0432, 138.0632, 163.0375, 195.0880),
#'     c(110.0710, 138.0655, 138.1057, 138.1742, 195.0864),
#'     c(109.2, 124.2, 124.5, 170.16, 170.52)
#' )
#' sps <- Spectra(DF)
#'
#' ## Calculate pairwise similarity beween all spectra within sps with
#' ## matchms' CosineGreedy algorithm
#' ## Note: the first compareSpectriPy will take longer because the Python
#' ## environment needs to be set up.
#' res <- compareSpectriPy(sps, param = CosineGreedy())
#' res
#'
#' ## Next we calculate similarities for all spectra against the first one
#' res <- compareSpectriPy(sps, sps[1], param = CosineGreedy())
#'
#' ## Calculate pairwise similarity of all spectra in sps with matchms'
#' ## ModifiedCosineHungarian algorithm
#' res <- compareSpectriPy(sps, param = ModifiedCosineHungarian())
#' res
#'
#' ## Note that the ModifiedCosineHungarian method requires the precursor m/z
#' ## to be known for all input spectra. Thus, it is advisable to remove spectra
#' ## without precursor m/z before using this algorithm.
#' sps <- sps[!is.na(precursorMz(sps))]
#' compareSpectriPy(sps, param = ModifiedCosineHungarian())
NULL

setGeneric("compareSpectriPy", function(x, y, param, ...) {
    standardGeneric("compareSpectriPy")
})

setClass(
    "CosineGreedy",
    slots = c(
        tolerance = "numeric", mzPower = "numeric", intensityPower = "numeric",
        noiseCutoff = "numeric", removePrecursor = "logical",
        offsetToPrecursor = "numeric"
    ),
    prototype = prototype(tolerance = 0.1, mzPower = 0.0, intensityPower = 1.0,
                          noiseCutoff = 0.01, removePrecursor = TRUE,
                          offsetToPrecursor = -1.6),
    validity = function(object) {
        msg <- NULL
        if (length(object@tolerance) != 1 || object@tolerance < 0)
            msg <- c("'tolerance' has to be a positive number of length 1")
        if (length(object@mzPower) != 1)
            msg <- c(msg, "'mz_power' has to be a number of length 1")
        if (length(object@intensityPower) != 1)
            msg <- c(msg, "'intensity_power' has to be a number of length 1")
        if (length(object@noiseCutoff) != 1)
            msg <- c(msg, "'noise_cutoff' has to be a number of length 1")
        if (length(object@removePrecursor) != 1)
            msg <- c(msg, "'remove_precursor' has to be a number of length 1")
        if (length(object@offsetToPrecursor) != 1)
            msg <- c(msg,"'offset_to_precursor' has to be a number of length 1")
        msg
    }
)
setClass(
    "CosineHungarian",
    contains = "CosineGreedy")
setClass(
    "ModifiedCosine",
    contains = "CosineGreedy")
setClass(
    "ModifiedCosineHungarian",
    contains = "CosineGreedy")
setClass(
    "ModifiedCosineGreedy",
    contains = "CosineGreedy")
setClass(
    "NeutralLossesCosine",
    contains = "CosineGreedy",
    slots = c(ignorePeaksAbovePrecursor = "logical"),
    prototype = prototype(ignorePeaksAbovePrecursor = TRUE),
    validity = function(object) {
        msg <- NULL
        if (length(object@ignorePeaksAbovePrecursor) != 1) {
            msg <- paste0("'ignorePeaksAbovePrecursor' has to be a ",
                          "positive number of length 1")
        }
        msg
    }
)
setClass(
    "FingerprintSimilarity",
    contains = "CosineGreedy",
    slots = c(similarityMeasure = "character"),
    prototype = prototype(similarityMeasure = "jaccard"))

#' @rdname compareSpectriPy
#'
#' @importFrom methods new
#'
#' @export
CosineGreedy <- function(tolerance = 0.1, mz_power = 0.0,
                         intensity_power = 1.0, noise_cutoff = 0.01,
                         remove_precursor = TRUE, offset_to_precursor = -1.6) {
    new("CosineGreedy",
        tolerance = as.numeric(tolerance),
        mzPower = as.numeric(mz_power),
        intensityPower = as.numeric(intensity_power),
        noiseCutoff = as.numeric(noise_cutoff),
        removePrecursor = remove_precursor,
        offsetToPrecursor = offset_to_precursor
        )
}

#' @rdname compareSpectriPy
#'
#' @export
CosineHungarian <- function(tolerance = 0.1, mz_power = 0.0,
                            intensity_power = 1.0, noise_cutoff = 0.01,
                            remove_precursor = TRUE,
                            offset_to_precursor = -1.6) {
    new("CosineHungarian",
        tolerance = as.numeric(tolerance),
        mzPower = as.numeric(mz_power),
        intensityPower = as.numeric(intensity_power),
        noiseCutoff = as.numeric(noise_cutoff),
        removePrecursor = remove_precursor,
        offsetToPrecursor = offset_to_precursor
    )
}

#' @rdname compareSpectriPy
#'
#' @export
ModifiedCosine <- function(tolerance = 0.1, mz_power = 0.0,
                           intensity_power = 1.0, ...) {
    message("'ModifiedCosine' is deprecated! Using 'ModifiedCosineHungarian'")
    ModifiedCosineHungarian(tolerance, mz_power, intensity_power, ...)
}

#' @rdname compareSpectriPy
#'
#' @export
ModifiedCosineHungarian <- function(tolerance = 0.1, mz_power = 0.0,
                                    intensity_power = 1.0, noise_cutoff = 0.01,
                                    remove_precursor = TRUE,
                                    offset_to_precursor = -1.6) {
    new("ModifiedCosineHungarian",
        tolerance = as.numeric(tolerance),
        mzPower = as.numeric(mz_power),
        intensityPower = as.numeric(intensity_power),
        noiseCutoff = as.numeric(noise_cutoff),
        removePrecursor = remove_precursor,
        offsetToPrecursor = offset_to_precursor
    )
}

#' @rdname compareSpectriPy
#'
#' @export
ModifiedCosineGreedy <- function(tolerance = 0.1, mz_power = 0.0,
                                 intensity_power = 1.0, noise_cutoff = 0.01,
                                 remove_precursor = TRUE,
                                 offset_to_precursor = -1.6) {
    new("ModifiedCosineGreedy",
        tolerance = as.numeric(tolerance),
        mzPower = as.numeric(mz_power),
        intensityPower = as.numeric(intensity_power),
        noiseCutoff = as.numeric(noise_cutoff),
        removePrecursor = remove_precursor,
        offsetToPrecursor = offset_to_precursor
        )
}

#' @rdname compareSpectriPy
#'
#' @export
NeutralLossesCosine <- function(tolerance = 0.1, mz_power = 0.0,
                                intensity_power = 1.0, noise_cutoff = 0.01,
                                ignore_peaks_above_precursor = TRUE,
                                remove_precursor = ignore_peaks_above_precursor,
                                offset_to_precursor = -1.6) {
    new("NeutralLossesCosine",
        tolerance = as.numeric(tolerance),
        mzPower = as.numeric(mz_power),
        intensityPower = as.numeric(intensity_power),
        noiseCutoff = as.numeric(noise_cutoff),
        removePrecursor = remove_precursor,
        offsetToPrecursor = offset_to_precursor,
        ignorePeaksAbovePrecursor = remove_precursor)
}

## #' @rdname compareSpectriPy
## #'
## #' @export
## FingerprintSimilarity <- function(similarity_measure = "jaccard") {
##     new("FingerprintSimilarity",
##         similarityMeasure = similarity_measure
##         )
## }

#' @rdname compareSpectriPy
#'
#' @exportMethod compareSpectriPy
setMethod(
    "compareSpectriPy",
    signature = c(x = "Spectra", y = "Spectra", param = "CosineGreedy"),
    function(x, y, param, ...) {
        .compare_spectra_python(x, y, param)
    }
)

#' @rdname compareSpectriPy
setMethod(
    "compareSpectriPy",
    signature = c(x = "Spectra", y = "missing", param = "CosineGreedy"),
    function(x, y, param, ...) {
        .compare_spectra_python(x, y = NULL, param)
    }
)

#' Method to construct a python function name for a param object.
#'
#' @noRd
setGeneric("py_fun", function(object, ...) {
    standardGeneric("py_fun")
})
setMethod("py_fun", "CosineGreedy", function(object) {
    matchms_similarity$CosineGreedy(object@tolerance, object@mzPower,
                                    object@intensityPower, object@noiseCutoff,
                                    object@removePrecursor,
                                    object@offsetToPrecursor)
})
setMethod("py_fun", "CosineHungarian", function(object) {
    matchms_similarity$CosineHungarian(object@tolerance, object@mzPower,
                                       object@intensityPower,
                                       object@noiseCutoff,
                                       object@removePrecursor,
                                       object@offsetToPrecursor)
})
setMethod("py_fun", "ModifiedCosine", function(object) {
    message("'ModifiedCosine' is deprecated; using 'ModifiedCosineHungarian'")
    matchms_similarity$ModifiedCosineHungarian(object@tolerance, object@mzPower,
                                               object@intensityPower)
})
setMethod("py_fun", "ModifiedCosineHungarian", function(object) {
    matchms_similarity$ModifiedCosineHungarian(object@tolerance, object@mzPower,
                                               object@intensityPower,
                                               object@noiseCutoff,
                                               object@removePrecursor,
                                               object@offsetToPrecursor)
})
setMethod("py_fun", "ModifiedCosineGreedy", function(object) {
    matchms_similarity$ModifiedCosineGreedy(object@tolerance, object@mzPower,
                                            object@intensityPower,
                                            object@noiseCutoff,
                                            object@removePrecursor,
                                            object@offsetToPrecursor)
})
setMethod("py_fun", "NeutralLossesCosine", function(object) {
    matchms_similarity$NeutralLossesCosine(object@tolerance, object@mzPower,
                                           object@intensityPower,
                                           object@noiseCutoff,
                                           object@removePrecursor,
                                           object@offsetToPrecursor)
})

.fun_name <- function(x) {
    class(x)[1L]
}

#' Internal function to calculate similarities with Python's matchms. `Spectra`
#' will be converted to Python.
#'
#' @param x `Spectra`
#'
#' @param y `Spectra`
#'
#' @param param Parameter object.
#'
#' @param value `character(1)` defining which value should be returned from the
#'     Python call.
#'
#' @return a `numeric` `matrix` nrow being length of `x`, nrow length `y`.
#'
#' @noRd
#'
#' @author Carolin Huber, Johannes Rainer, Wout Bittremieux
#'
#' @importFrom reticulate r_to_py py_to_r
.compare_spectra_python <- function(x, y = NULL, param,
                                    mapping = spectraVariableMapping()) {
    ## Handle empty input.
    if (!length(x) || (!length(y) & !is.null(y))) {
        return(matrix(NA_real_, ncol = length(y), nrow = length(x)))
    }

    ## Convert R spectra to Python.
    py_x <- rspec_to_pyspec(x, mapping = mapping)
    py_y <- if (!is.null(y)) rspec_to_pyspec(y) else py_x
    is_symmetric <- is.null(y)

    ## Compute the similarity scores with matchms.
    scores <- matchms$calculate_scores(
        py_x, py_y, py_fun(param))
    ## Collect results
    py_to_r(scores$to_array("score"))
}
