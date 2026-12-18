#' @include conversion.R

#' @title A MS data backend for MS data stored in Python
#'
#' @description
#'
#' The `MsBackendPy` allows to access MS data stored as `matchms.Spectrum`
#' or `spectrum_utils.spectrum.MsmsSpectrum` objects from the
#' [*matchms*](https://github.com/matchms/matchms) respectively
#' [*spectrum_utils*](https://github.com/bittremieux-lab/spectrum_utils) Python
#' library directly from R. The MS data (peaks data or spectra variables) are
#' translated on-the-fly when accessed. Thus, the `MsBackendPy` allows a
#' seamless integration of Python MS data structures into [Spectra::Spectra()]
#' based analysis workflows.
#'
#' The `MsBackendPy` object supports replacing values for peaks variables
#' (*m/z* and intensity) and adding/replacing or removing spectra variables.
#' The changes are immediately translated and written back to the Python
#' variable.
#'
#' See the descripion of the `backendInitialize()` method below for creation
#' and initialization of objects from this class. Also, the `setBackend()`
#' method for [Spectra::Spectra()] objects internally uses
#' `backendInitialize()`, thus the same parameters can (and have) to be passed
#' if the backend of a `Spectra` object is changed to `MsBackendPy` using
#' the `setBackend()` method. Special care should also be given to parameter
#' `spectraVariableMapping`, that defines which spectra variables should be
#' considered/translated and how their names should or have to be converted
#' between R and Python. See the description for `backendInitialize()` and the
#' package vignette for details and examples.
#'
#' @section Python metadata names *vs* spectra variables:
#'
#' The *matchms* library in Python supports arbitrary metadata assigned to
#' a spectrum, similar to *Spectra*'s spectra variables concept. However,
#' *matchms* and *Spectra* use different names for the same metadata/variables.
#' To support this, *MsBackendPy* implements `spectraVariableMapping` which
#' allows to link spectra variable names to *matchms* metadata names. This
#' mapping can be provided with the `spectraVariableMapping` parameter to the
#' `backendInitialize()` function. Note that *matchms* only supports metadata
#' names in lower case or *snake_case*. Spectra variables are thus
#' automatically renamed and mapped to the lower case variants if needed. Also,
#' be aware that *matchms* automatically **renames** certain metadata fields:
#' a metadata `"NAME"` will be automatically renamed to `"compound_name"`.
#' See also [setSpectraVariableMapping()] for more information.
#'
#' @details
#'
#' The `MsBackendPy` keeps only a reference to the MS data in Python (i.e. the
#' name of the variable in Python) as well as an index pointing to the
#' individual spectra in Python but no other data. Any data requested from
#' the `MsBackendPy` is accessed and translated on-the-fly from the Python
#' variable. The `MsBackendPy` is thus an interface to the Python MS data
#' structure, but not a data container. All changes to the MS data in the
#' Python variable (performed e.g. in Python) immediately affect any
#' `MsBackendPy` instances pointing to this variable.
#'
#' All **Subset** operations on a `MsBackendPy` with e.g. `[` are *delayed*
#' meaning that the data in Python is not immediately changed, but that
#' only the index to the individual spectrum objects in Python (which is stored
#' within the backend) is updated. Importantly, however, any replacement
#' operation such as `$<-` or `rtime<-` will realize the subset also in Python
#' (i.e., subset and change the order of the data in Python according to the
#' index in R). Be aware that this might cause data corruption if two
#' `MsBackendPy` instances use to the same data in Python (i.e., refer to the
#' same Python variable). See [pyspec_copy_on_replace()] for a strategy to
#' avoid such data corruption.
#'
#' Special care must be taken if the MS data structure in Python is subset or
#' its order is changed (e.g. by another process). In that case it might be
#' needed to re-index the backend using the `reindex()` function:
#' `object <- reindex(object)`. This will update (replace) the index to the
#' individual spectra in Python which is stored within the backend.
#'
#' @note
#'
#' As mentioned in the *details* section the MS data is completely stored in
#' Python and the backend only references to this data through the name of
#' the variable in Python. Thus, each time MS data is requested from the
#' backend, it is retrieved in its **current** state.
#' If for example data was transformed or metadata added or removed in the
#' Python object, it immediately affects the `Spectra` object in R.
#'
#' Missing values in R (i.e., `NA` values) are represented in Python by `None`.
#' Hence, a `Spectra` object with missing values for the precursor m/z will
#' result in warnings when converting to *matchms* `Spectrum` objects. For the
#' conversion from Python to R, `None` values for `Spectrum` metadata fields
#' are converted to `NA` values for the respective spectra variable in R.
#'
#' @section `MsBackendPy` methods:
#'
#' The `MsBackendPy` supports all methods defined by the [Spectra::MsBackend()]
#' interface for access to MS data. Details on the invidual functions can also
#' be found in the main documentation in the *Spectra* package (i.e. for
#' [Spectra::MsBackend()]). Here we provide information for functions with
#' specific properties of the backend.
#'
#' - `backendInitialize()`: this method can be used to either initialize the
#'   backend with data from a referenced and **existing ** MS data structure
#'   in Python, or, through parameter `data`, first convert and store the
#'   provided data to a Python MS data structure and then initialize the
#'   backend pointing to this referenced variable (Python attribute). In both
#'   cases, the name of the Python attribute needs to be provided with the
#'   parameter `pythonVariableName`.
#'   The mapping between the spectra variable names in R and the related
#'   Python metadata variables can be specified with the
#'   `spectraVariableMapping` parameter. It has to be a named `character` with
#'   names being the spectra variables and the values the respective name for
#'   the metadata in the Python MS data structure. It defaults to
#'   [defaultSpectraVariableMapping()] which returns the mapping of some
#'   core spectra variables for the *matchms* Python library. Be aware that
#'   only those spectra variables specified with this parameter are mapped and
#'   translated between R and Python. For `backendInitialize()` with parameter
#'   `data` provided, only the variables defined by `spectraVariableMapping`,
#'   and available in `data`, are converted and stored in Python. Also note
#'   that, for efficiency reasons, core spectra variables (those listed by
#'   [Spectra::coreSpectraVariables()]) defined with `spectraVariableMapping`
#'   but that have only missing values, are ignored.
#'   Parameter `pythonLibrary` must be used to specify the Python library
#'   representing the MS data in Python. It can be either
#'   `pythonLibrary = "matchms"` (the default) or
#'   `pythonLibrary = "spectrum_utils"`. The function returns an initialized
#'   instance of `MsBackendPy`. See examples below for different settings
#'   and conversion of spectra variables.
#'
#' - `setBackend()`: change the backend from a `Spectra` object to
#'   `MsBackendPy`. The function internally uses `backendInitialize()` (see
#'   above) to convert and store the relevant data to Python. By default, with
#'   `applyProcessing = TRUE`, all data manipulation operations are applied to
#'   the data before storing them to Python. Note that only spectra variables
#'   defined by parameter `spectraVariableMapping` are transferred to Python.
#'
#' - `intensity()`, `intensity()<-`: get or replace the intensity values.
#'   `intensity()` returns a `NumericList` of length equal to the number of
#'   spectra with each element being the intensity values of the individual
#'   mass peaks per spectrum. `intensity()<-` takes the same list-like
#'   structure as input parameter. Both the number of spectra and the number of
#'   peaks must match the length of the spectra and the number of existing mass
#'   peaks. To change the number of peaks use the `peaksData()<-` method
#'   instead that replaces the *m/z* **and** intensity values at the same time.
#'
#' - `mz()`, `mz()<-`: get or replace the *m/z* values. `mz()` returns a
#'   `NumericList` of length equal to the number of spectra with each element
#'   being the *m/z* values of the individual mass peaks per spectrum.
#'   `mz()<-` takes the same list-like structure as input parameter. Both the
#'   number of spectra and the number of peaks must match the length of the
#'   spectra and the number of existing mass peaks. To change the number of
#'   peaks use the `peaksData()<-` method instead that replaces the *m/z*
#'   **and** intensity values at the same time.
#'
#' - `peaksData()`: extracts the peaks data matrices from the backend. Python
#'   code is applied to the data structure in Python to
#'   extract the *m/z* and intensity values as a list of (numpy) arrays. These
#'   are then translated into an R `list` of two-column `numeric` matrices.
#'   Because Python does not allow to name columns of an array, an additional
#'   loop in R is required to set the column names to `"mz"` and `"intensity"`.
#'
#' - `peaksData()<-`: replaces the full peaks data (i.e., *m/z* and intensity
#'   values) for all spectra. Parameter `value` has to be a `list`-like
#'   structure with each element being a `numeric` matrix with one column
#'   (named `"mz"`) containing the spectrum's *m/z* and one column (named
#'   `"intensity"`) with the intensity values.
#'
#' - `spectraData()`: extracts the spectra data from the backend. Which spectra
#'   variables are translated and retrieved from the Python objects depends on
#'   the backend's `spectraVariableMapping()`. All metadata names defined are
#'   retrieved and added to the returned `DataFrame` (with eventually missing
#'   *core* spectra variables filled with `NA`).
#'
#' - `spectraData()<-`: replaces the **full** spectra (+ peaks) data of the
#'   backend with the values provided with the submitted `DataFrame`. The
#'   number of rows of this `DataFrame` has to match the number of spectra of
#'   `object` (i.e., being equal to `length(object)`) and the `DataFrame` must
#'   also contain the spectras' *m/z* and intensity values (in columns named
#'   `"mz"` and `"intensity"`).
#'
#' - `spectraNames()`, `spectraNames()<-`: extracts, respectively, adds
#'   (replaces) names for the individual spectra. These are stored as spectra
#'   variable/metadata field `"spectrum_name"` in the Python representation.
#'   This is only supported if the Python *matchms* library is used, the
#'   *spectrum_utils* library does not support arbitrary spectra names.
#'
#' - `spectraVariables()`: retrieves available spectra variables, which include
#'   the names of all metadata attributes in the `matchms.Spectrum` objects
#'   and the *core* spectra variables [Spectra::coreSpectraVariables()].
#'
#' - `spectraVariableMapping()`: get the currently defined mapping for
#'   `spectraVariables()` of the backend.
#'
#' - `spectraVariableMapping<-`: replaces the `spectraVariableMapping` of the
#'   backend (see [setSpectraVariableMapping()] for details and description
#'   of the expected format).
#'
#' - `$`, `$<-`: extract or add/replace values for a spectra variable from/in
#'   the backend. If the *spectrum_utils* Python library is used, only a
#'   restricted set of spectra variables are supported, i.e., `precursorMz`,
#'   `precursorCharge`, `rtime` and `scanIndex`.
#'
#' @section Additional helper and utility functions:
#'
#' - `reindex()`: update the internal *index* to match `1:length(object)`.
#'   This function is useful if the original data referenced by the backend was
#'   subset or re-ordered by a different process (or a function in Python).
#'
#' @param applyProcessing For `setBackend()`: `logical(1)` whether any cached
#'     data manipulation operations should be applied to the (peaks) data
#'     before transferring the data to Python. Defaults to
#'     `applyProcessing = TRUE`.
#'
#' @param backend For `setBackend()`: `MsBackendPy` instance.
#'
#' @param columns For `spectraData()`: `character` with the names of
#'     columns (spectra variables) to retrieve. Defaults to
#'     `spectraVariables(object)`. For `peaksData()`: `character` with the
#'     names of the peaks variables to retrieve.
#'
#' @param data For `backendInitialize()`: `DataFrame` with the full MS data
#'     (peaks data and spectra data) such as extracted with the
#'     [Spectra::spectraData()] method on another `MsBackend` instance.
#'     Importantly, the `DataFrame` must have columns `"mz"` and
#'     `"intensity"` with the full MS data.
#'
#' @param drop For `spectraData()` and `peaksData()`: `logical(1)` whether,
#'     when a single column is requested, the data should be returned as a
#'     `vector` instead of a `data.frame` or `matrix`.
#'
#' @param name For `$`: `character(1)` with the name of the variable to
#'     retrieve.
#'
#' @param object A `MsBackendPy` object.
#'
#' @param pythonLibrary For `backendInitialize()` and `setBackend()`:
#'     `character(1)` specifying the Python library used to represent the MS
#'     data in Python. Can be either `pythonLibrary = "matchms"` (the default)
#'     or `pythonLibrary = "spectrum_utils"`.
#'
#' @param pythonVariableName For `backendInitialize()` and `setBackend()`:
#'     `character(1)` with the name of the variable/Python attribute that
#'     contains the list of `matchms.Spectrum` objects with the MS data.
#'
#' @param spectraVariableMapping For `backendInitialize()` and `setBackend()`:
#'     named `character` with the mapping between spectra variable names and
#'     (`matchms.Spectrum`) metadata names. See
#'     [defaultSpectraVariableMapping()], and the description of the
#'     `backendInitialize()` function for `MsBackendPy` for more information
#'     and details. Note that for `setBackend()` only spectra variables
#'     defined by this parameter are transferred to Python.
#'
#' @param value Replacement value(s).
#'
#' @param x A `MsBackendPy` object
#'
#' @param ... Additional parameters.
#'
#' @author Johannes Rainer and the EuBIC hackathon team
#'
#' @name MsBackendPy
#'
#' @seealso [pyspec_copy_on_replace()] to ensure MS data in Python gets copied
#'     on any data replacement operation.
#'
#' @return
#'
#' See description of individual functions for their return values.
#'
#' @examples
#'
#' ## Loading an example MGF file provided by the SpectriPy package.
#' ## As an alternative, the data could also be imported directly in Python
#' ## using:
#' ## import matchms
#' ## from matchms.importing import load_from_mgf
#' ## s_p = list(load_from_mgf(r.fl))
#' library(Spectra)
#' library(SpectriPy)
#' library(MsBackendMgf)
#'
#' fl <- system.file("extdata", "mgf", "test.mgf", package = "SpectriPy")
#' s <- Spectra(fl, source = MsBackendMgf())
#' s
#'
#' ## Translating the MS data to Python and assigning it to a variable
#' ## named "s_p" in the (*reticulate*'s) `py` Python environment. Assigning
#' ## the variable to the Python environment has performance advantages, as
#' ## any Python code applied to the MS data does not require any data
#' ## conversions.
#' py_set_attr(py, "s_p", rspec_to_pyspec(s))
#'
#' ## Create a `MsBackendPy` representing an interface to the data in the
#' ## "s_p" variable in Python:
#' be <- backendInitialize(MsBackendPy(), "s_p")
#' be
#'
#' ## Alternatively, by passing the full MS data with parameter `data`, the
#' ## data is first converted to Python and the backend is initialized with
#' ## that data. The `setBackend()` call from above internally uses this
#' ## code to convert the data.
#' be <- backendInitialize(MsBackendPy(), "s_p3",
#'     data = spectraData(s, c(spectraVariables(s), "mz", "intensity")))
#'
#' ## Create a Spectra object which this backend:
#' s_2 <- Spectra(be)
#' s_2
#'
#' ## An easier way to change the data representation of a `Spectra` object
#' ## from R to Python is to use the `Spectra`'s `setBackend()` method
#' ## selecting a `MsBackendPy` as the target backend representation:
#' s_2 <- setBackend(s, MsBackendPy(), pythonVariableName = "s_p2")
#' s_2
#'
#' ## This moved the data from R to Python, storing it in a Python variable
#' ## with the name `s_p2`. The resulting `s_2` is thus a `Spectra` object
#' ## with all MS data however stored in Python.
#'
#' ## Note that by default only spectra variables that are part of
#' ## `defaultSpectraVariableMapping()` are converted to Python
#' defaultSpectraVariableMapping()
#'
#' ## Thus, for example the precursor m/z is available in `s_2`, but other
#' ## spectra variables from `s`, such as `"SMILES"` are not:
#' precursorMz(s)
#' precursorMz(s_2)
#'
#' s$SMILES |> head()
#' ## s_2$SMILES would throw an error.
#'
#' ## To also translate this spectra variable, it needs to be included and
#' ## specified with the `spectraVariableMapping` parameter. The easiest
#' ## approach is to use the `spectraVariableMapping()` function adding in
#' ## addition to the default mapping for the Python library (`"matchms"`)
#' ## also the mapping of additional spectra variables that should be converted:
#' s_2 <- setBackend(s, MsBackendPy(), pythonVariableName = "s_p2",
#'     spectraVariableMapping = spectraVariableMapping("matchms", c(SMILES = "smiles")))
#' s_2$SMILES |> head()
#'
#' ## Available spectra variables: these include, next to the *core* spectra
#' ## variables, also the names of all metadata stored in the `matchms.Spectrum`
#' ## objects.
#' spectraVariables(s_2)
#'
#' ## Get the full peaks data:
#' peaksData(s_2)
#'
#' ## Get the peaks from the first spectrum
#' peaksData(s_2)[[1L]]
#'
#' ## Get the full spectra data:
#' spectraData(s_2)
#'
#' ## Get the m/z values
#' mz(s_2)
#'
#' ## Plot the first spectrum
#' plotSpectra(s_2[1L])
#'
#'
#' ########
#' ## Using the spectrum_utils Python library
#'
#' ## Below we convert the data to a list of `MsmsSpectrum` object from the
#' ## spectrum_utils library.
#' py_set_attr(py, "su_p", rspec_to_pyspec(s,
#'     spectraVariableMapping("spectrum_utils"), "spectrum_utils"))
#'
#' ## Create a MsBackendPy representing this data. Importantly, we need to
#' ## specify the Python library using the `pythonLibrary` parameter and
#' ## ideally also set the `spectraVariableMapping` to the one specific for
#' ## that library.
#' be <- backendInitialize(MsBackendPy(), "su_p",
#'     spectraVariableMapping = spectraVariableMapping("spectrum_utils"),
#'     pythonLibrary = "spectrum_utils")
#' be
#'
#' ## Get the peaks data for the first 3 spectra
#' peaksData(be[1:3])
#'
#' ## Get the full spectraData
#' spectraData(be)
#'
#' ## Extract the precursor m/z
#' be$precursorMz
NULL

#' @noRd
#'
#' @slot py_var `character(1)` with the **name** of the variable. The variable
#'     could be defined in R or in Python.
#'
#' @slot py_lib `character(1)` defining the Python library representing the
#'     data. Currently not used/defaults to `matchms`.
#'
#' @slot is_in_py `logical(1)` whether the variable is in Python (py$) or in
#'     the R environment.
#'
#' @slot i `integer` with the integer/index of the spectra from the backend
#'     we should represent. This allows to subset using `[` **without**
#'     changing the original data.
setClass("MsBackendPy",
         contains = "MsBackend",
         slots = c(py_var = "character",
                   py_lib = "character",
                   is_in_py = "logical",
                   i = "integer",
                   spectraVariableMapping = "character"),
         prototype = prototype(
             py_var = character(),
             py_lib = "matchms",
             is_in_py = TRUE,
             i = integer(),
             spectraVariableMapping = defaultSpectraVariableMapping(),
             version = "0.1"))

#' @export
MsBackendPy <- function() {
    new("MsBackendPy")
}

#' @importMethodsFrom ProtGenerics backendInitialize
#'
#' @rdname MsBackendPy
setMethod("backendInitialize", "MsBackendPy",
          function(object, pythonVariableName = character(),
                   spectraVariableMapping = defaultSpectraVariableMapping(),
                   pythonLibrary = c("matchms", "spectrum_utils"),
                   ..., data) {
              pythonLibrary <- match.arg(pythonLibrary)
              .check_spectra_variable_mapping(spectraVariableMapping)
              object@spectraVariableMapping <- spectraVariableMapping
              if (!length(pythonVariableName))
                  stop("'pythonVariableName' has to be provided", call. = FALSE)
              if (!is.character(pythonVariableName))
                  stop("'pythonVariableName' is expected to be the name ",
                       "of the variable with the data.", call. = FALSE)
              if (missing(data)) {
                  ## 1) Check if the variable exists - and whether it's in py or
                  ##    in R. Set the `is_in_py` variable depending on that.
                  if (.exists_py_var(pythonVariableName))
                      object@is_in_py <- TRUE
                  else
                      object@is_in_py <- FALSE
                  .check_py_var_exists(pythonVariableName, object@is_in_py)
                  object@py_var <- pythonVariableName
                  ## 2) Check if the variable is of the correct data type.
                  .check_py_var(pythonVariableName, object@is_in_py)
                  object@py_var <- pythonVariableName
                  object <- reindex(object)
                  object@py_lib <- pythonLibrary
                  object
              } else {
                  if (!is(data, "DataFrame"))
                      stop("'data' is expected to be a 'DataFrame'",
                           call. = FALSE)
                  if (!all(c("mz", "intensity") %in% colnames(data)))
                      stop("Columns \"mz\" and \"intensity\" are required",
                           call. = FALSE)
                  ## drop NA core spectra variables!
                  data <- .drop_na_core_spectra_variables(data)
                  spectraVariableMapping <- spectraVariableMapping[
                      names(spectraVariableMapping) %in% colnames(data)]
                  snake_svm <- to_snake_case(spectraVariableMapping)
                  if (length(idx <- which(snake_svm != spectraVariableMapping)))
                      warning(
                          "Spectra variables ",
                          paste0("\"", spectraVariableMapping[idx], "\"",
                                 collapse = ", "),
                          " have been remapped to metadata fields ",
                          paste0("\"", snake_svm[idx], "\"", collapse = ", "))
                  py_set_attr(
                      py, pythonVariableName,
                      switch(pythonLibrary,
                             matchms = .rspec_to_matchms_pyspec(
                                 data, mapping = snake_svm),
                             spectrum_utils = .rspec_to_spectrum_utils_pyspec(
                                 data, mapping = spectraVariableMapping)))
                  backendInitialize(
                      object, pythonVariableName = pythonVariableName,
                      spectraVariableMapping = snake_svm,
                      pythonLibrary = pythonLibrary)
              }
          })

#' @importMethodsFrom methods show
setMethod("show", "MsBackendPy", function(object) {
    .check_i(object)
    l <- length(object)
    cat(class(object), "with", l, "spectra\n")
    cat("Data stored in the \"", object@py_var,"\" variable ",
        ifelse(object@is_in_py, "in Python", "in R"), "\n", sep = "")
})

#' @rdname MsBackendPy
setMethod("length", "MsBackendPy", function(x) {
    length(x@i)
})

#' @importMethodsFrom ProtGenerics spectraVariables
#'
#' @importFrom Spectra coreSpectraVariables
#'
#' @rdname MsBackendPy
setMethod("spectraVariables", "MsBackendPy", function(object) {
    if (length(object)) {
        var <- .py_get_metadata_names(object)
        i <- match(var, object@spectraVariableMapping)
        if (length(i))
            var[!is.na(i)] <- names(object@spectraVariableMapping)[i[!is.na(i)]]
    } else var <- character()
    union(names(coreSpectraVariables()), var)
})

#' @importMethodsFrom ProtGenerics spectraData
#'
#' @importFrom Spectra fillCoreSpectraVariables coreSpectraVariables
#'
#' @importFrom IRanges NumericList
#'
#' @importFrom methods as
#'
#' @importFrom data.table rbindlist
#'
#' @rdname MsBackendPy
setMethod(
    "spectraData", "MsBackendPy",
    function(object, columns = spectraVariables(object), drop = FALSE) {
        if (!length(object))
            return(as(fillCoreSpectraVariables(
                data.frame()), "DataFrame")[, columns, drop = drop])
        mt <- .py_get_metadata_names(object)
        mt <- mt[names(mt) %in% columns]
        if (length(mt)) {
            SFUN <- switch(
                object@py_lib,
                matchms = .py_matchms_spectrum_spectra_data,
                spectrum_utils = .py_spectrum_utils_spectrum_spectra_data)
            ## Note: creating a pandas.DataFrame in Python is not faster
            d <- .get_py_var(object@py_var, object@is_in_py)
            if (!is.list(d)) d <- py_to_r(d)
            res <- as.data.frame(rbindlist(
                lapply(d[object@i], SFUN, mt), use.names = TRUE, fill = TRUE))
            ## Ensure correct data type for core variables.
            csv <- coreSpectraVariables()
            for (mtc in intersect(colnames(res), names(csv)))
                res[[mtc]] <- as(res[[mtc]], csv[mtc])
        } else
            res <- as.data.frame(matrix(ncol = 0, nrow = length(object)))
        n <- names(coreSpectraVariables())
        res <- fillCoreSpectraVariables(res, n[!n %in% c("mz", "intensity")])
        if (any(columns == "mz")) {
            res <- as(res, "DataFrame")
            res$mz <- NumericList(
                peaksData(object, "mz", TRUE), compress = FALSE)
        }
        if (any(columns == "intensity")) {
            res <- as(res, "DataFrame")
            res$intensity <- NumericList(
                peaksData(object, "intensity", TRUE), compress = FALSE)
        }
        if (any(columns == "dataStorage"))
            res$dataStorage <- object@py_var
        if (!all(columns %in% colnames(res)))
            stop("Column(s) ",
                 paste0("\"", columns[!columns %in% colnames(res)], "\"",
                        collapse = ", "), " not available.", call. = FALSE)
        if (drop && length(columns) == 1)
            res[, columns, drop = TRUE]
        else as(res[, columns, drop = FALSE], "DataFrame")
    })

#' @importMethodsFrom ProtGenerics spectraData<-
#'
#' @rdname MsBackendPy
#'
#' @export
setReplaceMethod("spectraData", "MsBackendPy", function(object, value) {
    if (nrow(value) != length(object))
        stop("The number of rows of the provided 'DataFrame' has to match ",
             "the number of spectra (=", length(object), ").")
    object <- .backend_copy_on_replace(object)
    svm <- object@spectraVariableMapping
    ## keep only variable mapping for which we have values in 'value'
    svm <- svm[names(svm) %in% colnames(value)]
    miss <- setdiff(colnames(value), c(names(svm), c("mz", "intensity")))
    svm <- c(svm, .py_variable_map(miss))
    backendInitialize(object, pythonVariableName = object@py_var,
                      pythonLibrary = object@py_lib,
                      spectraVariableMapping = svm,
                      data = value)
})

#' @importMethodsFrom ProtGenerics peaksData
#'
#' @importFrom reticulate iterate
#'
#' @rdname MsBackendPy
setMethod(
    "peaksData",
    "MsBackendPy",
    function(object, columns = c("mz", "intensity"), drop = FALSE) {
        if (length(object@py_var)) {
            res <- switch(
                object@py_lib,
                matchms = .py_matchms_peaks_data(
                    object@py_var, (object@i - 1L)),
                spectrum_utils = .py_spectrum_utils_peaks_data(
                    object@py_var, (object@i - 1L)))
            if (identical(as.vector(columns), c("mz", "intensity"))) {
                res <- lapply(res, function(z) {
                    colnames(z) <- c("mz", "intensity")
                    z
                })
            } else {
                res <- lapply(res, function(z) {
                    colnames(z) <- c("mz", "intensity")
                    z[, columns, drop = drop]
                })
            }
            res
        } else list()
    })

#' @importMethodsFrom ProtGenerics peaksData<-
#'
#' @rdname MsBackendPy
setReplaceMethod("peaksData", "MsBackendPy", function(object, value) {
    Spectra:::.check_peaks_data_value(value, length(object))
    object <- .backend_copy_on_replace(object)
    object <- .py_realize_subset(object)
    switch(object@py_lib,
           matchms = .py_matchms_replace(object@py_var, value, "peaks"),
           spectrum_utils = .py_spectrum_utils_replace(
               object@py_var, value, "peaks"))
    object
})

#' @importMethodsFrom ProtGenerics extractByIndex
setMethod("extractByIndex", c("MsBackendPy", "ANY"), function(object, i) {
    object@i <- object@i[i]
    .check_i(object)
    object
})

#' @rdname MsBackendPy
setMethod("$", "MsBackendPy", function(x, name) {
    spectraData(x, name, drop = TRUE)
})

#' @rdname MsBackendPy
#'
#' @importFrom snakecase to_snake_case
#'
#' @importMethodsFrom Spectra peaksVariables
setReplaceMethod("$", "MsBackendPy", function(x, name, value) {
    if (!length(x)) return(x)
    x <- .backend_copy_on_replace(x)
    x <- .py_realize_subset(x)
    if (x@py_lib == "matchms") {
        if (name %in% c("mz", "intensity")) {
            .check_mz_intensity(value, length(x), lengths(x))
            .py_matchms_replace(x@py_var, value, name)
            return(x)
        }
        if (length(value) == 1L) value <- rep(value, length(x))
        if (length(value) && length(value) != length(x))
            stop("'value' has to be of length 0, 1 or ", length(x))
        snake_name <- to_snake_case(name)
        names(snake_name) <- name
        if (length(value)) {
            .py_matchms_update_metadata(x@py_var, snake_name, value)
            if (!any(names(x@spectraVariableMapping) == name))
                x@spectraVariableMapping <-
                    c(x@spectraVariableMapping, snake_name)
        } else {
            .py_matchms_delete_metadata(x@py_var, snake_name)
            x@spectraVariableMapping <-
                x@spectraVariableMapping[names(x@spectraVariableMapping)!=name]
        }
    } else {
        if (name %in% c("mz", "intensity")) {
            .check_mz_intensity(value, length(x), lengths(x))
            .py_spectrum_utils_replace(x@py_var, value, name)
            return(x)
        }
        su_name <- spectraVariableMapping("spectrum_utils")[name]
        if (is.na(su_name))
            stop("no metadata '", name, "'  supported by spectrum_utils. ",
                 "Allowed are ",
                 paste0("\"", names(spectraVariableMapping("spectrum_utils")),
                        "\"", collapse = ", "))
        if (length(value) == 1L) value <- rep(value, length(x))
        if (length(value) != length(x))
            stop("'value' has to be of length 1 or ", length(x))
        if (!name %in% names(x@spectraVariableMapping))
            x@spectraVariableMapping <- c(x@spectraVariableMapping, su_name)
        .py_spectrum_utils_update_metadata(x@py_var, unname(su_name), value)
    }
    x
})

setMethod("lengths", "MsBackendPy", function(x, use.names = FALSE) {
    if (!length(x)) return(integer(0))
    .py_lengths(x@py_var)
})

#' @importMethodsFrom S4Vectors isEmpty
setMethod("isEmpty", "MsBackendPy", function(x) {
    lengths(x) == 0L
})

#' @importMethodsFrom ProtGenerics acquisitionNum
setMethod("acquisitionNum", "MsBackendPy", function(object) {
    spectraData(object, "acquisitionNum", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics centroided
setMethod("centroided", "MsBackendPy", function(object) {
    spectraData(object, "centroided", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics collisionEnergy
setMethod("collisionEnergy", "MsBackendPy", function(object) {
    spectraData(object, "collisionEnergy", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics dataOrigin
setMethod("dataOrigin", "MsBackendPy", function(object) {
    spectraData(object, "dataOrigin", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics intensity
setMethod("intensity", "MsBackendPy", function(object) {
    NumericList(peaksData(object, "intensity", drop = TRUE), compress = FALSE)
})

#' @importMethodsFrom ProtGenerics intensity<-
#'
#' @rdname MsBackendPy
setReplaceMethod("intensity", "MsBackendPy", function(object, value) {
    .check_mz_intensity(value, length(object), lengths(object))
    object <- .backend_copy_on_replace(object)
    object <- .py_realize_subset(object)
    switch(object@py_lib,
           matchms = .py_matchms_replace(
               object@py_var, value, "intensity"),
           spectrum_utils = .py_spectrum_utils_replace(
               object@py_var, value, "intensity"))
    object
})

#' @importMethodsFrom ProtGenerics isolationWindowLowerMz
setMethod("isolationWindowLowerMz", "MsBackendPy", function(object) {
    spectraData(object, "isolationWindowLowerMz", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics isolationWindowTargetMz
setMethod("isolationWindowTargetMz", "MsBackendPy", function(object) {
    spectraData(object, "isolationWindowTargetMz", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics isolationWindowUpperMz
setMethod("isolationWindowUpperMz", "MsBackendPy", function(object) {
    spectraData(object, "isolationWindowUpperMz", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics msLevel
setMethod("msLevel", "MsBackendPy", function(object) {
    spectraData(object, "msLevel", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics mz
setMethod("mz", "MsBackendPy", function(object) {
    NumericList(peaksData(object, "mz", drop = TRUE), compress = FALSE)
})

#' @importMethodsFrom ProtGenerics mz<-
#'
#' @rdname MsBackendPy
setReplaceMethod("mz", "MsBackendPy", function(object, value) {
    .check_mz_intensity(value, length(object), lengths(object))
    object <- .backend_copy_on_replace(object)
    object <- .py_realize_subset(object)
    switch(object@py_lib,
           matchms = .py_matchms_replace(
               object@py_var, value, "mz"),
           spectrum_utils = .py_spectrum_utils_replace(
               object@py_var, value, "mz"))
    object
})

#' @importMethodsFrom ProtGenerics polarity
setMethod("polarity", "MsBackendPy", function(object) {
    spectraData(object, "polarity", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics precScanNum
setMethod("precScanNum", "MsBackendPy", function(object) {
    spectraData(object, "precScanNum", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics precursorCharge
setMethod("precursorCharge", "MsBackendPy", function(object) {
    spectraData(object, "precursorCharge", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics precursorIntensity
setMethod("precursorIntensity", "MsBackendPy", function(object) {
    spectraData(object, "precursorIntensity", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics precursorMz
setMethod("precursorMz", "MsBackendPy", function(object) {
    spectraData(object, "precursorMz", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics rtime
setMethod("rtime", "MsBackendPy", function(object) {
    res <- spectraData(object, "rtime", drop = TRUE)
    l <- length(object)
    if (length(res) != l)
        rep(NA_real_, l)
    else res
})

#' @importMethodsFrom ProtGenerics scanIndex
setMethod("scanIndex", "MsBackendPy", function(object) {
    spectraData(object, "scanIndex", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics smoothed
setMethod("smoothed", "MsBackendPy", function(object) {
    spectraData(object, "smoothed", drop = TRUE)
})

#' @importMethodsFrom ProtGenerics spectraNames
setMethod("spectraNames", "MsBackendPy", function(object) {
    if (any(spectraVariables(object) == "spectrum_name"))
        object$spectrum_name
    else NULL
})

#' @importMethodsFrom ProtGenerics spectraNames<-
#'
#' @rdname MsBackendPy
#'
#' @export
setReplaceMethod("spectraNames", "MsBackendPy", function(object, value) {
    if (length(value) != length(object))
        stop("'value' has to be of length ", length(object))
    object$spectrum_name <- value
    object
})

#' @importMethodsFrom ProtGenerics tic
setMethod("tic", "MsBackendPy", function(object, initial = TRUE) {
    if (initial) {
        if (any(spectraVariables(object) == "totIonCurrent"))
            spectraData(object, "totIonCurrent")[, 1L]
        else rep(NA_real_, length(object))
    } else vapply(intensity(object), sum, numeric(1), na.rm = TRUE)
})

#' @importMethodsFrom Spectra spectraVariableMapping<-
#'
#' @rdname MsBackendPy
#'
#' @export
setReplaceMethod(
    "spectraVariableMapping", "MsBackendPy", function(object, value) {
        .check_spectra_variable_mapping(value)
        object@spectraVariableMapping <- value
        object
    })

#' @importMethodsFrom Spectra spectraVariableMapping
#'
#' @exportMethod spectraVariableMapping
#'
#' @rdname MsBackendPy
setMethod("spectraVariableMapping", "MsBackendPy", function(object, value) {
    object@spectraVariableMapping
})

#' @rdname MsBackendPy
#'
#' @export
reindex <- function(object) {
    object@i <- seq_len(.py_var_length(object))
    object
}

#' @rdname MsBackendPy
#'
#' @importMethodsFrom ProtGenerics setBackend
#'
#' @export
setMethod("setBackend", c("Spectra", "MsBackendPy"),
          function(object, backend, pythonVariableName = character(),
                   spectraVariableMapping = defaultSpectraVariableMapping(),
                   pythonLibrary = c("matchms", "spectrum_utils"),
                   applyProcessing = TRUE, ...) {
              backend_class <- class(object@backend)[1L]
              sv <- intersect(spectraVariables(object),
                              names(spectraVariableMapping))
              sv <- union(sv, peaksVariables(object))
              if (applyProcessing) {
                  object@backend <- backendInitialize(
                      backend, data = spectraData(object, columns = sv),
                      pythonVariableName = pythonVariableName,
                      spectraVariableMapping = spectraVariableMapping,
                      pythonLibrary = pythonLibrary)
                  object@processingQueue <- list()
                  object@processingQueueVariables <- character()
              } else
                  object@backend <- backendInitialize(
                      backend, data = spectraData(object@backend, columns = sv),
                      pythonVariableName = pythonVariableName,
                      spectraVariableMapping = spectraVariableMapping,
                      pythonLibrary = pythonLibrary)
              object@processing <- Spectra:::.logging(object@processing,
                                                      "Switch backend from ",
                                                      backend_class, " to ",
                                                      class(object@backend))
              object
          })

################################################################################
##        HELPER FUNCTIONS
################################################################################
.check_spectra_variable_mapping <- function(x) {
    if (length(x) && !length(names(x)))
        stop("'spectraVariableMapping' needs to be a named character vector")
    else TRUE
}

#' Helper to get the `py` variable from *reticulate*.
#'
#' @noRd
.get_py <- function() {
    tryCatch({
        get("py")
    }, error = function(e) {
        stop("Failed to get variable 'py'. Is the 'reticulate' package loaded?")
    })
}

#' @importFrom reticulate py_has_attr
.exists_py_var <- function(x) {
    py_has_attr(.get_py(), x)
}

#' Checks if the variable with the name `x` **exists** in Python (if
#' `is_in_py = TRUE`) or in R (if `is_in_py = FALSE`). It throws and error
#' if there is none.
#'
#' @noRd
.check_py_var_exists <- function(x, is_in_py = TRUE) {
    if ((is_in_py && !.exists_py_var(x)) |
        (!is_in_py && !length(get0(x))))
        stop("No variable of name \"", x, "\" found",
             " in the Python or R environment.")
    TRUE
}

.check_py_var <- function(x, is_in_py = TRUE) {
    var <- .get_py_var(x, is_in_py)
    if (!is(var, "python.builtin.list"))
        stop("Variable \"", x, "\" is supposed to be a Python list, ",
             "but it is a ", class(x)[1L])
        TRUE
}

#' Check that all indices are within the range of the data in Python.
#'
#' @param object `MsBackendPy` object.
#'
#' @return `TRUE` if all is OK - otherwise it throws an error
#'
#' @noRd
.check_i <- function(object) {
    l <- .py_var_length(object)
    if (l > 0 && max(object@i) > l)
        stop("Indices are out of bound. Use `reindex()` to update indices ",
             "of 'object' if \"", object@py_var, "\" was subset by ",
             "another process.", call. = FALSE)
    TRUE
}

#' Subset the Python list of spectrum objects using the index of the
#' MsBackendPy if needed (i.e., if the backend was in any way subset before).
#' This function replaces the original attribute/Python variable name with the
#' data subset.
#'
#' @param x `MsBackendPy` to subset
#'
#' @return the subset `MsBackendPy`
#'
#' @noRd
.py_realize_subset <- function(x) {
    if (length(x) && (.py_var_length(x) != length(x) ||
                      !identical(unname(x@i), seq_along(x)))) {
        py_set_attr(py, "_tmp_i_", as.list(x@i - 1L))
        py_run_string(paste0(
            x@py_var, " = list(map(lambda i: ", x@py_var, "[i], _tmp_i_))\n"),
            local = FALSE, convert = FALSE)
        x@i <- seq_along(x@i)
        on.exit(py_del_attr(py, "_tmp_i_"))
    }
    x
}

#' Helper function to choose Python names that match the core ones.
#'
#' @param x `character` with spectra variables.
#'
#' @return named `character` with names corresponding to the spectra variables
#'     and values the respective names in Python.
#'
#' @noRd
.py_variable_map <- function(x = character(), library = "matchms") {
    cm <- spectraVariableMapping(library)
    names(x) <- x
    idx <- match(x, names(cm))
    nna <- !is.na(idx)
    if (any(nna))
        x[nna] <- cm[idx[nna]]
    x
}

#' Helper function to get the variable with the Python data. Can be either
#' in R or in Python.
#'
#' @param x `character(1)` with the name of the variable.
#'
#' @param is_in_py `logical(1)` whether the variable is stored in the `py`
#'     module (`is_in_py = TRUE`, the default) or in the R environment
#'     (`is_in_py = FALSE`).
#'
#' @return the variable for which then name was provided.
#'
#' @noRd
#'
#' @importFrom reticulate py_get_attr
.get_py_var <- function(x, is_in_py = TRUE) {
    if (is_in_py) {
        py_get_attr(.get_py(), x)
    } else get0(x)
}

#' @importFrom reticulate py_run_string py_eval
.py_var_length <- function(x) {
    if (length(x@py_var)) {
        if (x@is_in_py) py_eval(paste0("len(", x@py_var, ")"))
        else length(.get_py_var(x@py_var, FALSE))
    } else 0L
}

#' Get the names of the metadata fields from the referenced Python object.
#' Returns a named vector, elements being the metadata names in Python and
#' names the respective spectra variable names, i.e. the names that should
#' be used in R.
#'
#' @param x `MsBackendPy`
#'
#' @noRd
.py_get_metadata_names <- function(x) {
    var <- .get_py_var(x@py_var, x@is_in_py)
    if (length(var)) {
        switch(
            x@py_lib,
            matchms = {
                mt <- names(var[0L]$metadata)
                names(mt) <- names(
                    x@spectraVariableMapping)[match(
                                      mt, x@spectraVariableMapping)]
                nas <- is.na(names(mt))
                names(mt)[nas] <- mt[nas]
                mt
            },
            spectrum_utils = {
                mt <- c("identifier", "precursor_mz",
                        "precursor_charge", "retention_time")
                mt <- x@spectraVariableMapping[x@spectraVariableMapping %in% mt]
                mt
            })
    }
    else character()
}

#' helper function to drop all columns for core spectra variables that contain
#' only missing values.
#'
#' @importFrom MsCoreUtils vapply1l
#'
#' @noRd
.drop_na_core_spectra_variables <- function(x) {
    svs <- intersect(colnames(x), names(coreSpectraVariables()))
    svs <- svs[!svs %in% c("mz", "intensity")]
    keep <- !vapply1l(svs, function(z) {
        all(is.na(x[[z]]))
    })
    keep <- c(setdiff(colnames(x), svs), svs[keep])
    x[, colnames(x) %in% keep, drop = FALSE]
}

#' helper to check input/validity of intensity or mz: has to be a list-like
#' structure with numeric vectors.
#'
#' @param x `list` or `NumericList`.
#'
#' @param l `integer(1)` with the number of spectra/expected elements in `x`.
#'
#' @param ls `integer` with the number of peaks, i.e., the lengths of the
#'     numeric vectors.
#'
#' @noRd
.check_mz_intensity <- function(x, l = length(x), ls = lengths(x)) {
    if (!(is.list(x) | inherits(x, "SimpleList")))
        stop("'value' has to be a list-like data structure.")
    if (length(x) != l)
        stop("length of 'value' has to match the number of spectra")
    if (!all(lengths(x) == ls))
        stop("lengths(value) has to match the number of peaks per spectrum")
    if (!all(vapply1l(x, is.numeric)))
        stop("elements of 'value' are expected to be numeric vectors.")
}

#' Replace or add a metadata key/field to a matchms `Spectrum` object.
#'
#' @param s `character(1)` with the name of the Python Spectrum list variable
#'
#' @param key `character(1)` with the metadata name to replace/add
#'
#' @param vname `character(1)` with the name of the variable containing the
#'     values
#'
#' @noRd
.py_matchms_update_metadata <- function(s, key, value) {
    py_set_attr(py, "_tmp_var_", value)
    py_run_string(paste0("for i in range(len(", s, ")):\n",
                         "  ", s, "[i].set('", key, "', _tmp_var_[i])\n"),
                  local = TRUE, convert = FALSE)
    on.exit(py_del_attr(py, "_tmp_var_"))
}

#' Delete a metadata field from a matchms `Spectrum` object
#'
#' @param s `character(1)` with the name of Python Spectrum list variable
#'
#' @param key `character(1)` with the name of the metadata to remove
#'
#' @noRd
.py_matchms_delete_metadata <- function(s, key) {
    py_run_string(paste0("for i in range(len(", s, ")):\n",
                         "  m = ", s, "[i].metadata\n",
                         "  del m['", key, "']\n",
                         "  ", s, "[i].metadata = m\n"),
                  local = TRUE, convert = FALSE)
}

#' Replace or add a metadata key/field to a spectrum_utils spectrum object.
#'
#' @param s `character(1)` with the name of the Python list variable
#'
#' @param key `character(1)` with the metadata name to replace/add. Has to be
#'     one of `spectraVariableMapping("spectrum_utils")`.
#'
#' @param vname `character(1)` with the name of the variable containing the
#'     values
#'
#' @noRd
.py_spectrum_utils_update_metadata <- function(s, key, value) {
    py_set_attr(py, "_tmp_var_", value)
    py_run_string(paste0("for i in range(len(", s, ")):\n",
                         "  ", s, "[i].", key, " = _tmp_var_[i]\n"),
                  local = TRUE, convert = FALSE)
    on.exit(py_del_attr(py, "_tmp_var_"))
}

#' Replace the full peaks data, mz or intensity values from a list of
#' matchms Spectrum classes
#'
#' @param s `character(1)` with the name of the Python list
#'
#' @param value `list` of two-column `numeric` matrices with the m/z and
#'     intensity values
#'
#' @param what `character(1)` what to replace; can be `"peaks"`, `"mz"` or
#'     `"intensity"`
#'
#' @noRd
.py_matchms_replace <- function(s, value, what) {
    if (!is.list(value)) value <- as.list(value)
    py_set_attr(py, "_tmp_var_", value)
    py_run_string(
        paste0("import numpy as np\n",
               "from matchms import Fragments\n",
               "for i in range(len(", s, ")):\n",
               "  ", s, "[i].peaks = Fragments(",
               .py_matchms_replace_cmd(s, what),
               ")\n"),
        local = TRUE, convert = FALSE)
    on.exit(py_del_attr(py, "_tmp_var_"))
}

.py_matchms_replace_cmd <- function(s, what) {
    switch(
        what,
        peaks = paste0("mz = _tmp_var_[i][:, 0], ",
                       "intensities = _tmp_var_[i][:, 1]"),
        mz = paste0("mz = np.array(_tmp_var_[i], dtype = 'float'), ",
                    "intensities = ", s, "[i].intensities"),
        intensity = paste0("mz = ", s, "[i].mz, intensities = ",
                           "np.array(_tmp_var_[i], dtype = 'float')"))
}

#' Replace the full peaks data from a list of spectrum_utils classes.
#' `spectrum_utils.MsmsSpectrum` classes don't have setter methods, thus
#' we need to create new objects and move metadata information from the
#' original ones over.
#'
#' @param s `character(1)` with the name of the Python list
#'
#' @param value `list` of two-column `numeric` matrices with the m/z and
#'     intensity values
#'
#' @param what `character(1)` whether to replease `"peaks"`, `"mz"` or
#'     `"intensity"` values
#'
#' @noRd
.py_spectrum_utils_replace <- function(s, value,
                                       what = c("peaks", "mz", "intensity")) {
    if (!is.list(value)) value <- as.list(value)
    py_set_attr(py, "_tmp_var_", value)
    py_run_string(
        paste0("from spectrum_utils.spectrum import MsmsSpectrum\n",
               "for i in range(len(", s, ")):\n",
               "  s = ", s, "[i]\n",
               .py_spectrum_utils_replace_cmd(s, what),
               "identifier = s.identifier, ",
               "precursor_mz = s.precursor_mz, ",
               "precursor_charge = s.precursor_charge, ",
               "retention_time = s.retention_time)\n"),
        local = TRUE, convert = FALSE)
    on.exit(py_del_attr(py, "_tmp_var_"))
}

.py_spectrum_utils_replace_cmd <- function(s, what) {
    switch(
        what,
        peaks = paste0("  ", s, "[i] = MsmsSpectrum(mz = _tmp_var_[i][:, 0], ",
                       "intensity = _tmp_var_[i][:, 1], "),
        mz = paste0("  ", s, "[i] = MsmsSpectrum(mz = _tmp_var_[i], ",
                    "intensity = s.intensity, "),
        intensity = paste0("  ", s, "[i] = MsmsSpectrum(mz = s.mz, ",
                           "intensity = _tmp_var_[i], "))
}

#' Gets the number of peaks per spectrum iterating through the individual
#' spectra
#'
#' @noRd
.py_lengths <- function(s) {
    py_run_string(
        paste0("_l_ = []\n",
               "for i in range(len(", s, ")):\n",
               "  _l_.append(len(", s,"[i].mz))"),
        local = TRUE, convert = TRUE)[["_l_"]]
}

################################################################################
##    Functionality related to COPY ON REPLACE
################################################################################

#' @title Copy Python MS data structure on MS data replacement operations
#'
#' @description
#'
#' Assigning a `MsBackendPy` to another variable name in R with e.g. `a <- b`
#' with `b` being a `MsBackendPy` object results in two different `MsBackendPy`
#' instances in R that point however to the **same** MS data structure in
#' Python. Changing thus one of the two `MsBackendPy` either by subset or data
#' replacement operations changes the shared MS data in Python and thus
#' inadvertedly also the data from any other `MsBackendPy` instance in R
#' pointing to the same variable in Python.
#'
#' Setting `pyspec_copy_on_replace(TRUE)` **before** any data replacement
#' operation on a `MsBackendPy` instance causes the full MS data in Python to
#' be copied to a **new** Phython variable before replacing any values. Thus,
#' in situations described above, `a` and `b` would then point to two different
#' Python variables. After the subset or replacement operation has been
#' performed, the *copy-on-replace* setting can again be disabled with
#' `pyspec_copy_on_replace(FALSE)`.
#'
#' In general, if there are multiple `MsBackendPy` instances (or `Spectra`
#' objects) pointing to the same Python variable, then
#' `pyspec_copy_on_replace(TRUE)` should be called before one of the replacement
#' methods `$<-`, `intensity<-`, `mz<-`, `peaksData<-`, `spectraData<-` or
#' `applyProcessing()` is called on one of them. After the operation,
#' `pyspec_copy_on_replace(FALSE)` should be called.
#'
#' See examples below for details.
#'
#' Calling `pyspec_copy_on_replace()` without `TRUE` or `FALSE` returns a
#' `logical(1)` whether *copy-on-replace* is enabled or not.
#'
#' The *copy-on-replace* approach avoids data corruptions by accidental
#' modification of common Python MS data shared by different `Spectra` objects/
#' `MsBackendPy` instances. On the downside, it comes with a slighlty lower
#' performance (as the copy has to be cloned) and can result in potentially
#' multiple copies of the (same) MS data in Python. *Copy-on-replace* should
#' thus be used with care.
#'
#' @details
#'
#' For the name of the Python MS data variable a number is appended
#' to the original variable name, ensuring that no other Python variable with
#' the same name exists (to avoid replacing any other variable in Python). For
#' example, if the original Python variable's name is `"my_data"`, `"my_data_1"`
#' is used if there is no other variable with that name. If there is already
#' another Python variable `"my_data_1"`, then `"my_data_2"` is used instead.
#'
#' *copy-on-replace* can also be enabled using an R option (e.g.
#' `options(pyspec_copy_on_replace = TRUE)`) or System environment variable
#' (e.g. `Sys.setenv(pyspec_copy_on_replace = TRUE)`).
#'
#' @param x `logical()`
#'
#' @return If `pyspec_copy_on_replace()` is called without providing an input
#'     parameter, a `logical(1)` is returned whether the *copy-on-replace*
#'     option is enabled or not.
#'
#' @author Johannes Rainer
#'
#' @export
#'
#' @examples
#'
#' ## Is copy-on-replace enabled?
#' pyspec_copy_on_replace()
#'
#' ## Setting *copy-on-replace* to FALSE (the default)
#' pyspec_copy_on_replace(FALSE)
#'
#' ## Load an example Spectra object and change to use a `MsBackendPy`
#' library(Spectra)
#' library(MsBackendMgf)
#' fl <- system.file("extdata", "mgf", "test.mgf", package = "SpectriPy")
#' s <- Spectra(fl, source = MsBackendMgf())
#' s <- setBackend(s, MsBackendPy(), pythonVariableName = "mgf_data")
#'
#' ## `s` is now a `Spectra` object with the data in Python, in a variable
#' ## `"mgf_data"`.
#' s
#'
#' ## DATA CORRUPTION
#'
#' ## To show how data corruption can happen, we next create a subset of
#' ## `s` and assign that to new variable `s_sub`. Both point to the same
#' ## data in Python
#' s_sub <- s[1:10]
#' s_sub
#'
#' ## Without any data manipulation, both variables are valid
#' intensity(s)
#' intensity(s_sub)
#'
#' ## However, any data manipulation on any of the two variables will affect
#' ## the shared MS data in Python. Below we assign retention times to the
#' ## data subset `s_sub`. This will cause the associated Python data in
#' ## `"mgf_data"` to be subset to the first 10 spectra and the retention times
#' ## be added.
#' s_sub$rtime <- 1:10 + 0.1
#' rtime(s_sub)
#'
#' ## Calling `s` throws an error; the data in Python was restricted to the
#' ## first 10 spectra, so, `s` is no longer *valid*.
#'
#' ## AVOID DATA COPRRUPTION WIHT COPY ON REPLACE
#'
#' ## If any MS data needs to be updated, replaced or added during an analysis,
#' ## it is suggested to enable the *copy-on-replace* option to ensure that
#' ## also the MS data in Python gets copied. We repeat the above analysis
#' ## after enabling *copy-on-replace*:
#' s <- Spectra(fl, source = MsBackendMgf())
#' s <- setBackend(s, MsBackendPy(), pythonVariableName = "mgf_data")
#'
#' pyspec_copy_on_replace(TRUE)
#'
#' ## Subset `s` and add/replace retention times in the subset
#' s_sub <- s[1:10]
#' s_sub
#'
#' s_sub$rtime <- 1:10 + 0.5
#'
#' ## `s` and `s_sub` are now pointing to two **different** variables in Python
#' s
#' s_sub
#'
#' ## Thus, the data from `s` was not changed
#' rtime(s)
#'
#' ## While the one from `s_sub` was
#' rtime(s_sub)
#'
#' ## Disable *copy-on-replace* after the data replacement
#' pyspec_copy_on_replace(FALSE)
pyspec_copy_on_replace <- function(x = logical()) {
    if (!length(x))
        return(.do_copy_on_replace())
    if (!is.logical(x) || length(x) != 1L)
        stop("'x' must be a logical of length 1")
    options(pyspec_copy_on_replace = x)
}

#' Whether copy-on-replace should be done or not.
#'
#' @noRd
.do_copy_on_replace <- function() {
    getOption("pyspec_copy_on_replace", default = FALSE)
}

#' If *copy-on-replace* is enabled, `.backend_copy_on_replace()` copies the
#' MS data structure of the Python attribyte `x@py_var` to a new Python
#' attribute and assigns its name to `x@py_var`.
#'
#' @details
#'
#' The function uses `copy.deepcopy()` since with a simple assignment only
#' a new list with references to the original values are created.
#'
#' @param x `MsBackendPy`
#'
#' @return `MsBackendPy` with the `@py_var` updated to the new copy of the
#'     MS data in Python (if `.do_copy_on_replace()` returns `TRUE`)
#'
#' @noRd
#'
#' @importFrom reticulate py_list_attributes
.backend_copy_on_replace <- function(x) {
    if (.do_copy_on_replace()) {
        nname <- .make_unique_name(x@py_var, py_list_attributes(py))
        py_run_string(
            paste0("import copy\n",
                   nname, " = copy.deepcopy(", x@py_var, ")"),
            local = FALSE, convert = FALSE)
        x@py_var <- nname
    }
    x
}

#' Checks `x` against `names` and, if it already exists in `names`, tries to
#' rename it appending a number to make a unique/distinct name.
#'
#' @noRd
.make_unique_name <- function(x, names = character()) {
    if (x %in% names) {
        xl <- strsplit(x, split = "_", fixed = TRUE)[[1L]]
        if (suppressWarnings(!is.na(i <- as.integer(xl[length(xl)])))) {
            xl[length(xl)] <- i + 1
        } else xl <- c(xl, 1)
        x <- paste0(xl, collapse = "_")
        .make_unique_name(x, names)
    } else x
}
