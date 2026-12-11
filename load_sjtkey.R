# =============================================================================
# load_sjtkey.R
# Loads the analysis functions from the sjtkey Shiny app (app.R) WITHOUT
# loading shiny or launching the app. Only function definitions are evaluated.
# =============================================================================

load_sjtkey <- function(app_path = "app.R",
                        fns = c("build_key", "expert_agreement", "score_sjt",
                                "cronbach_alpha", "option_analysis",
                                "key_check", "compare_keys")) {
  if (!file.exists(app_path)) stop("Cannot find ", app_path,
                                   ". Set app_path to the location of app.R.")
  exprs <- parse(app_path, keep.source = FALSE)
  found <- character(0)
  for (e in exprs) {
    if (is.call(e) && length(e) == 3 &&
        (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
        is.name(e[[2]]) && as.character(e[[2]]) %in% fns) {
      eval(e, envir = globalenv())
      found <- c(found, as.character(e[[2]]))
    }
  }
  missing <- setdiff(fns, found)
  if (length(missing)) stop("Functions not found in app.R: ",
                            paste(missing, collapse = ", "))
  invisible(found)
}
