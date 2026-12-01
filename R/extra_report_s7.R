#' Resolve package template names or validate ordered custom QMD template paths
#'
#' @param template Character vector. Either a known package template key (e.g.,
#'   `"local_blast"`) or one or more paths to `.qmd` template files.
#' @return Character vector of resolved file paths in execution order.
#' @keywords internal
.resolve_extra_templates <- function(template) {
  if (!is.character(template) || length(template) == 0L || any(is.na(template) | !nzchar(trimws(template)))) {
    cli::cli_abort("`template` must be a non-empty character vector of a package template name or `.qmd` file path(s).")
  }

  pkg_presets <- list(
    local_blast = c("_local_blast_data.qmd", "_local_blast_ui.qmd")
  )

  # Single known package preset name
  if (length(template) == 1L && template %in% names(pkg_presets)) {
    rel_files <- pkg_presets[[template]]
    resolved <- vapply(rel_files, function(f) {
      p <- system.file("template", f, package = "zbarc")
      if (!nzchar(p)) {
        # Fallback during local development before package install
        p <- file.path("inst", "template", f)
      }
      p
    }, character(1))

    missing_pkg <- resolved[!file.exists(resolved)]
    if (length(missing_pkg) > 0L) {
      cli::cli_abort(
        "Package template '{template}' is missing expected file(s): {paste(rel_files[!file.exists(resolved)], collapse = ', ')}."
      )
    }
    return(normalizePath(resolved, mustWork = TRUE))
  }

  # Otherwise treat as ordered vector of custom QMD paths
  not_qmd <- template[!grepl("\\.qmd$", template, ignore.case = TRUE)]
  if (length(not_qmd) > 0L) {
    cli::cli_abort(
      "Custom template path(s) must end in `.qmd`: {paste(not_qmd, collapse = ', ')}."
    )
  }

  missing_files <- template[!file.exists(template)]
  if (length(missing_files) > 0L) {
    cli::cli_abort(
      "Template file(s) not found: {paste(missing_files, collapse = ', ')}."
    )
  }

  normalizePath(template, mustWork = TRUE)
}

# Internal S7 class defining a pluggable additional report tabset
.barcoding_extra_report <- S7::new_class(
  "barcoding_extra_report",
  properties = list(
    title = S7::class_character,
    template = S7::class_character,
    input = S7::class_any,
    data = S7::class_any,
    col_key = S7::class_character,
    col_overview = S7::class_character,
    render_fn = S7::class_any
  ),
  validator = function(self) {
    if (length(self@title) != 1L || !nzchar(trimws(self@title))) {
      return("`title` must be a single non-empty character string.")
    }

    has_template <- length(self@template) > 0L
    has_data <- !is.null(self@data)

    if (!has_template && !has_data) {
      return("Provide at least `template` (and `input`) or `data` to create an extra report.")
    }

    if (has_template) {
      not_qmd <- self@template[!grepl("\\.qmd$", self@template, ignore.case = TRUE)]
      if (length(not_qmd) > 0L) {
        return(sprintf("All resolved `template` entries must be `.qmd` files; got: %s", paste(not_qmd, collapse = ", ")))
      }
    }

    if (has_data) {
      if (!is.data.frame(self@data)) {
        return("`data` must be a `data.frame` or `tibble` when provided.")
      }
      if (length(self@col_key) != 1L || !nzchar(trimws(self@col_key))) {
        return("`col_key` must be a single non-empty character string when `data` is provided.")
      }
      if (!self@col_key %in% names(self@data)) {
        return(sprintf("`col_key` ('%s') was not found in `data`.", self@col_key))
      }
      missing_ov <- setdiff(self@col_overview, names(self@data))
      if (length(missing_ov) > 0L) {
        return(sprintf(
          "`col_overview` column(s) not found in `data`: %s",
          paste(missing_ov, collapse = ", ")
        ))
      }
    }

    if (!is.null(self@render_fn) && !is.function(self@render_fn)) {
      return("`render_fn` must be a function or `NULL`.")
    }

    NULL
  }
)

#' Create an Additional Report Specification for Combined Barcoding Reports
#'
#' @description
#' Defines an extra tab in a combined barcoding HTML report. You can supply a
#' Quarto template (`template` + `input`, similar to [render_report()]), optionally
#' attach summary `data` to join into the **Overview & Metadata** table via
#' `col_key` and `col_overview`, or provide `data` alone for a quick table tab.
#'
#' @param title Character scalar. Tab title displayed in the combined HTML report.
#' @param template Optional character vector. Either a package template preset name
#'   (currently `"local_blast"`, which resolves to `"_local_blast_data.qmd"` and
#'   `"_local_blast_ui.qmd"`) or a character vector of paths to custom `.qmd`
#'   files, which are evaluated in the exact order given. Default `NULL`.
#' @param input Optional input passed to the template (mirroring `input` in
#'   [render_report()]), such as a file path, character vector of paths, or an
#'   in-memory object (e.g., a `zbarc_local_blast_run` object or `.rds` bundle).
#'   Existing file paths are normalized automatically. Default `NULL`.
#' @param data Optional `data.frame` or `tibble` used to contribute columns to the
#'   combined report's Overview table (or rendered via `render_fn` if `template` is
#'   `NULL`). When `NULL`, the extra report is attached strictly as an
#'   additional tab without modifying the Overview table. Default `NULL`.
#' @param col_key Optional character scalar. Column name in `data` matched against
#'   sequence names (`query_id`) in the Overview table. Required when `data`
#'   is supplied. Default `character(0)`.
#' @param col_overview Optional character vector. Column names in `data` to merge
#'   into the Overview table. Default `character(0)`.
#' @param render_fn Optional fallback function `function(df, theme)` used when
#'   `template` is `NULL` and `data` is provided. Default `NULL` (uses a
#'   standard `reactable`).
#'
#' @return A `barcoding_extra_report` S7 object.
#' @family report
#' @export
extra_report_spec <- function(
    title,
    template = NULL,
    input = NULL,
    data = NULL,
    col_key = character(0),
    col_overview = character(0),
    render_fn = NULL
) {
  resolved_templates <- if (!is.null(template)) {
    .resolve_extra_templates(template)
  } else {
    character(0)
  }

  resolved_input <- input
  if (is.character(input) && length(input) > 0L) {
    existing <- file.exists(input)
    if (all(existing)) {
      resolved_input <- normalizePath(input, mustWork = TRUE)
    }
  }

  if (is.null(data) && length(resolved_templates) > 0L && is.null(render_fn)) {
    render_fn <- function(df, theme) NULL
  } else if (!is.null(data) && is.null(render_fn) && length(resolved_templates) == 0L) {
    render_fn <- function(df, theme) {
      reactable::reactable(
        df,
        theme = theme,
        highlight = TRUE,
        striped = TRUE,
        sortable = TRUE,
        filterable = TRUE,
        compact = TRUE,
        defaultPageSize = 50,
        style = list(fontSize = "13px")
      )
    }
  }

  .barcoding_extra_report(
    title = title,
    template = resolved_templates,
    input = resolved_input,
    data = if (!is.null(data)) as.data.frame(data) else NULL,
    col_key = col_key,
    col_overview = col_overview,
    render_fn = render_fn
  )
}