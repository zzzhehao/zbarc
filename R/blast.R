#' Path helper for the library metadata manifest bundled with a local BLAST DB
#' @param db_path Base path to BLAST DB (`file.path(db_dir, db_name)`).
#' @return Character path to `<db_path>_zbarc_meta.rds`.
#' @keywords internal
.blastdb_meta_path <- function(db_path) {
  paste0(db_path, "_zbarc_meta.rds")
}

#' Build a Local Nucleotide BLAST Database from Ingested Sequence Libraries
#'
#' @description
#' Combines one or more `zbarc_seq_library` objects produced by [ingest_seq_bcdm()],
#' [ingest_seq_insd()], and/or [ingest_seq_private()] into a single reference library,
#' writes temporary FASTA files internally without leaving temp files behind, and
#' compiles a local BLAST database in a clean target directory.
#'
#' @param ... One or more `zbarc_seq_library` objects (or a single list of such objects).
#' @param db_dir Character. Parent directory where the database subfolder (`db_name`)
#'   and metadata manifest will be created.
#' @param db_name Character. Base name for the database; database files will be
#'   placed under a subfolder of the same name in `db_dir` (`file.path(db_dir, db_name)`).
#'   Default `"custom_ref_db"`.
#' @param deduplicate Character. How to handle duplicate `sseqid` values across sources:
#'   `"error"` (default, safest), `"first"` (keep first occurrence), or `"last"`.
#' @param overwrite Logical. If `TRUE` and the target database subfolder (`file.path(db_dir, db_name)`)
#'   already exists, clears existing files in that subfolder before building so the build
#'   starts from a clean state. Default `FALSE`.
#'
#' @return Invisibly returns a list with `db_path`, `meta_path`, `n_seqs`, and `source_counts`.
#' @family local_blast
#' @export
build_blastdb <- function(
  ...,
  db_dir,
  db_name = "custom_ref_db",
  deduplicate = c("error", "first", "last"),
  overwrite = FALSE
) {
  deduplicate <- match.arg(deduplicate)

  if (Sys.which("makeblastdb") == "") {
    cli::cli_abort("`makeblastdb` not found on PATH. Please install NCBI BLAST+.")
  }

  dots <- list(...)
  if (length(dots) == 1L && is.list(dots[[1L]]) && !inherits(dots[[1L]], "zbarc_seq_library")) {
    libs <- dots[[1L]]
  } else {
    libs <- dots
  }

  if (length(libs) == 0L) {
    cli::cli_abort("Provide at least one `zbarc_seq_library` object from `ingest_seq_*()`.")
  }

  for (i in seq_along(libs)) {
    if (!inherits(libs[[i]], "zbarc_seq_library")) {
      cli::cli_abort("Input #{i} is not a `zbarc_seq_library` object. Use `ingest_seq_bcdm()`, `ingest_seq_insd()`, or `ingest_seq_private()`.")
    }
  }

  # Target subfolder for this database: <db_dir>/<db_name>/
  db_subdir <- file.path(db_dir, db_name)

  if (dir.exists(db_subdir)) {
    existing <- list.files(db_subdir, all.files = TRUE, no.. = TRUE)
    if (length(existing) > 0L) {
      if (!isTRUE(overwrite)) {
        cli::cli_abort(
          "Target database directory '{db_subdir}' is not empty ({length(existing)} existing item(s)). Use a new name/directory or set `overwrite = TRUE` to start from a clean state."
        )
      }
      unlink(file.path(db_subdir, existing), recursive = TRUE, force = TRUE)
    }
  } else {
    dir.create(db_subdir, recursive = TRUE)
  }

  # Collect per-library ingestion logs and summaries before combining
  per_lib_logs <- dplyr::bind_rows(lapply(seq_along(libs), function(i) {
    lg <- attr(libs[[i]], "ingest_log")
    if (is.null(lg)) {
      tibble::tibble(
        library_index = i,
        source_db = unique(libs[[i]]$source_db)[1],
        step = "ingest",
        n_input = nrow(libs[[i]]),
        n_dropped = 0L,
        n_output = nrow(libs[[i]]),
        details = "No ingest_log attribute present",
        timestamp = NA_character_
      )
    } else {
      dplyr::mutate(lg, library_index = i, .before = 1L)
    }
  }))

  per_lib_summaries <- dplyr::bind_rows(lapply(seq_along(libs), function(i) {
    sm <- attr(libs[[i]], "ingest_summary")
    if (is.null(sm)) .make_ingest_summary(libs[[i]]) else sm
  }))

  combined <- dplyr::bind_rows(libs)
  n_before_dedup <- nrow(combined)
  n_dups_removed <- 0L

  if (anyDuplicated(combined$sseqid) > 0L) {
    dup_ids <- unique(combined$sseqid[duplicated(combined$sseqid)])
    if (deduplicate == "error") {
      cli::cli_abort(
        "Duplicate `sseqid` values across combined libraries: {paste(utils::head(dup_ids, 5L), collapse = ', ')}. Set `deduplicate = 'first'` or `'last'`, or use distinct `id_prefix` values."
      )
    } else if (deduplicate == "first") {
      n_dups_removed <- sum(duplicated(combined$sseqid, fromLast = FALSE))
      cli::cli_warn("Removing {n_dups_removed} duplicate `sseqid` row(s) (`deduplicate = 'first'`).")
      combined <- combined[!duplicated(combined$sseqid, fromLast = FALSE), , drop = FALSE]
    } else if (deduplicate == "last") {
      n_dups_removed <- sum(duplicated(combined$sseqid, fromLast = TRUE))
      cli::cli_warn("Removing {n_dups_removed} duplicate `sseqid` row(s) (`deduplicate = 'last'`).")
      combined <- combined[!duplicated(combined$sseqid, fromLast = TRUE), , drop = FALSE]
    }
  }

  # Temporary FASTA managed strictly inside tempdir() and cleaned on exit
  tmp_fasta <- tempfile(pattern = "zbarc_db_", fileext = ".fasta")
  on.exit(unlink(tmp_fasta, force = TRUE), add = TRUE)

  # Include organism/marker in FASTA description after space so BLAST sseqid remains exact
  fasta_headers <- sprintf(
    ">%s %s [%s | %s]",
    combined$sseqid,
    ifelse(is.na(combined$organism), "unidentified", combined$organism),
    combined$source_db,
    ifelse(is.na(combined$marker), "unknown_marker", combined$marker)
  )
  writeLines(c(rbind(fasta_headers, combined$sequence)), tmp_fasta)

  # Database prefix inside <db_dir>/<db_name>/<db_name>
  db_out_path <- file.path(db_subdir, db_name)
  cmd_args <- c(
    "-in", tmp_fasta,
    "-dbtype", "nucl",
    "-title", db_name,
    "-out", db_out_path
  )

  cli::cli_alert_info("Compiling local nucleotide BLAST database '{db_name}' in '{db_subdir}' ({nrow(combined)} sequences)...")
  status <- suppressWarnings(system2("makeblastdb", args = cmd_args, stdout = TRUE, stderr = TRUE))
  exit_code <- attr(status, "status")
  if (!is.null(exit_code) && exit_code != 0L) {
    cli::cli_abort("`makeblastdb` failed (exit code {exit_code}):\n{paste(status, collapse = '\n')}")
  }

  db_build_log <- list(
    built_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    db_path = normalizePath(db_out_path, mustWork = FALSE),
    db_name = db_name,
    n_libraries = length(libs),
    n_seqs_before_dedup = n_before_dedup,
    n_dups_removed = n_dups_removed,
    deduplicate_policy = deduplicate,
    n_seqs_final = nrow(combined),
    source_counts = as.list(table(combined$source_db)),
    makeblastdb_cmd = paste(c("makeblastdb", cmd_args), collapse = " "),
    ingest_logs = per_lib_logs,
    ingest_summaries = per_lib_summaries
  )

  # Save companion library manifest alongside DB files in <db_dir>/<db_name>/
  meta_path <- .blastdb_meta_path(db_out_path)
  saveRDS(list(library = combined, build_log = db_build_log), meta_path)

  source_counts <- as.list(table(combined$source_db))
  cli::cli_alert_success("BLAST database ready at '{db_out_path}' with metadata at '{meta_path}'.")

  invisible(list(
    db_path = normalizePath(db_out_path, mustWork = FALSE),
    meta_path = normalizePath(meta_path, mustWork = FALSE),
    n_seqs = nrow(combined),
    source_counts = source_counts,
    created_at = Sys.time()
  ))
}

#' Verify a Local BLAST Database and Inspect Its Components
#'
#' @description
#' Checks whether required nucleotide BLAST database files and the companion
#' `zbarc` library metadata manifest exist. Throws an error if core DB files are
#' missing or unreadable, and emits warnings if optional metadata or partial
#' components are missing.
#'
#' @param db_path Character. Base path to the BLAST database (without `.nhr`/`.nin`/`.nsq`).
#' @param strict_meta Logical. If `TRUE`, treats a missing metadata manifest as an error
#'   instead of a warning. Default `FALSE`.
#' @param verbose Logical. If check result should be printed in console. Default `FALSE`.
#'
#' @return A `zbarc_db_info` list summarizing DB validity, files found, sequence
#'   counts, and source breakdown.
#' @family local_blast
#' @export
verify_blastdb <- function(db_path, strict_meta = FALSE, verbose = FALSE) {
  if (missing(db_path) || is.null(db_path) || !nzchar(db_path)) {
    cli::cli_abort("`db_path` must be a non-empty path to a BLAST database prefix.")
  }

  db_dir <- dirname(db_path)
  db_base <- basename(db_path)

  if (!dir.exists(db_dir)) {
    cli::cli_abort("BLAST database directory does not exist: '{db_dir}'.")
  }

  candidate_exts <- c(".nhr", ".nin", ".nsq", ".nog", ".nsd", ".nsi", ".nal")
  found_files <- vapply(candidate_exts, function(ext) {
    p <- paste0(db_path, ext)
    if (file.exists(p)) p else NA_character_
  }, character(1))
  found_files <- found_files[!is.na(found_files)]

  has_alias <- file.exists(paste0(db_path, ".nal"))
  core_exts <- c(".nhr", ".nin", ".nsq")
  missing_core <- core_exts[!file.exists(paste0(db_path, core_exts))]

  if (length(missing_core) > 0L && !has_alias) {
    existing_like <- list.files(db_dir, pattern = paste0("^", gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", db_base)), full.names = TRUE)
    cli::cli_abort(c(
      "Invalid or incomplete nucleotide BLAST database at '{db_path}'.",
      "x" = "Missing required index/sequence file(s): {paste(paste0(db_base, missing_core), collapse = ', ')}.",
      "i" = "Files matching prefix in '{db_dir}': {if (length(existing_like) > 0) paste(basename(existing_like), collapse = ', ') else 'none'}."
    ))
  }

  if (length(missing_core) > 0L && has_alias) {
    cli::cli_warn(
      "BLAST database '{db_path}' uses an alias file (`.nal`) without direct `.nhr`/`.nin`/`.nsq` files; verify volume files in '{db_dir}'."
    )
  }

  meta_path <- .blastdb_meta_path(db_path)
  meta_tbl <- NULL
  build_log <- NULL
  meta_status <- "present"
  source_counts <- list()
  n_seqs <- NA_integer_

  if (!file.exists(meta_path)) {
    meta_status <- "missing"
    msg <- "Companion library metadata file not found at '{meta_path}'. Tab 3 (library metadata) and source annotations will be limited."
    if (isTRUE(strict_meta)) {
      cli::cli_abort(msg)
    } else {
      cli::cli_warn(msg)
    }
  } else {
    raw_meta <- tryCatch(readRDS(meta_path), error = function(e) e)
    if (inherits(raw_meta, "error")) {
      meta_status <- "corrupt"
      msg <- "Companion metadata file '{meta_path}' could not be read: {conditionMessage(raw_meta$message)}."
      if (isTRUE(strict_meta)) cli::cli_abort(msg) else cli::cli_warn(msg)
    } else if (is.list(raw_meta) && !is.data.frame(raw_meta) && "library" %in% names(raw_meta)) {
      meta_tbl <- raw_meta$library
      build_log <- raw_meta$build_log
    } else if (is.data.frame(raw_meta)) {
      meta_tbl <- raw_meta
      build_log <- attr(raw_meta, "build_log")
    }

    if (!is.null(meta_tbl)) {
      n_seqs <- nrow(meta_tbl)
      if ("source_db" %in% names(meta_tbl)) {
        source_counts <- as.list(table(meta_tbl$source_db))
      }
    }
  }

  info <- list(
    valid = TRUE,
    db_path = normalizePath(db_path, mustWork = FALSE),
    db_dir = normalizePath(db_dir, mustWork = FALSE),
    db_name = db_base,
    files = normalizePath(found_files, mustWork = TRUE),
    file_sizes_bytes = file.info(found_files)$size,
    meta_path = if (file.exists(meta_path)) normalizePath(meta_path, mustWork = TRUE) else meta_path,
    meta_status = meta_status,
    n_seqs = n_seqs,
    source_counts = source_counts,
    library_meta = meta_tbl,
    build_log = build_log
  )
  class(info) <- "zbarc_db_info"
  if (verbose) print(info)
  info
}

#' Print method for `zbarc_db_info`
#' @param x A `zbarc_db_info` object.
#' @param ... Unused.
#' @export
print.zbarc_db_info <- function(x, ...) {
  cat(sprintf("<zbarc_db_info> %s\n", x$db_path))
  cat(sprintf("  Components (%d): %s\n", length(x$files), paste(basename(x$files), collapse = ", ")))
  cat(sprintf("  Metadata manifest: %s (%s)\n", x$meta_status, x$meta_path))
  if (!is.na(x$n_seqs)) {
    src_txt <- if (length(x$source_counts) > 0L) {
      paste(sprintf("%s=%d", names(x$source_counts), unlist(x$source_counts)), collapse = ", ")
    } else {
      "unspecified"
    }
    cat(sprintf("  Sequences in manifest: %d [%s]\n", x$n_seqs, src_txt))
  }
  invisible(x)
}

#' Run a Reproducible Local BLAST Search Against a Verified Database
#'
#' @description
#' Verifies the target BLAST database via [verify_blastdb()], runs `blastn`
#' against query sequences, enriches hits with library metadata, and returns a
#' structured `zbarc_local_blast_run` object (optionally saved as an `.rds`
#' bundle for [render_report()]).
#'
#' @param query Character. Path to a query FASTA file or a raw DNA sequence string.
#' @param db_path Character. Base path to the BLAST database.
#' @param evalue Numeric. E-value threshold. Default `1e-5`.
#' @param max_target_seqs Integer. Max hits per query. Default `10`.
#' @param task Character. BLASTN task (`"megablast"`, `"dc-megablast"`, `"blastn"`). Default `"blastn"`.
#' @param num_threads Integer. Threads passed to `blastn`. Default `1L`.
#' @param extra_blast_args Optional character vector of extra `blastn` CLI flags.
#' @param save_bundle Optional file path (`.rds`) to save the full run object.
#' @param strict_meta Passed to [verify_blastdb()]. Default `FALSE`.
#'
#' @return An object of class `zbarc_local_blast_run`.
#' @family local_blast
#' @export
blast_local <- function(
  query,
  db_path,
  evalue = 1e-5,
  max_target_seqs = 10L,
  task = "blastn",
  num_threads = 1L,
  extra_blast_args = NULL,
  save_bundle = NULL,
  strict_meta = FALSE,
  as_report_spec = FALSE,
  report_title = NULL
) {
  if (!is.logical(as_report_spec) || length(as_report_spec) != 1L || is.na(as_report_spec)) {
    cli::cli_abort("`as_report_spec` must be TRUE or FALSE.")
  }

  if (Sys.which("blastn") == "") {
    cli::cli_abort("`blastn` not found on PATH. Please install NCBI BLAST+.")
  }

  db_info <- verify_blastdb(db_path = db_path, strict_meta = strict_meta)

  # Handle query input without polluting working directory
  is_query_file <- is.character(query) && length(query) == 1L && file.exists(query)
  if (is_query_file) {
    query_file <- normalizePath(query, mustWork = TRUE)
    query_label <- query_file
    query_md5 <- unname(tools::md5sum(query_file))
  } else {
    query_file <- tempfile(pattern = "zbarc_query_", fileext = ".fasta")
    on.exit(unlink(query_file, force = TRUE), add = TRUE)
    writeLines(c(">query_seq", toupper(gsub("\\s+", "", as.character(query)))), query_file)
    query_label <- "<raw_sequence_string>"
    query_md5 <- unname(tools::md5sum(query_file))
  }

  out_file <- tempfile(pattern = "zbarc_blast_out_", fileext = ".tsv")
  on.exit(unlink(out_file, force = TRUE), add = TRUE)

  outfmt_spec <- "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
  cmd_args <- c(
    "-query", query_file,
    "-db", db_info$db_path,
    "-out", out_file,
    "-evalue", format(evalue, scientific = FALSE),
    "-max_target_seqs", as.integer(max_target_seqs),
    "-task", task,
    "-num_threads", as.integer(num_threads),
    "-outfmt", shQuote(outfmt_spec),
    as.character(extra_blast_args)
  )

  started_at <- Sys.time()
  blast_ver <- tryCatch(
    paste(suppressWarnings(system2("blastn", "-version", stdout = TRUE, stderr = TRUE)), collapse = " | "),
    error = function(e) "unknown"
  )

  raw_out <- suppressWarnings(system2("blastn", args = cmd_args, stdout = TRUE, stderr = TRUE))
  exit_code <- attr(raw_out, "status")
  if (!is.null(exit_code) && exit_code != 0L) {
    cli::cli_abort("`blastn` failed (exit code {exit_code}):\n{paste(raw_out, collapse = '\n')}")
  }
  finished_at <- Sys.time()

  cnames <- c(
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"
  )

  if (file.exists(out_file) && file.info(out_file)$size > 0L) {
    hits <- utils::read.table(
      out_file, sep = "\t", header = FALSE,
      stringsAsFactors = FALSE, col.names = cnames
    )
    hits$qcov <- round((abs(hits$qend - hits$qstart) + 1L) / pmax(hits$qlen, 1L) * 100, 1L)
  } else {
    hits <- as.data.frame(matrix(nrow = 0L, ncol = length(cnames)), stringsAsFactors = FALSE)
    names(hits) <- cnames
    hits$qcov <- numeric(0)
  }

  # Join hits with full library metadata if available
  lib_tbl <- db_info$library_meta
  if (!is.null(lib_tbl) && nrow(hits) > 0L) {
    meta_for_join <- dplyr::select(lib_tbl, -"sequence", -"extra_meta")
    hits <- dplyr::left_join(hits, meta_for_join, by = "sseqid")
  }

  run_params <- tibble::tibble(
    parameter = c(
      "timestamp_start", "timestamp_finish", "query_source", "query_md5",
      "blast_db_path", "blast_db_seqs", "blastn_task", "evalue_threshold",
      "max_target_seqs", "num_threads", "outfmt", "extra_args",
      "blastn_version", "r_version"
    ),
    value = c(
      format(started_at, "%Y-%m-%d %H:%M:%S %Z"),
      format(finished_at, "%Y-%m-%d %H:%M:%S %Z"),
      query_label,
      query_md5,
      db_info$db_path,
      as.character(db_info$n_seqs),
      as.character(task),
      as.character(evalue),
      as.character(max_target_seqs),
      as.character(num_threads),
      outfmt_spec,
      if (length(extra_blast_args) > 0L) paste(extra_blast_args, collapse = " ") else "<none>",
      blast_ver,
      R.version.string
    )
  )

  run_obj <- list(
    hits = tibble::as_tibble(hits),
    run_params = run_params,
    db_info = db_info,
    library = if (!is.null(lib_tbl)) dplyr::select(lib_tbl, -"sequence") else NULL
  )
  class(run_obj) <- "zbarc_local_blast_run"

  input_ref <- run_obj
  if (!is.null(save_bundle)) {
    b_dir <- dirname(save_bundle)
    if (!dir.exists(b_dir)) dir.create(b_dir, recursive = TRUE)
    saveRDS(run_obj, save_bundle)
    input_ref <- normalizePath(save_bundle, mustWork = TRUE)
    cli::cli_alert_success("Saved BLAST run bundle to '{save_bundle}'.")
  }

  cli::cli_alert_success("Local BLAST complete: {nrow(hits)} hit(s) across {length(unique(hits$qseqid))} query/queries.")

  if (isTRUE(as_report_spec)) {
    return(.local_blast_to_report_spec(run_obj = run_obj, title = report_title, input_ref = input_ref))
  }

  run_obj
}

# #' Build a local BLAST reference database from a BOLD BCDM TSV
# #'
# #' @param bcdm_path Character. Path to the BCDM TSV file generated by [bold_retrieve()].
# #' @param db_dir Character. Directory to save the formatted FASTA and BLAST database files.
# #' @param db_name Character. Base name for the output BLAST database files. Default is `"bold_ref_db"`.
# #'
# #' @return Invisibly returns the base path to the compiled BLAST database (`file.path(db_dir, db_name)`).
# #' @family blast
# #' @export
# bcdm2blastdb <- function(bcdm_path, db_dir, db_name = "bold_ref_db") {
    
#     message("1/3: Reading BCDM data...")
#     # Read the TSV
#     df <- read.delim(bcdm_path, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
    
#     # Filter out records that lack nucleotide sequences
#     has_seq <- !is.na(df$nuc) & trimws(df$nuc) != ""
#     df_seq <- df[has_seq, ]
    
#     if (nrow(df_seq) == 0) {
#         stop("No nucleotide sequences found in the provided BCDM file.")
#     }
    
#     message(sprintf("2/3: Formatting %s sequences into FASTA...", nrow(df_seq)))
    
#     # Clean up empty or NA fields for the header
#     safe_replace <- function(x, replacement) {
#         ifelse(is.na(x) | trimws(x) == "", replacement, gsub(" ", "_", trimws(x)))
#     }
    
#     # Build FASTA headers: >processid|BIN|species
#     headers <- sprintf(">%s|%s|%s", 
#                        safe_replace(df_seq$processid, "NO_ID"), 
#                        safe_replace(df_seq$bin_uri, "NO_BIN"), 
#                        safe_replace(df_seq$species, "sp."))
    
#     # Interleave headers and sequences
#     fasta_lines <- c(rbind(headers, df_seq$nuc))
    
#     # Ensure directory exists and write FASTA
#     if (!dir.exists(db_dir)) dir.create(db_dir, recursive = TRUE)
#     fasta_path <- file.path(db_dir, paste0(db_name, ".fasta"))
    
#     writeLines(fasta_lines, fasta_path)
    
#     message("3/3: Executing NCBI makeblastdb...")
#     # Construct arguments for makeblastdb
#     db_out_path <- file.path(db_dir, db_name)
#     cmd_args <- c("-in", fasta_path, 
#                   "-dbtype", "nucl", 
#                   "-title", db_name,
#                   "-out", db_out_path)
    
#     # Execute system call
#     status <- tryCatch({
#         system2("makeblastdb", args = cmd_args, stdout = TRUE, stderr = TRUE)
#     }, warning = function(w) {
#         stop("makeblastdb failed. Ensure NCBI BLAST+ is installed and added to your system PATH.")
#     })
    
#     # Print the system output
#     cat(status, sep = "\n")
#     message(sprintf("\nSuccess: BLAST database '%s' compiled at %s", db_name, db_dir))
    
#     return(invisible(db_out_path))
# }

# #' Run a local BLAST search against a custom database
# #'
# #' @param query Character. Path to a query FASTA file, or a raw DNA sequence string.
# #' @param db_path Character. Path to the BLAST database (the base name returned by [bcdm2blastdb()]).
# #' @param evalue Numeric. Expectation value (`E`) threshold for saving hits. Default is `1e-5`.
# #' @param max_target_seqs Integer. Maximum number of aligned sequences to keep per query. Default is `10`.
# #'
# #' @return A `data.frame` of BLAST tabular hits (format 6), or `NULL` if no hits are found.
# #' @family blast
# #' @export
# blast <- function(query, db_path, evalue = 1e-5, max_target_seqs = 10) {
    
#     # 1. Handle query input (file vs raw sequence)
#     if (file.exists(query)) {
#         query_file <- query
#     } else {
#         # Assume it's a raw sequence, write to a temporary FASTA
#         query_file <- tempfile(fileext = ".fasta")
#         writeLines(c(">query_seq", query), query_file)
#         on.exit(unlink(query_file), add = TRUE)
#     }
    
#     # 2. Setup temporary output file
#     out_file <- tempfile(fileext = ".tsv")
#     on.exit(unlink(out_file), add = TRUE)
    
#     message("Executing NCBI blastn...")
    
#     # 3. Construct blastn arguments
#     cmd_args <- c(
#         "-query", query_file,
#         "-db", db_path,
#         "-out", out_file,
#         "-evalue", as.character(evalue),
#         "-max_target_seqs", as.character(max_target_seqs),
#         "-outfmt", shQuote("6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore")
#     )
    
#     # 4. Execute system call and capture output
#     # Suppress warnings temporarily so we can handle the error status manually
#     output <- suppressWarnings(system2("blastn", args = cmd_args, stdout = TRUE, stderr = TRUE))
#     status_code <- attr(output, "status")
    
#     # If system2 returns a status attribute > 0, the command failed
#     if (!is.null(status_code) && status_code != 0) {
#         error_msg <- paste(output, collapse = "\n")
#         stop(sprintf("NCBI BLAST+ failed with exit status %s.\nDetails:\n%s", status_code, error_msg))
#     }
    
#     # 5. Read and return the output
#     if (file.info(out_file)$size > 0) {
#         cnames <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", 
#                     "qstart", "qend", "sstart", "send", "evalue", "bitscore")
#         res <- read.table(out_file, sep = "\t", header = FALSE, stringsAsFactors = FALSE, col.names = cnames)
#         message(sprintf("BLAST complete. Found %s hits.", nrow(res)))
#         return(res)
#     } else {
#         message("BLAST complete. No hits found.")
#         return(NULL)
#     }
# }

.make_ingest_summary <- function(df) {
  tibble::tibble(
    source_db = unique(df$source_db)[1],
    n_sequences = nrow(df),
    min_length = min(df$seq_length, na.rm = TRUE),
    median_length = as.numeric(stats::median(df$seq_length, na.rm = TRUE)),
    max_length = max(df$seq_length, na.rm = TRUE),
    mean_ambig_pct = round(mean(df$ambig_pct, na.rm = TRUE), 2),
    n_organisms = dplyr::n_distinct(df$organism, na.rm = TRUE),
    n_markers = dplyr::n_distinct(df$marker, na.rm = TRUE)
  )
}

#' Internal constructor and strict validator for normalized sequence libraries
#'
#' @param df A `data.frame` conforming to the canonical `zbarc` library schema.
#' @param source_db Character scalar (`"bold"`, `"insd"`, or `"private"`).
#' @return A tibble of class `zbarc_seq_library`.
#' @keywords internal
.new_seq_library <- function(df, source_db, ingest_log = NULL, ingest_summary = NULL) {
  required_cols <- c(
    "sseqid", "seq_id", "source_db", "accession", "secondary_ids",
    "bin_uri", "organism", "taxid", "higher_taxonomy",
    "marker", "seq_length", "ambig_count", "ambig_pct", "primers",
    "url", "authors", "publication", "collection_date", "locality",
    "curation_status", "sequence", "extra_meta"
  )

  missing_cols <- setdiff(required_cols, names(df))
  if (length(missing_cols) > 0L) {
    cli::cli_abort(
      "Internal schema error for source '{source_db}': missing column(s): {paste(missing_cols, collapse = ', ')}."
    )
  }

  out <- tibble::as_tibble(df)[, required_cols]
  out$source_db <- as.character(source_db)
  out$seq_length <- as.integer(out$seq_length)
  out$ambig_count <- as.integer(out$ambig_count)
  out$ambig_pct <- as.numeric(out$ambig_pct)

  out$sequence <- toupper(gsub("\\s+", "", as.character(out$sequence)))
  bad_seq <- is.na(out$sequence) | !nzchar(out$sequence) | grepl("[^ACGTRYSWKMBDHVN-]", out$sequence)
  if (any(bad_seq)) {
    bad_ids <- paste(utils::head(out$seq_id[bad_seq], 5L), collapse = ", ")
    cli::cli_abort(
      "Source '{source_db}' contains {sum(bad_seq)} invalid or empty sequence(s) (e.g., {bad_ids}). Only IUPAC nucleotide characters and '-' are allowed."
    )
  }

  if (anyDuplicated(out$sseqid) > 0L) {
    dups <- unique(out$sseqid[duplicated(out$sseqid)])
    cli::cli_abort(
      "Duplicate `sseqid` values detected in '{source_db}' library: {paste(utils::head(dups, 5L), collapse = ', ')}."
    )
  }

  class(out) <- unique(c("zbarc_seq_library", class(out)))

  attr(out, "ingest_log") <- if (!is.null(ingest_log)) {
    tibble::as_tibble(ingest_log)
  } else {
    tibble::tibble(
      source_db = source_db,
      step = "validate_library",
      n_input = nrow(out),
      n_dropped = 0L,
      n_output = nrow(out),
      details = "Validated canonical library table",
      timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
    )
  }

  attr(out, "ingest_summary") <- if (!is.null(ingest_summary)) {
    tibble::as_tibble(ingest_summary)
  } else {
    .make_ingest_summary(out)
  }

  return(out)
}

#' Compute nucleotide length and ambiguity statistics
#' @param seqs Character vector of cleaned sequences.
#' @return Named list with `seq_length`, `ambig_count`, and `ambig_pct`.
#' @keywords internal
.calc_seq_stats <- function(seqs) {
  ungapped <- gsub("-", "", seqs, fixed = TRUE)
  len <- nchar(ungapped, type = "chars")
  ambig <- nchar(gsub("[ACGT]", "", ungapped), type = "chars")
  pct <- ifelse(len > 0L, round((ambig / len) * 100, 2L), NA_real_)
  list(seq_length = len, ambig_count = ambig, ambig_pct = pct)
}

#' Ingest BOLD Sequences from a BCDM Table or File
#'
#' @description
#' Normalizes BOLD Barcode Core Data Model (BCDM) records (such as those returned
#' by [bold_retrieve()] or saved as a TSV/CSV/RDS) into a `zbarc_seq_library`
#' object ready for [build_blastdb()].
#'
#' @param x Either a `data.frame` containing BCDM columns or a file path (`.tsv`,
#'   `.txt`, `.csv`, or `.rds`) pointing to one.
#' @param id_prefix Character prefix prepended to `sseqid`. Default is `"BOLD"`.
#' @param curation_status Default curation label if none is present. Default is `"bold-public"`.
#'
#' @return A `zbarc_seq_library` tibble with standardized sequence, taxonomy,
#'   URL, and provenance metadata.
#' @family ingest
#' @export
ingest_seq_bcdm <- function(x, id_prefix = "BOLD", curation_status = "bold-public") {
  df <- if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) cli::cli_abort("BCDM file not found: {x}")
    ext <- tolower(tools::file_ext(x))
    if (ext == "rds") {
      readRDS(x)
    } else if (ext == "csv") {
      utils::read.csv(x, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      utils::read.delim(x, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    }
  } else if (is.data.frame(x)) {
    x
  } else {
    cli::cli_abort("`x` in `ingest_seq_bcdm()` must be a data.frame or a path to a BCDM file.")
  }

  pick_col <- function(nms, default = NA_character_) {
    for (nm in nms) {
      if (nm %in% names(df)) {
        val <- as.character(df[[nm]])
        val[!nzchar(trimws(val))] <- NA_character_
        return(val)
      }
    }
    rep(default, nrow(df))
  }

  n_raw <- nrow(df)
  nuc_col <- pick_col(c("nuc", "sequence", "nucleotides"))
  keep <- !is.na(nuc_col)
  n_dropped_empty <- sum(!keep)

  if (n_dropped_empty > 0L) {
    cli::cli_inform(
      "Skipped {n_dropped_empty} of {n_raw} BCDM record(s) with empty/missing nucleotide sequences."
    )
  }

  # Subset df and nuc_col to keep only non-empty sequences
  df <- df[keep, , drop = FALSE]
  nuc_col <- nuc_col[keep]

  if (nrow(df) == 0L) {
    cli::cli_abort("No non-empty nucleotide sequences found in BCDM input.")
  }

  proc_id <- pick_col(c("processid", "record_id", "sampleid"), default = paste0("rec_", seq_len(nrow(df))))
  sample_id <- pick_col(c("sampleid"))
  bin_uri <- pick_col(c("bin_uri", "bin"))
  acc <- pick_col(c("insdc_acs", "genbank_accession", "accession"))
  species <- pick_col(c("species", "organism", "tax_name"), default = "unidentified")
  taxid <- pick_col(c("taxid"))
  marker <- pick_col(c("marker_code", "marker"))
  primers_f <- pick_col(c("primers_forward"))
  primers_r <- pick_col(c("primers_reverse"))
  collectors <- pick_col(c("collectors", "identified_by", "submitter"))
  dataset <- pick_col(c("recordsetcode", "dataset_id", "project_code", "publication"))
  coll_date <- pick_col(c("collection_date_start", "collection_date", "event_date"))
  country <- pick_col(c("country/ocean", "country", "region"))

  higher_tax <- paste(
    pick_col(c("kingdom")),
    pick_col(c("phylum")),
    pick_col(c("class")),
    pick_col(c("order")),
    pick_col(c("family")),
    pick_col(c("genus")),
    sep = ";"
  )
  higher_tax <- gsub("^(;NA|NA;)+|(;NA|NA;)$", "", higher_tax)
  higher_tax[!nzchar(trimws(higher_tax))] <- NA_character_

  primers <- ifelse(
    !is.na(primers_f) | !is.na(primers_r),
    paste0(ifelse(is.na(primers_f), "?", primers_f), " / ", ifelse(is.na(primers_r), "?", primers_r)),
    NA_character_
  )

  sec_ids <- ifelse(
    !is.na(sample_id) | !is.na(acc),
    paste(
      ifelse(is.na(sample_id), "", paste0("sample:", sample_id)),
      ifelse(is.na(acc), "", paste0("INSDC:", acc)),
      sep = "; "
    ),
    NA_character_
  )
  sec_ids <- gsub("^;\\s*|_blank_|;\\s*$", "", sec_ids)
  sec_ids[!nzchar(trimws(sec_ids))] <- NA_character_

  url <- ifelse(
    !is.na(proc_id) & nzchar(proc_id),
    sprintf("https://portal.boldsystems.org/record/%s", utils::URLencode(proc_id, reserved = TRUE)),
    NA_character_
  )

  stats <- .calc_seq_stats(nuc_col)
  sseqid <- paste0(id_prefix, "|", make.unique(gsub("\\s+", "_", proc_id), sep = "_"))

  extra_cols <- setdiff(
    names(df),
    c("nuc", "sequence", "processid", "sampleid", "bin_uri", "insdc_acs", "species",
      "taxid", "marker_code", "primers_forward", "primers_reverse", "collectors",
      "identified_by", "recordsetcode", "collection_date_start", "country/ocean",
      "kingdom", "phylum", "class", "order", "family", "genus")
  )
  extra_list <- lapply(seq_len(nrow(df)), function(i) {
    as.list(df[i, extra_cols, drop = FALSE])
  })

    df_norm <- data.frame(
        sseqid = sseqid,
        seq_id = proc_id,
        source_db = "bold",
        accession = acc,
        secondary_ids = sec_ids,
        bin_uri = bin_uri,
        organism = species,
        taxid = taxid,
        higher_taxonomy = higher_tax,
        marker = marker,
        seq_length = stats$seq_length,
        ambig_count = stats$ambig_count,
        ambig_pct = stats$ambig_pct,
        primers = primers,
        url = url,
        authors = collectors,
        publication = dataset,
        collection_date = coll_date,
        locality = country,
        curation_status = rep(curation_status, nrow(df)),
        sequence = nuc_col,
        extra_meta = I(extra_list),
        stringsAsFactors = FALSE
    )

    bcdm_log <- tibble::tibble(
        source_db = "bold",
        step = c("filter_empty_nuc", "normalize_bcdm"),
        n_input = c(n_raw, n_raw - n_dropped_empty),
        n_dropped = c(n_dropped_empty, 0L),
        n_output = c(nrow(df), nrow(df)),
        details = c(
            "Dropped rows with empty/NA nucleotide sequence (`nuc`)",
            "Mapped BCDM fields to canonical zbarc_seq_library schema and URLs"
        ),
        timestamp = rep(format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), 2L)
    )

    .new_seq_library(
        df = df_norm,
        source_db = "bold",
        ingest_log = bcdm_log
    )
}

#' Ingest NCBI Sequences from INSD XML Files or a Parsed INSD Table
#'
#' @description
#' Uses [load_insd()] (and [`.read_insd()`]) to unpack INSD XML files from NCBI
#' GenBank—or accepts an already-loaded INSD `data.frame`—and normalizes records
#' into a `zbarc_seq_library` object with structured ingestion logs and summary
#' statistics.
#'
#' @param x Path(s) to INSD `.xml` file(s), a directory of XML files, or a
#'   `data.frame` returned by [load_insd()].
#' @param recursive Passed to [load_insd()] when `x` is a directory. Default `TRUE`.
#' @param regex Passed to [load_insd()] when `x` is a directory. Default `NULL`.
#' @param id_prefix Character prefix prepended to `sseqid`. Default is `"INSD"`.
#' @param curation_status Default curation label. Default is `"ncbi-genbank"`.
#'
#' @return A `zbarc_seq_library` tibble with NCBI accession links, taxonomy,
#'   locus/marker, reference metadata, and `ingest_log` / `ingest_summary`
#'   attributes.
#' @family ingest
#' @export
ingest_seq_insd <- function(
  x,
  recursive = TRUE,
  regex = NULL,
  id_prefix = "INSD",
  curation_status = "ncbi-genbank"
) {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")

  df <- if (is.data.frame(x)) {
    x
  } else if (is.character(x) && length(x) >= 1L) {
    load_insd(path = x, recursive = recursive, regex = regex)
  } else {
    cli::cli_abort("`x` in `ingest_seq_insd()` must be INSD XML path(s), a directory, or a data.frame.")
  }

  if (nrow(df) == 0L) {
    cli::cli_abort("No INSD records found to ingest.")
  }

  n_raw <- nrow(df)

  get_opt <- function(col_name, default = NA_character_) {
    if (col_name %in% names(df)) {
      v <- as.character(df[[col_name]])
      v[!nzchar(trimws(v))] <- NA_character_
      v
    } else {
      rep(default, nrow(df))
    }
  }

  acc <- get_opt("INSDSeq_primary-accession", default = paste0("insd_", seq_len(nrow(df))))
  seqs <- get_opt("INSDSeq_sequence")
  keep <- !is.na(seqs)
  n_dropped_empty <- sum(!keep)

  if (n_dropped_empty > 0L) {
    cli::cli_inform(
      "Skipped {n_dropped_empty} of {n_raw} INSD record(s) with empty/missing `INSDSeq_sequence`."
    )
  }

  df <- df[keep, , drop = FALSE]
  seqs <- seqs[keep]
  acc <- acc[keep]

  if (nrow(df) == 0L) {
    cli::cli_abort("No non-empty `INSDSeq_sequence` entries found in INSD data.")
  }

  org <- get_opt("INSDSeq_organism", default = "unidentified")
  taxonomy <- get_opt("INSDSeq_taxonomy")
  marker <- get_opt("zbarc.gene", default = get_opt("INSDSeq_definition"))
  voucher <- get_opt("zbarc.voucher")
  org_id <- get_opt("zbarc.organism_id")
  authors <- get_opt("Ref_authors")
  ref_title <- get_opt("Ref_title")
  ref_journal <- get_opt("Ref_journal")
  country <- get_opt("source_country")
  coll_date <- get_opt("source_collection_date")

  pub <- ifelse(
    !is.na(ref_title) | !is.na(ref_journal),
    paste(
      ifelse(is.na(ref_title), "", ref_title),
      ifelse(!is.na(ref_title) & !is.na(ref_journal), " — ", ""),
      ifelse(is.na(ref_journal), "", ref_journal),
      sep = ""
    ),
    NA_character_
  )
  pub[!nzchar(trimws(pub))] <- NA_character_

  sec_ids <- ifelse(
    !is.na(voucher) | !is.na(org_id),
    paste(
      ifelse(is.na(voucher), "", paste0("voucher:", voucher)),
      ifelse(is.na(org_id), "", paste0("org_id:", org_id)),
      sep = "; "
    ),
    NA_character_
  )
  sec_ids <- gsub("^;\\s*|;\\s*$", "", sec_ids)
  sec_ids[!nzchar(trimws(sec_ids))] <- NA_character_

  url <- ifelse(
    !is.na(acc) & nzchar(acc),
    sprintf("https://www.ncbi.nlm.nih.gov/nuccore/%s", utils::URLencode(acc, reserved = TRUE)),
    NA_character_
  )

  stats <- .calc_seq_stats(seqs)
  sseqid <- paste0(id_prefix, "|", make.unique(gsub("\\s+", "_", acc), sep = "_"))

  known_cols <- c(
    "INSDSeq_primary-accession", "INSDSeq_sequence", "INSDSeq_length",
    "INSDSeq_definition", "INSDSeq_organism", "INSDSeq_taxonomy",
    "Ref_authors", "Ref_title", "Ref_journal",
    "zbarc.voucher", "zbarc.organism_id", "zbarc.gene",
    "source_country", "source_collection_date"
  )
  extra_cols <- setdiff(names(df), known_cols)
  extra_list <- lapply(seq_len(nrow(df)), function(i) {
    as.list(df[i, extra_cols, drop = FALSE])
  })

  insd_log <- tibble::tibble(
    source_db = "insd",
    step = c("filter_empty_seq", "normalize_insd"),
    n_input = c(n_raw, n_raw - n_dropped_empty),
    n_dropped = c(n_dropped_empty, 0L),
    n_output = c(nrow(df), nrow(df)),
    details = c(
      "Dropped rows with empty/NA `INSDSeq_sequence`",
      "Mapped INSD fields, vouchers, loci, and NCBI nuccore URLs to canonical schema"
    ),
    timestamp = rep(ts, 2L)
  )

  out <- .new_seq_library(
    df = data.frame(
      sseqid = sseqid,
      seq_id = acc,
      source_db = "insd",
      accession = acc,
      secondary_ids = sec_ids,
      bin_uri = rep(NA_character_, nrow(df)),
      organism = org,
      taxid = rep(NA_character_, nrow(df)),
      higher_taxonomy = taxonomy,
      marker = marker,
      seq_length = stats$seq_length,
      ambig_count = stats$ambig_count,
      ambig_pct = stats$ambig_pct,
      primers = rep(NA_character_, nrow(df)),
      url = url,
      authors = authors,
      publication = pub,
      collection_date = coll_date,
      locality = country,
      curation_status = rep(curation_status, nrow(df)),
      sequence = seqs,
      extra_meta = I(extra_list),
      stringsAsFactors = FALSE
    ),
    source_db = "insd",
    ingest_log = insd_log
  )

  cli::cli_inform("Ingested {nrow(out)} INSD sequence(s) from {n_raw} record(s).")
  out
}

#' Ingest Private / Unpublished Sequences with Flexible Input and Strict Output
#'
#' @description
#' Accepts private sequences flexibly—as a `data.frame`/tibble, a FASTA file path
#' (with optional external `metadata` table), or a named character vector of DNA
#' sequences—and strictly validates/formats them into a `zbarc_seq_library` object
#' with structured ingestion logs and summary statistics.
#'
#' @param x Sequences or a table: a `data.frame` containing `seq_id` (or `id`) and
#'   `sequence` (or `seq`/`nuc`), a path to a `.fasta`/`.fa`/`.fna` file, or a named
#'   character vector where names are sequence IDs and values are DNA sequences.
#' @param metadata Optional `data.frame` or path to `.csv`/`.tsv`/`.rds` metadata
#'   keyed by `seq_id` (or `id`). When `x` is a FASTA or named vector, rows are
#'   matched by `seq_id` (or aligned by row count if `seq_id` is absent).
#' @param organism Character scalar or vector of organism/species names. Default `"unidentified"`.
#' @param marker Character scalar or vector of marker/locus names (e.g., `"COI-5P"`, `"ITS"`).
#' @param authors Character scalar or vector of sequence authors/submitters.
#' @param publication Character scalar or vector of project/lab/manuscript reference.
#' @param collection_date Optional character vector of collection dates.
#' @param locality Optional character vector of localities/countries.
#' @param curation_status Curation/access status. Default `"private-unpublished"`.
#' @param id_prefix Character prefix prepended to `sseqid`. Default is `"PRIV"`.
#'
#' @return A strictly validated `zbarc_seq_library` tibble with `ingest_log` and
#'   `ingest_summary` attributes.
#' @family ingest
#' @export
ingest_seq_private <- function(
  x,
  metadata = NULL,
  organism = "unidentified",
  marker = NA_character_,
  authors = NA_character_,
  publication = "Unpublished internal dataset",
  collection_date = NA_character_,
  locality = NA_character_,
  curation_status = "private-unpublished",
  id_prefix = "PRIV"
) {
  ts <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")

  # 1. Flexible input parsing into base table(seq_id, sequence)
  if (is.data.frame(x)) {
    input_kind <- "data.frame"
    id_col <- intersect(c("seq_id", "id", "processid", "sample_id"), names(x))[1L]
    seq_col <- intersect(c("sequence", "seq", "nuc", "nucleotides"), names(x))[1L]
    if (is.na(id_col) || is.na(seq_col)) {
      cli::cli_abort(
        "Private data.frame input must contain an ID column (`seq_id`/`id`) and a sequence column (`sequence`/`seq`/`nuc`)."
      )
    }
    base_df <- data.frame(
      seq_id = as.character(x[[id_col]]),
      sequence = as.character(x[[seq_col]]),
      stringsAsFactors = FALSE
    )
    for (col in setdiff(names(x), c(id_col, seq_col))) {
      base_df[[col]] <- x[[col]]
    }
  } else if (is.character(x) && length(x) == 1L && file.exists(x)) {
    input_kind <- paste0("fasta:", basename(x))
    lines <- readLines(x, warn = FALSE)
    lines <- lines[nzchar(trimws(lines))]
    hdr_idx <- grep("^>", lines)
    if (length(hdr_idx) == 0L) {
      cli::cli_abort("FASTA file '{x}' contains no header lines starting with '>'.")
    }
    ids <- sub("^>(\\S+).*", "\\1", lines[hdr_idx])
    seqs <- vapply(seq_along(hdr_idx), function(i) {
      start_i <- hdr_idx[i] + 1L
      end_i <- if (i < length(hdr_idx)) hdr_idx[i + 1L] - 1L else length(lines)
      if (start_i > end_i) return("")
      paste(trimws(lines[start_i:end_i]), collapse = "")
    }, character(1))
    base_df <- data.frame(seq_id = ids, sequence = seqs, stringsAsFactors = FALSE)
  } else if (is.character(x) && length(x) > 0L) {
    input_kind <- "named_character_vector"
    nms <- names(x)
    if (is.null(nms) || any(!nzchar(trimws(nms)))) {
      cli::cli_abort("Unnamed character vector passed to `ingest_seq_private()` must have non-empty sequence names.")
    }
    base_df <- data.frame(
      seq_id = as.character(nms),
      sequence = as.character(x),
      stringsAsFactors = FALSE
    )
  } else {
    cli::cli_abort("Unsupported input `x` in `ingest_seq_private()`.")
  }

  n_raw <- nrow(base_df)

  # Strict check on seq_id
  if (any(is.na(base_df$seq_id) | !nzchar(trimws(base_df$seq_id)))) {
    cli::cli_abort("All private sequences must have a non-empty `seq_id`.")
  }
  if (anyDuplicated(base_df$seq_id) > 0L) {
    dups <- unique(base_df$seq_id[duplicated(base_df$seq_id)])
    cli::cli_abort("Duplicate `seq_id` values in private input: {paste(dups, collapse = ', ')}.")
  }

  # 2. Optional metadata join
  meta_detail <- "No external metadata provided"
  if (!is.null(metadata)) {
    meta_df <- if (is.character(metadata) && length(metadata) == 1L) {
      if (!file.exists(metadata)) cli::cli_abort("Private metadata file not found: {metadata}")
      ext <- tolower(tools::file_ext(metadata))
      if (ext == "rds") readRDS(metadata)
      else if (ext == "csv") utils::read.csv(metadata, stringsAsFactors = FALSE, check.names = FALSE)
      else utils::read.delim(metadata, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
    } else if (is.data.frame(metadata)) {
      metadata
    } else {
      cli::cli_abort("`metadata` in `ingest_seq_private()` must be a data.frame or path to `.csv`/`.tsv`/`.rds`.")
    }

    m_id_col <- intersect(c("seq_id", "id", "sample_id"), names(meta_df))[1L]
    if (!is.na(m_id_col)) {
      meta_df$.join_id <- as.character(meta_df[[m_id_col]])
      matched <- dplyr::left_join(
        dplyr::mutate(base_df, .join_id = .data$seq_id),
        dplyr::select(meta_df, -dplyr::all_of(m_id_col)),
        by = ".join_id"
      )
      base_df <- dplyr::select(matched, -".join_id")
      meta_detail <- sprintf("Joined metadata by key column '%s' (%d metadata row(s))", m_id_col, nrow(meta_df))
    } else if (nrow(meta_df) == nrow(base_df)) {
      base_df <- dplyr::bind_cols(base_df, meta_df)
      meta_detail <- sprintf("Bound metadata positionally by row count (%d rows)", nrow(meta_df))
    } else {
      cli::cli_abort("`metadata` lacks a `seq_id`/`id` column and its row count ({nrow(meta_df)}) does not match sequences ({nrow(base_df)}).")
    }
  }

  n <- nrow(base_df)
  recycle_or_col <- function(col_candidates, scalar_arg, arg_name) {
    for (cc in col_candidates) {
      if (cc %in% names(base_df)) {
        v <- as.character(base_df[[cc]])
        v[!nzchar(trimws(v))] <- NA_character_
        return(v)
      }
    }
    if (length(scalar_arg) == 1L) return(rep(as.character(scalar_arg), n))
    if (length(scalar_arg) == n) return(as.character(scalar_arg))
    cli::cli_abort("Argument `{arg_name}` must have length 1 or {n} (number of sequences), not {length(scalar_arg)}.")
  }

  org_v <- recycle_or_col(c("organism", "species"), organism, "organism")
  marker_v <- recycle_or_col(c("marker", "marker_code", "gene"), marker, "marker")
  authors_v <- recycle_or_col(c("authors", "collectors", "submitter"), authors, "authors")
  pub_v <- recycle_or_col(c("publication", "project", "dataset"), publication, "publication")
  date_v <- recycle_or_col(c("collection_date", "date"), collection_date, "collection_date")
  loc_v <- recycle_or_col(c("locality", "country", "location"), locality, "locality")
  status_v <- recycle_or_col(c("curation_status", "status"), curation_status, "curation_status")
  acc_v <- recycle_or_col(c("accession", "insdc_acs"), NA_character_, "accession")
  bin_v <- recycle_or_col(c("bin_uri", "bin"), NA_character_, "bin_uri")
  taxid_v <- recycle_or_col(c("taxid"), NA_character_, "taxid")
  htax_v <- recycle_or_col(c("higher_taxonomy", "taxonomy"), NA_character_, "higher_taxonomy")
  prim_v <- recycle_or_col(c("primers"), NA_character_, "primers")
  sec_v <- recycle_or_col(c("secondary_ids", "sample_id", "voucher"), NA_character_, "secondary_ids")

  stats <- .calc_seq_stats(toupper(gsub("\\s+", "", base_df$sequence)))
  sseqid <- paste0(id_prefix, "|", gsub("\\s+", "_", base_df$seq_id))

  extra_cols <- setdiff(
    names(base_df),
    c("seq_id", "sequence", "organism", "species", "marker", "marker_code", "gene",
      "authors", "collectors", "submitter", "publication", "project", "dataset",
      "collection_date", "date", "locality", "country", "location",
      "curation_status", "status", "accession", "insdc_acs", "bin_uri", "bin",
      "taxid", "higher_taxonomy", "taxonomy", "primers", "secondary_ids", "sample_id", "voucher")
  )
  extra_list <- lapply(seq_len(n), function(i) {
    if (length(extra_cols) == 0L) list() else as.list(base_df[i, extra_cols, drop = FALSE])
  })

  private_log <- tibble::tibble(
    source_db = "private",
    step = c("parse_input", "attach_metadata_and_normalize"),
    n_input = c(n_raw, n),
    n_dropped = c(0L, 0L),
    n_output = c(n, n),
    details = c(
      sprintf("Parsed private sequences from %s", input_kind),
      sprintf("%s; standardized canonical private schema", meta_detail)
    ),
    timestamp = rep(ts, 2L)
  )

  out <- .new_seq_library(
    df = data.frame(
      sseqid = sseqid,
      seq_id = base_df$seq_id,
      source_db = "private",
      accession = acc_v,
      secondary_ids = sec_v,
      bin_uri = bin_v,
      organism = org_v,
      taxid = taxid_v,
      higher_taxonomy = htax_v,
      marker = marker_v,
      seq_length = stats$seq_length,
      ambig_count = stats$ambig_count,
      ambig_pct = stats$ambig_pct,
      primers = prim_v,
      url = rep(NA_character_, n),
      authors = authors_v,
      publication = pub_v,
      collection_date = date_v,
      locality = loc_v,
      curation_status = status_v,
      sequence = base_df$sequence,
      extra_meta = I(extra_list),
      stringsAsFactors = FALSE
    ),
    source_db = "private",
    ingest_log = private_log
  )

  cli::cli_inform("Ingested {nrow(out)} private sequence(s) ({input_kind}).")
  out
}

.local_blast_to_report_spec <- function(
  run_obj,
  title = NULL,
  input_ref = run_obj
) {
  if (!inherits(run_obj, "zbarc_local_blast_run")) {
    cli::cli_abort("Expected a `zbarc_local_blast_run` object.")
  }

  db_label <- if (!is.null(run_obj$db_info$db_name) && nzchar(run_obj$db_info$db_name)) {
    run_obj$db_info$db_name
  } else {
    "Local DB"
  }
  if (is.null(title) || !nzchar(trimws(title))) {
    title <- paste0("Local BLAST (", db_label, ")")
  }

  hits <- run_obj$hits
  best_col <- "Local BLAST Top Hit"
  pident_col <- "Local BLAST Identity (%)"
  qcov_col <- "Local BLAST Coverage (%)"
  evalue_col <- "Local BLAST E-value"

  best_df <- if (!is.null(hits) && nrow(hits) > 0L) {
    hits %>%
      dplyr::arrange(.data$qseqid, .data$evalue, dplyr::desc(.data$bitscore)) %>%
      dplyr::group_by(.data$qseqid) %>%
      dplyr::slice_head(n = 1L) %>%
      dplyr::ungroup() %>%
      dplyr::transmute(
        query_id = as.character(.data$qseqid),
        !!best_col := factor(ifelse(
          is.na(.data$organism) | !nzchar(trimws(.data$organism)),
          as.character(.data$sseqid),
          sprintf("%s (%.1f%%)", as.character(.data$organism), as.numeric(.data$pident))
        )),
        !!pident_col := round(as.numeric(.data$pident), 2),
        !!qcov_col := round(as.numeric(.data$qcov), 1),
        !!evalue_col := signif(as.numeric(.data$evalue), 3)
      )
  } else {
    data.frame(
      query_id = character(0),
      stringsAsFactors = FALSE
    )
  }

  has_ov_cols <- ncol(best_df) > 1L

  extra_report_spec(
    title = title,
    template = "local_blast",
    input = input_ref,
    data = if (has_ov_cols) best_df else NULL,
    col_key = if (has_ov_cols) "query_id" else character(0),
    col_overview = if (has_ov_cols) c(best_col, pident_col, qcov_col, evalue_col) else character(0)
  )
}