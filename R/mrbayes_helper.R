#' Helper Functions to Generate MrBayes Blocks in NEXUS Files
#'
#' @name mrbayes
#'
#' @description
#' Generates MrBayes command strings for inclusion in a NEXUS `MrBayes` block.
#' `mrbayes_cmd()` is the core generalized command constructor. `mrbayes_mcmc_cmd()`,
#' `mrbayes_partition_cmd()`, `mrbayes_lset_cmd()`, `mrbayes_prset_cmd()`, and
#' `mrbayes_sum_cmd()` are specialized wrappers around `mrbayes_cmd()`, while `mrbayes_block()`
#' wraps commands in a `BEGIN MrBayes; ... END;` block. See also [prepare_mrbayes_nexus()]
#' for an end-to-end wrapper.
#'
#' @return A character string containing formatted MrBayes command(s).
#' @seealso [prepare_mrbayes_nexus()]
NULL

#' @rdname mrbayes
#' @family mrbayes
#' @param cmd Character. The MrBayes command name (e.g., `"mcmc"`, `"lset"`, `"unlink"`, `"outgroup"`).
#' @param ... Named parameters to format as `key=value` pairs, or unnamed character strings
#'   for positional arguments (e.g., `mrbayes_cmd("outgroup", "Taxon_A")`).
#' @param applyto Numeric vector or `NULL`. Partition indices to apply the command to.
#' @param .defaults Named list or `NULL`. Default parameters to be overridden by `...`.
#' @param .allow_empty Logical. If `FALSE` and no parameters/defaults exist, returns `""` instead of
#'   `"cmd;"`. Default is `TRUE`.
#' @export
mrbayes_cmd <- function(
    cmd,
    ...,
    applyto = NULL,
    .defaults = NULL,
    .allow_empty = TRUE
) {
    if (missing(cmd) || !is.character(cmd) || length(cmd) != 1 || !nzchar(cmd)) {
        cli::cli_abort("{.var cmd} must be a single non-empty character string.")
    }

    dots <- list(...)
    if (!is.null(.defaults)) {
        pars <- utils::modifyList(.defaults, dots)
    } else {
        pars <- dots
    }

    # Filter out NULL parameters
    pars <- purrr::compact(pars)

    if (length(pars) == 0 && !.allow_empty) {
        return(invisible(""))
    }

    applyto_str <- if (is.null(applyto)) {
        ""
    } else {
        paste0(" applyto=(", paste(applyto, collapse = ","), ")")
    }

    if (length(pars) == 0) {
        pars_cmd <- ""
    } else {
        nm <- names(pars)
        pars_vec <- purrr::imap_chr(pars, function(val, idx_or_name) {
            val_str <- paste(as.character(val), collapse = ",")
            if (!is.null(nm) && nzchar(idx_or_name)) {
                paste0(idx_or_name, "=", val_str)
            } else {
                val_str
            }
        })
        pars_cmd <- paste0(" ", paste(pars_vec, collapse = " "))
    }

    paste0(cmd, applyto_str, pars_cmd, ";")
}

#' @rdname mrbayes
#' @family mrbayes
#' @param ngen Numeric or integer. Number of MCMC generations (`ngen`). Default is `10000000`.
#' @param nchains Integer. Number of MCMC chains. Default is `4`.
#' @param nruns Integer. Number of parallel runs. Default is `4`.
#' @param relburnin Character. Whether to use relative burn-in (`"yes"` or `"no"`). Default is `"yes"`.
#' @param burninfrac Numeric. Proportion of Burn-in.
#' @param samplefreq Integer. Sampling frequency. Default is `1000`.
#' @param printfreq Integer. Print frequency. Default is `5000`.
#' @param diagnfreq Integer. Diagnostics frequency. Default is `10000`.
#' @param checkfreq Integer. Checkpoint frequency. Default is `10000`.
#' @param starttree Character. Starting tree type. Default is `"random"`.
#' @param stoprule Character. Whether to use convergence stop rule (`"yes"` or `"no"`). Default is `"yes"`.
#' @param stopval Numeric. Convergence threshold (`stopval`) when `stoprule = "yes"`. Default is `0.01`.
#' @export
mrbayes_mcmc_cmd <- function(
    ngen = 10000000,
    nchains = 4,
    nruns = 4,
    relburnin = "yes",
    burninfrac = 0.25,
    samplefreq = 1000,
    printfreq = 5000,
    diagnfreq = 10000,
    checkfreq = 10000,
    starttree = "random",
    stoprule = "yes",
    stopval = 0.01,
    ...
) {
    defaults <- list(
        ngen = as.integer(ngen),
        nchains = as.integer(nchains),
        nruns = as.integer(nruns),
        relburnin = relburnin,
        burninfrac = as.numeric(burinfrac),
        samplefreq = as.integer(samplefreq),
        printfreq = as.integer(printfreq),
        diagnfreq = as.integer(diagnfreq),
        checkfreq = as.integer(checkfreq),
        starttree = starttree,
        stoprule = stoprule,
        stopval = stopval
    )

    mrbayes_cmd(cmd = "mcmc", ..., .defaults = defaults)
}

#' @rdname mrbayes
#' @export
#' @family mrbayes
#' @param loci_length Numeric vector. Length of each locus.
#' @param loci_name Character vector. Name of each locus.
#' @param protein_coding_loci Character vector. Names of protein-coding loci to partition further by
#'   codon position (`_pos1`, `_pos2`, `_pos3`).
mrbayes_partition_cmd <- function(
    loci_length,
    loci_name,
    protein_coding_loci = NULL
) {
    if (length(loci_length) != length(loci_name)) {
        cli::cli_abort("{.var loci_length} must have the same length as {.var loci_name}")
    }
    if (!is.null(protein_coding_loci) && any(!protein_coding_loci %in% loci_name)) {
        cli::cli_abort("{.var protein_coding_loci} must be elements in {.var loci_name}")
    }

    partition.scheme <- data.frame(
        name = loci_name,
        length = loci_length
    ) %>%
        dplyr::mutate(
            protein_coding = name %in% protein_coding_loci,
            end = cumsum(length),
            start = dplyr::lag(end, default = 0) + 1
        )

    partition <- purrr::map(seq_len(nrow(partition.scheme)), \(i) {
        row <- partition.scheme[i, ]
        if (row$protein_coding) {
            partition.names <- paste0(row$name, c("_pos1", "_pos2", "_pos3"))
            p1 <- mrbayes_cmd("charset", paste0(partition.names[1], " = ", row$start, "-", row$end, "\\3"))
            p2 <- mrbayes_cmd("charset", paste0(partition.names[2], " = ", row$start + 1, "-", row$end, "\\3"))
            p3 <- mrbayes_cmd("charset", paste0(partition.names[3], " = ", row$start + 2, "-", row$end, "\\3"))
            return(list(name = partition.names, charset = c(p1, p2, p3)))
        } else {
            partition.names <- row$name
            p <- mrbayes_cmd("charset", paste0(row$name, " = ", row$start, "-", row$end))
            return(list(name = partition.names, charset = p))
        }
    })

    charset.lines <- purrr::map(partition, ~ .x$charset) %>% unlist() %>% paste(collapse = "\n")
    partition.names <- purrr::map(partition, ~ .x$name) %>% unlist()

    part.def <- mrbayes_cmd(
        "partition",
        paste0("conc = ", length(partition.names), ": ", paste(partition.names, collapse = ", "))
    )
    set.part <- mrbayes_cmd("set", partition = "conc")

    paste(charset.lines, part.def, set.part, sep = "\n")
}

#' @rdname mrbayes
#' @export
#' @family mrbayes
#' @param nst Numeric or integer. Value passed to `lset nst`.
#' @param rates Character. Value passed to `lset rates`.
#' @param applyto Numeric vector or `NULL`. Partition indices to apply `lset` settings to.
#'   Default is `NULL` (applies to the whole alignment).
mrbayes_lset_cmd <- function(
    nst,
    rates,
    ...,
    applyto = NULL
) {
    mrbayes_cmd(
        cmd = "lset",
        nst = nst,
        rates = rates,
        ...,
        applyto = applyto
    )
}

#' @rdname mrbayes
#' @family mrbayes
#' @export
mrbayes_prset_cmd <- function(
    ...,
    applyto = NULL
) {
    mrbayes_cmd(
        cmd = "prset",
        ...,
        applyto = applyto,
        .allow_empty = FALSE
    )
}

#' @rdname mrbayes
#' @export
#' @param cmd Character. Either `"sump"` or `"sumt"` when `...` arguments are supplied.
mrbayes_sum_cmd <- function(
    ...,
    cmd = NULL
) {
    if (length(list(...)) == 0 && is.null(cmd)) {
        return(paste(mrbayes_cmd("sump"), mrbayes_cmd("sumt"), sep = "\n"))
    }
    if (is.null(cmd)) {
        cli::cli_abort("{.var cmd} must be specified (e.g., {.val sump} or {.val sumt}) when passing arguments.")
    }
    mrbayes_cmd(cmd = cmd, ...)
}

#' @rdname mrbayes
#' @family mrbayes
#' @export
mrbayes_block <- function(
    ...
) {
    cmds <- purrr::discard(c(...), ~ is.null(.x) || !nzchar(.x))
    paste(
        "BEGIN MrBayes;",
        paste(cmds, collapse = "\n\n"),
        "END;",
        sep = "\n\n"
    )
}

#' Generate a NEXUS File with an Embedded MrBayes Block
#'
#' @description
#' Sanitizes sequence labels (recording a lookup table), writes a `DNAbin` alignment to a
#' NEXUS file, appends a generated `MrBayes` block, and returns a comprehensive summary list.
#'
#' @seealso [mrbayes]
#' @export
#' @family mrbayes
#'
#' @param alignment A `DNAbin` alignment object.
#' @param output_path Character. Output file path (with or without a `.nexus` extension).
#' @param ... Additional commands injected into the `MrBayes` block before `mcmc`. Each argument can be
#'   either a pre-formatted command string (e.g., from [mrbayes_cmd()]) or a named list of arguments
#'   to pass directly to [mrbayes_cmd()] (e.g., `list(cmd = "unlink", shape = "(all)")`).
#' @param mcmc_options Named list or `NULL`. Arguments passed to [mrbayes_mcmc_cmd()]. Default is `NULL`.
#' @param partition Logical. Whether to include a partition scheme generated by [mrbayes_partition_cmd()].
#'   Default is `TRUE`. If `TRUE` and `loci_length` is `NULL`, the entire alignment is implicitly treated
#'   as a single locus.
#' @param loci_length Numeric vector or `NULL`. Length of each locus, passed to [mrbayes_partition_cmd()].
#' @param loci_name Character vector or `NULL`. Name of each locus, passed to [mrbayes_partition_cmd()].
#'   Defaults to `"locus_1"` when using implicit single-locus partitioning.
#' @param protein_coding_loci Character vector or `NULL`. Names of protein-coding loci, passed to
#'   [mrbayes_partition_cmd()].
#' @param lset_options Named list or list of named lists. Arguments passed to [mrbayes_lset_cmd()].
#' @param prset_options Named list, list of named lists, or `NULL`. Arguments passed to [mrbayes_prset_cmd()].
#'   Default is `NULL`.
#' @param sum_options Named list, list of named lists, or `NULL`. Arguments passed to [mrbayes_sum_cmd()].
#'   Default is `NULL`.
#'
#' @return A list of class `"mrbayes_nexus_summary"` containing run metadata, alignment dimensions,
#'   taxon name lookup table (`taxon_lut`), resolved settings (user-defined and defaults), generated
#'   commands, file paths, and system/environment information.
prepare_mrbayes_nexus <- function(
    alignment,
    output_path,
    ...,
    mcmc_options = NULL,
    partition = TRUE,
    loci_length = NULL,
    loci_name = NULL,
    protein_coding_loci = NULL,
    lset_options,
    prset_options = NULL,
    sum_options = NULL
) {
    # Extract alignment dimensions early for partition fallback & summary
    aln_mat <- as.matrix(alignment)
    n_taxa <- nrow(aln_mat)
    n_sites <- ncol(aln_mat)

    # 1. Resolve MCMC settings (tracking defaults vs user-defined)
    mcmc_defaults <- formals(mrbayes_mcmc_cmd)
    mcmc_defaults[["..."]] <- NULL
    mcmc_defaults <- lapply(mcmc_defaults, eval)

    if (!is.null(mcmc_options)) {
        mcmc_resolved <- utils::modifyList(mcmc_defaults, mcmc_options)
        mcmc <- do.call(mrbayes_mcmc_cmd, mcmc_options)
    } else {
        mcmc_resolved <- NULL
        mcmc <- ""
        cli::cli_alert_warning("MCMC option is empty.")
    }

    # 2. Resolve Partition settings (with implicit single-locus fallback)
    implicit_single_locus <- FALSE
    if (partition) {
        if (is.null(loci_length)) {
            implicit_single_locus <- TRUE
            loci_length <- n_sites
            if (is.null(loci_name)) {
                loci_name <- "locus_1"
            }
            cli::cli_alert_info(
                "{.var partition = TRUE} with {.var loci_length = NULL}: implicitly treating the full alignment ({n_sites} sites) as a single locus ({.val {loci_name}})."
            )
        } else if (is.null(loci_name)) {
            loci_name <- paste0("locus_", seq_along(loci_length))
        }
        partition_arg <- mrbayes_partition_cmd(loci_length, loci_name, protein_coding_loci)
    } else {
        partition_arg <- ""
    }

    # 3. Resolve lset, prset, sum
    if (purrr::pluck_depth(lset_options) == 3) {
        lset <- purrr::map_chr(lset_options, ~ do.call(mrbayes_lset_cmd, .x))
    } else if (purrr::pluck_depth(lset_options) == 2) {
        lset <- do.call(mrbayes_lset_cmd, lset_options)
    } else {
        cli::cli_abort("{.var lset_options} must be a named list or a list of named lists.")
    }

    if (purrr::pluck_depth(prset_options) == 3) {
        prset <- purrr::map_chr(prset_options, ~ do.call(mrbayes_prset_cmd, .x))
    } else if (purrr::pluck_depth(prset_options) == 2) {
        prset <- do.call(mrbayes_prset_cmd, prset_options)
    } else if (is.null(prset_options)) {
        prset <- ""
    }

    if (purrr::pluck_depth(sum_options) == 3) {
        sum_cmd <- purrr::map_chr(sum_options, ~ do.call(mrbayes_sum_cmd, .x))
    } else if (purrr::pluck_depth(sum_options) == 2) {
        sum_cmd <- do.call(mrbayes_sum_cmd, sum_options)
    } else if (is.null(sum_options)) {
        sum_cmd <- mrbayes_sum_cmd()
    }

    # 4. Resolve extra commands passed via ...
    extra_dots <- list(...)
    extra_cmds <- purrr::map_chr(extra_dots, function(item) {
        if (is.character(item)) {
            paste(item, collapse = "\n")
        } else if (is.list(item)) {
            do.call(mrbayes_cmd, item)
        } else {
            cli::cli_abort("Additional arguments in {.var ...} must be character strings or named lists for {.fn mrbayes_cmd}.")
        }
    })

    # Assemble block (Partition -> lset -> prset -> extra_cmds -> mcmc -> sum)
    arg_ls <- list(
        if (partition) partition_arg else NULL,
        lset,
        prset,
        extra_cmds,
        mcmc,
        sum_cmd
    )
    mb_block_str <- do.call(mrbayes_block, purrr::compact(arg_ls))

    # 5. Sanitize names and construct LUT
    orig_names <- if (is.matrix(alignment)) rownames(alignment) else names(alignment)
    safe_names <- zhutilsr::safe_name(orig_names)

    taxon_lut <- data.frame(
        original_name = orig_names,
        safe_name = safe_names,
        modified = orig_names != safe_names,
        stringsAsFactors = FALSE
    )

    if (is.matrix(alignment)) {
        rownames(alignment) <- safe_names
    } else {
        names(alignment) <- safe_names
    }

    # 6. Write output files
    dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
    file_output_path <- ifelse(
        stringr::str_detect(output_path, "\\.nexus$"),
        output_path,
        paste0(output_path, ".nexus")
    )

    ape::write.nexus.data(alignment, file_output_path, interleaved = FALSE)
    write(mb_block_str, file_output_path, append = TRUE)

    # 7. Build comprehensive summary object
    summary_obj <- structure(
        list(
            files = list(
                nexus_path = normalizePath(file_output_path, mustWork = FALSE),
                output_dir = normalizePath(dirname(file_output_path), mustWork = FALSE),
                file_size_bytes = file.info(file_output_path)$size
            ),
            alignment = list(
                class = class(alignment),
                n_taxa = n_taxa,
                n_sites = n_sites,
                dimensions = c(taxa = n_taxa, sites = n_sites)
            ),
            taxon_lut = taxon_lut,
            settings = list(
                partition = list(
                    enabled = partition,
                    implicit_single_locus = implicit_single_locus,
                    loci_name = if (partition) loci_name else NULL,
                    loci_length = if (partition) loci_length else NULL,
                    protein_coding_loci = if (partition) protein_coding_loci else NULL
                ),
                lset = lset_options,
                prset = prset_options,
                mcmc = list(
                    user_supplied = mcmc_options,
                    resolved = mcmc_resolved
                ),
                sum = sum_options,
                extra_commands = extra_dots
            ),
            commands = list(
                partition = if (partition) partition_arg else NULL,
                lset = lset,
                prset = if (nzchar(prset)) prset else NULL,
                extra = if (length(extra_cmds) > 0) extra_cmds else NULL,
                mcmc = if (nzchar(mcmc)) mcmc else NULL,
                sum = sum_cmd,
                full_block = mb_block_str
            ),
            system_info = list(
                timestamp = Sys.time(),
                user = Sys.info()[["user"]],
                nodename = Sys.info()[["nodename"]],
                os = paste(Sys.info()[["sysname"]], Sys.info()[["release"]]),
                r_version = R.version.string,
                ape_version = as.character(utils::packageVersion("ape")),
                working_dir = getwd()
            )
        ),
        class = c("mrbayes_nexus_summary", "list")
    )

    return(summary_obj)
}

#' Print Method for MrBayes NEXUS Summary
#'
#' @param x An object of class `"mrbayes_nexus_summary"`.
#' @param ... Further arguments passed to or from other methods.
#' @export
#' Print Method for MrBayes NEXUS Summary
#'
#' @param x An object of class `"mrbayes_nexus_summary"`.
#' @param ... Further arguments passed to or from other methods.
#' @export
print.mrbayes_nexus_summary <- function(x, ...) {
    n_mod <- sum(x$taxon_lut$modified)

    part_msg <- if (x$settings$partition$enabled) {
        if (isTRUE(x$settings$partition$implicit_single_locus)) {
            "1 locus ({.val {x$settings$partition$loci_name}}, implicit full alignment)"
        } else {
            "{length(x$settings$partition$loci_name)} loci ({length(x$settings$partition$protein_coding_loci)} protein-coding)"
        }
    } else {
        "Disabled"
    }

    lines <- cli::cli_fmt({
        cli::cli_h1("MrBayes NEXUS Preparation Summary")
        cli::cli_li("Output file: {.file {x$files$nexus_path}} ({x$files$file_size_bytes} bytes)")
        cli::cli_li("Alignment: {x$alignment$n_taxa} taxa x {x$alignment$n_sites} sites")
        cli::cli_li("Taxon LUT: {nrow(x$taxon_lut)} taxa ({n_mod} sanitized; access via {.code $taxon_lut})")
        cli::cli_li(paste0("Partitions: ", part_msg))

        if (!is.null(x$settings$mcmc$resolved)) {
            cli::cli_li("MCMC: {x$settings$mcmc$resolved$ngen} gens, {x$settings$mcmc$resolved$nruns} runs x {x$settings$mcmc$resolved$nchains} chains")
        }

        cli::cli_h2("Generated MrBayes Block")
    })

    cat(paste(lines, collapse = "\n"), "\n\n", x$commands$full_block, "\n", sep = "")
    invisible(x)
}