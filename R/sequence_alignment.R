#' Align Sequences Using MAFFT
#'
#' @param input Character. Path to input FASTA file.
#' @param output Character. Path to output aligned FASTA file.
#' @param browse Logical. If `TRUE`, opens the resulting alignment in a browser via
#'   [DECIPHER::BrowseSeqs()]. Default is `TRUE`.
#' @param args Character vector or `NULL`. Additional CLI arguments passed to `mafft`.
#'   Default is `NULL`.
#'
#' @return Invisibly returns the integer exit status code from `system2("mafft", ...)`.
#' @family alignment
#' @export
mafft <- function(
    input,
    output,
    browse = TRUE,
    args = NULL
) {
    mafft.err <- tempfile("maffterr", fileext = ".txt")
    on.exit(unlink(mafft.err), add = TRUE)

    status_code <- system2(
        command = "mafft",
        args = c("--auto", "--quiet", input, args), # Separated flags
        stdout = output,                      # Output to file
        stderr = mafft.err                       # Errors to file (fixes the R warning)
    )

    # 3. Check the integer status code directly
    if (status_code != 0) {
        # Read the error log back into R to show the user
        err_msg <- paste(readLines(mafft.err), collapse = "\n")
        stop("MAFFT failed with exit status: ", status_code, 
            "\nMAFFT Error log:\n", err_msg)
    }

    if (browse) {
        DECIPHER::BrowseSeqs(Biostrings::readDNAStringSet(output))
    }

    return(invisible(status_code))
}

#' Polish Sequence Alignment
#'
#' @description
#' `r lifecycle::badge("deprecated")`
#' Deprecated in version `0.0.1.9001` because alignment polishing in DNA barcoding is better
#' performed manually with visual inspection.
#' 
#' @param aln A `DNAbin` alignment object.
#' @param verbose Logical. Whether to print status messages via `cli`. Default is `TRUE`.
#'
#' @return A `DNAbin` object containing the polished alignment.
#' @family alignment
#' @export
polish_alignment <- function(
    aln,
    verbose = T
) {
    lifecycle::deprecate_warn(
        when = "0.0.1.9001",
        what = "polish_alignment()"
    )
    aln_mat <- do.call(rbind, as.character(aln))

    # insertions
    col_gap_freqs <- colMeans(aln_mat == "-")
    is_insertion_col <- col_gap_freqs >= 0.75
    ins_rle <- rle(is_insertion_col) # isertion width check
    ins_invalid <- ins_rle$values == TRUE & (ins_rle$lengths %% 3 != 0)
    ins_invalid_cols <- rep(ins_invalid, ins_rle$lengths) # to column indices
    aln_mat[, ins_invalid_cols] <- "-" # erase

    # report
    if (verbose) {
        if (any(ins_invalid)) {
            cli::cli_alert_danger(
                "There were frame-shifting insertions at alignment pos {paste(which(ins_invalid_cols), sep = ', ')}. Insertions are deleted."
            )
        }
    }

    # deletions
    find_invalid_gaps <- function(seq_row) {
        del_r <- rle(seq_row == "-")
        del_invalid <- del_r$values == TRUE & (del_r$lengths %% 3 != 0)
        
        if (del_r$values[1] == TRUE) del_invalid[1] <- FALSE # head
        if (tail(del_r$values, 1) == TRUE) del_invalid[length(del_invalid)] <- FALSE # tail
        
        return(rep(del_invalid, del_r$lengths))
    }

    del_invalid_cols <- t(apply(aln_mat, 1, find_invalid_gaps))

    # col consensus
    get_consensus <- function(col) {
        # all gaps
        bases <- col[col != "-"]
        if (length(bases) == 0) return("-")
        
        tbl <- table(bases)
        top_base <- names(tbl)[which.max(tbl)]
        top_freq <- max(tbl) / length(bases)
        
        # 75% threshold for consensus
        if (top_freq >= 0.75) return(top_base) else return("N")
    }
    col_consensus <- apply(aln_mat, 2, get_consensus)

    # guess invalid deletions
    aln_mat[del_invalid_cols] <- col_consensus[col(aln_mat)][del_invalid_cols]

    # clean
    all_gap_cols <- colMeans(aln_mat == "-") == 1
    aln_mat_clean <- aln_mat[, !all_gap_cols]

    if (verbose) {
        if (any(del_invalid_cols)) {
            cli::cli_alert_danger(
                "There were frame-shifting deletions at alignment pos {paste(which(del_invalid_cols), sep = ', ')}. Deletions are guessed with alignment consensus when >75% of the sequences agree on one, or left as `N` when no consensus could be agreed."
            )
        }
    }

    if (verbose) {
        if (all(!ins_invalid_cols, !del_invalid_cols)) {
            cli::cli_alert_success("No frame-shifting indel found. Your alignment is clean.")
        }
    }

    polished_alignment <- Biostrings::DNAStringSet(apply(aln_mat_clean, 1, paste, collapse="")) %>% ape::as.DNAbin()
    names(polished_alignment) <- names(aln)
    return(polished_alignment)
}

#' Visually Compare Original and Polished Alignments with MAFFT
#'
#' @param aln.old A `DNAbin` alignment object before polishing.
#' @param aln.clean A `DNAbin` alignment object after polishing.
#'
#' @return Invisibly returns the combined re-aligned sequences as a `DNAbin` object.
#' @family alignment
#' @export
check_polish <- function(
    aln.old,
    aln.clean 
) {
    names(aln.clean) <- names(aln.clean) %>% paste0(., "_clean")
    aln.comb <- c(aln.old, aln.clean)
    aln.comb <- aln.comb[names(aln.comb) %>% order()] # order by name for compare

    # 1. Create temp files for input, output, AND errors
    mafft.in <- tempfile("mafftin", fileext = ".fasta")
    mafft.out <- tempfile("mafftout", fileext = ".fasta")
    mafft.err <- tempfile("maffterr", fileext = ".txt")
    
    # Clean up all three files on exit
    on.exit(unlink(c(mafft.in, mafft.out, mafft.err)), add = TRUE)

    ape::write.FASTA(aln.comb, mafft.in)

    cli::cli_alert_info("MAFFT running ... this might take a few moment")
    # 2. Execute system2 with separated args and pure file redirection
    status_code <- system2(
        command = "mafft",
        args = c("--auto", "--quiet", mafft.in), # Separated flags
        stdout = mafft.out,                      # Output to file
        stderr = mafft.err                       # Errors to file (fixes the R warning)
    )

    # 3. Check the integer status code directly
    if (status_code != 0) {
        # Read the error log back into R to show the user
        err_msg <- paste(readLines(mafft.err), collapse = "\n")
        stop("MAFFT failed with exit status: ", status_code, 
            "\nMAFFT Error log:\n", err_msg)
    }

    # 4. Process results
    aln.check <- Biostrings::readDNAStringSet(mafft.out)
    DECIPHER::BrowseSeqs(aln.check)
    return(invisible(ape::as.DNAbin(aln.check)))
}

#' Check Stop Codons and Reading Frames in a Protein-Coding Alignment
#'
#' @param aln A named `DNAbin` object.
#' @param code Integer or character. Genetic code passed to `code` in [ape::trans()].
#' @param alignment Logical. Whether the input `aln` is actually an alignment or unaligned contigs. If set to `TRUE`, gaps at the start and end of the sequences are not trimmed, and it performs additional test assuming that all sequence share the same stop-codon free reading frame. 
#' @param verbose Logical. Whether to print status messages via `cli`. Default is `TRUE`.
#'
#' @return Invisibly returns a named list with elements `raw`, `tbl`, and `result`.
#' @family alignment
#' @export
codon_summary <- function(
    aln, 
    code,
    alignment = FALSE,
    verbose = TRUE
) {
    contig_names <- names(aln)
    stopcodon.summary <- contig_names %>% purrr::map(\(seqname) {
        seq <- aln[seqname]
    
        # Clean gaps only if input is unaligned contigs
        if (!alignment) {
            gaps <- unlist(as.character(seq)) == "-"
            seq[[1]] <- seq[[1]][!gaps]
        }
    
        # Summary init
        trans <- data.frame(
            stopcodon = TRUE,
            count = 1L,
            loc = 1L
        )
    
        headtrim <- -1L
        seqsc <- seq
    
        # Only allow 5' head-trimming when sequences are unaligned;
        # for alignments, evaluate all sequences from the exact same column 1.
        keep_checking <- TRUE
        while (
            keep_checking &&
            any(trans$stopcodon, na.rm = TRUE) &&
            any(trans$count == 1, na.rm = TRUE) &&
            any(purrr::discard(trans$loc, is.na) <= 3)
        ) {
            trans <- purrr::map_dfr(1:3, \(i) {
                seq_len <- length(seqsc[[1]])
                usable_len <- seq_len - ((seq_len - i + 1) %% 3)
                
                if (usable_len < i) {
                    return(data.frame(
                        seq = seqname,
                        frame = i,
                        stopcodon = NA,
                        count = 0L,
                        loc = NA_integer_
                    ))
                }
                
                seq_trimmed <- seqsc
                seq_trimmed[[1]] <- seqsc[[1]][i:usable_len]
                
                aa <- ape::trans(seq_trimmed, code = code, codonstart = 1)
                stopcodon <- unlist(as.character(aa)) == "*"
                stopcodon.res <- any(stopcodon)
                count <- sum(stopcodon)
                loc <- which(stopcodon)
                loc_first <- if (length(loc) == 0) NA_integer_ else loc[[1]]
                
                data.frame(
                    seq = seqname, 
                    frame = i, 
                    stopcodon = stopcodon.res, 
                    count = count, 
                    loc = loc_first
                )
            }) %>% tibble::remove_rownames()
    
            seqsc[[1]] <- seqsc[[1]][-(1:3)]
            headtrim <- headtrim + 1L
            
            if (alignment) keep_checking <- FALSE
        }
    
        return(list(summary = trans, headtrim_step = headtrim, seq = seq))
    })
    
    stopcodon.summary.tbl <- purrr::map_dfr(stopcodon.summary, \(x) x$summary)

    stopcodon.summary.res <- stopcodon.summary.tbl %>% 
        dplyr::group_by(seq) %>% 
        dplyr::group_map(~ {
            has_stopcodon <- !any(.x$stopcodon == FALSE, na.rm = TRUE)
            frame_clean <- .x %>% 
                dplyr::filter(!is.na(stopcodon), stopcodon == FALSE) %>% 
                dplyr::pull(frame)
            
            frame_code <- rep(FALSE, 3)
            frame_code[frame_clean] <- TRUE

            data.frame(
                seq = .y[[1, 1]], 
                stopcodon = has_stopcodon, 
                frame_code = zhutilsr::.bitencode(frame_code)
            )
        }) %>% 
        dplyr::bind_rows()

    trim.scheme <- stopcodon.summary %>% purrr::map_dfr(\(x) {
        clean_frames <- x$summary %>% dplyr::filter(!is.na(stopcodon), !stopcodon)
        if (nrow(clean_frames) == 0) {
            return(data.frame(seq = x$summary[1, 1], trim_bp = NA_real_))
        }
        frame <- clean_frames$frame[1]
        trimbp <- x$headtrim_step * 3 + frame - 1
        data.frame(seq = x$summary[1, 1], trim_bp = trimbp)
    })

    stopcodon.summary.res <- dplyr::left_join(stopcodon.summary.res, trim.scheme, by = "seq")

    passing_seqs <- stopcodon.summary.tbl %>% 
        dplyr::filter(!is.na(stopcodon), !stopcodon) %>% 
        dplyr::pull(seq)

    if (all(contig_names %in% passing_seqs)) {
        fail <- NULL
        if (verbose) {
            cli::cli_alert_success("All contigs have a reading frame without a stop codon.")
        }
    } else {
        fail <- contig_names[!contig_names %in% passing_seqs]
        if (verbose) {
            cli::cli_alert_warning("Contigs {paste(fail, collapse = ', ')} contain stop codons in all three reading frames. Check direction.")
        }
    }

    if (alignment && verbose && is.null(fail)) {
        frame_counts <- stopcodon.summary.tbl %>% 
            dplyr::select(seq, frame, stopcodon) %>% 
            tidyr::pivot_wider(names_from = frame, values_from = stopcodon, names_prefix = "frame_") %>% 
            dplyr::summarise(
                dplyr::across(dplyr::starts_with("frame_"), ~ sum(.x, na.rm = TRUE))
            ) %>% 
            unlist()
        
        if (0 %in% frame_counts) {
            shared_frames <- which(frame_counts == 0)
            cli::cli_alert_success("Alignment check: all contigs share stop-codon-free reading frame {paste(shared_frames, collapse = '/')}.")
        } else {
            sc_count_min <- which.min(frame_counts)
            problematic <- stopcodon.summary.tbl %>% 
                dplyr::filter(frame == sc_count_min, stopcodon) %>% 
                dplyr::pull(seq)
            cli::cli_alert_warning("Alignment check: contigs do not share a stop-codon-free reading frame. Frame {sc_count_min} is clean for most sequences, except: {paste(problematic, collapse = ', ')}.")
        }
    }

    if (verbose) {
        cli::cli_alert_info("Codon check completed. You can access summaries by `.$raw`, `.$tbl`, or `.$result`.")
    }

    return(invisible(list(
        raw = stopcodon.summary, 
        tbl = stopcodon.summary.tbl, 
        result = stopcodon.summary.res
    )))
}

#' Remove Empty Columns from an Alignment
#'
#' @description 
#' Scans a `DNAbin` alignment and removes any columns (positions) where 
#' all sequences consist entirely of specified target characters, such as gaps (`-`), 
#' ambiguous bases (`N`), or missing data (`?`).
#'
#' @param x A `DNAbin` object (matrix, list, or vector). If provided as a list, 
#'   all sequences must have the same length.
#' @param chars Character vector specifying which bases should be treated as "empty". 
#'   Defaults to `c("-", "n", "?")` (case-insensitive).
#'
#' @return A `DNAbin` object of the same structure as `x` with empty columns removed.
#' @family alignment
#' @export
trim_empty_columns <- function(x, chars = c("-", "n", "?")) {
    
    # 1. Type verification
    if (!inherits(x, "DNAbin")) {
        stop("Input must be a 'DNAbin' object.")
    }
    
    # 2. Check structure and enforce equal lengths (alignment requirement)
    was_list <- FALSE
    if (is.list(x)) {
        lens <- lengths(x)
        if (length(unique(lens)) > 1) {
            stop(
                "Cannot extract columns from sequences of different lengths. ",
                "Please align the sequences first or ensure they are padded to the same length."
            )
        }
        x_mat <- as.matrix(x)
        was_list <- TRUE
    } else if (is.matrix(x)) {
        x_mat <- x
    } else {
        # Fallback for single vectors (1D)
        x_mat <- as.matrix(x)
    }
    
    # 3. Convert user characters into ape's internal raw byte format
    # This prevents the need to run as.character() on a massive alignment matrix
    target_raw <- as.vector(ape::as.DNAbin(matrix(tolower(chars), nrow = 1)))
    
    # 4. Identify matching elements across the entire matrix (returns flat logical vector)
    match_logical <- x_mat %in% target_raw
    
    # Reshape back into matrix form
    match_mat <- matrix(match_logical, nrow = nrow(x_mat), ncol = ncol(x_mat))
    
    # 5. Identify columns where ALL elements are TRUE (i.e., colSum equals number of rows)
    col_is_empty <- colSums(match_mat) == nrow(x_mat)
    
    # 6. Keep only columns that are NOT entirely empty
    res_mat <- x_mat[, !col_is_empty, drop = FALSE]
    class(res_mat) <- "DNAbin"
    
    # 7. Return in the same format the user provided
    if (was_list) {
        return(as.list(res_mat))
    }
    
    return(res_mat)
}