#' Calculate haplotype network 
#' @param aln A DNAStringSet object (use {Biostrings} package)
#' @param metadata data.frame. Row names must be available and filled with the same sequences name as in `aln`.
#' @param group_col Character of length 1. Quoted column name in metadata used to for coloring the pizza (pie) slices in haplotype network. 
#' @export
prepare_hapnet <- function(aln, metadata, group_col) {
    hapRes <- geneHapR::seqs2hap(seqs = aln, na_drop = F)
    hap <- geneHapR::as.haplotype(hapRes)
    hapsum <- geneHapR::hap_summary(hapRes)

    hapnet <- geneHapR::get_hapNet(hapsum, metadata, group_col)
    hapGroup <- attr(hapnet, "hapGroup")

    hapGroup.df <- as.data.frame(matrix(hapGroup, dim(hapGroup)[1], dim(hapGroup)[2])) 
    GroupNames <- colnames(hapGroup)
    colnames(hapGroup.df) <- GroupNames

    # Extract haplotype in edge list
    hapnet.Elist <- matrix(hapnet, dim(hapnet)[1], dim(hapnet)[2]) %>% 
        `colnames<-`(c("V1", "V2", "step", "Prob")) %>%
        as.data.frame() 

    g_obj <- tidygraph::tbl_graph(edges = as.data.frame(hapnet.Elist), nodes = hapGroup.df, directed = F) %>%
        tidygraph::activate(nodes) %>%
        dplyr::mutate(
            freq = attr(hapnet, "freq"), 
            id = unique(names(attr(hapsum, "hap2acc")))
        )

    attr(g_obj, "group_vars") <- GroupNames

    return(g_obj)
}