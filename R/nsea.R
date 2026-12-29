#' Prepare Reactome reaction network for NSEA
#'
#' Builds a gene-gene interaction network from all Reactome reaction steps
#' for a given species. Two genes are connected if they co-participate in
#' the same reaction step. The network is returned as a column-normalized
#' sparse matrix (dgCMatrix) suitable for Random Walk with Restart.
#'
#' The network is cached via `yulab.utils::with_cache()` so
#' repeated calls are fast.
#'
#' @param organism Supported organism: "human", "mouse", "rat", "yeast",
#'   "zebrafish", "fly", "celegans", etc. See `graphite::pathways()` for
#'   the full list.
#' @param directed Logical. If FALSE (default), edges are treated as
#'   undirected (reciprocal edges added).
#' @param cores Number of CPU cores used to convert Reactome pathways to
#'   reaction edges in parallel. Defaults to `getOption("mc.cores")`, or
#'   `1` (serial) if the option is unset: the conversion is fast enough
#'   (~40 s for human) that parallelizing is optional, and serial leaves
#'   the rest of the machine untouched. The per-pathway conversions are
#'   independent and pure in-memory vectorized operations (the species
#'   identifier map is loaded once up front), so wall time scales close
#'   to linearly with `cores`. On Windows, `mclapply()` falls back to
#'   serial execution regardless.
#' @return A sparse matrix (dgCMatrix) of the Reactome reaction graph.
#' @importFrom Matrix sparseMatrix
#' @importFrom AnnotationDbi columns
#' @importFrom AnnotationDbi mapIds
#' @importFrom utils getFromNamespace
#' @importFrom enrichit prepare_network
#' @export
#' @examples
#' \dontrun{
#'   net <- prepareReactomeNetwork("human")
#' }
prepareReactomeNetwork <- function(organism = "human",
                                   directed = FALSE,
                                   cores = getOption("mc.cores", 1L)) {
    cache_key <- paste0(organism, "_", directed)
    
    yulab.utils::with_cache("ReactomePA_network", cache_key, function() {
    
    if (!organism %in% names(REACTOME_ORG_MAP)) {
        stop(
            "Organism '", organism, "' is not supported. ",
            "Supported organisms: ",
            paste(names(REACTOME_ORG_MAP), collapse = ", ")
        )
    }
    
    graphite_org <- REACTOME_ORG_MAP[[organism]]
    pathways <- getFromNamespace("pathways", "graphite")
    all_pathways <- pathways(graphite_org, "reactome")
    
    if (length(all_pathways) == 0) {
        stop("No Reactome pathways found for organism '", organism, "'.")
    }
    
    # ---- one-time species identifier map (built serially, before forking) ----
    # Reactome protein edges carry UNIPROT identifiers. graphite converts
    # them to Entrez via the species OrgDb, keeping any identifier type the
    # OrgDb does not support (e.g. CHEBI) verbatim.
    map <- .reactome_uniprot_map(organism)

    # Extract raw 5-tuple reaction edges across pathways and deduplicate
    # identical (src_type, src, dest_type, dest, direction) steps shared across
    # Reactome's pathway hierarchy BEFORE 1:many UNIPROT -> Entrez expansion
    # (~83% of raw edges are hierarchy duplicates). Operating on plain character
    # vectors also avoids thousands of per-pathway data.frame rbind/rowname copies.
    n_pw <- length(all_pathways)
    n_cores <- max(1L, as.integer(cores)[1L])
    if (is.na(n_cores)) n_cores <- 1L

    if (n_cores > 1L && .Platform$OS.type != "windows" && n_pw > 1L) {
        n_chunks <- min(n_cores, n_pw)
        chunk_id <- ceiling(seq_len(n_pw) * n_chunks / n_pw)
        pw_chunks <- split(all_pathways, chunk_id)
        gc()
        chunk_res <- parallel::mclapply(pw_chunks, .extract_raw_pathway_edges, mc.cores = n_chunks)
        chunk_res <- chunk_res[!vapply(chunk_res, is.null, logical(1))]
        if (length(chunk_res) == 0L) {
            stop("No reaction edges could be extracted from Reactome pathways for '", organism, "'.")
        }
        raw_es <- list(
            src_type  = unlist(lapply(chunk_res, `[[`, "src_type"), use.names = FALSE),
            src       = unlist(lapply(chunk_res, `[[`, "src"), use.names = FALSE),
            dest_type = unlist(lapply(chunk_res, `[[`, "dest_type"), use.names = FALSE),
            dest      = unlist(lapply(chunk_res, `[[`, "dest"), use.names = FALSE),
            direction = unlist(lapply(chunk_res, `[[`, "direction"), use.names = FALSE)
        )
        raw_es <- .dedup_raw_5tuples(raw_es)
    } else {
        raw_es <- .extract_raw_pathway_edges(all_pathways)
    }

    if (is.null(raw_es) || length(raw_es$src) == 0L) {
        stop("No reaction edges could be extracted from Reactome pathways for '", organism, "'.")
    }

    # Vectorized 1:many UNIPROT -> Entrez expansion on unique raw reaction edges
    if (!is.null(map)) {
        raw_es <- .reactome_convert_vec(raw_es, "src", "src_type", map)
        if (length(raw_es$src) == 0L) {
            stop("No reaction edges could be extracted from Reactome pathways for '", organism, "'.")
        }
        raw_es <- .reactome_convert_vec(raw_es, "dest", "dest_type", map)
    }
    if (length(raw_es$src) == 0L) {
        stop("No reaction edges could be extracted from Reactome pathways for '", organism, "'.")
    }

    # Add reciprocal edges for undirected reaction steps (excluding self-loops)
    mask <- raw_es$direction == "undirected" &
        (raw_es$src_type != raw_es$dest_type | raw_es$src != raw_es$dest)
    if (any(mask)) {
        from <- c(raw_es$src, raw_es$dest[mask])
        to   <- c(raw_es$dest, raw_es$src[mask])
    } else {
        from <- raw_es$src
        to   <- raw_es$dest
    }

    edge_df <- .dedup_edge_pairs(from, to)
    if (nrow(edge_df) == 0L) {
        stop("No reaction edges could be extracted from Reactome pathways for '", organism, "'.")
    }

    # Build sparse matrix via prepare_network
    enrichit::prepare_network(edge_df, directed = directed)
    })  # end with_cache function
}

#' Deduplicate (from, to) edge pairs with a collision-free strided numeric key
#' @noRd
.dedup_edge_pairs <- function(from, to) {
    if (length(from) == 0L) {
        return(data.frame(from = character(0L), to = character(0L), stringsAsFactors = FALSE))
    }
    uniq_from <- unique(from)
    uniq_to <- unique(to)
    i <- match(from, uniq_from)
    j <- match(to, uniq_to)
    n_from <- as.double(length(uniq_from))
    n_to <- as.double(length(uniq_to))
    edge_key <- if (n_from * n_to <= 4.5e15) {
        as.double(i - 1L) * n_to + as.double(j)
    } else {
        paste(i, j, sep = "\037")
    }
    keep <- !duplicated(edge_key)
    data.frame(
        from = from[keep],
        to   = to[keep],
        stringsAsFactors = FALSE
    )
}

#' Deduplicate 5-tuple raw reaction vectors via exact integer encoding
#' @noRd
.dedup_raw_5tuples <- function(es) {
    n <- length(es$src)
    if (n <= 1L) return(es)
    u_st <- unique(es$src_type)
    u_dt <- unique(es$dest_type)
    u_dr <- unique(es$direction)
    u_nd <- unique(c(es$src, es$dest))

    i_st <- match(es$src_type, u_st)
    i_dt <- match(es$dest_type, u_dt)
    i_dr <- match(es$direction, u_dr)
    i_s  <- match(es$src, u_nd)
    i_d  <- match(es$dest, u_nd)

    n_st <- length(u_st)
    n_dt <- length(u_dt)
    n_dr <- length(u_dr)
    n_nd <- as.double(length(u_nd))
    n_meta <- as.double(n_st) * as.double(n_dt) * as.double(n_dr)

    if (n_meta * n_nd * n_nd <= 4.5e15) {
        meta_id <- ((i_st - 1L) * n_dt + (i_dt - 1L)) * n_dr + (i_dr - 1L)
        key5 <- (as.double(meta_id) * n_nd + as.double(i_s - 1L)) * n_nd + as.double(i_d)
        keep <- !duplicated(key5)
    } else {
        keep <- !duplicated(paste(i_st, i_s, i_dt, i_d, i_dr, sep = "\037"))
    }
    if (all(keep)) return(es)
    lapply(es, `[`, keep)
}

#' Extract and pre-deduplicate raw 5-column reaction vectors from a pathway list
#' @noRd
.extract_raw_pathway_edges <- function(pw_list) {
    m <- length(pw_list)
    if (m == 0L) return(NULL)
    st_l <- vector("list", m)
    s_l  <- vector("list", m)
    dt_l <- vector("list", m)
    d_l  <- vector("list", m)
    dr_l <- vector("list", m)
    has_any <- FALSE

    for (k in seq_len(m)) {
        p <- pw_list[[k]]
        e1 <- p@protEdges
        e2 <- p@protPropEdges
        n1 <- nrow(e1)
        n2 <- nrow(e2)
        if (n1 + n2 == 0L) next
        has_any <- TRUE
        if (n2 == 0L) {
            st_l[[k]] <- as.character(e1$src_type)
            s_l[[k]]  <- as.character(e1$src)
            dt_l[[k]] <- as.character(e1$dest_type)
            d_l[[k]]  <- as.character(e1$dest)
            dr_l[[k]] <- as.character(e1$direction)
        } else if (n1 == 0L) {
            st_l[[k]] <- as.character(e2$src_type)
            s_l[[k]]  <- as.character(e2$src)
            dt_l[[k]] <- as.character(e2$dest_type)
            d_l[[k]]  <- as.character(e2$dest)
            dr_l[[k]] <- as.character(e2$direction)
        } else {
            st_l[[k]] <- c(as.character(e1$src_type), as.character(e2$src_type))
            s_l[[k]]  <- c(as.character(e1$src), as.character(e2$src))
            dt_l[[k]] <- c(as.character(e1$dest_type), as.character(e2$dest_type))
            d_l[[k]]  <- c(as.character(e1$dest), as.character(e2$dest))
            dr_l[[k]] <- c(as.character(e1$direction), as.character(e2$direction))
        }
    }
    if (!has_any) return(NULL)
    raw_es <- list(
        src_type  = unlist(st_l, use.names = FALSE),
        src       = unlist(s_l, use.names = FALSE),
        dest_type = unlist(dt_l, use.names = FALSE),
        dest      = unlist(d_l, use.names = FALSE),
        direction = unlist(dr_l, use.names = FALSE)
    )
    .dedup_raw_5tuples(raw_es)
}

#' Build a UNIPROT -> Entrez lookup map for a species
#'
#' Loads the species OrgDb (as graphite would) and returns the UNIPROT ->
#' Entrez identifier map as plain vectors for fast `match()`-based lookup.
#' Returns `NULL` when the OrgDb does not support UNIPROT identifiers (in
#' that case protein identifiers are kept verbatim, exactly like graphite).
#'
#' @param organism ReactomePA organism name (see [REACTOME_ORG_MAP]).
#' @return A list with components `names`, `starts`, `ends` and `vals`, or
#'   `NULL` when the species OrgDb has no UNIPROT column.
#' @noRd
.reactome_uniprot_map <- function(organism) {
    anno_pkg <- getDb(organism)
    if (!requireNamespace(anno_pkg, quietly = TRUE)) {
        stop("The annotation package '", anno_pkg, "' is required for organism '",
             organism, "'. Please install it with BiocManager::install().")
    }
    orgdb <- get(anno_pkg, envir = asNamespace(anno_pkg))
    if (!"UNIPROT" %in% AnnotationDbi::columns(orgdb)) {
        return(NULL)
    }
    up2eg <- AnnotationDbi::mapIds(
        orgdb,
        AnnotationDbi::keys(orgdb, keytype = "UNIPROT"),
        "ENTREZID", "UNIPROT",
        multiVals = "list"
    )
    map_keys <- rep(names(up2eg), lengths(up2eg))
    map_vals <- unlist(up2eg, use.names = FALSE)
    first <- !duplicated(map_keys)
    starts <- which(first)
    list(
        names  = map_keys[first],
        starts = starts,
        ends   = c(starts[-1] - 1L, length(map_keys)),
        vals   = map_vals
    )
}

#' Convert one identifier column of a plain-vector edge list (1:many UNIPROT -> Entrez)
#' @noRd
.reactome_convert_vec <- function(es, col, type_col, map) {
    is_prot <- es[[type_col]] == "UNIPROT"
    if (!any(is_prot)) return(es)
    prot_idx <- which(is_prot)
    non_idx  <- which(!is_prot)
    pos <- match(es[[col]][prot_idx], map$names)
    has <- !is.na(pos)
    if (!any(has)) {
        return(lapply(es, `[`, non_idx))
    }
    st <- map$starts[pos[has]]
    en <- map$ends[pos[has]]
    len <- en - st + 1L
    exp_rows <- rep.int(prot_idx[has], len)
    new_vals <- map$vals[sequence(len, from = st)]
    if (length(non_idx) == 0L) {
        out <- lapply(es, `[`, exp_rows)
        out[[col]] <- new_vals
        return(out)
    }
    all_rows <- c(exp_rows, non_idx)
    out <- lapply(es, `[`, all_rows)
    out[[col]][seq_along(new_vals)] <- new_vals
    out
}

#' Network-based Reactome pathway enrichment analysis
#'
#' `nsePathway()` performs network-based set enrichment analysis (NSEA)
#' on Reactome pathways. Instead of using raw gene-level scores directly,
#' scores are propagated across the Reactome reaction graph via Random
#' Walk with Restart (RWR), and enrichment scores are computed on the
#' diffused ranking. Statistical significance is assessed with a
#' whole-pipeline permutation null (gene labels of the input scores are
#' reshuffled, the diffusion is re-run, and the enrichment scores are
#' recomputed), so the reported p-values account for the correlation
#' induced by network diffusion and control the false-positive rate.
#' This captures pathway-level signals that may be diluted in individual
#' gene-level statistics.
#'
#' The Reactome reaction network is automatically built and cached on
#' first call. Users can pre-build and pass a custom network via the
#' `network` parameter.
#'
#' @param geneList A named numeric vector of gene-level scores (e.g. log2FC).
#'   Names must be Entrez Gene IDs.
#' @param organism Supported organism. Default is "human".
#' @param mode Character, either "evidence" (default) or "signed".
#'   In "evidence" mode, all seeds are propagated once.
#'   In "signed" mode, positive and negative seeds are propagated
#'   separately and the difference is taken.
#' @param network Optional pre-built network from `prepareReactomeNetwork()`.
#'   If NULL, the network is auto-built and cached.
#' @param restart_prob Restart probability for RWR (default: 0.5).
#' @param specific_weight Logical, whether to apply gene specificity
#'   weighting (TF-IDF style). Default is FALSE.
#' @param minGSSize Minimal size of each gene set for analyzing (default: 10).
#' @param maxGSSize Maximal size of each gene set for analyzing (default: 500).
#' @param threshold Convergence threshold for RWR (default: 1e-9).
#' @param maxIter Maximal number of RWR iterations (default: 100).
#' @param nPerm Number of whole-pipeline permutations used to estimate p-values
#'   and NES (default: 1000). Each permutation reshuffles the gene labels of the
#'   input scores, re-runs the RWR diffusion over the network, and recomputes
#'   the enrichment scores, giving a null distribution that accounts for the
#'   network diffusion. The smallest estimable p-value is 1/(nPerm + 1).
#' @param seed Numeric random seed for the whole-pipeline permutation null
#'   (default: NULL uses the current R RNG state). Set a number for fully
#'   reproducible results.
#' @param verbose Print progress messages (default: TRUE).
#' @param cores Number of CPU cores passed to `prepareReactomeNetwork()`
#'   when auto-building the reaction network (default:
#'   `getOption("mc.cores", 1L)`).
#' @param ... Other arguments passed to `enrichit::nsea_gson()`.
#'
#' @return A `nseaResult` object (inherits from `gseaResult`).
#' @importClassesFrom enrichit nseaResult
#' @importClassesFrom enrichit gseaResult
#' @importFrom enrichit nsea_gson
#' @export
#' @seealso [prepareReactomeNetwork()], [enrichit::nsea()]
#' @examples
#' \dontrun{
#'   data(geneList, package = "DOSE")
#'   nsea_res <- nsePathway(geneList)
#'   head(nsea_res)
#' }
nsePathway <- function(geneList,
                       organism       = "human",
                       mode           = c("evidence", "signed"),
                       network        = NULL,
                       restart_prob   = 0.5,
                       specific_weight = FALSE,
                       minGSSize      = 10,
                       maxGSSize      = 500,
                       threshold      = 1e-9,
                       maxIter        = 100,
                       nPerm          = 1000,
                       seed           = NULL,
                       verbose        = TRUE,
                       cores          = getOption("mc.cores", 1L),
                       ...) {
    
    mode <- match.arg(mode)
    
    if (!is.numeric(geneList) || is.null(names(geneList))) {
        stop("geneList must be a named numeric vector")
    }
    
    # Build or retrieve network
    if (is.null(network)) {
        if (verbose) message("Building Reactome reaction network for ", organism, "...")
        network <- prepareReactomeNetwork(organism, cores = cores)
    }
    
    # Get GSON for gene sets
    gson <- gson_Reactome(organism)
    
    # Run NSEA via enrichit
    res <- enrichit::nsea_gson(
        geneList        = geneList,
        network         = network,
        gson            = gson,
        mode            = mode,
        p               = restart_prob,
        specific_weight = specific_weight,
        minGSSize       = minGSSize,
        maxGSSize       = maxGSSize,
        threshold       = threshold,
        maxIter         = maxIter,
        nPerm           = nPerm,
        seed            = seed,
        verbose         = verbose,
        ...
    )
    if (is.null(res)) {
        return(res)
    }
    res@organism <- organism
    res@setType <- "Reactome"
    res@keytype <- "ENTREZID"
    return(res)
}
