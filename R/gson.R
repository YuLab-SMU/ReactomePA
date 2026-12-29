#' download the latest version of Reactome and stored in a 'GSON' object
#'
#'
#' @title gson_Reactome
#' @param organism one of "human", "rat", "mouse", "celegans", "yeast", "zebrafish", "fly".
#' @return a 'GSON' object
#' @importFrom gson gson
#' @importFrom utils stack
#' @importFrom yulab.utils with_cache
#' @importMethodsFrom AnnotationDbi as.list
#' @importMethodsFrom AnnotationDbi keys
#' @importFrom reactome.db reactomeEXTID2PATHID
#' @importFrom reactome.db reactomePATHID2EXTID
#' @importFrom reactome.db reactomePATHID2NAME
#' @export
#' @examples
#' \dontrun{
#' rec_gson <- gson_Reactome("human")
#' }
#'
gson_Reactome <- function(organism = "human") {
    if (!is.character(organism) || length(organism) != 1L || is.na(organism)) {
        stop("organism must be a single character string.", call. = FALSE)
    }
    org_key <- if (identical(organism, "worm")) {
        warning("'worm' is deprecated, please use 'celegans' instead...")
        "celegans"
    } else {
        organism
    }
    prefix <- unname(REACTOME_PATH_PREFIX[org_key])
    if (is.na(prefix)) {
        stop(
            "Organism '", organism, "' is not available in reactome.db. ",
            "Supported organisms: ",
            paste(names(REACTOME_PATH_PREFIX), collapse = ", "),
            call. = FALSE
        )
    }

    yulab.utils::with_cache("ReactomePA", org_key, function() {
        orgdb <- .load_reactome_orgdb(org_key)
        ALLEG <- unique(as.character(AnnotationDbi::keys(orgdb, keytype = "ENTREZID")))
        ALLEG <- ALLEG[!is.na(ALLEG) & nzchar(ALLEG)]

        conn <- reactome.db::reactome_dbconn()
        like_pat <- paste0(prefix, "-%")
        p2g <- DBI::dbGetQuery(
            conn,
            "SELECT DB_ID AS gsid, gene_id AS gene FROM pathway2gene WHERE DB_ID LIKE ?",
            params = list(like_pat)
        )
        p2n <- DBI::dbGetQuery(
            conn,
            "SELECT DB_ID AS gsid, path_name AS name FROM pathway2name WHERE DB_ID LIKE ?",
            params = list(like_pat)
        )

        # Clean, filter to organism Entrez keys, and deduplicate (gsid, gene) pairs
        p2g$gsid <- as.character(p2g$gsid)
        p2g$gene <- as.character(p2g$gene)
        keep_g <- !is.na(p2g$gsid) & nzchar(p2g$gsid) &
            !is.na(p2g$gene) & nzchar(p2g$gene) &
            (p2g$gene %in% ALLEG)
        p2g <- p2g[keep_g, , drop = FALSE]

        p2n$gsid <- as.character(p2n$gsid)
        p2n$name <- as.character(p2n$name)
        p2n <- p2n[!is.na(p2n$gsid) & nzchar(p2n$gsid) & !duplicated(p2n$gsid), , drop = FALSE]
        p2n$name <- sub("^[^:]+:\\s+", "", p2n$name)

        # Align: keep only pathways with both name and gene annotation
        common_ids <- intersect(unique(p2g$gsid), p2n$gsid)
        gsid2gene <- p2g[p2g$gsid %in% common_ids, , drop = FALSE]
        gsid2gene <- gsid2gene[!duplicated(paste(gsid2gene$gsid, gsid2gene$gene, sep = "\037")), , drop = FALSE]
        rownames(gsid2gene) <- NULL

        gsid2name <- p2n[p2n$gsid %in% common_ids, , drop = FALSE]
        rownames(gsid2name) <- NULL

        # Metadata
        m <- AnnotationDbi::metadata(reactome.db::reactome.db)
        version <- paste(
            "Version: ",
            m$value[m$name == "DBSCHEMAVERSION"],
            "; Source date: ",
            m$value[m$name == "SOURCEDATE"],
            sep = ""
        )
        info <- paste("Source url: ", m$value[m$name == "SOURCEURL"], sep = "")

        gson(
            gsid2gene = gsid2gene,
            gsid2name = gsid2name,
            gene2name = NULL,
            schema_version = "1.0",
            species = org_key,
            gsname = "reactome pathway",
            version = version,
            accessed_date = as.character(Sys.Date()),
            keytype = "ENTREZID",
            urlpattern = NULL,
            info = info
        )
    })
}
