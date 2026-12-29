#' mapping organism name to annotationDb package name
#'
#'
#' @title getDb
#' @param organism one of supported organism
#' @return annotationDb name
#' @author Yu Guangchuang
getDb <- function(organism) {
    if (!is.character(organism) || length(organism) != 1L || is.na(organism)) {
        return(NULL)
    }
    if (organism == "worm") {
        organism = "celegans"
        warning("'worm' is deprecated, please use 'celegans' instead...")
    }
    
    annoDb <- switch(organism,
                     anopheles   = "org.Ag.eg.db",
                     arabidopsis = "org.At.tair.db",
                     bovine      = "org.Bt.eg.db",
                     canine      = "org.Cf.eg.db",
                     celegans    = "org.Ce.eg.db",
                     chicken     = "org.Gg.eg.db",
                     chimp       = "org.Pt.eg.db",
                     coelicolor  = "org.Sco.eg.db", 
                     ecolik12    = "org.EcK12.eg.db",
                     ecsakai     = "org.EcSakai.eg.db",
                     fly         = "org.Dm.eg.db",
                     gondii      = "org.Tgondii.eg.db",
                     human       = "org.Hs.eg.db",
                     malaria     = "org.Pf.plasmo.db",
                     mouse       = "org.Mm.eg.db",
                     pig         = "org.Ss.eg.db",
                     rat         = "org.Rn.eg.db",
                     rhesus      = "org.Mmu.eg.db",
                     xenopus     = "org.Xl.eg.db",
                     yeast       = "org.Sc.sgd.db",
                     zebrafish   = "org.Dr.eg.db",
                     )
    return(annoDb)
}

#' Reactome species name to graphite organism name mapping
#'
#' Maps common organism names (e.g. "human", "mouse") to the
#' organism names expected by `graphite::pathways()`.
#'
#' @keywords internal
REACTOME_ORG_MAP <- list(
    arabidopsis = "athaliana",
    bovine      = "btaurus",
    canine      = "cfamiliaris",
    chicken     = "ggallus",
    ecolik12    = "ecoli",
    fly         = "dmelanogaster",
    human       = "hsapiens",
    mouse       = "mmusculus",
    pig         = "sscrofa",
    rat         = "rnorvegicus",
    celegans    = "celegans",
    xenopus     = "xlaevis",
    yeast       = "scerevisiae",
    zebrafish   = "drerio"
)

#' Reactome species name to reactome.db pathway ID prefix mapping
#'
#' Note: `arabidopsis` (R-ATH) and `ecolik12` (R-ECO) are not present in
#' `reactome.db`'s `pathway2gene` table.
#'
#' @keywords internal
REACTOME_PATH_PREFIX <- c(
    human     = "R-HSA",
    mouse     = "R-MMU",
    rat       = "R-RNO",
    celegans  = "R-CEL",
    yeast     = "R-SCE",
    zebrafish = "R-DRE",
    fly       = "R-DME",
    bovine    = "R-BTA",
    canine    = "R-CFA",
    chicken   = "R-GGA",
    pig       = "R-SSC",
    xenopus   = "R-XTR"
)

#' Safely load an organism's OrgDb object without mutating the search path
#'
#' @param organism Supported organism name.
#' @return An `OrgDb` object.
#' @noRd
.load_reactome_orgdb <- function(organism) {
    anno_pkg <- getDb(organism)
    if (is.null(anno_pkg)) {
        stop(
            "Organism '", organism, "' is not supported by ReactomePA.",
            call. = FALSE
        )
    }
    if (!requireNamespace(anno_pkg, quietly = TRUE)) {
        stop(
            "The annotation package '", anno_pkg, "' is required for organism '",
            organism, "'. Please install it with BiocManager::install('",
            anno_pkg, "').",
            call. = FALSE
        )
    }
    get(anno_pkg, envir = asNamespace(anno_pkg))
}