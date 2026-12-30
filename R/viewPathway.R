#' view reactome pathway
#'
#' plotting reactome pathway
#' @title viewPathway
#' @param pathName pathway Name
#' @param organism supported organism
#' @param readable logical
#' @param foldChange fold change
#' @param keyType keyType of gene ID (i.e. names of foldChange, if available)
#' @param layout Network layout passed to `ggtangle::ggplot()`. An igraph or
#'   ggtangle layout name (e.g. "kk", "nicely", "circular") or a layout
#'   function. Default is "kk".
## @importFrom graphite pathways
#' @importFrom graphite convertIdentifiers
#' @importFrom graphite pathwayGraph
#' @importFrom igraph graph_from_graphnel
#' @importFrom igraph as.undirected
#' @importFrom igraph V<-
#' @importFrom enrichit EXTID2NAME
#' @importFrom ggtangle ggplot geom_edge
#' @importFrom ggplot2 aes
#' @importFrom ggplot2 geom_point
#' @importFrom utils getFromNamespace
#' @importFrom ggplot2 scale_color_continuous
#' @importFrom ggplot2 scale_size
#' @importFrom ggplot2 theme_void
#' @importFrom ggrepel geom_text_repel
#' @return plot
#' @export
#' @author Yu Guangchuang
viewPathway <- function(pathName,
                        organism="human",
                        readable=TRUE,
                        foldChange=NULL,
                        keyType = "ENTREZID",
                        layout = "kk"){

    if (!organism %in% names(REACTOME_ORG_MAP)) {
        stop(
            sprintf(
                "organism '%s' is not supported. Supported organisms: %s",
                organism,
                paste(names(REACTOME_ORG_MAP), collapse = ", ")
            ),
            call. = FALSE
        )
    }

    pathways <- getFromNamespace("pathways", "graphite")
    p <- pathways(REACTOME_ORG_MAP[[organism]], 'reactome')[[pathName]]
    if (is.null(p)) {
        stop(
            sprintf("Pathway '%s' was not found for organism '%s'.", pathName, organism),
            call. = FALSE
        )
    }

    if (readable) {
        p <- convertIdentifiers(p, "symbol")
        if (!is.null(foldChange)) {
            if (is.null(names(foldChange)) || any(duplicated(names(foldChange)))) {
                stop("foldChange must have unique non-NULL gene ID names.", call. = FALSE)
            }
            OrgDb <- .load_reactome_orgdb(organism)
            mapped_names <- EXTID2NAME(OrgDb, names(foldChange), keyType)
            names(foldChange) <- unname(mapped_names[names(foldChange)])
        }
    } else {
        p <- convertIdentifiers(p, "entrez")
    }

    g <- pathwayGraph(p)
    gg <- graph_from_graphnel(g)
    gg <- as.undirected(gg)
    gg <- setting.graph.attributes(gg)
    V(gg)$name <- sub("[^:]+:", "", V(gg)$name)

    if (!is.null(foldChange)) {
        fc <- as.numeric(as.character(foldChange[V(gg)$name]))
        V(gg)$foldChange <- fc
        ggplot(gg, layout = layout) +
            geom_edge(alpha = .8, colour = 'darkgrey') +
            geom_point(aes(color = foldChange, size = size)) +
            scale_color_continuous(low = "red", high = "blue", name = "fold change", na.value = "#E5C494") +
            geom_text_repel(aes(label = name)) +
            scale_size(guide = "none") +
            theme_void()
    } else {
        ggplot(gg, layout = layout) +
            geom_edge(alpha = .8, colour = 'darkgrey') +
            geom_point(aes(size = size), color = "#B3B3B3") +
            geom_text_repel(aes(label = name)) +
            scale_size(guide = "none") +
            theme_void()
    }
}


#' @importFrom igraph V
#' @importFrom igraph V<-
#' @importFrom igraph E
#' @importFrom igraph E<-
setting.graph.attributes <- function(g, node.size=8,
                                     node.color="#B3B3B3",
                                     edge.width=2,
                                     edge.color="#8DA0CB") {
    V(g)$size <- node.size
    V(g)$color <- node.color
    V(g)$label <- V(g)$name

    E(g)$width <- edge.width
    E(g)$color <- edge.color

    return(g)
}
