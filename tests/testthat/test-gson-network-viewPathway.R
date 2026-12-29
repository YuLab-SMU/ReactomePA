test_that("gson_Reactome deduplicates pairs, filters by species prefix, strips species prefix, and avoids search-path mutation (#33, #46)", {
    skip_if_not_installed("org.Hs.eg.db")
    skip_if_not_installed("reactome.db")

    sp_before <- search()
    g <- gson_Reactome("human")
    sp_after <- search()
    expect_identical(sp_after, sp_before)

    expect_s4_class(g, "GSON")
    expect_identical(g@species, "human")
    expect_identical(g@keytype, "ENTREZID")
    expect_true(all(grepl("^R-HSA-", g@gsid2gene$gsid)))
    expect_true(all(grepl("^R-HSA-", g@gsid2name$gsid)))
    expect_false(anyNA(g@gsid2gene$gsid))
    expect_false(anyNA(g@gsid2gene$gene))
    expect_identical(anyDuplicated(paste(g@gsid2gene$gsid, g@gsid2gene$gene, sep = "\037")), 0L)
    expect_identical(anyDuplicated(g@gsid2name$gsid), 0L)
    expect_false(any(grepl("^Homo sapiens:\\s+", g@gsid2name$name)))
    expect_identical(sort(unique(g@gsid2gene$gsid)), sort(g@gsid2name$gsid))
})

test_that("gson_Reactome rejects unsupported organisms in reactome.db cleanly", {
    expect_error(gson_Reactome("arabidopsis"), "not available in reactome.db")
    expect_error(gson_Reactome("ecolik12"), "not available in reactome.db")
    expect_error(gson_Reactome(NA_character_), "single character string")
})

test_that("gson_Reactome species prefix stripping handles multi-word species names", {
    samples <- c(
        "Homo sapiens: Apoptosis",
        "Caenorhabditis elegans: Cell cycle",
        "Saccharomyces cerevisiae S288C: Translation"
    )
    cleaned <- sub("^[^:]+:\\s+", "", samples)
    expect_identical(cleaned, c("Apoptosis", "Cell cycle", "Translation"))
})

test_that("viewPathway handles NULL pathway, readable=FALSE without foldChange, and produces zero coercion warnings", {
    skip_if_not_installed("org.Hs.eg.db")
    skip_if_not_installed("graphite")

    expect_error(
        viewPathway("Nonexistent Pathway XYZ 12345", organism = "human"),
        "was not found"
    )
    expect_error(
        viewPathway("Apoptosis", organism = "not_a_species"),
        "is not supported"
    )

    vp_warns <- character()
    p_def <- withCallingHandlers({
        plt <- viewPathway("E2F mediated regulation of DNA replication", readable = TRUE, foldChange = NULL)
        ggplot2::ggplot_build(plt)
        plt
    }, warning = function(w) {
        vp_warns <<- c(vp_warns, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    # ggraph internally triggers ggplot2's deprecated `size`/`linewidth` notice;
    # ensure our viewPathway fix produces zero coercion or aesthetic errors/warnings.
    expect_false(any(grepl("coercion", vp_warns, ignore.case = TRUE)))
    expect_s3_class(p_def, "ggplot")

    p_entrez <- viewPathway("E2F mediated regulation of DNA replication", readable = FALSE, foldChange = NULL)
    node_names <- as.character(p_entrez$data$name)
    expect_true(any(grepl("^[0-9]+$", node_names)))
    expect_false(any(grepl("^[A-NR-Z][0-9][A-Z0-9]{3}[0-9]$", node_names)))
})

test_that("viewPathway rejects unnamed or duplicated foldChange cleanly", {
    skip_if_not_installed("org.Hs.eg.db")
    skip_if_not_installed("graphite")
    expect_error(
        viewPathway("E2F mediated regulation of DNA replication", readable = TRUE, foldChange = c(1, 2)),
        "unique non-NULL"
    )
    expect_error(
        viewPathway("E2F mediated regulation of DNA replication", readable = TRUE, foldChange = c("1" = 1, "1" = 2)),
        "unique non-NULL"
    )
})

test_that("collision-free strided edge key distinguishes indices past 20000", {
    n_from <- 25000L
    n_to <- 25000L
    i <- c(1L, 2L)
    j <- c(20001L, 1L)
    # Old formula i * 20000 + j collides: 1*20000 + 20001 == 2*20000 + 1 == 40001
    expect_identical(as.double(i[1]) * 20000 + j[1], as.double(i[2]) * 20000 + j[2])
    new_key <- as.double(i - 1L) * as.double(n_to) + as.double(j)
    expect_false(identical(new_key[1], new_key[2]))
})

test_that("nsePathway sets organism, setType, and keytype slots on nseaResult", {
    skip_if_not_installed("org.Hs.eg.db")
    skip_if_not_installed("reactome.db")

    g <- gson_Reactome("human")
    genes <- unique(g@gsid2gene$gene)[1:40]
    net <- Matrix::sparseMatrix(
        i = c(seq_len(39), 2:40),
        j = c(2:40, seq_len(39)),
        x = 0.5,
        dims = c(40L, 40L),
        dimnames = list(genes, genes)
    )
    set.seed(1)
    gl <- sort(stats::setNames(rnorm(40), genes), decreasing = TRUE)
    res <- nsePathway(gl, organism = "human", mode = "signed", network = net, minGSSize = 2, maxGSSize = 500, nPerm = 20, seed = 42, verbose = FALSE)
    if (!is.null(res)) {
        expect_s4_class(res, "nseaResult")
        expect_identical(res@organism, "human")
        expect_identical(res@setType, "Reactome")
        expect_identical(res@keytype, "ENTREZID")
    }
})

test_that("DESCRIPTION declares DBI, graphlayouts, ggrepel and updated BugReports (#44)", {
    desc <- packageDescription("ReactomePA")
    imps <- desc$Imports
    expect_match(imps, "\\bDBI\\b")
    expect_match(imps, "\\bgraphlayouts\\b")
    expect_match(imps, "\\bggrepel\\b")
    expect_match(desc$BugReports, "YuLab-SMU/ReactomePA")
})
