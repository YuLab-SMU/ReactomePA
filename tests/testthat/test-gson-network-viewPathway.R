test_that("gson_Reactome filters by species prefix, strips prefixes, and avoids search-path mutation", {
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
    # Legitimate colons inside biological pathway titles must remain intact
    expect_true(any(grepl(":\\s+", g@gsid2name$name)))
    expect_identical(sort(unique(g@gsid2gene$gsid)), sort(g@gsid2name$gsid))
})

test_that("gson_Reactome rejects unsupported organisms in reactome.db cleanly", {
    expect_error(gson_Reactome("arabidopsis"), "not available in reactome.db")
    expect_error(gson_Reactome("ecolik12"), "not available in reactome.db")
    expect_error(gson_Reactome(NA_character_), "single character string")
})

test_that(".strip_reactome_prefix strips binomial/trinomial species names without stripping pathway titles", {
    samples <- c(
        "Homo sapiens: Apoptosis",
        "Caenorhabditis elegans: Cell cycle",
        "Saccharomyces cerevisiae S288C: Translation",
        "Canis lupus familiaris: Signaling",
        "Homo sapiens: Antigen Presentation: Folding, assembly and peptide loading of class I MHC",
        "RPIA deficiency: failed conversion of R5P to RU5P"
    )
    expect_identical(
        ReactomePA:::.strip_reactome_prefix(samples),
        c(
            "Apoptosis",
            "Cell cycle",
            "Translation",
            "Signaling",
            "Antigen Presentation: Folding, assembly and peptide loading of class I MHC",
            "RPIA deficiency: failed conversion of R5P to RU5P"
        )
    )
    if (requireNamespace("org.Sc.sgd.db", quietly = TRUE) && requireNamespace("reactome.db", quietly = TRUE)) {
        gy <- gson_Reactome("yeast")
        expect_false(any(grepl("^Saccharomyces", gy@gsid2name$name)))
    }
})

test_that("viewPathway handles NULL pathway, readable=FALSE, factor foldChange, and produces zero coercion warnings", {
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
    expect_false(any(grepl("coercion", vp_warns, ignore.case = TRUE)))
    expect_s3_class(p_def, "ggplot")

    # readable = FALSE without foldChange converts identifiers to Entrez (not UniProt)
    p_entrez <- viewPathway("E2F mediated regulation of DNA replication", readable = FALSE, foldChange = NULL)
    node_names <- as.character(p_entrez$data$name)
    expect_true(any(grepl("^[0-9]+$", node_names)))
    expect_false(any(grepl("^[A-NR-Z][0-9][A-Z0-9]{3}[0-9]$", node_names)))

    # Factor foldChange with numeric labels and leading unmapped ID preserves exact numeric values (not factor codes 1, 2)
    # 1869 -> E2F1 in human
    fc_fac <- factor(c("99.5", "-2.25"), levels = c("-2.25", "99.5"))
    names(fc_fac) <- c("UNMAPPED_DUMMY_ID", "1869")
    p_fac <- viewPathway("E2F mediated regulation of DNA replication", readable = TRUE, foldChange = fc_fac)
    e2f1_rows <- which(as.character(p_fac$data$name) == "E2F1")
    expect_true(length(e2f1_rows) >= 1L)
    expect_equal(p_fac$data$foldChange[e2f1_rows[1L]], -2.25)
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

test_that(".dedup_edge_pairs distinguishes distinct node pairs past index 20000 without collision", {
    # Construct 20,002 unique 'to' IDs so pair ("F1", "T20001") has (i=1, j=20001)
    # and pair ("F2", "T1") has (i=2, j=1), which collided under old i * 20000 + j == 40001
    to_pool <- paste0("T", seq_len(20001L))
    from_vec <- c(rep("F1", 20001L), "F2", "F1")
    to_vec   <- c(to_pool,           "T1", "T20001")

    deduped <- ReactomePA:::.dedup_edge_pairs(from_vec, to_vec)
    # Exactly 20,002 unique pairs: ("F2", "T1") MUST NOT be dropped by ("F1", "T20001"),
    # while the trailing true duplicate ("F1", "T20001") IS dropped
    expect_identical(nrow(deduped), 20002L)
    expect_true(any(deduped$from == "F2" & deduped$to == "T1"))
})

test_that("nsePathway returns non-NULL nseaResult and sets organism, setType, and keytype slots", {
    skip_if_not_installed("org.Hs.eg.db")
    skip_if_not_installed("reactome.db")

    g <- gson_Reactome("human")
    # Pick a pathway with >= 15 genes so it deterministically passes minGSSize/maxGSSize
    pw_tab <- table(g@gsid2gene$gsid)
    target_pw <- names(pw_tab)[pw_tab >= 15L & pw_tab <= 40L][1L]
    pw_genes <- unique(g@gsid2gene$gene[g@gsid2gene$gsid == target_pw])
    other_genes <- setdiff(unique(g@gsid2gene$gene), pw_genes)[1:60]
    genes <- c(pw_genes, other_genes)
    n_g <- length(genes)

    net <- Matrix::sparseMatrix(
        i = c(seq_len(n_g - 1L), 2:n_g),
        j = c(2:n_g, seq_len(n_g - 1L)),
        x = 0.5,
        dims = c(n_g, n_g),
        dimnames = list(genes, genes)
    )
    scores <- c(seq(5, 2, length.out = length(pw_genes)), seq(0.5, -2, length.out = length(other_genes)))
    gl <- sort(stats::setNames(scores, genes), decreasing = TRUE)

    res <- nsePathway(
        gl, organism = "human", mode = "signed", network = net,
        minGSSize = 5, maxGSSize = 500, pvalueCutoff = 1,
        nPerm = 20, seed = 42, verbose = FALSE
    )
    expect_false(is.null(res))
    expect_s4_class(res, "nseaResult")
    expect_identical(res@organism, "human")
    expect_identical(res@setType, "Reactome")
    expect_identical(res@keytype, "ENTREZID")
})

test_that("DESCRIPTION declares DBI, ggrepel, ggtangle, and updated BugReports (#44)", {
    desc <- packageDescription("ReactomePA")
    imps <- desc$Imports
    expect_match(imps, "\\bDBI\\b")
    expect_match(imps, "\\bggrepel\\b")
    expect_match(imps, "ggtangle\\s*\\(>=\\s*0\\.1\\.7\\)")
    expect_false(grepl("\\bggraph\\b", imps))
    expect_false(grepl("\\bgraphlayouts\\b", imps))
    expect_match(desc$BugReports, "YuLab-SMU/ReactomePA")
})
