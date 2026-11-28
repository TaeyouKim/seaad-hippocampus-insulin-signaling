# Runs the mentor's pipeline (edgeR -> insulin genes -> fGSEA -> donor scores) for every
# cell type that has a pseudobulk CSV. Statistical steps are copied from the mentor's Rmd.
suppressPackageStartupMessages({
  library(edgeR); library(fgsea); library(msigdbr); library(dplyr); library(ggplot2)
})

DIR <- "/Users/mac/Downloads/seaad_pseudobulk"
OUT <- file.path(DIR, "results"); dir.create(OUT, showWarnings = FALSE)
CELLTYPES <- c("DG", "Sub-CA1", "Immune", "Astrocyte", "Oligodendrocyte")
LABEL <- c(DG = "DG neurons", `Sub-CA1` = "Sub-CA1 neurons", Immune = "Microglia/Immune",
           Astrocyte = "Astrocytes", Oligodendrocyte = "Oligodendrocytes")

donor_meta <- read.csv(file.path(DIR, "donor_metadata.csv"), check.names = FALSE)

insulin_genes <- c("INSR","IRS1","IRS2","IGF1","IGF1R","IGF2","IGF2R","PIK3CA","PIK3CB","PIK3CD",
  "PIK3R1","PIK3R2","AKT1","AKT2","AKT3","MTOR","RPTOR","RICTOR","GSK3A","GSK3B","FOXO1","FOXO3",
  "PTEN","PTPN1","TSC1","TSC2","SLC2A1","SLC2A3")   # mentor's 26 + GLUT1/GLUT3 from your gene panel

msig <- bind_rows(msigdbr(species = "Homo sapiens", collection = "C2"),
                  msigdbr(species = "Homo sapiens", collection = "C5"))
sel <- c("GOBP_CELLULAR_RESPONSE_TO_INSULIN_STIMULUS","GOBP_INSULIN_RECEPTOR_SIGNALING_PATHWAY",
  "GOBP_RESPONSE_TO_INSULIN","GOBP_REGULATION_OF_INSULIN_RECEPTOR_SIGNALING_PATHWAY",
  "KEGG_INSULIN_SIGNALING_PATHWAY","PID_INSULIN_PATHWAY","REACTOME_INSULIN_RECEPTOR_SIGNALLING_CASCADE",
  "REACTOME_SIGNALING_BY_INSULIN_RECEPTOR","WP_INSULIN_SIGNALING","GOBP_GLUCOSE_METABOLIC_PROCESS",
  "GOBP_D_GLUCOSE_IMPORT","GOBP_GLUCOSE_IMPORT_IN_RESPONSE_TO_INSULIN_STIMULUS",
  "GOBP_INTRACELLULAR_GLUCOSE_HOMEOSTASIS","REACTOME_GLUCOSE_METABOLISM")
pathways <- split(msig$gene_symbol[msig$gs_name %in% sel], msig$gs_name[msig$gs_name %in% sel])
ins_resp_genes <- unique(msig$gene_symbol[msig$gs_name == "GOBP_CELLULAR_RESPONSE_TO_INSULIN_STIMULUS"])
glc_full_genes <- unique(msig$gene_symbol[msig$gs_name == "GOBP_GLUCOSE_METABOLIC_PROCESS"])

clean <- function(x) tools::toTitleCase(tolower(gsub("_"," ",sub("^(GOBP|REACTOME|KEGG|PID|WP)_","",x))))
all_gsea <- list(); all_ins <- list(); all_cor <- list(); all_n <- list()

for (ct in CELLTYPES) {
  f <- file.path(DIR, paste0("pseudobulk_", ct, ".csv"))
  if (!file.exists(f)) { message("SKIP ", ct, " (no pseudobulk CSV yet)"); next }
  message("=== ", ct)
  pb_counts <- as.matrix(read.csv(f, row.names = 1, check.names = FALSE))
  pb_meta <- donor_meta[match(colnames(pb_counts), donor_meta$`Donor ID`), ]
  stopifnot(all(pb_meta$`Donor ID` == colnames(pb_counts)))
  pb_meta$ADNC_score <- dplyr::recode(as.character(pb_meta$`Overall AD neuropathological Change`),
    "Not AD"=0,"Low"=1,"Intermediate"=2,"High"=3)
  pb_meta$Age <- as.numeric(pb_meta$`Age at Death`); pb_meta$Sex <- factor(pb_meta$Sex)

  # ---- edgeR (mentor's code) ----
  design <- model.matrix(~ Age + Sex + ADNC_score, data = pb_meta)
  dge <- DGEList(counts = pb_counts)
  dge <- dge[filterByExpr(dge, design = design), , keep.lib.sizes = FALSE]
  dge <- normLibSizes(dge); dge <- estimateDisp(dge, design)
  qlf <- glmQLFTest(glmQLFit(dge, design), coef = "ADNC_score")
  de <- topTags(qlf, n = Inf)$table; de$Gene <- rownames(de)
  write.csv(de, file.path(OUT, paste0("DE_full_", ct, ".csv")), row.names = FALSE)

  ins <- de[de$Gene %in% insulin_genes, c("Gene","logFC","logCPM","F","PValue","FDR")]
  ins <- ins[order(ins$PValue), ]; ins$CellType <- LABEL[[ct]]
  write.csv(ins, file.path(OUT, paste0("insulin_genes_", ct, ".csv")), row.names = FALSE)
  all_ins[[ct]] <- ins

  # ---- fGSEA (mentor's code) ----
  de$rank_stat <- sign(de$logFC) * sqrt(de$F)
  ranks <- sort(setNames(de$rank_stat, de$Gene)[!is.na(de$rank_stat) & !duplicated(de$Gene)], decreasing = TRUE)
  set.seed(123)
  fg <- fgsea(pathways = pathways, stats = ranks, minSize = 10, maxSize = 500) %>% arrange(padj)
  gs <- as.data.frame(fg) %>% select(pathway, size, NES, pval, padj)
  write.csv(gs, file.path(OUT, paste0("gsea_", ct, ".csv")), row.names = FALSE)
  gs$CellType <- LABEL[[ct]]; all_gsea[[ct]] <- gs

  gp <- gs %>% mutate(pw = clean(pathway), sig = ifelse(padj < 0.05, "FDR < 0.05", "Not significant"))
  p1 <- ggplot(gp, aes(NES, reorder(pw, NES), size = -log10(padj), shape = sig)) + geom_point() +
    geom_vline(xintercept = 0, linetype = "dashed") +
    labs(x = "Normalized Enrichment Score (NES)", y = NULL, size = expression(-log[10]("FDR")), shape = NULL,
         title = "Insulin and Glucose Metabolism Pathways",
         subtitle = paste0(LABEL[[ct]], " across increasing AD neuropathological severity")) +
    theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"))
  ggsave(file.path(OUT, paste0("fig_gsea_", ct, ".png")), p1, width = 9, height = 5, dpi = 200)

  # ---- donor-level scores ----
  le <- function(p) { r <- fg[fg$pathway == p, ]; if (nrow(r)) r$leadingEdge[[1]] else character(0) }
  shared <- intersect(le("GOBP_GLUCOSE_METABOLIC_PROCESS"), le("REACTOME_GLUCOSE_METABOLISM"))
  lec <- cpm(normLibSizes(DGEList(counts = pb_counts)), log = TRUE, prior.count = 1)
  sc <- function(g) { g <- intersect(g, rownames(lec)); if (length(g) < 3) rep(NA_real_, ncol(lec)) else colMeans(lec[g, , drop = FALSE]) }
  pb_meta$Insulin_Response_Score <- sc(ins_resp_genes)
  pb_meta$Glucose_Score_full <- sc(glc_full_genes)     # fixed gene set, same for every cell type
  pb_meta$Glucose_Score_LE <- sc(shared)               # mentor's leading-edge version (circular; use with care)
  pb_meta$ADNC <- factor(pb_meta$`Overall AD neuropathological Change`, levels = c("Not AD","Low","Intermediate","High"))
  write.csv(pb_meta %>% select(`Donor ID`, ADNC, ADNC_score, Age, Sex, Insulin_Response_Score,
                               Glucose_Score_full, Glucose_Score_LE),
            file.path(OUT, paste0("donor_scores_", ct, ".csv")), row.names = FALSE)

  # Spearman: each score vs ADNC, and insulin-response vs glucose
  sp <- function(a, b) { t <- suppressWarnings(cor.test(a, b, method = "spearman")); c(rho = unname(t$estimate), p = t$p.value) }
  all_cor[[ct]] <- data.frame(CellType = LABEL[[ct]], n_donors = nrow(pb_meta), n_genes_tested = nrow(dge),
    rbind(c(test = "Insulin-response score vs ADNC", sp(pb_meta$Insulin_Response_Score, pb_meta$ADNC_score)),
          c(test = "Glucose score (full set) vs ADNC", sp(pb_meta$Glucose_Score_full, pb_meta$ADNC_score)),
          c(test = "Insulin-response vs Glucose (full set)", sp(pb_meta$Insulin_Response_Score, pb_meta$Glucose_Score_full))))

  p2 <- ggplot(pb_meta, aes(ADNC, Glucose_Score_full)) + geom_boxplot(outlier.shape = NA, width = .55) +
    geom_jitter(width = .12, height = 0, size = 2) +
    labs(x = "AD Neuropathological Change", y = "Glucose metabolism score (mean log2 CPM)",
         title = paste(LABEL[[ct]], "glucose metabolism across AD severity"), subtitle = "Each point is one donor") +
    theme_classic(base_size = 12) + theme(plot.title = element_text(face = "bold"))
  ggsave(file.path(OUT, paste0("fig_glucose_box_", ct, ".png")), p2, width = 6.5, height = 5, dpi = 200)

  p3 <- ggplot(pb_meta, aes(Insulin_Response_Score, Glucose_Score_full)) + geom_point(size = 3, alpha = .8) +
    geom_smooth(method = "lm", se = TRUE) +
    labs(x = "Mean insulin-response expression (log2 CPM)", y = "Mean glucose-metabolism expression (log2 CPM)",
         title = paste(LABEL[[ct]], "insulin response vs glucose metabolism"), subtitle = "Each point is one donor") +
    theme_classic(base_size = 13)
  ggsave(file.path(OUT, paste0("fig_scatter_", ct, ".png")), p3, width = 6.5, height = 5, dpi = 200)

  qcf <- file.path(DIR, paste0("nuclei_per_donor_", ct, ".csv"))
  if (file.exists(qcf)) { q <- read.csv(qcf, check.names = FALSE)
    all_n[[ct]] <- data.frame(CellType = LABEL[[ct]], donors = nrow(q), total_nuclei = sum(q$n_nuclei),
      median_per_donor = median(q$n_nuclei), min_per_donor = min(q$n_nuclei)) }
}

# ---- cross-cell-type summary (the figures for the mentor) ----
G <- bind_rows(all_gsea); I <- bind_rows(all_ins); C <- bind_rows(all_cor)
write.csv(G, file.path(OUT, "SUMMARY_gsea_all_celltypes.csv"), row.names = FALSE)
write.csv(I, file.path(OUT, "SUMMARY_insulin_genes_all_celltypes.csv"), row.names = FALSE)
write.csv(C, file.path(OUT, "SUMMARY_donor_score_correlations.csv"), row.names = FALSE)
if (length(all_n)) write.csv(bind_rows(all_n), file.path(OUT, "SUMMARY_nuclei_per_celltype.csv"), row.names = FALSE)

lv <- unname(LABEL[names(all_gsea)])
G$CellType <- factor(G$CellType, levels = lv); G$pw <- clean(G$pathway)
G$star <- ifelse(G$padj < .05, "*", "")
h1 <- ggplot(G, aes(CellType, reorder(pw, NES), fill = NES)) + geom_tile(color = "white") +
  geom_text(aes(label = star), size = 6) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(x = NULL, y = NULL, title = "Insulin/glucose pathway enrichment with AD severity",
       subtitle = "NES by cell type; * = FDR < 0.05; red = up with AD, blue = down") +
  theme_minimal(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(face = "bold"))
ggsave(file.path(OUT, "FIG_heatmap_pathways_by_celltype.png"), h1, width = 10, height = 6, dpi = 200)

I$CellType <- factor(I$CellType, levels = lv); I$star <- ifelse(I$FDR < .05, "*", "")
h2 <- ggplot(I, aes(CellType, reorder(Gene, logFC), fill = logFC)) + geom_tile(color = "white") +
  geom_text(aes(label = star), size = 5) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  labs(x = NULL, y = NULL, title = "Insulin-signaling genes: log2FC per ADNC stage",
       subtitle = "* = FDR < 0.05; blank tile = gene filtered out for low expression") +
  theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(face = "bold"))
ggsave(file.path(OUT, "FIG_heatmap_insulin_genes_by_celltype.png"), h2, width = 8, height = 9, dpi = 200)

message("DONE. Everything is in: ", OUT)
