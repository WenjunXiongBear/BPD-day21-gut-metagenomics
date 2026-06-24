# 基础包
library(vegan); library(ggplot2); library(ggpubr); library(dplyr); library(tibble); library(readr)

# 额外包（新）
# install.packages(c("factoextra","cluster","fpc","ggrepel","pROC","effsize"))
library(factoextra); library(cluster); library(fpc)
library(ggrepel); library(pROC); library(effsize)

theme_set(theme_minimal(base_size = 14))
save_plot <- function(p, fn, w=5, h=4){ ggsave(paste0(fn,".png"), p, width=w, height=h, dpi=300); ggsave(paste0(fn,".pdf"), p, width=w, height=h) }

# 读入（与你原代码兼容）
group <- read.csv("group.csv", stringsAsFactors = FALSE)
otu_rel <- read.csv("speciesRelative.csv", stringsAsFactors = FALSE)
rownames(otu_rel) <- otu_rel[,1]; otu_rel <- otu_rel[,-1]
otu_rel_t <- as.data.frame(t(otu_rel))
otu_rel_t <- otu_rel_t[match(group$SampleID, rownames(otu_rel_t)), ]
stopifnot(all(rownames(otu_rel_t) == group$SampleID))

# Alpha (沿用你的)
alpha_df <- data.frame(
  SampleID = rownames(otu_rel_t),
  Shannon = diversity(otu_rel_t, index = "shannon"),
  Observed = specnumber(otu_rel_t)
) %>% left_join(group, by="SampleID")
write.csv(alpha_df, "alpha_diversity.csv", row.names=FALSE)

# Beta
dist_bc <- vegdist(otu_rel_t, method = "bray")
set.seed(1234)
permanova2 <- adonis2(dist_bc ~ symptom, data = group, permutations = 999)  # adonis2更稳
# 取R2和p
R2 <- round(permanova2$R2[1], 3); p_per <- signif(permanova2$`Pr(>F)`[1], 3)

# 离散性同质性检验（很关键，排除PERMANOVA被离散性驱动）
bd <- betadisper(dist_bc, group$symptom)
bd_res <- anova(bd); p_disp <- signif(bd_res$`Pr(>F)`[1], 3)

# PCoA
pcoa_res <- cmdscale(dist_bc, eig=TRUE, k=2)
pc1_var <- round(pcoa_res$eig[1]/sum(pcoa_res$eig)*100, 2)
pc2_var <- round(pcoa_res$eig[2]/sum(pcoa_res$eig)*100, 2)
pcoa_df <- data.frame(SampleID=rownames(pcoa_res$points), PC1=pcoa_res$points[,1], PC2=pcoa_res$points[,2]) %>%
  left_join(group, by="SampleID")

p_pcoa <- ggplot(pcoa_df, aes(PC1, PC2, color=symptom)) +
  geom_point(size=3) +
  scale_color_manual(values=c("no"="#599CB4","BPD"="#C25759")) +
  labs(x=paste0("PCoA1 (",pc1_var,"%)"), y=paste0("PCoA2 (",pc2_var,"%)")) +
  annotate("text", x = max(pcoa_df$PC1)*0.55, y = max(pcoa_df$PC2)*0.8,
           label = paste0("PERMANOVA: R²=", R2, ", p=", p_per, "\nDispersion p=", p_disp),
           fontface="bold.italic", size=4) +
  theme(panel.border = element_rect(color="black", fill=NA, size=1),
        axis.ticks = element_line(color="black", size=0.5),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        legend.title = element_blank())
save_plot(p_pcoa, "beta_pcoa_upgraded")

meta <- read.csv("group.csv", check.names = FALSE)
early_meta <- meta %>% filter(day == "D21")
otu_early <- t(otu_rel[, early_meta$SampleID])

# 用Bray距离做PAM
dist_early <- vegdist(otu_early, method="bray")

# 多指标选择k（2~6）
set.seed(1234)
sil_scores <- sapply(2:6, function(k){
  pam_fit <- pam(dist_early, k=k, diss=TRUE)
  mean(silhouette(pam_fit)$sil_width)
})
ch_scores <- sapply(2:6, function(k){
  cl <- pam(dist_early, k=k, diss=TRUE)$clustering
  # 用欧氏CH需要坐标：用PCoA前两轴近似
  pco <- cmdscale(dist_early, k=2, eig=FALSE)
  fpc::calinhara(pco, clustering = cl)
})

stab_df <- data.frame(k=2:6, Silhouette=sil_scores, CalinskiHarabasz=ch_scores)
write.csv(stab_df, "CST_k_selection_metrics.csv", row.names=FALSE)

# 选k=2（你的原设定），并做bootstrap稳定性（Jaccard）
set.seed(1234)
cb <- clusterboot(as.matrix(dist_early),
                  clustermethod = pamkCBI, k=2, seed=1, B=200,
                  multipleboot = FALSE, bootmethod="boot",
                  krange=NULL, count=FALSE, showplots=FALSE)
# 稳定性（Jaccard）阈值>0.6通常认为稳定
write.csv(data.frame(cluster=1:2, jaccard=cb$bootmean), "CST_bootstrap_jaccard.csv", row.names=FALSE)

# 最终聚类标签
pam_res <- pam(dist_early, k=2, diss=TRUE)
early_meta$CST <- factor(pam_res$clustering, labels=c("CST1","CST2"))
write.csv(early_meta[,c("SampleID","CST")], "CST_group_assignment.csv", row.names=FALSE)

# 与BPD的关联（Fisher + OR和CI）
tab <- table(early_meta$CST, early_meta$symptom)
ft <- fisher.test(tab)
or <- unname(ft$estimate); ci <- ft$conf.int
write.csv(tab, "CST_vs_BPD_table.csv")
write.csv(data.frame(p.value=ft$p.value, odds.ratio=or, CI.low=ci[1], CI.high=ci[2]),
          "CST_vs_BPD_fisher_result.csv", row.names=FALSE)

library(ALDEx2)

genus_abs <- read.csv("genusA.csv", row.names=1, check.names=FALSE)
genus_abs_early <- genus_abs[, early_meta$SampleID]
group_var <- as.character(early_meta$CST) # CST1 vs CST2

set.seed(1)
aldex_res <- aldex(reads = genus_abs_early, conditions = group_var,
                   mc.samples = 128, denom = "all", test="t", effect=TRUE)
# we.ep是Welch检验的期望p；加上BH矫正
aldex_res$BH <- p.adjust(aldex_res$we.ep, method="BH")
aldex_res$dir <- ifelse(aldex_res$effect>0, "CST1","CST2")
write.csv(aldex_res[order(aldex_res$BH),], "CST2_vs_CST1_genus_diff.csv")

# 可视化：火山图（|effect|>1 & BH<0.1为示例阈值）
vol_df <- aldex_res %>% rownames_to_column("Taxa") %>%
  mutate(sig = BH<0.1 & abs(effect)>1)
p_vol <- ggplot(vol_df, aes(effect, -log10(BH), label=ifelse(sig, Taxa, "")))+
  geom_point(aes(color=dir, alpha=sig), size=2) +
  scale_alpha_manual(values=c(`TRUE`=1, `FALSE`=0.4)) +
  scale_color_manual(values=c("CST1"="#92B5CA","CST2"="#E69191")) +
  geom_vline(xintercept=c(-1,1), linetype="dashed") +
  geom_hline(yintercept=-log10(0.1), linetype="dashed") +
  geom_text_repel(min.segment.length=0.05, max.overlaps=15, size=3) +
  labs(x="Effect size (ALDEx2, ~log2FC)", y="-log10(FDR)") +
  theme(panel.border = element_rect(color="black", fill=NA, size=1))
save_plot(p_vol, "aldex_volcano_genus")

# 备选：ANCOM-BC（如需）
# install.packages("ANCOMBC")
# library(ANCOMBC)
# ancomb <- ancombc(phyloseq_obj, formula = "CST", p_adj_method = "BH", zero_cut=0.90, lib_cut=1000)

kegg_early <- read.csv("kegglevel3.csv", row.names=1, check.names=FALSE)
kegg_early <- kegg_early[, early_meta$SampleID]
kegg_early <- round(kegg_early * 1e6)

set.seed(1)
aldex_kegg <- aldex(reads = kegg_early, conditions = group_var,
                    mc.samples=128, denom="all", test="t", effect=TRUE)
aldex_kegg$BH <- p.adjust(aldex_kegg$we.ep, method="BH")
aldex_kegg$dir <- ifelse(aldex_kegg$effect>0, "CST1","CST2")
write.csv(aldex_kegg[order(aldex_kegg$BH),], "KEGG_Level3_CST2_vs_CST1_diff.csv")

plot_df <- aldex_kegg %>% rownames_to_column("Function") %>%
  arrange(desc(abs(effect))) %>%
  mutate(Direction=factor(ifelse(effect>0,"CST1","CST2"), levels=c("CST1","CST2"))) %>%
  slice(1:20)

p_kegg <- ggplot(plot_df, aes(reorder(Function, effect), effect, fill=Direction))+
  geom_bar(stat="identity") + coord_flip() +
  scale_fill_manual(values=c("CST1"="#92B5CA","CST2"="#E69191")) +
  labs(x="", y="Effect size (ALDEx2 ~ log2FC)") +
  theme(panel.border = element_rect(color="black", fill=NA, size=1))
save_plot(p_kegg, "KEGG_Level3_top20_bar")

# 你原有的成熟度代码基础上增加效应量
maturity_df <- read_csv("maturity_distance.csv") %>% filter(CST %in% c("CST1","CST2"))

wil_p <- wilcox.test(DistToMature ~ CST, data=maturity_df)$p.value
cd <- cliff.delta(DistToMature ~ CST, data=maturity_df)  # |delta|: 0.147小, 0.33中, 0.474大

p_mat <- ggplot(maturity_df, aes(CST, DistToMature, fill=CST)) +
  geom_violin(trim=FALSE, alpha=0.6, color=NA) +
  geom_boxplot(aes(color=CST), width=0.15, alpha=0.9, outlier.shape = NA) +
  geom_jitter(aes(color=CST), width=0.08, size=2, alpha=0.8, show.legend = FALSE) +
  scale_fill_manual(values=c("CST1"="#92B5CA","CST2"="#E69191")) +
  scale_color_manual(values=c("CST1"="#599CB4","CST2"="#C25759")) +
  labs(y="Distance to Mature (Bray-Curtis)", x="") +
  annotate("text", x=1.5, y=max(maturity_df$DistToMature)*0.95,
           label=paste0("Wilcoxon p=", signif(wil_p,3),
                        "\nCliff's δ=", round(cd$estimate,3), " (", cd$magnitude, ")"),
           fontface="bold.italic", size=4) +
  theme(panel.border = element_rect(color="black", fill=NA, size=1), legend.position="none")
save_plot(p_mat, "maturity_violin_boxplot_upgraded", w=6, h=6)

# 构建示例特征矩阵：挑选若干显著属与功能（自行替换为你最终挑的）
top_taxa <- vol_df %>% filter(sig) %>% arrange(BH, desc(abs(effect))) %>% slice(1:5) %>% pull(Taxa)
top_path <- (aldex_kegg %>% rownames_to_column("Function") %>% arrange(BH) %>% slice(1:5))$Function

X_tax <- t(genus_abs_early[intersect(rownames(genus_abs_early), top_taxa), ])
X_path <- t(kegg_early[intersect(rownames(kegg_early), top_path), ])
X <- as.data.frame(scale(cbind(X_tax, X_path)))  # 标准化
dat <- cbind(early_meta[, c("SampleID","symptom")], X) %>% na.omit()
dat$symptom <- factor(dat$symptom, levels=c("no","BPD"))

# 简单Logistic
form <- as.formula(paste("symptom ~", paste(colnames(X), collapse = " + ")))
fit <- glm(form, data=dat, family=binomial())
summary(fit)

# 训练内AUC（样本少，谨慎解释；如有空可做留一法CV）
pred <- predict(fit, type="response")
roc_obj <- roc(dat$symptom, pred, levels=c("no","BPD"), direction="<")
auc_val <- auc(roc_obj)
cat("AUC =", as.numeric(auc_val), "\n")

png("risk_model_roc.png", width=1600, height=1200, res=300)
plot.roc(roc_obj, print.auc=TRUE, main="ROC for early BPD risk model")
dev.off()

library(Hmisc); library(igraph)

##构建网络
# ==== 1. 读取文件 ====
# 差异菌属列表
diff_genus <- read_csv("CST2_vs_CST1_genus_diff.csv")
# 差异通路列表
diff_pathway <- read_csv("KEGG_Level3_CST2_vs_CST1_diff.csv")

# 总菌属丰度表（第一列是 category）
genus_abund <- read_csv("genusRelative.csv")
# 总 KEGG Level3 丰度表（第一列是 category）
pathway_abund <- read_csv("kegglevel3.csv")

# ==== 2. 提取差异菌属名称 ====
# 假设差异结果第一列就是菌属名
genus_names <- diff_genus[[1]] %>% unique()

# 筛选丰度表中这些菌属
diff_genus_abund <- genus_abund %>%
  filter(category %in% genus_names)

# ==== 3. 提取差异通路名称 ====
# 假设差异结果第一列是 Pathway 名
pathway_names <- diff_pathway[[1]] %>% unique()

# 筛选丰度表中这些通路
diff_pathway_abund <- pathway_abund %>%
  filter(category %in% pathway_names)

# ==== 4. 保存结果 ====
write_csv(diff_genus_abund, "diff_genus_abundance.csv")
write_csv(diff_pathway_abund, "diff_pathway_abundance.csv")

cat("✅ 输出完成！\n")
cat("差异菌属丰度文件: diff_genus_abundance.csv\n")
cat("差异通路丰度文件: diff_pathway_abundance.csv\n")


library(dplyr)
library(Hmisc)
library(readr)
library(tidyr)


library(tidyverse)
library(Hmisc)

# ====== 读取数据 ======
genus_df <- read_csv("diff_genus_abundance.csv") %>% as.data.frame()
pathway_df <- read_csv("diff_pathway_abundance.csv") %>% as.data.frame()
meta <- read_csv("CST_group_assignment.csv")

# ====== 数据清理 ======
genus_df$category <- trimws(genus_df$category)
pathway_df$category <- trimws(pathway_df$category)

rownames(genus_df) <- genus_df$category
genus_df <- genus_df[ , -1]  # 去掉 category 列

rownames(pathway_df) <- pathway_df$category
pathway_df <- pathway_df[ , -1]

# ====== 网络构建函数 ======
build_network <- function(genus_data, path_data, meta, group_name,
                          cor_cutoff = 0.8, p_cutoff = 0.01) {
  
  # 取当前组的样品
  samples <- meta$SampleID[meta$CST == group_name]
  
  genus_sub <- genus_data[, samples, drop = FALSE]
  path_sub <- path_data[, samples, drop = FALSE]
  
  # 只保留行名匹配的（避免 out of bounds）
  genus_names <- rownames(genus_sub)
  path_names <- rownames(path_sub)
  
  # 合并菌属和通路
  all_data <- rbind(genus_sub, path_sub)
  
  # 计算 Spearman 相关性
  cor_res <- rcorr(t(all_data), type = "spearman")
  cor_mat <- cor_res$r
  p_mat <- cor_res$P
  
  # 构建边
  edges <- data.frame()
  for (g in genus_names) {
    for (p in path_names) {
      r_val <- cor_mat[g, p]
      p_val <- p_mat[g, p]
      if (!is.na(r_val) && abs(r_val) >= cor_cutoff && p_val <= p_cutoff) {
        edges <- rbind(edges, data.frame(
          from = g,
          to = p,
          weight = r_val,
          correlation = ifelse(r_val > 0, "positive", "negative")
        ))
      }
    }
  }
  
  # 构建节点
  if (nrow(edges) > 0) {
    nodes <- data.frame(id = unique(c(edges$from, edges$to)),
                        type = ifelse(unique(c(edges$from, edges$to)) %in% genus_names,
                                      "Genus", "Pathway"))
  } else {
    nodes <- data.frame()
  }
  
  # 显示节点和边数
  cat("Group:", group_name, "\n")
  cat("Nodes:", nrow(nodes), "Edges:", nrow(edges), "\n")
  
  # 是否保存
  if (nrow(edges) > 0) {
    write_csv(nodes, paste0("network_nodes_", group_name, ".csv"))
    write_csv(edges, paste0("network_edges_", group_name, ".csv"))
    cat("已保存", group_name, "的节点表和边表\n")
  } else {
    cat(group_name, "没有符合条件的边\n")
  }
}

# ====== 分别构建 CST1 / CST2 网络 ======
build_network(genus_df, pathway_df, meta, "CST1", cor_cutoff = 0.8, p_cutoff = 0.01)
build_network(genus_df, pathway_df, meta, "CST2", cor_cutoff = 0.8, p_cutoff = 0.01)

library(readr)
library(readxl)
library(dplyr)

library(readr)
library(dplyr)

# 读取节点表
nodes <- read_csv("差异菌属和差异代谢的网络/network_nodes_CST2.csv")

# 读取 taxonomy 表
taxonomy <- read_csv("taxonomy.csv")

# 只保留 genus 和 phylum 列（注意列名要对上）
tax_table <- taxonomy %>%
  select(genus, phylum) %>%
  distinct()

# 合并属和门
nodes_annot <- nodes %>%
  left_join(tax_table, by = c("id" = "genus"))  # 如果你的节点列不是 id，请改成实际的列名

# 保存
write_csv(nodes_annot, "network_nodes_CST2_with_phylum.csv")

#计算拓扑性质
if ("package:Hmisc" %in% search()) detach("package:Hmisc", unload = TRUE)
# 只依赖 igraph
if (!requireNamespace("igraph", quietly = TRUE)) install.packages("igraph")
library(igraph)

compute_net_stats_base <- function(nodes_file, edges_file, group, outdir=".") {
  # 1) 读取 csv（base R），避免 tibble/dplyr 冲突
  nodes <- read.csv(nodes_file, stringsAsFactors = FALSE, check.names = FALSE)
  edges <- read.csv(edges_file, stringsAsFactors = FALSE, check.names = FALSE)

  # 2) 列名统一为小写，做最小映射
  names(nodes) <- tolower(names(nodes))
  names(edges) <- tolower(names(edges))

  # nodes 需要 id 列
  if (!"id" %in% names(nodes)) {
    first_col <- names(nodes)[1]
    names(nodes)[names(nodes)==first_col] <- "id"
  }

  # edges 需要 from/to/weight；缺了就尝试常见别名
  if (!"from" %in% names(edges)) {
    alt <- intersect(c("source","src","from_node"), names(edges)); if (length(alt)) names(edges)[names(edges)==alt[1]] <- "from"
  }
  if (!"to" %in% names(edges)) {
    alt <- intersect(c("target","dst","to_node"), names(edges)); if (length(alt)) names(edges)[names(edges)==alt[1]] <- "to"
  }
  if (!"weight" %in% names(edges)) {
    alt <- intersect(c("r","corr","effect","w","abs_r"), names(edges)); if (length(alt)) names(edges)[names(edges)==alt[1]] <- "weight"
  }
  req <- c("from","to","weight")
  if (!all(req %in% names(edges))) stop(group, ": edges 缺少必要列 from/to/weight；实际列：", paste(names(edges), collapse=", "))

  # 3) 类型与缺失
  edges$from <- as.character(edges$from)
  edges$to   <- as.character(edges$to)
  edges$weight <- suppressWarnings(as.numeric(edges$weight))
  if (any(is.na(edges$weight))) stop(group, ": edges$weight 有 NA，请检查文件。")

  # 若无 correlation 列，用 weight 正负号推断
  if (!"correlation" %in% names(edges)) {
    edges$correlation <- ifelse(edges$weight >= 0, "positive", "negative")
  }

  # 4) 相似度(|r|)与距离(1-|r|) —— 距离必须非负
  edges$w_sim  <- abs(edges$weight)
  edges$w_dist <- 1 - edges$w_sim
  edges$w_dist[edges$w_dist < 1e-6] <- 1e-6

  # 5) 建图
  g <- graph_from_data_frame(edges, directed = FALSE, vertices = nodes)

  # 6) 基础指标
  deg      <- degree(g)
  strength <- strength(g, weights = E(g)$w_sim)       # 加权强度 = |r| 之和
  comm     <- cluster_louvain(g, weights = E(g)$w_sim)
  comps    <- components(g)

  # 7) 距离矩阵 -> 平均最短路与直径（完全用 base::mean/max，避开任何包冲突）
  D <- distances(g, weights = E(g)$w_dist)
  D[is.infinite(D)] <- NA_real_
  avg_path <- if (all(is.na(D))) NA_real_ else base::mean(D, na.rm = TRUE)
  diam_val <- if (all(is.na(D))) NA_real_ else suppressWarnings(base::max(D, na.rm = TRUE))

  # 8) 汇总与导出
  stats_tbl <- data.frame(
    group         = group,
    nodes         = vcount(g),
    edges         = ecount(g),
    density       = edge_density(g),
    mean_degree   = base::mean(deg),
    median_degree = stats::median(deg),
    max_degree    = base::max(deg),
    mean_strength = base::mean(strength),
    components    = comps$no,
    diameter      = diam_val,
    avg_path_len  = avg_path,
    transitivity  = transitivity(g, type = "globalundirected"),
    modules       = length(unique(membership(comm))),
    modularity    = modularity(comm),
    pos_ratio     = base::mean(tolower(as.character(edges$correlation))=="positive"),
    neg_ratio     = base::mean(tolower(as.character(edges$correlation))=="negative"),
    stringsAsFactors = FALSE
  )

  nodes_with_module <- merge(
    nodes, 
    data.frame(id = names(membership(comm)), module = as.integer(membership(comm)), stringsAsFactors = FALSE),
    by = "id", all.x = TRUE
  )

  write.csv(stats_tbl, file.path(outdir, paste0("network_stats_", group, ".csv")), row.names = FALSE)
  write.csv(nodes_with_module, file.path(outdir, paste0("network_nodes_", group, "_with_module.csv")), row.names = FALSE)

  message("✔ ", group, " OK -> network_stats_", group, ".csv / network_nodes_", group, "_with_module.csv")
  invisible(list(graph=g, stats=stats_tbl))
}
s1 <- compute_net_stats_base("network_nodes_CST1.csv", "network_edges_CST1.csv", "CST1")
s2 <- compute_net_stats_base("network_nodes_CST2.csv", "network_edges_CST2.csv", "CST2")




####找出重要的菌
## ====== 输入 ======
genus_file <- "genusRelative.csv"                # 行=属, 列=样本 (相对丰度)
meta_file  <- "outputs/CST_group_assignment.csv" # 至少包含 SampleID, symptom(BPD/no), CST
taxa_target <- c("Stenotrophomonas",  # 注意：你写的 Stenoptrophomonas 拼写有误
                 "Anaerocolumna",
                 "Faecalimonas",
                 "Clostridioides",
                 "Gordonibacter",
                 "Rothia",
                 "Bacilliculturomica",
                 "Blautia")

## ====== 准备 ======
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(stringr); library(tidyr)
  library(ggplot2); library(ggpubr)
})

g0   <- read_csv(genus_file, show_col_types = FALSE) |> as.data.frame()
rownames(g0) <- g0[[1]]; g0 <- g0[,-1, drop=FALSE]
meta <- read_csv(meta_file, show_col_types = FALSE) |> 
  mutate(symptom = factor(symptom, levels = c("no","BPD")),
         CST = factor(CST, levels = c("CST1","CST2")))

# 只保留交集样本
keep <- intersect(colnames(g0), meta$SampleID)
g <- g0[, keep, drop=FALSE]
meta <- meta[match(keep, meta$SampleID), ]

# 小工具：在行名中“容错匹配”属名（防拼写/大小写/下划线差异）
pick_row <- function(taxon, X){
  rn <- rownames(X)
  hit <- which(tolower(rn) == tolower(taxon))
  if(length(hit)==0){
    cand <- agrep(taxon, rn, ignore.case = TRUE, max.distance = 0.2)
    if(length(cand)>0) hit <- cand[1]
  }
  if(length(hit)==0) return(NA_integer_)
  hit[1]
}

# 计算 2×2 OR（Fisher）
or_2x2 <- function(pres, grp){
  tab <- table(pres, grp)
  if(nrow(tab)<2 || ncol(tab)<2) 
    return(list(OR=NA, LCL=NA, UCL=NA, p=NA, note="degenerate (not 2x2)"))
  ft <- fisher.test(tab)
  list(OR = unname(ft$estimate),
       LCL= unname(ft$conf.int[1]),
       UCL= unname(ft$conf.int[2]),
       p  = ft$p.value,
       note="ok")
}

# 主函数：一株菌的所有指标
one_bug_metrics <- function(taxon, g, meta, pres_cut = 0){
  i <- pick_row(taxon, g)
  if(is.na(i)) return(NULL)
  v <- as.numeric(g[i, ])
  pres <- as.integer(v > pres_cut)

  df <- tibble(SampleID = colnames(g),
               abundance = v,
               presence = pres) |> 
        left_join(meta, by="SampleID")

  # 检出率
  prev_all  <- mean(df$presence)
  prev_sym  <- df |> group_by(symptom) |> summarise(prev=mean(presence), .groups="drop")
  prev_cst  <- df |> group_by(CST)     |> summarise(prev=mean(presence), .groups="drop")

  # OR: BPD vs no
  or_sym <- or_2x2(df$presence, df$symptom)
  # OR: CST2 vs CST1
  or_cst <- or_2x2(df$presence, df$CST)

  # 丰度差异（全量；若极零稀疏可切到非零子集再做一次）
  w_sym <- tryCatch(wilcox.test(abundance ~ symptom, data=df)$p.value, error=function(e) NA)
  w_cst <- tryCatch(wilcox.test(abundance ~ CST,     data=df)$p.value, error=function(e) NA)

  tibble(
    taxon = rownames(g)[i],
    n_sample = nrow(df),
    prev_all = prev_all,
    prev_BPD = prev_sym$prev[prev_sym$symptom=="BPD"],
    prev_no  = prev_sym$prev[prev_sym$symptom=="no"],
    prev_CST1= prev_cst$prev[prev_cst$CST=="CST1"],
    prev_CST2= prev_cst$prev[prev_cst$CST=="CST2"],
    OR_BPD   = or_sym$OR, LCL_BPD = or_sym$LCL, UCL_BPD=or_sym$UCL, p_BPD=or_sym$p, note_BPD=or_sym$note,
    OR_CST2v1= or_cst$OR, LCL_CST = or_cst$LCL, UCL_CST=or_cst$UCL, p_CST=or_cst$p, note_CST=or_cst$note,
    p_wilcox_BPD = w_sym,
    p_wilcox_CST = w_cst
  )
}

## ====== 批量跑 8 个目标属 ======
res_list <- lapply(taxa_target, one_bug_metrics, g=g, meta=meta)
res <- bind_rows(res_list)
# FDR 矫正
res <- res |>
  mutate(FDR_BPD = p.adjust(p_BPD, method="BH"),
         FDR_CST = p.adjust(p_CST, method="BH"),
         FDR_wilcox_BPD = p.adjust(p_wilcox_BPD, method="BH"),
         FDR_wilcox_CST = p.adjust(p_wilcox_CST, method="BH"))

write.csv(res, "candidate_taxa_screen_summary.csv", row.names = FALSE)
print(res)

## ====== 可选：快速出图（每个属 2 张图）======
outdir <- "candidate_taxa_plots"; dir.create(outdir, showWarnings = FALSE)
plot_one <- function(taxon){
  i <- pick_row(taxon, g); if(is.na(i)) return(NULL)
  df <- tibble(SampleID = colnames(g),
               abundance = as.numeric(g[i, ]),
               presence  = as.integer(g[i, ] > 0)) |>
        left_join(meta, by="SampleID")

  p1 <- ggplot(df, aes(symptom, abundance, fill=symptom))+
    geom_violin(trim=FALSE)+ geom_jitter(width=.1, alpha=.6, size=2)+
    scale_fill_manual(values=c("no"="#92B5CA","BPD"="#E69191"))+
    labs(title=paste0(taxon, " abundance by BPD"), x=NULL, y="Relative abundance")+
    theme_minimal(base_size = 13)

  p2 <- ggplot(df, aes(CST, abundance, fill=CST))+
    geom_violin(trim=FALSE)+ geom_jitter(width=.1, alpha=.6, size=2)+
    scale_fill_manual(values=c("CST1"="#92B5CA","CST2"="#E69191"))+
    labs(title=paste0(taxon, " abundance by CST"), x=NULL, y="Relative abundance")+
    theme_minimal(base_size = 13)

  ggsave(file.path(outdir, paste0(make.names(taxon), "_byBPD.png")), p1, width=5, height=4, dpi=300)
  ggsave(file.path(outdir, paste0(make.names(taxon), "_byCST.png")), p2, width=5, height=4, dpi=300)

  # 检出率条形图
  prev_df <- df |>
    pivot_longer(cols=c(symptom, CST), names_to="group", values_to="level") |>
    group_by(group, level) |>
    summarise(prev = mean(presence), .groups="drop")

  p3 <- ggplot(prev_df, aes(level, prev, fill=level))+
    geom_col(width=.6)+ facet_wrap(~group, scales="free_x")+
    scale_y_continuous(labels=scales::percent_format())+
    labs(title=paste0(taxon, " prevalence"), x=NULL, y="Prevalence")+
    theme_minimal(base_size = 13)+ theme(legend.position = "none")

  ggsave(file.path(outdir, paste0(make.names(taxon), "_prevalence.png")), p3, width=6.5, height=3.8, dpi=300)
}

invisible(lapply(taxa_target, plot_one))
cat("✅ 已输出：candidate_taxa_screen_summary.csv 以及 candidate_taxa_plots/*.png\n")


####根据检出率 + 组间差异 + 均值丰度排序 对标志菌属进行筛选
## ================== 0) 依赖（仅用于读取/画图；所有函数均显式命名空间调用） ==================
# install.packages(c("readr","tibble","dplyr","tidyr","ggplot2","scales"))  # 如未安装

## ================== 1) 读入数据 ==================
meta <- readr::read_csv("outputs/CST_group_assignment.csv", show_col_types = FALSE)

# 统一列名（防止文件中列名有差异）
if (!all(c("SampleID","CST") %in% names(meta))) {
  names(meta)[1:2] <- c("SampleID","CST")
}
meta <- meta |>
  dplyr::transmute(
    SampleID = as.character(.data$SampleID),
    CST      = factor(.data$CST, levels = c("CST1","CST2"))
  ) |>
  dplyr::filter(!is.na(.data$CST), .data$CST %in% c("CST1","CST2"))

# 差异菌属丰度表（第一列为菌属名，其余为样本列）
abund <- readr::read_csv("diff_genus_abundance.csv", show_col_types = FALSE) |>
  as.data.frame()
gen_col <- names(abund)[1]
rownames(abund) <- abund[[gen_col]]
abund[[gen_col]] <- NULL

## ================== 2) 宽转长并合并分组 ==================
df_long <- abund |>
  tibble::rownames_to_column("genus") |>
  tidyr::pivot_longer(
    cols = -genus, names_to = "SampleID", values_to = "abundance"
  ) |>
  dplyr::mutate(SampleID = as.character(.data$SampleID)) |>
  dplyr::left_join(meta[, c("SampleID","CST")], by = "SampleID") |>
  dplyr::filter(!is.na(.data$CST))

## ================== 3) 每个菌在 CST1 / CST2 的均值丰度、检出率 + OR、log2FC ==================
stats_df <- df_long |>
  dplyr::group_by(.data$genus, .data$CST) |>
  dplyr::summarise(
    mean_abundance = mean(.data$abundance, na.rm = TRUE),
    prevalence     = mean(.data$abundance > 0, na.rm = TRUE),
    .groups = "drop"
  ) |>
  tidyr::pivot_wider(
    names_from  = .data$CST,
    values_from = c(.data$mean_abundance, .data$prevalence)
  ) |>
  dplyr::mutate(
    eps          = 1e-6,  # 防 0
    log2FC_abund = log2( ( .data$mean_abundance_CST1 + eps ) /
                           ( .data$mean_abundance_CST2 + eps ) ),
    OR_prev      = ( ( .data$prevalence_CST1 + eps ) / (1 - .data$prevalence_CST1 + eps) ) /
      ( ( .data$prevalence_CST2 + eps ) / (1 - .data$prevalence_CST2 + eps) )
  ) |>
  dplyr::select(-.data$eps)

## ================== 4) 统计学检验：Wilcoxon(丰度) + Fisher(检出率) 并做 BH 矫正 ==================
# 4.1 Wilcoxon：每个 genus 比较 CST1 vs CST2 的丰度
wilcox_df <- df_long |>
  dplyr::group_by(.data$genus) |>
  dplyr::summarise(
    p_wilcox = tryCatch(
      stats::wilcox.test(
        x = .data$abundance[.data$CST == "CST1"],
        y = .data$abundance[.data$CST == "CST2"]
      )$p.value, error = function(e) NA_real_
    ),
    .groups = "drop"
  )

# 4.2 Fisher：presence(>0) × CST 的 2×2
present_tab <- df_long |>
  dplyr::mutate(present = .data$abundance > 0) |>
  dplyr::group_by(.data$genus, .data$CST) |>
  dplyr::summarise(n = dplyr::n(), pos = sum(.data$present, na.rm = TRUE), .groups = "drop") |>
  tidyr::pivot_wider(names_from = .data$CST, values_from = c(.data$n, .data$pos), values_fill = 0)

fisher_df <- present_tab |>
  dplyr::rowwise() |>
  dplyr::mutate(
    fisher_p = tryCatch({
      a <- .data$pos_CST1
      b <- .data$n_CST1 - .data$pos_CST1
      c <- .data$pos_CST2
      d <- .data$n_CST2 - .data$pos_CST2
      stats::fisher.test(matrix(c(a,b,c,d), nrow = 2))$p.value
    }, error = function(e) NA_real_)
  ) |>
  dplyr::ungroup() |>
  dplyr::select(.data$genus, .data$fisher_p)

# 4.3 合并 p 值并 BH
res <- stats_df |>
  dplyr::left_join(wilcox_df, by = "genus") |>
  dplyr::left_join(fisher_df, by = "genus") |>
  dplyr::mutate(
    FDR_wilcox = stats::p.adjust(.data$p_wilcox, method = "BH"),
    FDR_fisher = stats::p.adjust(.data$fisher_p, method = "BH")
  )

## ================== 5) 重要性打分（合成分数） ==================
# 兼顾丰度差异、检出率差异、显著性（-log10 FDR）
res <- res |>
  dplyr::mutate(
    imp_abund = dplyr::if_else(is.finite(.data$log2FC_abund), abs(.data$log2FC_abund), 0),
    imp_prev  = dplyr::if_else(is.finite(log(abs(.data$OR_prev))), abs(log(abs(.data$OR_prev))), 0),
    imp_sig   = -log10(pmax(pmin(.data$FDR_wilcox, .data$FDR_fisher, na.rm = TRUE), 1e-300)),
    imp_abund_s = scales::rescale(.data$imp_abund, to = c(0, 1), na.rm = TRUE),
    imp_prev_s  = scales::rescale(.data$imp_prev,  to = c(0, 1), na.rm = TRUE),
    imp_sig_s   = scales::rescale(.data$imp_sig,   to = c(0, 1), na.rm = TRUE),
    composite   = .data$imp_abund_s + .data$imp_prev_s + .data$imp_sig_s,
    direction   = dplyr::case_when(
      .data$log2FC_abund >  0 ~ "CST1",
      .data$log2FC_abund <  0 ~ "CST2",
      TRUE                    ~ dplyr::if_else(.data$OR_prev >= 1, "CST1", "CST2")
    )
  )

# 导出完整表
readr::write_csv(res, "genus_CST_stats_full.csv")

## ================== 6) Top20 图（合成重要性分数） ==================
top20 <- res |>
  dplyr::arrange(dplyr::desc(.data$composite)) |>
  dplyr::slice(1:20) |>
  dplyr::mutate(genus = factor(.data$genus, levels = rev(.data$genus)))

p <- ggplot2::ggplot(top20, ggplot2::aes(x = .data$composite, y = .data$genus, color = .data$direction)) +
  ggplot2::geom_point(size = 3) +
  ggplot2::scale_color_manual(values = c(CST1 = "#4C9BD6", CST2 = "#E67676")) +
  ggplot2::labs(
    x = "Importance score (composite)",
    y = NULL,
    title = "Top 20 genera by composite importance"
  ) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(
    panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "right"
  )

ggplot2::ggsave("genus_top20_importance.pdf", p, width = 7.2, height = 6.0, device = cairo_pdf)
ggplot2::ggsave("genus_top20_importance.png", p, width = 7.2, height = 6.0, dpi = 300)

## ================== 7) 同时给出每个菌的“均值丰度 + 检出率 + OR + p/FDR”的汇总表 ==================
summary_tbl <- res |>
  dplyr::select(
    genus,
    mean_abundance_CST1, mean_abundance_CST2,
    prevalence_CST1, prevalence_CST2,
    log2FC_abund, OR_prev,
    p_wilcox, FDR_wilcox,
    fisher_p, FDR_fisher,
    composite, direction
  ) |>
  dplyr::arrange(dplyr::desc(.data$composite))

readr::write_csv(summary_tbl, "genus_CST_summary_for_reporting.csv")

message("✅ 全流程完成：已输出\n- genus_CST_stats_full.csv\n- genus_CST_summary_for_reporting.csv\n- genus_top20_importance.pdf / .png")



## ================== 8) Bubble plot (English) ==================
bubble_df_en <- res |>
  dplyr::mutate(
    log10OR     = log10(pmax(.data$OR_prev, 1e-300)),
    FDR_min     = pmax(pmin(.data$FDR_wilcox, .data$FDR_fisher, na.rm = TRUE), 1e-300),
    neglog10FDR = -log10(.data$FDR_min),
    quadrant_en = dplyr::case_when(
      .data$log2FC_abund >  0 & .data$log10OR >  0 ~ "Consistent: CST1 up",
      .data$log2FC_abund <  0 & .data$log10OR <  0 ~ "Consistent: CST2 up",
      .data$log2FC_abund >  0 & .data$log10OR <  0 ~ "Discordant: abundance CST1 up / prevalence CST2 up",
      .data$log2FC_abund <  0 & .data$log10OR >  0 ~ "Discordant: abundance CST2 up / prevalence CST1 up",
      TRUE ~ "Boundary"
    )
  )

p_bubble_en <- ggplot2::ggplot(
  bubble_df_en,
  ggplot2::aes(x = .data$log2FC_abund, y = .data$log10OR, color = .data$direction, size = .data$neglog10FDR)
) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.4, linetype = "dashed") +
  ggplot2::geom_vline(xintercept = 0, linewidth = 0.4, linetype = "dashed") +
  ggplot2::geom_point(alpha = 0.85) +
  ggplot2::scale_color_manual(values = c(CST1 = "#4C9BD6", CST2 = "#E67676")) +
  ggplot2::scale_size_continuous(name = expression("-log"[10]*"(FDR)"), range = c(1.5, 6)) +
  ggplot2::labs(
    x = expression("log"[2]*"(FC of abundance, CST1/CST2)"),
    y = expression("log"[10]*"(OR of prevalence, CST1/CST2)"),
    title = "Abundance × Prevalence: dual-evidence bubble plot",
    color = "Direction"
  ) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(
    panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "right"
  )

ggplot2::ggsave("genus_bubble_evidence_en.pdf", p_bubble_en, width = 7.8, height = 6.2, device = cairo_pdf)
ggplot2::ggsave("genus_bubble_evidence_en.png", p_bubble_en, width = 7.8, height = 6.2, dpi = 300)

## ================== 9) Bar chart (English): Top10 by mean abundance ==================
top10_by_dir_en <- res |>
  dplyr::arrange(dplyr::desc(.data$composite)) |>
  dplyr::group_by(.data$direction) |>
  dplyr::slice_head(n = 10) |>
  dplyr::ungroup() |>
  dplyr::mutate(order_val = dplyr::if_else(.data$direction == "CST1", .data$mean_abundance_CST1, .data$mean_abundance_CST2))

ab_bar_df_en <- top10_by_dir_en |>
  tidyr::pivot_longer(
    cols = c(.data$mean_abundance_CST1, .data$mean_abundance_CST2),
    names_to = "group", values_to = "mean_abundance"
  ) |>
  dplyr::mutate(group = dplyr::recode(.data$group, mean_abundance_CST1 = "CST1", mean_abundance_CST2 = "CST2"))

p_ab_bar_en <- ggplot2::ggplot(
  ab_bar_df_en,
  ggplot2::aes(x = .data$mean_abundance, y = stats::reorder(.data$genus, .data$order_val), fill = .data$group)
) +
  ggplot2::geom_col(position = "dodge", width = 0.7) +
  ggplot2::facet_wrap(~ direction, scales = "free_y") +
  ggplot2::scale_fill_manual(values = c(CST1 = "#4C9BD6", CST2 = "#E67676")) +
  ggplot2::scale_x_continuous(labels = scales::percent_format(accuracy = 0.1)) +
  ggplot2::labs(
    x = "Mean relative abundance",
    y = NULL,
    fill = "Group",
    title = "Top 10 (by composite) per direction: mean relative abundance"
  ) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(
    panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "right"
  )

ggplot2::ggsave("genus_top10_mean_abundance_by_direction_en.pdf", p_ab_bar_en, width = 8.6, height = 6.8, device = cairo_pdf)
ggplot2::ggsave("genus_top10_mean_abundance_by_direction_en.png", p_ab_bar_en, width = 8.6, height = 6.8, dpi = 300)

## ================== 10) Bar chart (English): Top10 by prevalence ==================
top10_by_dir_prev_en <- res |>
  dplyr::arrange(dplyr::desc(.data$composite)) |>
  dplyr::group_by(.data$direction) |>
  dplyr::slice_head(n = 10) |>
  dplyr::ungroup() |>
  dplyr::mutate(order_prev = dplyr::if_else(.data$direction == "CST1", .data$prevalence_CST1, .data$prevalence_CST2))

prev_bar_df_en <- top10_by_dir_prev_en |>
  tidyr::pivot_longer(
    cols = c(.data$prevalence_CST1, .data$prevalence_CST2),
    names_to = "group", values_to = "prevalence"
  ) |>
  dplyr::mutate(group = dplyr::recode(.data$group, prevalence_CST1 = "CST1", prevalence_CST2 = "CST2"))

p_prev_bar_en <- ggplot2::ggplot(
  prev_bar_df_en,
  ggplot2::aes(x = .data$prevalence, y = stats::reorder(.data$genus, .data$order_prev), fill = .data$group)
) +
  ggplot2::geom_col(position = "dodge", width = 0.7) +
  ggplot2::facet_wrap(~ direction, scales = "free_y") +
  ggplot2::scale_fill_manual(values = c(CST1 = "#4C9BD6", CST2 = "#E67676")) +
  ggplot2::scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  ggplot2::labs(
    x = "Prevalence",
    y = NULL,
    fill = "Group",
    title = "Top 10 (by composite) per direction: prevalence"
  ) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(
    panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.8),
    legend.position = "right"
  )

ggplot2::ggsave("genus_top10_prevalence_by_direction_en.pdf", p_prev_bar_en, width = 8.6, height = 6.8, device = cairo_pdf)
ggplot2::ggsave("genus_top10_prevalence_by_direction_en.png", p_prev_bar_en, width = 8.6, height = 6.8, dpi = 300)

## ================== 11) Consistency matrix (English) ==================
quad_df_en <- bubble_df_en |>
  dplyr::mutate(
    abund_dir_en = dplyr::if_else(.data$log2FC_abund >= 0, "Abundance CST1 up", "Abundance CST2 up"),
    prev_dir_en  = dplyr::if_else(.data$log10OR      >= 0, "Prevalence CST1 up", "Prevalence CST2 up")
  ) |>
  dplyr::count(.data$abund_dir_en, .data$prev_dir_en, name = "n") |>
  tidyr::complete(
    abund_dir_en = c("Abundance CST2 up","Abundance CST1 up"),
    prev_dir_en  = c("Prevalence CST2 up","Prevalence CST1 up"),
    fill = list(n = 0)
  )

p_quad_en <- ggplot2::ggplot(
  quad_df_en,
  ggplot2::aes(x = .data$abund_dir_en, y = .data$prev_dir_en, fill = .data$n)
) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::geom_text(ggplot2::aes(label = .data$n), fontface = "bold") +
  ggplot2::scale_fill_gradient(low = "#F1F5F9", high = "#1F77B4") +
  ggplot2::labs(
    x = NULL, y = NULL,
    fill = "Number of genera",
    title = "Consistency matrix (abundance × prevalence)"
  ) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(
    panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.text.x  = ggplot2::element_text(angle = 0, hjust = 0.5),
    legend.position = "right"
  )

ggplot2::ggsave("genus_consistency_quadrant_matrix_en.pdf", p_quad_en, width = 6.0, height = 5.2, device = cairo_pdf)
ggplot2::ggsave("genus_consistency_quadrant_matrix_en.png", p_quad_en, width = 6.0, height = 5.2, dpi = 300)

## ================== 12) Export discordant genera list (English) ==================
disagree_tbl_en <- bubble_df_en |>
  dplyr::filter(sign(.data$log2FC_abund) != sign(.data$log10OR)) |>
  dplyr::select(
    .data$genus,
    .data$mean_abundance_CST1, .data$mean_abundance_CST2,
    .data$prevalence_CST1, .data$prevalence_CST2,
    .data$log2FC_abund, .data$OR_prev, .data$log10OR,
    .data$p_wilcox, .data$FDR_wilcox, .data$fisher_p, .data$FDR_fisher,
    .data$composite, .data$direction, .data$quadrant_en
  ) |>
  dplyr::arrange(dplyr::desc(.data$composite))

readr::write_csv(disagree_tbl_en, "genus_direction_disagreement_list_en.csv")

message("✅ English-only figures exported:\n- genus_bubble_evidence_en.pdf / .png\n- genus_top10_mean_abundance_by_direction_en.pdf / .png\n- genus_top10_prevalence_by_direction_en.pdf / .png\n- genus_consistency_quadrant_matrix_en.pdf / .png\nAnd table: genus_direction_disagreement_list_en.csv")
## ================== 12) 分歧属清单（丰度与检出率方向相反）导出 ==================
disagree_tbl <- bubble_df |>
  dplyr::filter(sign(.data$log2FC_abund) != sign(.data$log10OR)) |>
  dplyr::select(
    .data$genus,
    .data$mean_abundance_CST1, .data$mean_abundance_CST2,
    .data$prevalence_CST1, .data$prevalence_CST2,
    .data$log2FC_abund, .data$OR_prev, .data$log10OR,
    .data$p_wilcox, .data$FDR_wilcox, .data$fisher_p, .data$FDR_fisher,
    .data$composite, .data$direction, .data$quadrant
  ) |>
  dplyr::arrange(dplyr::desc(.data$composite))

readr::write_csv(disagree_tbl, "genus_direction_disagreement_list.csv")

message("✅ 追加图件已输出：\n- genus_bubble_evidence.pdf / .png\n- genus_top10_mean_abundance_by_direction.pdf / .png\n- genus_top10_prevalence_by_direction.pdf / .png\n- genus_consistency_quadrant_matrix.pdf / .png\n并导出：genus_direction_disagreement_list.csv")

