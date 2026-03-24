###############################################################################
# Extract PC coords from QIIME2 Emperor .qzv and plot PC1–PC2
# - Optional ellipse (can be turned OFF)
# - Marginal densities: FILL ONLY (no outline lines)
# - Scatter panel square; only left/bottom axis lines
# v1.7  2026-02-25
###############################################################################

## -------------------- 0) Packages --------------------
pkgs <- c("jsonlite","data.table","dplyr","ggplot2","ggExtra","stringr")
to_install <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if(length(to_install) > 0) install.packages(to_install)

library(jsonlite)
library(data.table)
library(dplyr)
library(ggplot2)
library(ggExtra)
library(stringr)

## -------------------- 1) Inputs --------------------
qzv_file  <- "subject_biplot_otu_Week2.qzv"

# 必须是 subject-level metadata（ID 与 .qzv 点ID一致）
meta_file <- "subject_metadata.tsv"

meta_id_col <- "#SampleID"
outcome_col <- "Outcome"
out_prefix  <- "plot_CTF_subject_biplot_Week2"

# ---- controls ----
draw_ellipse    <- TRUE   # <<< 置信区间开关：TRUE/FALSE
ellipse_level   <- 0.80    # 默认90%（仅当 draw_ellipse=TRUE 时生效）
point_size      <- 2.0
point_alpha     <- 0.85
ellipse_alpha   <- 0.12
ellipse_linewd  <- 0.05

density_adjust  <- 1.0
density_alpha   <- 0.25    # 阴影透明度（越大越实）

## ---- optional PERMANOVA annotation (keep if you need; set NA to disable) ----
permanova_F   <- 0.505   # e.g., 4.184 0.505
permanova_P   <- 0.678   # e.g., 0.004 0.678
permanova_pos <- "topleft"  # "topleft" or "bottomleft"

## -------------------- 2) Read emperor.html from .qzv --------------------
zip_list <- unzip(qzv_file, list = TRUE)$Name
emp_html_path <- zip_list[grepl("data/emperor\\.html$", zip_list)]
if (length(emp_html_path) != 1) stop("qzv 中未唯一找到 data/emperor.html")

html <- paste(readLines(unz(qzv_file, emp_html_path), warn = FALSE, encoding = "UTF-8"),
              collapse = "\n")
m <- str_match(html, "(?s)var\\s+data\\s*=\\s*(\\{.*?\\})\\s*;\\s*\\n\\s*var\\s+plot")
if (is.na(m[1,2])) stop("未匹配到 emperor.html 中的 `var data = {...};`")

data_obj <- fromJSON(m[1,2])
dec  <- data_obj$plot$decomposition
ids  <- dec$sample_ids
xyz  <- dec$coordinates
perc <- dec$percents_explained

coord_df <- data.frame(
  SampleID = as.character(ids),
  PC1 = as.numeric(xyz[,1]),
  PC2 = as.numeric(xyz[,2]),
  PC3 = as.numeric(xyz[,3])
)
fwrite(coord_df, paste0(out_prefix, "_PC_coordinates.tsv"), sep="\t", quote=FALSE)

xlab <- sprintf("PC1 (%.2f%% explained)", as.numeric(perc[1]))
ylab <- sprintf("PC2 (%.2f%% explained)", as.numeric(perc[2]))

## -------------------- 3) Read metadata & merge --------------------
meta <- fread(meta_file, sep="\t", header=TRUE, check.names=FALSE)
if (!(meta_id_col %in% names(meta))) stop("metadata 找不到ID列：", meta_id_col)
if (!(outcome_col %in% names(meta))) stop("metadata 找不到分组列：", outcome_col)

setnames(meta, meta_id_col, "SampleID")
meta$SampleID <- as.character(meta$SampleID)

dat <- coord_df %>% inner_join(as.data.frame(meta), by="SampleID")
if (nrow(dat) == 0) stop("合并后为0行：metadata ID 与 qzv 点ID不一致（需 subject-level ID）")

# Outcome order (optional)
if(all(c("CON","BPD","NEC","BPD_NEC") %in% unique(dat[[outcome_col]]))){
  dat[[outcome_col]] <- factor(dat[[outcome_col]], levels=c("CON","BPD","NEC","BPD_NEC"))
} else {
  dat[[outcome_col]] <- factor(dat[[outcome_col]])
}

dat_ellipse <- dat %>%
  group_by(.data[[outcome_col]]) %>%
  filter(n() >= 3) %>%
  ungroup()

## -------------------- 4) Palette (CON green) --------------------
pal_vals <- c(
  CON     = "#81B21F",
  BPD     = "#33ABC1",
  NEC     = "#FCC41E",
  BPD_NEC = "#ED8828"
)
# 若你的 Outcome 水平不是这4个，自动截取/匹配
pal_vals <- pal_vals[intersect(names(pal_vals), levels(dat[[outcome_col]]))]
# 若仍有缺失水平，用默认补齐
missing_lvls <- setdiff(levels(dat[[outcome_col]]), names(pal_vals))
if(length(missing_lvls) > 0){
  extra <- scales::hue_pal()(length(missing_lvls))
  names(extra) <- missing_lvls
  pal_vals <- c(pal_vals, extra)
}

## -------------------- 5) Base scatter --------------------
p_scatter <- ggplot(dat, aes(x=PC1, y=PC2, color=.data[[outcome_col]])) +
  geom_point(size=point_size, alpha=point_alpha) +
  scale_color_manual(values=pal_vals, drop=FALSE) +
  # 给 ggMarginal 用的 fill scale（即使主图没用 fill 也要保留）
  scale_fill_manual(values=pal_vals, drop=FALSE) +
  labs(
    title = "CTF subject biplot",
    subtitle = sprintf("PC1 vs PC2; colored by %s%s",
                       outcome_col,
                       if(draw_ellipse) sprintf("; ellipse = %.0f%% CI", ellipse_level*100) else ""),
    x = xlab, y = ylab,
    color = "Outcome"
  ) +
  coord_equal() +
  theme_classic(base_size = 13) +
  theme(
    axis.title = element_text(face="bold"),
    plot.title = element_text(face="bold"),
    legend.position = "bottom",
    legend.title = element_text(face="bold"),
    aspect.ratio = 1
  )

# Optional ellipse
if (isTRUE(draw_ellipse)) {
  p_scatter <- p_scatter +
    stat_ellipse(
      data = dat_ellipse,
      aes(fill=.data[[outcome_col]]),
      type="norm", level=ellipse_level,
      geom="polygon", alpha=ellipse_alpha, color=NA,
      show.legend = FALSE
    ) +
    stat_ellipse(
      data = dat_ellipse,
      aes(group=.data[[outcome_col]]),
      type="norm", level=ellipse_level,
      linewidth=ellipse_linewd,
      show.legend = FALSE
    )
}

# Optional PERMANOVA label
if (!is.na(permanova_F) && !is.na(permanova_P)) {
  x_rng <- range(dat$PC1, na.rm=TRUE); y_rng <- range(dat$PC2, na.rm=TRUE)
  x_pad <- 0.03 * diff(x_rng); y_pad <- 0.03 * diff(y_rng)
  if (tolower(permanova_pos) == "bottomleft") {
    x_anno <- x_rng[1] + x_pad; y_anno <- y_rng[1] + y_pad; vjust <- 0
  } else {
    x_anno <- x_rng[1] + x_pad; y_anno <- y_rng[2] - y_pad; vjust <- 1
  }
  p_scatter <- p_scatter +
    annotate("text", x=x_anno, y=y_anno,
             label=sprintf("PERMANOVA\nF = %.2f, p = %.3g", permanova_F, permanova_P),
             hjust=0, vjust=vjust, size=4.0, color="black")
}

## -------------------- 6) Marginal densities: FILL ONLY (no outline) --------------------
p_final <- ggExtra::ggMarginal(
  p_scatter,
  type = "density",
  margins = "both",
  groupFill   = TRUE,
  groupColour = TRUE,     # 不画按组的线条
  alpha  = density_alpha,
  size   = 5,
  adjust = density_adjust,
  #colour = NA,             # 关键：去掉密度曲线边框线
  linewidth = 0.05
)

## -------------------- 7) Save --------------------
ggsave(paste0("CTF/4 CTF_Plot/", out_prefix, "_PC12_Density.pdf"),
       p_final, width=6, height=5.8)
ggsave(paste0("CTF/4 CTF_Plot/", out_prefix, "_PC12_Density.png"),
       p_final, width=6, height=5.8, dpi=300)