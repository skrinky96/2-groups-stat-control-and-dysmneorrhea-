## PC1 and PC2 at 0.25, metabolites selection
# 1. Read & preprocess
df <- read.csv(
  file.path(Sys.getenv("HOME"), "Desktop", "mcd_data.csv"),
  stringsAsFactors = FALSE, check.names = FALSE
)

# 2. Identify metabolite columns and coerce to numeric
met_cols <- grep("\\(nmol/mg CRE\\)$", names(df), value = TRUE)
df[met_cols] <- lapply(df[met_cols], function(x) as.numeric(as.character(x)))

# 3. Impute missing by column median
for(col in met_cols) {
  m <- median(df[[col]], na.rm=TRUE)
  df[[col]][is.na(df[[col]])] <- m
}

# 4. Drop zero‑variance columns
vars <- sapply(df[met_cols], var, na.rm=TRUE)
met_cols <- setdiff(met_cols, names(vars)[vars == 0])

# 5. Scale and run PCA
mat     <- scale(df[met_cols], center=TRUE, scale=TRUE)
pca_res <- prcomp(mat, center=FALSE, scale.=FALSE)

# 6. Extract loadings and apply 0.25 cutoff
loadings <- pca_res$rotation[,1:2]
colnames(loadings) <- c("PC1","PC2")

# PC1‑stayers
pc1_sel <- rownames(loadings)[ abs(loadings[,"PC1"]) >= 0.25 ]

# PC2‑stayers
pc2_sel <- rownames(loadings)[ abs(loadings[,"PC2"]) >= 0.25 ]

# 7. Print results
cat("PC1-stayers (|loading| ≥ 0.25):\n"); print(pc1_sel)
cat("\nPC2-stayers (|loading| ≥ 0.25):\n"); print(pc2_sel)









######## Graph
# [Keep all your data processing steps 1-6 the same...]

# 7. Enhanced Plot with reduced side margins (FIXED VERSION)
install.packages("ggrepel")
library(ggplot2)
library(ggrepel)
ggplot(loadings, aes(x = PC1, y = PC2)) +
  geom_point(color = "steelblue", size = 3, alpha = 0.7) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "gray60") +
  geom_hline(yintercept = c(-0.25, 0.25), linetype = "dashed", color = "gray60") +
  geom_text_repel(
    aes(label = ifelse(abs(PC1) >= 0.25 | abs(PC2) >= 0.25, rownames(loadings), "")),  # Fixed label mapping
    family = "Times New Roman",
    size = 4,
    box.padding = 0.5,
    point.padding = 0.3,
    segment.size = 0.3,
    segment.color = "gray50",
    min.segment.length = 0.2,
    max.overlaps = 20
  ) +
  labs(
    x = "PC1 Loading",
    y = "PC2 Loading",
    title = "Metabolite loadings on principal components",
    subtitle = "Labels show metabolites with |loading| ≥ 0.25 on either PC1 or PC2",
    caption = "Dashed lines indicate |loading| = 0.25 threshold"
  ) +
  theme_minimal(base_family = "Times New Roman", base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank(),
    aspect.ratio = 1,
    plot.margin = margin(15, 5, 15, 5)  # Reduced right and left margins
  ) +
  scale_x_continuous(expand = expansion(mult = 0.05)) +  # Reduced x-axis expansion
  scale_y_continuous(expand = expansion(mult = 0.1)) +
  coord_fixed()








######### Heat map spearman correlation between Selected metablites and body composition varibales
library(dplyr)
library(ggplot2)

# 1. Prepare heatmap data: relabel groups & BC names, compute labels
heat_df <- results_long %>%
  mutate(
    Gr = recode(Gr,
                CTF = "Control group",
                DMF = "Dysmenorrhea group"),
    BC = recode(BC,
                `Age`              = "Age",
                `BMI`              = "BMI",
                `Visceral fat`     = "Visceral fat",
                `subcutaneous fat` = "Subcutaneous fat",
                `WB lean, kg`      = "WB LST",
                `WB PhA`           = "Phase angle")
  ) %>%
  mutate(
    BC         = factor(BC, levels = c("Age","BMI","Visceral fat",
                                       "Subcutaneous fat","WB LST","Phase angle")),
    Metabolite = factor(Metabolite, levels = rev(unique(Metabolite))),
    label      = sprintf("%.2f%s", rho, ifelse(p_value < 0.05, "*", ""))
  )

# 2. Plot heatmap with Times New Roman, font size 14, plain text
ggplot(heat_df, aes(x = BC, y = Metabolite, fill = rho)) +
  geom_tile(color = "white") +
  geom_text(aes(label = label),
            size   = 5,                   # approx. 14 pt in geom_text units
            family = "Times New Roman",
            fontface = "plain",
            color  = "black") +
  scale_fill_gradient2(
    low      = "blue",
    mid      = "white",
    high     = "red",
    midpoint = 0,
    limits   = c(-1, 1),
    name     = expression(rho)
  ) +
  facet_wrap(~ Gr, nrow = 1, strip.position = "top") +
  labs(
    x = "Body composition variable",
    y = "Urine metabolite"
  ) +
  theme_minimal(base_family = "Times New Roman", base_size = 14) +  # base text size 14 pt
  theme(
    text            = element_text(family = "Times New Roman", size = 14, color = "black", face = "plain"),
    axis.title      = element_text(color = "black", face = "plain", size = 14),
    axis.text.x     = element_text(angle = 45, hjust = 1, color = "black", face = "plain", size = 14),
    axis.text.y     = element_text(color = "black", face = "plain", size = 14),
    strip.text      = element_text(color = "black", family = "Times New Roman", size = 14, face = "plain"),
    panel.grid      = element_blank()
  )















### Scatter plot WB-PhA and metabolites 
#–– load packages
library(dplyr)
library(ggplot2)
library(patchwork)

#–– read & clean
df <- read.csv(
  file.path(Sys.getenv("HOME"), "Desktop", "mcd_data.csv"),
  stringsAsFactors = FALSE, check.names = FALSE
)
df <- df[, !(is.na(names(df)) | names(df) == "")]
df$Gr <- factor(df$Gr, levels = c("CTF", "DMF"))

#–– coerce to numeric
vars <- c("WB PhA",
          "Gr3P(nmol/mg CRE)",
          "C2-AC(nmol/mg CRE)", 
          "Total AC(nmol/mg CRE)")
for(v in vars) df[[v]] <- as.numeric(as.character(df[[v]]))

#–– close any open devices
while(!is.null(dev.list())) dev.off()

#–– shape & color mapping
shape_map <- c(CTF = 16, DMF = 17)  # 16: filled circle, 17: filled triangle
color_map <- c(CTF = "gray50", DMF = "black")  # Gray for CTF, Black for DMF

#–– build list of plots
plots <- lapply(vars[-1], function(met) {
  # Calculate correlations
  stats <- df %>%
    group_by(Gr) %>%
    dplyr::summarize(
      rho = cor(`WB PhA`, .data[[met]], method = "spearman", use = "complete.obs"),
      p = cor.test(`WB PhA`, .data[[met]], method = "spearman", exact = FALSE)$p.value,
      xpos = min(`WB PhA`, na.rm = TRUE),
      ypos = max(.data[[met]], na.rm = TRUE) * 0.9,
      .groups = "drop"
    )
  
  # Create annotation text for each group
  ctf_text <- sprintf("CTF: ρ = %.2f, p = %.3f", 
                      stats$rho[stats$Gr == "CTF"], 
                      stats$p[stats$Gr == "CTF"])
  dmf_text <- sprintf("DMF: ρ = %.2f, p = %.3f", 
                      stats$rho[stats$Gr == "DMF"], 
                      stats$p[stats$Gr == "DMF"])
  
  ggplot(df, aes(x = `WB PhA`, y = .data[[met]])) +
    geom_point(aes(shape = Gr, color = Gr), size = 3) +
    geom_smooth(aes(group = Gr, color = Gr), method = "lm", se = FALSE) +
    # Add correlation text in organized manner
    annotate("text", 
             x = min(df$`WB PhA`, na.rm = TRUE),
             y = max(df[[met]], na.rm = TRUE) * 0.95,
             label = ctf_text,
             color = "gray50",
             hjust = 0, vjust = 1,
             size = 4) +
    annotate("text", 
             x = min(df$`WB PhA`, na.rm = TRUE),
             y = max(df[[met]], na.rm = TRUE) * 0.85,
             label = dmf_text,
             color = "black",
             hjust = 0, vjust = 1,
             size = 4) +
    labs(x = "WB PhA", y = met) +
    scale_shape_manual(values = shape_map) +
    scale_color_manual(values = color_map) +
    theme_classic(base_family = "Times", base_size = 12) +
    theme(
      legend.position = "top",
      legend.title = element_blank(),
      aspect.ratio = 1.5
    ) +
    # Force same x-axis limits for all groups
    scale_x_continuous(limits = range(df$`WB PhA`, na.rm = TRUE))
})

#–– combine plots
combined <- wrap_plots(plots, ncol = 3) + 
  plot_layout(guides = "collect") & 
  theme(legend.position = "top")

print(combined)
