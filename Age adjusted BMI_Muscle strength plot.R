# 1. Load required libraries
library(dplyr)
library(ggplot2)
library(patchwork)
library(grid)

# 2. Read and prepare the data
data <- read.csv("~/Desktop/cd_data.csv", check.names = FALSE, stringsAsFactors = FALSE)
colnames(data) <- c(
  "ID","Gr","Group","Age","Height_cm","Bodymass_kg","BMI",
  "Visceral_fat","sVisceral_fat","Subcutaneous_fat",
  "HGS_kg","Leg_strength_kg","WB_lean_kg","sWB_lean_kg","WB_PhA"
)

data <- data %>%
  mutate(
    BMI_resid   = residuals(lm(BMI             ~ Age, data = .)),
    Leg_resid   = residuals(lm(Leg_strength_kg ~ Age, data = .)),
    HGS_resid   = residuals(lm(HGS_kg          ~ Age, data = .)),
    PhA_resid   = residuals(lm(WB_PhA          ~ Age, data = .)),
    Group_label = ifelse(Group == 0, "Control", "Dysmenorrhea")
  )

# 3. Define aesthetics
group_colors <- c("Control" = "gray60", "Dysmenorrhea" = "black")
group_shapes <- c("Control" = 16,       "Dysmenorrhea" = 17)

common_theme <- theme_minimal(base_size = 12, base_family = "Times") +
  theme(
    panel.grid       = element_blank(),
    panel.background = element_blank(),
    axis.line        = element_line(color = "black"),
    legend.key       = element_blank(),
    aspect.ratio     = 1,
    legend.text      = element_text(size = 12),
    axis.text        = element_text(size = 12),
    axis.title       = element_text(size = 12)
  )

# 4. Build the four scatterplots without r-value annotations

p1 <- ggplot(data, aes(x = BMI_resid, y = HGS_resid, color = Group_label, shape = Group_label)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, aes(group = Group_label)) +
  scale_color_manual(values = group_colors) +
  scale_shape_manual(values = group_shapes) +
  labs(x = "Age-adjusted BMI", y = "Age-adjusted HGS, kg") +
  common_theme +
  coord_cartesian(clip = "off")

p2 <- ggplot(data, aes(x = BMI_resid, y = Leg_resid, color = Group_label, shape = Group_label)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, aes(group = Group_label)) +
  scale_color_manual(values = group_colors) +
  scale_shape_manual(values = group_shapes) +
  labs(x = "Age-adjusted BMI", y = "Age-adjusted Leg Strength, kg") +
  common_theme +
  coord_cartesian(clip = "off")

p3 <- ggplot(data, aes(x = BMI_resid, y = PhA_resid, color = Group_label, shape = Group_label)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, aes(group = Group_label)) +
  scale_color_manual(values = group_colors) +
  scale_shape_manual(values = group_shapes) +
  labs(x = "Age-adjusted BMI", y = "Age-adjusted Phase Angle") +
  common_theme +
  coord_cartesian(clip = "off")

# 4th plot: Leg Strength vs Phase Angle
p4 <- ggplot(data, aes(x = Leg_resid, y = PhA_resid, color = Group_label, shape = Group_label)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE, aes(group = Group_label)) +
  scale_color_manual(values = group_colors) +
  scale_shape_manual(values = group_shapes) +
  labs(x = "Age-adjusted Leg Strength, kg", y = "Age-adjusted Phase Angle") +
  common_theme +
  coord_cartesian(clip = "off")

# 5. Combine into a 2×2 grid with shared legend
final_plot <- (p1 + p2) / (p3 + p4) +
  plot_layout(guides = "collect") &
  theme(
    legend.position      = "top",
    legend.justification = "center",
    legend.title         = element_blank()
  )

# 6. Display the combined figure
print(final_plot)





