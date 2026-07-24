

### Drought response in glacier-fed stream strains


#Load libraries
library(tidyverse)
library(growthcurver)
library(tools)
library(factoextra)
library(vegan)
library(ggpubr)
library(ggrepel)
library(ggnewscale)
library(microtrait)
library(gRodon)
library(forcats)
library(ape)
library(ggnewscale)
library(pheatmap)

setwd("~/Drought-response-strains")
set.seed(19950930)


##Survival analysis

#Load data
metadata <- read.csv("Data/metadata_wells.csv")
isolate_number <- read.csv("Data/isolate_number.csv")
isolates_taxonomy <- read.delim("Data/gtdbtk.bac120.summary.tsv", sep="\t") %>% 
  dplyr::rename(Name = user_genome) %>% 
  mutate(Name = sub("\\.fna$", "", Name)) %>% 
  mutate(classification = gsub(".__", "", classification)) %>% 
  mutate(classification = gsub("_.", "", classification)) %>% 
  separate(classification, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"), ";") %>% 
  mutate(id= as.character(sub(".*?_([0-9]+)_.*", "\\1", Name))) %>% 
  mutate(Species = case_when(
    !str_detect(Species, "\\s") ~ "sp.",
    str_detect(word(Species, 2), "^sp\\b|^sp\\.|^sp[0-9_]*") ~ "sp.",
    TRUE ~ word(Species, 2)),
    Genus_sp = paste(Genus, Species),
    id = Name) %>% 
  separate(Name, c("genus", "number"), "_") %>% 
  mutate(number = as.integer(number)) %>% 
  group_by(Genus_sp) %>%
  left_join(isolate_number) %>% 
  mutate(Genus_sp = if (n() > 1) paste(Genus_sp, number) else Genus_sp) %>% 
  ungroup() %>% 
  select(id, Strain, Phylum, Order, Family, Genus_sp) %>% 
  mutate(Strain = as.character(Strain))
checkM2 <- read.delim("Data/checkm2_quality_report.tsv", sep="\t")

growth_file_list <- list.files(path = "Data/Growth", pattern = "\\.csv$", full.names = TRUE)
growth_data <- list()

rows <- LETTERS[1:8]
cols <- 1:12
wells <- as.vector(outer(rows, cols, paste0)) 

for (file in growth_file_list) {
  data <- read.csv(file, header = TRUE, row.names = 1, check.names = FALSE)
  data_clean <- data[1:8, 1:12]
  od_values <- as.vector(as.matrix(data_clean))
  df <- data.frame(
    Category = tools::file_path_sans_ext(basename(file)),
    Well = wells,
    OD600 = od_values
  )
  growth_data[[file]] <- df
}

primed_file_list <- list.files(path = "Data/Growth/Primed", pattern = "\\.csv$", full.names = TRUE)
primed_data <- list()

for (i in seq_along(primed_file_list)) {
  df <- read.csv(primed_file_list[i])
  primed_data[[i]] <- df
}
primed_df <- do.call(rbind, primed_data)


#Summarized per strain
growth_strain_df <- bind_rows(growth_data) %>% 
  separate(col = Category, into = c("Type", "Drought", "Measure"), sep = "_") %>% 
  rbind(primed_df) %>% 
  left_join(metadata) %>% 
  group_by(Type, Drought, Well) %>% 
  mutate(delta_OD600 = OD600[Measure == "final"] - OD600[Measure == "initial"]) %>% 
  ungroup() %>% 
  distinct(Type, Drought, Well, Strain, delta_OD600) %>% 
  left_join(isolates_taxonomy)

control_survival_stats <- growth_strain_df %>%
  filter(Strain == "control") %>%
  group_by(Type, Drought) %>%
  summarise(control_mean_OD600 = if_else(mean(delta_OD600, na.rm = TRUE) < 0, 0, mean(delta_OD600, na.rm = TRUE)),
            control_max_OD600  = max(delta_OD600, na.rm = TRUE),
            .groups = "drop")

survival_strain_df <- growth_strain_df %>%
  filter(Strain != "control") %>%
  left_join(control_survival_stats, by = c("Type", "Drought")) %>%
  group_by(Type, Drought, Strain) %>%
  mutate(Rep = row_number(),
         ctrl = if_else(control_max_OD600 == 0, 0.001, control_max_OD600),
         hits = sum(delta_OD600 > (2 * ctrl), na.rm = TRUE),
         Growth = case_when(hits >= 3 ~ 1, 
                            TRUE ~ 0)) %>% 
  ungroup()


#Heatmap survival
growth_matrix <- survival_strain_df %>%
  mutate(Strain = as.character(Strain)) %>% 
  filter(Drought != "0h") %>% 
  distinct(Type, Drought, Strain, Growth) %>% 
  pivot_wider(names_from = c(Type, Drought), values_from = Growth) %>% 
  column_to_rownames("Strain") %>% 
  mutate(across(everything(), as.numeric)) %>% 
  as.matrix()

strain_order <- c(12, 9, 5, 16, 4, 3, 13, 2, 11, 7, 8, 14, 19, 17, 6, 15, 10, 20, 21, 1, 18, 22)
survival_strain_df$Strain <- factor(survival_strain_df$Strain, levels = strain_order)

fill_growth <- c("No" = "white",
                 "Yes" = "#70B038")

heatmap_survival <- survival_strain_df %>%
  filter(Drought != "0h") %>% 
  mutate(Growth = ifelse(Growth == 0, "No", "Yes")) %>%
  mutate(Drought = factor(Drought, levels = c("6h", "24h", "96h"))) %>%
  ggplot(aes(x = Drought, y = Strain)) +
  geom_tile(aes(fill = Growth), color = "black") +
  scale_fill_manual(values = fill_growth) +
  facet_wrap(~ Type, scales = "free_x", nrow = 1, labeller = labeller(Type = c("isolates" = "D0","P1" = "D1", "P4" = "D4"))) +
  theme_minimal() +
  labs(y = "Strains", x = "Drought duration") +
  theme(legend.title = element_text(size = 14, face="bold"), 
        legend.text = element_text(size = 12),
        legend.position = "right",
        axis.title.x = element_text(size = 14, face="bold"),
        axis.title.y = element_text(size = 14, face="bold"),
        axis.text.x =  element_text(size = 12),
        axis.text.y = element_text(size = 12, face ="italic"),
        strip.background = element_blank(), 
        strip.text.x = element_text(size = 12, face = "bold"),
        panel.grid = element_blank()) +
  scale_y_discrete(labels = function(x) {
    genus_lookup <- setNames(survival_strain_df$Genus_sp, survival_strain_df$Strain)
    genus_lookup[x]
  })
heatmap_survival

ggsave("Figures/FigureS2.pdf", heatmap_survival, width = 9.1, height = 9.1)


##Growth curves analysis

#Plot 6h droughts, per replicates
files <- c("Data/Kinetics/isolates_0h.csv", "Data/Kinetics/P1_6h.csv", "Data/Kinetics/P4_6h.csv")
category_colors <- c("isolates_0h" = "lightblue", "P1_6h" = "darkorange", "P4_6h" = "firebrick")
category_labels <- c("isolates_0h" = "0x6h", "P1_6h" = "1x6h", "P4_6h" = "4x6h")

#All wells
all_data <- list()

for (file_path in files) {
  category <- file_path_sans_ext(basename(file_path))
  
  df <- read_csv(file_path, show_col_types = FALSE) %>%
    rename(time = Time) %>%
    mutate(time = period_to_seconds(hms(time)) / 3600) %>%
    pivot_longer(-time, names_to = "Well", values_to = "OD") %>%
    left_join(metadata, by = "Well") %>%
    mutate(Category = category)
  
  # Subtract mean control OD per time point
  control_df <- df %>% filter(Strain == "control")
  
  if (nrow(control_df) > 0) {
    control_mean <- control_df %>%
      group_by(time) %>%
      summarise(control_OD = mean(OD, na.rm = TRUE))
    
    df <- df %>%
      left_join(control_mean, by = "time") %>%
      mutate(OD_corrected = OD - control_OD) %>%
      select(-control_OD)
  } else {
    df <- df %>%
      mutate(OD_corrected = OD)
  }
  
  all_data[[category]] <- df
}

# ---- COMBINE ----
all_df <- bind_rows(all_data)

# ---- STRAIN ORDERING ----
strain_levels <- c(as.character(1:22), "control")
all_df <- all_df %>%
  mutate(Strain = factor(Strain, levels = strain_levels))

# ---- COMMON Y SCALE ----
global_y_max <- max(all_df$OD_corrected, na.rm = TRUE)
global_y_min <- min(all_df$OD_corrected, na.rm = TRUE)

# ---- PLOTTING ----
n_strains <- length(unique(all_df$Strain))
n_cols <- 6
n_rows <- ceiling(n_strains / n_cols)

pdf("Figures/GrowthCurves_all_replicates.pdf", width = 14, height = 10)
par(mfrow = c(n_rows, n_cols), mar = c(3, 3, 2, 1))

for (strain in levels(all_df$Strain)) {
  df_sub <- all_df %>% filter(Strain == strain)
  if (nrow(df_sub) == 0) next
  
  plot(NULL, xlim = c(0, 50), ylim = c(global_y_min, global_y_max * 1.1),
       xlab = "Time (h)", ylab = "OD (control-corrected)",
       main = paste("Strain", strain))
  
  for (category in names(category_colors)) {
    df_cat <- df_sub %>% filter(Category == category)
    wells <- unique(df_cat$Well)
    
    for (w in wells) {
      d <- df_cat %>% filter(Well == w)
      if (nrow(d) > 3) {
        fit <- loess(OD_corrected ~ time, data = d, span = 0.3)
        smooth_time <- seq(min(d$time), max(d$time), length.out = 200)
        smooth_pred <- predict(fit, newdata = data.frame(time = smooth_time))
        lines(smooth_time, smooth_pred, col = adjustcolor(category_colors[category], alpha.f = 0.8), lwd = 1.5)
        
        # Label each curve with well name at end of line
        text(x = max(smooth_time), y = tail(smooth_pred, 1),
             labels = w, cex = 0.6, col = category_colors[category], pos = 4)
      }
    }
  }
  
  # Add legend once
  if (strain == levels(all_df$Strain)[1]) {
    legend("topleft", legend = category_labels, col = category_colors, lwd = 2, bty = "n")
  }
}

dev.off()


#Curated
remove_wells <- list("P4_6h" = c("C3", "C7", "F5", "E3", "H2"),
                     "P1_6h" = c("E5"))

# ---- READ, CLEAN, AND CONTROL-CORRECT ----
all_data <- list()

for (file_path in files) {
  category <- file_path_sans_ext(basename(file_path))
  
  df <- read_csv(file_path, show_col_types = FALSE) %>%
    rename(time = Time) %>%
    mutate(time = period_to_seconds(hms(time)) / 3600) %>%
    pivot_longer(-time, names_to = "Well", values_to = "OD") %>%
    left_join(metadata, by = "Well") %>%
    mutate(Category = category)
  
  # ---- REMOVE bad wells ----
  if (category %in% names(remove_wells)) {
    df <- df %>% filter(!Well %in% remove_wells[[category]])
  }
  
  # ---- CONTROL correction ----
  control_df <- df %>% filter(Strain == "control")
  
  if (nrow(control_df) > 0) {
    control_mean <- control_df %>%
      group_by(time) %>%
      summarise(control_OD = mean(OD, na.rm = TRUE))
    
    df <- df %>%
      left_join(control_mean, by = "time") %>%
      mutate(OD_corrected = OD - control_OD) %>%
      select(-control_OD)
  } else {
    df <- df %>% mutate(OD_corrected = OD)
  }
  
  all_data[[category]] <- df
}

# ---- COMBINE ----
all_df <- bind_rows(all_data)

# ---- STRAIN ORDERING ----
strain_levels <- c(as.character(1:22), "control")
all_df <- all_df %>%
  mutate(Strain = factor(Strain, levels = strain_levels))

# ---- COMMON Y SCALE ----
global_y_max <- max(all_df$OD_corrected, na.rm = TRUE)
global_y_min <- min(all_df$OD_corrected, na.rm = TRUE)

# ---- PLOTTING ----
n_strains <- length(unique(all_df$Strain))
n_cols <- 5
n_rows <- ceiling(n_strains / n_cols)

# Create strain name map from isolates_taxonomy
strain_name_map <- isolates_taxonomy %>%
  distinct(Strain, Genus_sp) %>%
  deframe()

pdf("Figures/FigureS1.pdf", width = 7.165, height = 7.165)
par(mfrow = c(n_rows, n_cols),
    mar = c(2, 2, 2, 1),   # smaller margins for subplots
    oma = c(4, 4, 2, 1))   # outer margins for global labels

for (strain in levels(all_df$Strain)) {
  df_sub <- all_df %>% filter(Strain == strain)
  if (nrow(df_sub) == 0) next
  
  # Label logic
  strain_label <- if (strain == "control") {
    "Control"
  } else if (strain %in% names(strain_name_map)) {
    strain_name_map[[strain]]
  } else {
    paste("Strain", strain)
  }
  
  # Individual plots (no axis labels, just titles)
  plot(NULL,
       xlim = c(0, 50),
       ylim = c(global_y_min, global_y_max * 1.1),
       xlab = "", ylab = "",
       main = if (strain_label == "Control") strain_label else bquote(italic(.(strain_label))),
       cex.main = 0.80,
       cex.axis = 0.70)
  
  # Add growth curves
  for (category in names(category_colors)) {
    df_cat <- df_sub %>% filter(Category == category)
    wells <- unique(df_cat$Well)
    
    for (w in wells) {
      d <- df_cat %>% filter(Well == w)
      if (nrow(d) > 3) {
        fit <- loess(OD_corrected ~ time, data = d, span = 0.3)
        smooth_time <- seq(min(d$time), max(d$time), length.out = 200)
        smooth_pred <- predict(fit, newdata = data.frame(time = smooth_time))
        lines(smooth_time, smooth_pred,
              col = adjustcolor(category_colors[category], alpha.f = 0.8),
              lwd = 1.5)
      }
    }
  }
  
  # Add legend once
  if (strain == levels(all_df$Strain)[1]) {
    legend("topleft", legend = category_labels,
           col = category_colors, lwd = 2, bty = "n")
  }
}

# ---- GLOBAL AXIS LABELS ----
mtext(expression(Time~(h)), side = 1, outer = TRUE, line = 2.5, cex = 0.7)
mtext(expression(OD[600]), side = 2, outer = TRUE, line = 2.5, cex = 0.7)

dev.off()


#Growth curves metrics
files <- list.files(path = "Data/Kinetics", pattern = "\\.csv$", full.names = TRUE)

all_gc_out <- map_dfr(files, function(file_path) {
  
  # Extract category (file name without extension)
  category <- tools::file_path_sans_ext(basename(file_path))
  message("Processing file: ", category)
  
  # ---- Read and preprocess ----
  isolates <- read.csv(file_path, check.names = FALSE) %>%
    dplyr::rename(time = Time) %>%
    mutate(
      time = period_to_seconds(hms(time)) / 3600,
      blank = max(across(c(E11, E12, F11, F12, G11, G12, H11, H12)), na.rm = TRUE)
    ) %>%
    select(-E11, -E12, -F11, -F12, -G11, -G12, -H11, -H12)
  
  # ---- Remove bad wells for that category ----
  if (category %in% names(remove_wells)) {
    bad_wells <- remove_wells[[category]]
    isolates <- isolates %>% select(-any_of(bad_wells))
    message("  Removed wells: ", paste(bad_wells, collapse = ", "))
  }
  
  # ---- Apply blank correction ----
  corrected_isolates <- isolates %>%
    mutate(across(where(is.numeric), ~ . - blank)) %>%
    select(-blank)
  
  # ---- Run Growthcurver ----
  gc_out <- SummarizeGrowthByPlate(isolates, bg_correct = "blank") %>%
    mutate(Category = category)
  
  # ---- Identify numeric wells ----
  well_cols <- setdiff(names(isolates), c("time", "blank"))
  
  # ---- Set NA for wells with all corrected OD ≤ 0 ----
  for (well in well_cols) {
    corrected_values <- isolates[[well]] - isolates$blank
    if (all(corrected_values <= 0, na.rm = TRUE)) {
      gc_out$r[gc_out$sample == well] <- NA
      gc_out$t_mid[gc_out$sample == well] <- NA
    }
  }
  
  return(gc_out)
})

all_gc_df <- all_gc_out %>%
  mutate(across(where(is.numeric), ~ ifelse(note %in% c("cannot fit data", "questionable fit (k < n0)"), NA, .))) %>%
  mutate(across(where(is.numeric), ~ ifelse(k < 0.01, NA, .))) %>%
  mutate(across(where(is.numeric), ~ ifelse(k > 10, NA, .))) %>% 
  dplyr::rename(Well = sample) %>% 
  left_join(metadata) %>% 
  group_by(Category, Strain) %>% 
  mutate(mean_r = mean(r, na.rm = T),
         mean_t = mean(t_mid, na.rm = T)) %>% 
  ungroup() %>% 
  separate(col = Category, into = c("Type", "Drought"), sep = "_") %>% 
  filter(Strain != is.na(Strain)) %>%
  select(Well, Strain, Type, Drought, r, mean_r, mean_t, t_mid) %>% 
  mutate(across(starts_with("mean_"), ~ replace_na(.x, 0))) %>% 
  mutate(r = replace_na(r, 0))


##Biofilm analysis

#Load data
biofilm_file_list <- list.files(path = "Data/Biofilm", pattern = "\\.csv$", full.names = TRUE)
all_biofilm <- list()

for (file in biofilm_file_list) {
  df <- read.csv(file)
  file_name <- tools::file_path_sans_ext(basename(file))
  df$Category <- file_name
  all_biofilm[[length(all_biofilm) + 1]] <- df
}

biofilm_data <- do.call(rbind, all_biofilm) %>% rename("OD590" = "OD.590.") %>% 
  select(-Sample) %>% 
  left_join(metadata)

control_biofilm_stats <- biofilm_data %>%
  filter(Strain == "control") %>%
  group_by(Category) %>%
  summarise(control_mean_OD590 = mean(OD590, na.rm = TRUE),
            control_max_OD590  = max(OD590, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(control_mean_OD590 = pmax(control_mean_OD590, 0))

biofilm_df <- biofilm_data %>%
  filter(Strain != "control") %>%
  left_join(control_biofilm_stats, by = "Category") %>%
  group_by(Category, Strain) %>%
  mutate(Rep = row_number(),
         OD590_mean = mean(OD590, na.rm = TRUE),
         OD590_norm = pmax(OD590 - control_max_OD590, 0)) %>% 
  separate(Category, into = c("Type", "Drought"), sep = "_")

biofilm_YN <- biofilm_df %>% 
  filter(Type == "P4") %>%
  #filter(Drought == "0h") %>% 
  distinct(Strain, control_max_OD590, OD590_mean) %>% 
  mutate(Biofilm = if_else(OD590_mean >= 1.5 * control_max_OD590, 1, 0)) %>% 
  left_join(isolates_taxonomy)


##Viability analysis

viability_df <- read.csv("Data/viability.csv") %>% 
  left_join(metadata) %>% 
  mutate(Viability = 1000/Dilution) %>% 
  replace_na(list(Viability = 0)) %>% 
  select(-Dilution) %>% 
  separate(Category, into = c("Type", "Drought"), sep = "_")

viable_1x <- viability_df %>% 
  filter(Type == "P1" & Drought == "6h") %>% 
  filter(!Strain %in% c("1", "18", "22", "control")) %>% 
  group_by(Strain) %>% 
  mutate(average_viable = mean(Viability)) %>% 
  ungroup() %>% 
  distinct(Strain, .keep_all = T)
range_1x <- range(viable_1x$Viability)  
range_1x
mean_1x <- mean(viable_1x$Viability)  
mean_1x

viable_4x <- viability_df %>% 
  filter(Type == "P4" & Drought == "6h") %>% 
  filter(!Strain %in% c("1", "6", "10", "18", "20", "21", "22", "control")) %>% 
  group_by(Strain) %>% 
  mutate(average_viable = mean(Viability)) %>% 
  ungroup() %>% 
  distinct(Strain, .keep_all = T)
range_4x <- range(viable_4x$Viability)  
range_4x
mean_4x <- mean(viable_4x$Viability)  
mean_4x


##Calculate survival index
survival_index <- survival_strain_df %>% 
  filter(Drought != "0h") %>% 
  distinct(Type, Drought, Strain, Growth) %>% 
  group_by(Strain) %>% 
  mutate(Survival_index = sum(Growth)/9) %>% 
  ungroup() %>% 
  distinct(Strain, Survival_index)

survival_categories <- survival_strain_df %>%
  distinct(Type, Drought, Strain, Growth) %>% 
  filter(Drought != "0h", Drought != "6h", Type != "P1") %>% 
  group_by(Strain, Drought, Type) %>%
  summarise(Growth_any = as.integer(any(Growth == 1)), .groups = "drop") %>%
  pivot_wider(names_from = Type, values_from = Growth_any) %>%
  mutate(survival_numeric = case_when(
    isolates == 1 & P4 == 1 ~ 2, 
    isolates == 0 & P4 == 1 ~ 1, 
    isolates == 0 & P4 == 0 ~ 0, 
    TRUE ~ NA_real_
  )) %>%
  pivot_wider(
    names_from = Drought,
    values_from = survival_numeric,
    names_prefix = "survival_"
  ) 
survival_24h <- survival_categories %>% select(Strain, survival_24h) %>% filter(!is.na(survival_24h))
survival_96h <- survival_categories %>% select(Strain, survival_96h) %>% filter(!is.na(survival_96h))


survival_YN <- survival_24h %>% 
  left_join(survival_96h) %>% 
  filter(!Strain %in% c("1", "6", "10", "18", "20", "21", "22")) %>% 
  dplyr::rename("24h" = "survival_24h", "96h" = "survival_96h")


##Combine all data

info_df <- survival_strain_df  %>% 
  left_join(all_gc_df, by = join_by(Strain == Strain, Type == Type, Drought == Drought, Well == Well)) %>% 
  left_join(biofilm_df, by = join_by(Strain == Strain, Type == Type, Drought == Drought, Well == Well, Rep == Rep)) %>% 
  left_join(viability_df, by = join_by(Strain == Strain, Type == Type, Drought == Drought, Well == Well))

info_0x_1x_4x <- info_df %>% 
  filter((Type == "isolates" & Drought == "0h") |
           (Type %in% c("P1", "P4") & Drought == "6h")) %>%
  mutate(Type = recode(Type, "isolates" = "0x", "P1" = "1x", "P4" = "4x")) 


##Compute deltas
eps <- min(info_0x_1x_4x$OD590_norm[info_0x_1x_4x$OD590_norm > 0], na.rm = TRUE)

delta_df <- info_0x_1x_4x %>%
  select(Strain, Rep, Type, r, t_mid, OD590_norm) %>%
  pivot_wider(names_from = Type,
              values_from = c(r, t_mid, OD590_norm),
              names_sep = "_") %>%
  mutate(delta_r_1x_vs_0x = r_1x / r_0x,
         delta_r_4x_vs_0x = r_4x / r_0x,
         delta_t_1x_vs_0x = t_mid_1x / t_mid_0x,
         delta_t_4x_vs_0x = t_mid_4x / t_mid_0x,
         delta_b_1x_vs_0x = case_when(is.finite(OD590_norm_1x / OD590_norm_0x) ~ OD590_norm_1x / OD590_norm_0x,
                                      is.infinite(OD590_norm_1x / OD590_norm_0x) ~ (OD590_norm_1x + eps) / (OD590_norm_0x + eps),
                                      TRUE ~ 0),
         delta_b_4x_vs_0x = case_when(is.finite(OD590_norm_4x / OD590_norm_0x) ~ OD590_norm_4x / OD590_norm_0x,
                                      is.infinite(OD590_norm_4x / OD590_norm_0x) ~ (OD590_norm_4x + eps) / (OD590_norm_0x + eps),
                                      TRUE ~ 0))

delta_summary <- delta_df %>%
  group_by(Strain) %>%
  summarise(mean_r_1x_vs_0x = mean(delta_r_1x_vs_0x, na.rm = TRUE),
            se_r_1x_vs_0x   = sd(delta_r_1x_vs_0x, na.rm = TRUE) / sqrt(sum(!is.na(delta_r_1x_vs_0x))), 
            mean_t_1x_vs_0x = mean(delta_t_1x_vs_0x, na.rm = TRUE), 
            se_t_1x_vs_0x   = sd(delta_t_1x_vs_0x, na.rm = TRUE) / sqrt(sum(!is.na(delta_t_1x_vs_0x))),
            mean_r_4x_vs_0x = mean(delta_r_4x_vs_0x, na.rm = TRUE),
            se_r_4x_vs_0x   = sd(delta_r_4x_vs_0x, na.rm = TRUE) / sqrt(sum(!is.na(delta_r_4x_vs_0x))), 
            mean_t_4x_vs_0x = mean(delta_t_4x_vs_0x, na.rm = TRUE), 
            se_t_4x_vs_0x   = sd(delta_t_4x_vs_0x, na.rm = TRUE) / sqrt(sum(!is.na(delta_t_4x_vs_0x))),
            mean_b_1x_vs_0x = mean(delta_b_1x_vs_0x, na.rm = TRUE),
            mean_b_4x_vs_0x = mean(delta_b_4x_vs_0x, na.rm = TRUE)) %>%
  mutate(log2_mean_r_1x_vs_0x = log2(mean_r_1x_vs_0x),
         log2_mean_t_1x_vs_0x = log2(mean_t_1x_vs_0x),
         log2_r_lower_1x_vs_0x = log2(pmax(mean_r_1x_vs_0x - se_r_1x_vs_0x, 0.001)),
         log2_r_upper_1x_vs_0x = log2(mean_r_1x_vs_0x + se_r_1x_vs_0x),
         log2_t_lower_1x_vs_0x = log2(pmax(mean_t_1x_vs_0x - se_t_1x_vs_0x, 0.001)), 
         log2_t_upper_1x_vs_0x = log2(mean_t_1x_vs_0x + se_t_1x_vs_0x),
         log2_mean_r_4x_vs_0x = log2(mean_r_4x_vs_0x),
         log2_mean_t_4x_vs_0x = log2(mean_t_4x_vs_0x),
         log2_r_lower_4x_vs_0x = log2(pmax(mean_r_4x_vs_0x - se_r_4x_vs_0x, 0.001)),
         log2_r_upper_4x_vs_0x = log2(mean_r_4x_vs_0x + se_r_4x_vs_0x),
         log2_t_lower_4x_vs_0x = log2(pmax(mean_t_4x_vs_0x - se_t_4x_vs_0x, 0.001)), 
         log2_t_upper_4x_vs_0x = log2(mean_t_4x_vs_0x + se_t_4x_vs_0x),
         log2_delta_b_1x_vs_0x = log2(mean_b_1x_vs_0x),
         log2_delta_b_1x_vs_0x = ifelse(is.infinite(log2_delta_b_1x_vs_0x), 0, log2_delta_b_1x_vs_0x),
         log2_delta_b_4x_vs_0x = log2(mean_b_4x_vs_0x),
         log2_delta_b_4x_vs_0x = ifelse(is.infinite(log2_delta_b_4x_vs_0x), 0, log2_delta_b_4x_vs_0x))

delta_summary_2 <- delta_summary %>%
  mutate(
    log2_mean_r_1x_vs_0x_plot = ifelse(is.nan(log2_mean_r_1x_vs_0x) | is.infinite(log2_mean_r_1x_vs_0x), -3, log2_mean_r_1x_vs_0x),
    log2_mean_t_1x_vs_0x_plot = ifelse(is.nan(log2_mean_t_1x_vs_0x) | is.infinite(log2_mean_t_1x_vs_0x), -1, log2_mean_t_1x_vs_0x),
    log2_r_lower_1x_vs_0x_plot = ifelse((log2_mean_r_1x_vs_0x - log2(se_r_1x_vs_0x)) < -3, -3, log2_r_lower_1x_vs_0x),
    log2_t_lower_1x_vs_0x_plot = ifelse((log2_mean_t_1x_vs_0x - log2(se_t_1x_vs_0x)) < -1, -1, log2_t_lower_1x_vs_0x),
    
    log2_mean_r_4x_vs_0x_plot = ifelse(is.nan(log2_mean_r_4x_vs_0x) | is.infinite(log2_mean_r_4x_vs_0x), -3, log2_mean_r_4x_vs_0x),
    log2_mean_t_4x_vs_0x_plot = ifelse(is.nan(log2_mean_t_4x_vs_0x) | is.infinite(log2_mean_t_4x_vs_0x), -1, log2_mean_t_4x_vs_0x),
    log2_r_lower_4x_vs_0x_plot = ifelse((log2_mean_r_4x_vs_0x - log2(se_r_4x_vs_0x)) < -3, -3, log2_r_lower_4x_vs_0x),
    log2_t_lower_4x_vs_0x_plot = ifelse((log2_mean_t_4x_vs_0x - log2(se_t_4x_vs_0x)) < -1, -1, log2_t_lower_4x_vs_0x))

#test normality
shapiro.test(info_0x_1x_4x$r) #Not normal

#test significance
r_1x <- info_0x_1x_4x %>%
  filter(Type %in% c("0x", "1x")) %>%
  select(Strain, Rep, Well, Type, r) %>%
  pivot_wider(names_from = Type, values_from = r) %>%
  left_join(delta_df %>% 
              group_by(Strain) %>%
              summarise(mean_delta = mean(delta_r_1x_vs_0x, na.rm = TRUE)), by = "Strain") %>%
  group_by(Strain) %>%
  summarise(p_1x = tryCatch({
      alt <- ifelse(unique(mean_delta) > 1, "greater", "less")
      if (sum(!is.na(`0x`)) < 2 | sum(!is.na(`1x`)) < 2) NA
      else wilcox.test(`1x`, `0x`, paired = FALSE, alternative = alt)$p.value
    }, error = function(e) NA), .groups = "drop") %>%
  mutate(p_adj_1x = p.adjust(p_1x, method = "BH"),
         r_1x = p_adj_1x < 0.05)
t_1x <- info_0x_1x_4x %>%
  filter(Type %in% c("0x", "1x")) %>%
  select(Strain, Rep, Well, Type, t_mid) %>%
  pivot_wider(names_from = Type, values_from = t_mid) %>%
  left_join(delta_df %>% 
              group_by(Strain) %>%
              summarise(mean_delta = mean(delta_t_1x_vs_0x, na.rm = TRUE)), by = "Strain") %>%
  group_by(Strain) %>%
  summarise(p_1x = tryCatch({
    alt <- ifelse(unique(mean_delta) > 1, "greater", "less")
    if (sum(!is.na(`0x`)) < 2 | sum(!is.na(`1x`)) < 2) NA
    else wilcox.test(`1x`, `0x`, paired = FALSE, alternative = alt)$p.value
  }, error = function(e) NA), .groups = "drop") %>%
  mutate(p_adj_1x = p.adjust(p_1x, method = "BH"),
         t_1x = p_adj_1x < 0.05)
b_1x <- info_0x_1x_4x %>%
  filter(Type %in% c("0x", "1x")) %>%
  select(Strain, Rep, Well, Type, OD590_norm) %>%
  pivot_wider(names_from = Type, values_from = OD590_norm) %>%
  left_join(delta_df %>% 
              group_by(Strain) %>%
              summarise(mean_delta = mean(delta_b_1x_vs_0x, na.rm = TRUE)), by = "Strain") %>%
  group_by(Strain) %>%
  summarise(p_1x = tryCatch({
    alt <- ifelse(unique(mean_delta) > 1, "greater", "less")
    if (sum(!is.na(`0x`)) < 2 | sum(!is.na(`1x`)) < 2) NA
    else wilcox.test(`1x`, `0x`, paired = FALSE, alternative = alt)$p.value
  }, error = function(e) NA), .groups = "drop") %>%
  mutate(p_adj_1x = p.adjust(p_1x, method = "BH"),
         b_1x = p_adj_1x < 0.05)

r_4x <- info_0x_1x_4x %>%
  filter(Type %in% c("0x", "4x")) %>%
  select(Strain, Rep, Well, Type, r) %>%
  pivot_wider(names_from = Type, values_from = r) %>%
  left_join(delta_df %>% 
              group_by(Strain) %>%
              summarise(mean_delta = mean(delta_r_4x_vs_0x, na.rm = TRUE)), by = "Strain") %>%
  group_by(Strain) %>%
  summarise(p_4x = tryCatch({
    alt <- ifelse(unique(mean_delta) > 1, "greater", "less")
    if (sum(!is.na(`0x`)) < 2 | sum(!is.na(`4x`)) < 2) NA
    else wilcox.test(`4x`, `0x`, paired = FALSE, alternative = alt)$p.value
  }, error = function(e) NA), .groups = "drop"
  ) %>%
  mutate(p_adj_4x = p.adjust(p_4x, method = "BH"),
         r_4x = p_adj_4x < 0.05)
t_4x <- info_0x_1x_4x %>%
  filter(Type %in% c("0x", "4x")) %>%
  select(Strain, Rep, Well, Type, t_mid) %>%
  pivot_wider(names_from = Type, values_from = t_mid) %>%
  left_join(delta_df %>% 
              group_by(Strain) %>%
              summarise(mean_delta = mean(delta_t_4x_vs_0x, na.rm = TRUE)), by = "Strain") %>%
  group_by(Strain) %>%
  summarise(p_4x = tryCatch({
    alt <- ifelse(unique(mean_delta) > 1, "greater", "less")
    if (sum(!is.na(`0x`)) < 2 | sum(!is.na(`4x`)) < 2) NA
    else wilcox.test(`4x`, `0x`, paired = FALSE, alternative = alt)$p.value
  }, error = function(e) NA), .groups = "drop") %>%
  mutate(p_adj_4x = p.adjust(p_4x, method = "BH"),
    t_4x = p_adj_4x < 0.05)
b_4x <- info_0x_1x_4x %>%
  filter(Type %in% c("0x", "4x")) %>%
  select(Strain, Rep, Well, Type, OD590_norm) %>%
  pivot_wider(names_from = Type, values_from = OD590_norm) %>%
  left_join(delta_df %>% 
              group_by(Strain) %>%
              summarise(mean_delta = mean(delta_b_4x_vs_0x, na.rm = TRUE)), by = "Strain") %>%
  group_by(Strain) %>%
  summarise(p_4x = tryCatch({
    alt <- ifelse(unique(mean_delta) > 1, "greater", "less")
    if (sum(!is.na(`0x`)) < 2 | sum(!is.na(`4x`)) < 2) NA
    else wilcox.test(`4x`, `0x`, paired = FALSE, alternative = alt)$p.value
  }, error = function(e) NA), .groups = "drop") %>%
  mutate(p_adj_4x = p.adjust(p_4x, method = "BH"),
         b_4x = p_adj_4x < 0.05)


delta_summary_plot <- delta_summary_2 %>%
  left_join(isolates_taxonomy) %>% 
  left_join(r_1x %>% select(Strain, r_1x), by = "Strain") %>%
  left_join(r_4x %>% select(Strain, r_4x), by = "Strain") %>% 
  left_join(t_1x %>% select(Strain, t_1x), by = "Strain") %>%
  left_join(t_4x %>% select(Strain, t_4x), by = "Strain") %>% 
  left_join(b_1x %>% select(Strain, b_1x), by = "Strain") %>% 
  left_join(b_4x %>% select(Strain, b_4x), by = "Strain") %>% 
  mutate(sign_1x = case_when((is.na(r_1x) | r_1x) & (is.na(t_1x) | t_1x) ~ "Yes", TRUE ~ "No"),
         sign_4x = case_when((is.na(r_4x) | r_4x) & (is.na(t_4x) | t_4x) ~ "Yes", TRUE ~ "No"),
         shape_1x = case_when(b_1x == TRUE & mean_b_1x_vs_0x >= 1 ~ "triangle_up", b_1x == TRUE & mean_b_1x_vs_0x < 1  ~ "triangle_down", TRUE ~ "circle"),
         shape_4x = case_when(b_4x == TRUE & mean_b_4x_vs_0x >= 1 ~ "triangle_up", b_1x == TRUE & mean_b_4x_vs_0x < 1  ~ "triangle_down", TRUE ~ "circle"))

#Delta 1x
plot_delta_1x <- delta_summary_plot %>%
  ggplot(aes(x = log2_mean_t_1x_vs_0x_plot, 
             y = log2_mean_r_1x_vs_0x_plot, 
             label = Genus_sp)) +
  geom_errorbar(aes(ymin = log2_r_lower_1x_vs_0x_plot, ymax = log2_r_upper_1x_vs_0x), color = "gray40", width = 0) +
  geom_errorbarh(aes(xmin = log2_t_lower_1x_vs_0x_plot, xmax = log2_t_upper_1x_vs_0x), color = "gray40", height = 0) +
  geom_point(aes(alpha = sign_1x), size = 5, shape = 21, color = "black", fill = "darkorange") +
  scale_alpha_manual(values = c("Yes" = 1, "No" = 0.2)) +
  geom_text_repel(aes(label = Genus_sp),
                  size = 4,
                  fontface = "italic",
                  max.overlaps = Inf,
                  segment.color = "gray50",
                  box.padding = 0.4,      
                  point.padding = 0.8,    
                  force = 1,              
                  force_pull = 0,         
                  segment.curvature = 0,  
                  segment.angle = 90,     
                  min.segment.length = 0.1) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme_classic() +
  labs(x = expression(bold(Log[2]~"fold change"~(t[mid]))),
       y = expression(bold(Log[2]~"fold change"~(r)))) +
  theme(legend.title = element_blank(), 
        legend.text = element_text(size = 14),
        legend.position = "right",
        axis.title.x = element_text(size = 16, face="bold"),
        axis.title.y = element_text(size = 16, face="bold"),
        axis.text.x =  element_text(size = 14),
        axis.text.y =  element_text(size = 12),
        strip.background = element_blank(), 
        strip.text.x = element_text(size = 14, face = "bold"),
        panel.grid = element_blank()) +
  guides(alpha = "none") +
  xlim(-1.7, 3.2) +
  ylim(-5, 2.3)
plot_delta_1x

#Delta 4x
plot_delta_4x <- delta_summary_plot %>%
  ggplot(aes(x = log2_mean_t_4x_vs_0x_plot, 
             y = log2_mean_r_4x_vs_0x_plot, 
             label = Genus_sp)) +
  geom_errorbar(aes(ymin = log2_r_lower_4x_vs_0x_plot, ymax = log2_r_upper_4x_vs_0x), color = "gray40", width = 0) +
  geom_errorbarh(aes(xmin = log2_t_lower_4x_vs_0x_plot, xmax = log2_t_upper_4x_vs_0x), color = "gray40", height = 0) +
  geom_point(aes(alpha = sign_4x), size = 5, shape = 21, color = "black", fill = "firebrick") +
  scale_alpha_manual(values = c("Yes" = 1, "No" = 0.2)) +
  geom_text_repel(aes(label = Genus_sp),
                  size = 4,
                  fontface = "italic",
                  max.overlaps = Inf,
                  segment.color = "gray50",
                  box.padding = 0.4,      
                  point.padding = 0.8,    
                  force = 1,              
                  force_pull = 0,        
                  segment.curvature = 0,  
                  segment.angle = 90,     
                  min.segment.length = 0.1)  +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme_classic() +
  labs(x = expression(bold(Log[2]~"fold change"~(t[mid]))),
       y = expression(bold(Log[2]~"fold change"~(r)))) +
  theme(legend.title = element_blank(), 
        legend.text = element_text(size = 14),
        legend.position = "right",
        axis.title.x = element_text(size = 16, face="bold"),
        axis.title.y = element_text(size = 16, face="bold"),
        axis.text.x =  element_text(size = 14),
        axis.text.y =  element_text(size = 12),
        strip.background = element_blank(), 
        strip.text.x = element_text(size = 14, face = "bold"),
        panel.grid = element_blank()) +
  guides(alpha = "none") +
  xlim(-1.7, 3.2) +
  ylim(-5, 2.3)
plot_delta_4x

Figure2 <- ggarrange(plot_delta_1x, plot_delta_4x, ncol = 2, nrow = 1, labels = c("A", "B"), font.label = list(size = 18))
Figure2

ggsave("Figures/Figure2.pdf", Figure2, width = 14, height = 9.1)


rc <- read.csv("Data/RC.csv")
rc$Strain <- as.character(rc$Strain)

##Isolate adaptation tragectoties
trajectories_df <- delta_summary_plot %>%
  filter(!Strain %in% c(1, 18, 22, 6, 10, 20, 21)) %>% 
  select(Strain,
         log2_mean_t_1x_vs_0x_plot,
         log2_mean_r_1x_vs_0x_plot,
         log2_mean_t_4x_vs_0x_plot,
         log2_mean_r_4x_vs_0x_plot,
         sign_4x) %>% 
  mutate(delta_t = log2_mean_t_4x_vs_0x_plot - log2_mean_t_1x_vs_0x_plot,
         delta_r = log2_mean_r_4x_vs_0x_plot - log2_mean_r_1x_vs_0x_plot) %>% 
  left_join(rc) %>% 
  left_join(isolates_taxonomy %>% select(id, Genus_sp), by = "id")

plot_trajectories <- ggplot(trajectories_df, aes(x = 0, y = 0)) +
  geom_segment(aes(xend = delta_t, yend = delta_r, color = factor(RC)),
               arrow = arrow(length = unit(0.4, "cm")),
               alpha = 0.8, linewidth = 1,
               show.legend = FALSE) +
  geom_segment(aes(x = 0, y = 0, xend = 0.1, yend = 0, color = factor(RC)),
               linewidth = 0, show.legend = TRUE) +
  geom_text_repel(aes(x = delta_t, y = delta_r, label = Genus_sp),
                  size = 4,
                  fontface = "italic",
                  max.overlaps = Inf,
                  segment.color = "gray50",
                  box.padding = 0.4,
                  point.padding = 0.8,
                  force = 2,
                  force_pull = 0,
                  segment.curvature = 0,
                  segment.angle = 90,
                  min.segment.length = 0.1) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  labs(x = expression(bold(Delta~Log[2]~fold~change~(t[mid]))),
       y = expression(bold(Delta~Log[2]~fold~change~(r)))) +
  theme_classic() + 
  theme(legend.title = element_text(size = 16, face="bold"), 
        legend.text = element_text(size = 14),
        axis.title.x = element_text(size = 16, face="bold"),
        axis.title.y = element_text(size = 16, face="bold"),
        axis.text.x =  element_text(size = 14),
        axis.text.y =  element_text(size = 14),
        strip.background = element_blank(), 
        strip.text.x = element_text(size = 14, face = "bold")) +
  scale_color_manual(name = "Response\ncategory",
                     values = c("1" = "#182D09", "2" = "forestgreen", "3" = "yellow3"),
                     labels = c("1" = "1.Resistant", "2" = "2.Resilient", "3" = "3.Tolerant")) +
  guides(color = guide_legend(override.aes = list(linewidth = 2))) +
  xlim(-0.6, 1.3) +
  ylim(-1, 2)
plot_trajectories

ggsave("Figures/Figure4.pdf", plot_trajectories, width = 9.1, height = 9.1)


##Viability vs lag phase
viable_lag <- info_0x_1x_4x %>% 
  filter(Drought == "6h") %>% 
  filter(!is.na(t_mid)) %>% 
  mutate(Viability = ifelse(is.na(Viability) | Viability == 0, 1, Viability))

model <- lm(t_mid ~ log10(Viability), data = viable_lag)
r2 <- summary(model)$r.squared
pval <- summary(model)$coefficients[2, 4]

Cells_to_lag <- viable_lag %>% 
  ggplot(aes(y = t_mid, x = Viability)) +
  geom_point() +
  scale_x_log10(breaks = c(10000, 100000, 1000000, 10000000, 100000000), labels = c("10K", "100K", "1M", "10M", "100M")) +
  geom_smooth(method = "lm", se = TRUE, color = "darkblue") +
  labs(x = "Viability (cells/ml)",
       y = expression(bold(t[mid]~(h)))) +
  annotate("text", 
           x = Inf, y = Inf,
           label = paste0("R² = ", round(r2, 2), ", p < 0.001"),
           hjust = 1.1, vjust = 1.5,
           size = 5) +
  theme_classic() +
  theme(legend.title = element_blank(), 
        legend.text = element_text(size = 14),
        legend.position = "right",
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        strip.background = element_blank(), 
        strip.text.x = element_text(size = 14, face = "bold"),
        panel.grid = element_blank())
Cells_to_lag

ggsave("Figures/FigureS3.pdf", Cells_to_lag, width = 9.1, height = 9.1)


##Summary features
isolate_info <- left_join(checkM2, isolates_taxonomy, by = join_by("Name" == "id")) %>% 
  dplyr::rename(Genome = Name) %>% 
  select(Genome, Strain, Order, Genus_sp, Completeness, Contamination, Genome_Size, GC_Content, Copies_16S)

heatmap_4x_df <- delta_summary_plot %>%
  select(Strain, log2_mean_r_4x_vs_0x, log2_mean_t_4x_vs_0x, log2_delta_b_4x_vs_0x, r_4x, t_4x, b_4x) %>% 
  left_join(survival_YN) %>% 
  mutate(across(everything(), ~ ifelse(is.nan(.) | is.infinite(.), NA, .))) %>% 
  dplyr::rename(DeltaR = log2_mean_r_4x_vs_0x, DeltaT = log2_mean_t_4x_vs_0x, DeltaB = log2_delta_b_4x_vs_0x)

clust_df <- heatmap_4x_df %>% select(-r_4x, -b_4x,-t_4x) %>% 
  mutate(across(everything(), ~ replace_na(., 0)),
         across(everything(), as.numeric)) %>% 
  column_to_rownames("Strain")

dist_heatmap = vegdist(clust_df, method = "euclidean")
clus_heatmap = hclust(dist_heatmap, "aver")
order_heatmap <- clus_heatmap$labels[clus_heatmap$order]

deltas_4x_df <- heatmap_4x_df %>%
  mutate(DeltaR = ifelse(r_4x, DeltaR, NA),
         DeltaT = ifelse(t_4x, DeltaT, NA),
         DeltaB = ifelse(b_4x, DeltaB, NA)) %>%
  select(Strain, DeltaR, DeltaT, DeltaB, '24h', '96h') %>%
  pivot_longer(cols = c("DeltaR", "DeltaT", "DeltaB", '24h', '96h'),
               names_to = "Variable",
               values_to = "Value") %>%
  left_join(rc, by = "Strain") %>%
  left_join(isolate_info %>% mutate(Strain = as.character(Strain)), by = "Strain") %>%
  filter(!Strain %in% c(18, 22, 6, 21, 20)) %>%
  mutate(Strain = fct_reorder(Strain, RC, .desc = TRUE),
         Variable = factor(Variable, levels = c("DeltaR", "DeltaT", "DeltaB", "24h", "96h"))) 

strain_order <- deltas_4x_df %>%
  distinct(Strain, RC) %>%
  arrange(RC) %>%
  group_by(RC) %>%
  arrange(match(Strain, order_heatmap), .by_group = TRUE) %>%
  summarise(Strain = rev(Strain), .groups = "drop") %>%  
  pull(Strain)

strain_order <- rev(strain_order)

deltas_4x_df <- deltas_4x_df %>%
  mutate(Strain = factor(Strain, levels = strain_order))

strain_to_genus <- deltas_4x_df %>%
  distinct(Strain, Genus_sp) %>%
  arrange(factor(Strain, levels = strain_order)) %>%
  { setNames(.$Genus_sp, .$Strain) }

heatmap_deltas_4x <- ggplot() +
  # DeltaR
  geom_tile(data = deltas_4x_df %>% filter(Variable == "DeltaR"),
            aes(x = Variable, y = Strain, fill = Value), color = "black", linewidth = 0.3) +
  scale_fill_gradient2(low = "darkblue", mid = "white", high = "darkorange",
                       midpoint = 0, na.value = "lightgray",
                       name = expression(bold(Log[2]~"fold change"))) +
  # DeltaT
  geom_tile(data = deltas_4x_df %>% filter(Variable == "DeltaT"),
            aes(x = Variable, y = Strain, fill = Value), color = "black", linewidth = 0.3) +
  scale_fill_gradient2(low = "darkblue", mid = "white", high = "darkorange",
                       midpoint = 0, na.value = "lightgray",
                       name = expression(bold(Log[2]~"fold change")),
                       guide = guide_colorbar(order = 1)) +
  new_scale_fill() +
  # DeltaB
  geom_tile(data = deltas_4x_df %>% filter(Variable == "DeltaB"),
            aes(x = Variable, y = Strain, fill = Value), color = "black", linewidth = 0.3) +
  scale_fill_gradient2(low = "skyblue", mid = "white", high = "#88378E",
                       midpoint = 0, na.value = "lightgray",
                       name = expression(bold(Log[2]~"fold change")),
                       guide = guide_colorbar(order = 2)) +
  new_scale_fill() +
  # 24h
  geom_tile(data = deltas_4x_df %>% filter(Variable == "24h") %>%
              mutate(Value = factor(Value, levels = c("2", "1", "0"))),
            aes(x = Variable, y = Strain, fill = Value), color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("0" = "white", "1" = "yellow2", "2" = "forestgreen"),
                    name = "Survival", labels = c("Always", "Only after D4 (primable)", "Never")) +
  new_scale_fill() +
  # 96h
  geom_tile(data = deltas_4x_df %>% filter(Variable == "96h") %>% mutate(Value = factor(Value)),
            aes(x = Variable, y = Strain, fill = Value), color = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("0" = "white", "1" = "yellow2", "2" = "forestgreen"),, guide = "none") +
  scale_x_discrete(labels = c("DeltaR" = "Growth rate (r)",
                              "DeltaT" = expression("Lag-phase (" * t[mid] * ")"),
                              "DeltaB" = "Biofilm formation",
                              "24h" = "Drought 24h",
                              "96h" = "Drought 96h")) +
  scale_y_discrete(labels = strain_to_genus) +
  theme_minimal() +
  theme(legend.title = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 14),
        legend.position = "right",
        axis.title = element_blank(),
        axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 12, face = "italic"),
        panel.grid = element_blank()) +
  coord_fixed()
heatmap_deltas_4x

ggsave("Figures/Figure3.pdf", heatmap_deltas_4x, width = 9.1, height = 15)

##Survival linked to traits?
Survival_wide <- deltas_4x_df %>%
  select(Strain, Variable, Value) %>%
  pivot_wider(names_from = Variable, values_from = Value) %>%
  mutate(survival_group = case_when(
    `96h` == 2 ~ "Always",
    `96h` == 1 ~ "After_D4",
    `96h` == 0 ~ "Never",
    TRUE ~ NA_character_))

Survival_wide$survival_group <- factor(df_wide$survival_group,
                                 levels = c("Always", "After_D4", "Never"))

Survival_sign_analysis <- Survival_wide %>%
  filter(!is.na(DeltaR), !is.na(survival_group))

kruskal.test(DeltaR ~ survival_group, data = Survival_sign_analysis)
kruskal.test(DeltaT ~ survival_group, data = Survival_sign_analysis)
kruskal.test(DeltaB ~ survival_group, data = Survival_sign_analysis)
#Survival outcome not linked to traits


##Microcrait and % stress genes
rds_files <- list.files("Data/Microtrait", pattern = ".rds", full.names = T)

#Analyze traits
genomeset_results = make.genomeset.results(rds_files = rds_files, optimumT = T, growthrate =  T,
                                           ids = sub(".microtrait.rds", "", basename(rds_files)),
                                           ncores = 5)

#Extract trait matrix
trait_matrixatgranularity3 = genomeset_results[["trait_matrixatgranularity3"]] %>%
  dplyr::filter(mingentime < 100) %>%   # max out mingentime at 25 days to avoid errors
  dplyr::filter(!is.na(mingentime) & !is.na(optimumT)) %>% 
  mutate(id = str_remove(id, "_final\\.fasta$"),
         id = str_remove(id, ".fasta"),
         id = str_remove(id, "_inusitata")) %>% 
select(-mingentime, -optimumT, -genome_length)

isolate_info <- left_join(checkM2, isolates_taxonomy, by = join_by("Name" == "id")) %>% 
  dplyr::rename(Genome = Name) %>% 
  select(Genome, Strain, Phylum, Order, Family, Genus_sp, Completeness, Contamination, Genome_Size, GC_Content, Copies_16S)

traits <- trait_matrixatgranularity3 %>% 
  pivot_longer(-id, names_to = "Category", values_to = "Value") %>% 
  group_by(Category) %>% filter(any(Value >= 1)) %>% 
  ungroup() %>% 
  group_by(id) %>% 
  mutate(Percent_Stress = 100 * sum(Value[grepl("^Stress Tolerance", Category)]) / sum(Value)) %>% 
  ungroup() %>% 
  distinct(id, Percent_Stress) %>% 
  left_join(isolate_info, by = join_by(id == Genome)) %>% 
  left_join(rc) %>% 
  left_join((biofilm_df %>% filter(Drought == "0h") %>% select(-OD590_norm) %>% distinct(Strain, OD590_mean))) %>%
  left_join((all_gc_df %>% filter(Drought == "0h") %>% distinct(Strain, mean_r)))

matrix_traits <- trait_matrixatgranularity3 %>%
  column_to_rownames("id") %>%
  select(where(~ sd(.) > 0))

NMDS_metadata <- traits %>%
  filter(id %in% rownames(matrix_traits)) %>%
  arrange(match(id, rownames(matrix_traits))) %>%
  column_to_rownames("id")

matrix_traits_hell <- decostand(matrix_traits, method = "hellinger")

permanova_res <- adonis2(matrix_traits_hell ~ factor(Order) + factor(RC), data = NMDS_metadata, method = "bray", by = "margin")
permanova_res

nmds_res <- metaMDS(matrix_traits_hell, distance = "bray", k = 2, trymax = 100)

nmds_sites <- as.data.frame(nmds_res$points) %>%
  rownames_to_column("Genome")

traits_sub <- traits %>%
  filter(id %in% nmds_sites$Genome)

nmds_scores <- nmds_sites %>%
  left_join(traits_sub, by = join_by(Genome == id))

stress <- round(nmds_res$stress, 2)

ColorOrder <- c(
  Actinomycetales = "#A6CEE3",
  Burkholderiales = "#1F78B4",
  Caulobacterales = "#B2DF8A", 
  Deinococcales = "#33A02C",
  Enterobacterales = "#FB9A99",
  Exiguobacteriales = "#E31A1C",
  Flavobacteriales = "#FDBF6F", 
  Pseudomonadales = "#FF7F00",  
  Sphingobacteriales = "#CAB2D6",
  Sphingomonadales = "#6A3D9A")

NMDS <- ggplot(nmds_scores, aes(x = MDS1, y = MDS2)) +
  geom_point(aes(color = factor(RC)), size = 6) +
  scale_color_manual(values = c("1" = "#182D09", "2" = "forestgreen", "3" = "yellow3", "4" = "darkorange", "5" = "firebrick"),
                     name = "Quadrant") +
  new_scale_color() +
  geom_text(aes(label = Genus_sp, color = factor(Order)),
            vjust = -1, size = 5, fontface = "bold.italic", show.legend = FALSE) +
  geom_point(aes(color = factor(Order)), shape = 15, size = 6, alpha = 0, show.legend = TRUE) +
  scale_color_manual(values = ColorOrder, name = "Order") +
  guides(color = guide_legend(override.aes = list(alpha = 1, shape = 15, size = 7))) +
  labs(x = "NMDS1", y = "NMDS2", color = "Order", caption = paste0("Stress = ", stress)) +
  theme_classic() +
  theme(legend.title = element_text(size = 16, face = "bold"),
        legend.text = element_text(size = 14, face = "italic"),
        legend.position = "right",
        axis.title.x = element_text(size = 16, face = "bold"),
        axis.title.y = element_text(size = 16, face = "bold"),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),  
        panel.grid = element_blank(),
        plot.caption = element_text(size = 14, hjust = 1, vjust = 25))
NMDS

ggsave("Figures/Figure5.pdf", NMDS, width = 18.2, height = 9.1)


# Perform variance partitioning
order <- model.matrix(~ factor(Order), data = NMDS_metadata)[, -1]
quad  <- model.matrix(~ factor(RC), data = NMDS_metadata)[, -1]

vp <- varpart(matrix_traits_hell, order, quad)
print(vp)


##Heatmap of stress genes
kegg_ko_prep <- read.csv("Data/kegg_ko_prep.csv")
KEGG_drought <- read.csv("Data/KEGG_ko_drought_final.csv",  sep = ",")
KEGG_annotations <- read.delim(
  "Data/combined.emapper.annotations",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE) %>% 
  mutate(X.query = sub("_[^_]+$", "", X.query),
         X.query = sub("_good$", "", X.query)) %>% 
  dplyr::rename("id" = "X.query") %>% 
  group_by(id) %>% 
  mutate(n_genes = n()) %>% 
  ungroup() %>% 
  filter(KEGG_ko != "-") %>% 
  separate_rows(KEGG_ko, sep = ",") %>%
  mutate(KEGG_ko = str_remove(KEGG_ko, "^ko:")) %>% 
  left_join(kegg_ko_prep, by = join_by(KEGG_ko == Ko), relationship = "many-to-many") %>% 
  filter(Category != "Organismal Systems", 
         Category != "Human Diseases",
         Subcategory != "Poorly characterized") %>% 
  filter(!Subcategory %in% c("Transport and catabolism")) %>% 
  filter(!Pathway %in% c("Ubiquitin mediated proteolysis")) %>% 
  filter(!Subcategory %in% c("Cellular community - eukaryotes")) %>% 
  filter(!Subcategory %in% c("Cell growth and death")) %>% 
  mutate(Category = case_when(Category %in% c("Brite Hierarchies", "Not Included in Pathway or Brite") ~ "Others Functions",
                              TRUE ~ Category))
drought_ko <- KEGG_drought$Ko

annotations_stress <- KEGG_annotations %>% filter(KEGG_ko %in% drought_ko) %>% 
  select(id, KEGG_ko, n_genes, Pathway) %>% 
  left_join(KEGG_drought, by = join_by("KEGG_ko" == "Ko")) %>% 
  group_by(id, Category) %>%
  mutate(n_genes_stress = n()) %>% 
  ungroup() %>% 
  left_join(rc) %>% 
  mutate(ratio_stress = n_genes_stress / n_genes)

Kos_per_cat <- annotations_stress %>% 
  group_by(Category) %>% 
  mutate(unique_ko = n_distinct(KEGG_ko)) %>% 
  select(Category, unique_ko) %>% 
  distinct(Category, unique_ko)

heatmap_df <- annotations_stress %>%
  select(id, Category, ratio_stress, RC) %>% 
  distinct(id, Category, ratio_stress, RC) %>% 
  pivot_wider(
    names_from = Category,
    values_from =  ratio_stress,
    values_fill = 0) %>% 
  left_join(traits %>% select(id, Genus_sp)) %>% 
  select(-id) %>% 
  select('Genus_sp', 'RC', 'DNA repair', 'Transcription factors', 'Chaperones and folding catalysts', 'EPS production', 'Biofilm formation', 'Lipopolysaccharide biosynthesis', 'Peptidoglycan biosynthesis', 'Lipid transport', 'Sodium transport', 'Osmoprotectant acquisition', 'Aquaporine', 'Two-component system')

heatmap_ordered <- heatmap_df %>% arrange(RC)

mat <- heatmap_ordered %>%
  select(-RC) %>%
  tibble::column_to_rownames("Genus_sp")%>% 
  t()

mat_na <- mat
mat_na[mat_na == 0] <- NA

mat_scaled <- t(scale(t(mat_na)))

annotation_col <- heatmap_ordered %>%
  select(Genus_sp, RC) %>%
  tibble::column_to_rownames("Genus_sp")

rc_cols <- c(
  "1" = "#182D09", 
  "2" = "forestgreen",
  "3" = "yellow3",
  "4" = "darkorange",
  "5" = "firebrick"
)

ph <- pheatmap(
  mat_scaled,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_col = annotation_col,
  annotation_colors = list(RC = rc_cols),
  fontsize_row = 14,
  fontsize_col = 12,
  na_col = "grey50",
  angle_col = 45)

#This Figure6 needs manual export in pdf format


#Correlation test biofilm and genes
biofilmtest <- annotations_stress %>% 
  filter(Category %in% c("EPS production", "Biofilm formation")) %>% 
  group_by(id, Category) %>%
  mutate(n_genes_spec = n()) %>% 
  ungroup() %>% 
  distinct(id, Category, n_genes_spec) %>% 
  pivot_wider(
    names_from = Category,
    values_from =  n_genes_spec,
    values_fill = 0) %>% 
  left_join(traits %>% select(id, OD590_mean)) %>% 
  dplyr::rename("EPS" = "EPS production", "biofilm" = "Biofilm formation", "OD" = "OD590_mean")
  
cor_eps_od      <- cor.test(biofilmtest$EPS, biofilmtest$OD)
cor_eps_od
cor_biofilm_od  <- cor.test(biofilmtest$biofilm, biofilmtest$OD)
cor_biofilm_od


#Genomic info
genome_size_range <- range(isolate_info$Genome_Size)
genome_size_range
genome_size_mean <- mean(isolate_info$Genome_Size)
genome_size_mean
GC_range <- range(isolate_info$GC_Content)
GC_range
GC_mean <- mean(isolate_info$GC_Content)
GC_mean
range_16S <- range(isolate_info$Copies_16S)
range_16S
mean_16S <- mean(isolate_info$Copies_16S)
mean_16S
