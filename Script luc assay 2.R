setwd("C:/Users/Gebruiker/Documents/PPH SLA")

split_luc_data_2 <- read.table(
  file="Marisha_split_luc_LBD16_2.txt",
  header = FALSE,
  sep = "\t"
)

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)

colnames(split_luc_data_2)[1] <- "Row"

colnames(split_luc_data_2)[2:9] <- as.character(1:8)

split_luc_data_2 <- split_luc_data_2[, colSums(!is.na(split_luc_data_2)) > 0]


data_long_2 <- split_luc_data_2 %>%
  pivot_longer(cols = -Row, names_to = "Column", values_to = "Value") %>%
  mutate(Well = paste0(Row, Column))

data_long_2 <- data_long_2 %>%
  filter(!Row %in% c("G", "H")) %>%
  mutate(Value = suppressWarnings(as.numeric(Value))) %>%  
  filter(!is.na(Value))  

data_long_log_2 <- data_long_2 %>%
  mutate(Value_log = log10(Value))

data_long_log_2 <- data_long_log_2 %>%
  mutate(Column = as.character(Column))

pos_ctrl_cols <- c("1", "2")

pos_median <- data_long_log_2 %>%
  filter(Column %in% pos_ctrl_cols) %>%
  summarise(median_pos = median(Value_log, na.rm = TRUE)) %>%
  pull(median_pos)

data_norm_2 <- data_long_log_2 %>%
  mutate(Norm_value = Value_log / pos_median)

group_map <- data.frame(
  Column = as.character(1:8),
  Group = c(
    "nLUC_LBD16-cLUC_LBD16",   
    "nLUC_LBD16-cLUC_LBD16",   
    "nLUC_LBD16-cLUC_ZAT6",   
    "Blank",    
    "nLUC_LBD16-cLUC_LBD14",     
    "nLUC_LBD14-cLUC_LBD16",     
    "nLUC_LBD16-cLUC_ARF7",   
    "nLUC_ARF7-cLUC_LBD16"   
  )
)

data_grouped_2 <- data_norm_2 %>%
  mutate(Column = as.character(Column)) %>%
  left_join(group_map, by = "Column")

data_grouped_2 <- data_grouped_2 %>%
  mutate(
    Column = as.integer(Column),
    Value  = as.numeric(Value)
  )


leaf_map <- tribble(
  ~Row, ~Column, ~leaf_id,
  "A", "1", "1.3",
  "A", "2", "2.3",
  "A", "3", "1.3",
  "A", "4", "7.1",    
  "A", "5", "1.3",
  "A", "6", "1.3",
  "A", "7", "2.1",
  "A", "8", "2.1",

  "B", "1", "1.4",
  "B", "2", "5.2",
  "B", "3", "1.4",
  "B", "4", "7.1",   
  "B", "5", "1.1",
  "B", "6", "1.4",
  "B", "7", "2.2",
  "B", "8", "2.3",
  
  "C", "1", "2.1",
  "C", "2", "2.4",
  "C", "3", "2.1",
  "C", "4", "7.1",   
  "C", "5", "4.2",
  "C", "6", "4.2",
  "C", "7", "5.1",
  "C", "8", "5.2"
)


data_with_leaf <- data_grouped_2 %>%
  mutate(Column = as.character(Column)) %>%    
  left_join(leaf_map, by = c("Row", "Column"))


library(dplyr)
library(ggplot2)


empty_ref <- data_grouped_2 %>%
  filter(Group == "Blank") %>%
  select(Row, empty_value = Value)

pos_ref <- data_grouped_2 %>%
  filter(Group == "LBD16-LBD16") %>%
  group_by(Row) %>%                      # per rij gemiddelde PosCtrl (als je 2 pos kolommen hebt)
  summarise(pos_value = mean(Value, na.rm = TRUE), .groups = "drop")


neg_ref <- data_grouped_2 %>%
  filter(Group == "LBD16-ZAT6") %>%
  group_by(Row) %>%
  summarise(neg_value = mean(Value, na.rm = TRUE), .groups = "drop")


data_ratios <- data_grouped_2 %>%
  left_join(empty_ref, by = "Row") %>%
  left_join(pos_ref,   by = "Row") %>%
  left_join(neg_ref,   by = "Row") %>%
  mutate(
    ratio_vs_empty = ifelse(is.na(empty_value) | empty_value == 0, NA_real_, Value / empty_value),
    ratio_vs_pos   = ifelse(is.na(pos_value)   | pos_value   == 0, NA_real_, Value / pos_value),
    ratio_vs_neg   = ifelse(is.na(neg_value)   | neg_value   == 0, NA_real_, Value / neg_value)
  )


summary_all <- data_ratios %>%
  group_by(Group) %>%
  summarise(
    n                  = n(),
    mean_value         = mean(Value, na.rm = TRUE),
    sd_value           = sd(Value, na.rm = TRUE),
    mean_ratio_empty   = mean(ratio_vs_empty, na.rm = TRUE),
    sd_ratio_empty     = sd(ratio_vs_empty, na.rm = TRUE),
    mean_ratio_pos     = mean(ratio_vs_pos, na.rm = TRUE),
    sd_ratio_pos       = sd(ratio_vs_pos, na.rm = TRUE),
    mean_ratio_neg     = mean(ratio_vs_neg, na.rm = TRUE),
    sd_ratio_neg       = sd(ratio_vs_neg, na.rm = TRUE),
    .groups = "drop"
  )


summary_tests <- data_ratios %>%
  dplyr::filter(!Group %in% c("PosCtrl", "NegCtrl", "EmptyCtrl")) %>%
  dplyr::group_by(Group) %>%
  dplyr::summarise(
    n = dplyr::n(),
    mean_ratio_empty = mean(ratio_vs_empty, na.rm = TRUE),
    sd_ratio_empty   = sd(ratio_vs_empty, na.rm = TRUE),
    .groups = "drop"
  )


empty_mean <- data_grouped_2 %>%
  dplyr::filter(Group == "Blank") %>%
  dplyr::summarise(empty_mean = mean(Value, na.rm = TRUE)) %>%
  dplyr::pull(empty_mean)


data_vs_empty_global <- data_grouped_2 %>%
  dplyr::mutate(ratio_vs_empty_global = Value / empty_mean)


data_no_B3 <- data_vs_empty_global %>%
  dplyr::filter(Well != "B3")  

install.packages("ggbeeswarm") 
library(ggbeeswarm)
library(forcats)

empty_mean <- data_grouped_2 %>%
  filter(Group == "Blank") %>%
  summarise(empty_mean = mean(Value, na.rm = TRUE)) %>%
  pull(empty_mean)

df_interactions <- df_ratio %>%
  filter(!Group %in% c("Blank"))


df_ratio_all <- data_grouped_2 %>%
  mutate(ratio_vs_empty_mean = Value / empty_mean)


ggplot(df_ratio_all, aes(x = Group, y = ratio_vs_empty_mean, color = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.55) +
  geom_quasirandom(width = 0.35, alpha = 0.9, size = 2) +  
  geom_hline(yintercept = 1, linetype = "dashed", color = "tomato") +
  labs(
    title = "Ratio (Value / mean EmptyCtrl) voor alle groepen",
    x = "Groep (kort)",
    y = "Ratio t.o.v. mean EmptyCtrl"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title  = element_text(face = "bold")
  )


plot_data <- df_ratio_all
  

# 4) (optioneel) gewenste volgorde
desired_order <- c("Blank", "nLUC_LBD16–cLUC_LBD16", "nLUC_LBD16-cLUC_LBD14",  "nLUC_LBD14–cLUC_LBD16","nLUC_LBD16–cLUC_ARF7","nLUC_ARF7–cLUC_LBD16", "nLUC_LBD16 - cLUC_ZAT6")
plot_data <- plot_data %>%
  mutate(Group_short = factor(Group, levels = desired_order))



ggplot(plot_data, aes(x = Group, y = ratio_vs_empty_mean, color = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.55) +
  geom_quasirandom(width = 0.35, alpha = 0.9, size = 2) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "tomato") +
  labs(
    title = "Ratio Interaction / Blanco",
    x = "Interaction Pair",
    y = "Ratio Interaction/Blanco"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title  = element_text(face = "bold")
  )



empty_mean <- data_grouped_2 %>% filter(Group == "Blank") %>% summarise(m = mean(Value, na.rm = TRUE)) %>% pull(m)
empty_mean_log10 <- log10(empty_mean)

desired_order <- c(
  "Blank",
  "nLUC_LBD16-cLUC_LBD16",
  "nLUC_LBD16-cLUC_LBD14",
  "nLUC_LBD14-cLUC_LBD16",
  "nLUC_LBD16-cLUC_ARF7",
  "nLUC_ARF7-cLUC_LBD16", 
  "nLUC_LBD16-cLUC_ZAT6"
)

plot_data_log_mean <- data_grouped_2 %>% 
  mutate( value_log10 = ifelse(!is.na(Value_log), Value_log, log10(Value)), 
          log_ratio = value_log10 - empty_mean_log10 ) %>% 
  mutate( Group = factor(Group, levels = desired_order) )


ggplot(plot_data_log_mean, aes(x = Group, y = log_ratio, color = Group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 1) +
  geom_quasirandom(width = 0.35, alpha = 1, size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "tomato") +
  labs(
    title = "Log10-ratio Interaction / Blank",
    x = "Interaction Pair",
    y = "log10-ratio Interaction/Blank"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title  = element_text(face = "bold")
  )


    

