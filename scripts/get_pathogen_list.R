# Programmed by: Kairi Tanaka
# Programmed on: 12-09-2025
# Programmed to: analyze ARGs-OAP output
# Last modified by:
# Last modified on:
# Last modified to:

# Set working directory ----
setwd("~/Documents/LyuLab/wastewater_community_health")

# Load packages ----
packages <- c("tidyverse", "ggpubr", "ggtext", "ggh4x", "cowplot", "openxlsx")
lapply(packages, library, character.only = TRUE)

# Load data ----
patholist <- "raw_data/metadata/cz_id_pathogen_list.xlsx"
pathogen_list <- read.xlsx(patholist, sheet = "Sheet1")

# Create a new data frame to separate
patho_df <-
    data.frame(
        pathogen_list |>
            filter(row_number() %% 2 == 1),
        pathogen_list |>
            filter(row_number() %% 2 == 0)
    ) |>
    dplyr::rename(
        pathogen = 1,
        tax_id = 2
    ) |>
    mutate(
        tax_id = str_extract(tax_id, "\\d+") |>
            as.numeric()
    )
view(patho_df)

write.xlsx(patho_df, "raw_data/metadata/pathogen_list.xlsx")
