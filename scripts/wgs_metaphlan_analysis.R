# Script header ----
# Programmed by: Kairi Tanaka
# Programmed to: Analyze the biobakery outputs
# Programmed on: June 28th, 2025
# Last modified by: Kairi Tanaka
# Last modified to: Adjust relative abundance to proportions in the pathogen heatmap figure
# Last modified on: 03-06-2026

# Set working directory ----
setwd("~/Documents/LyuLab/mwnh_mtgx")

# Load packages ----
packages <- c(
    "tidyverse",
    "ggpubr",
    "ggtext",
    "cowplot",
    "ggh4x",
    "phyloseq",
    "openxlsx",
    "microbiomeMarker",
    "patchwork"
)

lapply(
    packages,
    library,
    character.only = TRUE
)

# Set directories
meta_dir <- "./raw_data/metadata/metadata_v2_04282025.xlsx"
# mpa_dir <- "./intermediate_data/biobakery/profiles/merged_mpa_profiles_relab.tsv"
# mpa_abs_dir <- "./intermediate_data/biobakery/profiles/merged_mpa_profiles_counts.tsv"
# gtdb_dir <- "./intermediate_data/biobakery/metaphlan/gtdb_profiles/merged_gtdb_table_relab.tsv"
gtdb_dir <- "./intermediate_data/biobakery/merged_profiles/merged_gtdb_table_relab.tsv"
patho_dir <- "raw_data/metadata/pathogen_list.xlsx"

# Define custom functions ----
ps2df_tax <- function(ps_obj) {
    otu_table(ps_obj) |>
        data.frame() |>
        rownames_to_column(var = "Tax") |>
        pivot_longer(
            cols = where(is.numeric),
            names_to = "SampleID",
            values_to = "Abundance"
        ) |>
        merge(
            sample_data(ps_obj) |>
                data.frame() |>
                rownames_to_column(var = "SampleID"),
            by = "SampleID"
        )
}

# Set theme for visualization ----
theme_set(
    theme_cowplot() +
        theme(
            plot.background = element_rect(fill = "white"),
            legend.background = element_rect(fill = "white"),
            legend.text = element_markdown(),
            legend.title = element_markdown(),
            legend.justification = "center"
        )
)

# Load data ----
# Metadata
metadata <-
    # xlsx::read.xlsx(
    openxlsx::read.xlsx(
        # file = meta_dir,
        meta_dir
        # sheetIndex = 1
    ) |>
    mutate(
        Community3 = if_else(Community2 == "Elderly", Community2, "Non-Elderly")
    )
# metadata |> View()

# Pathogen list
pathogen_list <-
    openxlsx::read.xlsx(patho_dir, sheet = 1) |>
    filter(pathogen != "Escherichia coli")

# Metaphlan GTDB format
gtdb_out <-
    read_delim(
        file = gtdb_dir,
        delim = "	",
        skip = 1
    )
gtdb_out |> str()

# Specify taxonmic levels in data ----
# tax_levels <- c(
#     "Kingdom", "Phylum", "Class", "Order",
#     "Family", "Genus", "Species", "SGB"
# )
tax_levels <- c(
    "Kingdom", "Phylum", "Class", "Order",
    "Family", "Genus", "Species"
)

# Clean data ----
# Clean GTDB results
gtdb_clean <-
    gtdb_out |>
    t() |>
    `colnames<-`(gtdb_out$clade_name) |>
    data.frame() |>
    select(
        # contains("s_") & !contains("t_")
        contains("s__")
    ) |>
    t() |>
    data.frame() |>
    mutate_at(
        vars(contains("Unknown")),
        as.numeric
    ) |>
    separate(
        col = clade_name,
        into = tax_levels,
        sep = "\\;"
    ) |>
    mutate_if(
        is.character,
        .funs = function(x) {
            str_remove(string = x, pattern = "\\w{1}__")
        }
    ) |>
    mutate_at(vars(contains("_gtdb")), as.numeric)
# gtdb_clean |> View()
# Save as table
# write.table(
#     gtdb_clean,
#     file = "./processed_data/summary_tables/metaphlan_gtdb_table.tsv",
#     row.names = FALSE,
#     sep = "\t"
# )

# Create a tidy format data
gtdb_long <-
    gtdb_clean |>
    pivot_longer(
        cols = is.numeric,
        names_to = "filename",
        values_to = "rel_ab"
    ) |>
    mutate(
        filename = str_remove(filename, ".\\d_gtdb$") |> str_remove("CCHF.")
    ) |>
    merge(
        metadata |>
            mutate(
                filename = str_split_i(SampleID, "_", i = 3)
            ),
        by = "filename"
    ) |>
    mutate(Species = if_else(Species == "", paste0("Unclassified (", Order, ")"), Species))
# gtdb_long |> View()

# Save as table
# write.table(
#     gtdb_long,
#     file = "./processed_data/summary_tables/tidy_metaphlan_gtdb_table.tsv",
#     row.names = FALSE,
#     sep = "\t"
# )

# Sanity check ----
options(vsc.dev.args = list(width = 800, height = 800))

# Save a summary table of taxa relative abundance

# Initiate a list to hold data
tax_summ_list <- list()

# Summarize data via for loop
for (i in 1:length(tax_levels)) {
    tax_summ_list[[i]] <- gtdb_long |>
        mutate(
            longKingdom = Kingdom,
            longPhylum = paste0(Kingdom, "; ", Phylum),
            longClass = paste0(Kingdom, "; ", Phylum, "; ", Class),
            longOrder = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order),
            longFamily = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order, "; ", Family),
            longGenus = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order, "; ", Family, "; ", Genus),
            longSpecies = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order, "; ", Family, "; ", Genus, "; ", Species),
            # longSGB = paste0(Kingdom, "; ", Phylum, "; ", Class, "; ", Order, "; ", Family, "; ", Genus, "; ", Species, "; ", SGB)
        ) |>
        # select(!Kingdom:SGB) |>
        select(!Kingdom:Species) |>
        rename_at(vars(starts_with("long")), ~ str_remove(., "long")) |>
        summarize(
            sum_rel_ab = sum(rel_ab, na.rm = TRUE),
            .by = c((tax_levels[i]), SampleID)
        ) |>
        pivot_wider(
            names_from = "SampleID",
            values_from = "sum_rel_ab"
        )
}

# Save as xlsx file
# for (i in 1:length(tax_levels)) {
#     if (i == 1) {
#         xlsx::write.xlsx(
#             tax_summ_list[[i]],
#             file = "processed_data/summary_tables/metaphlan_tax_summed_rel_ab.xlsx",
#             sheetName = tax_levels[i],
#             append = FALSE
#         )
#     } else {
#         xlsx::write.xlsx(
#             tax_summ_list[[i]],
#             file = "processed_data/summary_tables/metaphlan_tax_summed_rel_ab.xlsx",
#             sheetName = tax_levels[i],
#             append = FALSE
#         )
#     }
# }

# Calculate the total relative abundance of methanogens across samples
gtdb_long |>
    filter(Kingdom == "Archaea") |>
    # filter(grepl("Methanobrevibacter", Genus)) |>
    filter(rel_ab > 0) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
    view()
# summary()

# Calculate the total relative abundance of hydrogenotrophic methanogens
gtdb_long |>
    filter(Family %in% c("Methanobacteriaceae", "Methanospirillaceae")) |>
    filter(Genus != "Methanosphaera") |>
    filter(rel_ab > 0) |>
    # summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(Family, Genus)) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
    summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE)) |>
    view()

# Calculate the total relative abundance of non-hydrogenotrophic methanogens
`%notin%` <- Negate(`%in%`)
gtdb_long |>
    filter(Kingdom == "Archaea") |>
    filter(Family %notin% c("Methanobacteriaceae", "Methanospirillaceae") | Genus == "Methanosphaera") |>
    filter(rel_ab > 0) |>
    # summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(Family, Genus)) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
    summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE)) |>
    view()

# Calculate the total relative abundance of Methanobrevibacter across samples
gtdb_long |>
    mutate(Genus = if_else(Genus == "UBA", "Methanobrevibacter", Genus)) |>
    filter(grepl("Methanobrevibacter", Genus)) |>
    filter(rel_ab > 0) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
    filter(SiteID != "EN20") |>
    summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE)) |>
    view()

# Calculate the total relative abundance of each methanogen species across samples
gtdb_long |>
    filter(Kingdom == "Archaea") |>
    filter(rel_ab > 0) |>
    select(filename, Species, rel_ab) |>
    view()

gtdb_long |>
    filter(Kingdom == "Archaea") |>
    filter(rel_ab > 0) |>
    # summarize(mean = mean(rel_ab, na.rm = TRUE), .by = c(Family, Genus)) |>
    summarize(mean = sum(rel_ab, na.rm = TRUE), .by = c(Family, Genus)) |>
    view()

gtdb_long |>
    filter(Kingdom == "Archaea") |>
    filter(rel_ab > 0) |>
    summarize(mean = mean(rel_ab, na.rm = TRUE), .by = c(Genus, Species)) |>
    view()

# Calculate the total relative abundance of M. smithii across samples
gtdb_long |>
    filter(Species == "Methanobrevibacter_A smithii") |>
    filter(rel_ab > 0) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
    summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE)) |>
    view()
# summary()

# Calculate the total relative abundance of M. intestini across samples
gtdb_long |>
    filter(Species == "Methanobrevibacter_A smithii_A") |>
    filter(rel_ab > 0) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
    filter(SiteID != "EN20") |>
    summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE)) |>
    view()
# summary()

# Calculate the total relative abundance of M. arboriphilus across samples
gtdb_long |>
    filter(Species == "Methanobrevibacter_C arboriphilus_A") |>
    filter(rel_ab > 0) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
    summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE)) |>
    view()
# summary()

# Calculate the total relative abundance of M. arboriphilus across samples
gtdb_long |>
    filter(Genus == "UBA412") |>
    filter(rel_ab > 0) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
    summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE)) |>
    view()
# summary()

# Calculate the total relative abundance of M. soehngenii across samples
gtdb_long |>
    filter(Species == "Methanothrix soehngenii") |>
    filter(rel_ab > 0) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(filename)) |>
    summary()

# Calculate the total relative abundance of M. soehngenii across samples
gtdb_long |>
    filter(Species == "Methanospirillum lacunae") |>
    filter(rel_ab > 0) |>
    summarize(total = sum(rel_ab, na.rm = TRUE), .by = c(SiteID)) |>
    filter(SiteID %in% c("EN20", "EN22", "EN16", "EN17")) |>
    summarize(mean = mean(total, na.rm = TRUE), sd = sd(total, na.rm = TRUE)) |>
    view()
# summary()

# Visualize Methanobacteriales ----
gtdb_long |>
    filter(Kingdom == "Archaea") |>
    group_by(filename) |>
    mutate(
        total = sum(rel_ab, na.rm = TRUE),
        relab_norm100 = if_else(total > 0, (rel_ab / total) * 100, 0)
    ) |>
    ungroup() |>
    select(-total) |>
    mutate(
        Species = case_when(
            Order != "Methanobacteriales" ~ "Other orders",
            Species == "Methanobrevibacter_A smithii_A" ~ "**Methanobrevibacter intestini**",
            Species == "Methanobrevibacter_A smithii" ~ "**Methanobrevibacter smithii**",
            Species == "Methanobacterium formicicum_A" ~ "Methanobacterium formicicum",
            str_detect(Species, "_[:upper:]") ~ str_remove_all(Species, "_[:upper:]"),
            str_detect(Species, "UBA412") ~ paste0("Methanobrevibacter ", str_split_i(Species, " ", 2)),
            TRUE ~ Species
        ),
        Species = case_when(
            str_detect(Species, "sp\\d+") ~ paste0("<i>", str_split_i(Species, " ", 1), "</i> ", str_split_i(Species, " ", 2)),
            Species == "Other orders" ~ Species,
            TRUE ~ paste0("<i>", Species, "</i>")
        ),
        sort = case_when(
            str_detect(Species, "Methanobrevibacter") ~ 1,
            str_detect(Species, "Methanosphaera") ~ 2,
            str_detect(Species, "Methanobacterium") ~ 3,
            TRUE ~ 4
        )
    ) |>
    summarize(
        relab_norm100 = sum(relab_norm100, na.rm = TRUE),
        # sort = sum(sort*relab_norm100, na.rm = TRUE),
        .by = c("filename", "Species", "Community3", "sort")
    ) |>
    # summarize(relab_norm100 = sum(relab_norm100, na.rm = TRUE), .by = c("filename", "Species", "Community3")) |>
    filter(relab_norm100 > 0) |>
    ggplot(
        mapping = aes(
            x = reorder(filename, sort),
            # y = rel_ab,
            y = relab_norm100,
            fill = reorder(Species, sort)
        )
    ) +
    geom_col(color = "black") +
    labs(x = "", y = "Relative abundance (%)", fill = "<i>Methanobacteriales</i> spp.") +
    scale_fill_manual(values = c(RColorBrewer::brewer.pal(10, "Paired"), "grey55")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    theme(
        plot.margin = unit(c(1.5, 1, 0.5, 1), "line"),
        # axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1.2, size = 10, margin = margin(t = 10))
        axis.text.x = element_blank()
    )

# ggsave(filename = "processed_data/figures/methanobacteriales_abund.png", units = "in", width = 8, height = 6, dpi = 320)

# Visualize archaeal populations ----
gtdb_long |>
    filter(Kingdom == "Archaea") |>
    group_by(filename) |>
    mutate(
        total = sum(rel_ab, na.rm = TRUE),
        relab_norm100 = ifelse(total > 0, (rel_ab / total) * 100, 0)
    ) |>
    ungroup() |>
    select(-total) |>
    mutate(
        Species = case_when(
            # Order != "Methanobacteriales" ~ "Other orders",
            Species == "Methanobrevibacter_A smithii_A" ~ "**Methanobrevibacter intestini**",
            Species == "Methanobrevibacter_A smithii" ~ "**Methanobrevibacter smithii**",
            Species == "Methanobacterium formicicum_A" ~ "Methanobacterium formicicum",
            str_detect(Species, "_[:upper:]") ~ str_remove_all(Species, "_[:upper:]"),
            str_detect(Species, "UBA412") ~ paste0("Methanobrevibacter ", str_split_i(Species, " ", 2)),
            TRUE ~ Species
        ),
        Species = case_when(
            str_detect(Species, "sp\\d+") ~ paste0("<i>", str_split_i(Species, " ", 1), "</i> ", str_split_i(Species, " ", 2)),
            Species == "Other orders" ~ Species,
            TRUE ~ paste0("<i>", Species, "</i>")
        ),
        sort = case_when(
            str_detect(Species, "Methanobrevibacter") ~ 1,
            str_detect(Species, "Methanosphaera") ~ 2,
            str_detect(Species, "Methanobacterium") ~ 3,
            TRUE ~ 4
        )
    ) |>
    summarize(
        relab_norm100 = sum(relab_norm100, na.rm = TRUE),
        # sort = sum(sort*relab_norm100, na.rm = TRUE),
        .by = c("filename", "Species", "Community3", "sort")
    ) |>
    # summarize(relab_norm100 = sum(relab_norm100, na.rm = TRUE), .by = c("filename", "Species", "Community3")) |>
    filter(relab_norm100 > 0) |>
    ggplot(
        mapping = aes(
            x = reorder(filename, sort),
            # y = rel_ab,
            y = relab_norm100,
            fill = reorder(Species, sort)
        )
    ) +
    geom_col(color = "black") +
    labs(x = "", y = "Relative abundance (%)", fill = "<i>Archaea</i>") +
    # scale_fill_manual(values = c(RColorBrewer::brewer.pal(12, "Paired"), "")) +
    scale_fill_manual(values = c(palette.colors(n = 19, palette = "Polychrome 36"))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    theme(
        plot.margin = unit(c(1.5, 1, 0.5, 1), "line"),
        # axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1.2, size = 10, margin = margin(t = 10))
        axis.text.x = element_blank()
    )

# ggsave(filename = "processed_data/figures/archaeal_abund.png", units = "in", width = 8, height = 6, dpi = 320)

# Calculate distances and herarchical cluster ----
library(ggdendro)
# Create a abundance matrix
gtdb_mat <- gtdb_long |>
    filter(Kingdom == "Archaea") |>
    group_by(SiteID) |>
    mutate(
        total = sum(rel_ab, na.rm = TRUE),
        relab_norm100 = ifelse(total > 0, (rel_ab / total) * 100, 0)
    ) |>
    ungroup() |>
    filter(total != 0) |>
    # view()
    select(-total) |>
    select(SiteID, Species, relab_norm100) |>
    summarize(
        relab_norm100 = sum(relab_norm100, na.rm = TRUE),
        .by = c(SiteID, Species)
    ) |>
    pivot_wider(
        names_from = "Species",
        values_from = "relab_norm100"
    ) |>
    column_to_rownames(var = "SiteID") |>
    as.matrix()
# gtdb_mat |> view()
# gtdb_mat |> dim()

gtdb_dendro <- hclust(
    dist(gtdb_mat, method = "maximum"),
    # dist(gtdb_mat, method = "euclidean"),
    method = "average"
) |>
    as.dendrogram()
gtdb_dd <- dendro_data(gtdb_dendro)
gtdb_dd_order <- gtdb_dd$labels$label
# gtdb_dd_order

# Visualize barplot ----
gtdb_arc_bar <-
    gtdb_long |>
    filter(Kingdom == "Archaea") |>
    group_by(SiteID) |>
    mutate(
        total = sum(rel_ab, na.rm = TRUE),
        relab_norm100 = ifelse(total > 0, (rel_ab / total) * 100, 0)
    ) |>
    ungroup() |>
    select(-total) |>
    mutate(
        Species = case_when(
            # Order != "Methanobacteriales" ~ "Other orders",
            Species == "Methanobrevibacter_A smithii_A" ~ "**Methanobrevibacter intestini**",
            Species == "Methanobrevibacter_A smithii" ~ "**Methanobrevibacter smithii**",
            Species == "Methanobacterium formicicum_A" ~ "Methanobacterium formicicum",
            str_detect(Species, "_[:upper:]") ~ str_remove_all(Species, "_[:upper:]"),
            str_detect(Species, "UBA412") ~ paste0("Methanobrevibacter ", str_split_i(Species, " ", 2)),
            TRUE ~ Species
        ),
        Species = case_when(
            str_detect(Species, "sp\\d+") ~ paste0("<i>", str_split_i(Species, " ", 1), "</i> ", str_split_i(Species, " ", 2)),
            Species == "Other orders" ~ Species,
            TRUE ~ paste0("<i>", Species, "</i>")
        ),
        sort = case_when(
            str_detect(Species, "Methanobrevibacter") ~ 1,
            str_detect(Species, "Methanosphaera") ~ 2,
            str_detect(Species, "Methanobacterium") ~ 3,
            TRUE ~ 4
        ),
        i = match(SiteID, gtdb_dd_order) |> as.numeric()
    ) |>
    summarize(
        relab_norm100 = sum(relab_norm100, na.rm = TRUE),
        # sort = sum(sort*relab_norm100, na.rm = TRUE),
        .by = c("SiteID", "Species", "sort", "i")
    ) |>
    filter(relab_norm100 > 0) |>
    # view()
    ggplot(
        mapping = aes(
            # x = reorder(filename, sort),
            # x = reorder(filename, i),
            x = reorder(SiteID, i),
            # y = rel_ab,
            y = relab_norm100,
            # fill = reorder(Species, sort)
            fill = Species
        )
    ) +
    geom_col(color = "black") +
    labs(x = "Sample", y = "Relative abundance (%)", fill = "<i>Archaea</i>") +
    # scale_fill_manual(values = c(RColorBrewer::brewer.pal(12, "Paired"), "")) +
    scale_fill_manual(values = c(palette.colors(n = 19, palette = "Polychrome 36"))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    theme(
        plot.margin = unit(c(1.5, 1, 0.5, 1), "line"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1.2, size = 10, margin = margin(t = 5))
        # axis.text.x = element_blank()
    )
gtdb_arc_bar

# Draw dendrogram
library(cowplot)
gtdb_dd_x <- axis_canvas(
    gtdb_arc_bar,
    axis = "x"
) +
    geom_segment(
        data = segment(gtdb_dd),
        mapping = aes(x = x, y = y, xend = xend, yend = yend)
    )

gtdb_gg_x <- insert_xaxis_grob(
    gtdb_arc_bar, gtdb_dd_x, grid::unit(.2, "null"),
    position = "top"
)

gtdb_archaeome <- ggdraw(gtdb_gg_x)
gtdb_archaeome

# ggsave(gtdb_archaeome, filename = "processed_data/figures/archaeal_abund_dd.png", units = "in", width = 10, height = 6, dpi = 320)

# Visualize heatmap format ----
library(ComplexHeatmap)

# Pick species with mean relative abundance > 0.1% across samples
abund_spp <-
    gtdb_long |>
    summarize(
        rel_ab = mean(rel_ab, na.rm = TRUE),
        .by = c("Species")
    ) |>
    filter(rel_ab > 0.01)

# Create a matrix
gtdb_mat <-
    gtdb_long |>
    summarize(
        rel_ab = sum(rel_ab, na.rm = TRUE),
        .by = c("SampleID", "Species")
    ) |>
    filter(Species %in% abund_spp$Species) |>
    select(SampleID, Species, rel_ab) |>
    pivot_wider(
        names_from = "SampleID",
        values_from = "rel_ab"
    ) |>
    column_to_rownames(var = "Species") |>
    as.matrix()
# gtdb_mat |> dim()
# gtdb_mat |> View()
# gtdb_long$SampleID |> unique()

# Prepare the annotation parts
meta_clean <-
    metadata |>
    filter(SampleID %in% unique(gtdb_long$SampleID)) |>
    filter(Covid != "NA") |>
    column_to_rownames(var = "SampleID")
meta_clean |> dim()
# meta_clean |> View()

# Generate row annotations
gtdb_row <-
    gtdb_long |>
    summarize(
        rel_ab = sum(rel_ab, na.rm = TRUE),
        .by = c(
            "SampleID",
            "Kingdom", "Phylum", "Class", "Order",
            "Family", "Genus", "Species"
        )
    ) |>
    filter(Species %in% abund_spp$Species) |>
    select(
        Kingdom, Phylum, Class, Order, Family, Genus, Species,
        SampleID, rel_ab
    ) |>
    pivot_wider(
        names_from = "SampleID",
        values_from = "rel_ab"
    ) |>
    select(
        Phylum,
        Order,
        Family
    )
gtdb_row |> dim()

# Generate column annotations
meta_col <-
    meta_clean |>
    select(Covid) |>
    dplyr::rename(
        `SARS-CoV-2` = "Covid"
    )
meta_col |> dim()
# meta_col |> View()

# Italicize row names
ital_row <-
    lapply(
        rownames(gtdb_mat),
        function(x) {
            bquote(
                italic(
                    .(
                        str_replace_all(x, "_", " ")
                    )
                )
            )
        }
    )

options(vsc.dev.args = list(width = 1600, height = 800))
set.seed(1234)
# Generate a heatmap
# png(
#     filename = "./processed_data/figures/abund_heatmap.png",
#     width = 22,
#     height = 12,
#     units = "in",
#     res = 320
# )
gtdb_mat |>
    t() |>
    pheatmap::pheatmap(
        annotation_row = meta_col,
        # annotation_col = gtdb_row,
        clustering_distance_rows = "euclidean",
        clustering_distance_cols = "euclidean",
        # clustering_method = "average",
        clustering_method = "complete",
        scale = "column",
        labels_col = as.expression(ital_row),
        angle_col = "315",
        heatmap_legend_param = list(
            title = ""
        )
    )
# dev.off()

# Create a phyloseq object ----
## Create a taxa table ----
gtdb_tax_df <-
    gtdb_long |>
    select("Kingdom":"Species") |>
    mutate(Species = if_else(Species == "", paste0("Unclassified (", Order, ")"), Species)) |>
    distinct(Species, .keep_all = TRUE) |>
    mutate(Species_rowname = Species) |>
    column_to_rownames(var = "Species_rowname") |>
    as.matrix()
# View(gtdb_tax_df)

## Combine into a phyloseq object ----
ps <- phyloseq(
    otu_table(gtdb_mat, taxa_are_rows = TRUE),
    sample_data(meta_clean),
    tax_table(gtdb_tax_df)
)
ps
# 553 species
# 552 species 12/23/2025

# Save as rds
# saveRDS(
#     ps,
#     file = "./intermediate_data/phyloseq/ps_mtgx.rds"
# )
ps <- readRDS(file = "./intermediate_data/phyloseq/ps_mtgx.rds")

# Analyze alpha diversity ----
alpha_df <-
    phyloseq::estimate_richness(
        ps,
        measures = c("Shannon", "InvSimpson")
    ) |>
    data.frame() |>
    # rownames_to_column(var = "sampleID")
    merge(
        meta_clean,
        by = "row.names"
    ) |>
    filter(!(Covid %in% c("NA")))

# Tidy data frame
alpha_long <-
    alpha_df |>
    pivot_longer(
        cols = c("Shannon", "InvSimpson"),
        names_to = "measure",
        values_to = "value"
    ) |>
    mutate(
        measure = factor(
            measure,
            levels = c("Shannon", "InvSimpson"),
            labels = c("Shannon", "Inverse Simpson")
        )
    )
# alpha_long |> View()

covid_colors <- c(
    "Negative" = "grey55",
    "Positive" = "red"
)

# Visualize ----
alpha_long |>
    ggplot(
        mapping = aes(
            x = Covid,
            y = value,
            fill = Covid
        )
    ) +
    geom_boxplot(
        position = position_dodge(width = 0.75),
        outliers = FALSE,
        color = "black"
    ) +
    geom_point(
        position = position_jitterdodge(
            dodge.width = 0.75,
            jitter.width = 0.25
        ),
        size = 4,
        shape = 21,
        color = "black"
    ) +
    facet_wrap2(
        ~measure,
        scales = "free_y",
        axes = TRUE
    ) +
    labs(
        x = "SARS-CoV-2",
        y = "Diversity index",
        fill = "Medium"
    ) +
    scale_fill_manual(values = covid_colors) +
    theme(legend.position = "bottom")

# ggsave(
#     filename = "./processed_data/figures/shan_isimp_gg.png",
#     width = 8,
#     height = 6,
#     units = "in",
#     dpi = 320
# )

# Statistical test ----
# Model fit
shan_fit <- RRPP::lm.rrpp(
    alpha_df$Shannon ~ Covid / Site,
    data = alpha_df,
    SS.type = "III",
    iter = 9999,
    Parallel = TRUE
)

# Permanova
shan_anova <-
    anova(
        shan_fit,
        effect.type = "F",
        error = c("Residuals", "Covid:Site")
    )
shan_anova

# Null model for pairwise comparison
shan_null <-
    RRPP::lm.rrpp(
        alpha_df$Shannon ~ 1 / Site,
        data = alpha_df,
        SS.type = "III",
        iter = 9999,
        Parallel = TRUE
    )

# Pairwise comparision
RRPP::pairwise(
    fit = shan_fit,
    fit.null = shan_null,
    groups = alpha_df$Covid
) |>
    summary(show.vectors = TRUE)

# Model fit
isim_fit <- RRPP::lm.rrpp(
    alpha_df$InvSimpson ~ Covid / Site,
    data = alpha_df,
    SS.type = "III",
    iter = 9999,
    Parallel = TRUE
)

# Permanova
isim_anova <-
    anova(
        isim_fit,
        effect.type = "F",
        error = c("Residuals", "Covid:Site")
    )
isim_anova

# Null model for pairwise comparison
isim_null <-
    RRPP::lm.rrpp(
        alpha_df$InvSimpson ~ 1,
        data = alpha_df,
        SS.type = "III",
        iter = 9999,
        Parallel = TRUE
    )

# Pairwise comparision
RRPP::pairwise(
    fit = isim_fit,
    fit.null = isim_null,
    groups = alpha_df$Covid
) |>
    summary(show.vectors = TRUE)

# Filtering ----
## Per chamber relative abundance filtering ----
filt_list <- list()
filts <- seq(from = 0, to = 0.2, by = 0.01)
for (i in 1:length(filts)) {
    filt_list[[i]] <-
        gtdb_long |>
        filter(
            round(rel_ab, digits = 4) >= filts[i]
        ) |>
        mutate(
            filt_thresh = filts[i]
        ) |>
        # calculate the total relative abundance retained
        summarize(
            total_retained = sum(rel_ab),
            .by = c("SampleID", "filt_thresh")
        )
}

### Visualize ----
retained_gg <-
    do.call(
        rbind,
        filt_list
    ) |>
    ggplot(
        mapping = aes(
            x = filt_thresh,
            y = total_retained
        )
    ) +
    geom_line() +
    geom_point(
        color = "black",
        fill = "white",
        shape = 21,
        alpha = 0.5
    ) +
    facet_wrap2(~SampleID, axes = TRUE) +
    labs(
        y = "Retained taxa abundance (%)",
        x = "Relative abundance filter threshold (%)"
    ) +
    # scale_x_log10() +
    theme_classic() +
    theme(
        axis.text.x = element_text(
            angle = 90
        ),
        axis.title.x = element_text(
            vjust = -0.5
        ),
        strip.background = element_blank()
    )
retained_gg
# plotly::ggplotly(retained_gg)

# Save plot
# ggsave(
#     filename = "./processed_data/figures/retained_gg.png",
#     width = 15,
#     height = 12,
#     units = "in",
#     dpi = 300
# )

# Filter data
filt_taxa <-
    ps |>
    filter_taxa(
        function(x) {
            mean(x) > 0.001
        },
        prune = FALSE
    )
filt_taxa

ps_filt <-
    prune_taxa(filt_taxa, ps) |>
    subset_samples(Covid != "NA")
ps_filt
# 552 species retained
# 551 species retained 12/23/2025

# saveRDS(
#     ps_filt,
#     file = "./intermediate_data/phyloseq/ps_mtgx_filt.rds"
# )
# ps_filt <- readRDS(file = "./intermediate_data/phyloseq/ps_mtgx_filt.rds")

# Beta diversity ----
# Calculate Bray-Curtis dissimilarity
bc_dist <-
    vegan::vegdist(
        ps_filt |>
            otu_table() |>
            t(),
        method = "bray"
    )

# Permanova
bray_fit <-
    RRPP::lm.rrpp(
        bc_dist ~ Covid / Site,
        data = meta_clean,
        SS.type = "III",
        iter = 9999,
        seed = 1234,
        Parallel = TRUE
    )

bray_perm <-
    anova(
        bray_fit,
        effect.type = "F",
        error = c("Residuals", "Covid:Site")
    )
bray_perm

bray_null <-
    RRPP::lm.rrpp(
        bc_dist ~ 1 / Site,
        data = meta_clean,
        SS.type = "III",
        iter = 9999,
        seed = 1234,
        Parallel = TRUE
    )

bray_pw <-
    RRPP::pairwise(
        bray_fit,
        bray_null,
        groups = meta_clean$Covid
    ) |>
    summary(show.vectors = TRUE) |>
    _$summary.table |>
    mutate(
        padj = p.adjust(`Pr > d`, method = "BH"),
        sig = case_when(
            padj <= 0.05 & padj > 0.01 ~ "*",
            padj <= 0.01 & padj > 0.005 ~ "**",
            padj <= 0.005 ~ "***",
            TRUE ~ NA
        )
    )
bray_pw
# p < 0.0007

bray_pcoa <-
    ps_filt |>
    # microbiome::transform(transform = 'rclr') |>
    phyloseq::ordinate(
        method = "PCoA",
        distance = "bray"
    )

# Calculate centroids
bray_centroids <- aggregate(
    cbind(Axis.1, Axis.2) ~ Covid,
    data = bray_pcoa$vectors[, 1:4] |>
        merge(
            sample_data(ps_filt),
            by = "row.names"
        ),
    FUN = mean
)

# Add letters for significantly different centroids
bray_centroids$letter <- c("a", "b")

options(vsc.dev.args = list(width = 600, height = 600))

### Visualize ----
bray_pcoa_gg <-
    bray_pcoa$vectors[, 1:4] |>
    merge(
        sample_data(ps_filt),
        by = "row.names"
    ) |>
    ggplot(mapping = aes(x = Axis.1, y = Axis.2)) +
    stat_stars(mapping = aes(color = Covid), geom = "segment") +
    geom_point(mapping = aes(fill = Covid), size = 3, shape = 24) +
    stat_stars(mapping = aes(color = Covid), geom = "point", shape = 16, size = 9, show.legend = FALSE) +
    stat_stars(mapping = aes(color = Covid), fill = "grey33", geom = "point", shape = 21, size = 7, show.legend = FALSE) +
    geom_text(data = bray_centroids, mapping = aes(label = letter), color = "white", fontface = "bold", size = 5) +
    # scale_y_continuous(sec.axis = dup_axis()) +
    # scale_x_continuous(sec.axis = dup_axis()) +
    scale_y_continuous(sec.axis = dup_axis(), limits = c(-0.65, 0.65), breaks = c(-0.5, -0.25, 0, 0.25, 0.5)) +
    scale_x_continuous(sec.axis = dup_axis(), limits = c(-0.65, 0.65), breaks = c(-0.5, -0.25, 0, 0.25, 0.5)) +
    scale_fill_manual(values = covid_colors) +
    scale_color_manual(values = covid_colors) +
    labs(
        x = paste0("PC1 (Variance explained: ", round(bray_pcoa$values$Relative_eig[1] * 100, 2), "%)"),
        y = paste0("PC2 (Variance explained: ", round(bray_pcoa$values$Relative_eig[2] * 100, 2), "%)"),
        fill = "SARS-CoV-2",
        color = "SARS-CoV-2"
    ) +
    theme(
        legend.position = "inside",
        legend.justification = c(0.2, 0.9),
        legend.margin = margin(t = 5, r = 5, b = 5, l = 5),
        legend.background = element_rect(color = "black"),
        axis.title.y.right = element_blank(),
        axis.title.x.top = element_blank(),
        axis.text.y.right = element_blank(),
        axis.text.x.top = element_blank()
    )
bray_pcoa_gg

# Save plot
# ggsave(
#     filename = "processed_data/figures/version6/mtgx_bray_pcoa_gg.png", ,
#     units = "in",
#     width = 6,
#     height = 6,
#     dpi = 320
# )

## Elderly covid comparisons ----
set.seed(1234)
eld_cov_res <- microbiomeMarker::run_lefse(
    ps_filt,
    group = "Covid",
    # subgroup = "Site",
    multigrp_strat = TRUE, # enable multi-class mode
    strict = "1", # "1" = all‑against‑all (most stringent)
    kw_cutoff = 0.05,
    wilcoxon_cutoff = 0.05,
    lda_cutoff = 4,
    taxa_rank = "Species"
)
eld_cov_res

# Save the results
# saveRDS(
#     eld_cov_res,
#     file = "intermediate_data/lefse_results/version6/mtgx_eld_cov_lefse_results.rds"
# )

### Visualize ----
eld_cov_lefse_res <-
    eld_cov_res@marker_table |>
    data.frame() |>
    mutate(
        feature = str_remove_all(string = feature, pattern = "\\_[:upper:]{1}")
    ) |>
    # tidyr::separate(
    #     col = feature,
    #     into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
    #     sep = "\\|"
    # ) |>
    # mutate_if(is.character, ~ na_if(., "")) |>
    rownames_to_column(var = "markers") |>
    mutate(
        # Genus = if_else(str_detect(Genus,'^\\W')==T,NA,Genus),
        # Genus = if_else(str_detect(Genus,'')==T,NA,Genus),
        # Genus = if_else(str_detect(Genus, "_$") == T, NA, Genus),
        # Family = if_else(str_detect(Genus,'^\\W')==T,NA,Family),
        # feature = case_when(
        #     is.na(Species) == FALSE ~ paste0("<i>", Species, "</i>"),
        #     is.na(Species) & is.na(Genus) == FALSE ~ paste0("<i>", Genus, "</i> (Genus)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) == FALSE ~ paste0("<i>", Family, "</i> (Family)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) == FALSE ~ paste0("<i>", Order, "</i> (Order)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) & is.na(Class) == FALSE ~ paste0("<i>", Class, "</i> (Class)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) & is.na(Class) & is.na(Phylum) == FALSE ~ paste0("<i>", Phylum, "</i> (Phylum)"),
        #     TRUE ~ NA
        # ),
        feature = if_else(
            str_detect(feature, " sp\\d+"),
            paste0("<i>", str_split_i(feature, " ", 1), "</i> ", str_split_i(feature, " ", 2)),
            paste0("<i>", feature, "</i>")
        ),
        markerID = str_extract(markers, "\\d{1,2}$") |> as.numeric(),
        up_down = if_else(
            markerID %in% c(35),
            "Depleted",
            "Enriched"
        ),
        grouping = paste0(up_down, " in ", enrich_group),
        grouping = factor(
            grouping,
            levels = c(
                "Depleted in Negative",
                "Enriched in Negative",
                "Depleted in Positive",
                "Enriched in Positive"
            )
        )
    )
# eld_cov_lefse_res |> View()

eld_cov_lefse_gg <-
    eld_cov_lefse_res |>
    ggplot(mapping = aes(x = ef_lda, y = reorder(feature, -markerID))) +
    # geom_col(color = "black") +
    geom_col(
        mapping = aes(fill = enrich_group),
        color = "black"
    ) +
    # facet_grid(rows = vars(enrich_group), scales = "free_y", space = "free_y") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
    # scale_fill_manual(values = c(viridis::inferno(n = 3, begin = 0.1, end = 0.9)[1], rep(viridis::inferno(n = 3, begin = 0.1, end = 0.9)[2], times = 2))) +
    scale_fill_manual(values = covid_colors) +
    labs(x = "LDA score", fill = "SARS-CoV-2") +
    theme(
        axis.text.y = ggtext::element_markdown(hjust = 1),
        axis.title.y = element_blank(),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.spacing = unit(-0.19, "lines"),
        legend.position = "right"
    )
eld_cov_lefse_gg

eld_cov_lefse_res |>
    ggplot(mapping = aes(x = -log10(padj), y = reorder(feature, -markerID), fill = enrich_group)) +
    geom_point(size = 2, color = "white", shape = 24, show.legend = FALSE) +
    # facet_grid(rows = vars(enrich_group), scales = "free_y", space = "free_y") +
    scale_x_continuous(
        limits = c(0, 4),
        expand = expansion(mult = c(0, 0.1)),
        sec.axis = dup_axis()
    ) +
    # scale_fill_manual(values = viridis::inferno(n = 3, begin = 0.1, end = 0.9)) +
    scale_fill_manual(values = covid_colors) +
    labs(x = "-log<sub>10</sub>(p<sub>adj</sub>)", fill = "SARS-CoV-2") +
    theme(
        axis.text.y = ggtext::element_markdown(),
        axis.title.y = element_blank(),
        # axis.text.y.left = element_blank(),
        axis.text.y.left = ggtext::element_markdown(),
        axis.title.x.top = ggtext::element_markdown(),
        axis.text.x.bottom = element_blank(),
        axis.ticks.x.bottom = element_blank(),
        axis.line.x.bottom = element_blank(),
        axis.title.x.bottom = element_blank(),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.spacing = unit(-0.22, "lines"),
        plot.background = element_blank(),
        panel.background = element_blank(),
        legend.position = "none"
    ) -> fig4_p
fig4_p
# fig4_p2 <- fig4_p + add_logticks(side = "t", data = data.frame(x = NA, enrich_group = "Negative"))

aligned_plots <- cowplot::align_plots(eld_cov_lefse_gg, fig4_p, align = "hv", axis = "tblr")
eld_aligned_plots2 <- ggdraw(aligned_plots[[1]]) + draw_plot(aligned_plots[[2]])
eld_aligned_plots2

# Save plot
# ggsave(
#     filename = "processed_data/figures/version6/mtgx_lefse_gg.png", ,
#     units = "in",
#     width = 6,
#     height = 6,
#     dpi = 320
# )

bray_pcoa_gg +
    eld_aligned_plots2 +
    plot_annotation(tag_level = "A") +
    plot_layout(ncol = 2, widths = c(1, 1))
# ggsave(
#     filename = "processed_data/figures/version6/mtgx_ab_gg.png",
#     units = "in",
#     width = 12,
#     height = 6,
#     dpi = 320
# )

# Analyze pathobiome ----
ps_patho <- prune_taxa(pathogen_list$pathogen, ps_filt)
ps_patho
# 13 taxa retained (excluded E. coli - 01/07/2026)
# saveRDS(ps_patho, file = "intermediate_data/phyloseq/ps_patho.rds")
# ps_patho <- readRDS(file = "intermediate_data/phyloseq/ps_patho.rds")


# Normalize to 100% ----
ps_patho_100 <-
    ps_patho |>
    transform_sample_counts(
        function(x) {
            x / sum(x) * 100
        }
    )

# Sanity check
ps_patho_100 |>
    otu_table() |>
    colSums()

# Summarize pathogen abundance ----
patho_abund_df <-
    ps_patho |>
    ps2df_tax() |>
    summarize(
        sum = sum(Abundance, na.rm = TRUE),
        .by = c("SiteID", "Covid")
    ) |>
    # rename(col1 = SiteID) |>
    mutate(type = "Total") |>
    rbind(
        ps_patho |>
            ps2df_tax() |>
            filter(Tax %in% c(enriched_patho)) |>
            summarize(
                sum = sum(Abundance, na.rm = TRUE),
                .by = c("SiteID", "Covid")
            ) |>
            mutate(type = "Enriched")
        # rename(col1 = Tax)
    )

patho_abund_summary <-
    patho_abund_df |>
    summarize(
        mean = mean(sum, na.rm = TRUE),
        sd = sd(sum, na.rm = TRUE),
        se = sd / sqrt(n()),
        .by = c("Covid", "type")
    )
# view(patho_abund_summary)
# write.xlsx(patho_abund_summary, file = "processed_data/summary_tables/patho_abund_summary.xlsx")

## Visualize data ----
patho_abund <-
    patho_abund_df |>
    ggplot(
        mapping = aes(
            x = Covid,
            # y = log10(Abundance),
            y = sum,
            # y = log10(sum),
            fill = Covid
        )
    ) +
    stat_summary(
        geom = "errorbar",
        width = 0.5
    ) +
    stat_summary(
        geom = "col",
        color = "black"
    ) +
    geom_point(
        shape = 24,
        size = 2,
        position = position_jitter(width = 0.3),
        alpha = 0.75
    ) +
    stat_pwc(
        method = "wilcoxon",
        y.position = 18,
        label = "p.signif",
        vjust = 0.6,
        label.size = 8,
        size = 0.5,
        hide.ns = TRUE,
        tip.length = c(0.25, 0.1)
    ) +
    labs(
        x = "SARS-CoV-2",
        y = "Relative abundance (%)"
    ) +
    scale_fill_manual(values = covid_colors) +
    scale_y_continuous(
        # limit = c(0, 0.8),
        expand = expansion(mult = c(0, 0.1))
    ) +
    facet_wrap2(
        ~type,
        axes = TRUE,
        remove_labels = TRUE
    ) +
    theme(
        legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_markdown()
    )
patho_abund
# patho_abund <-
#     ps_patho |>
#     ps2df_tax() |>
#     ggplot(
#         mapping = aes(
#             x = Covid,
#             # y = log10(Abundance),
#             y = Abundance,
#             fill = Covid
#         )
#     ) +
#     # geom_point() +
#     stat_summary(
#         geom = "errorbar",
#         width = 0.5
#     ) +
#     stat_summary(
#         geom = "col",
#         color = "black"
#     ) +
#     # stat_pwc(
#     #     method = "wilcoxon",
#     #     y.position = 0,
#     #     tip.length = c(0.035, 0.02)
#     # ) +
#     geom_bracket(
#         xmin = 1,
#         xmax = 2,
#         y.position = 0.9,
#         tip.length = c(0.015, 0.002),
#         label = "≤ 0.0001",
#         color = "black",
#         inherit.aes = FALSE
#     ) +
#     labs(
#         x = "SARS-CoV-2",
#         y = "Relative abundance (%)"
#     ) +
#     scale_fill_manual(values = covid_colors) +
#     scale_y_continuous(
#         # limit = c(0, 0.8),
#         expand = expansion(mult = c(0, 0.1))
#     ) +
#     theme(legend.position = "none")

# Beta diversity ----
# Calculate Bray-Curtis dissimilarity
bc_dist <-
    vegan::vegdist(
        ps_patho |>
            otu_table() |>
            t(),
        method = "bray"
    )

# Permanova
bray_fit <-
    RRPP::lm.rrpp(
        bc_dist ~ Covid / Site,
        data = meta_clean,
        SS.type = "III",
        iter = 9999,
        seed = 1234,
        Parallel = TRUE
    )

bray_perm <-
    anova(
        bray_fit,
        effect.type = "F",
        error = c("Residuals", "Covid:Site")
    )
bray_perm
# Covid main effect p = 0.2986

bray_null <-
    RRPP::lm.rrpp(
        bc_dist ~ 1 / Site,
        data = meta_clean,
        SS.type = "III",
        iter = 9999,
        seed = 1234,
        Parallel = TRUE
    )

bray_pw <-
    RRPP::pairwise(
        bray_fit,
        bray_null,
        groups = meta_clean$Covid
    ) |>
    summary(show.vectors = TRUE) |>
    _$summary.table |>
    mutate(
        padj = p.adjust(`Pr > d`, method = "BH"),
        sig = case_when(
            padj <= 0.05 & padj > 0.01 ~ "*",
            padj <= 0.01 & padj > 0.005 ~ "**",
            padj <= 0.005 ~ "***",
            TRUE ~ NA
        )
    )
bray_pw
# p = 0.0319 with E. coli
# p = 0.2946 without E. coli

bray_pcoa <-
    ps_patho |>
    # microbiome::transform(transform = 'rclr') |>
    phyloseq::ordinate(
        method = "PCoA",
        distance = "bray"
    )

# Calculate centroids
bray_centroids <- aggregate(
    cbind(Axis.1, Axis.2) ~ Covid,
    data = bray_pcoa$vectors[, 1:4] |>
        merge(
            sample_data(ps_filt),
            by = "row.names"
        ),
    FUN = mean
)

# Add letters for significantly different centroids
# bray_centroids$letter <- c("a", "b") # with E. coli
bray_centroids$letter <- c("a", "a") # without E. coli


options(vsc.dev.args = list(width = 600, height = 600))

### Visualize ----
bray_pcoa_gg <-
    bray_pcoa$vectors[, 1:4] |>
    merge(
        sample_data(ps_patho),
        by = "row.names"
    ) |>
    ggplot(mapping = aes(x = Axis.1, y = Axis.2)) +
    stat_stars(mapping = aes(color = Covid), geom = "segment") +
    geom_point(mapping = aes(fill = Covid), size = 3, shape = 24) +
    stat_stars(mapping = aes(color = Covid), geom = "point", shape = 16, size = 9, show.legend = FALSE) +
    stat_stars(mapping = aes(color = Covid), fill = "grey33", geom = "point", shape = 21, size = 7, show.legend = FALSE) +
    geom_text(data = bray_centroids, mapping = aes(label = letter), color = "white", fontface = "bold", size = 5) +
    scale_y_continuous(sec.axis = dup_axis()) +
    scale_x_continuous(sec.axis = dup_axis()) +
    scale_fill_manual(values = covid_colors) +
    scale_color_manual(values = covid_colors) +
    labs(
        x = paste0("PC1 (Variance explained: ", round(bray_pcoa$values$Relative_eig[1] * 100, 2), "%)"),
        y = paste0("PC2 (Variance explained: ", round(bray_pcoa$values$Relative_eig[2] * 100, 2), "%)"),
        fill = "SARS-CoV-2",
        color = "SARS-CoV-2"
    ) +
    theme(
        legend.position = "inside",
        legend.justification = c(0.5, 0.9),
        legend.margin = margin(t = 5, r = 5, b = 5, l = 5),
        legend.background = element_rect(color = "black"),
        axis.title.y.right = element_blank(),
        axis.title.x.top = element_blank(),
        axis.text.y.right = element_blank(),
        axis.text.x.top = element_blank()
    )
bray_pcoa_gg

# Save plot
# ggsave(
#     filename = "processed_data/figures/version6/mtgx_bray_pcoa_gg_patho.png", ,
#     units = "in",
#     width = 6,
#     height = 6,
#     dpi = 320
# )

## Elderly covid comparisons ----
set.seed(1234)
eld_cov_res <- microbiomeMarker::run_lefse(
    ps_patho_100,
    group = "Covid",
    # subgroup = "Site",
    multigrp_strat = TRUE, # enable multi-class mode
    strict = "1", # "1" = all‑against‑all (most stringent)
    kw_cutoff = 0.05,
    wilcoxon_cutoff = 0.05,
    lda_cutoff = 4,
    norm = "CPM",
    taxa_rank = "Species"
)

# Save the results
# saveRDS(
#     eld_cov_res,
#     file = "intermediate_data/lefse_results/version6/mtgx_eld_cov_lefse_results_patho.rds"
# )

### Visualize ----
eld_cov_lefse_res <- eld_cov_res@marker_table |>
    data.frame() |>
    mutate(
        feature = str_remove_all(string = feature, pattern = "\\_[:upper:]{1}")
    ) |>
    # tidyr::separate(
    #     col = feature,
    #     into = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
    #     sep = "\\|"
    # ) |>
    # mutate_if(is.character, ~ na_if(., "")) |>
    rownames_to_column(var = "markers") |>
    mutate(
        # Genus = if_else(str_detect(Genus,'^\\W')==T,NA,Genus),
        # Genus = if_else(str_detect(Genus,'')==T,NA,Genus),
        # Genus = if_else(str_detect(Genus, "_$") == T, NA, Genus),
        # Family = if_else(str_detect(Genus,'^\\W')==T,NA,Family),
        # feature = case_when(
        #     is.na(Species) == FALSE ~ paste0("<i>", Species, "</i>"),
        #     is.na(Species) & is.na(Genus) == FALSE ~ paste0("<i>", Genus, "</i> (Genus)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) == FALSE ~ paste0("<i>", Family, "</i> (Family)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) == FALSE ~ paste0("<i>", Order, "</i> (Order)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) & is.na(Class) == FALSE ~ paste0("<i>", Class, "</i> (Class)"),
        #     is.na(Species) & is.na(Genus) & is.na(Family) & is.na(Order) & is.na(Class) & is.na(Phylum) == FALSE ~ paste0("<i>", Phylum, "</i> (Phylum)"),
        #     TRUE ~ NA
        # ),
        feature = if_else(
            str_detect(feature, " sp\\d+"),
            paste0("<i>", str_split_i(feature, " ", 1), "</i> ", str_split_i(feature, " ", 2)),
            paste0("<i>", feature, "</i>")
        ),
        markerID = str_extract(markers, "\\d{1,2}$") |> as.numeric(),
        up_down = if_else(
            markerID %in% c(35),
            "Depleted",
            "Enriched"
        ),
        grouping = paste0(up_down, " in ", enrich_group),
        grouping = factor(
            grouping,
            levels = c(
                "Depleted in Negative",
                "Enriched in Negative",
                "Depleted in Positive",
                "Enriched in Positive"
            )
        )
    )
# eld_cov_lefse_res |> View()

eld_cov_lefse_gg <-
    eld_cov_lefse_res |>
    ggplot(mapping = aes(x = ef_lda, y = reorder(feature, -markerID))) +
    # geom_col(color = "black") +
    geom_col(
        mapping = aes(fill = enrich_group),
        color = "black"
    ) +
    # facet_grid(rows = vars(enrich_group), scales = "free_y", space = "free_y") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
    # scale_fill_manual(values = c(viridis::inferno(n = 3, begin = 0.1, end = 0.9)[1], rep(viridis::inferno(n = 3, begin = 0.1, end = 0.9)[2], times = 2))) +
    scale_fill_manual(values = covid_colors) +
    labs(x = "LDA score", fill = "SARS-CoV-2") +
    theme(
        axis.text.y = ggtext::element_markdown(hjust = 1, margin = margin(5, 2.5, 5, 5)),
        axis.title.y = element_blank(),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.spacing = unit(-0.19, "lines"),
        legend.position = "right"
    )
eld_cov_lefse_gg

eld_cov_lefse_res |>
    ggplot(mapping = aes(x = -log10(padj), y = reorder(feature, -markerID), fill = enrich_group)) +
    geom_point(size = 2, color = "white", shape = 24, show.legend = FALSE) +
    # facet_grid(rows = vars(enrich_group), scales = "free_y", space = "free_y") +
    scale_x_continuous(
        limits = c(0, 3),
        expand = expansion(mult = c(0, 0.1)),
        sec.axis = dup_axis()
    ) +
    # scale_fill_manual(values = viridis::inferno(n = 3, begin = 0.1, end = 0.9)) +
    scale_fill_manual(values = covid_colors) +
    labs(x = "-log<sub>10</sub>(p<sub>adj</sub>)", fill = "SARS-CoV-2") +
    theme(
        axis.text.y = ggtext::element_markdown(),
        axis.title.y = element_blank(),
        axis.text.y.left = element_blank(),
        # axis.text.y.left = ggtext::element_markdown(),
        axis.title.x.top = ggtext::element_markdown(),
        axis.text.x.bottom = element_blank(),
        axis.ticks.x.bottom = element_blank(),
        axis.line.x.bottom = element_blank(),
        axis.title.x.bottom = element_blank(),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.spacing = unit(-0.22, "lines"),
        plot.background = element_blank(),
        panel.background = element_blank(),
        legend.position = "none"
    ) -> fig4_p
fig4_p
# fig4_p2 <- fig4_p + add_logticks(side = "t", data = data.frame(x = NA, enrich_group = "Negative"))

aligned_plots <- cowplot::align_plots(eld_cov_lefse_gg, fig4_p, align = "hv", axis = "tblr")
eld_aligned_plots2 <- ggdraw(aligned_plots[[1]]) + draw_plot(aligned_plots[[2]])
eld_aligned_plots2

# Save plot
# ggsave(
#     filename = "processed_data/figures/version6/mtgx_lefse_gg_patho.png", ,
#     units = "in",
#     width = 6,
#     height = 6,
#     dpi = 320
# )

text_size <- 12
ps_patho |>
    ps2df_tax() |>
    # arrange(Tax) |>
    # mutate(
    #     Tax = if_else(Tax %in% eld_cov_res@marker_table$feature, paste0("**", Tax, "**"), Tax),
    #     Tax = factor(
    #         Tax,
    #         levels = c(
    #             "Stenotrophomonas maltophilia",
    #             "**Streptococcus anginosus**",
    #             "Staphylococcus aureus",
    #             "Pseudomonas aeruginosa",
    #             "Morganella morganii",
    #             "Klebsiella pneumoniae",
    #             "Haemophilus influenzae",
    #             "Enterobacter cloacae",
    #             "Enterococcus faecalis",
    #             "Serratia marcescens",
    #             "Cronobacter sakazakii",
    #             "Citrobacter freundii",
    #             "Aliarcobacter butzleri",
    #             "**Aeromonas veronii**",
    #             "Aeromonas hydrophila",
    #             "**Aeromonas caviae**",
    #             "Acinetobacter baumannii"
    #         )
    #     )
    # ) |>
    arrange(desc(Tax)) |>
    filter(Abundance > 0) |>
    ggplot(
        mapping = aes(
            x = SiteID,
            y = reorder(Tax, desc(Tax)),
            # y = Tax,
            # fill = log10(Abundance/100)
            fill = log10(Abundance / 100) # 03/06/2026 - changed to proportions
            # fill = Abundance / 100 # 03/06/2026 - changed to proportions
        )
    ) +
    # geom_tile() +
    geom_tile(color = "black") +
    facet_grid2(
        cols = vars(Covid),
        scales = "free",
        space = "free",
        axes = FALSE
    ) +
    labs(
        x = "Sample",
        y = "Known pathogens",
        fill = "log10(Relative abundance)",
        title = "SARS-CoV-2"
    ) +
    scale_fill_viridis_c(
        option = "inferno",
        # option = "turbo",
        guide = guide_colorbar(
            title.position = "top",
            title.hjust = 0.5
        )
    ) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    theme_classic() +
    theme(
        axis.text.x = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_markdown(size = text_size, face = "italic"),
        axis.title.x = element_text(size = text_size),
        axis.title.y = element_blank(),
        axis.line.x.top = element_line(color = "black"),
        axis.line.y.right = element_line(color = "black"),
        legend.text = element_text(size = text_size),
        legend.title.position = "left",
        legend.title = element_text(size = text_size),
        legend.position = "bottom",
        # legend.direction = "horizontal",
        legend.direction = "horizontal",
        legend.key.height = unit(12, "pt"),
        legend.key.width = unit(24, "pt"),
        # legend.key.size = unit(5, "pt"),
        legend.ticks = element_line(color = "black"),
        legend.frame = element_rect(color = "black"),
        panel.background = element_rect(fill = "black"),
        panel.border = element_rect(color = "black"),
        strip.text.y.right = element_markdown(size = text_size, angle = 0, hjust = 0, margin = margin(0, 0, 0, 5, "pt")),
        strip.text.x.top = element_text(size = text_size, angle = 0, hjust = 0.5, margin = margin(0, 0, 5, 0, "pt")),
        strip.background = element_blank(),
        plot.title = element_text(size = text_size, hjust = 0.45)
    ) -> patho_hm
patho_hm

# ggsave(
#     filename = "processed_data/figures/pathobiome_heatmap.png",
#     units = "in", width = 6, height = 4, dpi = 320
# )

# Compile all pathogen plots ----
ggarrange(
    ggarrange(
        # ggplot() +
        #     geom_blank(),
        patho_abund,
        # ggplot() +
        #     geom_blank(),
        bray_pcoa_gg,
        # ggplot() +
        #     geom_blank(),
        eld_aligned_plots2,
        ncol = 1,
        # heights = c(0.25, 1, 0.1, 1, 0.25),
        heights = c(.75, 1, .75),
        # labels = c("", "A", "B", "", "")
        labels = c("A", "B", "C")
    ),
    patho_hm,
    widths = c(1, 2.5),
    labels = c("", "D")
)

# ggarrange(
#     patho_abund,
#     bray_pcoa_gg,
#     patho_hm,
#     ncol = 1,
#     labels = "AUTO"
# )

# ggsave(
#     filename = "processed_data/figures/patho_plots_combined.png",
#     units = "in", width = 15, height = 10, dpi = 320
# )

wilcox_patho <-
    ps_patho |>
    ps2df_tax() |>
    nest(data = -Tax) |>
    mutate(
        test = map(
            .x = data,
            ~ wilcox.test(log10(Abundance) ~ Covid, data = .x, alternative = "less") |> broom::tidy()
        )
    ) |>
    unnest(cols = c(data, test)) |>
    mutate(padj = p.adjust(p.value, method = "fdr"))

# view(wilcox_patho)

wilcox_patho_df <-
    wilcox_patho |>
    select(Tax, statistic, p.value, padj) |>
    distinct() |>
    merge(
        ps_patho |>
            ps2df_tax() |>
            filter(Abundance > 0) |>
            summarize(
                mean = mean(Abundance, na.rm = TRUE),
                .by = c("Tax", "Covid")
            ) |>
            pivot_wider(
                names_from = "Covid",
                values_from = "mean"
            ) |>
            select(Tax, Negative, Positive),
        by = "Tax"
    )
# view(wilcox_patho_df)

# Extract enriched pathogen names
enriched_patho <-
    wilcox_patho_df |>
    filter(round(p.value, 2) <= 0.05) |>
    _$Tax

# Calculate prevalence ----
n_negative <- meta_clean |>
    filter(Covid == "Negative") |>
    nrow()
n_positive <- meta_clean |>
    filter(Covid == "Positive") |>
    nrow()

prev_df <-
    ps_patho |>
    ps2df_tax() |>
    mutate(
        prevalence = if_else(Abundance > 0, 1, 0)
    ) |>
    # filter(prevalence > 0) |>
    select(Tax, SiteID, Covid, prevalence)
# summarize(
#     per_covid_prev = sum(prevalence, na.rm = TRUE),
#     .by = c("Tax", "Covid")
# )
# mutate(
#     prev_prop = case_when(
#         Covid == "Negative" ~ per_covid_prev / n_negative,
#         Covid == "Positive" ~ per_covid_prev / n_positive
#     )
# ) |>
view(prev_df)

table(prev_df$Tax, prev_df$Covid)

chi_gg <-
    ggstatsplot::ggbarstats(
        data = prev_df,
        x = Covid,
        y = Tax,
        type = "nonparametric",
        results.subtitle = FALSE,
        proportion.test = TRUE
    )
# labs(fill = "SARS-CoV-2") +
# scale_fill_manual(values = covid_colors) +
# theme(
#     axis.text.x = element_text(size = 12, color = "black", angle = 30, hjust = 1),
#     axis.text.y = element_text(size = 12, color = "black"),
#     axis.title.x = element_blank(),
#     # axis.line.y.left = element_line(color = "black"),
#     panel.grid.major = element_blank(),
#     panel.grid.minor = element_blank(),
#     plot.margin = margin(t = 5, r = 20, b = 5, l = 80)
# )
chi_gg

chi_stats <- ggstatsplot::extract_stats(chi_gg)
chi_stats$one_sample_data |>
    mutate(padj = p.adjust(p.value, method = "fdr")) |>
    view()
chi_stats$descriptive_data |> view()
# ggsave(
#     filename = "processed_data/figures/patho_prev_plot.png",
#     units = "in", width = 15, height = 10, dpi = 320
# )

# Order by the positive percentage
chi_dd_ord <- chi_stats$descriptive_data |>
    filter(Covid == "Positive") |>
    arrange(perc)

descriptive_data <- chi_stats$descriptive_data |>
    mutate(
        Tax = factor(Tax, levels = chi_dd_ord$Tax)
    )

one_sample_data <- chi_stats$one_sample_data |>
    mutate(
        Tax = factor(Tax, levels = chi_dd_ord$Tax)
    )

# Visualize ----
chi_gg2 <- ggplot(
    data = descriptive_data,
    mapping = aes(
        # y = paste0("<i>", Tax, "</i>"),
        y = Tax,
        x = perc,
        fill = Covid
    )
) +
    geom_col(
        color = "black"
    ) +
    geom_text(
        data = descriptive_data |> filter(Covid == "Negative"),
        mapping = aes(label = .label, x = perc / 2)
    ) +
    geom_text(
        data = descriptive_data |> filter(Covid == "Positive"),
        mapping = aes(label = .label, x = 100 - (perc / 2))
    ) +
    geom_richtext(
        data = one_sample_data |> mutate(padj = p.adjust(p.value, method = "fdr")),
        mapping = aes(label = paste0("p<sub>adj</sub>=", round(padj, 2)), x = 108, y = Tax),
        label.color = NA,
        size = 2.5,
        vjust = 0.2,
        hjust = .5,
        inherit.aes = FALSE,
    ) +
    geom_text(
        data = one_sample_data,
        mapping = aes(label = N, x = 108, y = Tax),
        size = 2.5,
        vjust = 1.3,
        inherit.aes = FALSE
    ) +
    labs(fill = "SARS-CoV-2", x = "Prevalence (%)") +
    scale_x_continuous(expand = expansion(mult = c(0, 0))) +
    scale_fill_manual(values = covid_colors) +
    coord_cartesian(clip = "off") +
    theme(
        axis.title.y = element_blank(),
        axis.text.y = element_markdown(size = 12, color = "black", face = "italic", hjust = 1, margin = margin(5, 2.5, 5, 5)),
        legend.position = "bottom",
        plot.margin = margin(t = 5, r = 30, b = 5, l = 5)
    )
chi_gg2

# ggsave(
#     filename = "processed_data/figures/patho_prev_plot2.png",
#     units = "in", width = 7.5, height = 7, dpi = 320
# )

# Visualize the wilcox results ----
abund_prev_patho_df <-
    wilcox_patho_df |>
    pivot_longer(
        cols = c(Negative, Positive),
        names_to = "Covid",
        values_to = "value"
    ) |>
    mutate(type = "Abundance") |>
    select(Tax, statistic, p.value, Covid, value, type) |>
    rbind(
        descriptive_data |>
            select(Tax, Covid, perc) |>
            merge(
                one_sample_data |>
                    select(Tax, statistic, p.value),
                by = "Tax"
            ) |>
            mutate(
                type = "Prevalence",
            ) |>
            rename(value = perc) |>
            select(Tax, statistic, p.value, Covid, value, type)
    ) |>
    mutate(
        p.value = round(p.value, 2),
        p_lab = case_when(
            p.value <= 0.05 & p.value > 0.01 ~ "*",
            p.value <= 0.01 & p.value > 0.001 ~ "**",
            p.value <= 0.001 ~ "***",
            TRUE ~ NA
        )
    )

# view(abund_prev_patho_df)

abund_prev_patho_gg <-
    ggplot(
        mapping = aes(
            x = Covid,
            y = reorder(Tax, desc(Tax))
        )
    ) +
    # geom_tile() +
    geom_tile(
        data = abund_prev_patho_df |>
            filter(type == "Abundance"),
        mapping = aes(fill = log10(value / 100)),
        color = "black"
    ) +
    scale_fill_viridis_c(
        option = "cividis",
        name = "log10(Relative abundance)",
        guide = guide_colorbar(position = "right")
    ) +
    ggnewscale::new_scale_fill() +
    geom_tile(
        data = abund_prev_patho_df |>
            filter(type == "Prevalence"),
        mapping = aes(fill = value / 100),
        color = "black"
    ) +
    scale_fill_viridis_c(
        option = "viridis",
        name = "Prevalence",
        guide = guide_colorbar(position = "right")
    ) +
    geom_text(
        data = abund_prev_patho_df |>
            filter(Covid == "Positive"),
        mapping = aes(label = p_lab),
        color = "dodgerblue"
    ) +
    facet_grid2(
        cols = vars(type),
        scales = "free",
        space = "free",
        axes = FALSE
    ) +
    labs(
        x = "SARS-CoV-2"
    ) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    theme_classic() +
    theme(
        axis.text.x = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_markdown(size = text_size, face = "italic"),
        axis.title.x = element_text(size = text_size),
        axis.title.y = element_blank(),
        axis.line.x.top = element_line(color = "black"),
        axis.line.y.right = element_line(color = "black"),
        legend.text = element_text(size = text_size),
        legend.title = element_text(size = text_size),
        legend.title.position = "top",
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.justification = c(0.9, 0.9),
        legend.key.height = unit(12, "pt"),
        legend.key.width = unit(24, "pt"),
        # legend.key.size = unit(5, "pt"),
        legend.ticks = element_line(color = "black"),
        legend.frame = element_rect(color = "black"),
        panel.background = element_rect(fill = "black"),
        panel.border = element_rect(color = "black"),
        strip.text.y.right = element_markdown(size = text_size, angle = 0, hjust = 0, margin = margin(0, 0, 0, 5, "pt")),
        strip.text.x.top = element_text(size = text_size, angle = 0, hjust = 0.5, margin = margin(0, 0, 5, 0, "pt")),
        strip.background = element_blank(),
        plot.title = element_text(size = text_size, hjust = 0.45)
    )
abund_prev_patho_gg

all_patho_hm <-
    ggarrange(
        patho_hm +
            theme(
                plot.margin = margin(t = 3, r = 3, b = 0, l = 3, unit = "pt")
            ),
        abund_prev_patho_gg +
            theme(
                axis.text.y = element_blank(),
                axis.ticks.y.left = element_blank(),
                strip.text.x.top = element_text(size = 10, color = "black"),
                plot.margin = margin(t = 0, r = 3, b = 0, l = 3, unit = "pt")
            ),
        widths = c(1, 0.5),
        align = "h",
        labels = c("A", "B")
    )

ggdraw(all_patho_hm) +
    draw_plot(
        patho_abund +
            ggtitle("C") +
            theme(
                plot.margin = margin(0, 0, 0, 0, "pt"),
                axis.title = element_text(size = 12)
            ),
        x = 0.82, y = 0.1, width = 0.165, height = 0.4
    )


ggsave(
    filename = "processed_data/figures_v2/fig7_pathobiome_v2.png",
    units = "in", width = 12, height = 6, dpi = 320
)

fisher_patho <-
    prev_df |>
    nest(data = -Tax) |>
    mutate(
        test = map(
            .x = data,
            ~ fisher.test(x = Covid, y = prevalence) |> broom::tidy()
        )
    ) |>
    unnest(cols = c(data, test)) |>
    mutate(padj = p.adjust(p.value, method = "fdr"))
fisher_patho

# Fisher's test ----
tax_prev_list <- list()
fisher_list <- list()
fisher_results_list <- list()

for (i in 1:length(unique(prev_df$Tax))) {
    # Filter by the taxon
    # i <- 8
    tax_prev_list[[i]] <- prev_df |>
        filter(Tax == unique(prev_df$Tax)[i]) |>
        mutate(prevalence = if_else(prevalence == 1, "Present", "Absent"))
    # summarize(
    #     total_prev = sum(prevalence, na.rm = TRUE),
    #     .by = "Covid"
    # ) |>
    # mutate(total = c(n_positive, n_negative)) |>
    # column_to_rownames(var = "Covid") |>
    # as.matrix()
    # tax_prev_list[[i]]
    # Count the number of positive and negative samples with the pathogen
    n_path_positive <-
        tax_prev_list[[i]] |>
        filter(Covid == "Positive" & prevalence == "Present") |>
        nrow()
    n_path_negative <-
        tax_prev_list[[i]] |>
        filter(Covid == "Negative" & prevalence == "Present") |>
        nrow()
    # Run exact binomial test
    if (n_path_positive == n_positive & n_path_negative == n_negative) {
        fisher_results_list[[i]] <- data.frame(
            Tax = unique(prev_df$Tax)[i],
            estimate = NA,
            n_positive = n_positive,
            n_negative = n_negative,
            n_path_positive = n_path_positive,
            n_path_negative = n_path_negative,
            n_prev_positive = n_path_positive / n_positive,
            n_prev_negative = n_path_negative / n_negative,
            p_value = NA
        )
    } else {
        fisher_list[[i]] <- fisher.test(
            x = tax_prev_list[[i]]$prevalence,
            y = tax_prev_list[[i]]$Covid,
            alternative = "greater"
        )
        # fisher_list[[i]]
        fisher_results_list[[i]] <- data.frame(
            Tax = unique(prev_df$Tax)[i],
            estimate = fisher_list[[i]]$estimate,
            n_positive = n_positive,
            n_negative = n_negative,
            n_path_positive = n_path_positive,
            n_path_negative = n_path_negative,
            n_prev_positive = n_path_positive / n_positive,
            n_prev_negative = n_path_negative / n_negative,
            p_value = fisher_list[[i]]$p.value
        )
        # fisher_results_list[[i]] |> view()
    }
}
fisher_results_df <-
    do.call(
        rbind,
        fisher_results_list
    )
view(fisher_results_df)
# write.xlsx(fisher_results_df, file = "processed_data/summary_tables/patho_prev_fisher_results.xlsx")


# Exact binomial test ----
tax_filt_list <- list()
binom_list <- list()
results_list <- list()

for (i in 1:length(unique(prev_df$Tax))) {
    # Filter by the taxon
    tax_filt_list[[i]] <- prev_df |>
        filter(Tax == unique(prev_df$Tax)[i]) |>
        summarize(
            total_prev = sum(prevalence, na.rm = TRUE),
            .by = "Covid"
        )
    # Get total prevalence per covid positive or negative
    n_positive <- tax_filt_list[[i]] |>
        filter(Covid == "Positive") |>
        _$total_prev
    n_negative <- tax_filt_list[[i]] |>
        filter(Covid == "Negative") |>
        _$total_prev
    # Run exact binomial test
    binom_list[[i]] <- binom.test(
        x = n_positive,
        n = n_positive + n_negative,
        p = 0.5,
        alternative = "greater"
    )
    results_list[[i]] <- data.frame(
        Tax = unique(prev_df$Tax)[i],
        estimate = binom_list[[i]]$estimate,
        n_positive = n_positive,
        n_negative = n_negative,
        n_delta = n_positive - n_negative,
        p_value = binom_list[[i]]$p.value
    )
}

binom_res_df <-
    do.call(rbind, results_list) |>
    mutate(padj = p.adjust(p_value, method = "fdr"))
binom_res_df |> view()

# write.xlsx(binom_res_df, file = "processed_data/summary_tables/patho_prev_binom_results.xlsx")


# Compile all pathogen plots ----
ggarrange(
    ggarrange(
        # ggplot() +
        #     geom_blank(),
        patho_abund,
        # ggplot() +
        #     geom_blank(),
        bray_pcoa_gg,
        # ggplot() +
        #     geom_blank(),
        eld_aligned_plots2,
        ncol = 1,
        # heights = c(0.25, 1, 0.1, 1, 0.25),
        heights = c(.75, 1, .75),
        # labels = c("", "A", "B", "", "")
        labels = c("A", "B", "C")
    ),
    ggarrange(
        chi_gg2,
        patho_hm,
        ncol = 1,
        heights = c(1.2, 1),
        labels = c("D", "E")
    ),
    widths = c(1, 1.5)
)

# ggsave(
#     filename = "processed_data/figures/patho_plots_combined2.png",
#     units = "in", width = 12, height = 10, dpi = 320
# )


# Visualize the wilcox results ----
abund_prev_patho_df <-
    wilcox_patho_df |>
    pivot_longer(
        cols = c(Negative, Positive),
        names_to = "Covid",
        values_to = "value"
    ) |>
    mutate(type = "Abundance") |>
    select(Tax, statistic, p.value, Covid, value, type) |>
    rbind(
        fisher_results_df |>
            pivot_longer(
                cols = c(n_prev_positive, n_prev_negative),
                names_to = "Covid",
                values_to = "value"
            ) |>
            rename(
                statistic = estimate,
                p.value = p_value
            ) |>
            mutate(
                type = "Prevalence",
                Covid = if_else(str_detect(Covid, "positive"), "Positive", "Negative")
            ) |>
            select(Tax, statistic, p.value, Covid, value, type)
    ) |>
    mutate(
        p.value = round(p.value, 2),
        p_lab = case_when(
            p.value <= 0.05 & p.value > 0.01 ~ "*",
            p.value <= 0.01 & p.value > 0.001 ~ "**",
            p.value <= 0.001 ~ "***",
            TRUE ~ NA
        )
    )

# view(abund_prev_patho_df)

abund_prev_patho_gg <-
    ggplot(
        mapping = aes(
            x = Covid,
            y = reorder(Tax, desc(Tax))
        )
    ) +
    # geom_tile() +
    geom_tile(
        data = abund_prev_patho_df |>
            filter(type == "Abundance"),
        mapping = aes(fill = log10(value / 100)),
        color = "black"
    ) +
    scale_fill_viridis_c(
        option = "cividis",
        name = "log10(Relative abundance)",
        guide = guide_colorbar(position = "right")
    ) +
    ggnewscale::new_scale_fill() +
    geom_tile(
        data = abund_prev_patho_df |>
            filter(type == "Prevalence"),
        mapping = aes(fill = value),
        color = "black"
    ) +
    scale_fill_viridis_c(
        option = "viridis",
        name = "Prevalence",
        guide = guide_colorbar(position = "right")
    ) +
    geom_text(
        data = abund_prev_patho_df |>
            filter(Covid == "Positive" & Tax != "Aliarcobacter butzleri"),
        mapping = aes(label = p_lab),
        color = "red",
        size = 7,
        vjust = 0.8
    ) +
    geom_text(
        data = abund_prev_patho_df |>
            filter(Covid == "Negative" & Tax == "Aliarcobacter butzleri" & type == "Abundance"),
        mapping = aes(label = p_lab),
        color = "black",
        size = 7,
        vjust = 0.8
    ) +
    geom_text(
        data = abund_prev_patho_df |>
            filter(Covid == "Positive" & Tax == "Aliarcobacter butzleri" & type == "Prevalence"),
        mapping = aes(label = p_lab),
        color = "red",
        size = 7,
        vjust = 0.8
    ) +
    facet_grid2(
        cols = vars(type),
        scales = "free",
        space = "free",
        axes = FALSE
    ) +
    labs(
        x = "SARS-CoV-2"
    ) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    theme_classic() +
    theme(
        axis.text.x = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_markdown(size = text_size, face = "italic"),
        axis.title.x = element_text(size = text_size),
        axis.title.y = element_blank(),
        axis.line.x.top = element_line(color = "black"),
        axis.line.y.right = element_line(color = "black"),
        legend.text = element_text(size = text_size),
        legend.title = element_text(size = text_size),
        legend.title.position = "top",
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.justification = c(0.9, 0.9),
        legend.key.height = unit(12, "pt"),
        legend.key.width = unit(24, "pt"),
        # legend.key.size = unit(5, "pt"),
        legend.ticks = element_line(color = "black"),
        legend.frame = element_rect(color = "black"),
        panel.background = element_rect(fill = "black"),
        panel.border = element_rect(color = "black"),
        strip.text.y.right = element_markdown(size = text_size, angle = 0, hjust = 0, margin = margin(0, 0, 0, 5, "pt")),
        strip.text.x.top = element_text(size = text_size, angle = 0, hjust = 0.5, margin = margin(0, 0, 5, 0, "pt")),
        strip.background = element_blank(),
        plot.title = element_text(size = text_size, hjust = 0.45)
    )
abund_prev_patho_gg

all_patho_hm <-
    ggarrange(
        patho_hm +
            theme(
                plot.margin = margin(t = 3, r = 3, b = 0, l = 3, unit = "pt")
            ),
        abund_prev_patho_gg +
            theme(
                axis.text.y = element_blank(),
                axis.ticks.y.left = element_blank(),
                strip.text.x.top = element_text(size = 10, color = "black"),
                plot.margin = margin(t = 0, r = 3, b = 0, l = 3, unit = "pt")
            ),
        widths = c(1, 0.5),
        align = "h",
        labels = c("A", "B")
    )

ggdraw(
    all_patho_hm +
        theme(
            strip.text.x.top = element_text(size = 10),
            plot.title = element_text(size = 10),
            legend.title.position = "top"
        )
) +
    draw_plot(
        patho_abund +
            ggtitle("C") +
            theme(
                plot.margin = margin(0, 0, 0, 0, "pt"),
                axis.title = element_text(size = 12),
                axis.text.x = element_text(size = 10, angle = 30, hjust = 1, margin = margin(0, 0, 0, 0, "pt"))
            ),
        x = 0.82, y = 0.06, width = 0.165, height = 0.5
    )


ggsave(
    filename = "processed_data/figures_v2/fig7_pathobiome_v2.png",
    units = "in", width = 12, height = 7, dpi = 320
)
