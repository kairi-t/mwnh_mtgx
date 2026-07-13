# Programmed by: Kairi Tanaka
# Programmed on: 12-09-2025
# Programmed to: analyze ARGs-OAP output
# Last modified by: Kairi Tanaka
# Last modified on: 01-12-2026
# Last modified to: incorporate mixed model in stats

# Set working directory ----
setwd("~/Documents/LyuLab/mwnh_mtgx")

# Load packages ----
# packages <- c("tidyverse", "ggpubr", "ggtext", "ggh4x", "cowplot")
packages <- c("tidyverse", "ggpubr", "ggtext", "ggh4x", "cowplot", "ggmagnify", "lmerTest", "lme4")
lapply(packages, library, character.only = TRUE)

# Load data ----
type_norm_cell <-
    readr::read_delim(file = "intermediate_data/output/normalized_cell.type.txt") |>
    select(-contains("PM02"))
subtype_norm_cell <-
    readr::read_delim(file = "intermediate_data/output/normalized_cell.subtype.txt") |>
    select(-contains("PM02"))
# type_norm_cell |> view()
# subtype_norm_cell |> view()
# saveRDS(type_norm_cell, file = "intermediate_data/output/type_norm_cell.rds")
# saveRDS(subtype_norm_cell, file = "intermediate_data/output/subtype_norm_cell.rds")


# Load metadata ----
metadata <- openxlsx::read.xlsx("raw_data/metadata/metadata_v3_11182025.xlsx")
# view(metadata)

# Clean data and integrate metadata ----
## type normalized by cell # ----
clean_type_norm_cell <-
    type_norm_cell |>
    pivot_longer(
        col = -type,
        names_to = "sampleID",
        values_to = "count"
    ) |>
    mutate(
        type = str_replace_all(type, "_", " "),
        sample = str_remove(sampleID, "-\\d{1}_clean")
    ) |>
    merge(
        metadata |>
            mutate(
                sample = str_remove(Raw.Label, " \\d{1}")
            ),
        by = "sample"
    )
# view(clean_type_norm_cell)


## subtype normalized by cell # ----
clean_subtype_norm_cell <-
    subtype_norm_cell |>
    pivot_longer(
        col = -subtype,
        names_to = "sampleID",
        values_to = "count"
    ) |>
    mutate(
        subtype = str_replace_all(subtype, "_", " "),
        sample = str_remove(sampleID, "-\\d{1}_clean")
    ) |>
    merge(
        metadata |>
            mutate(
                sample = str_remove(Raw.Label, " \\d{1}")
            ),
        by = "sample"
    ) |>
    mutate(
        type = str_extract(subtype, paste(unique(clean_type_norm_cell$type), collapse = "|")),
        subtype = str_remove_all(subtype, paste(unique(clean_type_norm_cell$type), collapse = "|"))
    )
# clean_subtype_norm_cell |> view()

# Visualize data ----
# Set theme
text_size <- 12
text_color <- "black"
line_color <- "black"
rect_color <- "white"
theme_set(
    theme_cowplot() +
        theme(
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.background = element_rect(color = rect_color),
            strip.background = element_blank(),
            strip.text = element_markdown(size = text_size, color = text_color),
            legend.text = element_markdown(size = text_size, color = text_color),
            legend.title = element_text(size = text_size, color = text_color),
            axis.title = element_text(size = text_size, color = text_color),
            axis.text = element_text(size = text_size, color = text_color),
            axis.line = element_line(color = line_color),
            axis.ticks = element_line(color = line_color),
        )
)

covid_colors <- c("Negative" = "grey55", "Positive" = "red")

# Visualize type-level heatmap ----
clean_type_norm_cell |>
    # filter(subtype %in% sig_wilcox_subtype_norm_cell$subtype) |>
    filter(count > 0) |>
    mutate(
        # count = log10(count),
        type = str_to_title(type),
        type = if_else(
            str_detect(type, "-"),
            "MLS",
            type
        ),
        # type = str_replace_all(type, "-", "<br>"),
        type = str_replace_all(type, "Fatty Acid", "FA"),
        type = str_replace_all(type, "Beta Lactam", "Beta-Lactam"),
        count = count * 1e6
    ) |>
    ggplot(
        mapping = aes(
            x = SiteID,
            y = reorder(type, desc(type)),
            # fill = count
            fill = log10(count)
        )
    ) +
    # geom_tile() +
    geom_tile(color = "black") +
    facet_wrap2(
        ~Covid,
        scales = "free_x",
        axes = FALSE,
        remove_labels = TRUE
    ) +
    labs(
        x = "Sample",
        y = "ARGs",
        # fill = "log10(copies/cell)",
        fill = "log10(CPMC)",
        title = "SARS-CoV-2"
    ) +
    scale_fill_viridis_c(
        option = "inferno",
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
        # axis.text.y = element_text(size = text_size, face = "bold"),
        axis.text.y = element_text(size = text_size),
        # axis.title = element_text(size = text_size, face = "bold"),
        axis.title.x = element_text(size = text_size),
        axis.title.y = element_blank(),
        axis.line.x.top = element_line(color = "black"),
        axis.line.y.right = element_line(color = "black"),
        # legend.title = element_text(size = text_size, face = "bold"),
        legend.title = element_text(size = text_size),
        legend.text = element_text(size = text_size),
        # legend.text = element_text(size = text_size, angle = 30, hjust = 1, margin = margin(0,0,0,0,"pt")),
        legend.position = "bottom",
        legend.title.position = "top",
        legend.key.height = unit(12, "pt"),
        legend.key.width = unit(24, "pt"),
        # legend.key.size = unit(5, "pt"),
        legend.ticks = element_line(color = "black"),
        legend.frame = element_rect(color = "black"),
        panel.background = element_rect(fill = "black"),
        panel.border = element_rect(color = "black"),
        # strip.text.y.right = element_markdown(size = text_size, angle = 0, hjust = 0, face = "bold", margin = margin(0, 0, 0, 5, "pt")),
        strip.text.y.right = element_markdown(size = text_size, angle = 0, hjust = 0, margin = margin(0, 0, 0, 5, "pt")),
        # strip.text.x.top = element_text(size = text_size, angle = 0, hjust = 0.5, face = "bold", margin = margin(0, 0, 5, 0, "pt")),
        strip.text.x.top = element_text(size = text_size, angle = 0, hjust = 0.5, margin = margin(0, 0, 5, 0, "pt")),
        strip.background = element_blank(),
        # plot.title = element_text(size = text_size, face = "bold", hjust = 0.45)
        plot.title = element_text(size = text_size, hjust = 0.45)
    ) -> args_type_hm
args_type_hm
# ggsave(
#     args_type_hm,
#     filename = "processed_data/figures/args_subtype_hm.png",
#     units = "in", width = 15, height = 15, dpi = 320
# )

# Run Wilcoxon test per type ----
type_wilcox <-
    clean_type_norm_cell |>
    mutate(count = count * 1e6) |>
    nest(data = -type) |>
    mutate(
        test = map(
            .x = data,
            ~ wilcox.test(log10(count) ~ Covid, data = .x) |> broom::tidy()
        )
    ) |>
    unnest(cols = c(data, test)) |>
    mutate(padj = p.adjust(p.value, method = "fdr"))
# view(type_wilcox)

## Make a summary table ----
type_wilcox_summary <-
    type_wilcox |>
    select(type, statistic, p.value, padj) |>
    distinct() |>
    merge(
        clean_type_norm_cell |>
            mutate(count = count * 1e6) |>
            filter(count > 0) |>
            summarize(
                mean = mean(count, na.rm = TRUE),
                sd = sd(count, na.rm = TRUE),
                n = n(),
                .by = c("type", "Covid")
            ) |>
            pivot_wider(
                names_from = "Covid",
                values_from = c("mean", "sd", "n")
            ) |>
            select(type, mean_Negative, mean_Positive, sd_Negative, sd_Positive, n_Negative, n_Positive),
        by = "type"
    )
# view(type_wilcox_summary)
# write.xlsx(type_wilcox_summary, file = "processed_data/summary_tables/abx_type_wilcox_summary.xlsx")

enriched_args <-
    type_wilcox_summary |>
    filter(round(p.value, 2) <= 0.05) |>
    _$type

# Calculate prevalence ----
n_negative <-
    type_wilcox |>
    filter(Covid == "Negative") |>
    select(SiteID, Covid) |>
    distinct() |>
    nrow()
n_positive <-
    type_wilcox |>
    filter(Covid == "Positive") |>
    select(SiteID, Covid) |>
    distinct() |>
    nrow()

prev_df <-
    type_wilcox |>
    mutate(
        prevalence = if_else(count > 0, 1, 0)
    ) |>
    # filter(prevalence > 0) |>
    select(type, SiteID, Covid, prevalence)

# Fisher's test ----
type_prev_list <- list()
fisher_list <- list()
fisher_results_list <- list()

for (i in 1:length(unique(prev_df$type))) {
    # Filter by the type
    # i <- 8
    type_prev_list[[i]] <- prev_df |>
        filter(type == unique(prev_df$type)[i]) |>
        mutate(prevalence = if_else(prevalence == 1, "Present", "Absent"))
    # type_prev_list[[i]]
    # Count the number of positive and negative samples with the pathogen
    n_arg_positive <-
        type_prev_list[[i]] |>
        filter(Covid == "Positive" & prevalence == "Present") |>
        nrow()
    n_arg_negative <-
        type_prev_list[[i]] |>
        filter(Covid == "Negative" & prevalence == "Present") |>
        nrow()
    # Run Fisher's exact test
    if (n_arg_positive == n_positive & n_arg_negative == n_negative) {
        fisher_results_list[[i]] <- data.frame(
            Type = unique(prev_df$type)[i],
            estimate = NA,
            n_positive = n_positive,
            n_negative = n_negative,
            n_arg_positive = n_arg_positive,
            n_arg_negative = n_arg_negative,
            n_prev_positive = n_arg_positive / n_positive,
            n_prev_negative = n_arg_negative / n_negative,
            p_value = NA
        )
    } else {
        fisher_list[[i]] <- fisher.test(
            x = type_prev_list[[i]]$prevalence,
            y = type_prev_list[[i]]$Covid,
            alternative = "greater"
        )
        # fisher_list[[i]]
        fisher_results_list[[i]] <- data.frame(
            Type = unique(prev_df$type)[i],
            estimate = fisher_list[[i]]$estimate,
            n_positive = n_positive,
            n_negative = n_negative,
            n_arg_positive = n_arg_positive,
            n_arg_negative = n_arg_negative,
            n_prev_positive = n_arg_positive / n_positive,
            n_prev_negative = n_arg_negative / n_negative,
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
# view(fisher_results_df)
# openxlsx::write.xlsx(fisher_results_df, file = "processed_data/summary_tables/arg_prev_fisher_results.xlsx")

# Visualize the wilcox results ----
abund_prev_arg_df <-
    type_wilcox_summary |>
    pivot_longer(
        cols = c(mean_Negative, mean_Positive),
        names_to = "Covid",
        values_to = "value"
    ) |>
    mutate(
        data_type = "Abundance",
        Covid = str_remove(Covid, "^mean_")
    ) |>
    select(type, statistic, p.value, Covid, value, data_type) |>
    rbind(
        fisher_results_df |>
            pivot_longer(
                cols = c(n_prev_positive, n_prev_negative),
                names_to = "Covid",
                values_to = "value"
            ) |>
            rename(
                statistic = estimate,
                p.value = p_value,
                type = Type
            ) |>
            mutate(
                data_type = "Prevalence",
                Covid = if_else(str_detect(Covid, "positive"), "Positive", "Negative")
            ) |>
            select(type, statistic, p.value, Covid, value, data_type)
    ) |>
    mutate(
        p.value = round(p.value, 2),
        p_lab = case_when(
            p.value <= 0.05 & p.value > 0.01 ~ "*",
            p.value <= 0.01 & p.value > 0.001 ~ "**",
            p.value <= 0.001 ~ "***",
            TRUE ~ NA
        ),
        type = str_to_title(type),
        type = if_else(str_detect(type, "-"), "MLS", type),
        type = str_replace_all(type, "Fatty Acid", "FA"),
        type = str_replace_all(type, "Beta Lactam", "Beta-Lactam")
    )

# view(abund_prev_arg_df)

abund_prev_arg_gg <-
    ggplot(
        mapping = aes(
            x = Covid,
            y = reorder(type, desc(type))
        )
    ) +
    # geom_tile() +
    geom_tile(
        data = abund_prev_arg_df |>
            filter(data_type == "Abundance"),
        mapping = aes(fill = log10(value)),
        color = "black"
    ) +
    scale_fill_viridis_c(
        option = "cividis",
        # name = "log10(copies/cell)",
        name = "log10(CPMC)",
        guide = guide_colorbar(position = "right")
    ) +
    ggnewscale::new_scale_fill() +
    geom_tile(
        data = abund_prev_arg_df |>
            filter(data_type == "Prevalence"),
        mapping = aes(fill = value),
        color = "black"
    ) +
    scale_fill_viridis_c(
        option = "viridis",
        name = "Prevalence",
        guide = guide_colorbar(position = "right")
    ) +
    geom_text(
        data = abund_prev_arg_df |>
            filter(Covid == "Positive"),
        mapping = aes(label = p_lab),
        color = "red",
        size = 7,
        vjust = 0.8
    ) +
    facet_grid2(
        cols = vars(data_type),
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
        axis.text.y = element_markdown(size = text_size),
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
abund_prev_arg_gg

args_abund_df <-
    clean_type_norm_cell |>
    mutate(count = count * 1e6) |>
    select(sample, type, Covid, count) |>
    summarize(
        count = sum(count, na.rm = TRUE),
        .by = c(Covid, sample)
    ) |>
    mutate(data_type = "Total") |>
    rbind(
        clean_type_norm_cell |>
            mutate(count = count * 1e6) |>
            filter(type %in% enriched_args) |>
            select(sample, type, Covid, count) |>
            summarize(
                count = sum(count, na.rm = TRUE),
                .by = c(Covid, sample)
            ) |>
            mutate(data_type = "Enriched")
    )
args_abund_df

args_abund_summary <-
    args_abund_df |>
    summarize(
        mean = mean(count, na.rm = TRUE),
        sd = sd(count, na.rm = TRUE),
        se = sd / sqrt(n()),
        .by = c("Covid", "data_type")
    )
# view(args_abund_summary)
# write.xlsx(args_abund_summary, file = "processed_data/summary_tables/args_abund_summary.xlsx")

args_abund <-
    args_abund_df |>
    ggplot(
        mapping = aes(
            # x = reorder(type, -count),
            x = Covid,
            # y = reorder(subtype, -rpk)
            # y = count,
            y = log10(count),
            # fill = reorder(type, -count)
            fill = Covid
        )
    ) +
    stat_summary(
        geom = "errorbar",
        width = 0.5
    ) +
    stat_summary(
        geom = "col",
        color = "black",
        fun = "mean",
    ) +
    geom_point(
        shape = 24,
        size = 2,
        position = position_jitter(width = 0.3),
        alpha = 0.75
    ) +
    geom_pwc(
        method = "wilcox_test",
        y.position = 6.5, ,
        vjust = 0.6,
        label.size = 8,
        size = 0.5,
        label = "p.signif",
        hide.ns = TRUE,
        tip.length = c(0.2, 0.1)
    ) +
    facet_wrap2(
        ~data_type,
        axes = TRUE,
        remove_labels = TRUE
    ) +
    labs(x = "SARS-CoV-2", y = "CPMC") +
    scale_fill_manual(values = covid_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    theme(
        legend.position = "none",
        plot.margin = margin(0, 0, 0, 0, "pt"),
        axis.title = element_text(size = 12),
        axis.text.x = element_text(size = 10, angle = 30, hjust = 1, margin = margin(0, 0, 0, 0, "pt"))
    )
args_abund

# ggsave(
#     abx_type_norm,
#     filename = "processed_data/figures/abx_type_norm.png",
#     units = "in", width = 3, height = 3, dpi = 320
# )

all_patho_hm <-
    ggarrange(
        args_type_hm +
            theme(
                plot.margin = margin(t = 3, r = 3, b = 0, l = 10, unit = "pt")
            ),
        abund_prev_arg_gg +
            theme(
                axis.text.y = element_blank(),
                axis.ticks.y.left = element_blank(),
                strip.text.x.top = element_text(size = 10, color = "black"),
                plot.margin = margin(t = 0, r = 20, b = 0, l = 3, unit = "pt")
            ),
        widths = c(1, 0.5),
        align = "h",
        labels = c("A", "B")
    )
all_patho_hm

ggdraw(
    all_patho_hm +
        theme(
            strip.text.x.top = element_text(size = 10),
            plot.title = element_text(size = 10),
            legend.title.position = "top"
        )
) +
    draw_plot(
        args_abund +
            ggtitle("C") +
            theme(
                plot.margin = margin(0, 0, 0, 0, "pt"),
                axis.title = element_text(size = 12),
                axis.text.x = element_text(size = 10, angle = 30, hjust = 1, margin = margin(0, 0, 0, 0, "pt"))
            ),
        x = 0.82, y = 0.06, width = 0.165, height = 0.5
    )


ggsave(
    filename = "processed_data/figures_v2/fig8_resistome_v2.png",
    units = "in", width = 12, height = 10, dpi = 320
)



options(
    vsc.dev.args = list(
        width = 10000,
        height = 4500,
        pointsize = 12,
        res = 300
    )
)

library(ggpattern)

clean_type_norm_cell2 <-
    clean_type_norm_cell |>
    mutate(
        type = str_to_title(type),
        type = case_when(
            str_detect(type, "Fatty Acid") ~ str_replace(type, "Fatty Acid", "FA"),
            str_detect(type, "Beta") ~ str_replace(type, "Beta ", "Beta-"),
            str_detect(type, "n\\sT") ~ str_replace(type, "\\s", "/"),
            str_detect(type, "-Lincosamide-") ~ "MLS",
            TRUE ~ type
        ),
    )

clean_type_norm_cell_sig <-
    clean_type_norm_cell |>
    filter(type %in% c(type_wilcox_summary |> filter(padj <= 0.05) |> _$type)) |>
    mutate(
        type = str_to_title(type),
        type = case_when(
            str_detect(type, "Fatty Acid") ~ str_replace(type, "Fatty Acid", "FA"),
            str_detect(type, "Beta") ~ str_replace(type, "Beta ", "Beta-"),
            str_detect(type, "n\\sT") ~ str_replace(type, "\\s", "/"),
            str_detect(type, "-Lincosamide-") ~ "MLS",
            TRUE ~ type
        ),
    )

## Visualize ----
type_wilcox_summary_gg <-
    clean_type_norm_cell2 |>
    ggplot(
        mapping = aes(
            # x = reorder(type, -mean),
            # y = mean,
            x = reorder(type, -count),
            y = count * 1000000,
            fill = Covid
        )
    ) +
    stat_summary(
        geom = "col",
        fun = "mean",
        color = "black",
        position = position_dodge(width = 0.9)
    ) +
    stat_summary(
        data = clean_type_norm_cell_sig,
        geom = "col_pattern",
        pattern_fill = "white",
        pattern_fill2 = "white",
        fun = "mean",
        color = "black",
        position = position_dodge(width = 0.9)
    ) +
    stat_summary(
        geom = "errorbar",
        color = "black",
        fun.data = "mean_se",
        fun.args = list(mult = 1),
        position = position_dodge(width = 0.9),
        width = 0.25
    ) +
    # geom_errorbar(
    #     mapping = aes(
    #         ymin = mean - se,
    #         ymax = mean + se
    #     ),
    #     position = position_dodge(width = 0.9),
    #     width = 0.25
    # ) +
    # geom_col(
    #     color = "black",
    #     position = position_dodge(width = 0.9)
    # ) +
    geom_pwc(
        mapping = aes(group = Covid),
        # y.position = c(5.8, 5.8, 5, 4.8, 4, 3.8, 3, 3),
        y.position = c(6.8, 6.8, 6, 5.8, 5, 4.8, 4, 4),
        method = "wilcox_test",
        p.adjust.method = "fdr",
        label = "p.adj.signif",
        label.size = 6,
        hide.ns = TRUE
    ) +
    labs(
        x = "", y = "ARGs (CPMC)", fill = "SARS-CoV-2",
        subtitle = "*: p<sub>adj</sub> ≤ 0.05"
    ) +
    scale_fill_manual(values = covid_colors) +
    # scale_y_continuous(
    #     expand = expansion(mult = c(0, 0.1)),
    #     trans = scales::pseudo_log_trans(base = 10, sigma = 1e-6),
    #     breaks = c(0, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1)
    #     # labels = c("0", "0.00001", "0.0001", "0.001", "0.01", "0.1", "1")
    # ) +
    scale_y_continuous(
        expand = expansion(mult = c(0, 0.1)),
        trans = scales::pseudo_log_trans(base = 10, sigma = 0.1),
        breaks = c(0, 1, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6)
        # labels = c("0", "0.00001", "0.0001", "0.001", "0.01", "0.1", "1")
    ) +
    annotation_logticks(sides = "l", outside = TRUE) +
    # coord_cartesian(ylim = c(0, 1.1), clip = "off") +
    coord_cartesian(clip = "off") +
    # facet_wrap2(
    #     ~type,
    #     nrow = 2,
    #     scales = "free"
    # ) +
    theme(
        axis.text.x = element_text(size = 10, angle = 30, hjust = 1, vjust = 1),
        axis.text.y = element_text(margin = margin(0, 8, 0, 0, "pt")),
        plot.subtitle = element_markdown(hjust = 0.97),
        # legend.position = "bottom",
        legend.position = c(0.92, 0.8),
        plot.margin = margin(8, 5, 0, 5, "pt")
    )
type_wilcox_summary_gg

ggsave(
    type_wilcox_summary_gg,
    filename = "processed_data/figures/abx_type_pwc.png",
    units = "in", width = 10, height = 5, dpi = 320
)

# PCoA analysis ----
## Calculate Bray-Curtis dissimilarity ----
bray_subtype <- vegan::vegdist(
    subtype_norm_cell |>
        column_to_rownames(var = "subtype") |>
        # type_norm_cell |>
        #     column_to_rownames(var = "type") |>
        rename_with(~ gsub("-\\d{1}_clean", "", .), .cols = everything()) |>
        t(),
    method = "bray"
)
# dim(as.matrix(bray_subtype))
# view(as.matrix(bray_subtype))

### Clean metadata ----
bray_meta <-
    metadata |>
    mutate(sample = str_remove(Raw.Label, " \\d{1}")) |>
    filter(sample %in% rownames(as.matrix(bray_subtype))) |>
    select(sample, Covid, Site) |>
    column_to_rownames(var = "sample") |>
    data.frame()
# dim(bray_meta)
# view(bray_meta)
# view(metadata)

### Permanova ----
library(RRPP)
bray_subtype_lm_rrpp <-
    lm.rrpp(
        bray_subtype ~ Covid / Site,
        # bray_subtype ~ Covid,
        data = bray_meta,
        iter = 999,
        seed = 1234,
        Parallel = TRUE
    )

bray_subtype_perm <-
    anova(
        bray_subtype_lm_rrpp,
        effect.type = "F",
        error = c("Residuals", "Covid:Site")
        # error = c("Residuals")
    )
bray_subtype_perm

bray_subtype_lm_null <-
    lm.rrpp(
        bray_subtype ~ 1 / Site,
        data = bray_meta,
        iter = 999,
        seed = 1234,
        Parallel = TRUE
    )

bray_subtype_pw <-
    pairwise(
        bray_subtype_lm_rrpp,
        bray_subtype_lm_null,
        groups = bray_meta$Covid
    ) |>
    summary(show.vectors = TRUE) |>
    _$summary.table
bray_subtype_pw
# p = 0.079

## Ordinate using PCoA ----
bray_subtype_pcoa <- ape::pcoa(bray_subtype)

# Extract coordinates and merge metadata
bray_subtype_pcoa_df <-
    bray_subtype_pcoa$vectors |>
    data.frame() |>
    rownames_to_column(var = "sampleID") |>
    select(sampleID, Axis.1:Axis.3) |>
    mutate(
        sample = str_remove(sampleID, "-\\d{1}_clean")
    ) |>
    merge(
        metadata |>
            mutate(
                sample = str_remove(Raw.Label, " \\d{1}")
            ),
        by = "sample"
    )

# Calculate centroids
bray_subtype_centroids <- aggregate(
    cbind(Axis.1, Axis.2) ~ Covid,
    data = bray_subtype_pcoa_df,
    FUN = mean
)
bray_subtype_centroids

# Add letters to centroids from pairwise comparison
bray_subtype_centroids$letter <- c("a", "a")

## Plot BC PCoA ----
bray_subtype_pcoa_gg <-
    bray_subtype_pcoa_df |>
    ggplot(
        mapping = aes(
            x = Axis.1,
            y = Axis.2,
            fill = Covid
        )
    ) +
    stat_stars(mapping = aes(color = Covid), geom = "segment") +
    geom_point(mapping = aes(fill = Covid), shape = 24, size = 3) +
    stat_stars(mapping = aes(color = Covid), geom = "point", shape = 16, size = 9, show.legend = FALSE) +
    stat_stars(mapping = aes(color = Covid), fill = "grey33", geom = "point", shape = 21, size = 7, show.legend = FALSE) +
    geom_text(data = bray_subtype_centroids, mapping = aes(label = letter), color = "white", fontface = "bold", size = 5) +
    labs(
        title = "Elderly (resistome)",
        x = paste0("PC1 (Variance explained: ", round(bray_subtype_pcoa$values$Relative_eig[1] * 100, 2), "%)"),
        y = paste0("PC2 (Variance explained: ", round(bray_subtype_pcoa$values$Relative_eig[2] * 100, 2), "%)"),
        fill = "SARS-CoV-2",
        color = "SARS-CoV-2"
    ) +
    scale_fill_manual(values = covid_colors) +
    scale_color_manual(values = covid_colors) +
    scale_x_continuous(sec.axis = dup_axis()) +
    scale_y_continuous(sec.axis = dup_axis()) +
    theme(
        axis.title.x.top = element_blank(),
        axis.title.y.right = element_blank(),
        axis.text.x.top = element_blank(),
        axis.text.y.right = element_blank(),
        legend.position = "inside",
        legend.position.inside = c(0.2, 0.85),
        legend.box.margin = margin(0, 0, 0, 0, "pt"),
        legend.margin = margin(5, 5, 5, 5, "pt"),
        legend.background = element_rect(color = "black"),
        # legend.text = element_text(size = 12),
        legend.title = element_text(size = 12)
    )
bray_subtype_pcoa_gg

# ggsave(
#     bray_subtype_pcoa_gg,
#     filename = "processed_data/figures/bray_subtype_pcoa.png",
#     units = "in", width = 5, height = 5, dpi = 320
# )

# Visualize erm gene comparisons ----
erm_data <- subtype_norm_cell |>
    mutate(
        mls = if_else(str_detect(subtype, "macrolide-lincosamide-streptogramin__"), TRUE, FALSE)
    ) |>
    filter(mls == TRUE) |>
    mutate(
        erm = if_else(str_detect(subtype, "__erm"), TRUE, FALSE),
        msr = if_else(str_detect(subtype, "__msr"), TRUE, FALSE)
    ) |>
    filter(erm == TRUE | msr == TRUE) |>
    mutate(
        arg = str_remove(subtype, "macrolide-lincosamide-streptogramin__")
    ) |>
    select(-subtype, -erm) |>
    pivot_longer(
        col = -arg,
        names_to = "sampleID",
        values_to = "count"
    ) |>
    mutate(
        # subtype = str_replace_all(type, "_", " "),
        sample = str_remove(sampleID, "-\\d{1}_clean")
    ) |>
    merge(
        metadata |>
            mutate(
                sample = str_remove(Raw.Label, " \\d{1}")
            ),
        by = "sample"
    )
erm_data |>
    ggplot(
        mapping = aes(
            x = Covid,
            y = count,
            fill = Covid
        )
    ) +
    geom_errorbar(
        data = erm_data |>
            summarize(
                mean = mean(count, na.rm = TRUE),
                sd = sd(count, na.rm = TRUE),
                .by = c(arg, Covid)
            ),
        mapping = aes(ymin = 0, ymax = mean + sd, x = Covid),
        color = "black",
        position = position_dodge(width = 0.9),
        width = 0.5,
        inherit.aes = FALSE
    ) +
    stat_summary(
        geom = "col",
        fun = "mean",
        color = "black"
    ) +
    stat_pwc(method = "t_test") +
    facet_wrap2(
        ~arg,
        scales = "free_y",
        axes = TRUE,
        remove_labels = TRUE,
        nrow = 2
    ) +
    labs(y = "copies/cell", x = "", fill = "SARS-CoV-2") +
    scale_fill_manual(values = c("grey", "red")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    theme(
        legend.position = "bottom",
        # legend.position = "none",
        # axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1)
        axis.text.x = element_blank()
    )

ggsave(
    filename = "processed_data/figures/erm_comps.png",
    units = "in", width = 20, height = 5, dpi = 320
)

wilcox_subtype_norm_cell <-
    clean_subtype_norm_cell |>
    mutate(count = count * 1e6) |>
    nest(data = -subtype) |>
    mutate(
        test = map(
            .x = data,
            ~ wilcox.test(count ~ Covid, data = .x) |> broom::tidy()
        )
    ) |>
    unnest(cols = c(data, test)) |>
    mutate(padj = p.adjust(p.value, method = "fdr"))
# wilcox_subtype_norm_cell |> view()

sig_wilcox_subtype_norm_cell <-
    wilcox_subtype_norm_cell |>
    select(type, subtype, statistic, p.value, padj) |>
    distinct() |>
    # filter(p.value < 0.05) |>
    filter(padj < 0.05) |>
    arrange(type, subtype)
# sig_wilcox_subtype_norm_cell |> view()

options(
    vsc.dev.args = list(
        width = 4500,
        height = 4500,
        pointsize = 12,
        res = 300
    )
)

clean_subtype_norm_cell |>
    filter(subtype %in% sig_wilcox_subtype_norm_cell$subtype) |>
    filter(count > 0) |>
    mutate(
        count = log10(count),
        type = if_else(
            type %in% c(type_wilcox_summary |> filter(padj <= 0.05) |> _$type),
            paste0("**", type, "**"),
            type
        ),
        type = str_to_title(type),
        type = str_replace_all(type, "-", "<br>"),
        type = str_replace_all(type, "Fatty Acid", "FA"),
        type = str_replace_all(type, "Beta Lactam", "Beta-Lactam"),
        subtype = str_remove(subtype, " conferring resistance to "),
        subtype = str_replace(subtype, "  ", " "),
        subtype = str_replace(subtype, "Streptococcus", "S."),
        subtype = str_replace(subtype, "Lactobacillus", "L."),
        subtype = str_replace(subtype, "Escherichia", "E."),
        subtype = str_replace(subtype, "Other c", "C")
    ) |>
    ggplot(
        mapping = aes(
            x = SiteID,
            y = subtype,
            fill = count
        )
    ) +
    # geom_tile() +
    geom_tile(color = "black") +
    facet_grid2(
        cols = vars(Covid),
        rows = vars(type),
        scales = "free",
        space = "free",
        axes = FALSE
    ) +
    labs(
        x = "Sample",
        y = "ARGs",
        fill = "log10(copies/cell)",
        title = "SARS-CoV-2"
    ) +
    scale_fill_viridis_c(
        option = "inferno",
        guide = guide_colorbar(
            title.position = "bottom",
            title.hjust = 0.5
        )
    ) +
    scale_x_discrete(expand = expansion(mult = c(0, 0))) +
    scale_y_discrete(expand = expansion(mult = c(0, 0))) +
    theme_classic() +
    theme(
        axis.text.x = element_text(size = 10, angle = 90, hjust = 1, vjust = 0.5),
        # axis.text.y = element_text(size = text_size, face = "bold"),
        axis.text.y = element_text(size = text_size),
        # axis.title = element_text(size = text_size, face = "bold"),
        axis.title.x = element_text(size = text_size),
        axis.title.y = element_blank(),
        axis.line.x.top = element_line(color = "black"),
        axis.line.y.right = element_line(color = "black"),
        legend.text = element_text(size = text_size),
        # legend.title = element_text(size = text_size, face = "bold"),
        legend.title = element_text(size = text_size),
        legend.position = "bottom",
        legend.key.height = unit(12, "pt"),
        legend.key.width = unit(24, "pt"),
        # legend.key.size = unit(5, "pt"),
        legend.ticks = element_line(color = "black"),
        legend.frame = element_rect(color = "black"),
        panel.background = element_rect(fill = "black"),
        panel.border = element_rect(color = "black"),
        # strip.text.y.right = element_markdown(size = text_size, angle = 0, hjust = 0, face = "bold", margin = margin(0, 0, 0, 5, "pt")),
        strip.text.y.right = element_markdown(size = text_size, angle = 0, hjust = 0, margin = margin(0, 0, 0, 5, "pt")),
        # strip.text.x.top = element_text(size = text_size, angle = 0, hjust = 0.5, face = "bold", margin = margin(0, 0, 5, 0, "pt")),
        strip.text.x.top = element_text(size = text_size, angle = 0, hjust = 0.5, margin = margin(0, 0, 5, 0, "pt")),
        strip.background = element_blank(),
        # plot.title = element_text(size = text_size, face = "bold", hjust = 0.45)
        plot.title = element_text(size = text_size, hjust = 0.45)
    ) -> args_subtype_hm
args_subtype_hm
# ggsave(
#     args_subtype_hm,
#     filename = "processed_data/figures/args_subtype_hm.png",
#     units = "in", width = 15, height = 15, dpi = 320
# )

# Compile all ARG plots ----
# ggarrange(
#     ggarrange(
#         ggplot() +
#             geom_blank(),
#         abx_type_norm,
#         ggplot() +
#             geom_blank(),
#         bray_subtype_pcoa_gg,
#         ggplot() +
#             geom_blank(),
#         ncol = 1,
#         heights = c(0.25, 1, 0.1, 1, 0.25),
#         labels = c("", "A", "", "B", "")
#     ),
#     args_subtype_hm,
#     widths = c(1, 2.5),
#     labels = c("", "C")
# )

# ggsave(
#     filename = "processed_data/figures/args_plots_combined.png",
#     units = "in", width = 16, height = 15, dpi = 320
# )

ggarrange(
    ggarrange(
        abx_type_norm,
        bray_subtype_pcoa_gg,
        type_wilcox_summary_gg,
        ncol = 1,
        heights = c(0.3, 0.3, 0.4),
        widths = c(1, 1, 2),
        labels = c("A", "B", "C")
    ),
    args_subtype_hm,
    widths = c(1.5, 2),
    labels = c("", "D")
)

ggsave(
    filename = "processed_data/figures/args_plots_combined.png",
    units = "in", width = 16, height = 15, dpi = 320
)


# Generate summary table for subtype-level Wilcoxon test ----
library(gt)
subtype_gt <-
    wilcox_subtype_norm_cell |>
    select(type, subtype, statistic, p.value, padj) |>
    distinct() |>
    merge(
        clean_subtype_norm_cell |>
            mutate(count = count * 1e6) |>
            summarize(
                mean = mean(count, na.rm = TRUE),
                # sd = sd(count, na.rm = TRUE),
                se = sd(count, na.rm = TRUE) / sqrt(n()),
                .by = c(type, subtype, Covid)
            ) |>
            pivot_wider(
                names_from = "Covid",
                values_from = c("mean", "se")
            ),
        by = c("type", "subtype")
    ) |>
    select(type, subtype, mean_Negative, se_Negative, mean_Positive, se_Positive, statistic, p.value, padj) |>
    arrange(type, padj) |>
    # mutate(
    #     more = if_else(mean_Positive > mean_Negative, "Positive", "Negative")
    # ) |>
    # filter(padj <= 0.05) |>
    # view()
    mutate(
        type = str_to_title(type),
        # type = str_replace_all(type, "-", ""),
        subtype = str_remove(subtype, " conferring resistance to ")
    ) |>
    gt() |>
    tab_spanner(
        label = "SARS-CoV-2 Negative",
        columns = c(mean_Negative, se_Negative)
    ) |>
    tab_spanner(
        label = "SARS-CoV-2 Positive",
        columns = c(mean_Positive, se_Positive)
    ) |>
    cols_label(
        type = "ARG Type",
        subtype = "ARG Subtype",
        mean_Negative = "Mean",
        se_Negative = "SEM",
        mean_Positive = "Mean",
        se_Positive = "SEM",
        statistic = "Statistic",
        p.value = "P-value",
        padj = "Adjusted p-value",
    )
subtype_gt
gtsave(
    subtype_gt,
    filename = "processed_data/summary_tables/args_subtype_gt_v2.docx"
)
