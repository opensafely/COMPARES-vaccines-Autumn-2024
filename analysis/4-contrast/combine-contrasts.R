
# # # # # # # # # # # # # # # # # # # # #
# Purpose: Combine AJ and PLR estimates for all models within each cohort
# # # # # # # # # # # # # # # # # # # # #

# Preliminaries ----


## Import libraries ----
library("tidyverse")
library("here")
library("glue")
library("survival")
library("fs")
library("arrow")

## Import custom user functions from lib
source(here("analysis", "0-lib", "utility.R"))

## Import design elements
source(here("analysis", "0-lib", "design.R"))

## import command-line arguments ----

args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
  # use for interactive testing
  cohort <- "age65plus"
  strategy <- "aj" # "aj" or "plr"
} else {
  cohort <- args[[1]]
  strategy <- args[[2]]
}


metaparams <-
  metaparams_for_estimation |>
  filter(cohort == !!cohort)

output_dir <- here("output", "4-contrast", cohort, "contrasts")

dir_create(output_dir)

## combine estimates ----

combine_model_outputs <- function(type, strategy, split) {

  metaparams %>%
    mutate(
      data = pmap(
        .l = .,
        function(cohort, method, spec, subgroup, outcome, ...) {

          subgroup_chr <- as.character(subgroup)

          dat <-
            here("output", "4-contrast", cohort, glue("{method}-{spec}"), subgroup, outcome, strategy, glue("{type}.arrow")) |>
            read_feather() |>
            ungroup() |>
            rename(all_of(c(subgroup_level = subgroup))) |>
            mutate(
              subgroup_level_descr = fct_recoderelevel(subgroup_level, recoder[[subgroup_chr]]),
              .after = "subgroup_level"
            )
          dat
        }
      )
    ) |>
    unnest(data) |>
    # select weekly data only to reduce output checking burden
    # and ensure filesize are under 5000 row limit
    filter(time %in% as.integer(seq_len(maxfup/7)*7)) 

}

estimates <- combine_model_outputs("estimates", strategy)
contrasts <- combine_model_outputs("contrasts", strategy)

## write to csv ----

write_split_data <- function(.data, dir, fileprefix, ...) {
  .data |>
    group_by(...) |>
    group_walk(~ write_csv(.x, path(dir, glue("{fileprefix}{paste(t(.y),collapse='-')}.csv"))))
}

write_split_data(
  estimates_aj,
  output_dir,
  glue("estimates_{strategy}_"),
  outcome,
  subgroup
)
write_split_data(
  contrasts_aj,
  output_dir,
  glue("contrasts_{strategy}_"),
  outcome,
  subgroup
)


## move plots to single folder ----

output_dir_plots <- path(output_dir, "plots")
dir_create(output_dir_plots)

# save estiamtes
metaparams |>
  mutate(
    plotdir = here(
      "output",
      "4-contrast",
      cohort,
      glue("{method}-{spec}"),
      subgroup,
      outcome,
      strategy,
      "plot.png"
    ),
    plotnewdir = path(
      output_dir_plots,
      glue("{strategy}_{method}-{spec}_{subgroup}_{outcome}.png")
    ),
  ) %>%
  {
    walk2(.$plotdir, .$plotnewdir, ~ file_copy(.x, .y, overwrite = TRUE))
  }


## plot overall estimates for inspection ----

plot_contrasts <- function(data_contrasts, timeslice, method, spec, strategy, estimate, estimate.ll, estimate.ul, name) {

  reference <- case_when(
    name == "rd" ~ 0L,
    name == "rr" ~ 0L,
  )

  plot_temp <-
    data_contrasts |>
    filter(cohort == !!cohort, method == !!method, spec == !!spec, time == timeslice) |>
    group_by(outcome_descr) |>
    ggplot(aes(y = subgroup_level_descr)) +
    geom_vline(aes(xintercept = 0), linetype = "dotted", colour = "darkgrey") +
    geom_point(aes(x = {{ estimate }})) +
    geom_linerange(aes(xmin = {{ estimate.ll }}, xmax = {{ estimate.ul }})) +
    facet_grid(rows = vars(subgroup_descr), cols = vars(outcome_descr), scales = "free", space = "free_y", switch = "y") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.01))) +
    labs(y = NULL) +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      axis.text.x.top = element_text(hjust = 0),

      panel.grid.minor.x = element_blank(),
      panel.grid.minor.y = element_blank(),
      strip.background = element_blank(),
      strip.placement = "outside",
      # strip.text.y.left = element_text(angle=0),
      strip.text.y.left = element_blank(),

      panel.border = element_blank(),
      # panel.spacing = unit(0.3, "lines"),
    )

  ggsave(
    filename = path(
      path(output_dir_plots, glue("overall_plot_{method}-{spec}_{strategy}_{name}.png"))
    ),
    plot_temp,
    width = 20, height = 15, units = "cm"
  )

  plot_temp
}

# select unique combinations of method and spec, and plot contrasts for [plr, aj] * [rd, rr]
# at 16 weeks
metaparams |>
  select(method, spec) |>
  distinct() %>%
  {
    walk2(
      .$method,
      .$spec,
      ~ {
        plot_contrasts(
          contrasts,
          timeslice = 16 * 7,
          .x,
          .y,
          strategy,
          rd,
          rd.ll,
          rd.ul,
          "rd"
        )
        plot_contrasts(
          contrasts,
          timeslice = 16 * 7,
          .x,
          .y,
          strategy,
          rr,
          rr.ll,
          rr.ul,
          "rr"
        )
      }
    )
  }
