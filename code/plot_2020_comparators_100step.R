#!/usr/bin/env Rscript
## High-resolution, review-only 100-record cumulative curves and descriptive knees.

suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(jsonlite))

script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
root <- normalizePath(file.path(dirname(script), "../.."))
analysis <- file.path(root, "main_cardioqueue/analysis")
figures <- file.path(root, "main_cardioqueue/figures")
raw <- read.delim(file.path(analysis, "Table_exploratory_2020_comparator_100step_curves.tsv"))
manifest <- fromJSON(file.path(analysis, "exploratory_2020_comparator_100step_manifest.json"))
stopifnot(nrow(raw) == 616, length(unique(raw$budget)) == 77)

target_names <- c(later_plp="Later P/LP: high-score end",
                  later_blb="Later B/LB: low-score end")
methods <- c("CardioQueue 226", "No-AlphaGenome 210",
             "Consequence + frequency", "Oldest evaluated first", "Random ordering")
colors <- c("CardioQueue 226"="#136D95", "No-AlphaGenome 210"="#DF831F",
            "Consequence + frequency"="#7854A8", "Oldest evaluated first"="#927866",
            "Random ordering"="#717C87")

d <- raw
d$target <- factor(target_names[d$target], levels=target_names)
d$method <- factor(d$method, levels=methods[1:4])
d$recall <- 100*d$found/d$total
origin <- d[!duplicated(d[c("target", "method")]), ]
origin$budget <- 0; origin$found <- 0; origin$recall <- 0
d <- rbind(origin, d)

ref <- raw[raw$method == "CardioQueue 226", ]
ref$target <- factor(target_names[ref$target], levels=target_names)
ref$method <- factor("Random ordering", levels=methods)
ref$recall <- 100*ref$random_expected/ref$total
ref$lower <- 100*ref$random_95_low/ref$total
ref$upper <- 100*ref$random_95_high/ref$total
origin_ref <- ref[!duplicated(ref$target), ]
origin_ref$budget <- 0; origin_ref$recall <- 0
origin_ref$lower <- 0; origin_ref$upper <- 0
ref <- rbind(origin_ref, ref)

theme_set(theme_minimal(base_size=15))
base_theme <- theme(plot.title=element_text(face="bold", size=18),
                    strip.text=element_text(face="bold", size=14),
                    legend.position="bottom", legend.title=element_blank(),
                    plot.caption=element_text(hjust=0, size=10),
                    panel.grid.minor=element_blank())

full <- ggplot() +
  geom_ribbon(data=ref, aes(x=budget, ymin=lower, ymax=upper),
              fill="#AEB6BE", alpha=.22) +
  geom_step(data=ref, aes(x=budget, y=recall, color=method), linewidth=1.1) +
  geom_step(data=d, aes(x=budget, y=recall, color=method), linewidth=1.15) +
  facet_wrap(~target, nrow=1) +
  scale_color_manual(values=colors, breaks=methods) +
  scale_x_continuous(breaks=seq(0, 7500, 500), limits=c(0, 7699),
                     labels=function(x) format(x, big.mark=",", trim=TRUE)) +
  scale_y_continuous(breaks=seq(0,100,10), limits=c(0,100)) +
  labs(title="2020-2026 VUS queue: recovery at every 100 records",
       subtitle="Steps use exact cumulative counts; 7,699 eligible VUS in each separate score-direction view",
       x="Records examined from each end of the queue", y="Share of later-observed outcome recovered (%)",
       caption="Random band: exact 95% ordering range, not model uncertainty. Constructed rules are not observed clinical practice.") +
  base_theme + theme(axis.text.x=element_text(angle=45, hjust=1))
ggsave(file.path(figures, "Figure_review_2020_comparators_100step_full.png"),
       full, width=15, height=8, dpi=400, bg="white")
ggsave(file.path(figures, "Figure_review_2020_comparators_100step_full.pdf"),
       full, width=15, height=8, bg="white")

main <- d[d$method == "CardioQueue 226", ]
main$target <- factor(main$target, levels=target_names,
                      labels=c("P/LP from high end", "B/LB from low end"))
knee <- manifest$joint_piecewise_knee_budget_per_direction
both80 <- manifest$first_budget_with_at_least_80pct_of_both_outcomes_per_direction
at_knee <- main[main$budget == knee, c("target", "found", "recall")]
at_80 <- main[main$budget == both80, c("target", "found", "recall")]

joint <- ggplot(main, aes(x=budget, y=recall, color=target)) +
  geom_hline(yintercept=80, linetype="dotted", color="#8B959E", linewidth=.8) +
  geom_vline(xintercept=knee, linetype="dashed", color="#343B43", linewidth=.8) +
  geom_vline(xintercept=both80, linetype="longdash", color="#343B43", linewidth=.8) +
  geom_step(linewidth=1.5) +
  geom_point(data=main[main$budget %in% c(knee,both80), ], size=3) +
  annotate("label", x=knee+55, y=12, hjust=0, size=4.4,
           label=paste0("Shared curve knee: ", format(knee, big.mark=","), " per end"),
           fill="white") +
  annotate("label", x=both80-50, y=25, hjust=1, size=4.4,
           label=paste0("First >=80% of both: ", format(both80, big.mark=","), " per end"),
           fill="white") +
  coord_cartesian(xlim=c(0,3500), ylim=c(0,100)) +
  scale_color_manual(values=c("P/LP from high end"="#136D95",
                              "B/LB from low end"="#247B65")) +
  scale_x_continuous(breaks=seq(0,3500,250),
                     labels=function(x) format(x, big.mark=",", trim=TRUE)) +
  scale_y_continuous(breaks=seq(0,100,10)) +
  labs(title="A shared knee is not a stopping rule",
       subtitle="CardioQueue 226, 100-record steps; high and low ends are alternative queues",
       x="Records examined per score direction", y="Share of later-observed outcome recovered (%)",
       caption=paste0("At ", knee, "/end: ", at_knee$found[1], "/170 P/LP and ", at_knee$found[2],
                      "/279 B/LB. At ", both80, "/end: ", at_80$found[1], "/170 and ", at_80$found[2],
                      "/279. Piecewise knees: P/LP ", manifest$individual_piecewise_knees_per_direction$later_plp,
                      ", B/LB ", manifest$individual_piecewise_knees_per_direction$later_blb,
                      ". Descriptive, post hoc; no clinical cutoff or reviewer-time measurement.")) +
  base_theme + theme(axis.text.x=element_text(angle=45, hjust=1))
ggsave(file.path(figures, "Figure_review_2020_joint_knee_100step.png"),
       joint, width=13.5, height=7.5, dpi=400, bg="white")
ggsave(file.path(figures, "Figure_review_2020_joint_knee_100step.pdf"),
       joint, width=13.5, height=7.5, bg="white")
