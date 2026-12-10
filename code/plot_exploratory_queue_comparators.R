#!/usr/bin/env Rscript
## Review-only figures for measured 2020->2026 queue comparisons.
## The age and annotation rules are constructed baselines, not usual care.

suppressPackageStartupMessages(library(ggplot2))

root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))), "../.."))
analysis <- file.path(root, "main_cardioqueue/analysis")
figures <- file.path(root, "main_cardioqueue/figures")
main <- read.delim(file.path(root, "main_cardioqueue/tables/Table_S14_2020_bidirectional_queue.tsv"), check.names=FALSE)
age <- read.delim(file.path(analysis, "Table_exploratory_2020_periodic_review_baseline.tsv"), check.names=FALSE)
simple <- read.delim(file.path(analysis, "Table_exploratory_2020_consequence_frequency_baseline.tsv"), check.names=FALSE)

budgets <- c(100, 500, 1000, 2500, 5000)
outcomes <- c("Later P/LP · high-score end", "Later B/LB · low-score end")
methods <- c("CardioQueue 226", "No-AlphaGenome 210", "Consequence + frequency", "Oldest evaluated first", "Random ordering")

rows <- list()
for (outcome in outcomes) {
  plp <- grepl("P/LP", outcome, fixed=TRUE)
  target <- if (plp) "later_plp" else "later_blb"
  direction <- if (plp) "high_score" else "low_score"
  target_n <- if (plp) 170 else 279
  source <- main[main$direction == direction & main$outcome == target & main$rank_budget %in% budgets, ]
  for (model in c("CardioQueue 226", "No-AlphaGenome 210")) {
    source_model <- source[source$model == if (model == "CardioQueue 226") "CardioQueue 226" else "No AlphaGenome 210", ]
    if (nrow(source_model) == 0 && model == "No-AlphaGenome 210") {
      source_model <- source[grepl("210", source$model), ]
    }
    stopifnot(nrow(source_model) == length(budgets))
    rows[[length(rows)+1]] <- data.frame(outcome=outcome, method=model,
      budget=source_model$rank_budget, count=source_model$found,
      low=NA_real_, high=NA_real_, total=target_n)
  }
  simpler <- simple[simple$missing_policy == "missing_as_rare" &
                      simple$direction == if (plp) "high" else "low", ]
  stopifnot(nrow(simpler) == length(budgets))
  rows[[length(rows)+1]] <- data.frame(outcome=outcome, method="Consequence + frequency",
    budget=simpler$rank_budget, count=if (plp) simpler$later_plp else simpler$later_blb,
    low=NA_real_, high=NA_real_, total=target_n)
  rows[[length(rows)+1]] <- data.frame(outcome=outcome, method="Oldest evaluated first",
    budget=age$rank_budget, count=if (plp) age$later_plp else age$later_blb,
    low=NA_real_, high=NA_real_, total=target_n)
  rows[[length(rows)+1]] <- data.frame(outcome=outcome, method="Random ordering",
    budget=source[source$model == "CardioQueue 226", ]$rank_budget,
    count=source[source$model == "CardioQueue 226", ]$random_expected,
    low=source[source$model == "CardioQueue 226", ]$random_95_low,
    high=source[source$model == "CardioQueue 226", ]$random_95_high,
    total=target_n)
}
d <- do.call(rbind, rows)
d$outcome <- factor(d$outcome, levels=outcomes)
d$method <- factor(d$method, levels=methods)
d$queue_pct <- 100*d$budget/7699
d$recovery_pct <- 100*d$count/d$total
d$low_pct <- 100*d$low/d$total
d$high_pct <- 100*d$high/d$total

colors <- c("CardioQueue 226"="#176C91", "No-AlphaGenome 210"="#E58A28",
            "Consequence + frequency"="#7854A8", "Oldest evaluated first"="#8C7566",
            "Random ordering"="#777F89")
theme_set(theme_minimal(base_size=13))

first <- d[d$budget == 500, ]
first$method <- factor(first$method, levels=rev(methods))
p1 <- ggplot(first, aes(x=method, y=count, fill=method)) +
  geom_col(width=.68) +
  geom_errorbar(data=first[first$method == "Random ordering", ],
                mapping=aes(x=method, ymin=low, ymax=high),
                width=.17, linewidth=.7, inherit.aes=FALSE) +
  geom_text(aes(y=ifelse(method == "Random ordering", high+1, count),
                label=ifelse(method == "Random ordering", sprintf("%.1f", count), count)),
            hjust=-.16, size=4.2) +
  coord_flip(clip="off") +
  facet_wrap(~outcome, scales="free_x", nrow=1) +
  scale_fill_manual(values=colors, guide="none") +
  scale_y_continuous(expand=expansion(mult=c(0,.15))) +
  labs(title="2020→2026 VUS queue: outcomes in the first 500 records",
       subtitle="Same 7,699 eligible VUS; high and low ends are separate 500-record queues",
       x=NULL, y="Later-observed outcome count",
       caption="Random ordering: expectation with 95% simulation range. Constructed rules are not usual care; all results are retrospective.") +
  theme(panel.grid.major.y=element_blank(), plot.title=element_text(face="bold"),
        plot.caption=element_text(hjust=0, size=10), strip.text=element_text(face="bold"))
ggsave(file.path(figures, "Figure_review_2020_comparators_first500.png"), p1, width=12.5, height=5.5, dpi=240, bg="white")
ggsave(file.path(figures, "Figure_review_2020_comparators_first500.pdf"), p1, width=12.5, height=5.5, bg="white")

random <- d[d$method == "Random ordering", ]
p2 <- ggplot(d, aes(x=queue_pct, y=recovery_pct, color=method, group=method)) +
  geom_ribbon(data=random, aes(x=queue_pct, ymin=low_pct, ymax=high_pct), inherit.aes=FALSE,
              fill="#A9AFB7", alpha=.2) +
  geom_line(linewidth=1) + geom_point(size=2.3) +
  facet_wrap(~outcome, nrow=1) +
  scale_color_manual(values=colors, breaks=methods, name=NULL) +
  scale_x_continuous(breaks=c(1.3,6.5,13,32.5,64.9), labels=c("1.3\n100","6.5\n500","13.0\n1,000","32.5\n2,500","64.9\n5,000")) +
  scale_y_continuous(limits=c(0,100), breaks=seq(0,100,20)) +
  labs(title="Recovery across review budgets",
       subtitle="X-axis: queue share (%) and record count; Y-axis: share of all observed later outcomes",
       x="Queue examined: percent and records", y="Later-observed outcome recovered (%)",
       caption="Random band varies record order only. Rules use available archive/later annotations; neither represents observed clinical practice.") +
  theme(plot.title=element_text(face="bold"), strip.text=element_text(face="bold"),
        legend.position="bottom", plot.caption=element_text(hjust=0, size=10))
ggsave(file.path(figures, "Figure_review_2020_comparators_budget_curves.png"), p2, width=13, height=6.8, dpi=240, bg="white")
ggsave(file.path(figures, "Figure_review_2020_comparators_budget_curves.pdf"), p2, width=13, height=6.8, bg="white")
