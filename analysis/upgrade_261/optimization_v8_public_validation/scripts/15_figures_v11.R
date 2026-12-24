suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(scales)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
res <- file.path(base, 'results')
out <- file.path(res, 'figures_v11')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
theme_set(theme_classic(base_size=9.5))
theme_pub <- theme(plot.title=element_text(size=10, face='bold', hjust=0),
                   axis.text=element_text(colour='black', size=8.5),
                   axis.title=element_text(colour='black', size=9),
                   legend.text=element_text(size=8), legend.title=element_text(size=8.5, face='bold'),
                   strip.text=element_text(size=8.2, face='bold'), strip.background=element_blank(),
                   panel.grid.major.y=element_line(colour='grey92', linewidth=0.3),
                   plot.tag=element_text(size=12, face='bold'))
stage_levels <- c('Normal','HSIL','CSCC','ADC')

# A external-reference vs primary mean fractions
prim <- read.csv(gzfile(file.path(res, 'spatial_deconv_four_stage', 'spatial_deconv_proportions.csv.gz')))
extm <- read.csv(file.path(res, 'spatial_external_ref', 'spatial_external_ref_mean_proportions.csv'))
names(extm)[1] <- 'stage'
major <- c('Epithelial','Fibroblast','Macrophage')
pm <- prim %>% group_by(stage) %>% summarise(across(all_of(paste0('prop_', major)), mean), .groups='drop') %>%
  pivot_longer(-stage, names_to='compartment', values_to='mean') %>%
  mutate(compartment=gsub('^prop_','',compartment), reference='Same-cohort reference')
em <- extm %>% select(stage, all_of(paste0('prop_', major))) %>%
  pivot_longer(-stage, names_to='compartment', values_to='mean') %>%
  mutate(compartment=gsub('^prop_','',compartment), reference='External scRNA reference')
both <- bind_rows(pm, em) %>% mutate(stage=factor(stage, levels=stage_levels),
                                     compartment=factor(compartment, levels=major),
                                     reference=factor(reference, levels=c('Same-cohort reference','External scRNA reference')))
pA <- ggplot(both, aes(stage, mean, fill=reference)) +
  geom_col(position=position_dodge(width=0.75), width=0.68, colour='black', linewidth=0.2) +
  facet_wrap(~compartment, nrow=1, scales='free_y') +
  scale_fill_manual(values=c('Same-cohort reference'='#0072B2','External scRNA reference'='#D55E00'), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(0,0.08))) +
  labs(x=NULL, y='Mean estimated fraction', tag='A', title='Reference sensitivity of compartment fractions') +
  theme_pub + theme(legend.position='top')

# B paired niche effects primary vs external ref
nc <- read.csv(file.path(res, 'spatial_external_ref', 'spatial_niche_external_vs_primary.csv'))
nc2 <- nc %>% filter(candidate %in% c('ITGB1','ARPC1B'), neighbor_type %in% c('Fibroblast','Macrophage'),
                     stage %in% c('HSIL','CSCC')) %>%
  mutate(pair=paste(stage, neighbor_type, sep=' / '),
         pair=factor(pair, levels=c('HSIL / Fibroblast','HSIL / Macrophage','CSCC / Fibroblast','CSCC / Macrophage'))) %>%
  pivot_longer(c(diff_primary, diff_external_ref), names_to='reference', values_to='diff') %>%
  mutate(reference=recode(reference, diff_primary='Same-cohort reference', diff_external_ref='External scRNA reference'))
pB <- ggplot(nc2, aes(pair, diff, colour=reference, shape=reference)) +
  geom_hline(yintercept=0, colour='grey70', linewidth=0.3) +
  geom_line(aes(group=pair), colour='grey75', linewidth=0.5) +
  geom_point(size=2.3, position=position_dodge(width=0.25)) +
  facet_wrap(~candidate, nrow=1) +
  scale_colour_manual(values=c('Same-cohort reference'='#0072B2','External scRNA reference'='#D55E00'), name=NULL) +
  scale_shape_manual(values=c('Same-cohort reference'=16,'External scRNA reference'=17), name=NULL) +
  labs(x=NULL, y='Neighbourhood fraction difference\n(candidate-high minus low spots)', tag='B', title='External-reference spatial niche sensitivity') +
  theme_pub + theme(legend.position='top', axis.text.x=element_text(angle=20, hjust=1))

# C negative controls (primary deconvolution)
neg <- read.csv(file.path(res, 'spatial_negative_controls', 'spatial_negative_controls_summary.csv'))
neg2 <- neg %>% filter(stage %in% c('HSIL','CSCC'), target %in% c('Fibroblast','Macrophage')) %>%
  mutate(stage=factor(stage, levels=c('HSIL','CSCC')),
         target=factor(target, levels=c('Fibroblast','Macrophage')),
         candidate=factor(candidate, levels=c('ITGB1','ARPC1B')))
pC <- ggplot(neg2, aes(stage, observed_diff, colour=target)) +
  geom_hline(yintercept=0, colour='grey70', linewidth=0.3) +
  geom_errorbar(aes(ymin=control_q025, ymax=control_q975), width=0.16, linewidth=0.55,
                position=position_dodge(width=0.45)) +
  geom_point(size=2.4, position=position_dodge(width=0.45)) +
  facet_wrap(~candidate, nrow=1) +
  scale_colour_manual(values=c('Fibroblast'='#D55E00','Macrophage'='#009E73'), name=NULL) +
  labs(x=NULL, y='Observed neighbourhood difference\n(bars: expression-matched control 95% range)', tag='C',
       title='Expression-matched negative-control genes') +
  theme_pub + theme(legend.position='top')

# D empirical enrichment P heatmap for three references
neg_ext <- read.csv(file.path(res, 'spatial_negative_controls_external_ref', 'spatial_negative_controls_summary.csv'))
neg_filt <- read.csv(file.path(res, 'spatial_negative_controls_external_ref_filtered', 'spatial_negative_controls_summary.csv'))
neg_all <- bind_rows(
  neg %>% mutate(reference='Same-cohort'),
  neg_ext %>% mutate(reference='Ext. all'),
  neg_filt %>% mutate(reference='Ext. filt.')
) %>% filter(target %in% c('Fibroblast','Macrophage')) %>%
  mutate(stage=factor(stage, levels=stage_levels),
         target=factor(target, levels=c('Macrophage','Fibroblast')),
         candidate=factor(candidate, levels=c('ITGB1','ARPC1B')),
         reference=factor(reference, levels=c('Same-cohort','Ext. all','Ext. filt.')),
         neglogp=-log10(pmax(empirical_p_enrich, 1e-3)),
         lab=sprintf('%.2f', empirical_p_enrich))
pD <- ggplot(neg_all, aes(stage, target, fill=neglogp)) +
  geom_tile(colour='white', linewidth=0.7) +
  geom_text(aes(label=lab), size=2.6) +
  facet_grid(reference ~ candidate) +
  scale_fill_gradient(low='white', high='#B2182B', limits=c(0, 2.2), name='-log10 empirical P') +
  labs(x=NULL, y=NULL, tag='D', title='Enrichment P against matched control genes') +
  theme_pub + theme(panel.grid.major.y=element_blank(), axis.line=element_blank(), axis.ticks=element_blank(),
                    axis.text.x=element_text(angle=20, hjust=1), panel.spacing.y=unit(2,'pt'),
                    strip.text.y=element_text(size=7.6, angle=270))

# E marker-filtering sensitivity of niche effects
filt <- read.csv(file.path(res, 'spatial_external_ref_filtered', 'spatial_niche_filtered_vs_primary.csv'))
e <- filt %>% filter(candidate %in% c('ITGB1','ARPC1B'), neighbor_type %in% c('Fibroblast','Macrophage'),
                     stage %in% c('HSIL','CSCC')) %>%
  mutate(pair=paste(stage, neighbor_type, sep=' / '),
         pair=factor(pair, levels=c('HSIL / Fibroblast','HSIL / Macrophage','CSCC / Fibroblast','CSCC / Macrophage'))) %>%
  select(candidate, pair, diff_primary, diff_full_external_ref, diff_filtered_ref) %>%
  pivot_longer(-c(candidate, pair), names_to='reference', values_to='diff') %>%
  mutate(reference=recode(reference,
                          diff_primary='Same-cohort',
                          diff_full_external_ref='External (all markers)',
                          diff_filtered_ref='External (filtered markers)'),
         reference=factor(reference, levels=c('Same-cohort','External (all markers)','External (filtered markers)'))) %>%
  filter(!is.na(diff))
pE <- ggplot(e, aes(pair, diff, colour=reference, shape=reference, group=reference)) +
  geom_hline(yintercept=0, colour='grey70', linewidth=0.3) +
  geom_line(colour='grey80', linewidth=0.4) +
  geom_point(size=2.2, position=position_dodge(width=0.3)) +
  facet_wrap(~candidate, nrow=1) +
  scale_colour_manual(values=c('Same-cohort'='#0072B2','External (all markers)'='#D55E00','External (filtered markers)'='#009E73'), name=NULL) +
  scale_shape_manual(values=c('Same-cohort'=16,'External (all markers)'=17,'External (filtered markers)'=15), name=NULL) +
  labs(x=NULL, y='Neighbourhood fraction difference', tag='E',
       title='Marker filtering does not change the spatial niche direction') +
  theme_pub + theme(legend.position='top', axis.text.x=element_text(angle=20, hjust=1))

fig <- pA / pB / (pC + pD) / pE + plot_layout(heights=c(0.9, 1.0, 1.35, 0.85))
ggsave(file.path(out, 'FigV11_1_spatial_robustness_v11.png'), fig, width=11.4, height=12.2, dpi=300, bg='white')
ggsave(file.path(out, 'FigV11_1_spatial_robustness_v11.pdf'), fig, width=11.4, height=12.2, bg='white')
cat('saved FigV11_1\n')