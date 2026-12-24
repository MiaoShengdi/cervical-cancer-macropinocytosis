# Figure 17 (v17): C6/C7 state signatures in GSE208654 four-stage Visium spatial data.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
res <- file.path(base, 'results', 'spatial_state_validation')
figdir <- file.path(base, 'results', 'figures_v17'); dir.create(figdir, recursive=TRUE, showWarnings=FALSE)
theme_set(theme_classic(base_size=9.5))
theme_pub <- theme(plot.title=element_text(size=10, face='bold', hjust=0),
                   plot.subtitle=element_text(size=7.0, colour='grey25', lineheight=1.05),
                   axis.text=element_text(colour='black', size=8.2), axis.title=element_text(size=9),
                   legend.text=element_text(size=7.4), legend.title=element_text(size=8, face='bold'),
                   panel.grid.major=element_line(colour='grey93', linewidth=0.25),
                   plot.tag=element_text(size=12, face='bold'))

stage_levels <- c('Normal','HSIL','CSCC','ADC')
stage_cols <- c(Normal='#8C8C8C', HSIL='#4DAF4A', CSCC='#D73027', ADC='#377EB8')
stage_labs <- c('Normal\nn=1,054','HSIL\nn=579','CSCC\nn=1,757','ADC\nn=1,593')
names(stage_labs) <- stage_levels

d <- read.csv(gzfile(file.path(res, 'spatial_state_scores_v17.csv.gz')))
summ <- read.csv(file.path(res, 'spatial_state_stage_summary.csv'))
corr <- read.csv(file.path(res, 'spatial_state_candidate_correlations.csv'))
part <- read.csv(file.path(res, 'spatial_state_partial_correlations.csv'))

# ---------- A: stage distributions ----------
long <- d %>% select(stage, C6_score, C7_score, C7mC6_score) %>%
  pivot_longer(cols=c(C6_score, C7_score, C7mC6_score), names_to='score', values_to='value') %>%
  mutate(stage=factor(stage, levels=stage_levels),
         score=factor(score, levels=c('C6_score','C7_score','C7mC6_score'),
                      labels=c('C6_like','C7_like','C7 - C6')))
pA <- ggplot(long, aes(stage, value, fill=stage)) +
  geom_violin(scale='width', linewidth=0.22, alpha=0.72, trim=TRUE, colour='grey30') +
  geom_boxplot(width=0.15, outlier.shape=NA, linewidth=0.22, fill='white', alpha=0.86) +
  geom_hline(yintercept=0, linetype='dashed', colour='grey55', linewidth=0.3) +
  facet_wrap(~score, nrow=1, scales='free_y') +
  scale_fill_manual(values=stage_cols, guide='none') +
  scale_x_discrete(labels=stage_labs) +
  labs(x=NULL, y='Signature score (global z)', tag='A',
       title='State-signature distribution across four stages',
       subtitle='GSE208654: one Visium section per stage; spot-level descriptive, total-UMI normalized') +
  theme_pub + theme(axis.text.x=element_text(size=7.1), strip.text=element_text(size=8.3, face='bold'),
                    strip.background=element_blank(), plot.subtitle=element_text(size=6.6))

# ---------- B: unadjusted candidate correlations heatmap ----------
h <- corr %>% filter(score %in% c('C6_score','C7_score','C7mC6_score')) %>%
  mutate(stage=factor(stage, levels=stage_levels),
         score=factor(score, levels=c('C6_score','C7_score','C7mC6_score'), labels=c('C6_like','C7_like','C7 - C6')),
         target=factor(target, levels=c('ARPC1B','ITGB1','ACTR2')),
         star=case_when(q < 0.001 ~ '***', q < 0.01 ~ '**', q < 0.05 ~ '*', TRUE ~ ''),
         lab=paste0(sprintf('%.2f', spearman_rho), star))
pB <- ggplot(h, aes(target, stage, fill=spearman_rho)) +
  geom_tile(colour='white', linewidth=0.7) +
  geom_text(aes(label=lab), size=2.65) +
  facet_wrap(~score, nrow=1) +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0, limits=c(-0.6,0.6), name='rho') +
  labs(x=NULL, y=NULL, tag='B',
       title='Spot-level co-localisation with candidate genes',
       subtitle='Spearman rho; stars: BH q across 27 tests; one section per stage; correlated with sequencing depth and TME composition') +
  theme_pub + theme(strip.text=element_text(size=8.3, face='bold'), strip.background=element_blank(),
                    panel.grid.major=element_blank(), plot.subtitle=element_text(size=6.5)) +
  guides(fill=guide_colourbar(barheight=unit(1.15,'cm'), barwidth=unit(0.24,'cm')))

# ---------- C: attenuation after macrophage + depth adjustment ----------
pc <- part %>% filter(score %in% c('C7_score','C6_score'),
                      ((score=='C7_score' & target=='ARPC1B') | (score=='C6_score' & target=='ITGB1')),
                      adjustment %in% c('unadjusted','adj_macrophage_marker_logUMI')) %>%
  mutate(stage=factor(stage, levels=stage_levels),
         pair=ifelse(score=='C7_score','C7_like vs ARPC1B','C6_like vs ITGB1'),
         pair=factor(pair, levels=c('C7_like vs ARPC1B','C6_like vs ITGB1')),
         adj=factor(adjustment, levels=c('unadjusted','adj_macrophage_marker_logUMI'),
                    labels=c('Unadjusted','Adjusted (macrophage + depth)')))
pC <- ggplot(pc, aes(stage, rho, colour=adj, group=adj)) +
  geom_hline(yintercept=0, colour='grey45', linewidth=0.3) +
  geom_line(position=position_dodge(width=0.38), linewidth=0.45) +
  geom_point(position=position_dodge(width=0.38), size=1.8) +
  geom_text(aes(label=sprintf('%.2f', rho)), position=position_dodge(width=0.38),
            vjust=ifelse(pc$rho>=0,-0.75,1.65), size=2.15, show.legend=FALSE) +
  facet_wrap(~pair, nrow=1) +
  scale_colour_manual(values=c('Unadjusted'='#D55E00','Adjusted (macrophage + depth)'='#0072B2'), name=NULL) +
  scale_x_discrete(labels=c('Normal','HSIL','CSCC','ADC')) +
  coord_cartesian(ylim=c(-0.18,0.68)) +
  labs(x=NULL, y='Spearman / partial rho', tag='C',
       title='Macrophage and depth adjustment attenuates spatial coupling',
       subtitle='Rank partial correlation; primary adjustment: macrophage marker score + log UMI; spot-level descriptive') +
  theme_pub + theme(legend.position='top', legend.text=element_text(size=7.0),
                    strip.text=element_text(size=8.3, face='bold'), strip.background=element_blank(),
                    plot.subtitle=element_text(size=6.5))

# ---------- D: spatial maps (within-section percentile) ----------
maps <- d %>% select(stage, array_row, array_col, C6_score, C7_score) %>%
  pivot_longer(cols=c(C6_score, C7_score), names_to='score', values_to='value') %>%
  mutate(stage=factor(stage, levels=stage_levels, labels=stage_labs[stage_levels]),
         score=factor(score, levels=c('C7_score','C6_score'), labels=c('C7_like','C6_like'))) %>%
  group_by(stage, score) %>% mutate(pct=percent_rank(value)) %>% ungroup() %>% arrange(pct)
pD <- ggplot(maps, aes(array_col, -array_row, colour=pct)) +
  geom_point(size=0.80, stroke=0, alpha=0.95) +
  facet_grid(score ~ stage) +
  scale_colour_gradientn(colours=c('#E8EEF5','#9ECAE1','#4292C6','#08519C','#08306B'), limits=c(0,1),
                         name='Within-section\npercentile') +
  coord_fixed(ratio=1, expand=FALSE) +
  labs(x=NULL, y=NULL, tag='D',
       title='Spatial distribution of C7_like and C6_like signatures in GSE208654',
       subtitle='Visium spots coloured by within-section percentile of the signature score; one section per stage') +
  theme_void(base_size=8.5) +
  theme(plot.title=element_text(size=10, face='bold', hjust=0),
        plot.subtitle=element_text(size=6.8, colour='grey25'),
        strip.text=element_text(size=7.8, face='bold'), strip.background=element_blank(),
        plot.tag=element_text(size=12, face='bold'),
        legend.position='bottom', legend.title=element_text(size=7.5, face='bold'),
        legend.text=element_text(size=6.8), legend.key.height=unit(0.3,'cm'), legend.key.width=unit(0.75,'cm'),
        panel.spacing=unit(0.08,'cm'))

fig <- (pA | pC) / pB / pD + plot_layout(heights=c(1.0, 0.82, 1.5))
ggsave(file.path(figdir, 'FigV17_1_spatial_state_signature.png'), fig, width=13.6, height=14.2, dpi=320, bg='white')
ggsave(file.path(figdir, 'FigV17_1_spatial_state_signature.pdf'), fig, width=13.6, height=14.2, bg='white')
cat('saved Figure 17 to', figdir, '\n')