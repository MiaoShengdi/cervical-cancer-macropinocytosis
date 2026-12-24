# Figure 14: depth-balanced sensitivity and reference-free marker-module validation
# in the independent CSCC Stereo-seq section (v14).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
ind <- file.path(base, 'results', 'spatial_independent_validation')
out <- file.path(base, 'results', 'figures_v14')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
theme_set(theme_classic(base_size=9.5))
theme_pub <- theme(plot.title=element_text(size=10, face='bold', hjust=0),
                   axis.text=element_text(colour='black', size=8.3),
                   axis.title=element_text(colour='black', size=9),
                   legend.text=element_text(size=7.4), legend.title=element_text(size=8, face='bold'),
                   strip.text=element_text(size=8, face='bold'), strip.background=element_blank(),
                   panel.grid.major=element_line(colour='grey93', linewidth=0.25),
                   plot.subtitle=element_text(size=7.0, colour='grey25', lineheight=1.05),
                   plot.tag=element_text(size=12, face='bold'))

feat_lab <- c(ITGB1_z='ITGB1', ARPC1B_z='ARPC1B', ACTR2_z='ACTR2', MPscore_z='MPscore')
spots <- read.csv(gzfile(file.path(ind, 'ind_spatial_spot_level.csv.gz')))
spots$SpotType2 <- factor(spots$SpotType2, levels=c('Normal','C6_like','C7_like'))

# A: depth sensitivity (unweighted, overlap-weighted, restricted 5k-15k)
ow <- read.csv(file.path(ind, 'ind_depth_overlap_weighting.csv')) %>%
  transmute(feature, method='Overlap-weighted', diff=weighted_diff, lo=ci_low, hi=ci_high)
un <- read.csv(file.path(ind, 'ind_depth_overlap_weighting.csv')) %>%
  transmute(feature, method='Unweighted', diff=unweighted_diff, lo=NA_real_, hi=NA_real_)
rs <- read.csv(file.path(ind, 'ind_depth_restricted_5k15k.csv')) %>%
  transmute(feature, method='Depth 5,000–15,000 UMI', diff=diff, lo=NA_real_, hi=NA_real_)
dep <- bind_rows(un, ow, rs) %>%
  mutate(feature_lab=factor(feat_lab[feature], levels=c('MPscore','ARPC1B','ACTR2','ITGB1')),
         method=factor(method, levels=c('Unweighted','Overlap-weighted','Depth 5,000–15,000 UMI')))
pA <- ggplot(dep, aes(diff, feature_lab, fill=method)) +
  geom_vline(xintercept=0, colour='grey45', linewidth=0.35) +
  geom_col(position=position_dodge(width=0.78), width=0.70, colour='black', linewidth=0.15) +
  geom_errorbarh(data=dep %>% filter(!is.na(lo)), aes(xmin=lo, xmax=hi),
                 position=position_dodge(width=0.78), height=0.18, linewidth=0.35) +
  scale_fill_manual(values=c('Unweighted'='grey72','Overlap-weighted'='#0072B2','Depth 5,000–15,000 UMI'='#E69F00'), name=NULL) +
  labs(x='Malignant − Normal (z-score difference)', y=NULL, tag='A',
       title='Depth-balanced sensitivity in the independent section',
       subtitle='Overlap weights balance log nCount and log nFeature (absolute SMD < 0.01); bars: difference, lines: 95% bootstrap CI') +
  theme_pub + theme(legend.position='top')

# B: marker-module correlations across all spots
cor <- read.csv(file.path(ind, 'ind_marker_module_correlations.csv')) %>%
  filter(scope=='all_spots', feature %in% c('ITGB1','ARPC1B','ACTR2','MPscore')) %>%
  group_by(scope) %>% mutate(bh_q=p.adjust(p, method='BH')) %>% ungroup() %>%
  mutate(feature=factor(feature, levels=c('ITGB1','ARPC1B','ACTR2','MPscore')),
         module=factor(module, levels=c('Macrophage','DC','CAF','Epithelial','T cell','Endothelial')),
         star=case_when(bh_q < 0.001 ~ '***', bh_q < 0.01 ~ '**', bh_q < 0.05 ~ '*', TRUE ~ ''),
         lab=paste0(sprintf('%.2f', spearman_rho), star))
limB <- max(abs(cor$spearman_rho))
pB <- ggplot(cor, aes(module, feature, fill=spearman_rho)) +
  geom_tile(colour='white', linewidth=0.7) +
  geom_text(aes(label=lab), size=2.5) +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0, limits=c(-limB, limB), name='rho') +
  labs(x=NULL, y=NULL, tag='B', title='Candidate–marker-module correlation (all spots)',
       subtitle='Spearman rho; stars: BH q across 24 tests') +
  theme_pub + theme(axis.text.x=element_text(angle=24, hjust=1)) +
  guides(fill=guide_colourbar(barheight=unit(1.5,'cm'), barwidth=unit(0.28,'cm')))

# C: marker-module k = 6 neighbourhood difference heatmap
niche <- read.csv(file.path(ind, 'ind_marker_module_niche.csv')) %>%
  filter(candidate %in% c('ITGB1','ARPC1B','ACTR2','MPscore')) %>%
  mutate(candidate=factor(candidate, levels=c('ITGB1','ARPC1B','ACTR2','MPscore')),
         module=factor(module, levels=c('Macrophage','DC','CAF','Epithelial','T cell','Endothelial')),
         star=case_when(bh_q_all < 0.001 ~ '***', bh_q_all < 0.01 ~ '**', bh_q_all < 0.05 ~ '*', TRUE ~ ''),
         lab=paste0(sprintf('%+.3f', diff), star))
limC <- max(abs(niche$diff))
pC <- ggplot(niche, aes(module, candidate, fill=diff)) +
  geom_tile(colour='white', linewidth=0.7) +
  geom_text(aes(label=lab), size=2.45) +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0, limits=c(-limC, limC), name='Diff') +
  labs(x=NULL, y=NULL, tag='C', title='Reference-free marker-module neighbourhood',
       subtitle='k = 6 neighbour module-score difference, high vs low; 1,000 permutations; stars: BH q') +
  theme_pub + theme(axis.text.x=element_text(angle=24, hjust=1)) +
  guides(fill=guide_colourbar(barheight=unit(1.5,'cm'), barwidth=unit(0.28,'cm')))

# D: matched-control forest for 4 modules x 3 candidates
mc <- read.csv(file.path(ind, 'ind_marker_module_matched_controls.csv')) %>%
  mutate(candidate=factor(candidate, levels=c('ITGB1','ARPC1B','ACTR2')),
         module=factor(module, levels=c('Macrophage','DC','CAF','Epithelial')),
         pair=paste0(candidate, '–', module),
         pair=factor(pair, levels=rev(paste0(rep(c('ITGB1','ARPC1B','ACTR2'), each=4), '–', rep(c('Macrophage','DC','CAF','Epithelial'), 3)))))
pD <- ggplot(mc, aes(y=pair)) +
  geom_vline(xintercept=0, colour='grey45', linewidth=0.35) +
  geom_errorbarh(aes(xmin=control_q025, xmax=control_q975), height=0.22, linewidth=0.4, colour='grey35') +
  geom_point(aes(x=control_mean), size=1.7, colour='grey25') +
  geom_point(aes(x=observed_diff, colour=empirical_p_two_sided < 0.05), size=2.2) +
  scale_colour_manual(values=c(`TRUE`='#D55E00', `FALSE`='grey65'), name='Nominal\n(two-sided P < 0.05)') +
  labs(x='Neighbour module-score difference (observed vs 50 matched-control genes)', y=NULL, tag='D',
       title='Matched-control specificity of marker-module neighbourhoods',
       subtitle='Red: observed candidate; black: control mean; grey bar: 95% control range; no test survived BH (all q ≥ 0.235)') +
  theme_pub + theme(legend.position='right', legend.title=element_text(size=7.2), legend.text=element_text(size=7))

# E: module scores by author malignant state (Macrophage, DC, Epithelial)
mod_long <- spots %>%
  select(SpotType2, module_Macrophage, module_DC, module_Epithelial) %>%
  pivot_longer(cols=starts_with('module_'), names_to='module', values_to='score') %>%
  mutate(module=recode(module, module_Macrophage='Macrophage', module_DC='DC', module_Epithelial='Epithelial'),
         module=factor(module, levels=c('Macrophage','DC','Epithelial')))
mod_sum <- mod_long %>% group_by(module, SpotType2) %>%
  summarise(mean=mean(score), sem=sd(score)/sqrt(n()), .groups='drop')
pE <- ggplot(mod_sum, aes(module, mean, fill=SpotType2)) +
  geom_hline(yintercept=0, colour='grey70', linewidth=0.3) +
  geom_col(position=position_dodge(width=0.78), width=0.70, colour='black', linewidth=0.15) +
  geom_errorbar(aes(ymin=mean-sem, ymax=mean+sem), position=position_dodge(width=0.78), width=0.18, linewidth=0.35) +
  scale_fill_manual(values=c(Normal='grey70', C6_like='#D55E00', C7_like='#0072B2'), name=NULL) +
  labs(x=NULL, y='Marker-module score (mean ± SEM)', tag='E',
       title='Lineage marker modules by author state',
       subtitle='C6_like: epithelial-high/myeloid-low; C7_like: more myeloid; descriptive only') +
  theme_pub + theme(legend.position='top')

# F: ARPC1B vs macrophage module scatter
rhoF <- cor %>% filter(feature=='ARPC1B', module=='Macrophage') %>% pull(spearman_rho)
pF <- ggplot(spots, aes(ARPC1B_z, module_Macrophage, colour=SpotType2)) +
  geom_point(size=0.22, alpha=0.28, stroke=0) +
  geom_smooth(aes(group=1), method='lm', se=FALSE, colour='black', linewidth=0.45) +
  scale_colour_manual(values=c(Normal='grey72', C6_like='#D55E00', C7_like='#0072B2'), name=NULL) +
  labs(x='ARPC1B z-score', y='Macrophage marker-module score', tag='F',
       title='ARPC1B tracks the macrophage module',
       subtitle=sprintf('Spearman rho = %.3f (P = 3.7e-66); n = 7,535 spots; line: linear fit', rhoF)) +
  theme_pub + theme(legend.position='top') +
  guides(colour=guide_legend(override.aes=list(size=1.8, alpha=1)))

design <- "
AAABBB
CCCDDD
EEFFGG
"
# E and F are combined into a 2-column bottom row by giving each half width; simpler 3-row layout:
fig <- pA + pB + pC + pD + pE + pF + plot_layout(ncol=2, heights=c(1, 1, 1))
ggsave(file.path(out, 'FigV14_1_depth_marker_module_robustness.png'), fig, width=13.4, height=11.6, dpi=320)
ggsave(file.path(out, 'FigV14_1_depth_marker_module_robustness.pdf'), fig, width=13.4, height=11.6)
cat('saved Figure 14 to', out, '\n')
