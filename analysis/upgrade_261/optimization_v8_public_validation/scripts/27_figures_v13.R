# Figure 13: independent CSCC Stereo-seq section - author malignant states, CAF_MMP11
# neighbourhood, and external scRNA-reference sensitivity (v13).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
ind <- file.path(base, 'results', 'spatial_independent_validation')
out <- file.path(base, 'results', 'figures_v13')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
theme_set(theme_classic(base_size=9.5))
theme_pub <- theme(plot.title=element_text(size=10, face='bold', hjust=0),
                   axis.text=element_text(colour='black', size=8.5),
                   axis.title=element_text(colour='black', size=9),
                   legend.text=element_text(size=7.5), legend.title=element_text(size=8, face='bold'),
                   strip.text=element_text(size=8, face='bold'), strip.background=element_blank(),
                   panel.grid.major=element_line(colour='grey93', linewidth=0.25),
                   plot.subtitle=element_text(size=7.2, colour='grey25', lineheight=1.05),
                   plot.tag=element_text(size=12, face='bold'))

spots <- read.csv(gzfile(file.path(ind, 'ind_spatial_spot_level.csv.gz')))
spots$SpotType2 <- factor(spots$SpotType2, levels=c('Normal','C6_like','C7_like'))
common_map <- theme_void(base_size=9) +
  theme(legend.position='bottom', legend.key.width=unit(0.35,'cm'), legend.key.height=unit(0.16,'cm'),
        legend.title=element_blank(), legend.text=element_text(size=7),
        plot.title=element_text(size=9, face='bold', hjust=0), plot.margin=margin(2,3,2,3))

pA <- ggplot(spots, aes(x, y, colour=SpotType2)) +
  geom_point(size=0.28, stroke=0) +
  scale_colour_manual(values=c(Normal='grey78', C6_like='#D55E00', C7_like='#0072B2'), drop=FALSE) +
  coord_fixed() + labs(title='Author malignant state (SpotType2)', tag='A') + common_map

pB <- ggplot(spots, aes(x, y, colour=CAF_MMP11_neighborhood)) +
  geom_point(size=0.34, stroke=0) +
  scale_colour_gradient2(low='#2166AC', mid='grey88', high='#B2182B', midpoint=0.15,
                         limits=c(0,0.5), oob=scales::squish, na.value='grey90',
                         breaks=c(0,0.25,0.5), labels=c('0','0.25','0.50')) +
  coord_fixed() + labs(title='CAF_MMP11 neighbourhood score', tag='B') + common_map +
  guides(colour=guide_colourbar(title='score', nbin=40, barwidth=unit(1.0,'cm'), barheight=unit(0.14,'cm'))) +
  theme(legend.position='bottom', legend.title=element_text(size=6.8), legend.text=element_text(size=6.5))

# C: group means +/- SEM by author state
summ <- read.csv(file.path(ind, 'ind_author_state_summary.csv'))
mw <- read.csv(file.path(ind, 'ind_author_state_mw.csv'))
feat_lab <- c(ITGB1_z='ITGB1', ARPC1B_z='ARPC1B', ACTR2_z='ACTR2', MPscore_z='MPscore')
summ <- summ %>% filter(feature %in% names(feat_lab), group %in% c('Normal','C6_like','C7_like')) %>%
  mutate(feature_lab=factor(feat_lab[feature], levels=c('ITGB1','ARPC1B','ACTR2','MPscore')),
         group=factor(group, levels=c('Normal','C6_like','C7_like')))
star_df <- mw %>% filter(group1=='C6_like', group2=='C7_like', feature %in% names(feat_lab)) %>%
  mutate(feature_lab=factor(feat_lab[feature], levels=c('ITGB1','ARPC1B','ACTR2','MPscore')),
         star=case_when(p < 0.001 ~ '***', p < 0.01 ~ '**', p < 0.05 ~ '*', TRUE ~ ''),
         y=0.68)
pC <- ggplot(summ, aes(feature_lab, mean, fill=group)) +
  geom_hline(yintercept=0, colour='grey70', linewidth=0.3) +
  geom_col(position=position_dodge(width=0.75), width=0.66, colour='black', linewidth=0.15) +
  geom_errorbar(aes(ymin=mean-sem, ymax=mean+sem), position=position_dodge(width=0.75), width=0.18, linewidth=0.35) +
  geom_text(data=star_df, aes(x=feature_lab, y=y, label=star), inherit.aes=FALSE, size=3.2, vjust=0) +
  scale_fill_manual(values=c(Normal='grey70', C6_like='#D55E00', C7_like='#0072B2'), name=NULL) +
  labs(x=NULL, y='Mean z-score (± SEM)', tag='C', title='Candidate expression by author state',
       subtitle='C6_like (n=2,174) vs C7_like (n=2,740); stars: BH q') +
  theme_pub + theme(legend.position='top')

# D: CAF_MMP11 neighbourhood correlations in tumour spots
cor <- read.csv(file.path(ind, 'ind_caf_neighborhood_correlations.csv'))
cd <- cor %>% filter(scope=='tumor_only', feature %in% names(feat_lab)) %>%
  mutate(feature_lab=factor(feat_lab[feature], levels=c('ITGB1','ARPC1B','ACTR2','MPscore')),
         star=case_when(bh_q < 0.001 ~ '***', bh_q < 0.01 ~ '**', bh_q < 0.05 ~ '*', TRUE ~ ''),
         lab=paste0(sprintf('%.3f', spearman_rho), star))
pD <- ggplot(cd, aes(feature_lab, spearman_rho)) +
  geom_hline(yintercept=0, colour='grey70', linewidth=0.3) +
  geom_col(fill='#7570B3', width=0.62, colour='black', linewidth=0.2) +
  geom_text(aes(label=lab), vjust=-0.35, size=2.8) +
  scale_y_continuous(limits=c(0, 0.22), expand=expansion(mult=c(0,0.02))) +
  labs(x=NULL, y='Spearman rho (tumour spots)', tag='D',
       title='Correlation with CAF_MMP11 neighbourhood',
       subtitle='n=1,969 tumour spots with author score; stars: BH q') +
  theme_pub + theme(axis.text.x=element_text(angle=18, hjust=1))

# E: external-reference deconvolution QC vs primary
qcp <- read.csv(file.path(ind, 'ind_deconv_vs_spotmap_qc.csv')) %>%
  mutate(source='Same-cohort reference')
qce <- read.csv(file.path(ind, 'ind_external_ref_spotmap_qc.csv')) %>%
  mutate(source='External scRNA reference')
qc <- bind_rows(qcp, qce) %>%
  filter(compartment %in% c('Epithelial','Fibroblast','Macrophage','Endothelial','B/Plasma')) %>%
  mutate(compartment=factor(compartment, levels=c('Epithelial','Fibroblast','Macrophage','Endothelial','B/Plasma')))
pE <- ggplot(qc, aes(compartment, spearman_rho, fill=source)) +
  geom_col(position=position_dodge(width=0.72), width=0.66, colour='black', linewidth=0.18) +
  scale_fill_manual(values=c('Same-cohort reference'='#0072B2','External scRNA reference'='#E69F00'), name=NULL) +
  labs(x=NULL, y='Spearman rho vs SpotMap', tag='E',
       title='Deconvolution QC across references',
       subtitle='External reference: 660 filtered markers; no NNLS retraining') +
  theme_pub + theme(legend.position='top', axis.text.x=element_text(angle=22, hjust=1))

# F: external-reference niche heatmap
niche <- read.csv(file.path(ind, 'ind_external_ref_niche_neighborhood.csv')) %>%
  filter(candidate %in% c('ITGB1','ARPC1B','ACTR2','MPscore'),
         neighbor_type %in% c('Fibroblast','Macrophage','Epithelial')) %>%
  mutate(candidate=factor(candidate, levels=c('ITGB1','ARPC1B','ACTR2','MPscore')),
         neighbor_type=factor(neighbor_type, levels=c('Fibroblast','Macrophage','Epithelial')),
         star=case_when(bh_q_all < 0.001 ~ '***', bh_q_all < 0.01 ~ '**', bh_q_all < 0.05 ~ '*', TRUE ~ ''),
         lab=paste0(sprintf('%+.3f', diff), star))
lim <- max(abs(niche$diff))
pF <- ggplot(niche, aes(neighbor_type, candidate, fill=diff)) +
  geom_tile(colour='white', linewidth=0.8) +
  geom_text(aes(label=lab), size=2.45, colour='black') +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0,
                       limits=c(-lim, lim), name='Diff') +
  labs(x=NULL, y=NULL, tag='F', title='External-reference niche difference',
       subtitle='ARPC1B–Macrophage matched-control P=0.020, q=0.176') +
  theme_pub + theme(axis.text.x=element_text(angle=20, hjust=1),
                    plot.subtitle=element_text(size=7.0, colour='grey25')) +
  guides(fill=guide_colourbar(barheight=unit(1.6,'cm'), barwidth=unit(0.30,'cm')))

design <- "
AAABBBCCC
DDDEEEFFF
"
fig <- pA + pB + pC + pD + pE + pF + plot_layout(design=design, heights=c(1.05, 1))
ggsave(file.path(out, 'FigV13_1_independent_author_states_external_ref.png'), fig, width=13.0, height=8.6, dpi=320)
ggsave(file.path(out, 'FigV13_1_independent_author_states_external_ref.pdf'), fig, width=13.0, height=8.6)
cat('saved Figure 13 to', out, '\n')