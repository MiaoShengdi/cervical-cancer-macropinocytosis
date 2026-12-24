# Figure 12: independent CSCC Stereo-seq validation (Fan et al. data, Science Data Bank DOI 10.57760/sciencedb.11624)
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(scales)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
res <- file.path(base, 'results')
ind <- file.path(res, 'spatial_independent_validation')
out <- file.path(res, 'figures_v12')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
theme_set(theme_classic(base_size=9.5))
theme_pub <- theme(plot.title=element_text(size=10, face='bold', hjust=0),
                   axis.text=element_text(colour='black', size=8.5),
                   axis.title=element_text(colour='black', size=9),
                   legend.text=element_text(size=7.5), legend.title=element_text(size=8, face='bold'),
                   strip.text=element_text(size=8.2, face='bold'), strip.background=element_blank(),
                   panel.grid.major=element_line(colour='grey93', linewidth=0.25),
                   plot.tag=element_text(size=12, face='bold'))

spots <- read.csv(gzfile(file.path(ind, 'ind_spatial_spot_level.csv.gz')))
spots$ITGB1_status <- factor(ifelse(spots$ITGB1_z > -0.1, 'Detected', 'Undetected'),
                             levels=c('Undetected','Detected'))
# use exact detection indicator reconstructed from threshold: mean_log 0.168 and 23.1% detection; z > threshold negative
# safer: ITGB1 nonzero is encoded by z value above the zero-expression value; derive min positive z from gap:
negv <- sort(unique(spots$ITGB1_z)); gaps <- diff(negv); cut <- negv[which.max(gaps) + 1]
spots$ITGB1_status <- factor(ifelse(spots$ITGB1_z >= cut, 'Detected', 'Undetected'), levels=c('Undetected','Detected'))

common_map <- theme_void(base_size=9) +
  theme(legend.position='bottom', legend.key.width=unit(0.35,'cm'), legend.key.height=unit(0.16,'cm'),
        legend.title=element_blank(), legend.text=element_text(size=7),
        plot.title=element_text(size=9, face='bold', hjust=0),
        plot.margin=margin(2,3,2,3))

pA1 <- ggplot(spots, aes(x, y, colour=ITGB1_status)) +
  geom_point(size=0.28, stroke=0) +
  scale_colour_manual(values=c(Undetected='grey88', Detected='#D55E00'), drop=FALSE) +
  coord_fixed() + labs(title='ITGB1 (detected, 23.1%)', tag='A') + common_map
pA2 <- ggplot(spots, aes(x, y, colour=ARPC1B_z)) +
  geom_point(size=0.28, stroke=0) +
  scale_colour_gradient2(low='#2166AC', mid='grey90', high='#B2182B', midpoint=0,
                         limits=c(-2,2.5), oob=scales::squish) +
  coord_fixed() + labs(title='ARPC1B (z-score)') + common_map +
  guides(colour=guide_colourbar(title='z', nbin=40))
pA3 <- ggplot(spots, aes(x, y, colour=MPscore_z)) +
  geom_point(size=0.28, stroke=0) +
  scale_colour_gradient2(low='#2166AC', mid='grey90', high='#B2182B', midpoint=0,
                         limits=c(-2,2.5), oob=scales::squish) +
  coord_fixed() + labs(title='Macropinocytosis score (z)') + common_map +
  guides(colour=guide_colourbar(title='z', nbin=40))
pA <- (pA1 | pA2 | pA3) + plot_layout(nrow=1)

# B: mean NNLS proportions and SpotMap QC
mp <- read.csv(file.path(ind, 'ind_mean_proportions.csv'), check.names=FALSE)
names(mp) <- c('compartment','mean_prop')
mp$compartment <- gsub('^prop_', '', mp$compartment)
mp <- mp %>% arrange(mean_prop) %>% mutate(compartment=factor(compartment, levels=compartment))
qc <- read.csv(file.path(ind, 'ind_deconv_vs_spotmap_qc.csv'))
qc_q <- qc %>% filter(compartment %in% c('Epithelial','Fibroblast','Macrophage','Endothelial','B/Plasma'))
get_rho <- function(cp) sprintf('%.2f', qc_q$spearman_rho[qc_q$compartment == cp])
subtxt <- paste0('SpotMap QC rho: Epithelial ', get_rho('Epithelial'), '; Fibroblast ', get_rho('Fibroblast'), ';\n',
                 'Macrophage ', get_rho('Macrophage'), '; Endothelial ', get_rho('Endothelial'), '; B/Plasma ', get_rho('B/Plasma'))
pB <- ggplot(mp, aes(mean_prop, compartment)) +
  geom_col(fill='#0072B2', width=0.68, colour='black', linewidth=0.2) +
  geom_text(aes(label=sprintf('%.3f', mean_prop)), hjust=-0.12, size=2.5) +
  scale_x_continuous(expand=expansion(mult=c(0,0.28))) +
  labs(x='Mean estimated fraction', y=NULL, tag='B',
       title='Marker-constrained NNLS deconvolution',
       subtitle=subtxt) +
  theme_pub + theme(plot.subtitle=element_text(size=7.0, colour='grey25', lineheight=1.05))

# C: independent niche heatmap (same-reference NNLS)
niche <- read.csv(file.path(ind, 'ind_spatial_niche_neighborhood.csv'))
nc <- niche %>% filter(candidate %in% c('ITGB1','ARPC1B','ACTR2','MPscore'),
                       neighbor_type %in% c('Fibroblast','Macrophage','Epithelial')) %>%
  mutate(candidate=factor(candidate, levels=c('ITGB1','ARPC1B','ACTR2','MPscore')),
         neighbor_type=factor(neighbor_type, levels=c('Fibroblast','Macrophage','Epithelial')),
         star=case_when(bh_q_all < 0.001 ~ '***', bh_q_all < 0.01 ~ '**', bh_q_all < 0.05 ~ '*', TRUE ~ ''),
         lab=paste0(sprintf('%+.3f', diff), star))
lim <- max(abs(nc$diff))
pC <- ggplot(nc, aes(neighbor_type, candidate, fill=diff)) +
  geom_tile(colour='white', linewidth=0.8) +
  geom_text(aes(label=lab), size=2.45, colour='black') +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0,
                       limits=c(-lim, lim), name='Diff') +
  labs(x=NULL, y=NULL, tag='C', title='Candidate-high neighbourhood difference',
       subtitle='NNLS; ITGB1 detected vs undetected; stars: BH q') +
  theme_pub + theme(axis.text.x=element_text(angle=20, hjust=1),
                    plot.subtitle=element_text(size=7.2, colour='grey25')) +
  guides(fill=guide_colourbar(barheight=unit(1.7,'cm'), barwidth=unit(0.32,'cm')))

# D: matched-control negative controls
mc <- read.csv(file.path(ind, 'ind_niche_matched_controls_summary.csv')) %>%
  filter(candidate %in% c('ITGB1','ARPC1B','ACTR2'),
         neighbor_type %in% c('Fibroblast','Macrophage','Epithelial')) %>%
  mutate(candidate=factor(candidate, levels=c('ITGB1','ARPC1B','ACTR2')),
         neighbor_type=factor(neighbor_type, levels=c('Fibroblast','Macrophage','Epithelial')),
         sig=ifelse(empirical_p_two_sided < 0.05, 'P<0.05 (nominal)', 'NS'))
pD <- ggplot(mc, aes(neighbor_type, observed_diff, colour=candidate, shape=sig)) +
  geom_hline(yintercept=0, colour='grey70', linewidth=0.3) +
  geom_errorbar(aes(ymin=control_q025, ymax=control_q975), width=0.18, linewidth=0.55,
                position=position_dodge(width=0.5), colour='grey35') +
  geom_point(size=2.2, position=position_dodge(width=0.5)) +
  facet_wrap(~candidate, nrow=1) +
  scale_colour_manual(values=c(ITGB1='#D55E00', ARPC1B='#0072B2', ACTR2='#009E73'), guide='none') +
  scale_shape_manual(values=c('P<0.05 (nominal)'=17, 'NS'=16), name=NULL) +
  labs(x=NULL, y='Neighbourhood difference\n(observed; bars = matched-control 95% range)', tag='D',
       title='Expression-matched negative controls') +
  theme_pub + theme(legend.position='top', axis.text.x=element_text(angle=20, hjust=1))

# E: orthogonal author SpotMap niche
sm <- read.csv(file.path(ind, 'ind_spotmap_niche.csv')) %>%
  filter(candidate %in% c('ITGB1','ARPC1B','ACTR2','MPscore'),
         neighbor_label %in% c('Fibroblast','Macrophage','Squamous')) %>%
  mutate(candidate=factor(candidate, levels=c('ITGB1','ARPC1B','ACTR2','MPscore')),
         neighbor_label=factor(neighbor_label, levels=c('Fibroblast','Macrophage','Squamous')),
         star=case_when(bh_q_all < 0.001 ~ '***', bh_q_all < 0.01 ~ '**', bh_q_all < 0.05 ~ '*', TRUE ~ ''),
         lab=paste0(sprintf('%+.3f', diff), star))
lim2 <- max(abs(sm$diff))
pE <- ggplot(sm, aes(neighbor_label, candidate, fill=diff)) +
  geom_tile(colour='white', linewidth=0.8) +
  geom_text(aes(label=lab), size=2.45, colour='black') +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0,
                       limits=c(-lim2, lim2), name='Diff') +
  labs(x=NULL, y=NULL, tag='E', title='Orthogonal published SpotMap niche',
       subtitle='Neighbour label from authors (no NNLS)') +
  theme_pub + theme(axis.text.x=element_text(angle=20, hjust=1),
                    plot.subtitle=element_text(size=7.2, colour='grey25')) +
  guides(fill=guide_colourbar(barheight=unit(1.7,'cm'), barwidth=unit(0.32,'cm')))

design <- "
AAABBBCCCDDD
EEEEFFFFGGGG
"
fig <- pA1 + pA2 + pA3 + pB + pC + pD + pE +
  plot_layout(design=design, heights=c(1.2, 1))
ggsave(file.path(out, 'FigV12_1_independent_spatial_validation.png'), fig, width=12.2, height=9.2, dpi=320)
ggsave(file.path(out, 'FigV12_1_independent_spatial_validation.pdf'), fig, width=12.2, height=9.2)
cat('saved Figure 12 to', out, '\n')
print(pD$data %>% select(candidate, neighbor_type, observed_diff, empirical_p_two_sided, bh_q_two_sided) %>%
        mutate(across(where(is.numeric), ~round(.x, 4))))