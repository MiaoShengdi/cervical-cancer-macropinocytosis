# Figure 16 (v16): external scRNA validation of C6_like/C7_like state signatures in epithelial cells.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
state <- file.path(base, 'results', 'state_signature_validation')
figdir <- file.path(base, 'results', 'figures_v16'); dir.create(figdir, recursive=TRUE, showWarnings=FALSE)
theme_set(theme_classic(base_size=9.5))
theme_pub <- theme(plot.title=element_text(size=10, face='bold', hjust=0),
                   plot.subtitle=element_text(size=7.0, colour='grey25', lineheight=1.05),
                   axis.text=element_text(colour='black', size=8.2), axis.title=element_text(size=9),
                   legend.text=element_text(size=7.4), legend.title=element_text(size=8, face='bold'),
                   panel.grid.major=element_line(colour='grey93', linewidth=0.25),
                   plot.tag=element_text(size=12, face='bold'))

cells <- read.csv(gzfile(file.path(state, 'ext_state_epithelial_cells.csv.gz')))
pool <- read.csv(file.path(state, 'ext_state_correlations_pooled_tumor.csv'))
donor <- read.csv(file.path(state, 'ext_state_correlations_gse171894_by_donor.csv'))
cor_s <- read.csv(file.path(state, 'ext_state_correlations_by_sample.csv'))
tv <- read.csv(file.path(state, 'ext_state_gse168652_tumor_vs_normal.csv'))
summary <- read.csv(file.path(state, 'ext_state_summary_by_sample.csv'))

order_samples <- c('GSE168652_Normal','GSE168652_Tumor','GSE171894_HPV+.1','GSE171894_HPV+.2','GSE171894_HPV-.1','GSE171894_HPV-.2')
cells$sample <- factor(cells$sample, levels=order_samples)
sample_lab <- c('GSE168652_Normal'='GSE168652\nNormal','GSE168652_Tumor'='GSE168652\nTumor','GSE171894_HPV+.1'='GSE171894\nHPV+ 1','GSE171894_HPV+.2'='GSE171894\nHPV+ 2','GSE171894_HPV-.1'='GSE171894\nHPV- 1','GSE171894_HPV-.2'='GSE171894\nHPV- 2')

# A: C7-C6 score distribution across external epithelial samples
ns <- cells %>% count(sample)
pA <- ggplot(cells, aes(sample, C7_minus_C6, fill=dataset)) +
  geom_violin(scale='width', linewidth=0.25, alpha=0.75, trim=TRUE) +
  geom_boxplot(width=0.16, outlier.shape=NA, linewidth=0.25, fill='white', alpha=0.8) +
  geom_text(data=ns, aes(sample, 1.05, label=paste0('n=', n)), inherit.aes=FALSE, size=2.4) +
  geom_hline(yintercept=0, linetype='dashed', colour='grey55', linewidth=0.3) +
  scale_fill_manual(values=c(GSE168652='#0072B2', GSE171894='#D55E00'), name=NULL) +
  scale_x_discrete(labels=sample_lab) +
  labs(x=NULL, y='C7 minus C6 signature score', tag='A',
       title='State-signature contrast in external epithelial cells',
       subtitle='GSE168652: one tumor-normal pair; GSE171894: four tumors; descriptive only') +
  theme_pub + theme(legend.position='top')

# B: pooled tumor correlations heatmap
h <- pool %>% filter(feature %in% c('ARPC1B','ITGB1','ACTR2'), score %in% c('C6_score','C7_score','C7_minus_C6')) %>%
  mutate(q=p.adjust(p, method='BH'),
         star=case_when(q < 0.001 ~ '***', q < 0.01 ~ '**', q < 0.05 ~ '*', TRUE ~ ''),
         lab=paste0(sprintf('%.2f', spearman_rho), star),
         dataset=factor(dataset, levels=c('GSE168652','GSE171894'), labels=c('GSE168652\nTumor','GSE171894\n4 tumors')),
         score=factor(score, levels=c('C6_score','C7_score','C7_minus_C6'), labels=c('C6','C7','C7-C6')),
         feature=factor(feature, levels=c('ARPC1B','ITGB1','ACTR2')))
limB <- max(abs(h$spearman_rho))
pB <- ggplot(h, aes(feature, score, fill=spearman_rho)) +
  geom_tile(colour='white', linewidth=0.8) + geom_text(aes(label=lab), size=2.8) +
  facet_wrap(~dataset, nrow=1) +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0, limits=c(-limB,limB), name='rho') +
  labs(x=NULL, y=NULL, tag='B', title='Pooled tumor epithelial correlations',
       subtitle='Spearman rho; stars: BH q across 18 tests; does not account for cell pseudoreplication') +
  theme_pub + theme(strip.text=element_text(size=8, face='bold'), strip.background=element_blank(), plot.subtitle=element_text(size=6.6)) +
  guides(fill=guide_colourbar(barheight=unit(1.3,'cm'), barwidth=unit(0.25,'cm')))

# C/D: C7 vs ARPC1B scatters
make_scatter <- function(ds, tag, col, ttl, sub) {
  d <- cells %>% filter(dataset==ds, arm=='Tumor')
  ggplot(d, aes(C7_score, ARPC1B)) +
    geom_point(size=0.45, alpha=0.16, colour=col) +
    geom_smooth(method='lm', se=FALSE, colour='black', linewidth=0.45) +
    labs(x='C7_like signature score', y='ARPC1B expression (log-normalized)', tag=tag, title=ttl, subtitle=sub) +
    theme_pub
}
r1 <- pool %>% filter(dataset=='GSE168652', score=='C7_score', feature=='ARPC1B')
r2 <- pool %>% filter(dataset=='GSE171894', score=='C7_score', feature=='ARPC1B')
pC <- make_scatter('GSE168652','C','#0072B2','C7_like tracks ARPC1B in GSE168652',
                   sprintf('n = 2,266 epithelial cells; rho = %.3f; partial rho = %.3f (controls: macrophage score, log UMI)', r1$spearman_rho, r1$partial_rho_ctrl_mac_nUMI))
pD <- make_scatter('GSE171894','D','#D55E00','C7_like tracks ARPC1B in GSE171894',
                   sprintf('n = 1,739 epithelial cells (4 tumors); rho = %.3f; partial rho = %.3f', r2$spearman_rho, r2$partial_rho_ctrl_mac_nUMI))

# E: partial correlations with ARPC1B
pe <- pool %>% filter(feature=='ARPC1B', score %in% c('C6_score','C7_score','C7_minus_C6')) %>%
  mutate(q=p.adjust(partial_p, method='BH'),
         score=factor(score, levels=c('C6_score','C7_score','C7_minus_C6'), labels=c('C6','C7','C7-C6')),
         dataset=factor(dataset, levels=c('GSE168652','GSE171894'), labels=c('GSE168652','GSE171894')),
         star=case_when(q < 0.001 ~ '***', q < 0.01 ~ '**', q < 0.05 ~ '*', TRUE ~ ''))
pE <- ggplot(pe, aes(score, partial_rho_ctrl_mac_nUMI, fill=dataset)) +
  geom_hline(yintercept=0, colour='grey45', linewidth=0.3) +
  geom_col(position=position_dodge(width=0.75), width=0.65, alpha=0.85) +
  geom_text(aes(label=paste0(sprintf('%.2f', partial_rho_ctrl_mac_nUMI), star)), position=position_dodge(width=0.75), vjust=-0.3, size=2.4) +
  scale_fill_manual(values=c(GSE168652='#0072B2', GSE171894='#D55E00'), name=NULL) +
  coord_cartesian(ylim=c(-0.25,0.25)) +
  labs(x=NULL, y='Partial Spearman rho with ARPC1B', tag='E',
       title='C7-ARPC1B association survives technical adjustment',
       subtitle='Rank-based partial correlation controlling macrophage score and log UMI; stars: BH q across 6 tests') +
  theme_pub + theme(legend.position='top')

# F: donor-level C7-C6 vs ARPC1B
fd <- donor %>% filter(score=='C7_minus_C6', feature=='ARPC1B') %>%
  mutate(group=sample, dataset='GSE171894', n=n, rho=spearman_rho)
f1 <- pool %>% filter(dataset=='GSE168652', score=='C7_minus_C6', feature=='ARPC1B') %>%
  transmute(group='GSE168652_Tumor', dataset='GSE168652', n=n, rho=spearman_rho)
fd <- bind_rows(f1, fd) %>%
  mutate(group=factor(group, levels=c('GSE168652_Tumor','GSE171894_HPV+.1','GSE171894_HPV+.2','GSE171894_HPV-.1','GSE171894_HPV-.2')))
pF <- ggplot(fd, aes(group, rho, fill=dataset)) +
  geom_hline(yintercept=0, colour='grey45', linewidth=0.3) +
  geom_col(width=0.62, alpha=0.85) +
  geom_text(aes(label=sprintf('%.2f', rho)), vjust=ifelse(fd$rho>=0,-0.3,1.2), size=2.4) +
  scale_fill_manual(values=c(GSE168652='#0072B2', GSE171894='#D55E00'), name=NULL) +
  scale_x_discrete(labels=c('GSE168652_Tumor'='GSE168652\nTumor','GSE171894_HPV+.1'='HPV+ 1','GSE171894_HPV+.2'='HPV+ 2','GSE171894_HPV-.1'='HPV- 1','GSE171894_HPV-.2'='HPV- 2')) +
  coord_cartesian(ylim=c(-0.35,0.35)) +
  labs(x=NULL, y='Spearman rho (C7-C6 vs ARPC1B)', tag='F',
       title='Donor-level direction is inconsistent in GSE171894',
       subtitle='Four tumor donors; no donor-level inference; GSE168652 is one tumor pair') +
  theme_pub + theme(legend.position='top')

fig <- pA + pB + pC + pD + pE + pF + plot_layout(ncol=2, heights=c(1,1,1))
ggsave(file.path(figdir, 'FigV16_1_external_scRNA_state_signature.png'), fig, width=13.6, height=11.2, dpi=320)
ggsave(file.path(figdir, 'FigV16_1_external_scRNA_state_signature.pdf'), fig, width=13.6, height=11.2)
cat('saved Figure 16 to', figdir, '\n')