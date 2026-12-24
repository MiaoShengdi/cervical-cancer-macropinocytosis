suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(scales)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
res <- file.path(base, 'results')
out <- file.path(base, 'results', 'figures_v9')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
theme_set(theme_classic(base_size=9.5))
theme_pub <- theme(plot.title=element_text(size=10, face='bold', hjust=0),
                   axis.text=element_text(colour='black', size=8.5),
                   axis.title=element_text(colour='black', size=9),
                   legend.text=element_text(size=8), legend.title=element_text(size=8.5, face='bold'),
                   strip.text=element_text(size=8.5, face='bold'), strip.background=element_blank(),
                   panel.grid.major.y=element_line(colour='grey92', linewidth=0.3),
                   plot.tag=element_text(size=12, face='bold'))
pal <- c('Epithelial'='#0072B2','Fibroblast'='#D55E00','Macrophage'='#009E73','B/Plasma'='#CC79A7',
         'Endothelial'='#E69F00','T cell'='#56B4E9','Mast'='#999999','Neutrophil'='#8C564B','SMC'='#7F7F7F')

# ---------- Figure 9: four-stage spatial mapping + HSIL scRNA ----------
sp <- read.csv(gzfile(file.path(res, 'spatial_deconv_four_stage', 'spatial_deconv_proportions.csv.gz')), check.names=FALSE)
prop_cols <- grep('^prop_', names(sp), value=TRUE)
stage_levels <- c('Normal','HSIL','CSCC','ADC')
mean_prop <- sp %>% group_by(stage) %>% summarise(across(all_of(prop_cols), mean), .groups='drop') %>%
  pivot_longer(-stage, names_to='compartment', values_to='mean_prop') %>%
  mutate(compartment=gsub('^prop_','',compartment),
         stage=factor(stage, levels=stage_levels),
         compartment=factor(compartment, levels=names(pal)))
pA <- ggplot(mean_prop, aes(stage, mean_prop, fill=compartment)) +
  geom_col(width=0.72, colour='white', linewidth=0.25) +
  scale_fill_manual(values=pal, name=NULL) +
  scale_y_continuous(labels=percent_format(accuracy=1), expand=expansion(mult=c(0,0.02))) +
  labs(x=NULL, y='Mean estimated fraction', tag='A', title='Four-stage deconvolution') +
  theme_pub + theme(legend.position='right', legend.key.size=unit(0.35,'cm')) +
  guides(fill=guide_legend(ncol=1))

# HSIL scRNA candidates
h <- read.csv(file.path(res, 'spatial_deconv', 'HSIL_candidate_by_celltype.csv'))
h <- h %>% filter(cellType %in% c('HSIL','epithelial cells','fibroblasts','macrophages','T cells','endothelial cells','neutrophils','B or plasma cells','SMC','mast cells')) %>%
  mutate(cellType=factor(cellType, levels=c('HSIL','epithelial cells','fibroblasts','macrophages','T cells','endothelial cells','neutrophils','B or plasma cells','SMC','mast cells')),
         Sample=factor(Sample, levels=c('Control','HSIL')),
         gene=factor(gene, levels=c('ITGB1','ARPC1B','ACTR2')))
pB <- ggplot(h, aes(cellType, mean_expr, colour=Sample, shape=Sample)) +
  geom_point(position=position_dodge(width=0.45), size=1.9) +
  facet_wrap(~gene, nrow=1) +
  scale_colour_manual(values=c('Control'='grey55','HSIL'='#D55E00'), name=NULL) +
  scale_shape_manual(values=c('Control'=16,'HSIL'=17), name=NULL) +
  scale_x_discrete(labels=c('HSIL'='HSIL cells','epithelial cells'='Epithelial','fibroblasts'='Fibroblast',
                            'macrophages'='Macrophage','T cells'='T cell','endothelial cells'='Endothelial',
                            'neutrophils'='Neutrophil','B or plasma cells'='B/Plasma','SMC'='SMC','mast cells'='Mast')) +
  coord_flip() + labs(x=NULL, y='Mean log-normalised expression', tag='B', title='HSIL study scRNA reference') +
  theme_pub + theme(legend.position='top', axis.text.y=element_text(size=7.5))

# kNN niche differences
niche <- read.csv(file.path(res, 'spatial_deconv_four_stage', 'spatial_niche_neighborhood.csv'))
niche <- niche %>% filter(candidate %in% c('ITGB1','ARPC1B','MPscore'), neighbor_type %in% c('Fibroblast','Macrophage','Epithelial')) %>%
  mutate(stage=factor(stage, levels=stage_levels), candidate=factor(candidate, levels=c('ITGB1','ARPC1B','MPscore')),
         neighbor_type=factor(neighbor_type, levels=c('Fibroblast','Macrophage','Epithelial')),
         sig=ifelse(perm_p<=0.05, 'P <= 0.05', 'ns'))
pC <- ggplot(niche, aes(neighbor_type, diff, colour=stage, shape=sig)) +
  geom_hline(yintercept=0, colour='grey70', linewidth=0.3) +
  geom_point(position=position_dodge(width=0.55), size=2.0, alpha=0.95) +
  facet_wrap(~candidate, nrow=1) +
  scale_colour_manual(values=c('Normal'='#999999','HSIL'='#CC79A7','CSCC'='#D55E00','ADC'='#0072B2'), name=NULL) +
  scale_shape_manual(values=c('P <= 0.05'=16,'ns'=1), name=NULL) +
  labs(x=NULL, y='Neighbourhood fraction difference\n(candidate-high minus low spots)', tag='C', title='Spatial neighbourhood') +
  theme_pub + theme(legend.position='bottom', legend.box='vertical', axis.text.x=element_text(angle=20,hjust=1))

# spatial enrichment heatmap
en <- read.csv(file.path(res, 'spatial_deconv_four_stage', 'spatial_enrichment_candidates.csv'))
en <- en %>% mutate(stage=factor(stage, levels=stage_levels), gene=factor(gene, levels=c('ITGB1','ARPC1B','ACTR2')),
                    star=ifelse(adj_p<0.001,'***', ifelse(adj_p<0.01,'**', ifelse(adj_p<0.05,'*',''))),
                    lab=paste0(sprintf('%.2f', I), star))
pD <- ggplot(en, aes(stage, gene, fill=I)) +
  geom_tile(colour='white', linewidth=0.8) +
  geom_text(aes(label=lab), size=3.0, colour='black') +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0, limits=c(-0.05,0.35), name="SpatialDE-style I") +
  labs(x=NULL, y=NULL, tag='D', title='Spatial autocorrelation (supplementary)') +
  theme_pub + theme(panel.grid.major.y=element_blank(), axis.line=element_blank(), axis.ticks=element_blank())

fig9 <- (pA + pB) / (pC + pD) + plot_layout(heights=c(1, 1.05), widths=c(0.9,1.15))
ggsave(file.path(out, 'FigV9_1_four_stage_spatial_HSIL.png'), fig9, width=11.4, height=8.2, dpi=300, bg='white')
ggsave(file.path(out, 'FigV9_1_four_stage_spatial_HSIL.pdf'), fig9, width=11.4, height=8.2, bg='white')
cat('saved Fig9\n')

# ---------- Figure 10: external validation ----------
# A GSE168652 tumour vs normal differences
ext <- read.csv(file.path(res, 'public_scRNA', 'GSE168652_tumor_vs_normal_by_celltype.csv'))
extA <- ext %>% filter(feature %in% c('ITGB1','ARPC1B','ACTR2'), cell_type %in% c('Epithelial','Macrophage','Fibroblast','Endothelial','T cell')) %>%
  mutate(cell_type=factor(cell_type, levels=c('Epithelial','Macrophage','Fibroblast','Endothelial','T cell')),
         feature=factor(feature, levels=c('ITGB1','ARPC1B','ACTR2')),
         lab=sprintf('%+.2f', diff_mean))
pA2 <- ggplot(extA, aes(cell_type, feature, fill=diff_mean)) +
  geom_tile(colour='white', linewidth=0.8) +
  geom_text(aes(label=lab), size=2.9) +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0, name='Mean difference\n(tumour - normal)') +
  labs(x=NULL, y=NULL, tag='A', title='GSE168652: tumour vs adjacent normal (one patient pair)') +
  theme_pub + theme(panel.grid.major.y=element_blank(), axis.line=element_blank(), axis.ticks=element_blank(),
                    axis.text.x=element_text(angle=20,hjust=1))

# B GSE44001 DFS forest
surv <- read.csv(file.path(res, 'survival_robustness', 'table_survival_robustness_v8.csv'))
gse <- surv %>% filter(grepl('^External GSE44001', analysis)) %>%
  mutate(label=gsub('External GSE44001 DFS, ','', analysis),
         label=gsub(' ITGB1| ARPC1B| ACTR2','', label),
         label=paste0(label, ' ', sub('.*DFS, ','', analysis)),
         label=gsub(' ITGB1| ARPC1B| ACTR2','', label),
         gene=sub('.*(ITGB1|ARPC1B|ACTR2).*','\\1', analysis),
         label=case_when(grepl('univariable',analysis) ~ paste0(gene, ' univariable'),
                         TRUE ~ paste0(gene, ' adjusted')),
         label=factor(label, levels=rev(c('ITGB1 univariable','ITGB1 adjusted','ARPC1B univariable','ARPC1B adjusted','ACTR2 univariable','ACTR2 adjusted'))))
pB2 <- ggplot(gse, aes(estimate, label)) +
  geom_vline(xintercept=1, linetype=2, colour='grey60', linewidth=0.35) +
  geom_errorbarh(aes(xmin=lower, xmax=upper), height=0.18, colour='black', linewidth=0.45) +
  geom_point(aes(colour=gene), size=2.1) +
  scale_x_log10(breaks=c(0.7,1,1.5,2.5), labels=c('0.7','1.0','1.5','2.5')) +
  scale_colour_manual(values=c('ITGB1'='#0072B2','ARPC1B'='#D55E00','ACTR2'='#009E73'), name=NULL) +
  labs(x='Hazard ratio per SD (95% CI, log scale)', y=NULL, tag='B', title='GSE44001 DFS (n = 300, 38 events)') +
  theme_pub + theme(legend.position='none')

# C TCGA-CSCC ITGB1 OS TME-adjusted
tme <- surv %>% filter(grepl('^OS Cox CSCC ITGB1, TME adjustment', analysis)) %>%
  mutate(label=sub('.*adjustment: ','', analysis),
         label=factor(label, levels=rev(c('none','CAF','Macrophage','Cytotoxic','Tcell','Endothelial','CAF_Macro_Cyto'))))
pC2 <- ggplot(tme, aes(estimate, label)) +
  geom_vline(xintercept=1, linetype=2, colour='grey60', linewidth=0.35) +
  geom_errorbarh(aes(xmin=lower, xmax=upper), height=0.18, colour='black', linewidth=0.45) +
  geom_point(size=2.1, colour='#0072B2') +
  scale_x_log10(breaks=c(1,1.5,2,2.5)) +
  labs(x='Overall-survival HR per SD (95% CI)', y=NULL, tag='C', title='TCGA-CSCC ITGB1: TME-adjusted OS') +
  theme_pub

# D TCGA bulk marker-score correlations
bulk <- read.csv(file.path(res, 'bulk_deconv', 'tables', 'TCGA_CESC_bulk_marker_candidate_correlations.csv'))
bulkB <- bulk %>% filter(histology %in% c('SCC','All'), feature %in% c('ITGB1','ARPC1B'),
                         compartment %in% c('Fibroblast','Macrophage','Neutrophil','T cell','Endothelial','Epithelial')) %>%
  mutate(feature=factor(feature, levels=c('ITGB1','ARPC1B')),
         compartment=factor(compartment, levels=c('Epithelial','Fibroblast','Endothelial','Macrophage','T cell','Neutrophil')),
         sig=ifelse(fdr<0.05,'FDR < 0.05','ns'))
pD2 <- ggplot(bulkB, aes(compartment, spearman_rho, fill=histology, alpha=sig)) +
  geom_col(position=position_dodge(width=0.72), width=0.65, colour='black', linewidth=0.2) +
  geom_hline(yintercept=0, linewidth=0.3) +
  facet_wrap(~feature, nrow=1) +
  scale_fill_manual(values=c('SCC'='#0072B2','All'='grey70'), name=NULL) +
  scale_alpha_manual(values=c('FDR < 0.05'=1,'ns'=0.35), name=NULL) +
  labs(x=NULL, y='Spearman rho with marker score', tag='D', title='TCGA-CESC bulk marker-score correlations') +
  theme_pub + theme(legend.position='bottom', axis.text.x=element_text(angle=25,hjust=1)) +
  guides(fill=guide_legend(nrow=1), alpha=guide_legend(nrow=1))

fig10 <- (pA2 + pB2) / (pC2 + pD2) + plot_layout(heights=c(1,1))
ggsave(file.path(out, 'FigV9_2_external_validation.png'), fig10, width=11.4, height=8.0, dpi=300, bg='white')
ggsave(file.path(out, 'FigV9_2_external_validation.pdf'), fig10, width=11.4, height=8.0, bg='white')
cat('saved Fig10\n')