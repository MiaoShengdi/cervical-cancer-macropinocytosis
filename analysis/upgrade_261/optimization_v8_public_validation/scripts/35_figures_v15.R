# Figure 15: bulk mapping of independent-section C6_like/C7_like malignant-state signatures (v15, exploratory).
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(dplyr); library(tidyr)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究/多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation'
outdir <- file.path(base, 'results', 'state_signature_validation')
figdir <- file.path(base, 'results', 'figures_v15')
dir.create(figdir, recursive=TRUE, showWarnings=FALSE)
theme_set(theme_classic(base_size=9.5))
theme_pub <- theme(plot.title=element_text(size=10, face='bold', hjust=0),
                   axis.text=element_text(colour='black', size=8.2),
                   axis.title=element_text(colour='black', size=9),
                   legend.text=element_text(size=7.4), legend.title=element_text(size=8, face='bold'),
                   strip.text=element_text(size=8, face='bold'), strip.background=element_blank(),
                   panel.grid.major=element_line(colour='grey93', linewidth=0.25),
                   plot.subtitle=element_text(size=7.0, colour='grey25', lineheight=1.05),
                   plot.tag=element_text(size=12, face='bold'))

tc <- read.csv(file.path(outdir, 'tcga_state_clinical_merged.csv'))
gse <- read.csv(file.path(outdir, 'gse44001_state_scores_clinical.csv'))
cor <- read.csv(file.path(outdir, 'tcga_state_correlations.csv'))
hist <- read.csv(file.path(outdir, 'tcga_state_histology.csv'))
cox <- read.csv(file.path(outdir, 'tcga_state_cox.csv'))
gcox <- read.csv(file.path(outdir, 'gse44001_state_cox.csv'))
gcor <- read.csv(file.path(outdir, 'gse44001_state_candidate_correlations.csv'))

score_lab <- c(C6_score='C6_like score', C7_score='C7_like score', C6_minus_C7='C6 minus C7')
# A: signature scores by histology
long <- tc %>% filter(hist %in% c('CSCC','ADC')) %>%
  select(hist, C6_score, C7_score, C6_minus_C7) %>%
  pivot_longer(-hist, names_to='score', values_to='value') %>%
  mutate(score=factor(score, levels=c('C6_score','C7_score','C6_minus_C7')),
         hist=factor(hist, levels=c('CSCC','ADC')))
hl <- hist %>% mutate(score=factor(score, levels=c('C6_score','C7_score','C6_minus_C7')),
                      lab=ifelse(wilcox_p < 0.001, sprintf('P = %.1e', wilcox_p), sprintf('P = %.3f', wilcox_p)))
pA <- ggplot(long, aes(score, value, fill=hist)) +
  geom_boxplot(outlier.shape=NA, width=0.62, linewidth=0.3, alpha=0.85, position=position_dodge(width=0.75)) +
  geom_point(aes(colour=hist), size=0.35, alpha=0.35, show.legend=FALSE,
             position=position_jitterdodge(jitter.width=0.14, dodge.width=0.75)) +
  geom_text(data=hl, aes(x=score, y=0.85, label=lab), inherit.aes=FALSE, size=2.6) +
  scale_fill_manual(values=c(CSCC='#0072B2', ADC='#E69F00'), name=NULL) +
  scale_colour_manual(values=c(CSCC='#0072B2', ADC='#E69F00')) +
  labs(x=NULL, y='Signature score (mean z)', tag='A',
       title='C6_like/C7_like signature scores in TCGA-CESC',
       subtitle='CSCC n=227; ADC n=43; Wilcoxon rank-sum P') +
  theme_pub + theme(legend.position='top')

# B: TCGA-CSCC correlations
ordv <- c('TME_Tcell','TME_Cytotoxic','TME_Macrophage','TME_CAF','TME_Endothelial','ITGB1_z','ARPC1B_z','ACTR2_z')
vlab <- c(TME_Tcell='T cell', TME_Cytotoxic='Cytotoxic', TME_Macrophage='Macrophage', TME_CAF='CAF',
          TME_Endothelial='Endothelial', ITGB1_z='ITGB1', ARPC1B_z='ARPC1B', ACTR2_z='ACTR2')
cb <- cor %>% filter(score %in% names(score_lab), variable %in% ordv) %>%
  mutate(score=factor(score, levels=c('C6_score','C7_score','C6_minus_C7')),
         variable=factor(vlab[variable], levels=unname(vlab[ordv])),
         star=case_when(bh_q < 0.001 ~ '***', bh_q < 0.01 ~ '**', bh_q < 0.05 ~ '*', TRUE ~ ''),
         lab=paste0(sprintf('%.2f', spearman_rho), star))
limB <- max(abs(cb$spearman_rho))
pB <- ggplot(cb, aes(variable, score, fill=spearman_rho)) +
  geom_tile(colour='white', linewidth=0.7) +
  geom_text(aes(label=lab), size=2.5) +
  scale_fill_gradient2(low='#2166AC', mid='white', high='#B2182B', midpoint=0, limits=c(-limB,limB), name='rho') +
  labs(x=NULL, y=NULL, tag='B', title='TCGA-CSCC context of state signatures',
       subtitle='Spearman rho; stars: BH q (n=227 CSCC)') +
  theme_pub + theme(axis.text.x=element_text(angle=28, hjust=1)) +
  guides(fill=guide_colourbar(barheight=unit(1.5,'cm'), barwidth=unit(0.28,'cm')))

# C: TCGA multivariable Cox forest
cx <- cox %>% filter(model=='multivariable', endpoint %in% c('OS','DSS','PFS')) %>%
  mutate(score=factor(score, levels=c('C6_score','C7_score','C6_minus_C7')),
         endpoint=factor(endpoint, levels=c('OS','DSS','PFS')),
         lab=sprintf('%.2f (%.2f–%.2f)', HR, ci_low, ci_high))
lvlC <- as.vector(t(outer(c('PFS','DSS','OS'), c('C6_minus_C7','C7_score','C6_score'), paste, sep=' · ')))
cx$row <- factor(paste(cx$endpoint, cx$score, sep=' · '), levels=lvlC)
pC <- ggplot(cx, aes(HR, row, colour=score)) +
  geom_vline(xintercept=1, colour='grey45', linewidth=0.35) +
  geom_errorbarh(aes(xmin=ci_low, xmax=ci_high), height=0.22, linewidth=0.4) +
  geom_point(size=1.8) +
  geom_text(aes(x=1.95, label=lab), hjust=0, size=2.35, colour='black') +
  scale_x_continuous(limits=c(0.4, 2.9), breaks=c(0.5,0.75,1,1.5,2)) +
  scale_colour_manual(values=c(C6_score='#009E73', C7_score='#CC79A7', C6_minus_C7='grey45'), name=NULL) +
  labs(x='Adjusted HR per SD (95% CI)', y=NULL, tag='C',
       title='TCGA-CSCC survival (multivariable Cox)',
       subtitle='Adjusted for age, stage and grade; labels: HR (95% CI); n=217 CSCC') +
  theme_pub + theme(legend.position='none')

# D: GSE44001 DFS forest
gx <- gcox %>% filter(model=='multivariable') %>%
  mutate(score=factor(score, levels=c('C6_minus_C7','C7_score','C6_score')),
         lab=sprintf('%.2f (%.2f–%.2f)', HR, ci_low, ci_high),
         row_lab=score_lab[as.character(score)],
         row_lab=factor(row_lab, levels=unname(score_lab[c('C6_minus_C7','C7_score','C6_score')])))
pD <- ggplot(gx, aes(HR, row_lab, colour=score)) +
  geom_vline(xintercept=1, colour='grey45', linewidth=0.35) +
  geom_errorbarh(aes(xmin=ci_low, xmax=ci_high), height=0.2, linewidth=0.4) +
  geom_point(size=1.9) +
  geom_text(aes(x=1.55, label=lab), hjust=0, size=2.5, colour='black') +
  scale_x_continuous(limits=c(0.4, 2.1), breaks=c(0.5,0.75,1,1.25,1.5,1.75)) +
  scale_colour_manual(values=c(C6_score='#009E73', C7_score='#CC79A7', C6_minus_C7='grey45'), name=NULL) +
  labs(x='Adjusted HR per SD (95% CI)', y=NULL, tag='D',
       title='GSE44001 DFS (null external validation)',
       subtitle='Adjusted for stage (IB2/IIA vs IA2/IB1) and diameter; n=300, 38 DFS events') +
  theme_pub + theme(legend.position='none')

# E: TCGA C7 score vs T cell TME
rhoE <- cor %>% filter(score=='C7_score', variable=='TME_Tcell') %>% pull(spearman_rho)
pE <- ggplot(tc %>% filter(hist=='CSCC'), aes(C7_score, TME_Tcell)) +
  geom_point(size=0.55, alpha=0.45, colour='#CC79A7') +
  geom_smooth(method='lm', se=FALSE, colour='black', linewidth=0.5) +
  labs(x='C7_like signature score', y='TME_Tcell score', tag='E',
       title='C7_like signature tracks T cells in TCGA-CSCC',
       subtitle=sprintf('Spearman rho = %.3f (P = 2.0e-71); n = 227 CSCC; line: linear fit', rhoE)) +
  theme_pub

# F: GSE44001 C7 score vs ARPC1B
rhoF <- gcor %>% filter(score=='C7_score', variable=='ARPC1B') %>% pull(spearman_rho)
pF <- ggplot(gse, aes(C7_score, ARPC1B)) +
  geom_point(size=0.65, alpha=0.55, colour='#D55E00') +
  geom_smooth(method='lm', se=FALSE, colour='black', linewidth=0.5) +
  labs(x='C7_like signature score', y='ARPC1B expression (log2)', tag='F',
       title='C7_like signature tracks ARPC1B in GSE44001',
       subtitle=sprintf('Spearman rho = %.3f (P = 5.9e-07); n = 300; line: linear fit', rhoF)) +
  theme_pub

fig <- pA + pB + pC + pD + pE + pF + plot_layout(ncol=2, heights=c(1,1,1))
ggsave(file.path(figdir, 'FigV15_1_state_signature_bulk.png'), fig, width=13.6, height=11.4, dpi=320)
ggsave(file.path(figdir, 'FigV15_1_state_signature_bulk.pdf'), fig, width=13.6, height=11.4)
cat('saved Figure 15 to', figdir, '\n')