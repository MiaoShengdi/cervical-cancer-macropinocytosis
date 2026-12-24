suppressPackageStartupMessages({library(Seurat); library(Matrix); library(harmony)})
base <- 'E:/宫颈癌巨胞饮(Macropinocytosis)探究'
hsil_dir <- file.path(base, '宫颈高级别鳞变HSIL 单细胞分析 sceqtl')
v8 <- file.path(base, '多组学整合_巨胞饮/upgrade_261/optimization_v8_public_validation')
out <- file.path(v8, 'results/hsil_trajectory')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
load(file.path(hsil_dir, 'Seurat.Rdata'))
cat('loaded pbmc:', ncol(pbmc), 'cells x', nrow(pbmc), 'genes\n')
sub <- subset(pbmc, cells=colnames(pbmc)[pbmc$cellType %in% c('epithelial cells','HSIL')])
cat('epithelial + HSIL cells:', ncol(sub), '\n')
print(table(sub$orig.ident, sub$cellType))

DefaultAssay(sub) <- 'RNA'
vf <- VariableFeatures(pbmc)
if (length(vf) < 500) {
  cat('no stored variable features; running FindVariableFeatures\n')
  sub <- FindVariableFeatures(sub, selection.method='vst', nfeatures=2000, verbose=FALSE)
  vf <- VariableFeatures(sub)
}
vf <- intersect(vf, rownames(sub))
cat('variable features:', length(vf), '\n')
sub <- RunPCA(sub, features=vf, npcs=30, reduction.name='pca_epi', verbose=FALSE)
sub <- RunHarmony(sub, group.by.vars='orig.ident', reduction.use='pca_epi', dims.use=1:20,
                  reduction.save='harmony_epi', verbose=FALSE)
sub <- RunUMAP(sub, reduction='harmony_epi', dims=1:20, reduction.name='umap_epi', seed.use=20261224, verbose=FALSE)

x <- tryCatch(LayerData(sub, assay='RNA', layer='data'), error=function(e) GetAssayData(sub, assay='RNA', slot='data'))
# macropinocytosis module score: mean z-scored expression across epithelial+HSIL cells
mp <- readLines(file.path(base, '多组学整合_巨胞饮/upgrade_261/optimization_v5_hic/inputs/MP110_genes.txt'))
mp <- mp[!grepl('^hsa-', mp)]
mp <- intersect(mp, rownames(x))
cat('MP genes used:', length(mp), '\n')
M <- as.matrix(x[mp, , drop=FALSE])
mu <- rowMeans(M); sdv <- apply(M, 1, sd)
sdv[sdv == 0 | is.na(sdv)] <- 1
M <- (M - mu) / sdv
MPscore <- colMeans(M)
cat('MPscore range:', range(MPscore), '\n')

cand <- c('ITGB1','ARPC1B','ACTR2')
cand <- intersect(cand, rownames(x))
extra <- c('EPCAM','KRT5','KRT14','KRT17','KRT8','KRT18','CDH1','VIM','MKI67','ISG15','IFIT1','IFIT3','CDKN1A','CDKN2A')
extra <- intersect(extra, rownames(x))
G <- t(as.matrix(x[c(cand, extra), , drop=FALSE]))
colnames(G) <- c(cand, extra)
meta <- sub@meta.data[, c('orig.ident','Sample','cellType','nCount_RNA','nFeature_RNA','percent.mt'), drop=FALSE]
meta$cell <- rownames(meta)
H <- as.data.frame(Embeddings(sub, 'harmony_epi')[, 1:20]); colnames(H) <- paste0('H', 1:20)
U <- as.data.frame(Embeddings(sub, 'umap_epi')[, 1:2]); colnames(U) <- c('UMAP1','UMAP2')
df <- cbind(meta, as.data.frame(G), MPscore=as.numeric(MPscore), H, U)
write.csv(df, gzfile(file.path(out, 'hsil_epithelial_trajectory_cells.csv.gz')), row.names=FALSE)
cat('saved cells table:', nrow(df), 'rows\n')
cat('cell type x donor:\n'); print(table(df$orig.ident, df$cellType))
cat('candidate means by cell type:\n')
print(aggregate(df[, c(cand, 'MPscore')], list(cellType=df$cellType), mean))
cat('DONE export trajectory data\n')