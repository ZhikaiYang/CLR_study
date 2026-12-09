
#must open R session at /project/coffea_pangenome/
#load the package
#.libPaths( c( .libPaths(), "/project/coffea_pangenome/R_packages/4.4/") ) 
library("QTLseqr")
#Set sample and file names
HighBulk <- "R.5175"
LowBulk <- "S.5175"
file <- "./../02HiFi_data/bwa_unmasked_output/bcf_call_output/Catimor.5175.final.clean.snp.AD.gatk.txt"
file <- "./../02HiFi_data/minimap2_unmasked_output/bcf_call_output/Catimor.5175.final.clean.snp.AD.gatk.txt"

HighBulk <- "R.Moka"
LowBulk <- "S.Moka"
file <- "./../02HiFi_data/bwa_unmasked_output/bcf_call_output/Moka.final.clean.snp.AD.gatk.txt"
file <- "./../02HiFi_data/minimap2_unmasked_output/bcf_call_output/Moka.final.clean.snp.AD.gatk.txt"



#Choose which chromosomes will be included in the analysis (i.e. exclude smaller contigs)
Chroms <- paste0(rep("Chr0", 9), 1:9)
Chroms = c(Chroms, paste0(rep("Chr", 2), 10:11))
Chroms = c(paste0(Chroms,rep("C",11)), paste0(Chroms,rep("E",11)),"Sca0001")
#Import SNP data from file
df <-
importFromGATK(
file = file,
highBulk = HighBulk,
lowBulk = LowBulk,
chromList = Chroms
)



for (i in 1:14) {
  print(i)
  print(which(is.na(df[,i])))
}


df = df[complete.cases(df),]


library("ggplot2")
p1 = ggplot(data = df) +
  geom_histogram(aes(x = DP.HIGH + DP.LOW)) +
  xlim(0,500)
p2 = ggplot(data = df) +
  geom_histogram(aes(x = REF_FRQ))

p3 =ggplot(data = df) +
  geom_histogram(aes(x = SNPindex.HIGH))

p4 =ggplot(data = df) +
  geom_histogram(aes(x = SNPindex.LOW))


library(ggpubr)
figure <- ggarrange(p1, p2, p3, p4, ncol = 2, nrow = 2)
figure

pdf("p_basic_stat_minimap2_freebayes_moka.pdf", width = 13, height= 10)
figure
dev.off()



#Run QTLseq analysis
df_filt <- runQTLseqAnalysis(
  SNPset = df,
  windowSize = 1e6,
  popStruc = "F2",
  bulkSize = c(8, 8),
  replications = 10000,
  intervals = c(95, 99)
)



#Run G' analysis
df_filt <- runGprimeAnalysis(SNPset = df_filt,
windowSize = 1e6,
outlierFilter = "deltaSNP")

library(data.table)
fwrite(df_filt, "df_filt_bwa_bcf_catimor.txt", sep = "\t", quote = F, row.names = F, col.names = T)
fwrite(df_filt, "df_filt_minimap2_bcf_catimor.txt", sep = "\t", quote = F, row.names = F, col.names = T)
fwrite(df_filt, "df_filt_bwa_bcf_moka.txt", sep = "\t", quote = F, row.names = F, col.names = T)
fwrite(df_filt, "df_filt_minimap2_bcf_moka.txt", sep = "\t", quote = F, row.names = F, col.names = T)


###
df_filt_bwa_bcf_catimor = fread("df_filt_bwa_bcf_catimor.txt",header = T, data.table = F)
df_filt_minimap2_bcf_catimor = fread("df_filt_minimap2_bcf_catimor.txt",header = T, data.table = F)

df_filt_bwa_bcf_moka = fread("df_filt_bwa_bcf_moka.txt",header = T, data.table = F)
df_filt_minimap2_bcf_moka = fread("df_filt_minimap2_bcf_moka.txt",header = T, data.table = F)

###

p_d = plotGprimeDist(SNPset =df_filt, outlierFilter = "deltaSNP", filterThreshold = 0.1)


pdf("p_d_g_bwa_bcf_catimor.pdf", width = 6, height= 5)
p_d
dev.off()


p11 <- plotQTLStats(SNPset = df_filt, var = "nSNPs", subset = Chroms[1:11])
p11

p12 <- plotQTLStats(SNPset = df_filt, var = "nSNPs", subset = Chroms[12:22])
p12

p21 <- plotQTLStats(SNPset = df_filt, var = "deltaSNP", subset = Chroms[1:11], plotIntervals = TRUE)
p21

p22 <- plotQTLStats(SNPset = df_filt, var = "deltaSNP", subset = Chroms[12:22], plotIntervals = TRUE)
p22

p31 <- plotQTLStats(SNPset = df_filt, var = "Gprime", plotThreshold = TRUE, q = 0.01, subset = Chroms[1:11])
p31

p32 <- plotQTLStats(SNPset = df_filt, var = "Gprime", plotThreshold = TRUE, q = 0.01, subset = Chroms[12:22])
p32



figure1 <- ggarrange(p11, p12, ncol = 1, nrow = 2)


pdf("p_dSNP_bwa_bcf_catimor.pdf", width = 13, height= 10)
figure1
dev.off()

figure2 <- ggarrange(p21, p22, ncol = 1, nrow = 2)


pdf("p_deltaSNP_bwa_bcf_catimor.pdf", width = 13, height= 10)
figure2
dev.off()


figure3 <- ggarrange(p31, p32, ncol = 1, nrow = 2)


pdf("p_Gprime_bwa_bcf_catimor.pdf", width = 13, height= 10)
figure3
dev.off()

#bwa_bcf_catimor
#QTLplots <- plotQTLStats(SNPset = df_filt, var = "negLog10Pval", plotThreshold = TRUE, q= 0.01, subset = c("Chr01E","Chr07C","Sca0001"))

#minimap2_bcf_Catimor
#QTLplots <- plotQTLStats(SNPset = df_filt, var = "negLog10Pval", plotThreshold = TRUE, q= 0.01, subset = c("Chr03E","Chr07C","Chr11C","Chr11E","Sca0001"))

#bwa_bcf_moka
#QTLplots <- plotQTLStats(SNPset = df_filt, var = "negLog10Pval", plotThreshold = TRUE, q= 0.01, subset = c("Chr07C","Chr10E","Sca0001"))

#minimap2_bcf_moka
#QTLplots <- plotQTLStats(SNPset = df_filt, var = "negLog10Pval", plotThreshold = TRUE, q= 0.01, subset = c("Chr07C","Chr09C","Sca0001"))


QTLplots

QTL <- getSigRegions(SNPset = df_filt, alpha = 0.01)

results <- getQTLTable(SNPset = df_filt, method = "Gprime",alpha = 0.05, export = TRUE, fileName = "qtlsummary_bwa_bcf_catimor.csv")

