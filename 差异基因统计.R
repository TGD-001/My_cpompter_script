library(readxl)
library(dplyr)
library(pheatmap)
library(tibble)
library(ggplot2)
#读取参考数据
dt <- as.data.frame(read_excel("C:/Users/唐国栋/Desktop/gene_exp.diff_guo.reformat.anno3.xlsx"))
rownames(dt) <- dt[,1]  # 假设第一列是GeneID
dt<- dt[,-1]  

#查询各差异基因数量
Gup21vs14<-length(row.names(dt[dt[,"GFM14_VS_GFM21(FDR)"] < 0.1 & dt[,"logFC(GFM21/GFM14)"] > 1 & !apply(dt[,5:8],1,function(x){any(x< 5)}),]))
Gup28vs14<-length(row.names(dt[dt[,"GFM14_VS_GFM28(FDR)"] < 0.1 & dt[,"logFC(GFM28/GFM14)"] > 1 & !apply(dt[,9:12],1,function(x){any(x< 5)}),]))
Gup28vs21<-length(row.names(dt[dt[,"GFM21_VS_GFM28(FDR)"] < 0.1 & dt[,"logFC(GFM28/GFM21)"] > 1 & !apply(dt[,9:12],1,function(x){any(x< 5)}),]))

Gdown21vs14<-length(row.names(dt[dt[,"GFM14_VS_GFM21(FDR)"] < 0.1 & dt[,"logFC(GFM21/GFM14)"] < -1 & !apply(dt[,1:4],1,function(x){any(x< 5)}),]))
Gdown28vs14<-length(row.names(dt[dt[,"GFM14_VS_GFM28(FDR)"] < 0.1 & dt[,"logFC(GFM28/GFM14)"] < -1 & !apply(dt[,1:4],1,function(x){any(x< 5)}),]))
Gdown28vs21<-length(row.names(dt[dt[,"GFM21_VS_GFM28(FDR)"] < 0.1 & dt[,"logFC(GFM28/GFM21)"] < -1 & !apply(dt[,5:8],1,function(x){any(x< 5)}),]))

Sup28vs14<-length(row.names(dt[dt[,"SFM14_VS_SFM28(FDR)"] < 0.1 & dt[,"logFC(SFM28/SFM14)"] > 1 & !apply(dt[,16:18],1,function(x){any(x< 5)}),]))
Sup42vs14<-length(row.names(dt[dt[,"SFM14_VS_SFM42(FDR)"] < 0.1 & dt[,"logFC(SFM42/SFM14)"] > 1 & !apply(dt[,19:21],1,function(x){any(x< 5)}),]))
Sup42vs28<-length(row.names(dt[dt[,"SFM28_VS_SFM42(FDR)"] < 0.1 & dt[,"logFC(SFM42/SFM28)"] > 1 & !apply(dt[,19:21],1,function(x){any(x< 5)}),]))

Sdown28vs14<-length(row.names(dt[dt[,"SFM14_VS_SFM28(FDR)"] < 0.1 & dt[,"logFC(SFM28/SFM14)"] < -1 & !apply(dt[,13:15],1,function(x){any(x< 5)}),]))
Sdown42vs14<-length(row.names(dt[dt[,"SFM14_VS_SFM42(FDR)"] < 0.1 & dt[,"logFC(SFM42/SFM14)"] < -1 & !apply(dt[,13:15],1,function(x){any(x< 5)}),]))
Sdown42vs28<-length(row.names(dt[dt[,"SFM28_VS_SFM42(FDR)"] < 0.1 & dt[,"logFC(SFM42/SFM28)"] < -1 & !apply(dt[,16:18],1,function(x){any(x< 5)}),]))


dt <- as.data.frame(read_excel("C:/Users/唐国栋/Desktop/gene_exp_all_.diff.reformat.anno.xlsx"))
rownames(dt) <- dt[,1]  # 假设第一列是GeneID
dt<- dt[,-1]  

newGup21vs14<-length(row.names(dt[dt[,"G14_VS_G21(FDR)"] < 0.1 & dt[,"logFC(G21/G14)"] > 1 & !apply(dt[,10:24],1,function(x){any(x< 5)}),]))
newGup28vs14<-length(row.names(dt[dt[,"G14_VS_G28(FDR)"] < 0.1 & dt[,"logFC(G28/G14)"] > 1 & !apply(dt[,25:56],1,function(x){any(x< 5)}),]))
newGup28vs21<-length(row.names(dt[dt[,"G21_VS_G28(FDR)"] < 0.1 & dt[,"logFC(G28/G21)"] > 1 & !apply(dt[,25:56],1,function(x){any(x< 5)}),]))

newGdown21vs14<-length(row.names(dt[dt[,"G14_VS_G21(FDR)"] < 0.1 & dt[,"logFC(G21/G14)"] < -1 & !apply(dt[,1:9],1,function(x){any(x< 5)}),]))
newGdown28vs14<-length(row.names(dt[dt[,"G14_VS_G28(FDR)"] < 0.1 & dt[,"logFC(G28/G14)"] < -1 & !apply(dt[,1:9],1,function(x){any(x< 5)}),]))
newGdown28vs21<-length(row.names(dt[dt[,"G21_VS_G28(FDR)"] < 0.1 & dt[,"logFC(G28/G21)"] < -1 & !apply(dt[,10:14],1,function(x){any(x< 5)}),]))

newSup21vs14<-length(row.names(dt[dt[,"S14_VS_S21(FDR)"] < 0.1 & dt[,"logFC(S21/S14)"] > 1 & !apply(dt[,64:68],1,function(x){any(x< 5)}),]))
newSup28vs14<-length(row.names(dt[dt[,"S14_VS_S28(FDR)"] < 0.1 & dt[,"logFC(S28/S14)"] > 1 & !apply(dt[,69:75],1,function(x){any(x< 5)}),]))
newSup42vs14<-length(row.names(dt[dt[,"S14_VS_S42(FDR)"] < 0.1 & dt[,"logFC(S42/S14)"] > 1 & !apply(dt[,76:92],1,function(x){any(x< 5)}),]))

newSup28vs21<-length(row.names(dt[dt[,"S21_VS_S28(FDR)"] < 0.1 & dt[,"logFC(S28/S21)"] > 1 & !apply(dt[,69:75],1,function(x){any(x< 5)}),]))
newSup42vs21<-length(row.names(dt[dt[,"S21_VS_S42(FDR)"] < 0.1 & dt[,"logFC(S42/S21)"] > 1 & !apply(dt[,76:92],1,function(x){any(x< 5)}),]))
newSup42vs28<-length(row.names(dt[dt[,"S28_VS_S42(FDR)"] < 0.1 & dt[,"logFC(S42/S28)"] > 1 & !apply(dt[,76:92],1,function(x){any(x< 5)}),]))
#下降
newSdwon21vs14<-length(row.names(dt[dt[,"S14_VS_S21(FDR)"] < 0.1 & dt[,"logFC(S21/S14)"] < -1 & !apply(dt[,57:63],1,function(x){any(x< 5)}),]))
newSdwon28vs14<-length(row.names(dt[dt[,"S14_VS_S28(FDR)"] < 0.1 & dt[,"logFC(S28/S14)"] < -1 & !apply(dt[,57:63],1,function(x){any(x< 5)}),]))
newSdown42vs14<-length(row.names(dt[dt[,"S14_VS_S42(FDR)"] < 0.1 & dt[,"logFC(S42/S14)"] < -1 & !apply(dt[,57:63],1,function(x){any(x< 5)}),]))

newSdwon28vs21<-length(row.names(dt[dt[,"S21_VS_S28(FDR)"] < 0.1 & dt[,"logFC(S28/S21)"] < -1 & !apply(dt[,64:68],1,function(x){any(x< 5)}),]))
newSdwon42vs21<-length(row.names(dt[dt[,"S21_VS_S42(FDR)"] < 0.1 & dt[,"logFC(S42/S21)"] < -1 & !apply(dt[,64:68],1,function(x){any(x< 5)}),]))
newSdown42vs28<-length(row.names(dt[dt[,"S28_VS_S42(FDR)"] < 0.1 & dt[,"logFC(S42/S28)"] < -1 & !apply(dt[,69:75],1,function(x){any(x< 5)}),]))

#提取差异基因
newSup21vs14<-as.data.frame(row.names(dt[dt[,"S14_VS_S21(FDR)"] < 0.1 & dt[,"logFC(S21/S14)"] > 1 & !apply(dt[,64:68],1,function(x){any(x< 5)}),]))
newSdwon21vs14<-as.data.frame(row.names(dt[dt[,"S14_VS_S21(FDR)"] < 0.1 & dt[,"logFC(S21/S14)"] < -1 & !apply(dt[,57:63],1,function(x){any(x< 5)}),]))
write_xlsx(x=newSup21vs14,path="C:/Users/唐国栋/Desktop/sup.xlsx")
write_xlsx(x=newSdwon21vs14,path="C:/Users/唐国栋/Desktop/sdown.xlsx")
