install_packages<-function(){ 
  metr_pkgs<-c("factoextra","FactoMineR","mixOmics","openxlsx","ggrepel","seqinr","readr","dplyr","stringr",'rmotifx',"ggseqlogo","ggplot2",'reshape2',"statnet","circlize","tibble","corrplot","pheatmap","psych","ComplexHeatmap","RColorBrewer","circlize","org.Hs.eg.db","clusterProfiler","readxl","limma","WebGestaltR","ggraph","igraph","tidyverse","RColorBrewer")
  list_installed<-installed.packages()
  new_pkgs<-subset(metr_pkgs, !(metr_pkgs %in% list_installed[, "Package"]))
  if(length(new_pkgs)!=0){
    #source("https://bioconductor.org/biocLite.R")
    options(BioC_mirror="https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
    BiocManager::install(new_pkgs, dependencies = TRUE, ask = FALSE)
    print(c(new_pkgs, " packages added..."))
  }
  if((length(new_pkgs)<1)){
    print("No new packages added...")
  }
  for(i in 1:length(metr_pkgs)){
    library(metr_pkgs[i],character.only = TRUE)
  }
}

install_packages()

dir.create("1.motif")
dir.create("2.glycan statistics")
dir.create("3.site statistics")
dir.create("4.Uniprot match")
dir.create("5.chord Diagram")
dir.create("6.heat map")

# read N glycan data (要把excel的日期转化成example:1/9/AAA)------------------------------------------------------

glyco_data<-read_tsv(dir(pattern = "txt$")[1])

glyco_data2<-index<-distinct(glyco_data,Proteins,ProSites)

# 1.motif -----------------------------------------------------------------

# fg.seqs
index$Proteins<-str_split(index$Proteins,";",n=2,simplify = T)[,1]
index$ProSites<-str_split(index$ProSites,";",n=2,simplify = T)[,1]

# fasta read

# fasta input
seq<-read.fasta(dir(pattern = "fasta$")[1],seqtype="AA",strip.desc=T)
annotation<-names(seq)
sequence<- getSequence(seq)

# get seq window

# sequence windows
index$ProSites<-as.numeric(index$ProSites)
index2<-data.frame()
for (i in 1:nrow(index)) {
  if (sum(annotation %in% index[i,1])>0) {
    index2[i,"index"]<-which(annotation %in% index[i,1])
  }else{
    index2[i,"index"]<-NA
  }
}
index3<-data.frame(index,index2)
seq_window<-apply(index3,1,function(x){
  proSite<-as.numeric(x[2])
  uplimt<-proSite+6
  downlimt<-proSite-6
  seq_length<-length(seq[[as.numeric(x[3])]])
  if (proSite>6) {
    if (uplimt>seq_length) {
      c(seq[[as.numeric(x[3])]][downlimt:seq_length],rep("X",uplimt-seq_length))%>%paste0(collapse = "")
    }else{
      seq[[as.numeric(x[3])]][downlimt:uplimt]%>%paste0(collapse = "")
    }
  }else{
    c(rep("X",13-6-proSite),seq[[as.numeric(x[3])]][1:uplimt])%>%paste0(collapse = "")
  }
})
index4<-data.frame(index3,SeqWindow=seq_window,stringsAsFactors = F)
fg.seqs = index4$SeqWindow
# pep_length<-nchar(index4$SeqWindow)
# table(pep_length)
write_lines(fg.seqs,"1.motif/seqWindows.txt")

# bg.seqs

seq_window_fasta<-lapply(sequence,function(x){
  proSite<-which(x=="N")
  seq_length<-length(x)
  seq_sum<-data.frame()
  for (i in proSite) {
    uplimt<-i+6
    downlimt<-i-6
    
    if (i>6) {
      if (uplimt>seq_length) {
        seq_sum[paste0("seq",i),1]<-c(x[downlimt:seq_length],rep("X",uplimt-seq_length))%>%paste0(collapse = "")
      }else{
        seq_sum[paste0("seq",i),1]<-x[downlimt:uplimt]%>%paste0(collapse = "")
      }
    }else{
      seq_sum[paste0("seq",i),1]<-c(rep("X",13-6-i),x[1:uplimt])%>%paste0(collapse = "")
    }
  }
  seq_sum
})

bg.seqs<-do.call(rbind,seq_window_fasta)%>%unlist
# table(nchar(bg.seqs[,1]))

# motif-x

# motif_logo

get_seqs<-function(){
  motif1 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([ST]{1})([A-Z]{4})",x=fg.seqs,value=T)
  motif2 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([C]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1)],value=T)
  motif3 =grep(pattern="([A-Z]{6})([N]{1})([G]{1})([A-Z]{5})"           ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2)],value=T)
  motif4 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([V]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3)],value=T)
  motif5 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([A]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4)],value=T)
  motif6 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([E]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif7 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([G]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif8 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([N]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif9 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([L]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif10=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([R]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif11=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([Q]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif12=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([D]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif13=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([I]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif14=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([K]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif15=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([F]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)

  seqs_aa<<-list(
    motif1,motif2,motif3,motif4,motif5,motif6,motif7,motif8,motif9,motif10, motif11,motif12,motif13,motif14,motif15,
    length=c(
      length(fg.seqs),
      length(fg.seqs[!fg.seqs %in% c(motif1)]),
      length(fg.seqs[!fg.seqs %in% c(motif1,motif2)]),
      length(fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3)]),
      length(fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4)]),
      rep(length(fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)]),10)
    )
  )

  motif1 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([ST]{1})([A-Z]{4})",x=bg.seqs,value=T)
  motif2 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([C]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1)],value=T)
  motif3 =grep(pattern="([A-Z]{6})([N]{1})([G]{1})([A-Z]{5})"           ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2)],value=T)
  motif4 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([V]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3)],value=T)
  motif5 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([A]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4)],value=T)
  motif6 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([E]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif7 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([G]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif8 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([N]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif9 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([L]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif10=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([R]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif11=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([Q]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif12=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([D]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif13=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([I]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif14=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([K]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif15=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([F]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)

  seqs_bg<<-list(
    motif1,motif2,motif3,motif4,motif5,motif6,motif7,motif8,motif9,motif10, motif11,motif12,motif13,motif14,motif15,
    length=c(
      length(bg.seqs),
      length(bg.seqs[!bg.seqs %in% c(motif1)]),
      length(bg.seqs[!bg.seqs %in% c(motif1,motif2)]),
      length(bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3)]),
      length(bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4)]),
      rep(length(bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)]),10)
    )
  )
}

get_seqs()

motif_result<-data.frame()
for (i in 1:(length(seqs_aa)-1)) {
  motif_result[i,"pvalue"]<-binom.test(length(seqs_aa[[i]]),seqs_aa[["length"]][i],length(seqs_bg[[i]])/seqs_bg[["length"]][i])%>%.[["p.value"]]
  motif_result[i,"counts"]<-length(seqs_aa[[i]])
  motif_result[i,"size"]<-seqs_aa[["length"]][i]
  motif_result[i,"bg_counts"]<-length(seqs_bg[[i]])
  motif_result[i,"bg_size"]<-seqs_bg[["length"]][i]
}
rownames(motif_result)<-c("NXST","NXC","NG","NXV","NXA","NXE","NXG","NXN","NXL","NXR","NXQ","NXD","NXI","NXK","NXF")
names(seqs_aa)[1:(length(seqs_aa)-1)]<-c("NXST","NXC","NG","NXV","NXA","NXE","NXG","NXN","NXL","NXR","NXQ","NXD","NXI","NXK","NXF")

for (i in names(seqs_aa)[1:(length(seqs_aa)-1)]) {
  # motif_result[[i]]<-motifx(seqs_aa[[i]], bg.seqs$V1, central.res = "N", min.seqs = min(length(seqs_aa[[i]])-3,20),
  #                      pval.cutoff = 1, verbose = T, perl.impl = F)
  ggseqlogo(seqs_aa[[i]],method="prob")
  ggsave(paste0("1.motif/seq_logo_",i,".svg"),dpi=600,device="svg",height=6,width=18)
}
# motif_result2<-do.call(rbind,motif_result)
# write.csv(motif_result,"1.motif/motif_others.csv")
write.csv(motif_result,"1.motif/motif.csv")

# others 与上面分析并列

get_seqs<-function(){
  motif1 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([ST]{1})([A-Z]{4})",x=fg.seqs,value=T)
  motif2 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([C]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1)],value=T)
  motif3 =grep(pattern="([A-Z]{6})([N]{1})([G]{1})([A-Z]{5})"           ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2)],value=T)
  motif4 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([V]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3)],value=T)
  motif5 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([A]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4)],value=T)
  motif6 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([E]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif7 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([G]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif8 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([N]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif9 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([L]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif10=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([R]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif11=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([Q]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif12=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([D]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif13=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([I]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif14=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([K]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif15=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([F]{1})([A-Z]{4})" ,x=fg.seqs[!fg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)

  seqs_aa<<-list(
    motif1,motif2,c(motif3,motif4,motif5,motif6,motif7,motif8,motif9,motif10,motif11,motif12,motif13,motif14,motif15),
    length=c(
      length(fg.seqs),
      length(fg.seqs[!fg.seqs %in% c(motif1)]),
      length(fg.seqs[!fg.seqs %in% c(motif1,motif2)])
    )
  )

  motif1 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([ST]{1})([A-Z]{4})",x=bg.seqs,value=T)
  motif2 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([C]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1)],value=T)
  motif3 =grep(pattern="([A-Z]{6})([N]{1})([G]{1})([A-Z]{5})"           ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2)],value=T)
  motif4 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([V]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3)],value=T)
  motif5 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([A]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4)],value=T)
  motif6 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([E]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif7 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([G]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif8 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([N]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif9 =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([L]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif10=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([R]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif11=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([Q]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif12=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([D]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif13=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([I]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif14=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([K]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)
  motif15=grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([F]{1})([A-Z]{4})" ,x=bg.seqs[!bg.seqs %in% c(motif1,motif2,motif3,motif4,motif5)],value=T)

  seqs_bg<<-list(
    motif1,motif2,c(motif3,motif4,motif5,motif6,motif7,motif8,motif9,motif10,motif11,motif12,motif13,motif14,motif15),
    length=c(
      length(bg.seqs),
      length(bg.seqs[!bg.seqs %in% c(motif1)]),
      length(bg.seqs[!bg.seqs %in% c(motif1,motif2)])
    )
  )
}

get_seqs()

motif_result<-data.frame()
for (i in 1:(length(seqs_aa)-1)) {
  motif_result[i,"pvalue"]<-binom.test(length(seqs_aa[[i]]),seqs_aa[["length"]][i],length(seqs_bg[[i]])/seqs_bg[["length"]][i])%>%.[["p.value"]]
  motif_result[i,"counts"]<-length(seqs_aa[[i]])
  motif_result[i,"size"]<-seqs_aa[["length"]][i]
  motif_result[i,"bg_counts"]<-length(seqs_bg[[i]])
  motif_result[i,"bg_size"]<-seqs_bg[["length"]][i]
}
rownames(motif_result)<-c("NXTS","NXC","others")

names(seqs_aa)[1:(length(seqs_aa)-1)]<-c("NXTS","NXC","others")

# motif_result<-motifx(fg.seqs, bg.seqs$V1, central.res = "N", min.seqs = max((min(lapply(seqs_aa,length)%>%unlist)-3),3),pval.cutoff = 1e-03, verbose = T, perl.impl =F)
# motif_result<-list()

# plot and csv 

for (i in names(seqs_aa)[1:(length(seqs_aa)-1)]) {
  # motif_result[[i]]<-motifx(seqs_aa[[i]], bg.seqs$V1, central.res = "N", min.seqs = min(length(seqs_aa[[i]])-3,20),
  #                      pval.cutoff = 1, verbose = T, perl.impl = F)
  ggseqlogo(seqs_aa[[i]],method="prob")
  ggsave(paste0("1.motif/seq_logo_",i,".svg"),dpi=600,device="svg",height=6,width=18)
}
# motif_result2<-do.call(rbind,motif_result)
# write.csv(motif_result,"1.motif/motif_others.csv")
write.csv(motif_result,"1.motif/motif_others.csv")

# 统计糖肽非糖肽N位点序列氨基酸频率

seq.filter<-read.fasta(dir(pattern = "filtered.fasta$")[1],seqtype="AA",strip.desc=T)
annotation.filter<-names(seq.filter)
sequence.filter<- getSequence(seq.filter)
seq_window_fasta_filter<-lapply(sequence.filter,function(x){
  proSite<-which(x=="N")
  seq_length<-length(x)
  seq_sum<-data.frame()
  for (i in proSite) {
    uplimt<-i+6
    downlimt<-i-6
    if (i>6) {
      if (uplimt>seq_length) {
        seq_sum[paste0("seq",i),1]<-c(x[downlimt:seq_length],rep("X",uplimt-seq_length))%>%paste0(collapse = "")
      }else{
        seq_sum[paste0("seq",i),1]<-x[downlimt:uplimt]%>%paste0(collapse = "")
      }
    }else{
      seq_sum[paste0("seq",i),1]<-c(rep("X",13-6-i),x[1:uplimt])%>%paste0(collapse = "")
    }
  }
  seq_sum
})

bg.seqs.filter<-do.call(rbind,seq_window_fasta_filter)%>%unlist%>%as.vector
motif_ST =grep(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([TS]{1})([A-Z]{4})",x=fg.seqs,value=T)
bg.seqs.filter<-bg.seqs.filter[!bg.seqs.filter %in% motif_ST]

form.frequence.table<-function(seq){
  seq.split<-str_split(seq,"",simplify = T)
  frequece.table<-apply(seq.split, 2, function(x){
    frequece.table<-table(x)%>%data.frame%>%column_to_rownames("x")
    frequece.table.percent<-(frequece.table*100/sum(frequece.table[,1]))%>%tibble::rownames_to_column()
  })
  
  for (i in 1:13) {
    frequece.table[[i]]<-frequece.table[[i]]%>%add_column(SiteNum=i)
  }
  
  merged.frequence<-do.call(rbind,frequece.table)%>%dcast(SiteNum~rowname,value.var = "Freq")
  
  merged.frequence[is.na(merged.frequence)]<-0
  merged.frequence
}

motif.ST.frequence<-form.frequence.table(motif_ST)
bg.seqs.filter.frequence<-form.frequence.table(bg.seqs.filter)

wb <- createWorkbook()
addWorksheet(wb, "GlycoSite_NXST")
addWorksheet(wb, "NonGlycoSite")
writeDataTable(wb, sheet = 1, motif.ST.frequence, keepNA=F)
writeDataTable(wb, sheet = 2, bg.seqs.filter.frequence, keepNA=F)
saveWorkbook(wb, "GlycoSite_Distribution.xlsx", overwrite = TRUE)

# Atypical 数据处理 
#1
#fg.seqs
glyco_data<-read_tsv("pGlyco-result-analysis-group-all.txt")
# colnames(glyco_data)[1:2]<-c("Proteins","ProSite")
index<-distinct(glyco_data,Proteins,ProSites)
index$Proteins<-lapply(str_split(index$Proteins,";"),function(x){
  x[length(x)]
})%>%unlist
index$ProSites<-lapply(str_split(index$ProSites,";"),function(x){
  x[length(x)]
})%>%unlist
# fasta input
seq<-read.fasta(dir(pattern = "fasta$")[1],seqtype="AA",strip.desc=T)
annotation<-names(seq)
sequence<- getSequence(seq)
# sequence windows
index$ProSites<-as.numeric(index$ProSites)
index<-na.omit(index)
index2<-data.frame()
for (i in 1:nrow(index)) {
  if (sum(annotation %in% index[i,1])>0) {
    index2[i,"index"]<-which(annotation %in% index[i,1])
  }else{
    index2[i,"index"]<-NA
  }
}
index3<-data.frame(index,index2)%>%na.omit
seq_window<-apply(index3,1,function(x){
  proSite<-as.numeric(x[2])
  uplimt<-proSite+6
  downlimt<-proSite-6
  seq_length<-length(seq[[as.numeric(x[3])]])
  if (proSite>6) {
    if (uplimt>seq_length) {
      c(seq[[as.numeric(x[3])]][downlimt:seq_length],rep("X",13-(uplimt-seq_length)))%>%paste0(collapse = "")
    }else{
      seq[[as.numeric(x[3])]][downlimt:uplimt]%>%paste0(collapse = "")
    }
  }else{
    c(rep("X",13-6-proSite),seq[[as.numeric(x[3])]][1:uplimt])%>%paste0(collapse = "")
  }
})
index4<-data.frame(index3,SeqWindow=seq_window,stringsAsFactors = F)
fg.seqs = index4$SeqWindow

# isNXST
glyco_data$Proteins<-lapply(str_split(glyco_data$Proteins,";"),function(x){
  x[length(x)]
})%>%unlist
glyco_data$ProSites<-lapply(str_split(glyco_data$ProSites,";"),function(x){
  x[length(x)]
})%>%unlist
glyco_data2<-merge(glyco_data,index4,by=c("Proteins","ProSites"))
glyco_data2["isNXST"]<-grepl(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([TS]{1})([A-Z]{4})",x=glyco_data2$SeqWindow)

openxlsx::write.xlsx(glyco_data2[glyco_data2$isNXST,],"pGlyco-result-analysis-group-all-NXST.xlsx")
openxlsx::write.xlsx(glyco_data2[!glyco_data2$isNXST,],"pGlyco-result-analysis-group-all-Atypical.xlsx")

#2
#fg.seqs
glyco_data<-read_tsv("Quant_result_pGlyco3rc3_results_Ntoall/pGlycoQuant.site.list")
colnames(glyco_data)[1:2]<-c("Proteins","ProSites")
index<-distinct(glyco_data,Proteins,ProSites)
index$Proteins<-lapply(str_split(index$Proteins,";"),function(x){
  x[length(x)]
})%>%unlist
index$ProSites<-lapply(str_split(index$ProSites,";"),function(x){
  x[length(x)]
})%>%unlist

# sequence windows
index$ProSites<-as.numeric(index$ProSites)
index<-na.omit(index)
index2<-data.frame()
for (i in 1:nrow(index)) {
  if (sum(annotation %in% index[i,1])>0) {
    index2[i,"index"]<-which(annotation %in% index[i,1])
  }else{
    index2[i,"index"]<-NA
  }
}
index3<-data.frame(index,index2)%>%na.omit
seq_window<-apply(index3,1,function(x){
  proSite<-as.numeric(x[2])
  uplimt<-proSite+6
  downlimt<-proSite-6
  seq_length<-length(seq[[as.numeric(x[3])]])
  if (proSite>6) {
    if (uplimt>seq_length) {
      c(seq[[as.numeric(x[3])]][downlimt:seq_length],rep("X",13-(uplimt-seq_length)))%>%paste0(collapse = "")
    }else{
      seq[[as.numeric(x[3])]][downlimt:uplimt]%>%paste0(collapse = "")
    }
  }else{
    c(rep("X",13-6-proSite),seq[[as.numeric(x[3])]][1:uplimt])%>%paste0(collapse = "")
  }
})
index4<-data.frame(index3,SeqWindow=seq_window,stringsAsFactors = F)
fg.seqs = index4$SeqWindow

# isNXST
glyco_data$Proteins<-lapply(str_split(glyco_data$Proteins,";"),function(x){
  x[length(x)]
})%>%unlist
glyco_data$ProSites<-lapply(str_split(glyco_data$ProSites,";"),function(x){
  x[length(x)]
})%>%unlist
glyco_data2<-merge(glyco_data,index4,by=c("Proteins","ProSites"))
glyco_data2["isNXST"]<-grepl(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([TS]{1})([A-Z]{4})",x=glyco_data2$SeqWindow)

wb <- createWorkbook()
addWorksheet(wb, "isNXST")
addWorksheet(wb, "noNXST")
writeDataTable(wb, sheet = 1, glyco_data2[glyco_data2$isNXST,], keepNA=F)
writeDataTable(wb, sheet = 2, glyco_data2[!glyco_data2$isNXST,], keepNA=F)
saveWorkbook(wb, "pGlycoQuant.site_atypical.xlsx", overwrite = TRUE)

#3
#fg.seqs
glyco_data<-read_csv("protein-site-glycan_normalized Log 2-sum_percentage intensity.csv")
colnames(glyco_data)[1:2]<-c("Proteins","ProSite")
index<-distinct(glyco_data,Proteins,ProSite)
index$Proteins<-lapply(str_split(index$Proteins,";"),function(x){
  x[length(x)]
})%>%unlist
index$ProSite<-lapply(str_split(index$ProSite,";"),function(x){
  x[length(x)]
})%>%unlist

# sequence windows
index$ProSite<-as.numeric(index$ProSite)
index<-na.omit(index)
index2<-data.frame()
for (i in 1:nrow(index)) {
  if (sum(annotation %in% index[i,1])>0) {
    index2[i,"index"]<-which(annotation %in% index[i,1])
  }else{
    index2[i,"index"]<-NA
  }
}
index3<-data.frame(index,index2)%>%na.omit
seq_window<-apply(index3,1,function(x){
  proSite<-as.numeric(x[2])
  uplimt<-proSite+6
  downlimt<-proSite-6
  seq_length<-length(seq[[as.numeric(x[3])]])
  if (proSite>6) {
    if (uplimt>seq_length) {
      c(seq[[as.numeric(x[3])]][downlimt:seq_length],rep("X",13-(uplimt-seq_length)))%>%paste0(collapse = "")
    }else{
      seq[[as.numeric(x[3])]][downlimt:uplimt]%>%paste0(collapse = "")
    }
  }else{
    c(rep("X",13-6-proSite),seq[[as.numeric(x[3])]][1:uplimt])%>%paste0(collapse = "")
  }
})
index4<-data.frame(index3,SeqWindow=seq_window,stringsAsFactors = F)
fg.seqs = index4$SeqWindow

# isNXST
glyco_data$Proteins<-lapply(str_split(glyco_data$Proteins,";"),function(x){
  x[length(x)]
})%>%unlist
glyco_data$ProSite<-lapply(str_split(glyco_data$ProSite,";"),function(x){
  x[length(x)]
})%>%unlist
glyco_data2<-merge(glyco_data,index4,by=c("Proteins","ProSite"))
glyco_data2["isNXST"]<-grepl(pattern="([A-Z]{6})([N]{1})([A-Z]{1})([TS]{1})([A-Z]{4})",x=glyco_data2$SeqWindow)

openxlsx::write.xlsx(glyco_data2[glyco_data2$isNXST,],"protein-site-glycan_normalized Log 2-sum_percentage intensity_atypical.xlsx")
openxlsx::write.xlsx(glyco_data2[!glyco_data2$isNXST,],"protein-site-glycan_normalized Log 2-sum_percentage intensity_NXST.xlsx")

# 2.statistics ------------------------------------------------------------

# protein-site-glycan

glyco_data3<-distinct(glyco_data,Proteins,ProSites,`Glycan(H,N,A,F,pH)`,.keep_all = T)

index_stat<-str_split(string=glyco_data3$`Glycan(H,N,A,F,pH)`,pattern=" ")

glyco_data3_split<-data.frame(glyco_data3[,c("Proteins","ProSites")],do.call(rbind,index_stat))

index_H<-lapply(index_stat,function(x){x[2]==2 & x[3]==0 & x[4]==0 & x[5]==0})%>%unlist
index_C<-lapply(index_stat,function(x){x[2]>2})%>%unlist
index_S<-lapply(index_stat,function(x){x[3]>0})%>%unlist
index_F<-lapply(index_stat,function(x){x[4]>0})%>%unlist
index_G<-lapply(index_stat,function(x){x[5]>0})%>%unlist

glyco_data3_split[index_H,"Higgmannose"]<-"Higgmannose"
glyco_data3_split[index_C,"Complex_Hybrid"]<-"Complex_Hybrid"
glyco_data3_split[index_S,"Sialylation"]<-"Sialylation"
glyco_data3_split[index_F,"Fucosylation"]<-"Fucosylation"
glyco_data3_split[index_G,"Glycan_phose"]<-"Glycan_phose"

# Glycan-phose protein-site-glycan

index_H2<-lapply(index_stat,function(x){x[2]==2 & x[3]==0 & x[4]==0 & x[5]>0})%>%unlist
index_C2<-lapply(index_stat,function(x){x[2]>2 & x[5]>0})%>%unlist
index_S2<-lapply(index_stat,function(x){x[3]>0 & x[5]>0})%>%unlist
index_F2<-lapply(index_stat,function(x){x[4]>0 & x[5]>0})%>%unlist

glyco_data3_split[index_H2,"Glycan_phose_filter_Higgmannose"]<-"Glycan_phose_filter_Higgmannose"
glyco_data3_split[index_C2,"Glycan_phose_filter_Complex_Hybrid"]<-"Glycan_phose_filter_Complex_Hybrid"
glyco_data3_split[index_S2,"Glycan_phose_filter_Sialylation"]<-"Glycan_phose_filter_Sialylation"
glyco_data3_split[index_F2,"Glycan_phose_filter_Fucosylation"]<-"Glycan_phose_filter_Fucosylation"

glyco_data3_dcast<-data.frame(dcast(glyco_data3_split,Proteins+ProSites~Higgmannose,value.var = 'Higgmannose')%>%.[-4],
                              dcast(glyco_data3_split,Proteins+ProSites~Complex_Hybrid,value.var = 'Complex_Hybrid')%>%.[3],
                              dcast(glyco_data3_split,Proteins+ProSites~Sialylation,value.var = 'Sialylation')%>%.[3],
                              dcast(glyco_data3_split,Proteins+ProSites~Fucosylation,value.var = 'Fucosylation')%>%.[3],
                              dcast(glyco_data3_split,Proteins+ProSites~Glycan_phose,value.var = 'Glycan_phose')%>%.[3],
                              dcast(glyco_data3_split,Proteins+ProSites~Glycan_phose_filter_Higgmannose,value.var = 'Glycan_phose_filter_Higgmannose')%>%.[3],
                              dcast(glyco_data3_split,Proteins+ProSites~Glycan_phose_filter_Complex_Hybrid,value.var = 'Glycan_phose_filter_Complex_Hybrid')%>%.[3],
                              dcast(glyco_data3_split,Proteins+ProSites~Glycan_phose_filter_Sialylation,value.var = 'Glycan_phose_filter_Sialylation')%>%.[3],
                              dcast(glyco_data3_split,Proteins+ProSites~Glycan_phose_filter_Fucosylation,value.var = 'Glycan_phose_filter_Fucosylation')%>%.[3])

glyco_data3_dcast[,10]<-0
colnames(glyco_data3_dcast)[10]<-c("Glycan_phose_filter_Sialylation")
glyco_data3_dcast[,7:11]<-0
colnames(glyco_data3_dcast)[7:11]<-c('Glycan_phose','Glycan_phose_filter_Higgmannose','Glycan_phose_filter_Complex_Hybrid',"Glycan_phose_filter_Sialylation",'Glycan_phose_filter_Fucosylation')

write_csv(glyco_data3_dcast,"2.glycan statistics/protein-site-glycan-summary.csv")
write_csv(glyco_data3_split,"2.glycan statistics/protein-site-glycan-processing.csv")
# CountTable1<-data.frame(Higgmannose=sum(index_H),
#                         Complex_Hybrid=sum(index_C),
#                         Sialylation=sum(index_S),
#                         Fucosylation=sum(index_F),
#                         Glycan_phose=sum(index_G))
# write_csv(CountTable1,"summary_protein-site-glycan.csv")
# CountTable2<-data.frame(Higgmannose=sum(index_H2),
#                         Complex_Hybrid=sum(index_C2),
#                         Sialylation=sum(index_S2),
#                         Fucosylation=sum(index_F2))
# write_csv(CountTable2,"Glycan-phose summary_protein-site-glycan.csv")


# 3.pie plot --------------------------------------------------------------

# glycans per site

gps<-table(glyco_data3[,c("Proteins","ProSites")])%>%data.frame%>%.[.[,3]>0,]

for (i in 1:nrow(gps)) {
  
  if (gps[i,"Freq"]==1) {
    
    gps[i,"glycans per glycosite"]<-"1 glycan"
    
  }
  
  if (gps[i,"Freq"]==2) {
    
    gps[i,"glycans per glycosite"]<-"2 glycan"
    
  }
  
  if (gps[i,"Freq"]==3) {
    
    gps[i,"glycans per glycosite"]<-"3 glycan"
    
  }
  
  if (gps[i,"Freq"]>=4&gps[i,"Freq"]<=10) {
    
    gps[i,"glycans per glycosite"]<-"4-10 glycan"
    
  }
  
  if (gps[i,"Freq"]>10) {
    
    gps[i,"glycans per glycosite"]<-">10 glycan"
    
  }
  
}

write_csv(gps,"3.site statistics/glycans per site.csv")

blank_theme <- theme_minimal()+
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    panel.border = element_blank(),
    panel.grid=element_blank(),
    axis.ticks = element_blank(),
    plot.title=element_text(size=14, face="bold")
  )

ggplot(data=gps, mapping=aes(x="",fill=`glycans per glycosite`))+
  geom_bar(stat="count",width=0.5,position='stack')+
  coord_polar("y", start=0)+blank_theme+
  geom_text(stat="count",aes(label = paste(..count..,"\n(",scales::percent(..count../nrow(gps)),")")), size=4, position=position_stack(vjust = 0.5))

ggsave("3.site statistics/glycans per glycosite.svg",dpi=600,device="svg",height=6,width=6)

# sites per protein

spg<-table(glyco_data2[,c("Proteins")])%>%data.frame%>%.[.[,2]>0,]

for (i in 1:nrow(spg)) {
  
  if (spg[i,"Freq"]==1) {
    
    spg[i,"sites per protein"]<-"1 site"
    
  }
  
  if (spg[i,"Freq"]==2) {
    
    spg[i,"sites per protein"]<-"2 site"
    
  }
  
  if (spg[i,"Freq"]==3) {
    
    spg[i,"sites per protein"]<-"3 site"
    
  }
  
  if (spg[i,"Freq"]==4) {
    
    spg[i,"sites per protein"]<-"4 site"
    
  }
  
  if (spg[i,"Freq"]>4) {
    
    spg[i,"sites per protein"]<-"5 and >5 site"
    
  }
  
}

write_csv(spg,"3.site statistics/sites per protein.csv")

ggplot(data=spg, mapping=aes(x="",fill=`sites per protein`))+
  geom_bar(stat="count",width=0.5,position='stack')+
  coord_polar("y", start=0)+blank_theme+
  geom_text(stat="count",aes(label = paste0(..count..,"\n(",scales::percent(..count../nrow(spg)),")")), size=3, position=position_stack(vjust = 0.5))

ggsave("3.site statistics/sites per protein.svg",dpi=600,device="svg",height=8,width=8)


# 4.uniprot recodered N site ----------------------------------------------

# read uniprot protein source

Uniprot_Nsite<-read_tsv("uniprot_Glycoprotein.tab")

Uniprot_Nsite2<-list()

for (i in Uniprot_Nsite$Entry) {
  
  evidence_data<-Uniprot_Nsite[Uniprot_Nsite$Entry==i,"Glycosylation"]%>%str_split(pattern=";")%>%unlist
  
  evidence_index=evidence_data%>%grep(pattern = "CARBOHYD")+2
  
  if (length(evidence_index)>0) {
    
    for (j in evidence_index) {
      
      if (!is.na(evidence_data[j])) {
        
        if (evidence_data[j]==" Partial\"" | evidence_data[j]==" partial\"") {
          
          evidence_index[which(evidence_index==j)]<-j+1
          
        }
        
      }
      
    }
    
    Uniprot_Nsite2[[i]]<-data.frame(site=Uniprot_Nsite[Uniprot_Nsite$Entry==i,"Glycosylation"]%>%str_split(pattern=";")%>%unlist%>%grep(pattern = "CARBOHYD",value = T)%>%str_extract_all(pattern="([0-9]+)$",simplify = T),
                                    evidence=str_split(Uniprot_Nsite[Uniprot_Nsite$Entry==i,"Glycosylation"],pattern=";")%>%unlist%>%.[evidence_index])
  }else{
    
    Uniprot_Nsite2[[i]]<-""
    
  }
  
}

# analysis

# match uniprot

prosite_data<-glyco_data2

for (i in 1:nrow(prosite_data)) {
  
  name<-str_extract_all(prosite_data$Proteins[i],"\\|([A-Z0-9]+)\\|")%>%str_extract_all("[A-Z0-9]+")%>%unlist
  
  eco<-vector()
  
  for (j in name) {
    
    site<-prosite_data[i,"ProSites"]%>%str_split('/')%>%unlist%>%.[which(name==j)]
    
    if (length(Uniprot_Nsite2[j][[1]])>1) {
      
      if (as.numeric(site) %in% (Uniprot_Nsite2[j][[1]]$site)) {
        
        eco[j]<-Uniprot_Nsite2[j][[1]]$evidence%>%str_extract_all("[0-9]+")%>%do.call(rbind,.)%>%.[,1]%>%.[which(Uniprot_Nsite2[j][[1]]$site==site)]
        
      }else{
        
        eco[j]<-"NA"
        
      }
      
    }else{
      
      eco[j]<-"NA"
      
    }
    
  }
  
  prosite_data[i,"ECO"]<-paste(eco,collapse = ";")
  
  if (((eco %in% "0000269")%>%sum)>0) {
    
    prosite_data[i,"resource"]<-"Published"
    
  }else{
    
    if (((eco %in% "0000250")%>%sum)>0) {
      
      prosite_data[i,"resource"]<-"By Similarity"
      
    }
    
    if (((eco %in% c("0000312","0000313","0000244","0000213"))%>%sum)>0) {
      
      prosite_data[i,"resource"]<-"Imported"
      
    }
    
    if (((eco %in% c("0000255","0000256","0000259"))%>%sum)>0) {
      
      prosite_data[i,"resource"]<-"Sequence Analysis"
      
    }
    
  }
  
}

prosite_data[is.na(prosite_data$resource),"resource"]<-"Not in Uniprot"

write_csv(prosite_data,"4.Uniprot match/Uniprot report site.csv")

ggplot(data=prosite_data, mapping=aes(x="",fill=`resource`))+
  geom_bar(stat="count",position='stack')+
  # scale_fill_manual(values=c("Described in UniProt" = "#003399", "Not in Uniprot" = "#6699FF"))+
  labs(x="Localized N-glycosites")+
  theme_classic()+geom_text(aes(label=..count..),stat="count",position=position_stack(0.5),colour="black")

ggsave("4.Uniprot match/Uniprot report site.svg",dpi=600,device="svg",height=8,width=6)


# 5.Hierarchical Edge Bundling --------------------------------------------

glyco_data3<-distinct(glyco_data,Proteins,ProSites,`Glycan(H,N,A,F,pH)`)

index_stat2<-str_split(string=glyco_data3$`Glycan(H,N,A,F,pH)`,pattern=" ",simplify = T)

glyco_data3[index_H,"Groups"]<-"Higgmannose"
glyco_data3[index_H2,"Groups"]<-"Higgmannose_phose"
glyco_data3[index_C,"Groups"]<-"Complex/Hybrid"
glyco_data3[index_S,"Groups"]<-"Sialylation"
glyco_data3[index_F,"Groups"]<-"Fucosylation"
# glyco_data3[index_G,"Groups"]<-"Glycan_phose"

glyco_data3[index_H,"Glycan"]<-paste0("Hex(",index_stat2[index_H,1],")HexNAc(",index_stat2[index_H,2],")")
glyco_data3[index_H2,"Glycan"]<-paste0("Hex(",index_stat2[index_H2,1],")HexNAc(",index_stat2[index_H2,2],")Phospho(",index_stat2[index_H2,5],")")
glyco_data3[index_C,"Glycan"]<-paste0("Hex(",index_stat2[index_C,1],")HexNAc(",index_stat2[index_C,2],")")
glyco_data3[index_S,"Glycan"]<-paste0("Hex(",index_stat2[index_S,1],")HexNAc(",index_stat2[index_S,2],")NeuAc(",index_stat2[index_S,3],")")
glyco_data3[index_F,"Glycan"]<-paste0("Hex(",index_stat2[index_F,1],")HexNAc(",index_stat2[index_F,2],")NeuAc(",index_stat2[index_F,3],")Fuc(",index_stat2[index_F,4],")")
# glyco_data3[index_G,"Glycan"]<-paste0("Hex(",index_stat2[index_G,1],")HexNAc(",index_stat2[index_G,2],")NeuAc(",index_stat2[index_G,3],")Fuc(",index_stat2[index_G,4],")Phospho(",index_stat2[index_G,5],")")

# glyco_data3<-distinct(glyco_data3,Proteins,Groups,Glycan)

for (i in 1:nrow(glyco_data3)) {
  
  glyco_data3[i,"Sites_Per_Protein"]<-spg[which(spg$Var1 %in% glyco_data3$Proteins[i]),3]
  
  glyco_data3[i,"Sites_Per_Protein2"]<-paste(spg[which(spg$Var1 %in% glyco_data3$Proteins[i]),3],glyco_data3[i,"Proteins"])
  
}

glyco_data4<-glyco_data3<-arrange(glyco_data3,Sites_Per_Protein,Groups)

# Hierarchical Edge Bundling plot

# glyco_data4$Proteins<-sapply(1:nrow(glyco_data4),function(i){
# 
#   paste0("protein_",str_extract(glyco_data4$Sites_Per_Protein[i],"[0-9]"),"_",match(glyco_data4$Proteins[i],unique(glyco_data4$Proteins)))
# 
# })

# glyco_data4$Glycan<-sapply(1:nrow(glyco_data4),function(i){
#   
#   paste0("Glycan_",match(glyco_data4$Glycan[i],unique(glyco_data4$Glycan)))
#   
# })

connect <- edges <- glyco_data3 %>% group_by(Proteins,Groups,Glycan,Sites_Per_Protein) %>% dplyr::count(Proteins)%>%dplyr::rename(to=Proteins,from=Glycan)%>%arrange(Sites_Per_Protein,Groups,from)

edges<-rbind(edges[c("Groups","from")]%>%dplyr::rename(from=Groups,to=from),
             edges[c("Sites_Per_Protein","to")]%>%dplyr::rename(from=Sites_Per_Protein,to=to))

dd_groups<-c(unique(glyco_data3$Groups),unique(glyco_data3$Sites_Per_Protein))

edges2<-data.frame(from=rep("origin",length(dd_groups)),to=dd_groups,stringsAsFactors = F)

edges<-rbind(edges2,as.data.frame(edges))

edges[,c(1,2)]<- lapply(edges[,c(1,2)],as.factor)

vertices <- rbind(data.frame(name=dd_groups,value=1,group="origin",size=0,stringsAsFactors = F),
                  distinct(as.data.frame(connect),name=to,value=n,group=Sites_Per_Protein,size=1)%>%arrange(group),
                  distinct(as.data.frame(connect),name=from,value=n,group=Groups,size=4)%>%arrange(group)) %>% 
  distinct(name,.keep_all=T)

vertices["group2"]<-str_replace_all(vertices$group,"_phose","")

vertices[nrow(vertices)+1,]<-c("origin",NA,NA,NA,NA)

# vertices<-rbind(vertices[nrow(vertices)+1,],vertices[271:275,],vertices[1:270,])%>%remove_rownames()

vertices[,c(1,3,5)]<- lapply(vertices[,c(1,3,5)],as.factor)

vertices[,c(2,4)]<-lapply(vertices[,c(2,4)],as.factor)

vertices<-rbind(vertices[nrow(vertices),],vertices[1:nrow(vertices)-1,])%>%remove_rownames()

# adjust

vertices_blank1<-data.frame(name=paste0("Blank_",1:250),value=0,group="Blank1",group2="Blank1")

vertices_blank2<-data.frame(name=paste0("Zlank_",251:500),value=0,group="Zlank2",group2="Zlank2")

vertices<-rbind(vertices[1:779,],vertices_blank1,vertices[780:922,],vertices_blank2)%>%remove_rownames()

vertices<-vertices %>% add_row(name="Blank1",value=1,group="origin",group2="origin",.before = 2 )

vertices<-vertices %>% add_row(name="Zlank2",value=1,group="origin",group2="origin",.before = 7 )

edges<-edges %>% add_row(from="origin",to="Blank1",.before = 1 )

edges<-edges %>% add_row(from="origin",to="Zlank2",.before = 6 )

vertices<-vertices[-c(6:10),]%>%remove_rownames()

edges<-edges[-c(5:9),]%>%remove_rownames()

# Create a graph object
mygraph <- igraph::graph_from_data_frame(d=edges, vertices=vertices )

# The connection object must refer to the ids of the leaves:
from  <-  match( connect$from, vertices$name)

to  <-  match( connect$to, vertices$name)

png("Hierarchical Edge Bundling Annotation2.png",width = 1000,height = 900)

ggraph(mygraph, layout = 'dendrogram', circular = T) + 
  geom_conn_bundle(data = get_con(from = from, to = to), alpha=0.2, width=0.1, aes(colour=group),tension=0.8,show.legend=F) +
  # scale_edge_colour_manual(values= brewer.pal(10,"Paired")) +
  # scale_edge_colour_distiller(palette = "RdPu") +
  scale_edge_colour_manual(values= c("#FFCC33","#644AD8","#FF0D00","#FF6600")) +
  # scale_edge_colour_manual(values= c("#FF7800","#ABF000","#FF0D00","#FFFF33","#644AD8")) +
  # geom_node_text(aes(x = x*1.15, y=y*1.15, filter = leaf, label=name, colour=group2), size=2, alpha=1) +
  geom_node_point(aes(x = x*1.07, y=y*1.07, colour=group2, filter = leaf,size=size)) +
  # scale_colour_manual(values= brewer.pal(9,"Paired")) +
  scale_colour_manual(values= c("#D8FA3F","#62E200","#33CC33","#62AA2A","#006600",
                                "#FFCC33","#644AD8","#FF0D00","#FF6600")) +
  # scale_colour_manual(values= c("#33CC33","#62E200","#62AA2A", "#D8FA3F","#00FF99",
  #                               "#FFFFFF",
  #                               "#FF7800","#FF9966","#FF0D00","#FFFFFF","#644AD8",
  #                               "#FFFFFF")) +
  # scale_size_continuous(range = c(0.1,10) ) +
  theme_void()
  # theme(legend.position="bottom")
  # expand_limits(x = c(-1.3, 1.3), y = c(-1.3, 1.3))

dev.off()

svg("Hierarchical Edge Bundling.svg")

ggraph(mygraph, layout = 'partition', circular = F) + 
  geom_conn_bundle(data = get_con(from = from, to = to), alpha=0.2, width=0.9, aes(colour=group,size=..index..)) +
  # scale_edge_colour_manual(values= brewer.pal(10,"Paired")) +
  scale_edge_colour_manual(values= c("#FF7800","#ABF000","#FF0D00","#644AD8")) +
  # scale_edge_colour_manual(values= c("#FF7800","#ABF000","#FF0D00","#FFFF33","#644AD8")) +
  # geom_node_text(aes(x = x*1.15, y=y*1.15, filter = leaf, label=name, colour=group2), size=2, alpha=1) +
  geom_node_point(aes(x = x*1.07, y=y*1.07,colour=group2, alpha=1)) +
  # scale_colour_manual(values= brewer.pal(10,"Paired")) +
  scale_colour_manual(values= c("#33CC33","#62E200","#62AA2A", "#D8FA3F","#00FF99",
                                "#FF7800","#FF0D00","#ABF000","#CCCCCC","#644AD8")) +
  scale_size_continuous(range = c(0.1,10) ) +
  theme_void()+
  theme(
    legend.position="none",
    plot.margin=unit(c(0,0,0,0),"cm"),
  ) +
  expand_limits(x = c(-1.3, 1.3), y = c(-1.3, 1.3))

dev.off()

# circos

circos_data<-dcast(glyco_data3,Glycan~`Sites_Per_Protein2`,value.var = 'Sites_Per_Protein2')

criteria<-distinct(glyco_data3,Groups,Glycan,.keep_all = F)

circos_data2<-circos_data[match(criteria$Glycan,circos_data$Glycan),]

circos_data2[,-1][circos_data2[,-1]>1]<-1

write_csv(circos_data2,"5.chord Diagram/circos_data.csv")

# circos plot

circos_data2<-circos_data2 %>% remove_rownames %>% tibble::column_to_rownames("Glycan") %>% as.matrix

gridColGroups<-table(criteria$Groups) %>% as.data.frame

gridCol2<-c(rep("#FF7800",gridColGroups[which(gridColGroups$Var1=="Complex/Hybrid"),2]),
            rep("#FF0D00",gridColGroups[which(gridColGroups$Var1=="Fucosylation"),2]),
            rep("#ABF000",gridColGroups[which(gridColGroups$Var1=="Higgmannose"),2]),
            rep("#ABF000",ifelse(sum(gridColGroups$Var1=="Higgmannose_phose")==0,0,gridColGroups[which(gridColGroups$Var1=="Higgmannose_phose"),2])),
            rep("#644AD8",gridColGroups[which(gridColGroups$Var1=="Sialylation"),2]))

grid.col = NULL

grid.col[colnames(circos_data2)] = c("#33CC33","#62E200","#62AA2A", "#D8FA3F","#00FF99")

grid.col[rownames(circos_data2)] = gridCol2

col_mat<-circos_data2

gridCol3<-c(rep("#FF7800",gridColGroups[which(gridColGroups$Var1=="Complex/Hybrid"),2]),rep("#FF0D00",gridColGroups[which(gridColGroups$Var1=="Fucosylation"),2]),rep("#ABF000",gridColGroups[which(gridColGroups$Var1=="Higgmannose"),2]),rep("#FFFD00",ifelse(sum(gridColGroups$Var1=="Higgmannose_phose")==0,0,gridColGroups[which(gridColGroups$Var1=="Higgmannose_phose"),2])),rep("#644AD8",gridColGroups[which(gridColGroups$Var1=="Sialylation"),2]))

col_mat[1:nrow(col_mat),]<- gridCol3

svg("5.chord Diagram/circos.svg")

# 设置间距
circos.par(gap.after = c(rep(0, nrow(circos_data2) - 1), 10, rep(0, ncol(circos_data2) - 1), 10))
circos.par(clock.wise =F)
circos.par(start.degree = 5)
chordDiagram(circos_data2,
             directional = F,
             # diffHeight = 0.06,
             grid.col = grid.col,
             col = col_mat,
             # 控制注释
             annotationTrack = 'grid',
             # annotationTrack = c('grid','name'),
             preAllocateTracks=list(track.height = 0.4),
             transparency = 0.3)

dev.off()

circos.clear()

svg("5.chord Diagram/circos_annotation.svg")

# 设置间距
circos.par(gap.after = c(rep(0, nrow(circos_data2) - 1), 10, rep(0, ncol(circos_data2) - 1), 10))
circos.par(clock.wise =F)
circos.par(start.degree = 5)
chordDiagram(circos_data2,
             directional = F,
             # diffHeight = 0.06,
             grid.col = grid.col,
             col = col_mat,
             annotationTrack = 'grid',
             preAllocateTracks=list(track.height = 0.4),
             transparency = 0.3)
# 加竖文字
circos.trackPlotRegion(track.index=1,panel.fun=function(x,y) {
  xlim = get.cell.meta.data("xlim")
  ylim = get.cell.meta.data("ylim")
  sector.name=get.cell.meta.data("sector.index")
  circos.text(mean(xlim), ylim[1], sector.name,facing="clockwise",
              niceFacing=TRUE,adj=c(0,0.5), cex = 0.75)
  # 刻度
  # circos.axis(h = "top", labels.cex = 0.5, major.tick.percentage = 0.2, sector.index = sector.name, track.index = 2)
},bg.border=NA)

dev.off()

circos.clear()

# 6.glycan co-occurrence heat map -----------------------------------------

glyco_data3<-distinct(glyco_data,Proteins,ProSites,`Glycan(H,N,A,F,pH)`)%>%as.data.frame

prositesCo<-paste(gps[which(gps$Freq>1),1],gps[which(gps$Freq>1),2])

prosites<-paste(glyco_data3$Proteins,glyco_data3$ProSites)

glycoOccur<-glyco_data3[which(prosites %in% prositesCo),]

index_stat<-str_split(string=glycoOccur$`Glycan(H,N,A,F,pH)`,pattern=" ")
index_stat2<-str_split(string=glycoOccur$`Glycan(H,N,A,F,pH)`,pattern=" ",simplify = T)

index_H<-lapply(index_stat,function(x){x[2]==2 & x[3]==0 & x[4]==0 & x[5]==0})%>%unlist
index_C<-lapply(index_stat,function(x){x[2]>2})%>%unlist
index_S<-lapply(index_stat,function(x){x[3]>0})%>%unlist
index_F<-lapply(index_stat,function(x){x[4]>0})%>%unlist
index_G<-lapply(index_stat,function(x){x[5]>0})%>%unlist

glycoOccur[index_H,"Groups"]<-"Higgmannose"
glycoOccur[index_C,"Groups"]<-"Complex/Hybrid"
glycoOccur[index_S,"Groups"]<-"Sialylation"
glycoOccur[index_F,"Groups"]<-"Fucosylation"
glycoOccur[index_G,"Groups"]<-"Glycan_phose"

glycoOccur[index_H,"Glycan"]<-paste0("Hex(",index_stat2[index_H,1],")HexNAc(",index_stat2[index_H,2],")")
glycoOccur[index_C,"Glycan"]<-paste0("Hex(",index_stat2[index_C,1],")HexNAc(",index_stat2[index_C,2],")")
glycoOccur[index_S,"Glycan"]<-paste0("Hex(",index_stat2[index_S,1],")HexNAc(",index_stat2[index_S,2],")NeuAc(",index_stat2[index_S,3],")")
glycoOccur[index_F,"Glycan"]<-paste0("Hex(",index_stat2[index_F,1],")HexNAc(",index_stat2[index_F,2],")NeuAc(",index_stat2[index_F,3],")Fuc(",index_stat2[index_F,4],")")
glycoOccur[index_G,"Glycan"]<-paste0("Hex(",index_stat2[index_G,1],")HexNAc(",index_stat2[index_G,2],")NeuAc(",index_stat2[index_G,3],")Fuc(",index_stat2[index_G,4],")Phospho(",index_stat2[index_G,5],")")

glycoOccur<-na.omit(glycoOccur)

# glycansOrder<-match(c(rep("Higgmannose",sum(glycoOccur$Groups=="Higgmannose")),rep("Complex_Hybrid",sum(glycoOccur$Groups=="Complex_Hybrid")),rep("Sialylation",sum(glycoOccur$Groups=="Sialylation")),rep("Fucosylation",sum(glycoOccur$Groups=="Fucosylation")),rep("Glycan_phose",sum(glycoOccur$Groups=="Glycan_phose"))),glycoOccur$Groups)

glycoOccur<-glycoOccur[order(glycoOccur[,4],decreasing = F),]

glycansGroups<-distinct(glycoOccur,Groups,Glycan)%>%.[1]%>%unlist

glycans<-unique(glycoOccur$Glycan)

glycoOccur2<-lapply(1:length(glycans), function(i){
  
  data.frame("Glycan_x"=glycans[i],
             "Glycan_y"=glycans,
             "Freq"=0)
  
})

glycoOccur3<-do.call(rbind,glycoOccur2)

for (k in unique(paste(glycoOccur$Proteins,glycoOccur$ProSites))) {
  
  protein<-str_split(k," ",simplify = T)%>%.[1]
  
  sites<-str_split(k," ",simplify = T)%>%.[2]
  
  xxx<-glycoOccur[which(glycoOccur$Proteins==protein & glycoOccur$ProSites==sites),"Glycan"]
  
  for (i in glycans) {
    
    for (j in glycans) {
      
      if ((i %in% xxx) & (j %in% xxx)) {
        
        yyy<-which(glycoOccur3$Glycan_x==i & glycoOccur3$Glycan_y==j)
        
        glycoOccur3[yyy,"Freq"]<-glycoOccur3[yyy,"Freq"]+1
        
      }
      
    }
    
  }
  
}

co_occurrence2<-dcast(glycoOccur3,Glycan_x~Glycan_y,sum,value.var = "Freq")

co_occurrence2$Glycan_x<-as.character(co_occurrence2$Glycan_x)

coOccurIndex<-match(co_occurrence2$Glycan_x,colnames(co_occurrence2)[-1])

co_occurrence3<-cbind(co_occurrence2["Glycan_x"],co_occurrence2[,(coOccurIndex+1)])

co_occurrence3<-tibble::column_to_rownames(co_occurrence3,"Glycan_x")

diag(co_occurrence3) <- 0

write.csv(co_occurrence3,'6.heat map/heatmap.csv')

co_occurrence3[upper.tri(co_occurrence3)] <- NA

co_occurrence3['groups']<-glycansGroups

#heatmap plot

col = list(df = c("Higgmannose" = "#009933", "Glycan_phose" = "#FF9900", "Fucosylation" = "#CC0000", "Complex/Hybrid" = "#FFCC33", "Sialylation" = "#3333FF"),
           "Number of Co_occurrences"=colorRamp2(c(0, 5,10, 15,20), brewer.pal(n=5, name="Blues")))

annotation1 = HeatmapAnnotation(df=co_occurrence3$groups,col=col)

annotation2 = rowAnnotation(df=co_occurrence3$groups,annotation_legend_param=NULL,show_legend = F,col=col)

svg("6.heat map/heatmap.svg",width=10)

Heatmap(co_occurrence3[,-ncol(co_occurrence3)], 
        na_col="white",
        name = "Number of Co_occurrences", 
        # col = colorRamp2(c(0,10, 20), c("#99CCFF","#FFFF33","#CC0000")),
        col = colorRamp2(c(0, 5,10, 15,20), brewer.pal(n=5, name="Blues")),
        cluster_rows = F,cluster_columns = F,show_row_names = F,show_column_names = F,
        heatmap_legend_param = list(legend_height=unit(6,"cm"),
                                    legend_width =unit(4,"cm"),
                                    legend_direction="horizontal",
                                    grid_height = unit(5, "mm"),
                                    labels=c(0,5,10,15,">20")),
        bottom_annotation = annotation1,left_annotation = annotation2)

dev.off()


pdf("6.heat map/heatmap.pdf",width=10)

Heatmap(co_occurrence3[,-ncol(co_occurrence3)], 
        na_col="white",
        name = "Number of Co_occurrences", 
        # col = colorRamp2(c(0,10, 20), c("#99CCFF","#FFFF33","#CC0000")),
        col = colorRamp2(c(0, 5,10, 15,20), brewer.pal(n=5, name="Blues")),
        cluster_rows = F,cluster_columns = F,show_row_names = F,show_column_names = F,
        heatmap_legend_param = list(legend_height=unit(6,"cm"),
                                    legend_width =unit(4,"cm"),
                                    legend_direction="horizontal",
                                    grid_height = unit(5, "mm"),
                                    labels=c(0,5,10,15,">20")),
        bottom_annotation = annotation1,left_annotation = annotation2)

dev.off()

png("6.heat map/heatmap.png",width=1000,height = 800)

Heatmap(co_occurrence3[,-ncol(co_occurrence3)], 
        na_col="white",
        name = "Number of Co_occurrences", 
        # col = colorRamp2(c(0,10, 20), c("#99CCFF","#FFFF33","#CC0000")),
        col = colorRamp2(c(0, 5,10, 15,20), brewer.pal(n=5, name="Blues")),
        cluster_rows = F,cluster_columns = F,show_row_names = F,show_column_names = F,
        heatmap_legend_param = list(legend_height=unit(6,"cm"),
                                    legend_width =unit(4,"cm"),
                                    legend_direction="horizontal",
                                    grid_height = unit(5, "mm"),
                                    labels=c(0,5,10,15,">20")),
        bottom_annotation = annotation1,left_annotation = annotation2)

dev.off()
