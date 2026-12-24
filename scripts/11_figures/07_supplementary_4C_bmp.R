#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))
input <- 'work/PROJECT314_BMP_CORRECTED_URINE_20261221/BMP_LEDD_COMPARISON.csv'
output <- 'work/PROJECT314_SUPPLEMENTARY_FIGURE4C_BMP.png'
d <- subset(read.csv(input, check.names=FALSE), Population == 'All_LRRK2_carriers')
proteins <- c('ITGB2','TLR3','GPNMB','GPX1','TMEM106A','PRL','CHIT1','OLR1','DDC','IFI30','MMP12')
bmp <- c('total di-18:1-BMP','total di-22:6-BMP',"2,2' di-22:6-BMP")
stopifnot(nrow(d)==33, !anyDuplicated(d[c('Protein','BMP')]), setequal(d$Protein,proteins),setequal(d$BMP,bmp))
models <- c('A   Age, sex and PD status','B   Additional LEDD adjustment')
a <- data.frame(Protein=d$Protein,BMP=d$BMP,Model=models[1],rho=d$Original_Partial_Spearman_rho,FDR=d$Original_Spearman_BH_FDR)
b <- data.frame(Protein=d$Protein,BMP=d$BMP,Model=models[2],rho=d$LEDD_Partial_Spearman_rho,FDR=d$LEDD_Spearman_BH_FDR)
z <- a
stopifnot(all(is.finite(z$rho)),all(is.finite(z$FDR)),all(abs(z$rho)<=1))
z$Protein <- factor(z$Protein, levels=proteins)
z$BMP <- factor(z$BMP, levels=rev(bmp))
z$Model <- factor(z$Model, levels=models)
z$label <- sprintf('%.2f%s',z$rho,ifelse(z$FDR<0.05,'*',''))
p <- ggplot(z,aes(Protein,BMP,fill=rho)) +
  geom_tile(colour='white',linewidth=0.8,width=.98,height=.98) +
  geom_text(aes(label=label),fontface='plain',size=3.7,color='#202020') +
  scale_fill_gradient2(low='#2166AC',mid='white',high='#B2182B',limits=c(-1,1),breaks=c(-1,-.5,0,.5,1),name='Partial Spearman rho') +
  scale_x_discrete(position='top',expand=expansion(mult=0)) +
  scale_y_discrete(expand=expansion(mult=0),labels=c('total di-18:1-BMP'='Total di-18:1-BMP','total di-22:6-BMP'='Total di-22:6-BMP',"2,2' di-22:6-BMP"='2,2\u2032-di-22:6-BMP')) +
  labs(x=NULL,y=NULL,tag='C',title='Urinary BMP correlations',subtitle='Adjusted for age, sex and clinical PD status',caption='* BH-FDR < 0.05') +
  theme_minimal(base_family='Arial',base_size=12) +
  theme(panel.grid=element_blank(),axis.text.x=element_text(face='bold',size=10,colour='black',margin=margin(b=5)),axis.text.y=element_text(size=11,colour='black',margin=margin(r=7)),axis.ticks=element_blank(),strip.text=element_text(hjust=0,face='bold',size=12,margin=margin(t=9,b=8)),panel.spacing=unit(6,'mm'),legend.position='bottom',legend.title=element_text(size=11),legend.text=element_text(size=10),plot.caption=element_text(size=10,hjust=1),plot.title=element_text(face='bold',size=12,margin=margin(b=3)),plot.subtitle=element_text(size=10,colour='#555555',margin=margin(b=8)),plot.title.position='panel',plot.tag=element_text(face='bold',size=17),plot.tag.position=c(0.005,0.995),plot.margin=margin(10,16,8,12)) +
  guides(fill=guide_colourbar(direction='horizontal',title.position='top',title.hjust=.5,barwidth=unit(135,'mm'),barheight=unit(3.2,'mm'),frame.colour='#555555',ticks.colour='#555555'))
ggsave(output,p,width=10,height=3.15,units='in',dpi=300,bg='white',device=ragg::agg_png)
cat(output,'\n')
