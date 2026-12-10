suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

SCRIPT_DIR <- local({
  script_name <- "09_figure2.R"
  sourced_files <- unlist(lapply(rev(sys.frames()), function(frame) frame$ofile))
  args <- commandArgs(trailingOnly=FALSE)
  command_file <- sub("^--file=", "", grep("^--file=", args, value=TRUE))
  candidates <- c(sourced_files, command_file)
  candidates <- candidates[basename(candidates) == script_name & file.exists(candidates)]
  if (!length(candidates) && requireNamespace("rstudioapi", quietly=TRUE) &&
      rstudioapi::isAvailable()) {
    active_file <- tryCatch(rstudioapi::getActiveDocumentContext()$path,
                            error=function(e) "")
    if (basename(active_file) == script_name && file.exists(active_file)) {
      candidates <- active_file
    }
  }
  if (!length(candidates) && file.exists(script_name)) candidates <- script_name
  dirname(normalizePath(candidates[1L], mustWork=TRUE))
})
INPUT_SAME <- file.path(SCRIPT_DIR, 'APIM_DIABETES_SAMEWAVE_6EXPOSURES_SES_BETA_OR',
                        '01B_SameWave_6Exposure_APIM_OR.csv')
INPUT_LONG <- file.path(SCRIPT_DIR, 'APIM_DIABETES_LONGRANGE_WAVE0_TO_LAST_6EXPOSURES_SES_BETA_OR',
                        '01B_LongRange_6Exposure_APIM_OR.csv')
OUTPUT_DIR <- file.path(SCRIPT_DIR, 'APIM_DIABETES_INTEGRATED_NC_FIGURE')

dir.create(OUTPUT_DIR, recursive=TRUE, showWarnings=FALSE)

EFFECTS <- c('Hactor','Wactor','H-W','W-H')
EXPOSURES <- c('depress','sleep','loneliness','lifesat','socialpart','gactx')
COUNTRIES <- c('SHARE','HRS','ELSA','MHAS','UKB','CHARLS')
COUNTRY_LABEL <- c(SHARE='Europe (SHARE)', HRS='USA (HRS)',
                   ELSA='England (ELSA)', MHAS='Mexico (MHAS)',
                   UKB='UK (UKB)', CHARLS='China (CHARLS)')
EXP_LABEL <- c(loneliness='Loneliness',socialpart='Social participation',
               lifesat='Life satisfaction',sleep='Sleep deficiency',
               depress='Depression',gactx='Physical activity')
EFFECT_LABEL <- c(Hactor='H actor', Wactor='W actor',
                  'H-W'='H-W', 'W-H'='W-H')
PHASES <- c('Same-wave','Longitudinal')
COL_PHASE <- c('Same-wave'='#008D90','Longitudinal'='#E36A43')
TXT <- '#203047'

FONT_FAMILY <- 'Times'

EFFECT_PLOTMATH <- c(
  'Hactor' = "'H actor'",
  'Wactor' = "'W actor'",
  'H-W' = "H %->% W",
  'W-H' = "W %->% H"
)
EFFECT_AXIS_LABELS <- as.expression(lapply(unname(EFFECT_PLOTMATH[EFFECTS]),
                                           function(z) parse(text=z)[[1]]))
EFFECT_FACET_LABELLER <- as_labeller(
  setNames(unname(EFFECT_PLOTMATH[EFFECTS]), unname(EFFECT_LABEL[EFFECTS])),
  default=label_parsed
)

normalise <- function(x, phase) {
  required <- c('Dataset','Exposure','Effect','LogOR','LogOR_SE','N_Logit')
  missing <- setdiff(required,names(x))
  if(length(missing)) stop(phase,' CSV 缺少列：',paste(missing,collapse=', '))
  x <- copy(x)
  x[Effect=='Mactor',Effect:='Wactor']
  x[Effect=='H-M',Effect:='H-W']
  x[Effect=='M-H',Effect:='W-H']
  x <- x[Dataset %in% COUNTRIES & Exposure %in% EXPOSURES &
           Effect %in% EFFECTS & is.finite(LogOR) &
           is.finite(LogOR_SE) & LogOR_SE>0 &
           is.finite(N_Logit) & N_Logit>0]
  if (!nrow(x)) stop(phase,' 数据清洗后为空。')
  x[,Design:=phase]
  x
}

same <- normalise(fread(INPUT_SAME),'Same-wave')
long <- normalise(fread(INPUT_LONG),'Longitudinal')
if (!'Wave' %in% names(same)) stop('同波次CSV缺少Wave列')
if (!all(c('Baseline_Wave','Last_Wave') %in% names(long)))
  stop('纵向CSV缺少Baseline_Wave / Last_Wave列')
check_dups <- function(d, cols, lab) {
  bad <- d[,.N,by=cols][N>1]
  if (nrow(bad)) stop(lab,'有重复效应记录。')
}
check_dups(same,c('Dataset','Wave','Exposure','Effect'),'Same-wave')
check_dups(long,c('Dataset','Exposure','Effect'),'Longitudinal')

weighted_summary <- function(d, bycols) {
  z <- copy(d)
  z[,N_Total:=sum(N_Logit),by=bycols]
  z[,Weight:=N_Logit/N_Total]
  result <- z[,{
    b <- sum(Weight*LogOR)
    se <- sqrt(sum((Weight*LogOR_SE)^2))
    list(LogOR=b,LogOR_SE=se,N_Logit=sum(N_Logit),Meta_k=.N)
  },by=bycols]
  result[,`:=`(OR=exp(LogOR),
               OR_CI_Lower=exp(LogOR-1.95996398454*LogOR_SE),
               OR_CI_Upper=exp(LogOR+1.95996398454*LogOR_SE),
               OR_P=2*pnorm(abs(LogOR/LogOR_SE),lower.tail=FALSE))]
  list(summary=result, weights=z)
}

s1 <- weighted_summary(same,c('Dataset','Exposure','Effect'))
same_cohort <- s1$summary
same_cohort[,Design:='Same-wave']
s2 <- weighted_summary(same_cohort,c('Exposure','Effect'))
same_global <- s2$summary
same_global[,`:=`(Design='Same-wave',Dataset='Global')]

long_cohort <- copy(long)
long_cohort[,`:=`(OR=exp(LogOR),
                  OR_CI_Lower=exp(LogOR-1.95996398454*LogOR_SE),
                  OR_CI_Upper=exp(LogOR+1.95996398454*LogOR_SE),
                  OR_P=2*pnorm(abs(LogOR/LogOR_SE),lower.tail=FALSE))]
l1 <- weighted_summary(long,c('Exposure','Effect'))
long_global <- l1$summary
long_global[,`:=`(Design='Longitudinal',Dataset='Global')]

all_cohort <- rbindlist(list(same_cohort,long_cohort),use.names=TRUE,fill=TRUE)
all_global <- rbindlist(list(same_global,long_global),use.names=TRUE,fill=TRUE)
all_cohort[,Design:=factor(Design,levels=PHASES)]
all_global[,Design:=factor(Design,levels=PHASES)]
all_global[,Effect_Label:=factor(EFFECT_LABEL[Effect],levels=unname(EFFECT_LABEL[EFFECTS]))]
all_global[,Exp_Label:=factor(EXP_LABEL[Exposure],levels=rev(unname(EXP_LABEL[EXPOSURES])))]
all_global[,Label:=sprintf('%.2f',OR)]

paired <- dcast(all_global,Exposure+Effect~Design,value.var='LogOR')
paired[,Exp_Label:=factor(EXP_LABEL[Exposure],levels=rev(unname(EXP_LABEL[EXPOSURES])))]
paired[,Effect_Label:=factor(EFFECT_LABEL[Effect],levels=unname(EFFECT_LABEL[EFFECTS]))]
paired <- paired[is.finite(`Same-wave`) & is.finite(Longitudinal)]

p_a <- ggplot() +
  geom_vline(xintercept=1,color='#9AAABC',linetype='dashed',linewidth=.45) +
  geom_segment(data=paired,aes(x=exp(`Same-wave`),xend=exp(Longitudinal),
                               y=Exp_Label,yend=Exp_Label),color='#C0CAD6',linewidth=.75) +
  geom_errorbarh(data=all_global,aes(y=Exp_Label,xmin=OR_CI_Lower,xmax=OR_CI_Upper,
                                     color=Design),height=.18,linewidth=.65,
                 position=position_dodge(width=.47)) +
  geom_point(data=all_global,aes(y=Exp_Label,x=OR,color=Design),
             position=position_dodge(width=.47),size=2.7) +
  facet_grid(.~Effect_Label, labeller=labeller(Effect_Label=EFFECT_FACET_LABELLER)) +
  scale_x_log10() +
  scale_color_manual(values=COL_PHASE,drop=FALSE) +
  labs(title='A  Global actor-partner effect landscape',
       subtitle='Point = pooled OR  |  whisker = 95% CI  |  grey link = paired estimates',
       x='Adjusted odds ratio (log scale)',y=NULL,color=NULL) +
  theme_minimal(base_size=10, base_family=FONT_FAMILY) +
  theme(panel.grid.minor=element_blank(),
        panel.grid.major.y=element_blank(),
        strip.background=element_rect(fill='#E8EEF5',color=NA),
        strip.text=element_text(face='bold',color=TXT,size=10),
        plot.title=element_text(face='bold',size=13,color=TXT),
        plot.subtitle=element_text(size=9,color='#5C6D80'),
        legend.position='bottom',legend.text=element_text(size=10),
        axis.text.y=element_text(color=TXT,size=9),
        axis.text.x=element_text(color=TXT,size=9),
        plot.margin=margin(8,8,8,8))

scatter <- dcast(all_global,Exposure+Effect~Design,value.var=c('LogOR','OR_P'))
scatter[,`:=`(X=exp(`LogOR_Same-wave`),Y=exp(`LogOR_Longitudinal`),
              Effect_Label=factor(EFFECT_LABEL[Effect],
                                  levels=unname(EFFECT_LABEL[EFFECTS])),
              Short=as.character(factor(Exposure,levels=EXPOSURES,
                                        labels=c('Dep.','Sleep def.','Lonely','LS','SP','PA'))))]
scatter <- scatter[is.finite(X) & is.finite(Y)]
rg <- range(c(scatter$X,scatter$Y,1),na.rm=TRUE)
rg <- exp(log(rg)+c(-.12,.12)*diff(log(rg)))
p_b <- ggplot(scatter,aes(x=X,y=Y,color=Effect_Label)) +
  geom_hline(yintercept=1,linetype='dashed',color='#B7C0CC') +
  geom_vline(xintercept=1,linetype='dashed',color='#B7C0CC') +
  geom_abline(intercept=0,slope=1,color='#8898AA',linetype='dotted',linewidth=.75) +
  geom_point(aes(shape=`OR_P_Longitudinal`<.05 & `OR_P_Same-wave`<.05),
             size=2.85,alpha=.91,stroke=.9) +
  geom_text(aes(label=Short),family=FONT_FAMILY,size=2.55,vjust=-.95,check_overlap=TRUE,
            show.legend=FALSE) +
  scale_x_log10(limits=rg) + scale_y_log10(limits=rg) +
  coord_fixed(ratio=1) +
  scale_shape_manual(values=c('FALSE'=1,'TRUE'=16),
                     labels=c('FALSE'='Not significant in both',
                              'TRUE'='P < 0.05 in both'),name='Evidence') +
  scale_color_manual(values=c('#315F9C','#10A39C','#E17439','#9868B2'),breaks=unname(EFFECT_LABEL[EFFECTS]),labels=EFFECT_AXIS_LABELS,name='APIM path') +
  labs(title='B  Cross-design global concordance',
       subtitle='Each point represents one exposure by APIM path',
       x='Same-wave global OR',y='Longitudinal global OR') +
  theme_minimal(base_size=10, base_family=FONT_FAMILY) +
  theme(panel.grid.minor=element_blank(),
        legend.position='bottom',legend.box='vertical',
        legend.text=element_text(size=8),
        plot.title=element_text(face='bold',size=13,color=TXT),
        plot.subtitle=element_text(size=9,color='#5C6D80'),
        axis.text=element_text(color=TXT),
        plot.margin=margin(8,8,8,8))

atlas <- copy(all_cohort)[Dataset %in% COUNTRIES]
atlas[,`:=`(Exposure_Label=factor(EXP_LABEL[Exposure],
                                  levels=rev(unname(EXP_LABEL[EXPOSURES]))),
            Country_Label=factor(COUNTRY_LABEL[Dataset],
                                 levels=unname(COUNTRY_LABEL[COUNTRIES])),
            Effect_Label=factor(EFFECT_LABEL[Effect],
                                levels=unname(EFFECT_LABEL[EFFECTS])),
            Sig=is.finite(OR_P) & OR_P<.05)]
atlas[,X:=(match(Dataset,COUNTRIES)-1L)*4L+match(Effect,EFFECTS)]
atlas[,X_Label:=paste0(COUNTRY_LABEL[Dataset], '  ',EFFECT_LABEL[Effect])]
atlas[,`:=`(Display=sprintf('%.2f',OR),
            PhaseY=factor(paste(as.character(Design),as.character(Exposure_Label),sep=' | '),
                          levels=unlist(lapply(PHASES,function(ph) paste(ph,rev(unname(EXP_LABEL[EXPOSURES])),sep=' | ')))))]

lim <- max(abs(atlas$LogOR),abs(all_global$LogOR),na.rm=TRUE)
if(!is.finite(lim) || lim<.05) lim <- log(1.2)
lim <- min(max(lim,log(1.35)),log(7))
atlas[,Clipped:=pmax(-lim,pmin(lim,LogOR))]

atlas[,Dot_N:=fifelse(!is.finite(OR_P),0L,
                      fifelse(OR_P<.001,3L,
                              fifelse(OR_P<.01,2L,
                                      fifelse(OR_P<.05,1L,0L))))]
dot_data <- atlas[Dot_N>0L, .(Dot_Index=seq_len(Dot_N)),
                  by=.(X,PhaseY,Dot_N)]
dot_data[,Dot_X:=X+(Dot_Index-(Dot_N+1)/2)*.075]

p_c <- ggplot(atlas,aes(x=X,y=PhaseY)) +
  geom_tile(aes(fill=Clipped),color='white',linewidth=.55,width=.965,height=.94) +
  geom_text(aes(label=Display),family=FONT_FAMILY,size=2.5,color='#1E293B') +
  geom_point(data=dot_data,aes(x=Dot_X,y=PhaseY),inherit.aes=FALSE,
             shape=16,size=.7,color='#162338',
             position=position_nudge(y=-.30)) +
  scale_fill_gradient2(low='#477BB3',mid='#F7F9FC',high='#D85F52',
                       midpoint=0,limits=c(-lim,lim),oob=scales::squish,
                       breaks=c(-lim,0,lim),labels=sprintf('%.2f',exp(c(-lim,0,lim))),
                       name='Odds ratio') +
  scale_x_continuous(breaks=seq_len(24),labels=rep(EFFECT_AXIS_LABELS,6),
                     position='top',expand=expansion(add=.5)) +
  scale_y_discrete(drop=FALSE,expand=expansion(add=.45),
                   labels=function(x) trimws(sub('^[^|]*\\|', '', x))) +
  labs(title='C  Cohort-resolved actor-partner evidence atlas',
       subtitle='Blue = OR < 1   Red = OR > 1   1 dot: P < 0.05   2 dots: P < 0.01   3 dots: P < 0.001   Number = adjusted OR',
       x=NULL,y=NULL) +
  theme_minimal(base_size=10, base_family=FONT_FAMILY) +
  theme(panel.grid=element_blank(),
        axis.text.x=element_text(size=8.5,angle=90,hjust=0,vjust=.45,color=TXT),
        axis.text.y=element_text(size=9.1,color=TXT),
        axis.ticks=element_blank(),
        legend.position='bottom',
        legend.key.width=unit(1.55,'cm'),
        plot.title=element_text(face='bold',size=13,color=TXT),
        plot.subtitle=element_text(size=9,color='#5C6D80'),
        plot.margin=margin(55,10,8,8)) +
  coord_cartesian(clip='off')
for (k in 1:5) p_c <- p_c + geom_vline(xintercept=k*4+.5,color='#9CA9B8',linewidth=.65)
p_c <- p_c + geom_hline(yintercept=6.5,color='#8494A6',linewidth=1.1)
for (k in seq_along(COUNTRIES)) {
  p_c <- p_c + annotate('text',x=(k-1)*4+2.5,y=Inf,
                        label=unname(COUNTRY_LABEL[COUNTRIES[k]]),size=3.1,fontface='bold',family=FONT_FAMILY,
                        color=TXT,vjust=-3.0)
}

panel_files <- file.path(OUTPUT_DIR, paste0('Figure_2', LETTERS[1:3]))
panel_plots <- list(p_a, p_b, p_c)
panel_widths <- c(11.6, 7.4, 19)
panel_heights <- c(6.3, 6.3, 6.5)
pdf_files <- paste0(panel_files, '.pdf')
png_files <- paste0(panel_files, '_600dpi.png')

for (i in seq_along(panel_plots)) {
  ggsave(pdf_files[i], plot=panel_plots[[i]], device=grDevices::cairo_pdf,
         width=panel_widths[i], height=panel_heights[i], units='in', bg='white')
  ggsave(png_files[i], plot=panel_plots[[i]], dpi=600,
         width=panel_widths[i], height=panel_heights[i], units='in', bg='white')
}

fwrite(all_global,file.path(OUTPUT_DIR,'Integrated_Global_OR.csv'),bom=TRUE)
fwrite(all_cohort,file.path(OUTPUT_DIR,'Integrated_Cohort_OR.csv'),bom=TRUE)
fwrite(s1$weights,file.path(OUTPUT_DIR,'SameWave_Wave_N_Weights.csv'),bom=TRUE)
fwrite(s2$weights,file.path(OUTPUT_DIR,'SameWave_Global_N_Weights.csv'),bom=TRUE)
fwrite(l1$weights,file.path(OUTPUT_DIR,'Longitudinal_Global_N_Weights.csv'),bom=TRUE)
fwrite(scatter,file.path(OUTPUT_DIR,'Global_CrossDesign_Concordance.csv'),bom=TRUE)
