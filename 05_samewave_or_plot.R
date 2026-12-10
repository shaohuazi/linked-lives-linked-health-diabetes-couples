library(data.table)
library(ggplot2)
library(grid)

SCRIPT_DIR <- local({
  script_name <- "05_samewave_or_plot.R"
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

RESULT_DIR <- file.path(SCRIPT_DIR,"APIM_DIABETES_SAMEWAVE_6EXPOSURES_SES_BETA_OR")
INPUT_FILE <- file.path(RESULT_DIR,"01B_SameWave_6Exposure_APIM_OR.csv")
OUTPUT_DIR <- file.path(RESULT_DIR,"Figure_OR")
dir.create(OUTPUT_DIR,recursive=TRUE,showWarnings=FALSE)

d <- fread(INPUT_FILE)
required <- c("Dataset","Wave","Exposure","Effect","LogOR","LogOR_SE","OR","OR_P","N_Logit")
miss <- setdiff(required,names(d))
if (length(miss)) stop("缺少字段：",paste(miss,collapse=", "))

d[Effect=="Mactor",Effect:="Wactor"]
d[Effect=="H-M",Effect:="H-W"]
d[Effect=="M-H",Effect:="W-H"]

EXPOSURES <- c("loneliness","socialpart","lifesat","sleep","depress","gactx")
EFFECTS <- c("Hactor","Wactor","H-W","W-H")
COUNTRY_MAP <- c(
  CHARLS="China (CHARLS)", ELSA="England (ELSA)",
  HRS="United States (HRS)", MHAS="Mexico (MHAS)",
  SHARE="Europe (SHARE)", UKB="United Kingdom (UKB)"
)
COUNTRY_LEVELS <- c(
  "Global", "Europe (SHARE)", "United States (HRS)",
  "England (ELSA)", "Mexico (MHAS)",
  "United Kingdom (UKB)", "China (CHARLS)"
)
EXPOSURE_LABELS <- c(
  loneliness="Loneliness", socialpart="Social participation",
  lifesat="Life satisfaction", sleep="Sleep deficiency",
  depress="Depression", gactx="Physical activity"
)
EFFECT_LABELS <- c(
  Hactor="H actor", Wactor="W actor",
  "H-W"="H → W", "W-H"="W → H"
)

d <- d[
  Dataset %in% names(COUNTRY_MAP) &
    Exposure %in% EXPOSURES & Effect %in% EFFECTS &
    is.finite(LogOR) & is.finite(LogOR_SE) & LogOR_SE>0 &
    is.finite(N_Logit) & N_Logit>0
]
if (!nrow(d)) stop("没有符合条件的同波次 OR / SE / N_Logit 数据。")
d[,Country:=unname(COUNTRY_MAP[Dataset])]
dup <- d[, .N,by=.(Dataset,Wave,Exposure,Effect)][N>1]
if (nrow(dup)) stop("同一 Dataset × Wave × Exposure × Effect 存在重复结果。")

cohort_weights <- copy(d)
cohort_weights[,N_Total:=sum(N_Logit),by=.(Dataset,Exposure,Effect)]
cohort_weights[,Weight:=N_Logit/N_Total]
cohort_weights[,Weight_Percent:=100*Weight]

cohort_summary <- cohort_weights[,{
  theta <- sum(Weight*LogOR)
  se <- sqrt(sum((Weight^2)*(LogOR_SE^2)))
  z <- theta/se
  list(
    Wave=paste(sort(unique(as.character(Wave))),collapse=","),
    N_Logit=sum(N_Logit), Meta_k=.N,
    LogOR=theta, LogOR_SE=se, OR=exp(theta),
    OR_CI_Lower=exp(theta-qnorm(.975)*se),
    OR_CI_Upper=exp(theta+qnorm(.975)*se),
    OR_Z=z, OR_P=2*pnorm(abs(z),lower.tail=FALSE),
    Meta_Method="Sample-size-weighted pooling across waves"
  )
},by=.(Dataset,Country,Exposure,Effect)]

global_weights <- copy(cohort_summary)
global_weights[,N_Total:=sum(N_Logit),by=.(Exposure,Effect)]
global_weights[,Weight:=N_Logit/N_Total]
global_weights[,Weight_Percent:=100*Weight]

global_summary <- global_weights[,{
  theta <- sum(Weight*LogOR)
  se <- sqrt(sum((Weight^2)*(LogOR_SE^2)))
  z <- theta/se
  list(
    Dataset="Global", Country="Global", Wave=NA_character_,
    N_Logit=sum(N_Logit), Meta_k=.N,
    LogOR=theta, LogOR_SE=se, OR=exp(theta),
    OR_CI_Lower=exp(theta-qnorm(.975)*se),
    OR_CI_Upper=exp(theta+qnorm(.975)*se),
    OR_Z=z, OR_P=2*pnorm(abs(z),lower.tail=FALSE),
    Meta_Method="Sample-size-weighted meta-analysis of cohort summaries"
  )
},by=.(Exposure,Effect)]

fwrite(cohort_weights,file.path(OUTPUT_DIR,"SameWave_SampleSizeWeighted_Wave_Weights.csv"),bom=TRUE)
fwrite(cohort_summary,file.path(OUTPUT_DIR,"SameWave_SampleSizeWeighted_Cohort_Summary.csv"),bom=TRUE)
fwrite(global_weights,file.path(OUTPUT_DIR,"Global_SampleSizeWeighted_META_Weights.csv"),bom=TRUE)
fwrite(global_summary,file.path(OUTPUT_DIR,"Global_SampleSizeWeighted_META_Summary.csv"),bom=TRUE)

weights_wide <- dcast(global_weights,Exposure+Effect~Country,
                      value.var=c("N_Logit","Weight_Percent"),fill=NA_real_)
audit <- merge(
  global_summary[,.(Exposure,Effect,Meta_k,N_Logit_Total=N_Logit,
                    Global_LogOR=LogOR,Global_SE=LogOR_SE,Global_OR=OR,
                    Global_CI_Lower=OR_CI_Lower,Global_CI_Upper=OR_CI_Upper,
                    Global_Z=OR_Z,Global_P=OR_P)],
  weights_wide,by=c("Exposure","Effect"),all.x=TRUE
)
fwrite(audit,file.path(OUTPUT_DIR,"Global_SampleSizeWeighted_META_Audit_Wide.csv"),bom=TRUE)

plot_d <- rbindlist(list(global_summary,cohort_summary),use.names=TRUE,fill=TRUE)
plot_d[,Stars:=fcase(OR_P<0.001,"***",OR_P<0.01,"**",OR_P<0.05,"*",default="")]
plot_d[,Significant:=is.finite(OR_P) & OR_P<0.05]

plot_d[,Country:=factor(Country,levels=COUNTRY_LEVELS)]
plot_d[,Exposure_Label:=factor(
  unname(EXPOSURE_LABELS[Exposure]),
  levels=rev(unname(EXPOSURE_LABELS[EXPOSURES]))
)]
plot_d[,Effect_Label:=unname(EFFECT_LABELS[Effect])]

grid_x <- CJ(Country=COUNTRY_LEVELS,Effect=EFFECTS,unique=TRUE)
grid_x[,Country_Order:=match(Country,COUNTRY_LEVELS)]
grid_x[,Effect_Order:=match(Effect,EFFECTS)]
grid_x[,X:=(Country_Order-1L)*4L+Effect_Order]

plot_d[,Country_char:=as.character(Country)]
plot_d <- merge(
  plot_d,
  grid_x[,.(Country_char=Country,Effect,X)],
  by=c("Country_char","Effect"),
  all.x=TRUE,
  sort=FALSE
)
plot_d[,Country:=factor(Country_char,levels=COUNTRY_LEVELS)]

plot_d[,OR_Text:=sprintf("%.2f",OR)]
plot_d[,Cell_Label:=ifelse(Stars=="",OR_Text,paste0(OR_Text,"\n",Stars))]

plot_d[,Fill_Value:=fifelse(Significant,LogOR,NA_real_)]

MAX_ABS <- max(abs(plot_d$LogOR[plot_d$Significant]),na.rm=TRUE)
if (!is.finite(MAX_ABS) || MAX_ABS==0) MAX_ABS <- max(abs(plot_d$LogOR),na.rm=TRUE)
if (!is.finite(MAX_ABS) || MAX_ABS==0) MAX_ABS <- log(1.20)

x_breaks <- seq_len(length(COUNTRY_LEVELS)*length(EFFECTS))
x_labels <- rep(c("H actor","W actor","H → W","W → H"),length(COUNTRY_LEVELS))

country_centers <- setNames((seq_along(COUNTRY_LEVELS)-1L)*length(EFFECTS)+(length(EFFECTS)+1)/2,COUNTRY_LEVELS)

p <- ggplot(plot_d,aes(x=X,y=Exposure_Label,fill=Fill_Value)) +
  geom_tile(color="grey55",linewidth=0.45,width=1,height=1) +
  geom_text(aes(label=Cell_Label),size=3.45,lineheight=0.82,color="black") +
  scale_fill_gradient2(
    low="#4A86C5",
    mid="white",
    high="#EF5B55",
    midpoint=0,
    limits=c(-MAX_ABS,MAX_ABS),
    na.value="grey88",
    breaks=c(-MAX_ABS,0,MAX_ABS),
    labels=c(
      sprintf("%.2f",exp(-MAX_ABS)),
      "1.00",
      sprintf("%.2f",exp(MAX_ABS))
    ),
    name="OR"
  ) +
  scale_x_continuous(
    breaks=x_breaks,
    labels=x_labels,
    position="top",
    expand=c(0,0)
  ) +
  scale_y_discrete(expand=c(0,0)) +
  coord_cartesian(xlim=c(0.5,length(x_breaks)+0.5),clip="off") +
  labs(x=NULL,y=NULL) +
  theme_bw(base_size=11) +
  theme(
    panel.grid=element_blank(),
    panel.border=element_rect(color="black",fill=NA,linewidth=0.7),
    axis.text.x=element_text(angle=90,vjust=0.5,hjust=0,size=10,color="black"),
    axis.text.y=element_text(size=11.5,face="bold",color="black"),
    axis.ticks=element_blank(),
    legend.position="bottom",
    legend.title=element_text(size=10),
    legend.text=element_text(size=9),
    plot.margin=margin(t=52,r=15,b=10,l=15)
  )

for (nm in names(country_centers)) {
  p <- p + annotate(
    "text",
    x=country_centers[[nm]],
    y=Inf,
    label=nm,
    vjust=-3.55,
    fontface="bold",
    size=4.6
  )
}

for (xline in seq(4.5,length(x_breaks)-0.5,by=4)) {
  p <- p + geom_vline(xintercept=xline,linewidth=0.8,color="black")
}

PDF_FILE <- file.path(OUTPUT_DIR,"Figure_SameWave_APIM_OR_Global_SampleSizeWeighted_META.pdf")
PNG_FILE <- file.path(OUTPUT_DIR,"Figure_SameWave_APIM_OR_Global_SampleSizeWeighted_META.png")
CSV_FILE <- file.path(OUTPUT_DIR,"Figure_SameWave_APIM_OR_Global_SampleSizeWeighted_META_Values.csv")

ggsave(PDF_FILE,p,width=18,height=6.6,units="in",device=grDevices::cairo_pdf)
ggsave(PNG_FILE,p,width=18,height=6.6,units="in",dpi=600)

plot_d[,Country_Order:=match(as.character(Country),COUNTRY_LEVELS)]
plot_d[,Exposure_Order:=match(Exposure,EXPOSURES)]
plot_d[,Effect_Order:=match(Effect,EFFECTS)]
setorder(plot_d,Country_Order,Exposure_Order,Effect_Order)
plot_d[,c("Country_Order","Exposure_Order","Effect_Order"):=NULL]
fwrite(plot_d,CSV_FILE,bom=TRUE)
fwrite(d,file.path(OUTPUT_DIR,"Figure_SameWave_APIM_WaveSpecific_OR_Values.csv"),bom=TRUE)
