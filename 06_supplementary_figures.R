library(data.table)
library(ggplot2)
library(grid)
library(gridExtra)

SCRIPT_DIR <- local({
  script_name <- "06_supplementary_figures.R"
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

INPUT_FILE <- file.path(SCRIPT_DIR,"APIM_DIABETES_SAMEWAVE_6EXPOSURES_SES_BETA_OR","01B_SameWave_6Exposure_APIM_OR.csv")
OUTPUT_DIR <- file.path(dirname(INPUT_FILE),"APIM_Path_Diagrams")

dir.create(OUTPUT_DIR,recursive=TRUE,showWarnings=FALSE)

d <- fread(INPUT_FILE)

required <- c("Dataset","Wave","Exposure","Effect","OR","OR_CI_Lower","OR_CI_Upper","OR_P")
miss <- setdiff(required,names(d))
if (length(miss)) stop("缺少字段：",paste(miss,collapse=", "))

EXPOSURES <- c("loneliness","socialpart","lifesat","sleep","depress","gactx")
EFFECTS <- c("Hactor","Mactor","H-M","M-H")

COUNTRY_MAP <- c(
  CHARLS="China (CHARLS)",
  ELSA="England (ELSA)",
  HRS="United States (HRS)",
  MHAS="Mexico (MHAS)",
  SHARE="Europe (SHARE)",
  UKB="United Kingdom (UKB)"
)

EXPOSURE_LABELS <- c(
  loneliness="Loneliness",
  socialpart="Social participation",
  lifesat="Life satisfaction",
  sleep="Sleep",
  depress="Depression",
  gactx="Physical activity"
)

YEAR_MAP <- list(
  CHARLS=c(`1`="2011",`2`="2013",`3`="2015",`4`="2018"),
  ELSA=c(`5`="2010",`6`="2012",`7`="2014",`8`="2016",`9`="2018"),
  HRS=c(`10`="2010",`11`="2012",`12`="2014",`13`="2016",`14`="2018"),
  MHAS=c(`3`="2012",`4`="2015",`5`="2018"),
  SHARE=c(`4`="2011",`5`="2013",`6`="2015",`7`="2017",`8`="2019"),
  UKB=c(`1`="2006–2010",`2`="After 2010")
)

d <- d[Exposure %in% EXPOSURES & Effect %in% EFFECTS]
d[,Country:=unname(COUNTRY_MAP[Dataset])]

if (anyNA(d$Country)) stop("存在无法映射国家的Dataset：",paste(unique(d[is.na(Country),Dataset]),collapse=", "))

stars <- function(p) {
  if (is.na(p)) return("")
  if (p<0.001) return("***")
  if (p<0.01) return("**")
  if (p<0.05) return("*")
  ""
}

fmt_or <- function(or,lo,hi,p) {
  if (anyNA(c(or,lo,hi))) return("NA")
  paste0(sprintf("%.2f (%.2f, %.2f)",or,lo,hi),stars(p))
}

get_path <- function(z,effect) {
  x <- z[Effect==effect]
  if (nrow(x)!=1L) return(list(label="NA",sig=FALSE))
  list(
    label=fmt_or(x$OR[1],x$OR_CI_Lower[1],x$OR_CI_Upper[1],x$OR_P[1]),
    sig=!is.na(x$OR_P[1]) && x$OR_P[1]<0.05
  )
}

year_label <- function(dataset,wave) {
  x <- YEAR_MAP[[dataset]][as.character(wave)]
  if (length(x)==0L || is.na(x)) paste0("Wave ",wave) else unname(x)
}

draw_apim_panel <- function(z,dataset,wave,exposure,panel_letter) {
  pa <- get_path(z,"Hactor")
  ma <- get_path(z,"Mactor")
  hm <- get_path(z,"H-M")
  mh <- get_path(z,"M-H")
  
  exposure_name <- EXPOSURE_LABELS[[exposure]]
  yr <- year_label(dataset,wave)
  
  xL <- 0.235
  xR <- 0.665
  yH <- 0.705
  yW <- 0.295
  bw <- 0.225
  bh <- 0.135
  
  left_right <- xL+bw/2
  right_left <- xR-bw/2
  left_edge <- xL-bw/2
  right_edge <- xR+bw/2
  
  eX <- 0.835
  eR <- 0.041

  residual_top <- circleGrob(x=unit(eX,"npc"),y=unit(yH,"npc"),r=unit(eR,"npc"),
                             gp=gpar(fill="white",col="black",lwd=1.0))
  residual_bottom <- circleGrob(x=unit(eX,"npc"),y=unit(yW,"npc"),r=unit(eR,"npc"),
                                gp=gpar(fill="white",col="black",lwd=1.0))
  eLeftTop <- grobX(residual_top,"west")
  eLeftBottom <- grobX(residual_bottom,"west")
  eRightTop <- grobX(residual_top,"east")
  eRightBottom <- grobX(residual_bottom,"east")
  
  c2_outer <- 0.955
  c2_label_x <- 0.985
  
  arr <- arrow(type="closed",angle=25,length=unit(0.072,"inches"))
  arr_both <- arrow(type="closed",ends="both",angle=25,length=unit(0.062,"inches"))
  sig_col <- "darkgreen"
  
  g <- grobTree(

    textGrob(
      paste0(panel_letter,". ",yr),
      x=unit(0.022,"npc"),y=unit(0.965,"npc"),
      just=c("left","top"),
      gp=gpar(fontfamily="Times",fontface="bold",fontsize=13.5)
    ),
    
    rectGrob(x=unit(xL,"npc"),y=unit(yH,"npc"),width=unit(bw,"npc"),height=unit(bh,"npc"),
             gp=gpar(fill="white",col="black",lwd=1.0)),
    rectGrob(x=unit(xL,"npc"),y=unit(yW,"npc"),width=unit(bw,"npc"),height=unit(bh,"npc"),
             gp=gpar(fill="white",col="black",lwd=1.0)),
    rectGrob(x=unit(xR,"npc"),y=unit(yH,"npc"),width=unit(bw,"npc"),height=unit(bh,"npc"),
             gp=gpar(fill="white",col="black",lwd=1.0)),
    rectGrob(x=unit(xR,"npc"),y=unit(yW,"npc"),width=unit(bw,"npc"),height=unit(bh,"npc"),
             gp=gpar(fill="white",col="black",lwd=1.0)),
    
    textGrob(paste("Husband",exposure_name,sep="\n"),x=unit(xL,"npc"),y=unit(yH,"npc"),
             gp=gpar(fontfamily="Times",fontsize=9.2,lineheight=1.05)),
    textGrob(paste("Wife",exposure_name,sep="\n"),x=unit(xL,"npc"),y=unit(yW,"npc"),
             gp=gpar(fontfamily="Times",fontsize=9.2,lineheight=1.05)),
    textGrob("Husband\nDiabetes",x=unit(xR,"npc"),y=unit(yH,"npc"),
             gp=gpar(fontfamily="Times",fontsize=9.2,lineheight=1.05)),
    textGrob("Wife\nDiabetes",x=unit(xR,"npc"),y=unit(yW,"npc"),
             gp=gpar(fontfamily="Times",fontsize=9.2,lineheight=1.05)),
    
    residual_top,
    residual_bottom,
    textGrob(expression(E[1]),x=unit(eX,"npc"),y=unit(yH,"npc"),
             gp=gpar(fontfamily="Times",fontsize=11)),
    textGrob(expression(E[2]),x=unit(eX,"npc"),y=unit(yW,"npc"),
             gp=gpar(fontfamily="Times",fontsize=11)),
    
    segmentsGrob(
      x0=eLeftTop,y0=unit(yH,"npc"),
      x1=unit(right_edge,"npc"),y1=unit(yH,"npc"),
      arrow=arr,
      gp=gpar(col="black",fill="black",lwd=1.0)
    ),
    segmentsGrob(
      x0=eLeftBottom,y0=unit(yW,"npc"),
      x1=unit(right_edge,"npc"),y1=unit(yW,"npc"),
      arrow=arr,
      gp=gpar(col="black",fill="black",lwd=1.0)
    ),
    
    segmentsGrob(
      x0=unit(left_right,"npc"),y0=unit(yH,"npc"),
      x1=unit(right_left,"npc"),y1=unit(yH,"npc"),
      arrow=arr,
      gp=gpar(col=if(pa$sig)sig_col else "black",
              fill=if(pa$sig)sig_col else "black",
              lwd=if(pa$sig)1.35 else 1.0)
    ),
    segmentsGrob(
      x0=unit(left_right,"npc"),y0=unit(yW,"npc"),
      x1=unit(right_left,"npc"),y1=unit(yW,"npc"),
      arrow=arr,
      gp=gpar(col=if(ma$sig)sig_col else "black",
              fill=if(ma$sig)sig_col else "black",
              lwd=if(ma$sig)1.35 else 1.0)
    ),
    
    segmentsGrob(
      x0=unit(left_right,"npc"),y0=unit(yH-0.020,"npc"),
      x1=unit(right_left,"npc"),y1=unit(yW+0.020,"npc"),
      arrow=arr,
      gp=gpar(col=if(hm$sig)sig_col else "black",
              fill=if(hm$sig)sig_col else "black",
              lwd=if(hm$sig)1.35 else 1.0)
    ),
    segmentsGrob(
      x0=unit(left_right,"npc"),y0=unit(yW+0.020,"npc"),
      x1=unit(right_left,"npc"),y1=unit(yH-0.020,"npc"),
      arrow=arr,
      gp=gpar(col=if(mh$sig)sig_col else "black",
              fill=if(mh$sig)sig_col else "black",
              lwd=if(mh$sig)1.35 else 1.0)
    ),
    
    textGrob(pa$label,x=unit(0.45,"npc"),y=unit(0.790,"npc"),
             gp=gpar(fontfamily="Times",col=if(pa$sig)sig_col else "black",
                     fontface=if(pa$sig)"bold" else "plain",fontsize=8.7)),
    textGrob(ma$label,x=unit(0.45,"npc"),y=unit(0.210,"npc"),
             gp=gpar(fontfamily="Times",col=if(ma$sig)sig_col else "black",
                     fontface=if(ma$sig)"bold" else "plain",fontsize=8.7)),
    textGrob(hm$label,x=unit(0.525,"npc"),y=unit(0.405,"npc"),
             gp=gpar(fontfamily="Times",col=if(hm$sig)sig_col else "black",
                     fontface=if(hm$sig)"bold" else "plain",fontsize=8.25)),
    textGrob(mh$label,x=unit(0.525,"npc"),y=unit(0.595,"npc"),
             gp=gpar(fontfamily="Times",col=if(mh$sig)sig_col else "black",
                     fontface=if(mh$sig)"bold" else "plain",fontsize=8.25)),
    
    bezierGrob(
      x=unit(c(left_edge,left_edge-0.082,left_edge-0.082,left_edge),"npc"),
      y=unit(c(yH,yH+0.025,yW-0.025,yW),"npc"),
      arrow=arr_both,
      gp=gpar(col="black",fill="black",lwd=0.95)
    ),
    textGrob(expression(C[1]),x=unit(left_edge-0.092,"npc"),y=unit(0.50,"npc"),
             gp=gpar(fontfamily="Times",fontsize=11.5)),
    
    bezierGrob(
      x=unit.c(eRightTop,unit(c2_outer,"npc"),unit(c2_outer,"npc"),eRightBottom),
      y=unit(c(yH,yH+0.030,yW-0.030,yW),"npc"),
      arrow=arr_both,
      gp=gpar(col="black",fill="black",lwd=0.95)
    ),
    textGrob(expression(C[2]),x=unit(c2_label_x,"npc"),y=unit(0.50,"npc"),
             just="right",
             gp=gpar(fontfamily="Times",fontsize=11.5))
  )
  
  g
}

manifest <- list()
im <- 0L

for (dataset in names(COUNTRY_MAP)) {
  country <- unname(COUNTRY_MAP[[dataset]])
  waves <- sort(unique(d[Dataset==dataset,Wave]))
  
  for (exposure in EXPOSURES) {
    available_waves <- waves[vapply(waves,function(w) {
      nrow(d[Dataset==dataset & Wave==w & Exposure==exposure & Effect %in% EFFECTS])==4L
    },logical(1))]
    
    if (!length(available_waves)) next
    
    grobs <- lapply(seq_along(available_waves),function(j) {
      w <- available_waves[j]
      z <- d[Dataset==dataset & Wave==w & Exposure==exposure]
      draw_apim_panel(z,dataset,w,exposure,LETTERS[j])
    })
    
    ncol_fig <- 2L
    nrow_fig <- ceiling(length(grobs)/ncol_fig)
    total_slots <- nrow_fig*ncol_fig
    while (length(grobs)<total_slots) grobs <- c(grobs,list(nullGrob()))
    
    safe_exposure <- gsub("[^A-Za-z0-9]+","_",EXPOSURE_LABELS[[exposure]])
    base <- paste0(dataset,"_",safe_exposure,"_SameWave_APIM_OR")
    pdf_file <- file.path(OUTPUT_DIR,paste0(base,".pdf"))
    png_file <- file.path(OUTPUT_DIR,paste0(base,".png"))
    
    width <- 12
    height <- max(4.4,4.1*nrow_fig)
    
    grDevices::cairo_pdf(pdf_file,width=width,height=height)
    grid.arrange(grobs=grobs,ncol=ncol_fig)
    dev.off()
    
    png(png_file,width=width,height=height,units="in",res=600)
    grid.arrange(grobs=grobs,ncol=ncol_fig)
    dev.off()
    
    im <- im+1L
    manifest[[im]] <- data.table(
      Dataset=dataset,
      Country=country,
      Exposure=exposure,
      Exposure_Label=EXPOSURE_LABELS[[exposure]],
      Waves=paste(available_waves,collapse=","),
      PDF=pdf_file,
      PNG=png_file
    )

  }
}

manifest_dt <- rbindlist(manifest,use.names=TRUE,fill=TRUE)
fwrite(manifest_dt,file.path(OUTPUT_DIR,"00_APIM_Path_Diagram_Manifest.csv"),bom=TRUE)
