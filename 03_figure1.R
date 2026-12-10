library(DBI)
library(RMariaDB)
library(data.table)
library(ggplot2)
library(patchwork)

options(stringsAsFactors=FALSE, digits=8)

DB_HOST <- "127.0.0.1"
DB_USER <- "gzzjl"
DB_PASSWORD <- Sys.getenv("HBA1C_DB_PASSWORD")

DB_NAME <- "ANALYSIS_DIABETES"

SCRIPT_DIR <- local({
  script_name <- "03_figure1.R"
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

OUTPUT_DIR <- file.path(SCRIPT_DIR,"Figure_Spousal_HbA1c_Concordance")
dir.create(OUTPUT_DIR, recursive=TRUE, showWarnings=FALSE)

NORMALITY_ALPHA <- 0.05

FONT_FAMILY <- "Times"

spec <- data.table(
  Country=c(rep("England",3),rep("China",2),rep("United States",4)),
  Panel=c(rep("(c)",3),rep("(b)",2),rep("(d)",4)),
  Cohort=c(rep("ELSA",3),rep("CHARLS",2),rep("HRS",4)),
  Wave=c(4,6,8,1,3,10,11,12,13),
  Year=c("2011","2013","2017","2011","2015","2010","2012","2014","2016"),
  Logical_Table=c(
    "ELSA_wave5","ELSA_wave6","ELSA_wave8",
    "CHARLS_wave1","CHARLS_wave3",
    "HRS_wave10","HRS_wave11","HRS_wave12","HRS_wave13"
  ),
  Original_Unit=c("%","mmol/mol","mmol/mol","%","%","%","%","%","%")
)

spec[, r_hba1c := paste0("r",Wave,"hba1c")]
spec[, s_hba1c := paste0("s",Wave,"hba1c")]

connect_mysql <- function() {
  stopifnot(nzchar(DB_PASSWORD))
  DBI::dbConnect(RMariaDB::MariaDB(),host=DB_HOST,user=DB_USER,
                 password=DB_PASSWORD,dbname=DB_NAME,bigint="character")
}

FORCE_REFRESH <- FALSE
valid_plot <- function(x) is.data.frame(x) && all(c("Country","Year","Husband","Wife") %in% names(x)) &&
  all(c("United Kingdom","China","England","United States") %in% unique(as.character(x$Country))) &&
  length(unique(paste(x$Country,x$Year)))==11L
valid_corr <- function(x) is.data.frame(x) && all(c("Country","Year","Correlation_Method","Correlation","P_Value") %in% names(x)) &&
  length(unique(paste(x$Country,x$Year)))==11L

has_plot_data <- FALSE
if (!FORCE_REFRESH && exists("plot_data",envir=.GlobalEnv,inherits=FALSE) &&
    exists("corr",envir=.GlobalEnv,inherits=FALSE) &&
    valid_plot(get("plot_data",envir=.GlobalEnv)) && valid_corr(get("corr",envir=.GlobalEnv))) {
  plot_data <- data.table::as.data.table(get("plot_data",envir=.GlobalEnv))
  corr <- data.table::as.data.table(get("corr",envir=.GlobalEnv))
  has_plot_data <- TRUE
} else if (!FORCE_REFRESH) {
  con_cache <- tryCatch(connect_mysql(),error=function(e) NULL)
  if (!is.null(con_cache)) {
    tryCatch({
      tables <- c("FIGURE_HBA1C_PLOT_DATA","FIGURE_HBA1C_CORRELATION","FIGURE_HBA1C_QC_EXCLUSIONS")
      if (all(vapply(tables,function(nm) DBI::dbExistsTable(con_cache,nm),logical(1)))) {
        pd <- data.table::as.data.table(DBI::dbReadTable(con_cache,tables[1]))
        cr <- data.table::as.data.table(DBI::dbReadTable(con_cache,tables[2]))
        if (valid_plot(pd) && valid_corr(cr)) {
          plot_data <- pd; corr <- cr
          qc_exclusions <- data.table::as.data.table(DBI::dbReadTable(con_cache,tables[3]))
          has_plot_data <- TRUE
        }
      }
    },error=function(e) NULL)
    try(DBI::dbDisconnect(con_cache),silent=TRUE)
  }
}
if (!has_plot_data) {
  con <- connect_mysql()
  
  qi <- function(x) as.character(dbQuoteIdentifier(con,x))
  
  column_index <- as.data.table(dbReadTable(con,"COLUMN_INDEX",check.names=FALSE))
  manifest <- as.data.table(dbReadTable(con,"APIM_BUILD_MANIFEST",check.names=FALSE))
  
  get_field_location <- function(logical_table_name,field_name) {
    z <- column_index[column_index$logical_table==logical_table_name & column_index$column_name==field_name,]
    if (nrow(z)!=1L) stop("字段定位失败：",logical_table_name,".",field_name,"；匹配数=",nrow(z))
    z$physical_table[[1]]
  }
  
  get_pk <- function(logical_table_name) {
    z <- unique(manifest$primary_key[manifest$logical_table==logical_table_name])
    if (length(z)!=1L) stop("主键定位失败：",logical_table_name,"；匹配数=",length(z))
    z[[1]]
  }

  column_check <- rbindlist(lapply(seq_len(nrow(spec)),function(i) {
    row <- spec[i]
    fields <- c("ragender",row$r_hba1c,row$s_hba1c)
    rbindlist(lapply(fields,function(f) {
      z <- column_index[column_index$logical_table==row$Logical_Table & column_index$column_name==f,]
      data.table(
        Country=row$Country,Wave=row$Wave,Year=row$Year,Logical_Table=row$Logical_Table,
        Field=f,Found=nrow(z)==1L,
        Physical_Table=if (nrow(z)==1L) z$physical_table[[1]] else NA_character_
      )
    }))
  }))

  if (any(!column_check$Found)) {

    stop("缺少字段：", paste(column_check[Found==FALSE, paste(Logical_Table, Field, sep=".")], collapse=", "))
  }

  read_wave_hba1c <- function(row) {
    logical_table <- row$Logical_Table
    fields <- c("ragender",row$r_hba1c,row$s_hba1c)
    pk <- get_pk(logical_table)
    
    loc <- setNames(vapply(fields,function(f) get_field_location(logical_table,f),character(1)),fields)
    tabs <- unique(loc)
    aliases <- paste0("t",seq_along(tabs))
    names(aliases) <- tabs
    
    from_sql <- paste0(qi(tabs[[1]])," ",aliases[[tabs[[1]]]])
    if (length(tabs)>1L) {
      for (tab in tabs[-1]) {
        from_sql <- paste0(
          from_sql,
          " INNER JOIN ",qi(tab)," ",aliases[[tab]],
          " ON ",aliases[[tabs[[1]]]],".",qi(pk)," = ",aliases[[tab]],".",qi(pk)
        )
      }
    }
    
    select_field <- function(f,alias) paste0(aliases[[loc[[f]]]],".",qi(f)," AS ",qi(alias))
    
    sql <- paste0(
      "SELECT ",
      aliases[[tabs[[1]]]],".",qi(pk)," AS person_id, ",
      select_field("ragender","ragender"),", ",
      select_field(row$r_hba1c,"husband_hba1c_raw"),", ",
      select_field(row$s_hba1c,"wife_hba1c_raw"),
      " FROM ",from_sql,
      " WHERE ",aliases[[loc[["ragender"]]]],".",qi("ragender")," = 'Male'"
    )
    
    d <- as.data.table(dbGetQuery(con,sql))
    for (v in c("husband_hba1c_raw","wife_hba1c_raw")) d[,(v):=suppressWarnings(as.numeric(get(v)))]
    
    d[,`:=`(
      Country=row$Country,
      Panel=row$Panel,
      Cohort=row$Cohort,
      Wave=row$Wave,
      Year=row$Year,
      Logical_Table=logical_table,
      Original_Unit=row$Original_Unit
    )]

    d
  }

  wave_list <- lapply(seq_len(nrow(spec)),function(i) read_wave_hba1c(spec[i]))
  wide <- rbindlist(wave_list,use.names=TRUE,fill=TRUE)
  
  qc_exclusions <- wide[, .(
    Male_Respondents=.N,
    Nonfinite_Husband=sum(!is.finite(husband_hba1c_raw)),
    Nonfinite_Wife=sum(!is.finite(wife_hba1c_raw)),
    Nonpositive_Husband=sum(is.finite(husband_hba1c_raw)&husband_hba1c_raw<=0),
    Nonpositive_Wife=sum(is.finite(wife_hba1c_raw)&wife_hba1c_raw<=0),
    Pairs_Before_Nonpositive_QC=sum(is.finite(husband_hba1c_raw)&is.finite(wife_hba1c_raw)),
    Pairs_Excluded_Nonpositive=sum(is.finite(husband_hba1c_raw)&is.finite(wife_hba1c_raw)&
                                     (husband_hba1c_raw<=0|wife_hba1c_raw<=0)),
    Pairs_After_QC=sum(is.finite(husband_hba1c_raw)&is.finite(wife_hba1c_raw)&
                         husband_hba1c_raw>0&wife_hba1c_raw>0)
  ), by=.(Country,Panel,Cohort,Wave,Year,Logical_Table,Original_Unit)]

  plot_data <- wide[
    is.finite(husband_hba1c_raw)&is.finite(wife_hba1c_raw)&
      husband_hba1c_raw>0&wife_hba1c_raw>0,
    .(person_id,Country,Panel,Cohort,Wave,Year,Logical_Table,Original_Unit,
      Husband_Raw=husband_hba1c_raw,Wife_Raw=wife_hba1c_raw)
  ]
  
  plot_data[,`:=`(
    Husband=ifelse(Original_Unit=="mmol/mol",0.09148*Husband_Raw+2.152,Husband_Raw),
    Wife=ifelse(Original_Unit=="mmol/mol",0.09148*Wife_Raw+2.152,Wife_Raw),
    Measure="HbA1c",
    Final_Unit="%"
  )]
  
  ukb_cols <- as.data.table(DBI::dbGetQuery(con,
                                            "SELECT TABLE_NAME, COLUMN_NAME FROM information_schema.COLUMNS WHERE TABLE_SCHEMA='UKB_NEW' AND TABLE_NAME REGEXP '^ukb674189_[0-9]+$' AND (COLUMN_NAME REGEXP '^f_30750_[0-9]+_0$' OR COLUMN_NAME REGEXP '^f_53_[0-9]+_0$')"))
  if(anyDuplicated(ukb_cols$COLUMN_NAME)) stop('Duplicate UKB HbA1c/date field locations')
  hb_cols <- ukb_cols[grepl('^f_30750_[0-9]+_0$',COLUMN_NAME)]
  hb_cols[,instance:=as.integer(sub('^f_30750_([0-9]+)_0$','\\1',COLUMN_NAME))]
  if(!0L %in% hb_cols$instance) stop('Missing baseline HbA1c field')
  if(!DBI::dbExistsTable(con,DBI::Id(schema='ANALYSIS_DIABETES',table='UKB_APIM_FORMAL_DYAD_V8')))
    stop('Missing UKB_APIM_FORMAL_DYAD_V8')

  date_cols <- ukb_cols[grepl('^f_53_[0-9]+_0$',COLUMN_NAME)]
  date_cols[,instance:=as.integer(sub('^f_53_([0-9]+)_0$','\\1',COLUMN_NAME))]
  if(!all(hb_cols$instance %in% date_cols$instance))
    stop('HbA1c assessment instance has no matching assessment date')
  get_ukb_col <- function(col) {
    z <- ukb_cols[COLUMN_NAME==col]
    if(nrow(z)!=1L) stop('Cannot locate UKB field: ',col)
    paste0('`UKB_NEW`.',qi(z$TABLE_NAME[[1L]]))
  }

  ukb_dyads <- as.data.table(DBI::dbGetQuery(con,
                                             'SELECT couple_id, wave, h_eid, w_eid FROM `ANALYSIS_DIABETES`.`UKB_APIM_FORMAL_DYAD_V8` WHERE wave IN (1,2)'))
  if(!nrow(ukb_dyads)) stop('UKB formal dyad table is empty')
  ukb_eids <- unique(c(as.character(ukb_dyads$h_eid),as.character(ukb_dyads$w_eid)))

  ukb_measurements <- rbindlist(lapply(hb_cols$instance,function(inst) {
    hb_field <- paste0('f_30750_',inst,'_0')
    dt_field <- paste0('f_53_',inst,'_0')
    ht <- get_ukb_col(hb_field); dt <- get_ukb_col(dt_field)

    sql <- paste0('SELECT h.`f_eid` AS eid, h.',qi(hb_field),' AS hba1c_raw, ',
                  't.',qi(dt_field),' AS assessment_date FROM ',ht,' h ',
                  'INNER JOIN ',dt,' t ON h.`f_eid`=t.`f_eid`')
    z <- as.data.table(DBI::dbGetQuery(con,sql))
    z[,eid:=as.character(eid)]
    z <- z[eid %in% ukb_eids]
    z[,`:=`(instance=inst,hba1c_raw=suppressWarnings(as.numeric(hba1c_raw)),
            assessment_date=as.IDate(assessment_date))]
    z
  }),use.names=TRUE,fill=TRUE)
  if(anyDuplicated(ukb_measurements,by=c('eid','instance')))
    stop('UKB HbA1c measurements have duplicate EID-instance keys')
  ukb_baseline <- ukb_measurements[instance==0L,.(eid,baseline_date=assessment_date)]
  ukb_measurements <- merge(ukb_measurements,ukb_baseline,by='eid',all.x=TRUE,sort=FALSE)
  ukb_measurements[,valid:=is.finite(hba1c_raw)&hba1c_raw>0&!is.na(assessment_date)&!is.na(baseline_date)]
  ukb_measurements[,period:=fifelse(instance==0L & valid,1L,
                                    fifelse(instance>0L & valid & assessment_date>baseline_date,2L,NA_integer_))]

  setorder(ukb_measurements,eid,period,-assessment_date,-instance,na.last=TRUE)
  ukb_chosen <- ukb_measurements[!is.na(period),.SD[1L],by=.(eid,period)]
  for(ukb_wave in 1:2) {
    dy <- ukb_dyads[wave==ukb_wave]
    hb <- ukb_chosen[period==ukb_wave,.(h_eid=eid,husband_hba1c_raw=hba1c_raw)]
    wb <- ukb_chosen[period==ukb_wave,.(w_eid=eid,wife_hba1c_raw=hba1c_raw)]
    dy[,`:=`(h_eid=as.character(h_eid),w_eid=as.character(w_eid))]
    ukb_raw <- merge(merge(dy,hb,by='h_eid',all.x=TRUE,sort=FALSE),wb,by='w_eid',all.x=TRUE,sort=FALSE)
    ukb_raw[,person_id:=couple_id]
    ukb_valid <- ukb_raw[is.finite(husband_hba1c_raw)&is.finite(wife_hba1c_raw)&
                           husband_hba1c_raw>0&wife_hba1c_raw>0]
    if(nrow(ukb_valid)<3L) stop(sprintf('UKB W%d valid HbA1c couples < 3; cannot draw panel',ukb_wave))
    ukb_year <- if(ukb_wave==1L) '2006–2010' else 'All post-baseline follow-up'
    ukb_valid[,`:=`(Country='United Kingdom',Panel='(a)',Cohort='UKB',Wave=ukb_wave,
                    Year=ukb_year,Logical_Table='UKB_APIM_FORMAL_DYAD_V8',Original_Unit='mmol/mol')]
    ukb_plot <- ukb_valid[,.(person_id,Country,Panel,Cohort,Wave,Year,Logical_Table,
                             Original_Unit,Husband_Raw=husband_hba1c_raw,
                             Wife_Raw=wife_hba1c_raw)]
    ukb_plot[,`:=`(Husband=0.09148*Husband_Raw+2.152,
                   Wife=0.09148*Wife_Raw+2.152,Measure='HbA1c',Final_Unit='%')]
    plot_data <- rbindlist(list(plot_data,ukb_plot),use.names=TRUE,fill=TRUE)
    ukb_qc <- data.table(Country='United Kingdom',Panel='(a)',Cohort='UKB',Wave=ukb_wave,
                         Year=ukb_year,Logical_Table='UKB_APIM_FORMAL_DYAD_V8',Original_Unit='mmol/mol',
                         Male_Respondents=nrow(ukb_raw),
                         Nonfinite_Husband=sum(!is.finite(ukb_raw$husband_hba1c_raw)),
                         Nonfinite_Wife=sum(!is.finite(ukb_raw$wife_hba1c_raw)),
                         Nonpositive_Husband=sum(is.finite(ukb_raw$husband_hba1c_raw)&ukb_raw$husband_hba1c_raw<=0),
                         Nonpositive_Wife=sum(is.finite(ukb_raw$wife_hba1c_raw)&ukb_raw$wife_hba1c_raw<=0),
                         Pairs_Before_Nonpositive_QC=sum(is.finite(ukb_raw$husband_hba1c_raw)&is.finite(ukb_raw$wife_hba1c_raw)),
                         Pairs_Excluded_Nonpositive=sum(is.finite(ukb_raw$husband_hba1c_raw)&is.finite(ukb_raw$wife_hba1c_raw)&
                                                          (ukb_raw$husband_hba1c_raw<=0|ukb_raw$wife_hba1c_raw<=0)),
                         Pairs_After_QC=nrow(ukb_valid))
    qc_exclusions <- rbindlist(list(qc_exclusions,ukb_qc),use.names=TRUE,fill=TRUE)
  }
  
  normality_test <- function(x,y) {
    z <- cbind(x,y)
    z <- z[complete.cases(z),,drop=FALSE]
    
    if (nrow(z)<3L) return(list(normal=FALSE,p=NA_real_,test="Insufficient data"))
    
    if (requireNamespace("psych",quietly=TRUE)) {
      m <- tryCatch(psych::mardia(z,plot=FALSE),error=function(e) NULL)
      if (!is.null(m)) {
        p_skew <- suppressWarnings(as.numeric(m$p.skew))
        p_kurt <- suppressWarnings(as.numeric(m$p.kurt))
        if (length(p_skew)==1L && length(p_kurt)==1L && is.finite(p_skew) && is.finite(p_kurt)) {
          p_joint <- min(p_skew,p_kurt)
          return(list(normal=(p_skew>NORMALITY_ALPHA && p_kurt>NORMALITY_ALPHA),p=p_joint,test="Mardia"))
        }
      }
    }
    
    set.seed(20261001)
    xx <- if (length(x)>5000) sample(x,5000) else x
    yy <- if (length(y)>5000) sample(y,5000) else y
    px <- tryCatch(shapiro.test(xx)$p.value,error=function(e) NA_real_)
    py <- tryCatch(shapiro.test(yy)$p.value,error=function(e) NA_real_)
    p_joint <- suppressWarnings(min(c(px,py),na.rm=TRUE))
    if (!is.finite(p_joint)) p_joint <- NA_real_
    list(normal=is.finite(px)&&is.finite(py)&&px>NORMALITY_ALPHA&&py>NORMALITY_ALPHA,
         p=p_joint,test="Marginal Shapiro fallback")
  }
  
  calc_corr <- function(d) {
    n <- nrow(d)
    norm <- normality_test(d$Husband,d$Wife)
    method <- if (isTRUE(norm$normal)) "pearson" else "spearman"
    ct <- suppressWarnings(cor.test(d$Husband,d$Wife,method=method,exact=FALSE))
    
    data.table(
      N=n,
      Normality_Test=norm$test,
      Normality_P=norm$p,
      Correlation_Method=ifelse(method=="pearson","Pearson","Spearman"),
      Correlation=unname(ct$estimate),
      P_Value=ct$p.value
    )
  }
  
  corr <- plot_data[,calc_corr(.SD),by=.(Country,Panel,Cohort,Wave,Year,Logical_Table,Original_Unit,Final_Unit)]
  corr[,Correlation_Label:=ifelse(
    P_Value<0.001,
    sprintf("R=%.2f, P<0.001",Correlation),
    sprintf("R=%.2f, P=%.3f",Correlation,P_Value)
  )]

  dbWriteTable(con,"FIGURE_HBA1C_PLOT_DATA",as.data.frame(plot_data),overwrite=TRUE,row.names=FALSE)
  dbWriteTable(con,"FIGURE_HBA1C_CORRELATION",as.data.frame(corr),overwrite=TRUE,row.names=FALSE)
  dbWriteTable(con,"FIGURE_HBA1C_QC_EXCLUSIONS",as.data.frame(qc_exclusions),overwrite=TRUE,row.names=FALSE)

  try(DBI::dbDisconnect(con),silent=TRUE)
}
plot_data <- data.table::as.data.table(plot_data)
corr <- data.table::as.data.table(corr)

NC_NAVY <- "#20344F"
NC_LIGHT <- "#E9F0F5"
NC_GRID <- "#E7EDF2"
NC_COUNTRY <- c("United Kingdom"="#3569A3", "China"="#008C95",
                "England"="#B077A7", "United States"="#D96B4D")

make_single_panel <- function(d,ci,accent,header) {
  if (nrow(d)<3L || nrow(ci)!=1L) stop("Missing/duplicate panel data: ",header)
  method_symbol <- if (ci$Correlation_Method[[1]]=="Spearman") "rho" else "italic(r)"
  r_value <- sprintf("%.2f",as.numeric(ci$Correlation[[1]]))
  p_value <- as.numeric(ci$P_Value[[1]])
  p_label <- if (is.finite(p_value) && p_value<0.001) "italic(P)<0.001" else sprintf("italic(P)==%.3f",p_value)
  stat_label <- sprintf("atop(%s==%s,%s)",method_symbol,r_value,p_label)
  fit <- stats::lm(Wife ~ Husband,data=as.data.frame(d))
  fit_grid <- data.frame(Husband=seq(0,20,length.out=201))
  fit_ci <- stats::predict(fit,newdata=fit_grid,interval="confidence",level=0.95)
  fit_grid$fit <- fit_ci[,"fit"]
  fit_grid$lwr <- fit_ci[,"lwr"]
  fit_grid$upr <- fit_ci[,"upr"]
  d <- data.table::copy(d)
  d[,Strip_Label:=header]
  fit_grid$Strip_Label <- header
  ggplot(d,aes(Husband,Wife)) +
    geom_hline(yintercept=c(5,10,15),linewidth=0.22,colour=NC_GRID) +
    geom_vline(xintercept=c(5,10,15),linewidth=0.22,colour=NC_GRID) +
    geom_abline(intercept=0,slope=1,linewidth=0.42,colour="#A6B7C9",linetype="dotted") +
    geom_ribbon(data=fit_grid,aes(x=Husband,ymin=lwr,ymax=upr),inherit.aes=FALSE,
                fill=accent,alpha=0.055) +
    geom_line(data=fit_grid,aes(x=Husband,y=fit),inherit.aes=FALSE,
              colour=accent,alpha=0.52,linewidth=0.58,lineend="round") +
    geom_point(colour=accent,alpha=0.19,size=0.36,shape=16) +
    annotate("label",x=0.55,y=19.45,label=stat_label,parse=TRUE,
             hjust=0,vjust=1,size=2.55,family=FONT_FAMILY,
             label.size=0,fill="white",colour=NC_NAVY) +
    facet_wrap(~Strip_Label,nrow=1,strip.position="top") +
    scale_x_continuous(breaks=seq(0,20,5),expand=c(0,0)) +
    scale_y_continuous(breaks=seq(0,20,5),expand=c(0,0)) +
    coord_fixed(ratio=1,xlim=c(0,20),ylim=c(0,20),expand=FALSE,clip="on") +
    labs(x=NULL,y=NULL) +
    theme_minimal(base_family=FONT_FAMILY,base_size=10) +
    theme(panel.grid=element_blank(),
          panel.border=element_rect(colour="#B8C7D5",fill=NA,linewidth=0.34),
          strip.background=element_rect(fill=NC_LIGHT,colour=NA),
          strip.text=element_text(family=FONT_FAMILY,face="bold",size=9,colour=NC_NAVY,
                                  margin=margin(2.5,0,2.5,0,"pt")),
          axis.text=element_text(size=7.7,colour=NC_NAVY),
          axis.ticks=element_line(colour="#AAB8C6",linewidth=0.24),
          axis.ticks.length=grid::unit(1.0,"mm"),
          plot.margin=margin(1.5,1.5,1.5,1.5,"mm"))
}

make_figure <- function() {
  rows <- list(
    list(letter="a",country="United Kingdom",cohort="UKB",
         years=c("2006–2010","All post-baseline follow-up"),headers=c("2006–2010","Post-baseline")),
    list(letter="b",country="China",cohort="CHARLS",years=c("2011","2015"),headers=c("2011","2015")),
    list(letter="c",country="England",cohort="ELSA",years=c("2011","2013","2017"),headers=c("2011","2013","2017")),
    list(letter="d",country="United States",cohort="HRS",years=c("2010","2012","2014","2016"),headers=c("2010","2012","2014","2016"))
  )
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout=grid::grid.layout(
    nrow=7,ncol=6,
    widths=grid::unit.c(grid::unit(0.33,"in"),grid::unit(0.70,"in"),rep(grid::unit(2.55,"in"),4)),
    heights=grid::unit.c(grid::unit(0.44,"in"),grid::unit(0.24,"in"),
                         rep(grid::unit(2.48,"in"),4),grid::unit(0.30,"in"))
  )))
  grid::grid.text("Spousal concordance in glycated haemoglobin",
                  x=grid::unit(0.02,"npc"),y=grid::unit(0.7,"npc"),just="left",
                  gp=grid::gpar(fontfamily=FONT_FAMILY,fontface="bold",fontsize=17,col=NC_NAVY),
                  vp=grid::viewport(layout.pos.row=1,layout.pos.col=2:6))
  grid::grid.text("Dotted: identity   |   Coloured: linear fit across 0–20% (95% CI)   |   Points: paired HbA1c",
                  x=grid::unit(0.02,"npc"),just="left",
                  gp=grid::gpar(fontfamily=FONT_FAMILY,fontsize=9,col="#6C7D90"),
                  vp=grid::viewport(layout.pos.row=2,layout.pos.col=2:6))
  grid::grid.text("Wife's HbA1c (%)",rot=90,
                  gp=grid::gpar(fontfamily=FONT_FAMILY,fontface="bold",fontsize=11,col=NC_NAVY),
                  vp=grid::viewport(layout.pos.row=3:6,layout.pos.col=1))
  grid::grid.text("Husband's HbA1c (%)",
                  gp=grid::gpar(fontfamily=FONT_FAMILY,fontface="bold",fontsize=11,col=NC_NAVY),
                  vp=grid::viewport(layout.pos.row=7,layout.pos.col=3:6))
  for (ri in seq_along(rows)) {
    z <- rows[[ri]]
    accent <- unname(NC_COUNTRY[z$country])
    grid::pushViewport(grid::viewport(layout.pos.row=ri+2,layout.pos.col=2))
    grid::grid.lines(x=grid::unit(c(0.12,0.12),"npc"),y=grid::unit(c(0.07,0.93),"npc"),
                     gp=grid::gpar(col=accent,lwd=2.6))
    grid::grid.text(paste0(z$letter,"  ",z$country," (",z$cohort,")"),rot=90,
                    x=grid::unit(0.57,"npc"),
                    gp=grid::gpar(fontfamily=FONT_FAMILY,fontface="bold",fontsize=10.5,col=NC_NAVY))
    grid::popViewport()
    for (j in seq_along(z$years)) {
      dd <- plot_data[Country==z$country & Year==z$years[[j]]]
      cc <- corr[Country==z$country & Year==z$years[[j]]]
      p <- make_single_panel(dd,cc,accent,z$headers[[j]])
      print(p,newpage=FALSE,vp=grid::viewport(layout.pos.row=ri+2,layout.pos.col=j+2))
    }
  }
  grid::popViewport()
  invisible(NULL)
}

hba1c_pdf <- file.path(OUTPUT_DIR,"Figure_Spousal_HbA1c_Concordance.pdf")
hba1c_tif <- file.path(OUTPUT_DIR,"Figure_Spousal_HbA1c_Concordance.tiff")
hba1c_png <- file.path(OUTPUT_DIR,"Figure_Spousal_HbA1c_Concordance.png")
FIG_W <- 11.7
FIG_H <- 11.45
render_figure <- function(open_device,filename) {
  open_device(filename)
  tryCatch(make_figure(),finally=grDevices::dev.off())
}
render_figure(function(path) grDevices::pdf(path,width=FIG_W,height=FIG_H,
                                            family=FONT_FAMILY,useDingbats=FALSE,bg="white"),hba1c_pdf)
render_figure(function(path) grDevices::tiff(path,width=FIG_W,height=FIG_H,units="in",
                                             res=600,compression="lzw",bg="white"),hba1c_tif)
render_figure(function(path) grDevices::png(path,width=FIG_W,height=FIG_H,units="in",
                                            res=600,bg="white"),hba1c_png)
