rm(list=ls())

library(DBI)
library(RMariaDB)
library(data.table)

options(digits=10, scipen=999)

DB_HOST <- "127.0.0.1"
DB_PORT <- 3306L
DB_USER <- "gzzjl"
DB_PASSWORD <- Sys.getenv("APIM_DB_PASSWORD")
DB_NAME <- "ANALYSIS_DIABETES"

WAVE_MAP <- rbindlist(list(
  data.table(Dataset="CHARLS", Country="China",   Table="Table S6", Wave=1:4,   Year=c("2011","2013","2015","2018")),
  data.table(Dataset="ELSA",   Country="England", Table="Table S7", Wave=5:9,   Year=c("2011","2013","2015","2017","2019")),
  data.table(Dataset="HRS",    Country="United States",      Table="Table S8", Wave=10:14, Year=c("2010","2012","2014","2016","2018")),
  data.table(Dataset="MHAS",   Country="Mexico",  Table="Table S9", Wave=3:5,   Year=c("2012","2015","2018")),
  data.table(Dataset="SHARE",  Country="Europe(ELSA)",  Table="Table S10",Wave=4:8,   Year=c("2011","2013","2015","2017","2019")),
  data.table(Dataset="UKB", Country="Europe(UKB)",Table="Table S11",Wave=1:2,Year=c("2006–2010","2011 onwards"))
))

SCRIPT_DIR <- local({
  script_name <- "02_concordance_tables.R"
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

RESULT_DIR <- file.path(SCRIPT_DIR,"APIM_DIABETES_SAMEWAVE_6EXPOSURES_SES_BETA_OR","Table_S6-S11_Spousal_Concordance")
dir.create(RESULT_DIR,recursive=TRUE,showWarnings=FALSE)

con <- dbConnect(
  RMariaDB::MariaDB(),
  host=DB_HOST,
  port=DB_PORT,
  user=DB_USER,
  password=DB_PASSWORD,
  dbname=DB_NAME
)

on.exit(try(dbDisconnect(con),silent=TRUE),add=TRUE)

manifest <- as.data.table(dbReadTable(con,"APIM_BUILD_MANIFEST",check.names=FALSE))
column_index <- as.data.table(dbReadTable(con,"COLUMN_INDEX",check.names=FALSE))
column_metadata <- as.data.table(dbReadTable(con,"COLUMN_METADATA",check.names=FALSE))

required_manifest <- c("logical_table","physical_table","part_number","primary_key")
required_index <- c("logical_table","physical_table","part_number","column_name","is_primary_key","column_position")

check_cols <- function(x,required,name) {
  miss <- setdiff(required,names(x))
  if (length(miss)) stop(name," 缺少字段：",paste(miss,collapse=", "),"\n实际字段：",paste(names(x),collapse=", "))
}

check_cols(manifest,required_manifest,"APIM_BUILD_MANIFEST")
check_cols(column_index,required_index,"COLUMN_INDEX")

expected_logical_tables <- paste0(WAVE_MAP[Dataset!="UKB"]$Dataset,"_wave",WAVE_MAP[Dataset!="UKB"]$Wave)
missing_logical_tables <- setdiff(expected_logical_tables,unique(manifest$logical_table))
if (length(missing_logical_tables)) stop("APIM_BUILD_MANIFEST 缺少逻辑表：",paste(missing_logical_tables,collapse=", "))

sql_quote_ident <- function(x) as.character(dbQuoteIdentifier(con,x))

get_pk <- function(target_table) {
  x <- unique(na.omit(manifest[logical_table==target_table,primary_key]))
  if (!length(x)) {
    x <- unique(column_index[logical_table==target_table & as.character(is_primary_key) %in% c("1","TRUE","T"),column_name])
  }
  if (length(x)!=1L) stop(target_table,": 无法唯一确定主键。候选=",paste(x,collapse=", "))
  x
}

find_physical_column <- function(target_table,target_column) {
  x <- column_index[logical_table==target_table & column_name==target_column][order(part_number,column_position)]
  if (!nrow(x)) return(NA_character_)
  x$physical_table[1L]
}

read_needed_columns <- function(target_table,needed) {
  pk <- get_pk(target_table)
  needed <- unique(c(pk,needed))
  available <- unique(column_index[logical_table==target_table,column_name])
  
  needed <- intersect(needed,available)
  non_pk <- setdiff(needed,pk)
  physical_lookup <- vapply(non_pk,function(target_column) find_physical_column(target_table,target_column),character(1))
  if (anyNA(physical_lookup)) stop(target_table,": 部分字段无法定位到物理表：",paste(non_pk[is.na(physical_lookup)],collapse=", "))
  groups <- split(non_pk,physical_lookup)
  
  first_part <- manifest[logical_table==target_table][order(part_number)]$physical_table[1L]
  if (is.na(first_part) || !nzchar(first_part)) stop(target_table,": APIM_BUILD_MANIFEST 中找不到物理表。")
  out <- as.data.table(dbGetQuery(con,paste0("SELECT ",sql_quote_ident(pk)," FROM ",sql_quote_ident(first_part))))
  if (anyDuplicated(out[[pk]])) stop(first_part,": 主键 ",pk," 在物理表中不唯一。")
  
  for (pt in names(groups)) {
    cols <- groups[[pt]]
    if (!length(cols)) next
    qcols <- paste(vapply(c(pk,cols),sql_quote_ident,character(1)),collapse=", ")

    tmp <- as.data.table(dbGetQuery(con,paste0("SELECT ",qcols," FROM ",sql_quote_ident(pt))))
    if (anyDuplicated(tmp[[pk]])) stop(pt,": 主键 ",pk," 在物理表中不唯一。")
    out <- merge(out,tmp,by=pk,all.x=TRUE,sort=FALSE)
  }
  
  out
}

clean_text <- function(x) {
  y <- trimws(tolower(as.character(x)))
  y[y %in% c("","na","nan","null",".")] <- NA_character_
  y
}

as_binary_existing <- function(x,var_name) {
  if (is.logical(x)) return(as.integer(x))
  
  xn <- suppressWarnings(as.numeric(as.character(x)))
  vals_num <- sort(unique(xn[!is.na(xn)]))
  if (length(vals_num) && all(vals_num %in% c(0,1))) return(as.integer(xn))
  
  y <- clean_text(x)
  yes <- c("1","yes","y","true","present","positive")
  no <- c("0","no","n","false","absent","negative")
  observed <- unique(y[!is.na(y)])
  
  if (length(observed) && all(observed %in% c(yes,no))) {
    return(fifelse(y %in% yes,1L,fifelse(y %in% no,0L,NA_integer_)))
  }
  
  stop(
    var_name," 不是可识别的二分类变量。\n",
    "实际非缺失值示例：",paste(head(observed,20L),collapse=", ")
  )
}

as_continuous <- function(x,var_name) {
  z <- suppressWarnings(as.numeric(as.character(x)))
  bad <- !is.na(x) & is.na(z)
  if (any(bad)) {
    vals <- unique(as.character(x[bad]))
    stop(var_name," 含无法转换为数值的非缺失值：",paste(head(vals,20L),collapse=", "))
  }
  z
}

kappa_2x2 <- function(h,w) {
  ok <- !is.na(h) & !is.na(w)
  h <- h[ok]
  w <- w[ok]
  n <- length(h)
  
  if (!n) return(list(n=0L,kappa=NA_real_,p=NA_real_,counts=rep(0L,4L)))
  
  n00 <- sum(h==0L & w==0L)
  n01 <- sum(h==0L & w==1L)
  n10 <- sum(h==1L & w==0L)
  n11 <- sum(h==1L & w==1L)
  
  po <- (n00+n11)/n
  ph1 <- (n10+n11)/n
  pw1 <- (n01+n11)/n
  pe <- ph1*pw1+(1-ph1)*(1-pw1)
  kappa <- if (abs(1-pe)<.Machine$double.eps) NA_real_ else (po-pe)/(1-pe)
  
  if (is.na(kappa) || n<=1L) {
    p <- NA_real_
  } else {
    pvec <- c(n00,n01,n10,n11)/n
    kappa_from_prob <- function(q) {
      q <- q/sum(q)
      po_q <- q[1L]+q[4L]
      ph1_q <- q[3L]+q[4L]
      pw1_q <- q[2L]+q[4L]
      pe_q <- ph1_q*pw1_q+(1-ph1_q)*(1-pw1_q)
      if (abs(1-pe_q)<.Machine$double.eps) return(NA_real_)
      (po_q-pe_q)/(1-pe_q)
    }
    eps <- 1e-7
    grad <- numeric(4L)
    for (j in 1:4) {
      qp <- pvec; qm <- pvec
      qp[j] <- qp[j]+eps; qm[j] <- qm[j]-eps
      grad[j] <- (kappa_from_prob(qp)-kappa_from_prob(qm))/(2*eps)
    }
    Sigma <- diag(pvec)-tcrossprod(pvec)
    var_kappa <- as.numeric(crossprod(grad,Sigma%*%grad))/n
    se_kappa <- if (is.finite(var_kappa) && var_kappa>0) sqrt(var_kappa) else NA_real_
    z_kappa <- if (is.finite(se_kappa) && se_kappa>0) kappa/se_kappa else NA_real_
    p <- if (is.finite(z_kappa)) 2*pnorm(-abs(z_kappa)) else NA_real_
  }
  
  list(n=n,kappa=kappa,p=p,counts=c(n00,n01,n10,n11))
}

fmt_npct <- function(n,N) {
  if (!N) return("0 (NA)")
  sprintf("%d (%.1f)",n,100*n/N)
}

fmt_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p<0.001) return("<0.001")
  sprintf("%.3f",p)
}

VARIABLES <- data.table(
  Key=c("loneliness","socialpart","lifesat","sleep","depress","gactx","diabetes"),
  Characteristic=c(
    "High loneliness",
    "Social participation",
    "Low life satisfaction",
    "Sleep problem",
    "Depression",
    "Physical activity",
    "Diabetes"
  ),
  Rule=c(
    "continuous_high",
    "existing_binary",
    "continuous_low",
    "existing_binary",
    "existing_binary",
    "existing_binary",
    "existing_binary"
  )
)

UKB_DYAD_TABLE <- "UKB_APIM_FORMAL_DYAD_V8"
ukb_required <- c("couple_id","wave","h_loneliness_z","w_loneliness_z","h_socialpart","w_socialpart","h_sleep","w_sleep","h_depress","w_depress","h_gactx","w_gactx","h_diabetes","w_diabetes")
ukb_actual <- DBI::dbListFields(con,DBI::Id(schema="ANALYSIS_DIABETES",table=UKB_DYAD_TABLE))
if(length(setdiff(ukb_required,ukb_actual))) stop("UKB V8夫妻表缺少：",paste(setdiff(ukb_required,ukb_actual),collapse=", "))

analyze_ukb_wave <- function(wave,year) {
  cols <- paste(vapply(ukb_required,sql_quote_ident,character(1)),collapse=", ")
  d <- as.data.table(dbGetQuery(con,paste0("SELECT ",cols," FROM ","`ANALYSIS_DIABETES`.",sql_quote_ident(UKB_DYAD_TABLE)," WHERE wave=",as.integer(wave))))
  if(anyDuplicated(d$couple_id)) stop("UKB Wave ",wave,"夫妻重复")
  ans <- vector("list",nrow(VARIABLES))
  for(i in seq_len(nrow(VARIABLES))) {
    key <- VARIABLES$Key[i];label <- VARIABLES$Characteristic[i]
    if(key=="lifesat") {
      ans[[i]] <- data.table(Dataset="UKB",Wave=wave,Year=year,Characteristic=label,n=NA_integer_,`H-W-`=NA_character_,`H-W+`=NA_character_,`H+W-`=NA_character_,`H+W+`=NA_character_,Kappa=NA_real_,P_value=NA_character_,Status="Not measured in UKB V8")
      next
    }
    suffix <- if(key=="loneliness") "loneliness_z" else key
    hc <- paste0("h_",suffix);wc <- paste0("w_",suffix)
    if(key=="loneliness") {
      h <- as.integer(as_continuous(d[[hc]],hc)>0);ww <- as.integer(as_continuous(d[[wc]],wc)>0)
    } else {
      h <- as_binary_existing(d[[hc]],hc);ww <- as_binary_existing(d[[wc]],wc)
    }
    z <- kappa_2x2(h,ww);cc <- z$counts
    ans[[i]] <- data.table(Dataset="UKB",Wave=wave,Year=year,Characteristic=label,n=z$n,`H-W-`=fmt_npct(cc[1L],z$n),`H-W+`=fmt_npct(cc[2L],z$n),`H+W-`=fmt_npct(cc[3L],z$n),`H+W+`=fmt_npct(cc[4L],z$n),Kappa=round(z$kappa,3),P_value=fmt_p(z$p),Status="OK")
  }
  rbindlist(ans,fill=TRUE)
}

analyze_wave <- function(dataset,wave,year) {
  logical_table <- paste0(dataset,"_wave",wave)
  
  rvars <- paste0("r",wave,VARIABLES$Key)
  svars <- paste0("s",wave,VARIABLES$Key)
  needed <- c("ragender",rvars,svars)

  d <- read_needed_columns(logical_table,needed)
  
  if (!"ragender" %in% names(d)) stop(logical_table,": 缺少 ragender。")
  male <- clean_text(d$ragender) %in% c("male","m","1")
  d <- d[male==TRUE]

  ans <- vector("list",nrow(VARIABLES))
  
  for (i in seq_len(nrow(VARIABLES))) {
    key <- VARIABLES$Key[i]
    label <- VARIABLES$Characteristic[i]
    rule <- VARIABLES$Rule[i]
    rv <- paste0("r",wave,key)
    sv <- paste0("s",wave,key)
    
    if (!all(c(rv,sv) %in% names(d))) {
      ans[[i]] <- data.table(
        Dataset=dataset,Wave=wave,Year=year,Characteristic=label,
        n=NA_integer_,`H-W-`=NA_character_,`H-W+`=NA_character_,
        `H+W-`=NA_character_,`H+W+`=NA_character_,
        Kappa=NA_real_,P_value=NA_character_,
        Status=paste0("Not available: ",paste(setdiff(c(rv,sv),names(d)),collapse=", "))
      )
      next
    }
    
    if (rule=="continuous_high") {
      h <- as.integer(as_continuous(d[[rv]],rv)>0)
      w <- as.integer(as_continuous(d[[sv]],sv)>0)
    } else if (rule=="continuous_low") {
      h <- as.integer(as_continuous(d[[rv]],rv)<0)
      w <- as.integer(as_continuous(d[[sv]],sv)<0)
    } else {
      h <- as_binary_existing(d[[rv]],rv)
      w <- as_binary_existing(d[[sv]],sv)
    }
    
    z <- kappa_2x2(h,w)
    cc <- z$counts
    
    ans[[i]] <- data.table(
      Dataset=dataset,Wave=wave,Year=year,Characteristic=label,
      n=z$n,
      `H-W-`=fmt_npct(cc[1L],z$n),
      `H-W+`=fmt_npct(cc[2L],z$n),
      `H+W-`=fmt_npct(cc[3L],z$n),
      `H+W+`=fmt_npct(cc[4L],z$n),
      Kappa=round(z$kappa,3),
      P_value=fmt_p(z$p),
      Status="OK"
    )
  }
  
  rbindlist(ans,fill=TRUE)
}

schema_qc <- rbindlist(lapply(seq_len(nrow(WAVE_MAP)),function(i) {
  dataset <- WAVE_MAP$Dataset[i]
  wave <- WAVE_MAP$Wave[i]
  year <- WAVE_MAP$Year[i]
  logical_table <- paste0(dataset,"_wave",wave)
  if(dataset=="UKB") return(data.table(Dataset=dataset,Wave=wave,Year=year,Logical_Table=UKB_DYAD_TABLE,Field=ukb_required,Exists=ukb_required %in% ukb_actual))
  
  expected <- c(
    "ragender",
    paste0("r",wave,VARIABLES$Key),
    paste0("s",wave,VARIABLES$Key)
  )
  available <- unique(column_index[which(column_index[["logical_table"]]==logical_table),column_name])
  data.table(
    Dataset=dataset,
    Wave=wave,
    Year=year,
    Logical_Table=logical_table,
    Field=expected,
    Exists=expected %in% available
  )
}),fill=TRUE)

fwrite(
  schema_qc,
  file.path(RESULT_DIR,"Table_S6-S11_Field_Audit.csv"),
  bom=TRUE
)

all_results <- rbindlist(lapply(seq_len(nrow(WAVE_MAP)),function(i) {
  if(WAVE_MAP$Dataset[i]=="UKB") return(analyze_ukb_wave(WAVE_MAP$Wave[i],WAVE_MAP$Year[i]))
  analyze_wave(
    dataset=WAVE_MAP$Dataset[i],
    wave=WAVE_MAP$Wave[i],
    year=WAVE_MAP$Year[i]
  )
}),fill=TRUE)

all_results[,Dataset:=factor(Dataset,levels=c("CHARLS","ELSA","HRS","MHAS","SHARE","UKB"))]
all_results[,Characteristic:=factor(
  Characteristic,
  levels=VARIABLES$Characteristic
)]
setorder(all_results,Dataset,Characteristic,Wave)
all_results[,Dataset:=as.character(Dataset)]
all_results[,Characteristic:=as.character(Characteristic)]

table_info <- unique(WAVE_MAP[,.(Dataset,Country,Table)])

for (i in seq_len(nrow(table_info))) {
  ds <- table_info$Dataset[i]
  country <- table_info$Country[i]
  tabno <- table_info$Table[i]
  
  x <- all_results[Dataset==ds]
  x[,Variable:=Characteristic]
  x[,Characteristic:=NULL]
  
  setcolorder(x,c(
    "Variable","Year","n","H-W-","H-W+","H+W-","H+W+",
    "Kappa","P_value","Dataset","Wave","Status"
  ))
  
  fn <- file.path(RESULT_DIR,paste0(gsub(" ","_",tabno),"_",country,"_Spousal_Concordance.csv"))
  fwrite(x,fn,bom=TRUE)
  
  publication_x <- x[,.(Variable,Year,n,`H-W-`,`H-W+`,`H+W-`,`H+W+`,Kappa,P_value)]
  pub_fn <- file.path(RESULT_DIR,paste0(gsub(" ","_",tabno),"_",gsub("[ ()]","_",country),"_Publication.csv"))
  fwrite(publication_x,pub_fn,bom=TRUE)

}

fwrite(all_results,file.path(RESULT_DIR,"Table_S6-S11_All_Spousal_Concordance.csv"),bom=TRUE)

qc <- all_results[,.(Dataset,Wave,Year,Characteristic,n,Status)]
fwrite(qc,file.path(RESULT_DIR,"Table_S6-S11_QC.csv"),bom=TRUE)

field_dictionary <- copy(VARIABLES)
field_dictionary[,Husband_Field_Pattern:=paste0("r{wave}",Key)]
field_dictionary[,Wife_Field_Pattern:=paste0("s{wave}",Key)]
field_dictionary[,Definition:=fcase(
  Rule=="continuous_high","value > 0",
  Rule=="continuous_low","value < 0",
  default="existing cleaned binary coding"
)]
fwrite(
  field_dictionary,
  file.path(RESULT_DIR,"Table_S6-S11_Variable_Definitions.csv"),
  bom=TRUE
)
