rm(list=ls())

library(DBI)
library(RMariaDB)
library(data.table)
library(lavaan)

options(stringsAsFactors=FALSE, digits=10, scipen=999)

DB_NAME <- "ANALYSIS_DIABETES"
DB_HOST <- "127.0.0.1"
DB_PORT <- 3306
DB_USER <- "gzzjl"
DB_PASSWORD <- Sys.getenv("APIM_DB_PASSWORD")

MIN_FIML_N <- 200L

PRIMARY_MODIFIERS <- c("loneliness","socialpart","lifesat","sleep","depress","gactx")
ADDITIONAL_MODIFIERS <- c("education")
ALL_MODIFIERS <- c(PRIMARY_MODIFIERS,ADDITIONAL_MODIFIERS)

SES_LEVELS <- c("Low","median","High")
SES_FILE_TAG <- c(Low="lowSES",median="medianSES",High="highSES")

SCRIPT_DIR <- local({
  script_name <- "07_samewave_sensitivity.R"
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

OUTPUT_DIR <- file.path(SCRIPT_DIR,"APIM_DIABETES_SENSITIVITY_SAMEWAVE_UKB_PERIOD_CORRECTED")
dir.create(OUTPUT_DIR,recursive=TRUE,showWarnings=FALSE)

connect_mysql <- function(dbname) {
  args <- list(drv=RMariaDB::MariaDB(),host=DB_HOST,port=DB_PORT,user=DB_USER,dbname=dbname,bigint="character")
  if (nzchar(DB_PASSWORD)) args$password <- DB_PASSWORD
  do.call(DBI::dbConnect,args)
}

con <- connect_mysql(DB_NAME)
on.exit(try(DBI::dbDisconnect(con),silent=TRUE),add=TRUE)

manifest <- as.data.table(DBI::dbReadTable(con,"APIM_BUILD_MANIFEST",check.names=FALSE))
column_index <- as.data.table(DBI::dbReadTable(con,"COLUMN_INDEX",check.names=FALSE))
column_metadata <- as.data.table(DBI::dbReadTable(con,"COLUMN_METADATA",check.names=FALSE))

required_manifest_cols <- c("logical_table","physical_table","part_number","primary_key")
required_index_cols <- c("logical_table","physical_table","part_number","column_name","is_primary_key","column_position")
required_metadata_cols <- c("logical_table","column_name","is_factor","is_ordered","factor_levels","variable_label")

check_schema <- function(dt,required,name) {
  missing <- setdiff(required,names(dt))
  if (length(missing)) stop(name," 缺少字段：",paste(missing,collapse=", "),"\n实际字段：",paste(names(dt),collapse=", "))
}

check_schema(manifest,required_manifest_cols,"APIM_BUILD_MANIFEST")
check_schema(column_index,required_index_cols,"COLUMN_INDEX")
check_schema(column_metadata,required_metadata_cols,"COLUMN_METADATA")

WAVES <- rbindlist(list(
  data.table(Dataset="HRS",Wave=10:14),
  data.table(Dataset="CHARLS",Wave=1:4),
  data.table(Dataset="ELSA",Wave=5:9),
  data.table(Dataset="MHAS",Wave=3:5),
  data.table(Dataset="SHARE",Wave=4:8),
  data.table(Dataset="UKB",Wave=1:2)
))
WAVES[,Logical_Table:=paste0(Dataset,"_wave",Wave)]

decode_metadata_levels <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character(0))
  strsplit(x,"\u001F",fixed=TRUE)[[1L]]
}

restore_metadata <- function(dt,target_table) {
  meta <- column_metadata[which(column_metadata[["logical_table"]] == target_table)]
  if (!nrow(meta)) stop("COLUMN_METADATA不存在：",target_table)
  
  for (i in seq_len(nrow(meta))) {
    nm <- meta$column_name[i]
    if (!nm %in% names(dt)) next
    
    if (!is.na(meta$is_factor[i]) && as.integer(meta$is_factor[i])==1L) {
      lev <- decode_metadata_levels(meta$factor_levels[i])
      if (length(lev)) dt[[nm]] <- factor(as.character(dt[[nm]]),levels=lev,ordered=!is.na(meta$is_ordered[i]) && as.integer(meta$is_ordered[i])==1L)
    }
    
    lab <- meta$variable_label[i]
    if (!is.na(lab) && nzchar(lab)) attr(dt[[nm]],"label") <- lab
  }
  
  dt
}

read_logical_wave <- function(target_table) {
  m <- manifest[which(manifest[["logical_table"]] == target_table)][order(part_number)]
  if (!nrow(m)) stop("APIM_BUILD_MANIFEST不存在：",target_table)
  
  pk <- unique(m$primary_key)
  if (length(pk)!=1L) stop(target_table," primary_key不唯一。")
  
  parts <- vector("list",nrow(m))
  
  for (i in seq_len(nrow(m))) {
    tb <- m$physical_table[i]

    x <- as.data.table(DBI::dbReadTable(con,tb,check.names=FALSE))
    
    if (!pk %in% names(x)) stop(tb," 缺少主键 ",pk)
    if (anyNA(x[[pk]])) stop(tb," 主键存在NA。")
    if (anyDuplicated(x[[pk]])) stop(tb," 主键重复。")
    
    parts[[i]] <- x
  }
  
  ids <- as.character(parts[[1L]][[pk]])
  out <- copy(parts[[1L]])
  
  if (length(parts)>1L) {
    for (i in 2:length(parts)) {
      p <- parts[[i]]
      
      if (!setequal(ids,as.character(p[[pk]]))) stop(m$physical_table[i]," 与part001主键集合不一致。")
      
      dup <- intersect(setdiff(names(out),pk),setdiff(names(p),pk))
      if (length(dup)) stop(target_table," 分表存在重复字段：",paste(dup,collapse=", "))
      
      setkeyv(out,pk)
      setkeyv(p,pk)
      out <- p[out]
    }
  }
  
  idx <- match(ids,as.character(out[[pk]]))
  if (anyNA(idx)) stop(target_table," 无法恢复part001原始顺序。")
  out <- out[idx]
  
  idx_expected <- column_index[which(column_index[["logical_table"]] == target_table)][order(part_number,column_position)]
  expected_raw <- idx_expected$column_name
  expected <- expected_raw[!duplicated(expected_raw)]

  missing_from_rebuilt <- setdiff(expected,names(out))
  extra_in_rebuilt <- setdiff(names(out),expected)
  
  if (length(missing_from_rebuilt) || length(extra_in_rebuilt)) {
    stop(
      target_table," 重建字段集合与COLUMN_INDEX不一致。\n",
      "COLUMN_INDEX去重后字段数=",length(expected),"；重建字段数=",ncol(out),"。\n",
      "索引有但重建表没有：",if (length(missing_from_rebuilt)) paste(missing_from_rebuilt,collapse=", ") else "<none>","\n",
      "重建表有但索引没有：",if (length(extra_in_rebuilt)) paste(extra_in_rebuilt,collapse=", ") else "<none>"
    )
  }
  
  if (length(expected)!=ncol(out)) stop(target_table," 字段数校验异常：COLUMN_INDEX去重后=",length(expected),"，重建表=",ncol(out))
  setcolorder(out,expected)
  
  out <- restore_metadata(out,target_table)

  list(data=out,pk=pk)
}

read_ukb_v8_wave <- function(wave) {
  table_name <- "UKB_APIM_FORMAL_DYAD_V8"
  if (!DBI::dbExistsTable(con,DBI::Id(schema="ANALYSIS_DIABETES",table=table_name))) stop("UKB V8正式夫妻表不存在：",table_name)
  sql <- paste0("SELECT * FROM `ANALYSIS_DIABETES`.`",table_name,"` WHERE `wave`=",as.integer(wave))
  z <- as.data.table(DBI::dbGetQuery(con,sql))
  if (!nrow(z)) stop("UKB Wave ",wave," 没有正式夫妻记录")
  needed <- c("couple_id","wave","h_eid","w_eid","h_age","w_age","h_diabetes","w_diabetes","h_SES","w_SES","h_education","w_education","h_loneliness_z","w_loneliness_z","h_socialpart","w_socialpart","h_sleep","w_sleep","h_depress","w_depress","h_gactx","w_gactx")
  missing <- setdiff(needed,names(z))
  if(length(missing)) stop("UKB V8实际缺少字段：",paste(missing,collapse=", "))
  if(anyDuplicated(z,by="couple_id")) stop("UKB同一Wave出现重复couple_id")
  edu_label <- function(x) {
    x <- suppressWarnings(as.integer(as.character(x)))
    c("Less than lower secondary","Upper secondary & vocational training","Tertiary")[x]
  }
  exposures <- c("loneliness","socialpart","sleep","depress","gactx")
  make_side <- function(respondent) {
    male <- identical(respondent,"Male")
    out <- data.table(ragender=respondent,SES=as.character(if(male) z$h_SES else z$w_SES))
    out[[paste0("r",wave,"diabetes")]] <- if(male) z$h_diabetes else z$w_diabetes
    out[[paste0("s",wave,"diabetes")]] <- if(male) z$w_diabetes else z$h_diabetes
    out[[paste0("r",wave,"agey")]] <- if(male) z$h_age else z$w_age
    out[[paste0("s",wave,"agey")]] <- if(male) z$w_age else z$h_age
    out[[paste0("r",wave,"education")]] <- edu_label(if(male) z$h_education else z$w_education)
    out[[paste0("s",wave,"education")]] <- edu_label(if(male) z$w_education else z$h_education)
    for(ex in exposures) {
      hcol <- paste0("h_",if(ex=="loneliness") "loneliness_z" else ex)
      wcol <- paste0("w_",if(ex=="loneliness") "loneliness_z" else ex)
      out[[paste0("r",wave,ex)]] <- if(male) z[[hcol]] else z[[wcol]]
      out[[paste0("s",wave,ex)]] <- if(male) z[[wcol]] else z[[hcol]]
    }
    out
  }

  rbindlist(list(make_side("Male"),make_side("Female")),use.names=TRUE)
}

first_existing <- function(dt,candidates) {
  hit <- candidates[candidates %in% names(dt)]
  if (!length(hit)) return(NA_character_)
  hit[1L]
}

normalize_gender <- function(x) {
  z <- trimws(tolower(as.character(x)))
  out <- rep(NA_character_,length(z))
  out[z %in% c("male","m","man","1","1 male","1. male")] <- "Male"
  out[z %in% c("female","f","woman","2","2 female","2. female")] <- "Female"
  out
}

strict_numeric <- function(x,nm) {
  if (is.numeric(x) || is.integer(x)) return(as.numeric(x))
  
  z <- trimws(as.character(x))
  out <- suppressWarnings(as.numeric(z))
  bad <- !is.na(z) & nzchar(z) & is.na(out)
  
  if (any(bad)) stop(nm," 无法安全转为numeric。示例：",paste(head(unique(z[bad]),10L),collapse=" | "))
  
  out
}

strict_binary <- function(x,nm) {
  if (is.factor(x)) x <- as.character(x)
  
  if (is.logical(x)) return(as.numeric(x))
  
  if (is.numeric(x) || is.integer(x)) {
    out <- as.numeric(x)
  } else {
    z <- trimws(tolower(as.character(x)))
    out <- rep(NA_real_,length(z))
    
    out[z %in% c("0","no","none","false","unemployed")] <- 0
    out[z %in% c("1","yes","true","currently working or retired")] <- 1
    
    numeric_z <- suppressWarnings(as.numeric(z))
    use_numeric <- is.na(out) & !is.na(numeric_z)
    out[use_numeric] <- numeric_z[use_numeric]
    
    bad <- !is.na(z) & nzchar(z) & is.na(out)
    if (any(bad)) stop(nm," 无法安全转为0/1。示例：",paste(head(unique(z[bad]),10L),collapse=" | "))
  }
  
  vals <- sort(unique(out[!is.na(out)]))
  if (!all(vals %in% c(0,1))) stop(nm," 不是0/1变量。实际值：",paste(vals,collapse=", "))
  
  out
}

education_binary <- function(x,nm) {
  z <- trimws(as.character(x))
  out <- rep(NA_real_,length(z))
  
  out[z=="Less than lower secondary"] <- 0
  out[z %in% c("Upper secondary & vocational training","Tertiary")] <- 1
  
  num <- suppressWarnings(as.numeric(z))
  idx <- is.na(out) & !is.na(num)
  out[idx & num==1] <- 0
  out[idx & num %in% c(2,3)] <- 1
  
  bad <- !is.na(z) & nzchar(z) & is.na(out)
  if (any(bad)) stop(nm," 存在无法按原APIM代码二分类的教育值：",paste(head(unique(z[bad]),10L),collapse=" | "))
  
  out
}

modifier_numeric <- function(x,modifier,nm) {
  if (modifier %in% c("loneliness","lifesat")) return(strict_numeric(x,nm))
  if (modifier %in% c("socialpart","sleep","depress","gactx")) return(strict_binary(x,nm))
  if (modifier=="education") return(education_binary(x,nm))
  stop("未知modifier：",modifier)
}

EXPOSURES <- c("loneliness","socialpart","lifesat","sleep","depress","gactx")

get_samewave_vars <- function(dt,dataset,wave) {
  w <- as.character(wave)
  out <- list(
    gender=first_existing(dt,"ragender"),
    husband_diabetes=first_existing(dt,paste0("r",w,"diabetes")),
    wife_diabetes=first_existing(dt,paste0("s",w,"diabetes")),
    husband_age=first_existing(dt,c(paste0("r",w,"agey_b"),paste0("r",w,"agey"))),
    wife_age=first_existing(dt,c(paste0("s",w,"agey_b"),paste0("s",w,"agey"))),
    SES=first_existing(dt,"SES")
  )
  for (exposure in EXPOSURES) {
    out[[paste0("husband_",exposure)]] <- first_existing(dt,paste0("r",w,exposure))
    out[[paste0("wife_",exposure)]] <- first_existing(dt,paste0("s",w,exposure))
  }
  out
}

prepare_samewave_data <- function(dt,vars,dataset,wave) {
  if (is.na(vars$gender)) stop(dataset," Wave ",wave,"：缺少清洗代码确认的ragender字段。")
  gender <- normalize_gender(dt[[vars$gender]])
  n_male <- sum(gender=="Male",na.rm=TRUE)
  n_female <- sum(gender=="Female",na.rm=TRUE)
  if (sum(is.na(gender))!=0L || n_male!=n_female || n_male+n_female!=nrow(dt))
    stop(dataset," Wave ",wave,"：ANALYSIS_DIABETES最终夫妻结构异常。")
  
  x <- dt[gender=="Male"]
  
  required <- c("husband_diabetes","wife_diabetes","husband_age","wife_age","SES")
  missing_required <- required[vapply(vars[required],is.na,logical(1))]
  if (length(missing_required)) stop(dataset," Wave ",wave,"：缺少字段：",paste(missing_required,collapse=", "))
  
  ses <- trimws(as.character(x[[vars$SES]]))
  allowed <- c("Low","median","High")
  bad <- setdiff(unique(ses[!is.na(ses)]),allowed)
  if (length(bad)) stop(dataset," Wave ",wave,"：SES出现非预期类别：",paste(bad,collapse=" | "))
  
  d <- data.frame(
    husband_diabetes=strict_binary(x[[vars$husband_diabetes]],vars$husband_diabetes),
    wife_diabetes=strict_binary(x[[vars$wife_diabetes]],vars$wife_diabetes),
    husband_age=strict_numeric(x[[vars$husband_age]],vars$husband_age),
    wife_age=strict_numeric(x[[vars$wife_age]],vars$wife_age),
    ses_median=ifelse(is.na(ses),NA_real_,as.numeric(ses=="median")),
    ses_high=ifelse(is.na(ses),NA_real_,as.numeric(ses=="High")),
    stringsAsFactors=FALSE
  )
  
  available <- character()
  unavailable <- character()
  for (exposure in EXPOSURES) {
    hn <- vars[[paste0("husband_",exposure)]]
    wn <- vars[[paste0("wife_",exposure)]]
    if (is.na(hn) || is.na(wn)) {
      unavailable <- c(unavailable,exposure)
      next
    }

    d[[paste0("husband_",exposure)]] <- modifier_numeric(x[[hn]],exposure,hn)
    d[[paste0("wife_",exposure)]] <- modifier_numeric(x[[wn]],exposure,wn)
    available <- c(available,exposure)
  }
  
  list(data=d,available=available,unavailable=unavailable,N_Couples=nrow(d))
}

COUNTRY_MAP <- c(HRS="United States (HRS)",ELSA="England (ELSA)",SHARE="Europe (SHARE)",CHARLS="China (CHARLS)",MHAS="Mexico (MHAS)",UKB="United Kingdom (UKB)")
COUNTRY_ORDER <- c("China (CHARLS)","England (ELSA)","United States (HRS)","Mexico (MHAS)","Europe (SHARE)","United Kingdom (UKB)")
EXPOSURE_LABELS <- c(
  loneliness="Loneliness",
  socialpart="Social participation",
  lifesat="Life satisfaction",
  sleep="Sleep deficiency",
  depress="Depression",
  gactx="Physical activity"
)

YEAR_MAP <- rbindlist(list(
  data.table(Dataset="HRS",Wave=10:14,Year=c(2010,2012,2014,2016,2018)),
  data.table(Dataset="ELSA",Wave=5:9,Year=c(2010,2012,2014,2016,2018)),
  data.table(Dataset="SHARE",Wave=4:8,Year=c(2011,2013,2015,2017,2019)),
  data.table(Dataset="CHARLS",Wave=1:4,Year=c(2011,2013,2015,2018)),
  data.table(Dataset="MHAS",Wave=3:5,Year=c(2012,2015,2018)),
  data.table(Dataset="UKB",Wave=1:2,Year=c(2008,2020))
))
YEAR_MAP[,Period:=fcase(
  Year %in% c(2010,2011),"2010-2011",
  Year %in% c(2012,2013),"2012-2013",
  Year %in% c(2014,2015),"2014-2015",
  Year %in% c(2016,2017),"2016-2017",
  Year %in% c(2018,2019),"2018-2019",
  Year==2008,"Baseline (2006-2010)",
  Year==2020,"Post-baseline"
)]

fit_unadjusted_exposure <- function(d,dataset,wave,exposure) {
  hx <- paste0("husband_",exposure)
  wx <- paste0("wife_",exposure)
  
  need <- c("husband_diabetes","wife_diabetes",hx,wx)
  cc <- complete.cases(d[,need,drop=FALSE])
  x <- d[cc,need,drop=FALSE]
  n <- nrow(x)
  if (n<20L) return(NULL)
  
  if (length(unique(x[[hx]]))<2L || length(unique(x[[wx]]))<2L) return(NULL)
  if (length(unique(x$husband_diabetes))<2L || length(unique(x$wife_diabetes))<2L) return(NULL)
  
  fit_h <- tryCatch(
    glm(as.formula(paste("husband_diabetes ~",hx,"+",wx)),data=x,family=binomial(link="logit")),
    error=function(e) NULL
  )
  fit_w <- tryCatch(
    glm(as.formula(paste("wife_diabetes ~",wx,"+",hx)),data=x,family=binomial(link="logit")),
    error=function(e) NULL
  )
  if (is.null(fit_h) || is.null(fit_w)) return(NULL)
  
  extract_one <- function(fit,term,effect) {
    sm <- summary(fit)$coefficients
    if (!term %in% rownames(sm)) return(NULL)
    b <- unname(sm[term,"Estimate"])
    se <- unname(sm[term,"Std. Error"])
    p <- unname(sm[term,"Pr(>|z|)"])
    if (!is.finite(b) || !is.finite(se)) return(NULL)
    data.table(
      Dataset=dataset,Wave=wave,Exposure=exposure,Effect=effect,N=n,
      LogOR=b,SE=se,OR=exp(b),
      CI_Lower=exp(b-qnorm(.975)*se),
      CI_Upper=exp(b+qnorm(.975)*se),
      P_value=p,Significant=!is.na(p) & p<.05
    )
  }
  
  rbindlist(list(
    extract_one(fit_h,hx,"H→H"),
    extract_one(fit_h,wx,"W→H"),
    extract_one(fit_w,hx,"H→W"),
    extract_one(fit_w,wx,"W→W")
  ),use.names=TRUE,fill=TRUE)
}

RESULTS <- list()
AVAILABILITY <- list()
ERRORS <- list()
ir <- ia <- ie <- 0L

for (i in seq_len(nrow(WAVES))) {
  dataset <- WAVES$Dataset[i]
  wave <- WAVES$Wave[i]
  logical_table <- WAVES$Logical_Table[i]

  tryCatch({
    obj <- if(dataset=="UKB") list(data=read_ukb_v8_wave(wave)) else read_logical_wave(logical_table)
    vars <- get_samewave_vars(obj$data,dataset,wave)
    prep <- prepare_samewave_data(obj$data,vars,dataset,wave)
    d <- prep$data
    
    ia <- ia+1L
    AVAILABILITY[[ia]] <- data.table(
      Dataset=dataset,Wave=wave,N_Couples=prep$N_Couples,
      Available_Exposures=paste(prep$available,collapse=", "),
      Unavailable_Exposures=paste(prep$unavailable,collapse=", ")
    )
    
    for (exposure in prep$available) {
      ans <- fit_unadjusted_exposure(d,dataset,wave,exposure)
      if (!is.null(ans) && nrow(ans)) {
        ir <- ir+1L
        RESULTS[[ir]] <- ans

      }
    }
  },error=function(e) {
    ie <- ie+1L
    ERRORS[[ie]] <- data.table(Dataset=dataset,Wave=wave,Error=conditionMessage(e))

  })
}

if (!length(RESULTS)) stop("没有敏感性模型成功。")

res <- rbindlist(RESULTS,use.names=TRUE,fill=TRUE)
res <- merge(res,YEAR_MAP,by=c("Dataset","Wave"),all.x=TRUE,sort=FALSE)
res[,Country:=unname(COUNTRY_MAP[Dataset])]
res[,Exposure_Label:=unname(EXPOSURE_LABELS[Exposure])]
res[,OR_CI:=sprintf("%.2f (%.2f, %.2f)",OR,CI_Lower,CI_Upper)]
res[,P_Display:=fifelse(is.na(P_value),"",fifelse(P_value<.001,"<0.001",sprintf("%.3f",P_value)))]

res[,Exposure_Order:=match(Exposure,EXPOSURES)]
res[,Period_Order:=match(Period,c("2010-2011","2012-2013","2014-2015","2016-2017","2018-2019","Baseline (2006-2010)","Post-baseline"))]
res[,Effect_Order:=match(Effect,c("H→H","W→H","H→W","W→W"))]
res[,Country_Order:=match(Country,COUNTRY_ORDER)]
setorder(res,Exposure_Order,Period_Order,Effect_Order,Country_Order)
res[,c("Exposure_Order","Period_Order","Effect_Order","Country_Order"):=NULL]

fwrite(res,file.path(OUTPUT_DIR,"Table_S17_Unadjusted_Independent_APIM_Long.csv"),bom=TRUE)

GRID <- CJ(
  Exposure=EXPOSURES,
  Period=c("2010-2011","2012-2013","2014-2015","2016-2017","2018-2019","Baseline (2006-2010)","Post-baseline"),
  Effect=c("H→H","W→H","H→W","W→W"),
  Country=COUNTRY_ORDER,
  unique=TRUE
)
GRID[,Exposure_Label:=unname(EXPOSURE_LABELS[Exposure])]

wide_source <- merge(
  GRID,
  res[,.(Exposure,Period,Effect,Country,OR_CI,P_value,N)],
  by=c("Exposure","Period","Effect","Country"),
  all.x=TRUE,sort=FALSE
)
wide_source[,Cell:=fifelse(is.na(OR_CI),"–",OR_CI)]

wide <- dcast(
  wide_source,
  Exposure+Exposure_Label+Period+Effect~Country,
  value.var="Cell",
  fill="–"
)
setcolorder(wide,c("Exposure","Exposure_Label","Period","Effect",COUNTRY_ORDER))
wide[,Exposure_Order:=match(Exposure,EXPOSURES)]
wide[,Period_Order:=match(Period,c("2010-2011","2012-2013","2014-2015","2016-2017","2018-2019","Baseline (2006-2010)","Post-baseline"))]
wide[,Effect_Order:=match(Effect,c("H→H","W→H","H→W","W→W"))]
setorder(wide,Exposure_Order,Period_Order,Effect_Order)
wide[,c("Exposure_Order","Period_Order","Effect_Order"):=NULL]

publication_rows <- vector("list",0L)
for (ex in EXPOSURES) {
  block <- wide[Exposure==ex]
  publication_rows[[length(publication_rows)+1L]] <- as.list(c(ex,rep("",length(COUNTRY_ORDER))))
  for (per in unique(block$Period)) {
    publication_rows[[length(publication_rows)+1L]] <- as.list(c(per,rep("",length(COUNTRY_ORDER))))
    for (eff in c("H→H","W→H","H→W","W→W")) {
      row <- block[Period==per & Effect==eff]
      if (nrow(row)!=1L) stop("Publication分组行数异常：",ex," / ",per," / ",eff)
      publication_rows[[length(publication_rows)+1L]] <- as.list(c(eff,as.character(unlist(row[,..COUNTRY_ORDER],use.names=FALSE))))
    }
  }
}
publication <- rbindlist(lapply(publication_rows,as.data.table),fill=TRUE)
setnames(publication,c("Exposure & Period & Effect",COUNTRY_ORDER))
fwrite(publication,file.path(OUTPUT_DIR,"Table_S17_Unadjusted_Independent_APIM_Publication.csv"),bom=TRUE)

pwide <- dcast(
  wide_source,
  Exposure+Exposure_Label+Period+Effect~Country,
  value.var="P_value"
)
setcolorder(pwide,c("Exposure","Exposure_Label","Period","Effect",COUNTRY_ORDER))
pwide[,Exposure_Order:=match(Exposure,EXPOSURES)]
pwide[,Period_Order:=match(Period,c("2010-2011","2012-2013","2014-2015","2016-2017","2018-2019","Baseline (2006-2010)","Post-baseline"))]
pwide[,Effect_Order:=match(Effect,c("H→H","W→H","H→W","W→W"))]
setorder(pwide,Exposure_Order,Period_Order,Effect_Order)
pwide[,c("Exposure_Order","Period_Order","Effect_Order"):=NULL]
fwrite(pwide,file.path(OUTPUT_DIR,"Table_S17_Unadjusted_Independent_APIM_Pvalues.csv"),bom=TRUE)

nwide <- dcast(
  unique(wide_source[,.(Exposure,Exposure_Label,Period,Effect,Country,N)]),
  Exposure+Exposure_Label+Period+Effect~Country,
  value.var="N"
)
setcolorder(nwide,c("Exposure","Exposure_Label","Period","Effect",COUNTRY_ORDER))
nwide[,Exposure_Order:=match(Exposure,EXPOSURES)]
nwide[,Period_Order:=match(Period,c("2010-2011","2012-2013","2014-2015","2016-2017","2018-2019","Baseline (2006-2010)","Post-baseline"))]
nwide[,Effect_Order:=match(Effect,c("H→H","W→H","H→W","W→W"))]
setorder(nwide,Exposure_Order,Period_Order,Effect_Order)
nwide[,c("Exposure_Order","Period_Order","Effect_Order"):=NULL]
fwrite(nwide,file.path(OUTPUT_DIR,"Table_S17_Unadjusted_Independent_APIM_N.csv"),bom=TRUE)

if (length(AVAILABILITY)) fwrite(rbindlist(AVAILABILITY,fill=TRUE),
                                 file.path(OUTPUT_DIR,"Table_S17_Exposure_Availability.csv"),bom=TRUE)
if (length(ERRORS)) fwrite(rbindlist(ERRORS,fill=TRUE),
                           file.path(OUTPUT_DIR,"Table_S17_Errors.csv"),bom=TRUE)

rationale <- data.table(
  Item=c(
    "Common complete-data cohort",
    "HRS Wave11 sleep",
    "MHAS Wave3 loneliness",
    "Social participation",
    "Sleep definition",
    "Depression definition",
    "Physical activity",
    "Diabetes"
  ),
  Main_Analysis_Rule=c(
    "Wave samples require age, education, income, work, available six exposures, diabetes and weight before reciprocal-dyad filtering.",
    "Sleep is structurally not included at HRS Wave11.",
    "Loneliness is structurally unavailable at MHAS Wave3.",
    "Defined as participation in at least one available organized social activity; religious activity is explicitly excluded from the main definition where noted.",
    "Database-specific raw sleep items are harmonized to a binary sleep-problem indicator.",
    "Database-specific depression measures are harmonized using prespecified thresholds (e.g., HRS CES-D8 >=3).",
    "Database-specific activity variables are harmonized to the cleaned gactx indicator.",
    "Derived from diabetes diagnosis, available HbA1c measurements, and glucose-lowering medication variables according to cohort-specific availability; later waves may retain prior diabetes status according to the cleaning code."
  ),
  Sensitivity_Handling=c(
    "Table S17 removes model covariate adjustment and fits each exposure separately; a second sensitivity database is required to recover persons excluded upstream because another exposure was missing.",
    "Report as dash (–); do not impute.",
    "Report as dash (–); do not impute.",
    "Retain the prespecified harmonized definition in Table S17; alternate-item definitions require raw pre-ANALYSIS data and should be a separate sensitivity analysis.",
    "Retain the prespecified harmonized definition in Table S17; alternate thresholds should be tested separately only from raw data.",
    "Retain the prespecified harmonized definition in Table S17; alternate thresholds should be tested separately only from raw data.",
    "Retain gactx in Table S17; alternate activity definitions require raw activity items.",
    "Retain the primary diabetes definition; alternative outcome definitions require rebuilding from the cohort-specific diagnosis/HbA1c/glucose-lowering medication components."
  )
)
fwrite(rationale,file.path(OUTPUT_DIR,"Sensitivity_Rationale_from_Cleaning_Code.csv"),bom=TRUE)
