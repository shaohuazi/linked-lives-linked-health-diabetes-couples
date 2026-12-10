rm(list=ls())
library(DBI)
library(RMariaDB)
library(data.table)
library(lavaan)
options(stringsAsFactors=FALSE,digits=10,scipen=999)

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
  script_name <- "10_longitudinal_sensitivity.R"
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

OUTPUT_DIR <- file.path(SCRIPT_DIR,"APIM_DIABETES_SENSITIVITY_LONGITUDINAL_UNADJUSTED_NEW")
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
LONG_WAVES <- data.table(
  Dataset=c("HRS","CHARLS","ELSA","MHAS","SHARE","UKB"),
  Baseline_Wave=c(10L,1L,5L,3L,4L,1L),
  Last_Wave=c(14L,4L,9L,5L,8L,2L)
)
LONG_WAVES[,Logical_Table:=paste0(Dataset,"_wave",Baseline_Wave)]

get_longrange_vars <- function(dt,dataset,baseline_wave,last_wave) {
  bw <- as.character(baseline_wave); lw <- as.character(last_wave)
  out <- list(
    gender=first_existing(dt,"ragender"),
    husband_diabetes_last=first_existing(dt,paste0("r",lw,"diabetes")),
    wife_diabetes_last=first_existing(dt,paste0("s",lw,"diabetes")),
    husband_age=first_existing(dt,c(paste0("r",bw,"agey_b"),paste0("r",bw,"agey"))),
    wife_age=first_existing(dt,c(paste0("s",bw,"agey_b"),paste0("s",bw,"agey"))),
    SES=first_existing(dt,"SES")
  )
  for (exposure in EXPOSURES) {
    out[[paste0("husband_",exposure)]] <- first_existing(dt,paste0("r",bw,exposure))
    out[[paste0("wife_",exposure)]] <- first_existing(dt,paste0("s",bw,exposure))
  }
  out
}

prepare_longrange_data <- function(dt,vars,dataset,baseline_wave,last_wave) {
  if (is.na(vars$gender)) stop(dataset,"：缺少ragender。")
  gender <- normalize_gender(dt[[vars$gender]])
  n_male <- sum(gender=="Male",na.rm=TRUE); n_female <- sum(gender=="Female",na.rm=TRUE)
  if (sum(is.na(gender))!=0L || n_male!=n_female || n_male+n_female!=nrow(dt)) stop(dataset," Wave ",baseline_wave,"：ANALYSIS_DIABETES最终夫妻结构异常。")
  x <- dt[gender=="Male"]
  required <- c("husband_diabetes_last","wife_diabetes_last","husband_age","wife_age","SES")
  missing_required <- required[vapply(vars[required],is.na,logical(1))]
  if (length(missing_required)) stop(dataset," ",baseline_wave,"->",last_wave,"：缺少核心字段：",paste(missing_required,collapse=", "))
  ses <- trimws(as.character(x[[vars$SES]]))
  bad <- setdiff(unique(ses[!is.na(ses)]),c("Low","median","High"))
  if (length(bad)) stop(dataset,"：SES出现非预期类别：",paste(bad,collapse=" | "))
  d <- data.frame(
    husband_diabetes=strict_binary(x[[vars$husband_diabetes_last]],vars$husband_diabetes_last),
    wife_diabetes=strict_binary(x[[vars$wife_diabetes_last]],vars$wife_diabetes_last),
    husband_age=strict_numeric(x[[vars$husband_age]],vars$husband_age),
    wife_age=strict_numeric(x[[vars$wife_age]],vars$wife_age),
    ses_median=ifelse(is.na(ses),NA_real_,as.numeric(ses=="median")),
    ses_high=ifelse(is.na(ses),NA_real_,as.numeric(ses=="High")),stringsAsFactors=FALSE
  )
  available <- character(); unavailable <- character()
  for (exposure in EXPOSURES) {
    hn <- vars[[paste0("husband_",exposure)]]; wn <- vars[[paste0("wife_",exposure)]]
    if (is.na(hn) || is.na(wn)) {unavailable <- c(unavailable,exposure); next}
    d[[paste0("husband_",exposure)]] <- modifier_numeric(x[[hn]],exposure,hn)
    d[[paste0("wife_",exposure)]] <- modifier_numeric(x[[wn]],exposure,wn)
    available <- c(available,exposure)
  }
  list(data=d,available=available,unavailable=unavailable,N_Couples=nrow(d))
}

read_ukb_longrange <- function() {
  tb <- "UKB_APIM_FORMAL_DYAD_V8"
  if (!DBI::dbExistsTable(con,DBI::Id(schema="ANALYSIS_DIABETES",table=tb))) stop("UKB V8正式夫妻表不存在：",tb)
  x <- as.data.table(DBI::dbReadTable(con,DBI::Id(schema="ANALYSIS_DIABETES",table=tb),check.names=FALSE))
  required <- c("couple_id","wave","h_age","w_age","h_SES","h_diabetes","w_diabetes",
                "h_loneliness_z","w_loneliness_z","h_socialpart","w_socialpart",
                "h_sleep","w_sleep","h_depress","w_depress","h_gactx","w_gactx",
                "h_education","w_education")
  check_schema(x,required,tb)
  if (anyDuplicated(x,by=c("couple_id","wave"))) stop(tb," couple_id+wave重复")
  a <- x[wave==1L]; b <- x[wave==2L]
  if (!nrow(a) || !nrow(b)) stop("UKB V8缺少Wave1或Wave2")

  baseline <- a[,.(couple_id,husband_age=h_age,wife_age=w_age,SES=h_SES,
                   husband_loneliness=h_loneliness_z,wife_loneliness=w_loneliness_z,
                   husband_socialpart=h_socialpart,wife_socialpart=w_socialpart,
                   husband_sleep=h_sleep,wife_sleep=w_sleep,
                   husband_depress=h_depress,wife_depress=w_depress,
                   husband_gactx=h_gactx,wife_gactx=w_gactx,
                   husband_education=h_education,wife_education=w_education)]
  last <- b[,.(couple_id,husband_diabetes=h_diabetes,wife_diabetes=w_diabetes)]
  z <- merge(baseline,last,by="couple_id",all=FALSE,sort=FALSE)
  if (!nrow(z)) stop("UKB V8两波夫妻交集为空")
  ses <- trimws(as.character(z$SES))
  bad <- setdiff(unique(ses[!is.na(ses)]),SES_LEVELS)
  if (length(bad)) stop("UKB V8 SES存在非预期类别：",paste(bad,collapse=" | "))
  d <- data.frame(
    husband_diabetes=strict_binary(z$husband_diabetes,"h_diabetes"),
    wife_diabetes=strict_binary(z$wife_diabetes,"w_diabetes"),
    husband_age=strict_numeric(z$husband_age,"h_age"),
    wife_age=strict_numeric(z$wife_age,"w_age"),
    ses_median=ifelse(is.na(ses),NA_real_,as.numeric(ses=="median")),
    ses_high=ifelse(is.na(ses),NA_real_,as.numeric(ses=="High")),
    stringsAsFactors=FALSE)
  for (ex in c("loneliness","socialpart","sleep","depress","gactx")) {
    d[[paste0("husband_",ex)]] <- modifier_numeric(z[[paste0("husband_",ex)]],ex,paste0("h_",ex))
    d[[paste0("wife_",ex)]] <- modifier_numeric(z[[paste0("wife_",ex)]],ex,paste0("w_",ex))
  }

  for (side in c("husband","wife")) {
    nm <- paste0(side,"_education")
    d[[nm]] <- education_binary(z[[nm]],nm)
  }
  list(data=d,available=c("loneliness","socialpart","sleep","depress","gactx","education"),
       unavailable="lifesat",N_Couples=nrow(d))
}

COUNTRY_MAP <- c(CHARLS="China (CHARLS)",ELSA="England (ELSA)",HRS="United States (HRS)",MHAS="Mexico (MHAS)",SHARE="Europe (SHARE)",UKB="United Kingdom (UKB)")
COUNTRY_ORDER <- unname(COUNTRY_MAP[c("CHARLS","ELSA","HRS","MHAS","SHARE","UKB")])
EXPOSURE_LABELS <- c(loneliness="Loneliness",socialpart="Social participation",lifesat="Life satisfaction",sleep="Sleep deficiency",depress="Depression",gactx="Physical activity")

fit_unadjusted_longitudinal <- function(d,dataset,bw,lw,exposure) {
  hx <- paste0("husband_",exposure)
  wx <- paste0("wife_",exposure)
  required <- c("husband_diabetes","wife_diabetes",hx,wx)
  x <- d[stats::complete.cases(d[,required,drop=FALSE]),required,drop=FALSE]
  n <- nrow(x)
  if(n < 20L) return(NULL)
  if(any(vapply(x,function(v) length(unique(v))<2L,logical(1)))) return(NULL)
  fit_h <- tryCatch(stats::glm(stats::reformulate(c(hx,wx),response="husband_diabetes"),data=x,family=stats::binomial(link="logit")),error=function(e)NULL)
  fit_w <- tryCatch(stats::glm(stats::reformulate(c(wx,hx),response="wife_diabetes"),data=x,family=stats::binomial(link="logit")),error=function(e)NULL)
  if(is.null(fit_h)||is.null(fit_w)) return(NULL)
  extract <- function(fit,term,effect) {
    sm <- summary(fit)$coefficients
    if(!term %in% rownames(sm)) return(NULL)
    b <- unname(sm[term,"Estimate"]); se <- unname(sm[term,"Std. Error"])
    p <- unname(sm[term,"Pr(>|z|)"])
    if(!is.finite(b)||!is.finite(se)) return(NULL)
    data.table(Dataset=dataset,Baseline_Wave=bw,Last_Wave=lw,Exposure=exposure,
               Effect=effect,N=n,LogOR=b,SE=se,OR=exp(b),
               CI_Lower=exp(b-stats::qnorm(.975)*se),CI_Upper=exp(b+stats::qnorm(.975)*se),
               P_value=p,Significant=is.finite(p)&&p<.05)
  }
  data.table::rbindlist(list(extract(fit_h,hx,"H→H"),extract(fit_h,wx,"W→H"),
                             extract(fit_w,hx,"H→W"),extract(fit_w,wx,"W→W")),fill=TRUE)
}

RESULTS <- list(); AVAILABILITY <- list(); ERRORS <- list()
for(i in seq_len(nrow(LONG_WAVES))) {
  dataset <- LONG_WAVES$Dataset[i]
  bw <- LONG_WAVES$Baseline_Wave[i]
  lw <- LONG_WAVES$Last_Wave[i]

  tryCatch({
    prep <- if(dataset=="UKB") read_ukb_longrange() else {
      obj <- read_logical_wave(LONG_WAVES$Logical_Table[i])
      vars <- get_longrange_vars(obj$data,dataset,bw,lw)
      prepare_longrange_data(obj$data,vars,dataset,bw,lw)
    }
    AVAILABILITY[[length(AVAILABILITY)+1L]] <- data.table(Dataset=dataset,Baseline_Wave=bw,Last_Wave=lw,
                                                          N_Couples=prep$N_Couples,Available_Exposures=paste(intersect(prep$available,EXPOSURES),collapse=", "),
                                                          Unavailable_Exposures=paste(prep$unavailable,collapse=", "))
    for(ex in intersect(EXPOSURES,prep$available)) {
      ans <- tryCatch(fit_unadjusted_longitudinal(prep$data,dataset,bw,lw,ex),error=function(e) {
        ERRORS[[length(ERRORS)+1L]] <<- data.table(Dataset=dataset,Exposure=ex,Error=conditionMessage(e))
        NULL
      })
      if(!is.null(ans)&&nrow(ans)) {
        RESULTS[[length(RESULTS)+1L]] <- ans

      }
    }
  },error=function(e) {
    ERRORS[[length(ERRORS)+1L]] <<- data.table(Dataset=dataset,Exposure=NA_character_,Error=conditionMessage(e))

  })
}
if(!length(RESULTS)) stop("纵向敏感性分析没有成功的模型。")
res <- data.table::rbindlist(RESULTS,fill=TRUE)
res[,Country:=unname(COUNTRY_MAP[Dataset])]
res[,Exposure_Label:=unname(EXPOSURE_LABELS[Exposure])]
res[,Period:=ifelse(Dataset=="UKB","Baseline (2006-2010) → Post-baseline",
                    paste0("Wave ",Baseline_Wave," → Wave ",Last_Wave))]
res[,OR_CI:=sprintf("%.2f (%.2f, %.2f)",OR,CI_Lower,CI_Upper)]
res[,ex_order:=match(Exposure,EXPOSURES)]
res[,eff_order:=match(Effect,c("H→H","W→H","H→W","W→W"))]
res[,co_order:=match(Country,COUNTRY_ORDER)]
data.table::setorder(res,ex_order,eff_order,co_order)
res[,c("ex_order","eff_order","co_order"):=NULL]
data.table::fwrite(res,file.path(OUTPUT_DIR,"Longitudinal_Unadjusted_APIM_Long.csv"),bom=TRUE)

GRID <- data.table::CJ(Exposure=EXPOSURES,Effect=c("H→H","W→H","H→W","W→W"),Country=COUNTRY_ORDER)
GRID[,Exposure_Label:=unname(EXPOSURE_LABELS[Exposure])]
source <- merge(GRID,res[,.(Exposure,Effect,Country,OR_CI,P_value,N)],
                by=c("Exposure","Effect","Country"),all.x=TRUE,sort=FALSE)
source[,Cell:=data.table::fifelse(is.na(OR_CI),"–",OR_CI)]
make_wide <- function(value,fill=NA) {
  w <- data.table::dcast(source,Exposure+Exposure_Label+Effect~Country,value.var=value,fill=fill)
  data.table::setcolorder(w,c("Exposure","Exposure_Label","Effect",COUNTRY_ORDER))
  w[,ex_order:=match(Exposure,EXPOSURES)]
  w[,eff_order:=match(Effect,c("H→H","W→H","H→W","W→W"))]
  data.table::setorder(w,ex_order,eff_order)
  w[,c("ex_order","eff_order"):=NULL]
  w
}

publication_wide <- make_wide("Cell","–")
publication_rows <- vector("list",0L)
for (ex in EXPOSURES) {
  publication_rows[[length(publication_rows)+1L]] <- as.list(c(ex,rep("",length(COUNTRY_ORDER))))
  for (eff in c("H→H","W→H","H→W","W→W")) {
    row <- publication_wide[Exposure==ex & Effect==eff]
    if (nrow(row)!=1L) stop("Publication分组行数异常：",ex," / ",eff)
    publication_rows[[length(publication_rows)+1L]] <- as.list(c(eff,as.character(unlist(row[,..COUNTRY_ORDER],use.names=FALSE))))
  }
}
publication <- data.table::rbindlist(lapply(publication_rows,data.table::as.data.table),fill=TRUE)
data.table::setnames(publication,c("Exposure & Period & Effect",COUNTRY_ORDER))
data.table::fwrite(publication,file.path(OUTPUT_DIR,"Longitudinal_Unadjusted_APIM_Publication.csv"),bom=TRUE)
data.table::fwrite(make_wide("P_value"),file.path(OUTPUT_DIR,"Longitudinal_Unadjusted_APIM_Pvalues.csv"),bom=TRUE)
data.table::fwrite(make_wide("N"),file.path(OUTPUT_DIR,"Longitudinal_Unadjusted_APIM_N.csv"),bom=TRUE)
if(length(AVAILABILITY)) data.table::fwrite(data.table::rbindlist(AVAILABILITY,fill=TRUE),file.path(OUTPUT_DIR,"Longitudinal_Exposure_Availability.csv"),bom=TRUE)
if(length(ERRORS)) data.table::fwrite(data.table::rbindlist(ERRORS,fill=TRUE),file.path(OUTPUT_DIR,"Longitudinal_Errors.csv"),bom=TRUE)
