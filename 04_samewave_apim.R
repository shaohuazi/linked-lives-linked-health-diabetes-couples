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
  script_name <- "04_samewave_apim.R"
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

OUTPUT_DIR <- file.path(SCRIPT_DIR,"APIM_DIABETES_SAMEWAVE_6EXPOSURES_SES_BETA_OR")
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

build_apim_syntax <- function(exposure) {
  hx <- paste0("husband_",exposure)
  mx <- paste0("wife_",exposure)
  paste(c(
    paste0("husband_diabetes ~ Hactor*",hx," + M_H*",mx," + husband_age + wife_age + ses_median + ses_high"),
    paste0("wife_diabetes ~ Mactor*",mx," + H_M*",hx," + husband_age + wife_age + ses_median + ses_high"),
    "husband_diabetes ~~ wife_diabetes",
    paste0(hx," ~~ ",mx),
    "husband_age ~~ wife_age"
  ),collapse="\n")
}

fit_one_exposure <- function(d,dataset,wave,exposure) {
  hx <- paste0("husband_",exposure)
  mx <- paste0("wife_",exposure)
  
  syntax <- build_apim_syntax(exposure)
  fit <- tryCatch(
    lavaan::sem(model=syntax,data=d,estimator="MLR",missing="fiml",fixed.x=FALSE,meanstructure=TRUE),
    error=function(e) {

      NULL
    }
  )
  if (is.null(fit)) return(NULL)
  if (!isTRUE(lavaan::lavInspect(fit,"converged"))) {

    return(NULL)
  }
  
  pe <- as.data.table(lavaan::parameterEstimates(fit,standardized=TRUE,ci=TRUE,level=.95))
  target <- pe[op=="~" & label %in% c("Hactor","Mactor","H_M","M_H")]
  if (nrow(target)!=4L) stop(dataset," Wave ",wave," ",exposure,"：SEM四条目标路径提取失败。")
  
  std <- as.data.table(lavaan::standardizedSolution(fit,type="std.all",se=TRUE,zstat=TRUE,pvalue=TRUE,ci=TRUE,level=.95))
  std <- std[op=="~",.(lhs,op,rhs,Std_Estimate=est.std,Std_SE=se,Std_Z=z,Std_P=pvalue,
                       Std_CI_Lower=ci.lower,Std_CI_Upper=ci.upper)]
  idx <- match(paste(target$lhs,target$op,target$rhs,sep="\r"),
               paste(std$lhs,std$op,std$rhs,sep="\r"))
  if (anyNA(idx)) stop(dataset," Wave ",wave," ",exposure,"：standardizedSolution路径匹配失败。")
  
  target[,`:=`(
    Std_Estimate=std$Std_Estimate[idx],
    Std_SE=std$Std_SE[idx],
    Std_Z=std$Std_Z[idx],
    Std_P=std$Std_P[idx],
    Std_CI_Lower=std$Std_CI_Lower[idx],
    Std_CI_Upper=std$Std_CI_Upper[idx]
  )]
  
  target[,Effect:=fcase(
    label=="H_M","H-M",
    label=="M_H","M-H",
    label=="Hactor","Hactor",
    label=="Mactor","Mactor"
  )]
  
  f_h <- as.formula(paste(
    "husband_diabetes ~",hx,"+",mx,"+ husband_age + wife_age + ses_median + ses_high"
  ))
  f_m <- as.formula(paste(
    "wife_diabetes ~",mx,"+",hx,"+ husband_age + wife_age + ses_median + ses_high"
  ))
  
  fit_h <- tryCatch(
    glm(f_h,data=d,family=binomial(link="logit"),na.action=na.exclude),
    error=function(e) {

      NULL
    }
  )
  fit_m <- tryCatch(
    glm(f_m,data=d,family=binomial(link="logit"),na.action=na.exclude),
    error=function(e) {

      NULL
    }
  )
  if (is.null(fit_h) || is.null(fit_m)) return(NULL)
  
  extract_logit <- function(model,term,effect) {
    sm <- summary(model)$coefficients
    if (!(term %in% rownames(sm))) stop(dataset," Wave ",wave," ",exposure,"：logit缺少term ",term)
    b <- unname(sm[term,"Estimate"])
    se <- unname(sm[term,"Std. Error"])
    z <- unname(sm[term,"z value"])
    p <- unname(sm[term,"Pr(>|z|)"])
    data.table(
      Effect=effect,
      LogOR=b,
      LogOR_SE=se,
      OR=exp(b),
      OR_CI_Lower=exp(b-qnorm(.975)*se),
      OR_CI_Upper=exp(b+qnorm(.975)*se),
      OR_Z=z,
      OR_P=p,
      N_Logit=stats::nobs(model)
    )
  }
  
  logit <- rbindlist(list(
    extract_logit(fit_h,hx,"Hactor"),
    extract_logit(fit_h,mx,"M-H"),
    extract_logit(fit_m,mx,"Mactor"),
    extract_logit(fit_m,hx,"H-M")
  ))
  
  idx_logit <- match(target$Effect,logit$Effect)
  if (anyNA(idx_logit)) stop(dataset," Wave ",wave," ",exposure,"：OR四路径匹配失败。")
  
  target[,`:=`(
    LogOR=logit$LogOR[idx_logit],
    LogOR_SE=logit$LogOR_SE[idx_logit],
    OR=logit$OR[idx_logit],
    OR_CI_Lower=logit$OR_CI_Lower[idx_logit],
    OR_CI_Upper=logit$OR_CI_Upper[idx_logit],
    OR_Z=logit$OR_Z[idx_logit],
    OR_P=logit$OR_P[idx_logit],
    N_Logit=logit$N_Logit[idx_logit]
  )]
  
  target[,`:=`(
    Dataset=dataset,
    Wave=wave,
    Exposure=exposure,
    Adjustment="Age + SES",
    N_Input=nrow(d),
    N_Lavaan=as.integer(lavaan::lavInspect(fit,"nobs")),
    Std_Significant=!is.na(Std_P) & Std_P<.05,
    OR_Significant=!is.na(OR_P) & OR_P<.05,
    Converged=TRUE
  )]
  
  fm <- tryCatch(
    lavaan::fitMeasures(fit,c("cfi.scaled","tli.scaled","rmsea.scaled","srmr","aic","bic")),
    error=function(e)setNames(rep(NA_real_,6),c("cfi.scaled","tli.scaled","rmsea.scaled","srmr","aic","bic"))
  )
  
  fitrow <- data.table(
    Dataset=dataset,Wave=wave,Exposure=exposure,Adjustment="Age + SES",
    N_Input=nrow(d),N_Lavaan=as.integer(lavaan::lavInspect(fit,"nobs")),
    N_Logit_H=stats::nobs(fit_h),N_Logit_M=stats::nobs(fit_m),Converged=TRUE,
    CFI=unname(fm["cfi.scaled"]),TLI=unname(fm["tli.scaled"]),
    RMSEA=unname(fm["rmsea.scaled"]),SRMR=unname(fm["srmr"]),
    AIC=unname(fm["aic"]),BIC=unname(fm["bic"])
  )
  
  list(
    effects=target,
    fit=fitrow,
    syntax=data.table(
      Dataset=dataset,Wave=wave,Exposure=exposure,
      SEM_Syntax=syntax,
      Logit_Husband=deparse(f_h),
      Logit_Wife=deparse(f_m)
    )
  )
}

fit_htn_association <- function(d,dataset,wave,direction) {
  if (direction=="H-M") {
    syntax <- paste(
      "wife_diabetes ~ target*husband_diabetes + husband_age + wife_age + ses_median + ses_high",
      "husband_age ~~ wife_age",sep="\n"
    )
    target_lhs <- "wife_diabetes"; target_rhs <- "husband_diabetes"
  } else {
    syntax <- paste(
      "husband_diabetes ~ target*wife_diabetes + husband_age + wife_age + ses_median + ses_high",
      "husband_age ~~ wife_age",sep="\n"
    )
    target_lhs <- "husband_diabetes"; target_rhs <- "wife_diabetes"
  }
  
  fit <- tryCatch(
    lavaan::sem(model=syntax,data=d,estimator="MLR",missing="fiml",fixed.x=FALSE,meanstructure=TRUE),
    error=function(e) NULL
  )
  if (is.null(fit) || !isTRUE(lavaan::lavInspect(fit,"converged"))) return(NULL)
  
  pe <- as.data.table(lavaan::parameterEstimates(fit,standardized=TRUE,ci=TRUE,level=.95))
  z <- pe[op=="~" & lhs==target_lhs & rhs==target_rhs]
  std <- as.data.table(lavaan::standardizedSolution(fit,type="std.all",se=TRUE,zstat=TRUE,pvalue=TRUE,ci=TRUE,level=.95))
  zs <- std[op=="~" & lhs==target_lhs & rhs==target_rhs]
  if (nrow(z)!=1L || nrow(zs)!=1L) stop(dataset," Wave ",wave," DIABETES ",direction,"：路径提取失败。")
  
  data.table(
    Dataset=dataset,Wave=wave,Exposure="diabetes",Effect=direction,Adjustment="Age + SES",
    Estimate=z$est,SE=z$se,Z=z$z,P=z$pvalue,CI_Lower=z$ci.lower,CI_Upper=z$ci.upper,
    Std_Estimate=zs$est.std,Std_SE=zs$se,Std_Z=zs$z,Std_P=zs$pvalue,
    Std_CI_Lower=zs$ci.lower,Std_CI_Upper=zs$ci.upper,
    Significant=!is.na(zs$pvalue) & zs$pvalue<.05,
    N_Input=nrow(d),N_Lavaan=as.integer(lavaan::lavInspect(fit,"nobs")),Converged=TRUE
  )
}

EFFECTS <- list()
FITS <- list()
SYNTAX <- list()
DIABETES_ASSOC <- list()
AVAILABILITY <- list()
ERRORS <- list()
ie <- iF <- iS <- ih <- ia <- iErr <- 0L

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
      ans <- fit_one_exposure(d,dataset,wave,exposure)
      if (!is.null(ans)) {
        ie <- ie+1L; EFFECTS[[ie]] <- ans$effects
        iF <- iF+1L; FITS[[iF]] <- ans$fit
        iS <- iS+1L; SYNTAX[[iS]] <- ans$syntax

      }
    }
    
    for (direction in c("H-M","M-H")) {
      ans <- fit_htn_association(d,dataset,wave,direction)
      if (!is.null(ans)) {
        ih <- ih+1L; DIABETES_ASSOC[[ih]] <- ans
      }
    }
  },error=function(e) {
    iErr <<- iErr+1L
    ERRORS[[iErr]] <<- data.table(Dataset=dataset,Wave=wave,Error=conditionMessage(e))

  })
}

if (!length(EFFECTS)) stop("没有任何6暴露同wave APIM模型成功。")

effects_all <- rbindlist(EFFECTS,use.names=TRUE,fill=TRUE)
fits_all <- if(length(FITS)) rbindlist(FITS,use.names=TRUE,fill=TRUE) else data.table()
syntax_all <- if(length(SYNTAX)) rbindlist(SYNTAX,use.names=TRUE,fill=TRUE) else data.table()
htn_all <- if(length(DIABETES_ASSOC)) rbindlist(DIABETES_ASSOC,use.names=TRUE,fill=TRUE) else data.table()
availability_all <- if(length(AVAILABILITY)) rbindlist(AVAILABILITY,use.names=TRUE,fill=TRUE) else data.table()
errors_all <- if(length(ERRORS)) rbindlist(ERRORS,use.names=TRUE,fill=TRUE) else data.table()

effects_all[,Exposure:=factor(Exposure,levels=EXPOSURES)]
effects_all[,Effect:=factor(Effect,levels=c("H-M","M-H","Hactor","Mactor"))]
setorder(effects_all,Dataset,Wave,Exposure,Effect)
effects_all[,`:=`(Exposure=as.character(Exposure),Effect=as.character(Effect))]

core_cols <- c(
  "Dataset","Wave","Exposure","Effect","Adjustment",
  "Std_Estimate","Std_SE","Std_Z","Std_P","Std_CI_Lower","Std_CI_Upper","Std_Significant",
  "LogOR","LogOR_SE","OR","OR_CI_Lower","OR_CI_Upper","OR_Z","OR_P","OR_Significant",
  "N_Input","N_Lavaan","N_Logit","Converged","lhs","rhs","label"
)
setcolorder(effects_all,intersect(core_cols,names(effects_all)))

fwrite(effects_all,file.path(OUTPUT_DIR,"01_SameWave_6Exposure_APIM_4Effects_Beta_OR.csv"),bom=TRUE)

beta_cols <- intersect(c("Dataset","Wave","Exposure","Effect","Adjustment",
                         "Std_Estimate","Std_SE","Std_Z","Std_P","Std_CI_Lower","Std_CI_Upper",
                         "Std_Significant","N_Input","N_Lavaan","Converged"),names(effects_all))
or_cols <- intersect(c("Dataset","Wave","Exposure","Effect","Adjustment",
                       "LogOR","LogOR_SE","OR","OR_CI_Lower","OR_CI_Upper","OR_Z","OR_P",
                       "OR_Significant","N_Input","N_Logit","Converged"),names(effects_all))

fwrite(effects_all[,..beta_cols],file.path(OUTPUT_DIR,"01A_SameWave_6Exposure_APIM_StandardizedBeta.csv"),bom=TRUE)
fwrite(effects_all[,..or_cols],file.path(OUTPUT_DIR,"01B_SameWave_6Exposure_APIM_OR.csv"),bom=TRUE)
if(nrow(fits_all)) fwrite(fits_all,file.path(OUTPUT_DIR,"02_SameWave_6Exposure_APIM_Fit.csv"),bom=TRUE)
if(nrow(syntax_all)) fwrite(syntax_all,file.path(OUTPUT_DIR,"03_SameWave_6Exposure_APIM_Syntax.csv"),bom=TRUE)
if(nrow(htn_all)) fwrite(htn_all,file.path(OUTPUT_DIR,"04_SameWave_Diabetes_Husband_Wife_Association.csv"),bom=TRUE)
if(nrow(availability_all)) fwrite(availability_all,file.path(OUTPUT_DIR,"05_Exposure_Availability.csv"),bom=TRUE)
if(nrow(errors_all)) fwrite(errors_all,file.path(OUTPUT_DIR,"06_Errors.csv"),bom=TRUE)
