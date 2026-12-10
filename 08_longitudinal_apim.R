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
  script_name <- "08_longitudinal_apim.R"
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

OUTPUT_DIR <- file.path(SCRIPT_DIR,"APIM_DIABETES_LONGRANGE_WAVE0_TO_LAST_6EXPOSURES_SES_BETA_OR")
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

build_apim_syntax <- function(exposure) {
  hx <- paste0("husband_",exposure); mx <- paste0("wife_",exposure)
  paste(c(
    paste0("husband_diabetes ~ Hactor*",hx," + M_H*",mx," + husband_age + wife_age + ses_median + ses_high"),
    paste0("wife_diabetes ~ Mactor*",mx," + H_M*",hx," + husband_age + wife_age + ses_median + ses_high"),
    "husband_diabetes ~~ wife_diabetes",paste0(hx," ~~ ",mx),"husband_age ~~ wife_age"
  ),collapse="\n")
}

fit_one_exposure <- function(d,dataset,baseline_wave,last_wave,exposure) {
  hx <- paste0("husband_",exposure); mx <- paste0("wife_",exposure); syntax <- build_apim_syntax(exposure)
  fit <- tryCatch(lavaan::sem(model=syntax,data=d,estimator="MLR",missing="fiml",fixed.x=FALSE,meanstructure=TRUE),error=function(e) NULL)
  if (is.null(fit) || !isTRUE(lavaan::lavInspect(fit,"converged"))) return(NULL)
  pe <- as.data.table(lavaan::parameterEstimates(fit,standardized=TRUE,ci=TRUE,level=.95))
  target <- pe[op=="~" & label %in% c("Hactor","Mactor","H_M","M_H")]
  if (nrow(target)!=4L) stop(dataset," ",baseline_wave,"->",last_wave," ",exposure,"：SEM四条路径提取失败。")
  std <- as.data.table(lavaan::standardizedSolution(fit,type="std.all",se=TRUE,zstat=TRUE,pvalue=TRUE,ci=TRUE,level=.95))
  std <- std[op=="~",.(lhs,op,rhs,Std_Estimate=est.std,Std_SE=se,Std_Z=z,Std_P=pvalue,Std_CI_Lower=ci.lower,Std_CI_Upper=ci.upper)]
  idx <- match(paste(target$lhs,target$op,target$rhs,sep="\r"),paste(std$lhs,std$op,std$rhs,sep="\r"))
  if (anyNA(idx)) stop(dataset," ",exposure,"：standardizedSolution路径匹配失败。")
  target[,`:=`(Std_Estimate=std$Std_Estimate[idx],Std_SE=std$Std_SE[idx],Std_Z=std$Std_Z[idx],Std_P=std$Std_P[idx],Std_CI_Lower=std$Std_CI_Lower[idx],Std_CI_Upper=std$Std_CI_Upper[idx])]
  target[,Effect:=fcase(label=="H_M","H-M",label=="M_H","M-H",label=="Hactor","Hactor",label=="Mactor","Mactor")]
  f_h <- as.formula(paste("husband_diabetes ~",hx,"+",mx,"+ husband_age + wife_age + ses_median + ses_high"))
  f_m <- as.formula(paste("wife_diabetes ~",mx,"+",hx,"+ husband_age + wife_age + ses_median + ses_high"))
  fit_h <- tryCatch(glm(f_h,data=d,family=binomial(link="logit"),na.action=na.exclude),error=function(e)NULL)
  fit_m <- tryCatch(glm(f_m,data=d,family=binomial(link="logit"),na.action=na.exclude),error=function(e)NULL)
  if (is.null(fit_h) || is.null(fit_m)) return(NULL)
  extract_logit <- function(model,term,effect) {
    sm <- summary(model)$coefficients
    if (!(term %in% rownames(sm))) stop(dataset," ",exposure,"：logit缺少term ",term)
    b <- unname(sm[term,"Estimate"]); se <- unname(sm[term,"Std. Error"]); z <- unname(sm[term,"z value"]); p <- unname(sm[term,"Pr(>|z|)"])
    data.table(Effect=effect,LogOR=b,LogOR_SE=se,OR=exp(b),OR_CI_Lower=exp(b-qnorm(.975)*se),OR_CI_Upper=exp(b+qnorm(.975)*se),OR_Z=z,OR_P=p,N_Logit=stats::nobs(model))
  }
  logit <- rbindlist(list(extract_logit(fit_h,hx,"Hactor"),extract_logit(fit_h,mx,"M-H"),extract_logit(fit_m,mx,"Mactor"),extract_logit(fit_m,hx,"H-M")))
  idx2 <- match(target$Effect,logit$Effect); if (anyNA(idx2)) stop(dataset," ",exposure,"：OR四路径匹配失败。")
  target[,`:=`(LogOR=logit$LogOR[idx2],LogOR_SE=logit$LogOR_SE[idx2],OR=logit$OR[idx2],OR_CI_Lower=logit$OR_CI_Lower[idx2],OR_CI_Upper=logit$OR_CI_Upper[idx2],OR_Z=logit$OR_Z[idx2],OR_P=logit$OR_P[idx2],N_Logit=logit$N_Logit[idx2])]
  target[,`:=`(Dataset=dataset,Baseline_Wave=baseline_wave,Last_Wave=last_wave,Exposure=exposure,Adjustment="Baseline couple age + baseline SES",N_Input=nrow(d),N_Lavaan=as.integer(lavaan::lavInspect(fit,"nobs")),Std_Significant=!is.na(Std_P)&Std_P<.05,OR_Significant=!is.na(OR_P)&OR_P<.05,Converged=TRUE)]
  fm <- tryCatch(lavaan::fitMeasures(fit,c("cfi.scaled","tli.scaled","rmsea.scaled","srmr","aic","bic")),error=function(e)setNames(rep(NA_real_,6),c("cfi.scaled","tli.scaled","rmsea.scaled","srmr","aic","bic")))
  fitrow <- data.table(Dataset=dataset,Baseline_Wave=baseline_wave,Last_Wave=last_wave,Exposure=exposure,Adjustment="Baseline couple age + baseline SES",N_Input=nrow(d),N_Lavaan=as.integer(lavaan::lavInspect(fit,"nobs")),N_Logit_H=stats::nobs(fit_h),N_Logit_M=stats::nobs(fit_m),Converged=TRUE,CFI=unname(fm["cfi.scaled"]),TLI=unname(fm["tli.scaled"]),RMSEA=unname(fm["rmsea.scaled"]),SRMR=unname(fm["srmr"]),AIC=unname(fm["aic"]),BIC=unname(fm["bic"]))
  list(effects=target,fit=fitrow,syntax=data.table(Dataset=dataset,Baseline_Wave=baseline_wave,Last_Wave=last_wave,Exposure=exposure,SEM_Syntax=syntax,Logit_Husband=paste(deparse(f_h),collapse=" "),Logit_Wife=paste(deparse(f_m),collapse=" ")))
}

EFFECTS <- list(); FITS <- list(); SYNTAX <- list(); AVAIL <- list(); ERRORS <- list(); ie<-ifit<-isyn<-iav<-ierr<-0L
for (i in seq_len(nrow(LONG_WAVES))) {
  dataset <- LONG_WAVES$Dataset[i]; bw <- LONG_WAVES$Baseline_Wave[i]; lw <- LONG_WAVES$Last_Wave[i]; logical_table <- LONG_WAVES$Logical_Table[i]

  tryCatch({
    if (dataset=="UKB") { prep <- read_ukb_longrange() } else { obj <- read_logical_wave(logical_table); vars <- get_longrange_vars(obj$data,dataset,bw,lw); prep <- prepare_longrange_data(obj$data,vars,dataset,bw,lw) }
    iav<-iav+1L; AVAIL[[iav]] <- data.table(Dataset=dataset,Baseline_Wave=bw,Last_Wave=lw,N_Couples=prep$N_Couples,Available_Exposures=paste(prep$available,collapse=", "),Unavailable_Exposures=paste(prep$unavailable,collapse=", "))
    for (exposure in prep$available) {
      ans <- fit_one_exposure(prep$data,dataset,bw,lw,exposure)
      if (!is.null(ans)) {ie<-ie+1L; EFFECTS[[ie]]<-ans$effects; ifit<-ifit+1L; FITS[[ifit]]<-ans$fit; isyn<-isyn+1L; SYNTAX[[isyn]]<-ans$syntax}
    }
  },error=function(e){ierr<-ierr+1L; ERRORS[[ierr]]<<-data.table(Dataset=dataset,Baseline_Wave=bw,Last_Wave=lw,Error=conditionMessage(e))})
}
if (!length(EFFECTS)) stop("没有任何long-range APIM成功。")
res <- rbindlist(EFFECTS,use.names=TRUE,fill=TRUE); fits <- if(length(FITS)) rbindlist(FITS,fill=TRUE) else data.table(); syntaxes <- if(length(SYNTAX)) rbindlist(SYNTAX,fill=TRUE) else data.table(); availability <- if(length(AVAIL)) rbindlist(AVAIL,fill=TRUE) else data.table(); errors <- if(length(ERRORS)) rbindlist(ERRORS,fill=TRUE) else data.table()
res[,Exposure:=factor(Exposure,levels=EXPOSURES)]; res[,Effect:=factor(Effect,levels=c("H-M","M-H","Hactor","Mactor"))]; setorder(res,Dataset,Exposure,Effect); res[,`:=`(Exposure=as.character(Exposure),Effect=as.character(Effect))]
cols <- c("Dataset","Baseline_Wave","Last_Wave","Exposure","Effect","Adjustment","N_Input","N_Lavaan","N_Logit","Std_Estimate","Std_SE","Std_CI_Lower","Std_CI_Upper","Std_Z","Std_P","Std_Significant","LogOR","LogOR_SE","OR","OR_CI_Lower","OR_CI_Upper","OR_Z","OR_P","OR_Significant","Converged")
setcolorder(res,intersect(cols,names(res)))
fwrite(res,file.path(OUTPUT_DIR,"01_LongRange_6Exposure_APIM_4Effects_Beta_OR.csv"),bom=TRUE)
beta_cols <- intersect(c("Dataset","Baseline_Wave","Last_Wave","Exposure","Effect","N","Std_Estimate","Std_SE","Std_Z","Std_P","Std_CI_Lower","Std_CI_Upper"),names(res))
or_cols <- intersect(c("Dataset","Baseline_Wave","Last_Wave","Exposure","Effect","N","LogOR","LogOR_SE","OR","OR_CI_Lower","OR_CI_Upper","OR_P"),names(res))
fwrite(res[,..beta_cols],file.path(OUTPUT_DIR,"01A_LongRange_6Exposure_APIM_StandardizedBeta.csv"),bom=TRUE)
fwrite(res[,..or_cols],file.path(OUTPUT_DIR,"01B_LongRange_6Exposure_APIM_OR.csv"),bom=TRUE)
fwrite(res[,.(Dataset,Baseline_Wave,Last_Wave,Exposure,Effect,Adjustment,N_Input,N_Lavaan,Std_Estimate,Std_SE,Std_CI_Lower,Std_CI_Upper,Std_Z,Std_P,Std_Significant)],file.path(OUTPUT_DIR,"01A_LongRange_6Exposure_APIM_StandardizedBeta.csv"),bom=TRUE)
fwrite(res[,.(Dataset,Baseline_Wave,Last_Wave,Exposure,Effect,Adjustment,N_Input,N_Logit,LogOR,LogOR_SE,OR,OR_CI_Lower,OR_CI_Upper,OR_Z,OR_P,OR_Significant)],file.path(OUTPUT_DIR,"01B_LongRange_6Exposure_APIM_OR.csv"),bom=TRUE)
if(nrow(fits)) fwrite(fits,file.path(OUTPUT_DIR,"02_LongRange_6Exposure_APIM_Fit.csv"),bom=TRUE)
if(nrow(syntaxes)) fwrite(syntaxes,file.path(OUTPUT_DIR,"03_LongRange_6Exposure_APIM_Syntax.csv"),bom=TRUE)
if(nrow(availability)) fwrite(availability,file.path(OUTPUT_DIR,"04_LongRange_Exposure_Availability.csv"),bom=TRUE)
if(nrow(errors)) fwrite(errors,file.path(OUTPUT_DIR,"05_LongRange_Errors.csv"),bom=TRUE)

COUNTRY_MAP <- c(HRS="United States (HRS)",ELSA="England (ELSA)",SHARE="Europe (SHARE)",CHARLS="China (CHARLS)",MHAS="Mexico (MHAS)",UKB="United Kingdom (UKB)")
COUNTRY_ORDER <- c("China (CHARLS)","England (ELSA)","United States (HRS)","Mexico (MHAS)","Europe (SHARE)","United Kingdom (UKB)")
EXPOSURE_LABEL <- c(loneliness="Loneliness",socialpart="Social participation",lifesat="Life satisfaction",sleep="Sleep",depress="Depression",gactx="Physical activity")
tab <- copy(res); tab[,Country:=unname(COUNTRY_MAP[Dataset])]; tab[,Exposure_Label:=unname(EXPOSURE_LABEL[Exposure])]; tab[,OR_CI:=sprintf("%.2f (%.2f, %.2f)",OR,OR_CI_Lower,OR_CI_Upper)]
grid <- CJ(Exposure=EXPOSURES,Effect=c("Hactor","M-H","H-M","Mactor"),Country=COUNTRY_ORDER,unique=TRUE); grid[,Exposure_Label:=unname(EXPOSURE_LABEL[Exposure])]
z <- merge(grid,tab[,.(Exposure,Effect,Country,OR_CI,OR_P,N_Logit)],by=c("Exposure","Effect","Country"),all.x=TRUE,sort=FALSE); z[,Cell:=fifelse(is.na(OR_CI),"–",OR_CI)]
wide <- dcast(z,Exposure+Exposure_Label+Effect~Country,value.var="Cell",fill="–"); wide[,Exposure_Order:=match(Exposure,EXPOSURES)]; wide[,Effect_Order:=match(Effect,c("Hactor","M-H","H-M","Mactor"))]; setorder(wide,Exposure_Order,Effect_Order); wide[,c("Exposure_Order","Effect_Order"):=NULL]; setcolorder(wide,c("Exposure","Exposure_Label","Effect",COUNTRY_ORDER))
fwrite(wide,file.path(OUTPUT_DIR,"06_LongRange_APIM_OR_Publication_Table.csv"),bom=TRUE)

if (!requireNamespace("ggplot2",quietly=TRUE)) stop("绘图需要ggplot2。")
library(ggplot2)
plotdt <- copy(tab); plotdt[,Effect:=factor(Effect,levels=c("Hactor","Mactor","H-M","M-H"))]; plotdt[,Country:=factor(Country,levels=COUNTRY_ORDER)]; plotdt[,Exposure_Label:=factor(Exposure_Label,levels=rev(unname(EXPOSURE_LABEL[EXPOSURES])))]
plotdt[,Panel:=interaction(Country,Effect,sep="\n",lex.order=TRUE)]
plotdt[,Sig:=!is.na(OR_P)&OR_P<.05]
p <- ggplot(plotdt,aes(x=OR,y=Exposure_Label)) +
  geom_vline(xintercept=1,linetype=2,linewidth=.35) +
  geom_errorbarh(aes(xmin=OR_CI_Lower,xmax=OR_CI_Upper),height=.16,linewidth=.45) +
  geom_point(aes(shape=Sig),size=2.2) +
  facet_grid(.~Country+Effect,scales="free_x",space="free_x") +
  scale_shape_manual(values=c(`FALSE`=1,`TRUE`=16),guide="none") +
  labs(x="Odds ratio (95% CI)",y=NULL,title="Long-range longitudinal APIM: baseline health determinants and last-wave diabetes",subtitle="Adjusted for baseline husband age, wife age, and SES") +
  theme_bw(base_size=10) + theme(panel.grid.minor=element_blank(),strip.text=element_text(size=8),axis.text.y=element_text(size=9),plot.title=element_text(face="bold"))
ggsave(file.path(OUTPUT_DIR,"07_LongRange_APIM_OR_Figure.pdf"),p,width=16,height=5.8,units="in",device=cairo_pdf)
ggsave(file.path(OUTPUT_DIR,"07_LongRange_APIM_OR_Figure.png"),p,width=16,height=5.8,units="in",dpi=600)
