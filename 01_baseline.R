rm(list=ls())

INPUT_DB <- "ANALYSIS_DIABETES"

MYSQL_HOST <- "127.0.0.1"
MYSQL_PORT <- 3306
MYSQL_USER <- "gzzjl"

MYSQL_PASSWORD <- Sys.getenv("APIM_DB_PASSWORD")

SCRIPT_DIR <- local({
  script_name <- "01_baseline.R"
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

OUTPUT_DIR <- file.path(SCRIPT_DIR, "baseline")

dir.create(
  OUTPUT_DIR,
  recursive=TRUE,
  showWarnings=FALSE
)

library(DBI)
library(RMariaDB)
library(data.table)

options(
  stringsAsFactors=FALSE,
  scipen=999
)

connect_mysql <- function(dbname=NULL) {
  
  args <- list(
    drv=RMariaDB::MariaDB(),
    host=MYSQL_HOST,
    port=MYSQL_PORT,
    user=MYSQL_USER
  )
  
  if (nzchar(MYSQL_PASSWORD)) {
    args$password <- MYSQL_PASSWORD
  }
  
  if (!is.null(dbname)) {
    args$dbname <- dbname
  }
  
  do.call(
    DBI::dbConnect,
    args
  )
}

con <- connect_mysql(INPUT_DB)

on.exit(
  try(
    DBI::dbDisconnect(con),
    silent=TRUE
  ),
  add=TRUE
)

WAVES <- c(
  
  "HRS_wave10",
  "HRS_wave11",
  "HRS_wave12",
  "HRS_wave13",
  "HRS_wave14",
  
  "CHARLS_wave1",
  "CHARLS_wave2",
  "CHARLS_wave3",
  "CHARLS_wave4",
  
  "ELSA_wave5",
  "ELSA_wave6",
  "ELSA_wave7",
  "ELSA_wave8",
  "ELSA_wave9",
  
  "MHAS_wave3",
  "MHAS_wave4",
  "MHAS_wave5",
  
  "SHARE_wave4",
  "SHARE_wave5",
  "SHARE_wave6",
  "SHARE_wave7",
  "SHARE_wave8"
)

db_tables <- DBI::dbListTables(con)

required_meta_tables <- c(
  "APIM_BUILD_MANIFEST",
  "COLUMN_INDEX",
  "COLUMN_METADATA"
)

missing_meta <- setdiff(
  required_meta_tables,
  db_tables
)

if (length(missing_meta)>0L) {
  
  stop(
    "[停止] ",
    INPUT_DB,
    " 缺少数据库构建索引表：",
    paste(
      missing_meta,
      collapse=", "
    )
  )
}

manifest <- as.data.table(
  DBI::dbReadTable(
    con,
    "APIM_BUILD_MANIFEST"
  )
)

column_index <- as.data.table(
  DBI::dbReadTable(
    con,
    "COLUMN_INDEX"
  )
)

column_metadata <- as.data.table(
  DBI::dbReadTable(
    con,
    "COLUMN_METADATA"
  )
)

missing_waves <- setdiff(
  WAVES,
  unique(manifest$logical_table)
)

if (length(missing_waves)>0L) {
  
  stop(
    "[停止] 数据库中缺少以下逻辑Wave：",
    paste(
      missing_waves,
      collapse=", "
    )
  )
}

restore_metadata <- function(dt, target_table) {
  
  meta <- column_metadata[which(column_metadata[["logical_table"]] == target_table)]
  
  if (nrow(meta)==0L) {
    return(dt)
  }
  
  for (i in seq_len(nrow(meta))) {
    
    nm <- meta$column_name[i]
    
    if (!nm %in% names(dt)) {
      next
    }
    
    is_fac <- (
      !is.na(meta$is_factor[i]) &&
        as.integer(meta$is_factor[i])==1L
    )
    
    is_ord <- (
      !is.na(meta$is_ordered[i]) &&
        as.integer(meta$is_ordered[i])==1L
    )
    
    if (is_fac) {
      
      lev_string <- meta$factor_levels[i]
      
      if (
        !is.na(lev_string) &&
        nzchar(lev_string)
      ) {
        
        lev <- strsplit(
          lev_string,
          "\u001F",
          fixed=TRUE
        )[[1L]]
        
      } else {
        
        lev <- sort(
          unique(
            as.character(
              dt[[nm]][
                !is.na(dt[[nm]])
              ]
            )
          )
        )
      }
      
      dt[[nm]] <- factor(
        as.character(dt[[nm]]),
        levels=lev,
        ordered=is_ord
      )
    }
    
    lab <- meta$variable_label[i]
    
    if (
      !is.na(lab) &&
      nzchar(lab)
    ) {
      
      attr(
        dt[[nm]],
        "label"
      ) <- lab
    }
  }
  
  dt
}

read_logical_wave <- function(target_table) {
  
  m <- manifest[which(manifest[["logical_table"]] == target_table)][order(part_number)]
  
  if (nrow(m)==0L) {
    
    stop(
      "[停止] manifest中找不到：",
      target_table
    )
  }
  
  primary_keys <- unique(
    m$primary_key
  )
  
  if (length(primary_keys)!=1L) {
    
    stop(
      "[停止] ",
      target_table,
      " 的part主键不一致：",
      paste(
        primary_keys,
        collapse=", "
      )
    )
  }
  
  pk <- primary_keys[1L]
  
  physical_tables <- m$physical_table
  
  absent <- setdiff(
    physical_tables,
    db_tables
  )
  
  if (length(absent)>0L) {
    
    stop(
      "[停止] ",
      target_table,
      " 缺少物理表：",
      paste(
        absent,
        collapse=", "
      )
    )
  }
  
  expected_n <- unique(
    m$n_rows
  )
  
  if (length(expected_n)!=1L) {
    
    stop(
      "[停止] ",
      target_table,
      " 的manifest记录了不一致的样本量：",
      paste(
        expected_n,
        collapse=", "
      )
    )
  }
  
  expected_n <- as.integer(
    expected_n[1L]
  )
  
  parts <- lapply(
    physical_tables,
    function(tb) {
      
      x <- as.data.table(
        DBI::dbReadTable(
          con,
          tb
        )
      )

      x
    }
  )
  
  for (i in seq_along(parts)) {
    
    if (!pk %in% names(parts[[i]])) {
      
      stop(
        "[停止] ",
        physical_tables[i],
        " 缺少主键：",
        pk
      )
    }
    
    if (nrow(parts[[i]])!=expected_n) {
      
      stop(
        "[停止] ",
        physical_tables[i],
        " 实际行数=",
        nrow(parts[[i]]),
        "，manifest记录=",
        expected_n
      )
    }
  }
  
  ref_ids <- as.character(
    parts[[1L]][[pk]]
  )
  
  if (anyNA(ref_ids)) {
    
    stop(
      "[停止] ",
      physical_tables[1L],
      " 主键 ",
      pk,
      " 存在NA。"
    )
  }
  
  if (anyDuplicated(ref_ids)) {
    
    stop(
      "[停止] ",
      physical_tables[1L],
      " 主键 ",
      pk,
      " 存在重复。"
    )
  }
  
  out <- copy(
    parts[[1L]]
  )
  
  if (length(parts)>1L) {
    
    for (i in 2:length(parts)) {
      
      p <- parts[[i]]
      
      ids <- as.character(
        p[[pk]]
      )
      
      if (anyNA(ids)) {
        
        stop(
          "[停止] ",
          physical_tables[i],
          " 主键 ",
          pk,
          " 存在NA。"
        )
      }
      
      if (anyDuplicated(ids)) {
        
        stop(
          "[停止] ",
          physical_tables[i],
          " 主键 ",
          pk,
          " 存在重复。"
        )
      }
      
      if (!setequal(ref_ids, ids)) {
        
        stop(
          "[停止] ",
          target_table,
          " 的 ",
          physical_tables[i],
          " 与part001主键集合不一致。"
        )
      }
      
      duplicate_nonkey <- intersect(
        setdiff(
          names(out),
          pk
        ),
        setdiff(
          names(p),
          pk
        )
      )
      
      if (length(duplicate_nonkey)>0L) {
        
        stop(
          "[停止] ",
          target_table,
          " 分表间出现重复普通字段：",
          paste(
            duplicate_nonkey,
            collapse=", "
          )
        )
      }
      
      setkeyv(
        out,
        pk
      )
      
      setkeyv(
        p,
        pk
      )
      
      out <- p[out]
      
      if (nrow(out)!=expected_n) {
        
        stop(
          "[停止] ",
          target_table,
          " 拼接 ",
          physical_tables[i],
          " 后行数异常：",
          nrow(out),
          "，预期=",
          expected_n
        )
      }
      
      setcolorder(
        out,
        c(
          pk,
          setdiff(
            names(out),
            pk
          )
        )
      )
    }
  }
  
  idx <- match(
    ref_ids,
    as.character(
      out[[pk]]
    )
  )
  
  if (anyNA(idx)) {
    
    stop(
      "[停止] ",
      target_table,
      " 无法恢复part001原始顺序。"
    )
  }
  
  out <- out[idx]
  
  if (
    !identical(
      as.character(out[[pk]]),
      ref_ids
    )
  ) {
    
    stop(
      "[停止] ",
      target_table,
      " 拼接后主键顺序恢复失败。"
    )
  }
  
  expected_index <- column_index[which(column_index[["logical_table"]] == target_table)]
  
  expected_cols <- unique(
    expected_index$column_name
  )
  
  missing_cols <- setdiff(
    expected_cols,
    names(out)
  )
  
  if (length(missing_cols)>0L) {
    
    stop(
      "[停止] ",
      target_table,
      " 还原后缺少字段：",
      paste(
        missing_cols,
        collapse=", "
      )
    )
  }
  
  if (nrow(out)!=expected_n) {
    
    stop(
      "[停止] ",
      target_table,
      " 最终样本量=",
      nrow(out),
      "，manifest预期=",
      expected_n
    )
  }
  
  out <- restore_metadata(
    out,
    target_table
  )

  out
}

get_wave_number <- function(logical_table) {
  
  as.integer(
    sub(
      ".*_wave",
      "",
      logical_table
    )
  )
}

get_cohort <- function(logical_table) {
  
  sub(
    "_wave.*",
    "",
    logical_table
  )
}

baseline_variables <- function(dt, logical_table) {
  w <- get_wave_number(logical_table)
  cohort <- get_cohort(logical_table)
  nms <- names(dt)
  
  respondent_wave <- grep(paste0("^r", w), nms, value=TRUE)
  
  household_wave <- grep(paste0("^(h", w, "|hh", w, ")"), nms, value=TRUE)
  
  static_vars <- intersect(c("ragender","raeducl","raracem","rarace","racohbyr","rabyear","rabmonth","racountry","rabplace"), nms)
  ses_vars <- intersect("SES", nms)
  
  vars <- unique(c(static_vars, respondent_wave, household_wave, ses_vars))
  
  id_patterns <- c("^ID$","^id$","hhidpn","HHIDPN","idauniq","mergeid","^hhid$","^pn$","^personid$","^householdid$")
  is_id <- Reduce(`|`, lapply(id_patterns, function(p) grepl(p, vars, ignore.case=TRUE)))
  is_inwave <- grepl("^inw[0-9]+$", vars, ignore.case=TRUE)
  vars <- vars[!is_id & !is_inwave]
  
  age_candidates <- intersect(c(paste0("r",w,"agey_b"),paste0("r",w,"agey")), vars)
  income_candidates <- switch(cohort,
                              HRS=intersect(c(paste0("h",w,"itot"),paste0("h",w,"itotc")),vars),
                              CHARLS=intersect(c(paste0("hh",w,"itot"),paste0("hh",w,"itotc")),vars),
                              ELSA=intersect(c(paste0("h",w,"itot"),paste0("h",w,"itotc")),vars),
                              MHAS=intersect(c(paste0("h",w,"itot"),paste0("h",w,"itotc")),vars),
                              SHARE=intersect(c(paste0("h",w,"ittot"),paste0("h",w,"itotc")),vars),
                              character(0)
  )
  weight_candidates <- if (cohort=="ELSA") intersect(paste0("r",w,"cwtresp"),vars) else intersect(paste0("r",w,"wtresp"),vars)
  core_wave <- intersect(c(
    paste0("r",w,"work"),paste0("r",w,"mstat"),
    paste0("r",w,"loneliness"),paste0("r",w,"socialpart"),paste0("r",w,"lifesat"),
    paste0("r",w,"sleep"),paste0("r",w,"depress"),paste0("r",w,"gactx"),
    paste0("r",w,"diabetes"),
    paste0("r",w,"smokev"),paste0("r",w,"drink"),
    paste0("r",w,"mbmi"),paste0("r",w,"mbmic")
  ),vars)
  
  first_vars <- unique(c("ragender",age_candidates,"raeducl",income_candidates,"SES",core_wave,weight_candidates))
  first_vars <- first_vars[first_vars %in% vars]
  c(first_vars,setdiff(vars,first_vars))
}

expected_core_fields <- function(logical_table) {
  w <- get_wave_number(logical_table)
  cohort <- get_cohort(logical_table)
  
  age <- if (cohort=="HRS") paste0("r",w,"agey_b") else paste0("r",w,"agey")
  income <- switch(cohort,
                   HRS=paste0("h",w,"itot"),
                   CHARLS=paste0("hh",w,"itot"),
                   ELSA=paste0("h",w,"itot"),
                   MHAS=paste0("h",w,"itot"),
                   SHARE=paste0("h",w,"ittot")
  )
  weight <- if (cohort=="ELSA") paste0("r",w,"cwtresp") else paste0("r",w,"wtresp")
  
  exposure <- c(paste0("r",w,"socialpart"),paste0("r",w,"lifesat"),paste0("r",w,"depress"),paste0("r",w,"gactx"))
  if (!(cohort=="MHAS" && w==3L)) exposure <- c(paste0("r",w,"loneliness"),exposure)
  if (!(cohort=="HRS" && w==11L)) exposure <- c(exposure,paste0("r",w,"sleep"))
  
  c("ragender","raeducl",age,income,paste0("r",w,"work"),exposure,paste0("r",w,"diabetes"),weight,"SES")
}

validate_current_cleaning_fields <- function(dt, logical_table) {
  expected <- expected_core_fields(logical_table)
  missing <- setdiff(expected,names(dt))
  if (length(missing)>0L) stop("[停止] ",logical_table," 与新版数据清洗代码字段不一致，缺少：",paste(missing,collapse=", "))

  invisible(TRUE)
}

fmt_p <- function(p) {
  
  if (
    length(p)==0L ||
    is.na(p) ||
    !is.finite(p)
  ) {
    
    return("NA")
  }
  
  if (p<0.001) {
    
    return("<0.001")
  }
  
  sprintf(
    "%.3f",
    p
  )
}

fmt_num <- function(
    x,
    digits=2L
) {
  
  if (
    length(x)==0L ||
    is.na(x) ||
    !is.finite(x)
  ) {
    
    return("NA")
  }
  
  formatC(
    x,
    format="f",
    digits=digits
  )
}

normalize_sex <- function(x) {
  
  z <- trimws(
    tolower(
      as.character(x)
    )
  )
  
  out <- rep(
    NA_character_,
    length(z)
  )
  
  out[
    z %in% c(
      "male",
      "man",
      "men",
      "m",
      "1",
      "1. male",
      "1 male"
    )
  ] <- "Male"
  
  out[
    z %in% c(
      "female",
      "woman",
      "women",
      "f",
      "2",
      "2. female",
      "2 female"
    )
  ] <- "Female"
  
  raw <- as.character(x)
  
  out[
    is.na(out) &
      grepl(
        "^male$",
        raw,
        ignore.case=TRUE
      )
  ] <- "Male"
  
  out[
    is.na(out) &
      grepl(
        "^female$",
        raw,
        ignore.case=TRUE
      )
  ] <- "Female"
  
  factor(
    out,
    levels=c(
      "Male",
      "Female"
    )
  )
}

is_continuous_variable <- function(x,nm) {
  nm_lower <- tolower(nm)
  if (grepl("loneliness|lifesat",nm_lower)) return(TRUE)
  if (grepl("(_c$|bmic$|diabetes$|smokev$|drink$|gactx$|socialpart$|sleep$|depress$|work$|mstat$)",nm_lower)) return(FALSE)
  if (is.factor(x) || is.character(x) || is.logical(x)) return(FALSE)
  if (is.numeric(x) || is.integer(x)) {
    ux <- unique(x[!is.na(x)])
    if (length(ux)<=5L) return(FALSE)
    return(TRUE)
  }
  FALSE
}

continuous_smd <- function(
    x,
    sex
) {
  
  xm <- x[
    sex=="Male" &
      !is.na(x)
  ]
  
  xf <- x[
    sex=="Female" &
      !is.na(x)
  ]
  
  if (
    length(xm)<2L ||
    length(xf)<2L
  ) {
    
    return(NA_real_)
  }
  
  s1 <- stats::sd(xm)
  s2 <- stats::sd(xf)
  
  sp <- sqrt(
    (
      s1^2 +
        s2^2
    ) / 2
  )
  
  if (
    !is.finite(sp) ||
    sp==0
  ) {
    
    return(0)
  }
  
  abs(
    mean(xm) -
      mean(xf)
  ) / sp
}

categorical_smd <- function(
    x,
    sex
) {
  
  ok <- (
    !is.na(x) &
      !is.na(sex)
  )
  
  if (!any(ok)) {
    
    return(NA_real_)
  }
  
  tab <- table(
    x[ok],
    sex[ok]
  )
  
  if (
    nrow(tab)<2L ||
    ncol(tab)<2L
  ) {
    
    return(0)
  }
  
  pm <- tab[, "Male"] /
    sum(
      tab[, "Male"]
    )
  
  pf <- tab[, "Female"] /
    sum(
      tab[, "Female"]
    )
  
  if (length(pm)>2L) {
    
    pm2 <- pm[
      -length(pm)
    ]
    
    pf2 <- pf[
      -length(pf)
    ]
    
    sm <- diag(pm2) -
      tcrossprod(pm2)
    
    sf <- diag(pf2) -
      tcrossprod(pf2)
    
    s <- (
      sm +
        sf
    ) / 2
    
    d <- pm2 -
      pf2
    
    if (
      requireNamespace(
        "MASS",
        quietly=TRUE
      )
    ) {
      
      val <- tryCatch(
        
        as.numeric(
          sqrt(
            t(d) %*%
              MASS::ginv(s) %*%
              d
          )
        ),
        
        error=function(e) NA_real_
        
      )
      
      return(val)
      
    } else {
      
      inv <- tryCatch(
        solve(s),
        error=function(e) NULL
      )
      
      if (is.null(inv)) {
        
        return(NA_real_)
      }
      
      return(
        as.numeric(
          sqrt(
            t(d) %*%
              inv %*%
              d
          )
        )
      )
    }
  }
  
  p1 <- as.numeric(
    pm[1L]
  )
  
  p2 <- as.numeric(
    pf[1L]
  )
  
  den <- sqrt(
    (
      p1 * (1-p1) +
        p2 * (1-p2)
    ) / 2
  )
  
  if (
    !is.finite(den) ||
    den==0
  ) {
    
    return(0)
  }
  
  abs(
    p1 -
      p2
  ) / den
}

categorical_test <- function(
    x,
    sex
) {
  
  ok <- (
    !is.na(x) &
      !is.na(sex)
  )
  
  tab <- table(
    x[ok],
    sex[ok]
  )
  
  if (
    nrow(tab)<2L ||
    ncol(tab)<2L
  ) {
    
    return(
      list(
        p=NA_real_,
        test=""
      )
    )
  }
  
  chi <- suppressWarnings(
    tryCatch(
      chisq.test(
        tab,
        correct=FALSE
      ),
      error=function(e) NULL
    )
  )
  
  if (is.null(chi)) {
    
    return(
      list(
        p=NA_real_,
        test=""
      )
    )
  }
  
  if (
    any(chi$expected<5) &&
    all(
      dim(tab)==c(
        2L,
        2L
      )
    )
  ) {
    
    ft <- tryCatch(
      fisher.test(tab),
      error=function(e) NULL
    )
    
    if (!is.null(ft)) {
      
      return(
        list(
          p=ft$p.value,
          test="Fisher"
        )
      )
    }
  }
  
  list(
    p=chi$p.value,
    test="χ²"
  )
}

make_baseline <- function(
    dt,
    logical_table
) {
  
  if (!"ragender" %in% names(dt)) {
    
    stop(
      "[停止] ",
      logical_table,
      " 缺少ragender，无法按Male/Female生成基线表。"
    )
  }
  
  sex <- normalize_sex(
    dt$ragender
  )
  
  unknown_sex <- sum(
    is.na(sex)
  )
  
  if (unknown_sex>0L) {
    
    vals <- unique(
      as.character(
        dt$ragender[
          is.na(sex) &
            !is.na(dt$ragender)
        ]
      )
    )
    
    stop(
      "[停止] ",
      logical_table,
      " 有 ",
      unknown_sex,
      " 行性别无法识别。原始取值：",
      paste(
        head(
          vals,
          20L
        ),
        collapse=", "
      )
    )
  }
  
  n_male <- sum(
    sex=="Male"
  )
  
  n_female <- sum(
    sex=="Female"
  )
  
  if (
    n_male==0L ||
    n_female==0L
  ) {
    
    stop(
      "[停止] ",
      logical_table,
      " Male/Female至少一组为0。"
    )
  }
  
  if (n_male!=n_female || (n_male+n_female)!=nrow(dt)) {
    stop(
      "[停止] ",logical_table,
      " 最终夫妻样本不平衡：N=",nrow(dt),
      "，Male=",n_male,
      "，Female=",n_female,
      "。Baseline不继续生成。"
    )
  }

  vars <- baseline_variables(
    dt,
    logical_table
  )
  
  vars <- setdiff(
    vars,
    "ragender"
  )
  
  result <- list()
  
  k <- 1L
  
  result[[k]] <- data.table(
    
    variable="n",
    
    level="",
    
    Male=as.character(
      n_male
    ),
    
    Female=as.character(
      n_female
    ),
    
    p="",
    
    test="",
    
    SMD="",
    
    Missing=""
  )
  
  k <- k + 1L
  
  for (nm in vars) {
    
    x <- dt[[nm]]
    
    missing_pct <- mean(
      is.na(x)
    ) * 100
    
    if (
      is_continuous_variable(
        x,
        nm
      )
    ) {
      
      xm <- x[
        sex=="Male"
      ]
      
      xf <- x[
        sex=="Female"
      ]
      
      if (
        sum(!is.na(xm))>0L
      ) {
        
        male_txt <- sprintf(
          "%.2f (%.2f)",
          mean(
            xm,
            na.rm=TRUE
          ),
          sd(
            xm,
            na.rm=TRUE
          )
        )
        
      } else {
        
        male_txt <- "NA"
      }
      
      if (
        sum(!is.na(xf))>0L
      ) {
        
        female_txt <- sprintf(
          "%.2f (%.2f)",
          mean(
            xf,
            na.rm=TRUE
          ),
          sd(
            xf,
            na.rm=TRUE
          )
        )
        
      } else {
        
        female_txt <- "NA"
      }
      
      tt <- tryCatch(
        t.test(
          x ~ sex
        ),
        error=function(e) NULL
      )
      
      p <- if (
        is.null(tt)
      ) {
        
        NA_real_
        
      } else {
        
        tt$p.value
      }
      
      smd <- continuous_smd(
        x,
        sex
      )
      
      result[[k]] <- data.table(
        
        variable=paste0(
          nm,
          " (mean (SD))"
        ),
        
        level="",
        
        Male=male_txt,
        
        Female=female_txt,
        
        p=fmt_p(p),
        
        test=ifelse(
          is.na(p),
          "",
          "t"
        ),
        
        SMD=ifelse(
          is.na(smd),
          "NA",
          fmt_num(
            smd,
            3L
          )
        ),
        
        Missing=fmt_num(
          missing_pct,
          1L
        )
      )
      
      k <- k + 1L
      
    } else {
      
      xfct <- if (
        is.factor(x)
      ) {
        
        x
        
      } else {
        
        factor(x)
      }
      
      levs <- levels(
        xfct
      )
      
      if (length(levs)==0L) {
        
        next
      }
      
      tst <- categorical_test(
        xfct,
        sex
      )
      
      smd <- categorical_smd(
        xfct,
        sex
      )
      
      male_den <- sum(
        sex=="Male" &
          !is.na(xfct)
      )
      
      female_den <- sum(
        sex=="Female" &
          !is.na(xfct)
      )
      
      for (
        j in seq_along(levs)
      ) {
        
        lev <- levs[j]
        
        male_n <- sum(
          sex=="Male" &
            !is.na(xfct) &
            xfct==lev
        )
        
        female_n <- sum(
          sex=="Female" &
            !is.na(xfct) &
            xfct==lev
        )
        
        male_pct <- if (
          male_den>0L
        ) {
          
          100 *
            male_n /
            male_den
          
        } else {
          
          NA_real_
        }
        
        female_pct <- if (
          female_den>0L
        ) {
          
          100 *
            female_n /
            female_den
          
        } else {
          
          NA_real_
        }
        
        result[[k]] <- data.table(
          
          variable=if (
            j==1L
          ) {
            
            paste0(
              nm,
              " (%)"
            )
            
          } else {
            
            ""
          },
          
          level=as.character(
            lev
          ),
          
          Male=if (
            is.na(male_pct)
          ) {
            
            "NA"
            
          } else {
            
            sprintf(
              "%d (%.1f)",
              male_n,
              male_pct
            )
          },
          
          Female=if (
            is.na(female_pct)
          ) {
            
            "NA"
            
          } else {
            
            sprintf(
              "%d (%.1f)",
              female_n,
              female_pct
            )
          },
          
          p=if (
            j==1L
          ) {
            
            fmt_p(
              tst$p
            )
            
          } else {
            
            ""
          },
          
          test=if (
            j==1L
          ) {
            
            tst$test
            
          } else {
            
            ""
          },
          
          SMD=if (
            j==1L
          ) {
            
            ifelse(
              is.na(smd),
              "NA",
              fmt_num(
                smd,
                3L
              )
            )
            
          } else {
            
            ""
          },
          
          Missing=if (
            j==1L
          ) {
            
            fmt_num(
              missing_pct,
              1L
            )
            
          } else {
            
            ""
          }
        )
        
        k <- k + 1L
      }
    }
  }
  
  rbindlist(
    result,
    use.names=TRUE,
    fill=TRUE
  )
}

summary_list <- vector(
  "list",
  length(WAVES)
)

for (
  i in seq_along(WAVES)
) {
  
  logical_table <- WAVES[i]

  dt <- read_logical_wave(
    logical_table
  )
  
  validate_current_cleaning_fields(dt, logical_table)
  
  vars_used <- baseline_variables(
    dt,
    logical_table
  )

  baseline <- make_baseline(
    dt,
    logical_table
  )
  
  outfile <- file.path(
    OUTPUT_DIR,
    paste0(
      logical_table,
      "_baseline.csv"
    )
  )
  
  data.table::fwrite(
    baseline,
    outfile,
    bom=TRUE,
    na=""
  )
  
  summary_list[[i]] <- data.table(
    
    logical_table=logical_table,
    
    n=nrow(dt),
    
    n_couples=sum(normalize_sex(dt$ragender)=="Male"),
    
    n_male=sum(normalize_sex(dt$ragender)=="Male"),
    
    n_female=sum(normalize_sex(dt$ragender)=="Female"),
    
    male_female_difference=sum(normalize_sex(dt$ragender)=="Male")-sum(normalize_sex(dt$ragender)=="Female"),
    
    n_columns_database=ncol(dt),
    
    n_baseline_variables=length(
      vars_used
    ),
    
    output_file=outfile
  )

  rm(
    dt,
    baseline
  )
  
  invisible(
    gc()
  )
}

UKB_DYAD_TABLE <- "UKB_APIM_FORMAL_DYAD_V8"
UKB_PERSON_TABLE <- "UKB_APIM_FORMAL_PERSON_V8"
ukb_dyad_columns <- DBI::dbListFields(con,DBI::Id(schema="ANALYSIS_DIABETES",table=UKB_DYAD_TABLE))
ukb_person_columns <- DBI::dbListFields(con,DBI::Id(schema="ANALYSIS_DIABETES",table=UKB_PERSON_TABLE))
ukb_required_dyad <- c("couple_id","wave","h_eid","w_eid","h_age","w_age","h_sex","w_sex","h_loneliness_z","w_loneliness_z","h_socialpart","w_socialpart","h_sleep","w_sleep","h_depress","w_depress","h_gactx","w_gactx","h_diabetes","w_diabetes","h_education","w_education","h_work","w_work","h_income_tertile","w_income_tertile","h_SES","w_SES")
ukb_required_person <- c("eid","wave","income","education","work","age","sex_clean")
if(length(setdiff(ukb_required_dyad,ukb_dyad_columns))) stop("UKB V8夫妻表缺少实际字段：",paste(setdiff(ukb_required_dyad,ukb_dyad_columns),collapse=", "))
if(length(setdiff(ukb_required_person,ukb_person_columns))) stop("UKB V8个人表缺少实际字段：",paste(setdiff(ukb_required_person,ukb_person_columns),collapse=", "))

read_ukb_baseline_wave <- function(w) {
  z <- as.data.table(DBI::dbGetQuery(con,paste0("SELECT * FROM `ANALYSIS_DIABETES`.`",UKB_DYAD_TABLE,"` WHERE wave=",as.integer(w))))
  if(anyDuplicated(z$couple_id)) stop("UKB Wave ",w," couple_id重复")
  n <- nrow(z)
  h <- data.table(ragender=rep("Male",n))
  f <- data.table(ragender=rep("Female",n))
  map <- c(age="age",loneliness="loneliness_z",socialpart="socialpart",sleep="sleep",depress="depress",gactx="gactx",diabetes="diabetes",work="work",education="education",income_tertile="income_tertile",SES="SES")
  for(key in names(map)) {
    col <- map[[key]]
    hn <- paste0("h_",col); wn <- paste0("w_",col)
    if(!all(c(hn,wn) %in% names(z))) stop("UKB V8缺少：",paste(setdiff(c(hn,wn),names(z)),collapse=", "))
    target <- if(key=="age") paste0("r",w,"agey") else if(key=="income_tertile") paste0("h",w,"itotc") else if(key=="SES") "SES" else if(key=="education") "raeducl" else paste0("r",w,key)
    set(h,j=target,value=z[[hn]]);set(f,j=target,value=z[[wn]])
  }

  pp <- as.data.table(DBI::dbGetQuery(con,paste0("SELECT eid,wave,income FROM `ANALYSIS_DIABETES`.`",UKB_PERSON_TABLE,"` WHERE wave=",as.integer(w))))
  if(anyDuplicated(pp,by=c("eid","wave"))) stop("UKB V8 person eid+wave不唯一")
  hi <- pp[match(as.character(z$h_eid),as.character(pp$eid)),income]
  wi <- pp[match(as.character(z$w_eid),as.character(pp$eid)),income]
  if(anyNA(hi)|anyNA(wi)) stop("UKB V8 dyad与person收入关联失败")
  set(h,j=paste0("h",w,"itot"),value=hi);set(f,j=paste0("h",w,"itot"),value=wi)
  rbindlist(list(h,f),use.names=TRUE,fill=TRUE)
}
for(w in c(1L,2L)) {
  logical_table <- paste0("UKB_wave",w)
  dt <- read_ukb_baseline_wave(w)
  baseline <- make_baseline(dt,logical_table)
  outfile <- file.path(OUTPUT_DIR,paste0(logical_table,"_baseline.csv"))
  fwrite(baseline,outfile,bom=TRUE,na="")
  summary_list[[length(summary_list)+1L]] <- data.table(logical_table=logical_table,n=nrow(dt),n_couples=nrow(dt)/2L,n_male=nrow(dt)/2L,n_female=nrow(dt)/2L,male_female_difference=0L,n_columns_database=ncol(dt),n_baseline_variables=length(baseline_variables(dt,logical_table)),output_file=outfile)
  rm(dt,baseline)
}

summary_dt <- rbindlist(
  summary_list
)

summary_file <- file.path(
  OUTPUT_DIR,
  "_baseline_generation_summary.csv"
)

fwrite(
  summary_dt,
  summary_file,
  bom=TRUE,
  na=""
)

if (
  nrow(summary_dt)!=24L
) {
  
  stop(
    "[停止] 最终生成记录不是24个Wave。实际=",
    nrow(summary_dt)
  )
}

if (any(summary_dt$n_male!=summary_dt$n_female) ||
    any(summary_dt$n!=(summary_dt$n_male+summary_dt$n_female))) {
  stop("[停止] 24张Baseline汇总中存在最终夫妻样本Male/Female不平衡。")
}

expected_n_from_manifest <- vapply(
  c(WAVES,"UKB_wave1","UKB_wave2"),
  function(target_table) {
    
    x <- unique(
      manifest[which(manifest[["logical_table"]] == target_table)]$n_rows
    )
    
    if (length(x)!=1L) {
      return(NA_integer_)
    }
    
    as.integer(
      x[1L]
    )
  },
  integer(1)
)

names(
  expected_n_from_manifest
) <- c(WAVES,"UKB_wave1","UKB_wave2")
expected_n_from_manifest[c("UKB_wave1","UKB_wave2")] <- 2L*vapply(c(1L,2L),function(w) as.integer(DBI::dbGetQuery(con,paste0("SELECT COUNT(*) AS n FROM `ANALYSIS_DIABETES`.`",UKB_DYAD_TABLE,"` WHERE wave=",w))$n[1L]),integer(1))

summary_dt[
  ,
  manifest_n := expected_n_from_manifest[
    logical_table
  ]
]

summary_dt[
  ,
  n_match_manifest := (
    n ==
      manifest_n
  )
]

if (
  any(
    !summary_dt$n_match_manifest
  )
) {
  
  bad <- summary_dt[
    n_match_manifest==FALSE
  ]

  stop(
    "[停止] 有Wave最终样本量与manifest不一致。"
  )
}

fwrite(
  summary_dt,
  summary_file,
  bom=TRUE,
  na=""
)
