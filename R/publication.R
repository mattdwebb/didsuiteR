.publication_result <- function(x,options,level) {
  s <- x$summary; s$model <- s$estimator
  s$estimator_variant <- vapply(s$estimator,function(id).variant(id,options[[id]]),character(1))
  s$confidence_level <- level
  for(method in c("native","jackknife")) {
    se <- s[[paste0(method,"_se")]]; df <- s[[paste0(method,"_df")]]
    critical <- stats::qt((1+level)/2,df)
    valid <- is.finite(se) & se>=0 & !is.na(df) & df>0
    s[[paste0(method,"_ci_lower")]] <- ifelse(valid,s$estimate-critical*se,NA_real_)
    s[[paste0(method,"_ci_upper")]] <- ifelse(valid,s$estimate+critical*se,NA_real_)
  }
  x$summary <- s; x
}
.format_public <- function(x) ifelse(is.na(x),"N/A",formatC(x,digits=6,format="g"))
.publication_rows <- function(s) {
  ci <- function(method) if(is.na(s[[paste0(method,"_ci_lower")]]))"N/A" else
    paste0("[",.format_public(s[[paste0(method,"_ci_lower")]]),", ",.format_public(s[[paste0(method,"_ci_upper")]]),"]")
  data.frame(method=c("Native","Jackknife","Coefficient RI","Native-studentized RI"),
    ATT=rep(.format_public(s$estimate),4),SE=c(.format_public(s$native_se),.format_public(s$jackknife_se),"N/A","N/A"),
    CI=c(ci("native"),ci("jackknife"),"N/A","N/A"),
    p=c(.format_public(s$native_p),.format_public(s$jackknife_p),.format_public(s$ri_beta_p),.format_public(s$ri_t_native_p)),
    stringsAsFactors=FALSE)
}
.escape_public <- function(x,format) {
  if (format=="markdown") return(gsub("|","\\|",gsub("[\r\n]"," ",x),fixed=TRUE))
  mapping <- c("\\"="\\textbackslash{}","&"="\\&","%"="\\%","$"="\\$","#"="\\#","_"="\\_",
    "{"="\\{","}"="\\}","~"="\\textasciitilde{}","^"="\\textasciicircum{}","\n"=" ","\r"=" ")
  vapply(strsplit(enc2utf8(x),"",fixed=TRUE),function(chars)
    paste(ifelse(chars %in% names(mapping),unname(mapping[chars]),chars),collapse=""),character(1))
}
.publication_export <- function(x,format) {
  endrow <- paste0(" ",intToUtf8(c(92L,92L)))
  out <- if(format=="latex") c("% Requires \\usepackage{booktabs,longtable}",
    "\\begin{longtable}{lrrrr}","\\toprule",paste0("Method & ATT & SE & CI & p-value",endrow),"\\midrule") else character()
  for(i in seq_len(nrow(x$summary))) {
    s <- x$summary[i,,drop=FALSE]; d <- .publication_rows(s)
    label <- .escape_public(paste(s$model,s$estimator_variant,s$target_label,sep="; "),format)
    note <- .escape_public(paste0(100*s$confidence_level,"% native/jackknife confidence intervals. Status: ",s$status,
      ". N/A means unavailable or not requested; RI columns contain p-values, not confidence intervals."),format)
    if(format=="latex") {
      out <- c(out,paste0("\\multicolumn{5}{p{0.92\\linewidth}}{",label,"}",endrow),
        apply(d,1,function(row) paste0(paste(.escape_public(row,format),collapse=" & "),endrow)),
        paste0("\\multicolumn{5}{p{0.92\\linewidth}}{",note,"}",endrow),"\\addlinespace")
    } else {
      out <- c(out,paste0("**",label,"**"),"","| Method | ATT | SE | CI | p-value |","|---|---:|---:|---|---:|",
        apply(d,1,function(row)paste0("| ",paste(.escape_public(row,format),collapse=" | ")," |")),"",note,"")
    }
  }
  if(format=="latex") out <- c(out,"\\bottomrule","\\end{longtable}")
  out
}
