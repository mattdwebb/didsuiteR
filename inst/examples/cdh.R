# Built-in CDH: no external estimator packages are required.
library(didsuiteR)
school_data <- read.csv(system.file("extdata", "school_policy.csv", package="didsuiteR"))
result <- did_suite(school_data, "test_score", "year", "school",
                    gvar="first_treat", covariates="baseline_score",
                    data_mode="rcs", estimators="dch", inference="standard",
                    estimator_options=list(dch=list(effects=2)))
columns <- c("estimator", "estimate", "native_se", "native_p", "jackknife_se",
             "jackknife_p", "status")
print(result$summary[columns], digits=9, row.names=FALSE)
stopifnot(result$summary$estimator=="cdh", result$summary$status=="PASS",
          result$summary$jackknife_df==11)
