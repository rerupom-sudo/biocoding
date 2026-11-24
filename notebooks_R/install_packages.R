packages <- c(
  "data.table", "Matrix", "ggplot2", "cowplot", "glmnet", "xgboost",
  "ranger", "rpart", "ncvreg", "sparsegl", "nnet", "knitr", "IRdisplay",
  "jsonlite", "IRkernel"
)
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}
IRkernel::installspec(user = TRUE)
