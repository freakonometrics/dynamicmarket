# Run from the repository root after rendering or after Rscript run.R.
# The reference CSVs in data/ should be unchanged.
input <- read.csv("tools/reference.csv",stringsAsFactors=FALSE)
stopifnot(all(file.exists(input$file)))
bad <- unname(tools::md5sum(input$file)) != input$md5
if(any(bad)) stop("Reference files differ: ",paste(input$file[bad],collapse=", "))
read_text <- function(f) read.csv(f,colClasses="character",check.names=FALSE,na.strings=character())
tab <- sprintf("tables/table%02d.csv",1:13)
fig <- sprintf("figures/fig%d.csv",1:7)
stopifnot(all(file.exists(c(tab,fig))))
stopifnot(identical(vapply(tab,function(f)nrow(read_text(f)),1L,USE.NAMES=FALSE),
          as.integer(c(8,12,5,10,7,12,10,9,5,4,9,4,10))))
stopifnot(identical(vapply(fig,function(f)nrow(read_text(f)),1L,USE.NAMES=FALSE),
          as.integer(c(3636,3636,144,3636,12,1212,12))))
md <- readLines("README.md",warn=FALSE,encoding="UTF-8")
links <- grep("^!\\[",md,value=TRUE)
stopifnot(length(links)==7,all(file.exists(sub("^.*\\((.*)\\)$","\\1",links))))
if(all(file.exists(file.path("fresh",c(tab,fig))))) {
  n <- vapply(tab,function(f){
    l <- read_text(f); r <- read_text(file.path("fresh",f))
    stopifnot(identical(dim(l),dim(r)),identical(names(l),names(r)))
    sum(l!=r)
  },numeric(1))
  print(data.frame(table=1:13,different_printed_cells=n),row.names=FALSE)
  series <- function(f) {
    a <- read.csv(f,stringsAsFactors=FALSE)
    a[do.call(order,unname(as.list(a[names(a)!="value"]))),]
  }
  m <- vapply(fig,function(f) {
    x <- series(f); y <- series(file.path("fresh",f))
    ix <- names(x)!="value"
    stopifnot(all(x[ix]==y[ix]))
    max(abs(x$value-y$value))
  },numeric(1))
  print(data.frame(figure=1:7,maximum_absolute_difference=m),row.names=FALSE)
}
message("Reference files, 13 tables, 7 underlying series and 7 image links checked.")
