suppressMessages(library(variancePartition))
fns <- ls("package:variancePartition")
print(grep("var|part|dream|random|fit", fns, value=TRUE, ignore.case=TRUE))
