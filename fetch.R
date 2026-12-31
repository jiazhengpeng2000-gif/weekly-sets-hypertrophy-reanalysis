source("utf8.R")
f='data.hyp.RData'
if(!file.exists(f))download.file("https://files.osf.io/v1/resources/6z3xu/providers/osfstorage/6721005417f8228d6711503b",f,mode="wb",method="libcurl")
stopifnot(strsplit(system2("shasum",c("-a","256",f),stdout=T)," ")[[1]][1]=="ebfee324457644cde7f90297022afafff37ef50c8d52c1cb847a13204d9f064b")
load(f)
write.csv(data.hyp,"full.csv",row.names=FALSE)
