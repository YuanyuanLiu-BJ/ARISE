
paths = "C:/Users/Administrator/Desktop/ARISE/"
path = paths[dir.exists(paths)]
code.path = paste0(path, "codes/")
setwd(code.path)

library(MASS)
library(xlsx)
library(rqlm)
library(WINS)
library(brant)
library(genodds)
library(BI)
library(mice)
library(nortest)
library(quantreg)
library(forestplot)
library(Cairo)
source("data_analysis_utilities.R")

data.path = paste0(path, "data/")
out.path = paste0(path, "results/")
treat.code = 1
control.code = ifelse(treat.code==1, 0, 1)

setwd(out.path)
if( file.exists("results.xlsx") ) file.remove("results.xlsx")


############################################
# Table 1
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Table 1")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
colnames(data) = c("group_id", "age", "gender", 
			"hypertension", "hypercholesterolaemia", "diabetes", 
			"stroke", "heart.disease", "smoke", "systolic", "diatolic",
			"blood", "mRS", "ASPECTS", "ASPECTS.cat", "NHISS", "occlusion",
			"TOAST", "admission", "thrombolysis", "mTICI", "time",
			"drug", "arterial")
dt.treat = data[data$group_id==treat.code,]
dt.control = data[data$group_id==control.code,]

# treatment and control tables
treat.tab = baseline_stat(dt.treat, dig=2)
control.tab = baseline_stat(dt.control, dig=2)

# output
baseline.stat = cbind(treat.tab, control.tab)
setwd(out.path)
write.xlsx(baseline.stat, file="results.xlsx", sheetName="Table1")

list = c("data.ori", "data", "dt.treat", "dt.control")
rm(list=list)
gc()


############################################
# Table 2
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Table 2")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
for(i in 1:ncol(data)) data[,i] = as.numeric(data[,i])
data[data==-9999] = NA
colnames(data) = c("group_id", "age.cat", "ASPECTS", "admission", "infarct",
			"improvement", "deterioration", "NIHSS.24h", "mTICI", "NIHSS.5d",
			"mRS01", "mRS02", "BI", "EQ")

# modeling tables
model.tab = modeling(data, treat.code, dig.R=2, dig.P=3)

# output
setwd(out.path)
write.xlsx(model.tab, file="results.xlsx", sheetName="Table2", append=TRUE)

list = c("data.ori", "data")
rm(list=list)
gc()


############################################
# Table 3
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Table 3")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
for(i in 1:ncol(data)) data[,i] = as.numeric(data[,i])
data[data==-9999] = NA
colnames(data) = c("group_id", "age.cat", "ASPECTS", "admission", "Symptomatic.24h",
			"Cerebral.24h", "atrial", "Pulmonary", "Cerebral.5d", "Symptomatic.5d",
			"Decompressive", "Death", "Adverse.90d", "Serious.90d")

# modeling tables
res.binary = modeling.binary(data, treat.code, dig.R=2, dig.P=3)

# output
setwd(out.path)
write.xlsx(res.binary, file="results.xlsx", sheetName="Table3", append=TRUE)

list = c("data.ori", "data")
rm(list=list)
gc()


############################################
# Table 4
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Table 4-Post Hoc")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
for(i in 1:ncol(data)) data[,i] = as.numeric(data[,i])
data[data==-9999] = NA
colnames(data) = c("group_id", "age.cat", "ASPECTS", "admission", "infarct.days5")

# modeling tables
model.tab = modeling.supp(data, treat.code, dig.R=2, dig.P=3)

# output
setwd(out.path)
write.xlsx(model.tab, file="results.xlsx", sheetName="Table4", append=TRUE)

list = c("data.ori", "data")
rm(list=list)
gc()


############################################
# Figure 1
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Figure 1")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
for(i in 1:ncol(data)) data[,i] = as.numeric(data[,i])
data[data==-9999] = NA
colnames(data) = c("group_id", "age", "ASPECTS", "admission", "infarct",
			"age", "gender", "NHISS", "thrombolysis", "admission")
dt = data[,c(1:5)]
set.seed(147)
dt.mi = mice(dt, m=5, printFlag=FALSE, print=FALSE)
data[is.na(data$infarct),]$infarct = dt.mi$imp$infarct[,1]
X = data[,2:4]
data = data[,-c(2:4)]

# output
setwd(out.path)
subgroup.tab = subgroup(data, X, treat.code, dig=1, dig.R=2, dig.P=2, overall=TRUE)
res = subgroup.tab[1:16,]
dig.P.show = 2
L = 16
file.name="Figure 1.pdf"
CairoPDF(file.name, width=16, height=9)
plot_subgroup_tree(res, x.ticks=seq(-15, 5, by=5), reform=FALSE, lwd=1)
dev.off()

list = c("data.ori", "data")
rm(list=list)
gc()


############################################
# Table S1
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Table S1")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
colnames(data) = c("group_id", "age", "gender", 
			"hypertension", "hypercholesterolaemia", "diabetes", 
			"stroke", "heart.disease", "smoke", "systolic", "diatolic",
			"blood", "mRS", "ASPECTS", "ASPECTS.cat", "NHISS", "occlusion",
			"TOAST", "admission", "thrombolysis", "mTICI", "time",
			"drug", "arterial")
dt.treat = data[data$group_id==treat.code,]
dt.control = data[data$group_id==control.code,]

# treatment and control tables
treat.tab = baseline_stat(dt.treat, dig=2)
control.tab = baseline_stat(dt.control, dig=2)

# output
baseline.stat = cbind(treat.tab, control.tab)
setwd(out.path)
write.xlsx(baseline.stat, file="results.xlsx", sheetName="TableS1", append=TRUE)

list = c("data.ori", "data", "dt.treat", "dt.control")
rm(list=list)
gc()


############################################
# Table S2
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Table S2")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
for(i in 1:ncol(data)) data[,i] = as.numeric(data[,i])
data[data==-9999] = NA
colnames(data) = c("group_id", "age.cat", "ASPECTS", "admission", "infarct",
			"improvement", "deterioration", "NIHSS.24h", "mTICI", "NIHSS.5d",
			"mRS01", "mRS02", "BI", "EQ")

# modeling tables
model.tab = modeling(data, treat.code, dig.R=2, dig.P=3)

# output
setwd(out.path)
write.xlsx(model.tab, file="results.xlsx", sheetName="TableS2", append=TRUE)

list = c("data.ori", "data")
rm(list=list)
gc()


############################################
# Table S3
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Table S3")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
for(i in 1:ncol(data)) data[,i] = as.numeric(data[,i])
data[data==-9999] = NA
colnames(data) = c("group_id", "age.cat", "ASPECTS", "admission", "Symptomatic.24h",
			"Cerebral.24h", "atrial", "Pulmonary", "Cerebral.5d", "Symptomatic.5d",
			"Decompressive", "Death", "Adverse.90d", "Serious.90d")

# modeling tables
res.binary = modeling.binary(data, treat.code, dig.R=2, dig.P=3)

# output
setwd(out.path)
write.xlsx(res.binary, file="results.xlsx", sheetName="TableS3", append=TRUE)

list = c("data.ori", "data")
rm(list=list)
gc()


############################################
# Table S4
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Table S4-Post Hoc")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
for(i in 1:ncol(data)) data[,i] = as.numeric(data[,i])
data[data==-9999] = NA
colnames(data) = c("group_id", "age.cat", "ASPECTS", "admission", "infarct.days5")

# modeling tables
model.tab = modeling.supp(data, treat.code, dig.R=2, dig.P=3)

# output
setwd(out.path)
write.xlsx(model.tab, file="results.xlsx", sheetName="TableS4", append=TRUE)

list = c("data.ori", "data")
rm(list=list)
gc()


############################################
# Figure S1
############################################

# read data
setwd(data.path)
data.ori = read.xlsx("data.xlsx", sheetName="Figure S1")
na.rows = apply(data.ori, 1, function(x)all(is.na(x)))
data.ori = data.ori[!na.rows,]
data = data.ori[,-c(1:2)]
for(i in 1:ncol(data)) data[,i] = as.numeric(data[,i])
data[data==-9999] = NA
colnames(data) = c("group_id", "age", "ASPECTS", "admission", "infarct",
			"age", "gender", "NHISS", "thrombolysis", "admission")
X = data[,2:4]
data = data[,-c(2:4)]

# output
setwd(out.path)
subgroup.tab = subgroup(data, X, treat.code, dig=1, dig.R=2, dig.P=2, overall=TRUE)
res = subgroup.tab[1:16,]
dig.P.show = 2
L = 16
file.name="Figure S1.pdf"
CairoPDF(file.name, width=16, height=9)
plot_subgroup_tree(res, x.ticks=seq(-15, 5, by=5), reform=FALSE, lwd=1)
dev.off()

list = c("data.ori", "data")
rm(list=list)
gc()

