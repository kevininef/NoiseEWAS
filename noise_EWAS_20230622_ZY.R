
###################################################
# PRE- & POSTNATAL EXPOSURE TO ENVIRONMENTAL NOISE# 
#             EWAS ANALYSIS PLAN CODE             #
#          LEANNE KÜPERS & OLENA GRUZIEVA         #
#                    JUNE 2023                    #
#   BASED ON MATERNAL MEDITERRANEAN DIET SCRIPT   #
###################################################

####################################################################################################################################################################
# The following R code will allow you to complete all the EWAS requested in the pre- and postnatal noise EWAS analysis plan.
# The code also produces .csv files summarising the variables included in the EWASs.
# You shouldn't have to rewrite or add to the following code, unless otherwise stated.
# There are just two inputs required for this analysis:
# 1) pheno: a dataframe containing all the "phenotype" data needed for this project. 
#    Each row is a sample (individual) and each column is a different variable. 
###NOTE LEANNE: check the below lines: also child.age as variable? Use Salas cell types? ###
#    Necessary variable names are: "sample.id","prenatal_noise","infancy_noise","recent_noise","occupational_noise","sex","mat.smoking","mat.edu","batch","child.age".
#    You may add selection factors and/or ancestry that were relevant for your cohort
#    Please use this exact order of variable names and do not include other columns in the pheno file.
#    Please use the Salas reference set for cell type correction
#    If these columns are named differently in your dataset, please rename the columns accordingly
#    Details on how to code these variables are provided in the analysis plan.
# 2) meth: a matrix of methylation illumina beta values. Each column is a sample and each row is a probe on the array (450k or EPIC). 
#    Column names must correspond to the sample.id column in pheno.

####################################################################################################################################################################

###################################################
#              PACKAGES AND FUNCTIONS             #
###################################################

# Load required packages (if these are not already installed, you will have to install them as the first step)
library(tableone)
library(matrixStats)
library(limma)
library(data.table)
library(plyr)

# Setup the necessary functions
# Function to remove outliers using the IQR*3 (Tukey) method --> please uncomment later if you haven't ran this yet
IQR.removal <- function(meth){
  rowIQR <- rowIQRs(meth, na.rm = T)
  row2575 <- rowQuantiles(meth, probs = c(0.25, 0.75), na.rm = T)
  maskL <- meth < row2575[,1] - 3 * rowIQR 
  maskU <- meth > row2575[,2] + 3 * rowIQR 
  meth[maskL] <- NA
  meth[maskU] <- NA
  meth
}

# Function to run EWAS
ewas.function <-  function(meth, pheno, variable.of.interest){   
  #meth <- meth[,match(pheno$sample.id,colnames(meth))]
  model.covariates <- colnames(pheno)[-which(colnames(pheno) %in% c(variable.of.interest,"sample.id"))]
  des = model.matrix(reformulate(paste0("pheno$",c(variable.of.interest,model.covariates))))
  fit = lmFit(meth, des, method="robust")
  fit.ebayes = eBayes(fit)
  n = rowSums(!is.na(meth))
  se = (sqrt(fit.ebayes$s2.post) * fit.ebayes$stdev.unscaled[,grep(paste0(variable.of.interest,collapse="|"),colnames(fit.ebayes$stdev.unscaled))])
  res = data.frame(n=n,
                   coef=fit.ebayes$coefficient[,grep(paste0(variable.of.interest,collapse="|"),colnames(fit.ebayes$coefficient))],
                   se=se,
                   p=fit.ebayes$p.value[,grep(paste0(variable.of.interest,collapse="|"),colnames(fit.ebayes$p.value))])
  res
}


######################################################################################################
######################################################################################################
#                                       PRENATAL NOISE MODELS                                        #
######################################################################################################
######################################################################################################

###################################################
#       LOAD AND PREPARE PHENOTYPE DATA FILE      #
###################################################

# CHANGE to set to your working directory where you want to save results from this script
setwd("C:/Users/zheyu/OneDrive - Karolinska Institutet/Copied_from_HomeFolder/Noise_EWAS/Epigene_results")

################
# Set initial parameters
# If you use SVA/Combat instead of batch variables; please note that here the parameters are defined using batch as a variable. Please adjust.
################
study <- "BAMSE" #change to your study identifier
analysis.date <- format(Sys.Date(),"%Y%m%d") # automatically sets to the date at which you perform the analyses
timepoint <- "birth" #Time of DNAm measurement. Can be "birth", "childhood, "adolescence" or "adult"
cell.names <- c("cd8t", "cd4t", "nk", "bcell", "mono", "gran") 
traits.and.covariates <- c("prenatal_noise","sex","mat.smoking","mat.edu","batch") # you may add selection factors and/or ancestry that were relevant for your cohort

covs.1a.prenatal_noise <- c("prenatal_noise","sex","mat.edu","batch") # you may add selection factors and/or ancestry that were relevant for your cohort
covs.1b.prenatal_noise <- c("prenatal_noise","sex","mat.edu","batch", cell.names) # you may add selection factors that were relevant for your cohort
covs.1c.prenatal_noise <- c("prenatal_noise","sex","mat.edu","batch","mat.smoking", cell.names) # you may add selection factors that were relevant for your cohort
covs.1d.prenatal_noise <- c("prenatal_noise","sex","mat.edu","batch", cell.names) # you may add selection factors that were relevant for your cohort

################
# Load phenotype data including cell types
################
# Load phenotype data (CHANGE to the path where your phenotype data is stored)
pheno_epigene <- readRDS("C:/Users/zheyu/OneDrive - Karolinska Institutet/Copied_from_HomeFolder/Noise_EWAS/Epigene_results/pheno_epigene.rds")

################
# Change column names
# Uncomment the following lines if your variable names need to be changed to the variable names stated above
################
#setnames(pheno, c("Sample_ID","GENDER","EDUCM","SMOKE_ALL","Sample_Plate","Bcell","CD4T","CD8T","Gran","Mono","NK","nRBC"), 
#c("sample.id","sex","mat.edu","mat.smoking","batch","bcell","cd4t","cd8t","gran","mono","nk","nrbc"))

################
# Check phenotype data
################
for(i in 1:length(c("sample.id",traits.and.covariates,cell.names))) {
  print(ifelse(c("sample.id",traits.and.covariates,cell.names)[i] %in% colnames(pheno_epigene)==FALSE,
               paste("CAUTION: the variable called",c("sample.id",traits.and.covariates,cell.names)[i],"is missing from pheno_epigene"),
               paste("variable called",c("sample.id",traits.and.covariates,cell.names)[i],"is present in pheno_epigene")))
}

###################################################
# Save plots and descriptives for Mediterranean diet scores
###################################################

# Save histogram for prenatal_noise
jpeg(file=paste0(study,".prenatal_noise.histogram.",timepoint,analysis.date,".jpg"))
hist(pheno_epigene$prenatal_noise)
dev.off()


###################################################
# Keep only the relevant columns in your dataset
# CHANGE: Remove "batch" from "traits.and.covariates" if you used Combat/SVA instead. And uncomment "legrmed_notzero" if you had to construct that variable (or other variables with insufficient cases for tertiles).
###################################################
pheno<-pheno_epigene[,c("sample.id", traits.and.covariates, cell.names)]
dim(pheno)

###################################################
#    LOAD AND PREPARE METHYLATION DATA FILE       #
###################################################

# Load methylation data (meth) - CHANGE to the path where your methylation data is stored
load(".../mystudy_methylationbetafile.RData")

overlap<-c("723", "795", "1083", "1277", "1315", "1430", "1446", "1471", "1613", "1720", "1735", "1738", "1866", "1895", "1918", "1924",
           
           "1927", "1933", "1958", "2035", "2041", "2184", "2245", "2260", "2266", "2274", "2359", "2415", "2419", "2479", "2558", "2724",
           
           "2778", "2831", "2879", "2929", "3012", "3031", "3054", "3085", "3101", "3159", "3216", "3336", "3423", "3470", "3655", "3690",
           
           "3757", "3790", "3824", "3837", "3857", "3947", "3956", "4007", "4116", "4174", "4283", "4331", "4368", "4396", "4428", "4622","4668", "4677", "4699", "4714", "4724", "5021", "5089", "5121", "5237", "5355", "5394", "5458", "5548", "5617", "5804", "5989", "6045", "6049", "6166", "6408", "6547", "6582", "6729", "6954", "7011")

# Rename the methylation data (from "x" to "meth") and make sure it is a matrix
meth <- as.matrix(dasen)


# remark by ZY
# same order by id in the pheno dataset and meth matrix
pheno <- pheno[order(pheno$sample.id),]
meth <- meth[,order(colnames(meth))]

# Include identical individuals in meth and pheno files
common <- intersect(colnames(meth), pheno$sample.id)
pheno2 <- pheno2[pheno2$sample.id %in%  common, ]
meth2 <- meth[,colnames(meth) %in%  common]
identical(colnames(meth2), pheno2$sample.id)

# Doublechecks: Please mind any output that is generated
# Questions: 1. are the number of samples identical between pheno and meth2
#            2. Are the pheno and meth2 files ordered in the same way?
#            3. Is the meth2 file a matrix?
#            4. Is the pheno file a data.frame?
#            5. Is there any missing values in the pheno dataset # added by ZY
if (!dim(pheno2)[1]==dim(meth2)[2]) { # the correct number of samples present? Should be TRUE
  print("WRONG:number of samples is not identical between pheno and meth2: please fix!")
} else { print("OK:the meth2 and pheno2 files contain the same number of individuals, continue") }
###

# as a doublecheck: test if ordering of pheno and meth2 is identical
if (!identical(as.character(pheno2$sample.id),as.character(colnames(meth2)) ) )  { 
  print("WRONG:ordering of files or mismatch in variable type (factor vs, character?); please check and fix")
  } else { print("OK:the meth2 and pheno file contain the same individuals in the correct order, continue") }
###

if(!is.matrix(meth2)) {
  print("WRONG: meth2 is not a matrix ; please convert via: meth2 <- as.matrix(meth2)")
} else { print("OK:meth2 is matrix, therefore OK, continue") }
###

if(!is.data.frame(pheno2)) {
  print("WRONG: pheno is not a data.frame ; please convert via: pheno <- as.data.frame(pheno)")
} else { print("OK: pheno is a data.frame, OK, continue") }
###

if(anyNA(pheno2)){
  print('Wrong:There is missing values in the pheno dataset; please check and fix')
  } else {print('OK: no missing value in the pheno dataset, OK, continue')}


#remove "meth" and rename "meth2" into "meth"
meth<-meth2
rm(meth2)

# create the dataset with no maternal smoking 

pheno3 <- pheno2[pheno2$mat.smoking==0,]


###################################################
#      3IQR (CHANGE IF NOT ALREADY APPLIED)       #
###################################################
## IQR*3 method to remove outliers
## NOTE: remove the following 4 lines if this has already been applied to your data!
#log.iqr <- data.frame(cpgs = row.names(meth),NAs.before.IQR3 = rowSums(is.na(meth)))
#meth <- IQR.removal(meth)
#log.iqr$NAs.after.IQR3 <- rowSums(is.na(meth))
#save(log.iqr, file=paste0(study,".prenatalnoise.logIQR.",timepoint,".Rdata"))

###################################################
#                  ANALYSES                       #
###################################################

################
# Test associations between maternal prenatal noise exposure and cell types
################
cells <- pheno2[,which(colnames(pheno2) %in% cell.names)]
cells.res.prenatal_noise <- t(apply(cells,2,function(x) summary(lm(x ~ pheno2$prenatal_noise))$coef[2,]))
write.csv(cells.res.prenatal_noise,file=paste0(study,".prenatal_noise.cells.res.summary.",timepoint,".csv"))

################
# Run each EWAS
################
ewas.res.1a.prenatal_noise <- ewas.function(meth, pheno2[,colnames(pheno2) %in% covs.1a.prenatal_noise], variable.of.interest = "prenatal_noise")
ewas.res.1b.prenatal_noise <- ewas.function(meth, pheno2[,colnames(pheno2) %in% covs.1b.prenatal_noise], variable.of.interest = "prenatal_noise")
ewas.res.1c.prenatal_noise <- ewas.function(meth, pheno2[,colnames(pheno2) %in% covs.1c.prenatal_noise], variable.of.interest = "prenatal_noise")
ewas.res.1d.prenatal_noise <- ewas.function(meth[,colnames(meth)%in%pheno3$sample.id], pheno3[,colnames(pheno3) %in% covs.1d.prenatal_noise], variable.of.interest = "prenatal_noise")

###################################################
#             TABLE ONE: DESCRIPTIVES             #
###################################################

prenatal_noise.tableone <- as.data.frame(print(CreateTableOne(data=pheno[,-1],factorVars=c("sex","mat.edu","mat.smoking","batch")),stringsAsFactors=FALSE))

###################################################
#              QQ PLOTS AND LAMBDAS               #
###################################################


# QQ plot model 1a prenatal_noise
observed <- sort(ewas.res.1a.prenatal_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1a.prenatal_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# QQ plot 1b prenatal_noise
observed <- sort(ewas.res.1b.prenatal_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1b.prenatal_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# QQ plot 1c prenatal_noise
observed <- sort(ewas.res.1c.prenatal_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1c.prenatal_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# QQ plot 1d prenatal_noise
observed <- sort(ewas.res.1d.prenatal_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1d.prenatal_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()


#########
# Calculate the lambdas
#########
lambda.1a.prenatal_noise = median(qchisq(ewas.res.1a.prenatal_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1b.prenatal_noise = median(qchisq(ewas.res.1b.prenatal_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1c.prenatal_noise = median(qchisq(ewas.res.1c.prenatal_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1d.prenatal_noise = median(qchisq(ewas.res.1d.prenatal_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1) 
             	 

###################################################
#             SAVE RESULTS FILES                  #
###################################################

# Save table one
write.csv(prenatal_noise.tableone,file=paste0(study,".prenatal_noise.summary.",timepoint,analysis.date,".csv"))

# Save EWAS lambdas as an Rdata file
save(list=intersect(ls(),
                    c("lambda.1a.prenatal_noise",
                      "lambda.1b.prenatal_noise",
					           "lambda.1c.prenatal_noise",
                      "lambda.1d.prenatal_noise"
                      )),
     file=paste0(study,".meddiet.lambdas.",timepoint,analysis.date,".Rdata"))

# Save EWAS results as R file
 save(list=intersect(ls(),
                    c("ewas.res.1a.prenatal_noise",
                      "ewas.res.1b.prenatal_noise",
					  "ewas.res.1c.prenatal_noise",
                      "ewas.res.1d.prenatal_noise"
                      )),
     file=paste0(study,".prenatal_noise.ewasresults.",timepoint,analysis.date,".Rdata"))
# save ewas results as text file
ewas.res.1a.prenatal_noise$probeID <- rownames(ewas.res.1a.prenatal_noise)
ewas.res.1b.prenatal_noise$probeID <- rownames(ewas.res.1b.prenatal_noise)
ewas.res.1c.prenatal_noise$probeID <- rownames(ewas.res.1c.prenatal_noise)
ewas.res.1d.prenatal_noise$probeID <- rownames(ewas.res.1d.prenatal_noise)

colnames(ewas.res.1a.prenatal_noise) <- c('n','BETA','SE','p','probeID')
colnames(ewas.res.1b.prenatal_noise) <- c('n','BETA','SE','p','probeID')
colnames(ewas.res.1c.prenatal_noise) <- c('n','BETA','SE','p','probeID')
colnames(ewas.res.1d.prenatal_noise) <- c('n','BETA','SE','p','probeID')

write.table(ewas.res.1a.prenatal_noise,file=paste0(study,".prenatal_noise.ewasresults1a.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1b.prenatal_noise,file=paste0(study,".prenatal_noise.ewasresults1b.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1c.prenatal_noise,file=paste0(study,".prenatal_noise.ewasresults1c.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1d.prenatal_noise,file=paste0(study,".prenatal_noise.ewasresults1d.",timepoint,analysis.date,".txt"))


######################################################################################################
######################################################################################################
#                                       INFANCY NOISE MODELS                                         #
######################################################################################################
######################################################################################################

###NOTE LEANNE: when is DNAm measured for the infancy noise models? If DNAm at birth, then the models should be flipped and DNAm will then be the exposure instead of outcome ###


###################################################
#       LOAD AND PREPARE PHENOTYPE DATA FILE      #
###################################################

# CHANGE to set to your working directory where you want to save results from this script
setwd(".../.../")

################
# Set initial parameters
# If you use SVA/Combat instead of batch variables; please note that here the parameters are defined using batch as a variable. Please adjust.
################
study <- "BAMSE" #change to your study identifier
analysis.date <- format(Sys.Date(),"%Y%m%d") # automatically sets to the date at which you perform the analyses
timepoint <- "childhood" #Time of DNAm measurement. Can be "birth", "childhood, "adolescence" or "adult"
cell.names <- c("cd8t", "cd4t", "nk", "bcell", "mono", "gran")
traits.and.covariates <- c("infancy_noise","sex","mat.smoking","mat.edu","batch","child.age",'pm25total_year0','soottotal_year0') # you may add selection factors and/or ancestry that were relevant for your cohort

covs.1a.infancy_noise <- c("infancy_noise","sex","mat.edu","child.age","batch") # you may add selection factors and/or ancestry that were relevant for your cohort
covs.1b.infancy_noise <- c("infancy_noise","sex","mat.edu","child.age","batch", cell.names) # you may add selection factors that were relevant for your cohort
covs.1c.infancy_noise <- c("infancy_noise","sex","mat.edu","child.age","batch","mat.smoking", cell.names) # you may add selection factors that were relevant for your cohort
covs.1d.infancy_noise <- c("infancy_noise","sex","mat.edu","child.age","batch", cell.names) # you may add selection factors that were relevant for your cohort
covs.1e.infancy_noise <- c("infancy_noise","sex","mat.edu",'pm25total_year0',"child.age","batch", cell.names)
covs.1f.infnacy_noise <- c("infancy_noise","sex","mat.edu",'soottotal_year0',"child.age","batch", cell.names)

################
# Load phenotype data including cell types
################
# Load phenotype data (CHANGE to the path where your phenotype data is stored)
#pheno<-as.data.frame(read.csv(".../mystudy_phenotypefile.csv", header=T, sep=","))

################
# Change column names
# Uncomment the following lines if your variable names need to be changed to the variable names stated above
################
#setnames(pheno, c("Sample_ID","GENDER","EDUCM","childageatDNAm","SMOKE_ALL","Sample_Plate","Bcell","CD4T","CD8T","Gran","Mono","NK","nRBC"), 
#c("sample.id","sex","mat.edu","child.age","mat.smoking","batch","bcell","cd4t","cd8t","gran","mono","nk","nrbc"))
colnames(pheno)

################
# Check phenotype data
################
for(i in 1:length(c("sample.id",traits.and.covariates,cell.names))) {
  print(ifelse(c("sample.id",traits.and.covariates,cell.names)[i] %in% colnames(pheno_epigene)==FALSE,
               paste("CAUTION: the variable called",c("sample.id",traits.and.covariates,cell.names)[i],"is missing from pheno"),
               paste("variable called",c("sample.id",traits.and.covariates,cell.names)[i],"is present in pheno")))
}

###################################################
# Save plots and descriptives for Mediterranean diet scores
###################################################

# Save histogram for infancy_noise
jpeg(file=paste0(study,".infancy_noise.histogram.",timepoint,analysis.date,".jpg"))
hist(pheno_epigene$infancy_noise)
dev.off()


###################################################
# Keep only the relevant columns in your dataset
# CHANGE: Remove "batch" from "traits.and.covariates" if you used Combat/SVA instead. And uncomment "legrmed_notzero" if you had to construct that variable (or other variables with insufficient cases for tertiles).
###################################################

overlap<-c("723", "795", "1083", "1277", "1315", "1430", "1446", "1471", "1613", "1720", "1735", "1738", "1866", "1895", "1918", "1924",
           
           "1927", "1933", "1958", "2035", "2041", "2184", "2245", "2260", "2266", "2274", "2359", "2415", "2419", "2479", "2558", "2724",
           
           "2778", "2831", "2879", "2929", "3012", "3031", "3054", "3085", "3101", "3159", "3216", "3336", "3423", "3470", "3655", "3690",
           
           "3757", "3790", "3824", "3837", "3857", "3947", "3956", "4007", "4116", "4174", "4283", "4331", "4368", "4396", "4428", "4622","4668", "4677", "4699", "4714", "4724", "5021", "5089", "5121", "5237", "5355", "5394", "5458", "5548", "5617", "5804", "5989", "6045", "6049", "6166", "6408", "6547", "6582", "6729", "6954", "7011")


# remove the overlapped samples 

pheno_epigene <- pheno_epigene[!pheno_epigene$sample.id%in%overlap,]

pheno<-pheno_epigene[,c("sample.id", traits.and.covariates, cell.names)]
dim(pheno)

###################################################
#    LOAD AND PREPARE METHYLATION DATA FILE       #
###################################################

# Load methylation data (meth) - CHANGE to the path where your methylation data is stored
load(".../mystudy_methylationbetafile.RData")

# Rename the methylation data (from "x" to "meth") and make sure it is a matrix
meth <- as.matrix(x)

# remark by ZY
# same order by id in the pheno dataset and meth matrix
pheno <- pheno[order(pheno$sample.id),]
meth <- meth[,order(colnames(meth))]

# Include identical individuals in meth and pheno files
common <- intersect(colnames(meth), as.character(pheno$sample.id))
pheno <- pheno[pheno$sample.id %in%  common, ]
meth <- meth[,colnames(meth) %in%  common]
identical(colnames(meth), as.character(pheno$sample.id))

# Doublechecks: Please mind any output that is generated
# Questions: 1. are the number of samples identical between pheno and meth2
#            2. Are the pheno and meth2 files ordered in the same way?
#            3. Is the meth2 file a matrix?
#            4. Is the pheno file a data.frame?
if (!dim(pheno)[1]==dim(meth)[2]) { # the correct number of samples present? Should be TRUE
  print("WRONG:number of samples is not identical between pheno and meth: please fix!")
} else { print("OK:the meth2 and pheno files contain the same number of individuals, continue") }
###

# as a doublecheck: test if ordering of pheno and meth2 is identical
if (!identical(as.character(pheno$sample.id),as.character(colnames(meth)) ) )  { 
  print("WRONG:ordering of files or mismatch in variable type (factor vs, character?); please check and fix")
  } else { print("OK:the meth and pheno file contain the same individuals in the correct order, continue") }
###

if(!is.matrix(meth)) {
  print("WRONG: meth is not a matrix ; please convert via: meth2 <- as.matrix(meth2)")
} else { print("OK:meth is matrix, therefore OK, continue") }
###

if(!is.data.frame(pheno)) {
  print("WRONG: pheno is not a data.frame ; please convert via: pheno <- as.data.frame(pheno)")
} else { print("OK: pheno is a data.frame, OK, continue") }
###

if(anyNA(pheno)){
  print('Wrong:There is missing values in the pheno dataset; please check and fix')
} else {print('OK: no missing value in the pheno dataset, OK, continue')}



#remove "meth" and rename "meth2" into "meth"
meth<-meth2
rm(meth2)

pheno3 <- pheno[pheno$mat.smoking==0,]

###################################################
#      3IQR (CHANGE IF NOT ALREADY APPLIED)       #
###################################################
## IQR*3 method to remove outliers
## NOTE: remove the following 4 lines if this has already been applied to your data!
#log.iqr <- data.frame(cpgs = row.names(meth),NAs.before.IQR3 = rowSums(is.na(meth)))
#meth <- IQR.removal(meth)
#log.iqr$NAs.after.IQR3 <- rowSums(is.na(meth))
#save(log.iqr, file=paste0(study,".infancynoise.logIQR.",timepoint,".Rdata"))

###################################################
#                  ANALYSES                       #
###################################################

################
# Test associations between maternal infancy noise exposure and cell types
################
cells <- pheno[,which(colnames(pheno) %in% cell.names)]
cells.res.infancy_noise <- t(apply(cells,2,function(x) summary(lm(x ~ pheno$infancy_noise))$coef[2,]))
write.csv(cells.res.infancy_noise,file=paste0(study,".infancy_noise.cells.res.summary.",timepoint,".csv"))

################
# Run each EWAS
################
ewas.res.1a.infancy_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1a.infancy_noise], variable.of.interest = "infancy_noise")
ewas.res.1b.infancy_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1b.infancy_noise], variable.of.interest = "infancy_noise")
ewas.res.1c.infancy_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1c.infancy_noise], variable.of.interest = "infancy_noise")
ewas.res.1d.infancy_noise <- ewas.function(meth[,colnames(meth)%in%pheno3$sample.id], pheno3[,colnames(pheno3) %in% covs.1d.infancy_noise], variable.of.interest = "infancy_noise")

ewas.res.1e.infancy_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1e.infancy_noise], variable.of.interest = "infancy_noise")
ewas.res.1f.infancy_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1f.infnacy_noise], variable.of.interest = "infancy_noise")

###################################################
#             TABLE ONE: DESCRIPTIVES             #
###################################################

infancy_noise.tableone <- as.data.frame(print(CreateTableOne(data=pheno[,-1],factorVars=c("sex","mat.edu","mat.smoking","batch")),stringsAsFactors=FALSE))

###################################################
#              QQ PLOTS AND LAMBDAS               #
###################################################


# QQ plot model 1a infancy_noise
observed <- sort(ewas.res.1a.infancy_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1a.infancy_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# QQ plot 1b infancy_noise
observed <- sort(ewas.res.1b.infancy_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1b.infancy_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# QQ plot 1c infancy_noise
observed <- sort(ewas.res.1c.infancy_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1c.infancy_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# QQ plot 1d infancy_noise
observed <- sort(ewas.res.1d.infancy_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1d.infancy_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()


#########
# Calculate the lambdas
#########
lambda.1a.infancy_noise = median(qchisq(ewas.res.1a.infancy_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1b.infancy_noise = median(qchisq(ewas.res.1b.infancy_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1c.infancy_noise = median(qchisq(ewas.res.1c.infancy_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1d.infancy_noise = median(qchisq(ewas.res.1d.infancy_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1) 
             	 

###################################################
#             SAVE RESULTS FILES                  #
###################################################

# Save table one
write.csv(infancy_noise.tableone,file=paste0(study,".infancy_noise.summary.",timepoint,analysis.date,".csv"))

# Save EWAS lambdas as an Rdata file
save(list=intersect(ls(),
                    c("lambda.1a.infancy_noise",
                      "lambda.1b.infancy_noise",
					  "lambda.1c.infancy_noise",
                      "lambda.1d.infancy_noise"
                      )),
     file=paste0(study,".infancy_noise.lambdas.",timepoint,analysis.date,".Rdata"))

# Save EWAS results as an Rdata file
save(list=intersect(ls(),
                    c("ewas.res.1a.infancy_noise",
                      "ewas.res.1b.infancy_noise",
					  "ewas.res.1c.infancy_noise",
                      "ewas.res.1d.infancy_noise"
                      )),
     file=paste0(study,".infancy_noise.ewasresults.",timepoint,analysis.date,".Rdata"))

# save ewas results as text file
ewas.res.1a.infancy_noise$probeID <- rownames(ewas.res.1a.infancy_noise)
ewas.res.1b.infancy_noise$probeID <- rownames(ewas.res.1b.infancy_noise)
ewas.res.1c.infancy_noise$probeID <- rownames(ewas.res.1c.infancy_noise)
ewas.res.1d.infancy_noise$probeID <- rownames(ewas.res.1d.infancy_noise)

colnames(ewas.res.1a.infancy_noise) <- c('n','BETA','SE','p','probeID')
colnames(ewas.res.1b.infancy_noise) <- c('n','BETA','SE','p','probeID')
colnames(ewas.res.1c.infancy_noise) <- c('n','BETA','SE','p','probeID')
colnames(ewas.res.1d.infancy_noise) <- c('n','BETA','SE','p','probeID')

write.table(ewas.res.1a.infancy_noise,file=paste0(study,".infancy_noise.ewasresults1a.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1b.infancy_noise,file=paste0(study,".infancy_noise.ewasresults1b.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1c.infancy_noise,file=paste0(study,".infancy_noise.ewasresults1c.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1d.infancy_noise,file=paste0(study,".infancy_noise.ewasresults1d.",timepoint,analysis.date,".txt"))

	 

######################################################################################################
######################################################################################################
#                                        RECENT NOISE MODELS                                         #
######################################################################################################
######################################################################################################


###################################################
#       LOAD AND PREPARE PHENOTYPE DATA FILE      #
###################################################

# CHANGE to set to your working directory where you want to save results from this script
setwd(".../.../")

################
# Set initial parameters
# If you use SVA/Combat instead of batch variables; please note that here the parameters are defined using batch as a variable. Please adjust.
################
study <- "BAMSE" #change to your study identifier
analysis.date <- format(Sys.Date(),"%Y%m%d") # automatically sets to the date at which you perform the analyses
timepoint <- "childhood" #Time of DNAm measurement. Can be "birth", "childhood, "adolescence" or "adult"
cell.names <- c("cd8t", "cd4t", "nk", "bcell", "mono", "gran")
traits.and.covariates <- c("recent_noise","sex","mat.smoking","mat.edu","batch",'current_pm25_total_8','current_soot_total_8') # you may add selection factors and/or ancestry that were relevant for your cohort


covs.1a.recent_noise <- c("recent_noise","sex","mat.edu","child.age","batch") # you may add selection factors and/or ancestry that were relevant for your cohort
covs.1b.recent_noise <- c("recent_noise","sex","mat.edu","child.age","batch", cell.names) # you may add selection factors that were relevant for your cohort
covs.1c.recent_noise <- c("recent_noise","sex","mat.edu","child.age","batch","mat.smoking", cell.names) # you may add selection factors that were relevant for your cohort
covs.1d.recent_noise <- c("recent_noise","sex","mat.edu","child.age","batch", cell.names) # you may add selection factors that were relevant for your cohort

covs.1e.recent_noise <- c("recent_noise","sex","mat.edu","child.age","batch",'current_pm25_total_8', cell.names)
covs.1f.recent_noise <- c("recent_noise","sex","mat.edu","child.age","batch",'current_soot_total_8', cell.names)

################
# Load phenotype data including cell types
################
# Load phenotype data (CHANGE to the path where your phenotype data is stored)
pheno<-as.data.frame(read.csv(".../mystudy_phenotypefile.csv", header=T, sep=","))

################
# Change column names
# Uncomment the following lines if your variable names need to be changed to the variable names stated above
################
#setnames(pheno, c("Sample_ID","GENDER","EDUCM","childageatDNAm","SMOKE_ALL","Sample_Plate","Bcell","CD4T","CD8T","Gran","Mono","NK"), 
#c("sample.id","sex","mat.edu","child.age","mat.smoking","batch","bcell","cd4t","cd8t","gran","mono","nk"))
colnames(pheno)

################
# Check phenotype data
################
for(i in 1:length(c("sample.id",traits.and.covariates,cell.names))) {
  print(ifelse(c("sample.id",traits.and.covariates,cell.names)[i] %in% colnames(pheno_epigene)==FALSE,
               paste("CAUTION: the variable called",c("sample.id",traits.and.covariates,cell.names)[i],"is missing from pheno"),
               paste("variable called",c("sample.id",traits.and.covariates,cell.names)[i],"is present in pheno")))
}

###################################################
# Save plots and descriptives for Mediterranean diet scores
###################################################

# Save histogram for recent_noise
jpeg(file=paste0(study,".recent_noise.histogram.",timepoint,analysis.date,".jpg"))
hist(pheno_epigene$recent_noise)
dev.off()


###################################################
# Keep only the relevant columns in your dataset
# CHANGE: Remove "batch" from "traits.and.covariates" if you used Combat/SVA instead. And uncomment "legrmed_notzero" if you had to construct that variable (or other variables with insufficient cases for tertiles).
###################################################
pheno<-pheno_epigene[,c("sample.id", traits.and.covariates, cell.names)]
dim(pheno)

pheno2 <- pheno[!is.na(pheno$recent_noise),]
anyNA(pheno2)
###################################################
#    LOAD AND PREPARE METHYLATION DATA FILE       #
###################################################

# Load methylation data (meth) - CHANGE to the path where your methylation data is stored
load(".../mystudy_methylationbetafile.RData")

# Rename the methylation data (from "x" to "meth") and make sure it is a matrix
meth <- as.matrix(x)

# remark by ZY
# same order by id in the pheno dataset and meth matrix
pheno$sample.id <- as.character(pheno$sample.id)
pheno <- pheno[order(pheno$sample.id),]
meth <- meth[,order(colnames(meth))]


# Include identical individuals in meth and pheno files
common <- intersect(colnames(meth), pheno2$sample.id)
pheno2 <- pheno2[pheno2$sample.id %in%  common, ]
meth2 <- meth[,colnames(meth) %in%  common]
identical(colnames(meth2), pheno2$sample.id)

# Doublechecks: Please mind any output that is generated
# Questions: 1. are the number of samples identical between pheno and meth2
#            2. Are the pheno and meth2 files ordered in the same way?
#            3. Is the meth2 file a matrix?
#            4. Is the pheno file a data.frame?
if (!dim(pheno)[1]==dim(meth)[2]) { # the correct number of samples present? Should be TRUE
  print("WRONG:number of samples is not identical between pheno and meth2: please fix!")
} else { print("OK:the meth2 and pheno files contain the same number of individuals, continue") }
###

# as a doublecheck: test if ordering of pheno and meth2 is identical
if (!identical(as.character(pheno$sample.id),as.character(colnames(meth)) ) )  { 
  print("WRONG:ordering of files or mismatch in variable type (factor vs, character?); please check and fix")
  } else { print("OK:the meth2 and pheno file contain the same individuals in the correct order, continue") }
###

if(!is.matrix(meth)) {
  print("WRONG: meth2 is not a matrix ; please convert via: meth2 <- as.matrix(meth2)")
} else { print("OK:meth2 is matrix, therefore OK, continue") }
###

if(!is.data.frame(pheno)) {
  print("WRONG: pheno is not a data.frame ; please convert via: pheno <- as.data.frame(pheno)")
} else { print("OK: pheno is a data.frame, OK, continue") }
###

if(anyNA(pheno)){
  print('Wrong:There is missing values in the pheno dataset; please check and fix')
} else {print('OK: no missing value in the pheno dataset, OK, continue')}


#remove "meth" and rename "meth2" into "meth"
meth<-meth2
rm(meth2)

# generate dataset without maternal smoking 
pheno3 <- pheno[pheno$mat.smoking==0,]

###################################################
#      3IQR (CHANGE IF NOT ALREADY APPLIED)       #
###################################################
## IQR*3 method to remove outliers
## NOTE: remove the following 4 lines if this has already been applied to your data!
#log.iqr <- data.frame(cpgs = row.names(meth),NAs.before.IQR3 = rowSums(is.na(meth)))
#meth <- IQR.removal(meth)
#log.iqr$NAs.after.IQR3 <- rowSums(is.na(meth))
#save(log.iqr, file=paste0(study,".recentnoise.logIQR.",timepoint,".Rdata"))

###################################################
#                  ANALYSES                       #
###################################################

################
# Test associations between maternal recent noise exposure and cell types
################
cells <- pheno[,which(colnames(pheno) %in% cell.names)]
cells.res.recent_noise <- t(apply(cells,2,function(x) summary(lm(x ~ pheno$recent_noise))$coef[2,]))
write.csv(cells.res.recent_noise,file=paste0(study,".recent_noise.cells.res.summary.",timepoint,".csv"))

################
# Run each EWAS
################
ewas.res.1a.recent_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1a.recent_noise], variable.of.interest = "recent_noise")
ewas.res.1b.recent_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1b.recent_noise], variable.of.interest = "recent_noise")
ewas.res.1c.recent_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1c.recent_noise], variable.of.interest = "recent_noise")
ewas.res.1d.recent_noise <- ewas.function(meth[,colnames(meth)%in%pheno3$sample.id], pheno3[,colnames(pheno3) %in% covs.1d.recent_noise], variable.of.interest = "recent_noise")

ewas.res.1e.recent_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1e.recent_noise], variable.of.interest = "recent_noise")
ewas.res.1f.recent_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1f.recent_noise], variable.of.interest = "recent_noise")


###################################################
#             TABLE ONE: DESCRIPTIVES             #
###################################################

recent_noise.tableone <- as.data.frame(print(CreateTableOne(data=pheno[,-1],factorVars=c("sex","mat.edu","mat.smoking","batch")),stringsAsFactors=FALSE))

###################################################
#              QQ PLOTS AND LAMBDAS               #
###################################################


# QQ plot model 1a recent_noise
observed <- sort(ewas.res.1a.recent_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1a.recent_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# QQ plot 1b recent_noise
observed <- sort(ewas.res.1b.recent_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1b.recent_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# QQ plot 1c recent_noise
observed <- sort(ewas.res.1c.recent_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1c.recent_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# QQ plot 1d recent_noise
observed <- sort(ewas.res.1d.recent_noise$p)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1d.recent_noise.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()


#########
# Calculate the lambdas
#########
lambda.1a.recent_noise = median(qchisq(ewas.res.1a.recent_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1b.recent_noise = median(qchisq(ewas.res.1b.recent_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1c.recent_noise = median(qchisq(ewas.res.1c.recent_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1d.recent_noise = median(qchisq(ewas.res.1d.recent_noise$p, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1) 
             	 

###################################################
#             SAVE RESULTS FILES                  #
###################################################

# Save table one
write.csv(recent_noise.tableone,file=paste0(study,".recent_noise.summary.",timepoint,analysis.date,".csv"))

# Save EWAS lambdas as an Rdata file
save(list=intersect(ls(),
                    c("lambda.1a.recent_noise",
                      "lambda.1b.recent_noise",
					            "lambda.1c.recent_noise",
                      "lambda.1d.recent_noise"
                      )),
     file=paste0(study,".recent_noise.lambdas.",timepoint,analysis.date,".Rdata"))

# Save EWAS results as an Rdata file
save(list=intersect(ls(),
                    c("ewas.res.1a.recent_noise",
                      "ewas.res.1b.recent_noise",
					  "ewas.res.1c.recent_noise",
                      "ewas.res.1d.recent_noise"
                      )),
     file=paste0(study,".recent_noise.ewasresults.",timepoint,analysis.date,".Rdata"))

# Save EWAS results as txt file 

ewas.res.1a.recent_noise$probeID <- rownames(ewas.res.1a.recent_noise)
ewas.res.1b.recent_noise$probeID <- rownames(ewas.res.1b.recent_noise)
ewas.res.1c.recent_noise$probeID <- rownames(ewas.res.1c.recent_noise)
ewas.res.1d.recent_noise$probeID <- rownames(ewas.res.1d.recent_noise)

colnames(ewas.res.1a.recent_noise) <-  c('n','BETA','SE','p','probeID')
colnames(ewas.res.1b.recent_noise) <-  c('n','BETA','SE','p','probeID')	 
colnames(ewas.res.1c.recent_noise) <-  c('n','BETA','SE','p','probeID')
colnames(ewas.res.1d.recent_noise) <-  c('n','BETA','SE','p','probeID')

write.table(ewas.res.1a.recent_noise,file=paste0(study,".recent_noise.ewasresults1a.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1b.recent_noise,file=paste0(study,".recent_noise.ewasresults1b.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1c.recent_noise,file=paste0(study,".recent_noise.ewasresults1c.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1d.recent_noise,file=paste0(study,".recent_noise.ewasresults1d.",timepoint,analysis.date,".txt"))


######################################################################################################
######################################################################################################
#                                  OCCUPATIONAL NOISE MODELS                                         #
######################################################################################################
######################################################################################################


###################################################
#       LOAD AND PREPARE PHENOTYPE DATA FILE      #
###################################################

# CHANGE to set to your working directory where you want to save results from this script
setwd(".../.../")

################
# Set initial parameters
# If you use SVA/Combat instead of batch variables; please note that here the parameters are defined using batch as a variable. Please adjust.
################
study <- "BAMSE" #change to your study identifier
analysis.date <- format(Sys.Date(),"%Y%m%d") # automatically sets to the date at which you perform the analyses
timepoint <- "childhood" #Time of DNAm measurement. Can be "birth", "childhood, "adolescence" or "adult"
cell.names <- c("cd8t", "cd4t", "nk", "bcell", "mono", "gran")
traits.and.covariates <- c("occupational_noise","sex","mat.smoking","mat.edu","batch") # you may add selection factors and/or ancestry that were relevant for your cohort

covs.1a.occupational_noise <- c("occupational_noise","sex","mat.edu","batch") # you may add selection factors and/or ancestry that were relevant for your cohort
covs.1b.occupational_noise <- c("occupational_noise","sex","mat.edu","batch", cell.names) # you may add selection factors that were relevant for your cohort
covs.1c.occupational_noise <- c("occupational_noise","sex","mat.edu","batch","mat.smoking", cell.names) # you may add selection factors that were relevant for your cohort
covs.1d.occupational_noise <- c("occupational_noise","sex","mat.edu","batch", cell.names) # you may add selection factors that were relevant for your cohort

# load the occupation noise data
BAMSE_noise <- read_dta("P:/EnvEpi-Projekt/Expanse/BAMSE/BAMSE noise.dta")
# please note occupational noise is a categorical variable,it should be factor or character using 0 as the reference group
################
# Load phenotype data including cell types
################
# Load phenotype data (CHANGE to the path where your phenotype data is stored)

pheno_epigene <- merge(pheno_epigene,
                       BAMSE_noise[,c('idnr','jem_0_3')],
                       by.x='sample.id', by='idnr',all.x = T)


################
# Change column names
# Uncomment the following lines if your variable names need to be changed to the variable names stated above
################
#setnames(pheno, c("Sample_ID","GENDER","EDUCM","SMOKE_ALL","Sample_Plate","Bcell","CD4T","CD8T","Gran","Mono","NK","nRBC"), 
#c("sample.id","sex","mat.edu","mat.smoking","batch","bcell","cd4t","cd8t","gran","mono","nk","nrbc"))
pheno <- pheno_epigene
pheno$occupational_noise <- pheno$jem_0_3
################
# Check phenotype data
################
for(i in 1:length(c("sample.id",traits.and.covariates,cell.names))) {
  print(ifelse(c("sample.id",traits.and.covariates,cell.names)[i] %in% colnames(pheno)==FALSE,
               paste("CAUTION: the variable called",c("sample.id",traits.and.covariates,cell.names)[i],"is missing from pheno"),
               paste("variable called",c("sample.id",traits.and.covariates,cell.names)[i],"is present in pheno")))
}

###################################################
# Save plots and descriptives for Mediterranean diet scores
###################################################

# Save histogram for occupational_noise
jpeg(file=paste0(study,".occupational_noise.histogram.",timepoint,analysis.date,".jpg"))
hist(pheno$occupational_noise)
dev.off()


###################################################
# Keep only the relevant columns in your dataset
# CHANGE: Remove "batch" from "traits.and.covariates" if you used Combat/SVA instead. And uncomment "legrmed_notzero" if you had to construct that variable (or other variables with insufficient cases for tertiles).
###################################################
pheno<-pheno[,c("sample.id", traits.and.covariates, cell.names)]
dim(pheno)

pheno <- pheno[!is.na(pheno$occupational_noise),]

###################################################
#    LOAD AND PREPARE METHYLATION DATA FILE       #
###################################################

# Load methylation data (meth) - CHANGE to the path where your methylation data is stored
load(".../mystudy_methylationbetafile.RData")

load("P:/Pediatrik_Melén/PACE breastfeeding/BAMSE.EpiGene/NEW_dasen.Rdata")


# Rename the methylation data (from "x" to "meth") and make sure it is a matrix
meth <- as.matrix(x)

# remark by ZY
# same order by id in the pheno dataset and meth matrix
pheno <- pheno[order(pheno$sample.id),]
meth2 <- meth2[,order(colnames(meth2))]


# Include identical individuals in meth and pheno files
common <- intersect(colnames(meth), pheno$sample.id)
pheno <- pheno[pheno$sample.id %in%  common, ]
meth2 <- meth[,colnames(meth) %in%  common]
identical(colnames(meth2), as.character(pheno$sample.id))

# Doublechecks: Please mind any output that is generated
# Questions: 1. are the number of samples identical between pheno and meth2
#            2. Are the pheno and meth2 files ordered in the same way?
#            3. Is the meth2 file a matrix?
#            4. Is the pheno file a data.frame?
if (!dim(pheno)[1]==dim(meth2)[2]) { # the correct number of samples present? Should be TRUE
  print("WRONG:number of samples is not identical between pheno and meth2: please fix!")
} else { print("OK:the meth2 and pheno files contain the same number of individuals, continue") }
###

# as a doublecheck: test if ordering of pheno and meth2 is identical
if (!identical(as.character(pheno$sample.id),as.character(colnames(meth2)) ) )  { 
  print("WRONG:ordering of files or mismatch in variable type (factor vs, character?); please check and fix")
  } else { print("OK:the meth2 and pheno file contain the same individuals in the correct order, continue") }
###

if(!is.matrix(meth2)) {
  print("WRONG: meth2 is not a matrix ; please convert via: meth2 <- as.matrix(meth2)")
} else { print("OK:meth2 is matrix, therefore OK, continue") }
###

if(!is.data.frame(pheno)) {
  print("WRONG: pheno is not a data.frame ; please convert via: pheno <- as.data.frame(pheno)")
} else { print("OK: pheno is a data.frame, OK, continue") }
###

if(anyNA(pheno)){
  print('Wrong:There is missing values in the pheno dataset; please check and fix')
} else {print('OK: no missing value in the pheno dataset, OK, continue')}



#remove "meth" and rename "meth2" into "meth"
meth<-meth2
rm(meth2)

pheno2 <- pheno[pheno$mat.smoking==0,]


###################################################
#      3IQR (CHANGE IF NOT ALREADY APPLIED)       #
###################################################
## IQR*3 method to remove outliers
## NOTE: remove the following 4 lines if this has already been applied to your data!
#log.iqr <- data.frame(cpgs = row.names(meth),NAs.before.IQR3 = rowSums(is.na(meth)))
#meth <- IQR.removal(meth)
#log.iqr$NAs.after.IQR3 <- rowSums(is.na(meth))
#save(log.iqr, file=paste0(study,".occupationalnoise.logIQR.",timepoint,".Rdata"))

###################################################
#                  ANALYSES                       #
###################################################

################
# Test associations between maternal occupational noise exposure and cell types
################
cells <- pheno[,which(colnames(pheno) %in% cell.names)]
cells.res.occupational_noise <- t(apply(cells,2,function(x) summary(lm(x ~ pheno$occupational_noise))$coef[2,]))
write.csv(cells.res.occupational_noise,file=paste0(study,".occupational_noise.cells.res.summary.",timepoint,".csv"))

################
# Run each EWAS
################
ewas.res.1a.occupational_noise <- ewas.function(meth2, pheno[,colnames(pheno) %in% covs.1a.occupational_noise], variable.of.interest = "occupational_noise")
ewas.res.1b.occupational_noise <- ewas.function(meth2, pheno[,colnames(pheno) %in% covs.1b.occupational_noise], variable.of.interest = "occupational_noise")
ewas.res.1c.occupational_noise <- ewas.function(meth2, pheno[,colnames(pheno) %in% covs.1c.occupational_noise], variable.of.interest = "occupational_noise")
ewas.res.1d.occupational_noise <- ewas.function(meth2[,colnames(meth2)%in%pheno2$sample.id], pheno2[,colnames(pheno2) %in% covs.1d.occupational_noise], variable.of.interest = "occupational_noise")

###################################################
#             TABLE ONE: DESCRIPTIVES             #
###################################################

occupational_noise.tableone <- as.data.frame(print(CreateTableOne(data=pheno[,-1],factorVars=c("sex","mat.edu","mat.smoking","batch")),stringsAsFactors=FALSE))

###################################################
#              QQ PLOTS AND LAMBDAS               #
###################################################


# QQ plot model 1a occupational_noise
# category 1
observed <- sort(ewas.res.1a.occupational_noise$p.pheno.occupational_noise1)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1a.occupational_noise_cat1.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# category 2
observed <- sort(ewas.res.1a.occupational_noise$p.pheno.occupational_noise2)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1a.occupational_noise_cat2.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()



# QQ plot 1b occupational_noise
# category 1
observed <- sort(ewas.res.1b.occupational_noise$p.pheno.occupational_noise1)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1b.occupational_noise_cat1.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# category 2
observed <- sort(ewas.res.1b.occupational_noise$p.pheno.occupational_noise2)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1b.occupational_noise_cat2.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()





# QQ plot 1c occupational_noise
# category 1
observed <- sort(ewas.res.1c.occupational_noise$p.pheno.occupational_noise1)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1c.occupational_noise_cat1.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()

# category 2
observed <- sort(ewas.res.1c.occupational_noise$p.pheno.occupational_noise2)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1c.occupational_noise_cat2.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()



# QQ plot 1d occupational_noise
# category 1
observed <- sort(ewas.res.1d.occupational_noise$p.pheno.occupational_noise1)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1d.occupational_noise_cat1.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()


# category 2
observed <- sort(ewas.res.1d.occupational_noise$p.pheno.occupational_noise2)
lobs <- -(log10(observed))
expected <- c(1:length(observed)) 
lexp <- -(log10(expected / (length(expected)+1)))
jpeg(file=paste0(study,".1d.occupational_noise_cat2.QQ.",timepoint,analysis.date,".jpg"))
plot(c(0,7), c(0,7), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,7), ylim=c(0,7), las=1, xaxs="i", yaxs="i", bty="l")
points(lexp, lobs, pch=23, cex=.4, bg="black") 
dev.off()


#########
# Calculate the lambdas
#########
# category 1
lambda.1a.occupational_noise_cat1 = median(qchisq(ewas.res.1a.occupational_noise$p.pheno.occupational_noise1, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1b.occupational_noise_cat1 = median(qchisq(ewas.res.1b.occupational_noise$p.pheno.occupational_noise1, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1c.occupational_noise_cat1 = median(qchisq(ewas.res.1c.occupational_noise$p.pheno.occupational_noise1, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1d.occupational_noise_cat1 = median(qchisq(ewas.res.1d.occupational_noise$p.pheno.occupational_noise1, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1) 

# category 2
lambda.1a.occupational_noise_cat2 = median(qchisq(ewas.res.1a.occupational_noise$p.pheno.occupational_noise2, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1b.occupational_noise_cat2 = median(qchisq(ewas.res.1b.occupational_noise$p.pheno.occupational_noise2, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1c.occupational_noise_cat2 = median(qchisq(ewas.res.1c.occupational_noise$p.pheno.occupational_noise2, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1)  
lambda.1d.occupational_noise_cat2 = median(qchisq(ewas.res.1d.occupational_noise$p.pheno.occupational_noise2, df=1, lower.tail = F),na.rm=T)/qchisq(0.5,1) 

             	 

###################################################
#             SAVE RESULTS FILES                  #
###################################################

# Save table one
write.csv(occupational_noise.tableone,file=paste0(study,".occupational_noise.summary.",timepoint,analysis.date,".csv"))

# Save EWAS lambdas as an Rdata file
save(list=intersect(ls(),
                    c("lambda.1a.occupational_noise_cat1",
                      "lambda.1b.occupational_noise_cat1",
					            "lambda.1c.occupational_noise_cat1",
                      "lambda.1d.occupational_noise_cat1",
					            "lambda.1a.occupational_noise_cat2",
                      "lambda.1b.occupational_noise_cat2",
					            "lambda.1c.occupational_noise_cat2",
                      "lambda.1d.occupational_noise_cat2"
					                        )),
     file=paste0(study,".occupational_noise.lambdas.",timepoint,analysis.date,".Rdata"))

# Save EWAS results as an Rdata file
save(list=intersect(ls(),
                    c("ewas.res.1a.occupational_noise",
                      "ewas.res.1b.occupational_noise",
					            "ewas.res.1c.occupational_noise",
                      "ewas.res.1d.occupational_noise"
                      )),
     file=paste0(study,".occupational_noise.ewasresults.",timepoint,analysis.date,".Rdata"))


ewas.res.1a.occupational_noise$probeID <- rownames(ewas.res.1a.occupational_noise)
ewas.res.1b.occupational_noise$probeID <- rownames(ewas.res.1b.occupational_noise)
ewas.res.1c.occupational_noise$probeID <- rownames(ewas.res.1c.occupational_noise)
ewas.res.1d.occupational_noise$probeID <- rownames(ewas.res.1d.occupational_noise)

write.table(ewas.res.1a.occupational_noise,file = paste0(study,".occupational_noise.ewasresults1a.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1b.occupational_noise,file = paste0(study,".occupational_noise.ewasresults1b.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1c.occupational_noise,file = paste0(study,".occupational_noise.ewasresults1c.",timepoint,analysis.date,".txt"))
write.table(ewas.res.1d.occupational_noise,file = paste0(study,".occupational_noise.ewasresults1d.",timepoint,analysis.date,".txt"))



#### 2025-02-20 sensitivity analysis adjusting for air pollution ####

# import the air polltuion data 
library(tidyverse)

pheno_epigene <- pheno_epigene %>% 
            left_join(BAMSE_airpoll_0_16_checkup_scac_total[,c('idnr','pm25total_year0','current_pm25_total_8')],by=join_by(sample.id==idnr))


pheno_epigene <- pheno_epigene %>% 
  left_join(BAMSE_airpoll_0_16_checkup_scac_total[,c('idnr','soottotal_year0','current_soot_total_8')],by=join_by(sample.id==idnr))








ewas.res.1b.infancy_noise$cpg <- rownames(ewas.res.1b.infancy_noise)
ewas.res.1e.infancy_noise$cpg <- rownames(ewas.res.1e.infancy_noise)
ewas.res.1f.infancy_noise$cpg <- rownames(ewas.res.1f.infancy_noise)


ewas.res.1b.recent_noise$cpg <- rownames(ewas.res.1b.recent_noise)
ewas.res.1e.recent_noise$cpg <- rownames(ewas.res.1e.recent_noise)
ewas.res.1f.recent_noise$cpg <- rownames(ewas.res.1f.recent_noise)



dmp_infancy_1b <- ewas.res.1b.infancy_noise %>% 
                    filter(cpg %in% top_DMP_fulllist$MarkerName) %>% 
                    mutate(model='main result')

dmp_infancy_1e <- ewas.res.1e.infancy_noise %>% 
                    filter(cpg %in% top_DMP_fulllist$MarkerName) %>% 
                    mutate(model='additionally adjusted for PM2.5')


dmp_infancy_1f <- ewas.res.1f.infancy_noise %>% 
               filter(cpg %in% top_DMP_fulllist$MarkerName) %>% 
               mutate(model='additionally adjusted for black carbon')



dmp_infancy_1b$probeID <- NULL

colnames(dmp_infancy_1e) <- c('n','BETA','SE','p','cpg','model')
colnames(dmp_infancy_1f) <- c('n','BETA','SE','p','cpg','model')


sensi_ap_infancy <- dmp_infancy_1b %>% 
                      bind_rows(dmp_infancy_1e) %>% 
                      bind_rows(dmp_infancy_1f) %>% 
                   ggplot(aes(x=cpg,y=BETA,color=model))+
                    geom_pointrange(aes(ymin=BETA-1.96*SE,ymax=BETA+1.96*SE),position = position_dodge(width = 0.4))+
                    theme_classic()+
                     geom_hline(yintercept = 0,lty=2)+
                       coord_flip()+
                      scale_color_lancet()+
                        theme(legend.position = 'none')


dmp_recent_1b <- ewas.res.1b.recent_noise %>% 
  filter(cpg %in% top_DMP_fulllist$MarkerName) %>% 
  mutate(model='main result')

dmp_recent_1e <- ewas.res.1e.recent_noise %>% 
  filter(cpg %in% top_DMP_fulllist$MarkerName) %>% 
  mutate(model='additionally adjusted for PM2.5')

dmp_recent_1f <- ewas.res.1f.recent_noise %>% 
  filter(cpg %in% top_DMP_fulllist$MarkerName) %>% 
  mutate(model='additionally adjusted for black carbon')

dmp_recent_1b$probeID <- NULL


colnames(dmp_recent_1e) <-  c('n','BETA','SE','p','cpg','model')
colnames(dmp_recent_1f) <- c('n','BETA','SE','p','cpg','model')

sensi_ap_recent <- dmp_recent_1b %>% 
  bind_rows(dmp_recent_1e) %>% 
  bind_rows(dmp_recent_1f) %>% 
  ggplot(aes(x=cpg,y=BETA,color=model))+
  geom_pointrange(aes(ymin=BETA-1.96*SE,ymax=BETA+1.96*SE),position = position_dodge(width = 0.4))+
  theme_classic()+
  geom_hline(yintercept = 0,lty=2)+
  coord_flip()+
  scale_color_lancet()

sensi_ap <- cowplot::plot_grid(sensi_ap_infancy,sensi_ap_recent,labels = c('Infancy exposure','Recent exposure'),ncol = 2,rel_widths = c(0.7,1))

ggsave(filename = 'sensitivity_ap.tiff',plot = sensi_ap,width = 12,height = 18,units = 'in',dpi = 150,compression='lzw')

cor.test(pheno_epigene$infancy_noise,pheno_epigene$pm25total_year0)
cor.test(pheno_epigene$recent_noise,pheno_epigene$current_pm25_total_8)


#### replace the exposure lower than 40 db####

summary(pheno$recent_noise)

# main model 
ewas.res.1b.recent_noise <- ewas.function(meth, pheno[,colnames(pheno) %in% covs.1b.recent_noise], variable.of.interest = "recent_noise")


pheno_low <- pheno %>% 
          mutate(recent_noise = case_when(
            recent_noise<=40~40,
            T~recent_noise
          ))

ewas.res.1b.recent_noise_low <- ewas.function(meth, pheno_low[,colnames(pheno) %in% covs.1b.recent_noise], variable.of.interest = "recent_noise")


ewas.res.1b.recent_noise$cpg <- rownames(ewas.res.1b.recent_noise)
ewas.res.1b.recent_noise_low$cpg <- rownames(ewas.res.1b.recent_noise_low)


dmp_recent_1l <- ewas.res.1b.recent_noise_low %>% 
  filter(cpg %in% top_DMP_fulllist$MarkerName) %>% 
  mutate(model='truncate low exposures')

colnames(dmp_recent_1l) <- c('n','BETA','SE','p','cpg','model')


sensi_low_exposure <- dmp_recent_1b %>% 
  bind_rows(dmp_recent_1l) %>% 
  ggplot(aes(x=cpg,y=BETA,color=model))+
  geom_pointrange(aes(ymin=BETA-1.96*SE,ymax=BETA+1.96*SE),position = position_dodge(width = 0.4))+
  theme_classic()+
  geom_hline(yintercept = 0,lty=2)+
  coord_flip()+
  scale_color_lancet()

sensi_low_exposure_scatter <- dmp_recent_1b %>% 
          left_join(dmp_recent_1l,by=join_by(cpg)) %>% 
      ggplot(aes(x=BETA.x,y=BETA.y))+
          geom_point()+
      theme_classic()+
      xlab('Coefficient from main analysis')+
      ylab('Coefficient from truncate exposure')+
      geom_abline(slope = 1,linetype=2)

cor.test(dmp_recent_1b$BETA,dmp_recent_1l$BETA)

table(ewas.res.1b.recent_noise$cpg ==ewas.res.1b.recent_noise_low$cpg)

ks.test(ewas.res.1b.recent_noise$p,ewas.res.1b.recent_noise_low$p)

### try the ECDF plots
df <- data.frame(
  value = c(ewas.res.1b.recent_noise$BETA, ewas.res.1b.recent_noise_low$coef),
  model = rep(c("Model 1b (BETA)", "Model 1l (coef)"), 
              times = c(length(ewas.res.1b.recent_noise$BETA), 
                        length(ewas.res.1b.recent_noise_low$coef)))
)

# Plot ECDF
ggplot(df, aes(x = value, color = model)) +
  stat_ecdf(size = 1) +
  labs(title = "ECDF of EWAS Coefficients",
       x = "Coefficient Value", 
       y = "ECDF") +
  theme_minimal()

