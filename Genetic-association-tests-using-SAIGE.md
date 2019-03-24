## Overview

SAIGE version > 0.35.6 supports single-variant association tests, gene-based tests (SKAT-O, SKAT, BURDEN), as well as conditional analysis based on summary statistics for both single variant and gene-based tests. 

This tutorial will walk you through

1. Installing SAIGE
2. Running SAIGE for 
* Single-variant association tests
* Gene-based tests
* Conditional analysis

Workflow of these tests are almost the same. They use the same step 1 and step 2 functions of SAIGE. We are going to use the example data in the extdata folder in the github page. 

## Installing SAIGE

SAIGE can be installed in 4 ways. The first 3 ways require installing dependencies first. 

* R-3.5.1, gcc >= 5.5.0, cmake 3.8.1
* R packages: Rcpp, RcppArmadillo, RcppParallel, data.table, SPAtest, RcppEigen, Matrix, methods, optparse

* /extdata/install_packages.R can be used to install the R packages


1. The binary install file can be downloaded from [SAIGE releases](https://github.com/weizhouUMICH/SAIGE/releases) or from the master branch. Then using the following command line to install SAIGE

```
R CMD INSTALL SAIGE_XX_R_x86_64-pc-linux-gnu.tar.gz
```
2. Installing using the R library devtools from github
```
devtools::install_github("weizhouUMICH/SAIGE") 

```
3. Installing from the source code. 
```
src_branch=master
repo_src_url=https://github.com/weizhouUMICH/SAIGE
git clone --depth 0 -b $src_branch $repo_src_url

R CMD INSTALL SAIGE
```

4. Using a docker image (Thanks to Juha Karjalainen for sharing the Dockerfile). The docker image can be pulled

```
docker pull wzhou88/saige:0.35.8
```
[Dockerfile for creating a docker image for SAIGE](https://github.com/weizhouUMICH/Docker/tree/master/SAIGE)


## SAIGE has two steps
![2 steps in SAIGE](https://github.com/weizhouUMICH/img/blob/master/SAIGE2step.png)

## Similar to SAIGE, SAIGE-GENE has two steps, but a sparse GRM and MAC categorical variance ratios are needed for gene-based tests
![2 steps in SAIGE-GENE](https://github.com/weizhouUMICH/img/blob/master/saigegene2steps.png)


## Example command lines for running SAIGE and SAIGE-GENE
Scripts are in the folder __extdata/__ and command lines are in the file __cmd.sh__
```
cd /extdata/
less -S cmd.sh
```
To obtain help information of the scripts that call functions in the SAIGE library
```
Rscript createSparseGRM.R --help
Rscript step1_fitNULLGLMM.R --help
Rscript step2_SPAtests.R --help
```

To obtain help information of functions in the SAIGE library
```
#open R
R
library(SAIGE)
?createSparseGRM
?fitNULLGLMM
?SPAGMMATtest
```

### Input files are in the folder 
```
./input
```
### Output files are in the folder 
```
./output
```

### Single variant association tests
For single-variant association tests, sparse GRM and categorical variance ratios are **NOT** needed. Randomly selected markers with MAC >= 20 are used to estimate the variance ratio <br/>

#### Step 1: fitting the null logistic/linear mixed model
* For **binary traits**, a null logistic mixed model will be fitted (*--traitType=binary*).  <br/>
* For **quantitative traits**, a null linear mixed model will be fitted (*--traitType=quantitative*) and needs to be inverse normalized (*--invNormalize=TRUE*) <br/>

```
#check the help info for step 1
Rscript step1_fitNULLGLMM.R --help
```

```
#For Binary traits:
Rscript step1_fitNULLGLMM.R     \
        --plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly \
        --phenoFile=./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt \
        --phenoCol=y_binary \
        --covarColList=x1,x2 \
        --sampleIDColinphenoFile=IID \
        --traitType=binary        \
        --outputPrefix=./output/example_binary \
        --nThreads=4 \
        --LOCO=FALSE

#For quantitative traits, if not normally distributed, inverse normalization needs to be specified to be TRUE --invNormalize=TRUE
Rscript step1_fitNULLGLMM.R     \
        --plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly \
        --phenoFile=./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt \
        --phenoCol=y_quantitative \
        --covarColList=x1,x2 \
        --sampleIDColinphenoFile=IID \
        --traitType=quantitative       \
	--invNormalize=TRUE	\
        --outputPrefix=./output/example_quantitative \
        --nThreads=4 \
        --LOCO=FALSE	\
	--tauInit=1,0
```
##### Input files
1. Genotype file for constructing the genetic relationship matrix (GRM)  <br/> 
SAIGE takes the PLINK binary file for the genotypes and assumes the file prefix is the same one for .bed, .bim. and .fam
```
./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.bed
./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.bim
./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.fam
```

2. Phenotype file (contains non-genetic covariates if any)
The file can be either space or tab-delimited with a header. It is required that the file contains one column for sample IDs and one column for the phenotype. It may contain columns for non-genetic covariates.

```
less -S ./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt
```

##### Output files
1. model file
```
./output/example_quantitative.rda
```
```
#open R
R
#load the model file in R
load("./output/example_quantitative.rda")
names(modglmm)
modglmm$theta

#theta: a vector of length 2. The first element is the dispersion parameter estimate and the second one is the variance component parameter estimate
#coefficients: fixed effect parameter estimates
#linear.predictors: a vector of length N (N is the sample size) containing linear predictors
#fitted.values: a vector of length N (N is the sample size) containing fitted mean values on the original scale
#Y: a vector of length N (N is the sample size) containing final working vector
#residuals: a vector of length N (N is the sample size) containing residuals on the original scale
#sampleID: a vector of length N (N is the sample size) containing sample IDs used to fit the null model
```

2. association result file for the subset of randomly selected markers
```
less -S ./output/example_quantitative_30markers.SAIGE.results.txt
```

3. variance ratio file
```
less -S ./output/example_quantitative.varianceRatio.txt
```

#### Step 2: : performing the single-variant association tests
* For **binary traits**, saddle point approximation is used to account for case-control imbalance. 
* Four different file formats for dosages/genotypes of genetic variants to be tested can be used: VCF, [BGEN](https://bitbucket.org/gavinband/bgen/overview), [SAV](https://github.com/statgen/savvy), plain text
* Conditional analysis based summary stats can be performed (--condition=chr:pos_ref/alt) can be performed in step 2 with dosage/genotype input file formats VCF, BGEN and SAV.
* To test a subset of markers, 
* * both variant IDs and range of chromosome positions can be specified for BGEN input (--idstoExcludeFile, --idstoIncludeFile, --rangestoExcludeFile, --rangestoIncludeFile)
* * range chromosome positions can be specified for VCF/SAV input (--chrom, --start, --end). 
* For VCF/SAV input, --chrom must be specified and the string needs to be exactly the same as in the VCF/SAV, such as "01" or "chr1".  
* For VCF/SAV input, --vcfField=DS to test dosages and  --vcfField=GT to test genotypes
* To drop samples with missing genotypes/dosages, --IsDropMissingDosages=TRUE, if FALSE, missing genotypes/dosages will be mean imputed. **NOTE: this option has not been extensively tested yet. **


```
#check the help info for step 2
Rscript step2_SPAtests.R --help
```
```
#perform the single-variant association tests
#for binary traits, --IsOutputAFinCaseCtrl=TRUE can be specified to output allele frequencies in cases and controls
Rscript step2_SPAtests.R	\
        --vcfFile=./input/genotype_10markers.missingness.vcf.gz \
        --vcfFileIndex=./input/genotype_10markers.missingness.vcf.gz.tbi \
        --vcfField=GT \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=1 \
        --sampleFile=./input/sampleIDindosage.txt \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary.SAIGE.vcf.genotype.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE

##drop samples with missing genotypes/dosages
##--IsDropMissingDosages=TRUE
Rscript step2_SPAtests.R        \
        --vcfFile=./input/genotype_10markers.missingness.vcf.gz \
        --vcfFileIndex=./input/genotype_10markers.missingness.vcf.gz.tbi \
        --vcfField=GT \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=1 \
        --sampleFile=./input/sampleIDindosage.txt \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary.SAIGE.vcf.genotype.dropmissing.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE	\
	--IsDropMissingDosages=TRUE    


#conditional analysis
## --condition = Genetic marker ids (chr:pos_ref/alt) seperated by comma. e.g.chr3:101651171_C/T,chr3:101651186_G/A, Note that currently conditional analysis is only for vcf/sav and bgen input.
Rscript step2_SPAtests.R        \
        --vcfFile=./input/genotype_10markers.missingness.vcf.gz \
        --vcfFileIndex=./input/genotype_10markers.missingness.vcf.gz.tbi \
        --vcfField=GT \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=1 \
        --sampleFile=./input/sampleIDindosage.txt \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary.SAIGE.vcf.genotype.dropmissing.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE     \
	--IsDropMissingDosages=TRUE	\
	--condition=1:4_A/C

#plain text input for dosages
Rscript step2_SPAtests.R \
        --dosageFile=./input/dosage_10markers.txt \
        --dosageFileNrowSkip=1 \
        --dosageFileNcolSkip=6 \
        --dosageFilecolnamesSkip=CHR,SNP,CM,POS,EFFECT_ALLELE,ALT_ALLELE \
        --minMAF=0.0001 \
        --sampleFile=./input/sampleIDindosage.txt \
        --GMMATmodelFile=./output/example.rda \
        --varianceRatioFile=./output/example.varianceRatio.txt \
        --SAIGEOutputFile=./output/example.plainDosage.SAIGE.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE

#bgen for dosages
Rscript step2_SPAtests.R \
        --bgenFile=./input/genotype_100markers.bgen \
        --bgenFileIndex=./input/genotype_100markers.bgen.bgi \
        --minMAF=0.0001 \
        --minMAC=1 \
        --sampleFile=./input/samplefileforbgen_10000samples.txt \
        --GMMATmodelFile=./output/example.rda \
        --varianceRatioFile=./output/example.varianceRatio.txt \
        --SAIGEOutputFile=./output/example.SAIGE.bgen.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE

#VCF containing genotypes
Rscript step2_SPAtests.R \
        --vcfFile=./input/genotype_10markers.vcf.gz \
        --vcfFileIndex=./input/genotype_10markers.vcf.gz.tbi \
        --vcfField=GT \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=1 \
        --sampleFile=./input/sampleIDindosage.txt \
        --GMMATmodelFile=./output/example.rda \
        --varianceRatioFile=./output/example.varianceRatio.txt \
        --SAIGEOutputFile=./output/example.SAIGE.vcf.genotype.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE

#VCF containing dosages
Rscript step2_SPAtests.R \
        --vcfFile=./input/dosage_10markers.vcf.gz \
        --vcfFileIndex=./input/dosage_10markers.vcf.gz.tbi \
        --vcfField=DS \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=1 \
        --sampleFile=./input/sampleIDindosage.txt \
        --GMMATmodelFile=./output/example.rda \
        --varianceRatioFile=./output/example.varianceRatio.txt \
        --SAIGEOutputFile=./output/example.SAIGE.vcf.dosage.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE

# SAV for dosages
Rscript step2_SPAtests.R        \
        --savFile=./input/dosage_10markers.sav  \
        --savFileIndex=./input/dosage_10markers.sav.s1r \
        --vcfField=DS \
        --minMAF=0.0001 \
        --minMAC=1 \
        --chrom=1 \
        --sampleFile=./input/samplefileforbgen_10000samples.txt \
        --GMMATmodelFile=./output/example.rda \
        --varianceRatioFile=./output/example.varianceRatio.txt \
        --SAIGEOutputFile=./output/example.SAIGE.sav.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
```

##### Input files
1. Dosage file
SAIGE can take in several different formats for dosages: plain text (gzipped file is supported), VCF, BCF, [BGEN](http://www.well.ox.ac.uk/~gav/bgen_format/bgen_format_v1.2.html), and [SAV](https://github.com/statgen/savvy).\
The example dosage files contain 10 markers for 1,000 samples

* plain text file 
```
less -S dosage_10markers.txt
```

* BGEN
```
genotype_100markers.bgen
genotype_100markers.bgen.bgi 
```

* VCF containing genotypes
```
zcat genotype_10markers.vcf.gz | less -S
genotype_10markers.vcf.gz.tbi
```

* VCF containing dosages
```
zcat dosage_10markers.vcf.gz | less -S
dosage_10markers.vcf.gz.tbi
```

* SAV
```
dosage_10markers.sav
dosage_10markers.sav.s1r
```

2. Sample file
This file contains one column for sample IDs corresponding to the sample order in the dosage file. **No header is included.** 
The option was originally for BGEN file that does not contain sample information. 

```
less -S sampleIDindosage.txt
```

3. Model file from step 1
```
./output/example.rda
```

4. Variance ratio file from step 1
```
./output/example.varianceRatio.txt
```

##### Output file
A file with association test results
```
less -S ./output/example.SAIGE.vcf.dosage.txt
```
NOTE:
* If the input format of dosages is plain text. The first several columns for header are provided by the user.
* For plain text input for dosage/genotypes, association results are for the allele whose dosages/genotypes are provides. For VCF, BCF, SAV, or BGEN input,  association results are for Allele2. 
* For binary traits, the header of the output file: 
``` CHR POS SNPID Allele1 Allele2 AC_Allele2 AF_Allele2 imputationInfo N BETA SE Tstat p.value p.value.NA Is.SPA.converge varT varTstar AF.Cases AF.Controls ```
* For quantitative traits, the header of the output file: 
``` CHR POS SNPID Allele1 Allele2 AC_Allele2 AF_Allele2 imputationInfo N BETA SE Tstat p.value varT varTstar```
```
CHR: chromosome
POS: genome position 
SNPID: variant ID
Allele1: allele 1
Allele2: allele 2
AC_Allele2: allele count of allele 2
AF_Allele2: allele frequency of allele 2
imputationInfo: imputation info. If not in dosage/genotype input file, will output 1
N: sample size
BETA: effect size of allele 2
SE: standard error of BETA
Tstat: score statistic of allele 2
p.value: p value (with SPA applied for binary traits)
p.value.NA: p value when SPA is not applied (only for binary traits)
Is.SPA.converge: whether SPA is converged or not (only for binary traits)
varT: estimated variance of score statistic with sample relatedness incorporated
varTstar: variance of score statistic without sample relatedness incorporated
AF.Cases: allele frequency of allele 2 in cases (only for binary traits and if --IsOutputAFinCaseCtrl=TRUE)
AF.Controls: allele frequency of allele 2 in controls (only for binary traits and if --IsOutputAFinCaseCtrl=TRUE)
Tstat_cond, p.value_cond, varT_cond, BETA_cond, SE_cond: summary stats for conditional analysis
```






### Step 0: creating a sparse GRM 
Note: This step is only needed for region- and gene-based tests (SAIGE-GENE). For analysis with single-variant association tests, Step 0 can be skipped. <br/> The sparse GRM only needs to be created once for each data set, e.g. a biobank, and can be used for all different phenotypes as long as all tested samples are included in it. 

```
Rscript createSparseGRM.R	\
	--plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly \
	--nThreads=4  \
	--outputPrefix=./output/sparseGRM	\
	--numRandomMarkerforSparseKin=2000	\
	--relatednessCutoff=0.125
```

#### Input file
Genotype file for constructing the genetic relationship matrix  <br/> 
SAIGE takes the PLINK binary file for the genotypes and assumes the file prefix is the same one for .bed, .bim. and .fam
```
nfam_100_nindep_0_step1_includeMoreRareVariants_poly.bed
nfam_100_nindep_0_step1_includeMoreRareVariants_poly.bim
nfam_100_nindep_0_step1_includeMoreRareVariants_poly.fam
```
#### Output files
1. a file storing the sparse GRM
```
sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx
```
The sparse GRM file can be opened using the *readMM* function in the R library *Matrix* 

2. a file storing IDs of the samples in the sparse GRM
```
sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx.sampleIDs.txt
```


### Step 1: fitting the null logistic/linear mixed model
* For **binary traits**, a null logistic mixed model will be fitted (*--traitType=binary*).  <br/>
   For **single-variant association tests**, sparse GRM and categorical variance ratios are not needed. Randomly selected markers with MAC >= 20 are used to estimate the variance ratio <br/>
```
#step 1: fit the NULL glmm 
Rscript step1_fitNULLGLMM.R     \
        --plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly \
        --phenoFile=./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt \
        --phenoCol=y_binary \
        --covarColList=x1,x2 \
        --sampleIDColinphenoFile=IID \
        --traitType=binary        \
        --outputPrefix=./output/example_binary \
        --nThreads=4 \
        --LOCO=FALSE
```



* For **quantitative traits**, a null linear mixed model will be fitted (*--traitType=quantitative*) and needs to be inverse normalized (*--invNormalize=TRUE*) <br/>

1. Genotype file (for constructing the genetic relationship matrix)\
SAIGE takes the PLINK binary file for the genotypes and assumes the file prefix is the same one for .bed, .bim. and .fam
```
plinkforGRM_1000samples_10kMarkers.bed
plinkforGRM_1000samples_10kMarkers.bim
plinkforGRM_1000samples_10kMarkers.fam
```
2. Phenotype file\
The file can be either space or tab-delimited with a header. It is required that the file contains one column for sample IDs and one column for the phenotype. It may contain columns for non-genetic covariates.

```
less -S pheno_1000samples.txt
```
### Running step 1
```
#check the help info for step 1
Rscript /home/topmed/SAIGE-hands-on/extdata/step1_fitNULLGLMM.R --help
```

```
Rscript /home/topmed/SAIGE-hands-on/extdata/step1_fitNULLGLMM.R \
        --plinkFile=/home/topmed/SAIGE-hands-on/extdata/input/plinkforGRM_1000samples_10kMarkers \
        --phenoFile=/home/topmed/SAIGE-hands-on/extdata/input/pheno_1000samples.txt \
        --phenoCol=y \
        --covarColList=x1,x2 \
        --sampleIDColinphenoFile=IID \
        --traitType=binary \
        --outputPrefix=/home/topmed/SAIGE-hands-on/extdata/myoutput/example \
        --nThreads=2
```
### Examining output files for step 1



## Step 2: performing association tests
### Examining input files for step 2

Go to the folder for input files
```command line
cd /home/topmed/SAIGE-hands-on/extdata/input
```

1. Dosage file\
SAIGE can take in several different formats for dosages: plain text (gzipped file is supported), VCF, BCF, [BGEN](http://www.well.ox.ac.uk/~gav/bgen_format/bgen_format_v1.2.html), and [SAV](https://github.com/statgen/savvy).\
The example dosage files contain 10 markers for 1,000 samples

* plain text file 
```
less -S dosage_10markers.txt
```

* BGEN
```
genotype_100markers.bgen
genotype_100markers.bgen.bgi 
```

* VCF containing genotypes
```
zcat genotype_10markers.vcf.gz | less -S
genotype_10markers.vcf.gz.tbi
```

* VCF containing dosages
```
zcat dosage_10markers.vcf.gz | less -S
dosage_10markers.vcf.gz.tbi
```

* SAV
```
dosage_10markers.sav
dosage_10markers.sav.s1r
```

2. Sample file\
This file contains one column for sample IDs corresponding to the sample order in the dosage file. No header is included. 
The option was originally for BGEN file that does not contain sample information. We will remove this argument for VCF, BCF and SAV in a later version of SAIGE. 
```
less -S sampleIDindosage.txt
```

3. Model file from step 1
```
/home/topmed/SAIGE-hands-on/extdata/myoutput/example.rda
```

4. Variance ratio file from step 1
```
less -S /home/topmed/SAIGE-hands-on/extdata/myoutput/example.varianceRatio.txt
```

### Running step 2
```
#check the help info for step 1
Rscript /home/topmed/SAIGE-hands-on/extdata/step2_SPAtests.R --help
```

* plain text file 
```
Rscript /home/topmed/SAIGE-hands-on/extdata/step2_SPAtests.R \
        --dosageFile=/home/topmed/SAIGE-hands-on/extdata/input/dosage_10markers.txt \
        --dosageFileNrowSkip=1 \
        --dosageFileNcolSkip=6 \
        --dosageFilecolnamesSkip=CHR,SNP,CM,POS,EFFECT_ALLELE,ALT_ALLELE \
        --minMAF=0.0001 \
        --sampleFile=~/SAIGE-hands-on/extdata/input/sampleIDindosage.txt \
        --GMMATmodelFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.rda \
        --varianceRatioFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.varianceRatio.txt \
        --SAIGEOutputFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.plainDosage.SAIGE.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
```
* BGEN
```
Rscript /home/topmed/SAIGE-hands-on/extdata/step2_SPAtests.R \
        --bgenFile=/home/topmed/SAIGE-hands-on/extdata/input/genotype_100markers.bgen \
        --bgenFileIndex=/home/topmed/SAIGE-hands-on/extdata/input/genotype_100markers.bgen.bgi \
        --minMAF=0.0001 \
        --minMAC=1 \
        --sampleFile=/home/topmed/SAIGE-hands-on/extdata/input/samplefileforbgen_10000samples.txt \
        --GMMATmodelFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.rda \
        --varianceRatioFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.varianceRatio.txt \
        --SAIGEOutputFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.SAIGE.bgen.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
```
* VCF containing genotypes
```
Rscript /home/topmed/SAIGE-hands-on/extdata/step2_SPAtests.R \
        --vcfFile=/home/topmed/SAIGE-hands-on/extdata/input/genotype_10markers.vcf.gz \
        --vcfFileIndex=/home/topmed/SAIGE-hands-on/extdata/input/genotype_10markers.vcf.gz.tbi \
        --vcfField=GT \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=1 \
        --sampleFile=/home/topmed/SAIGE-hands-on/extdata/input/sampleIDindosage.txt \
        --GMMATmodelFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.rda \
        --varianceRatioFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.varianceRatio.txt \
        --SAIGEOutputFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.SAIGE.vcf.genotype.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
```
* VCF containing dosages
```
Rscript /home/topmed/SAIGE-hands-on/extdata/step2_SPAtests.R \
        --vcfFile=/home/topmed/SAIGE-hands-on/extdata/input/dosage_10markers.vcf.gz \
        --vcfFileIndex=/home/topmed/SAIGE-hands-on/extdata/input/dosage_10markers.vcf.gz.tbi \
        --vcfField=DS \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=1 \
        --sampleFile=/home/topmed/SAIGE-hands-on/extdata/input/sampleIDindosage.txt \
        --GMMATmodelFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.rda \
        --varianceRatioFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.varianceRatio.txt \
        --SAIGEOutputFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.SAIGE.vcf.dosage.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
```
* SAV
```
Rscript /home/topmed/SAIGE-hands-on/extdata/step2_SPAtests.R        \
        --savFile=/home/topmed/SAIGE-hands-on/extdata/input/dosage_10markers.sav  \
        --savFileIndex=/home/topmed/SAIGE-hands-on/extdata/input/dosage_10markers.sav.s1r \
        --minMAF=0.0001 \
        --minMAC=1 \
        --chrom=1 \
        --sampleFile=/home/topmed/SAIGE-hands-on/extdata/input/samplefileforbgen_10000samples.txt \
        --GMMATmodelFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.rda \
        --varianceRatioFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.varianceRatio.txt \
        --SAIGEOutputFile=/home/topmed/SAIGE-hands-on/extdata/myoutput/example.SAIGE.sav.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE

```

### Examining output file for step 2
```
less -S /home/topmed/SAIGE-hands-on/extdata/myoutput/example.SAIGE.vcf.dosage.txt

#NOTE: If the input format of dosages is plain text. The first several columns for header are provided by the user.
The output for _N BETA SE Tstat p.value p.value.NA Is.SPA.converge varT varTstar AF.Cases AF.Controls_ is always
for the allele whose dosages are provided in the plain text file. 

#The header of output if the input format of dosages is VCF, BCF, SAV, or BGEN
CHR POS SNPID Allele1 Allele2 AC_Allele2 AF_Allele2 N BETA SE Tstat p.value p.value.NA Is.SPA.converge varT varTstar AF.Cases AF.Controls

CHR: chromosome
POS: genome position 
SNPID: variant ID
Allele1: Ref allele
Allele2: Alt allele
AC_Allele2: allele count of Alt allele
AF_Allele2: allele frequency of Alt allele
N: sample size
BETA: effect size
SE: standard error of BETA
Tstat: score statistic
p.value: p value with SPA applied
p.value.NA: p value when SPA is not applied
Is.SPA.converge: whether SPA is converged or not
varT: estimated variance of score statistic with sample relatedness incorporated
varTstar: variance of score statistic without sample relatedness incorporated