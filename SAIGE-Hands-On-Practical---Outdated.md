In this tutorial, we will perform single-variant association tests using SAIGE, which accounts for sample relatedness, unbalanced case-control ratios in binary phenotypes, and is scalable for large data sizes. <br/>
We will use **Rstudio terminal to run Linux commands** first and then use **Rstudio console to run R scripts** to generate the QQ plots. 


Table of Contents
=================

* [Get Ready](#get-ready)
* [Running SAIGE for single variant association tests](#running-saige-for-single-variant-association-tests)
   * [SAIGE has two steps](#saige-has-two-steps)
   * [Step 1: fitting the null logistic/linear mixed model](#step-1-fitting-the-null-logisticlinear-mixed-model)
      * [Input files](#input-files)
      * [Fit the null logistic mixed model for binary traits (<em>--traitType=binary</em>)](#fit-the-null-logistic-mixed-model-for-binary-traits---traittypebinary)
      * [Output files](#output-files)
   * [Step 2: performing single-variant association tests](#step-2-performing-single-variant-association-tests)
      * [Input files](#input-files-1)
      * [Perform single-variant association tests](#perform-single-variant-association-tests)
      * [Output file](#output-file)
   * [Generate QQ plots for association p-values](#generate-qq-plots-for-association-p-values)
   * [Other useful options and notes](#other-useful-options-and-notes)
      * [Useful options specifically for binary phenotypes](#useful-options-specifically-for-binary-phenotypes)

# Get Ready
1. Go to https://workshop.colorado.edu/rstudio and login with your username and password (**SKIP if you are already on the Rstudio from Part 1**)
2. Click the terminal tab </br>

![](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/terminal_Rstudio2.png)


3. Copy the example data folder to your home directory and go to the folder extdata
```
cd
cp -r /home/weiz/extdata ./
cd extdata
```
4. Run the following command to call the singularity container of SAIGE/SAIGE-GENE.
```
singularity run /usr/local/lib/singularity/saige.sif
```
![](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/Singularity.png)

After this session is done, type *exit* to quit the singularity

# Running SAIGE for single variant association tests
## SAIGE has two steps
![2 steps in SAIGE](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/SAIGE_outline.png)

## Step 1: fitting the null logistic/linear mixed model
* For **binary traits**, a null logistic mixed model will be fitted (*--traitType=binary*).  <br/>
* For **quantitative traits**, a null linear mixed model will be fitted (*--traitType=quantitative*) and needs to be inverse normalized (*--invNormalize=TRUE*) <br/>


### Input files
1. Genotype file for constructing the genetic relationship matrix (GRM)  <br/>
SAIGE takes the PLINK binary file for the genotypes and assumes the file prefix is same for .bed, .bim. and .fam. This example plink file contains genotypes for 128,868 genetic markers of 1,000 samples (100 families, each family has 10 members)  <br/>
./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2.bed
./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2.bim
./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2.fam


2. Phenotype file (contains non-genetic covariates if any, such as gender and age)
The file can be either space or tab-delimited with a header. It is required that the file contains one column for sample IDs and one column for the phenotype. It may contain columns for non-genetic covariates. <br/>
Note: Current version of SAIGE does not support categorical covariates that have more than two categories. For categorical covariates, please use dummy variables.
```
#To take a look at the file
head ./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt
```
![2 steps in SAIGE](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/pheno_head.png)


### Fit the null logistic mixed model for binary traits (*--traitType=binary*):

```
step1_fitNULLGLMM.R     \
        --plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2 \
        --phenoFile=./input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt \
        --phenoCol=y_binary \
        --covarColList=x1,x2 \
        --sampleIDColinphenoFile=IID \
        --traitType=binary        \
        --outputPrefix=./output/example_binary \
        --IsOverwriteVarianceRatioFile=TRUE \
        --nThreads=4
```
* --plinkFile Path to plink file for creating the genetic relationship matrix (GRM)
* --phenoFile Path to the phenotype file
* --phenoCol Column name for phenotype to be tested in the phenotype file
* --covarColList List of covariates (comma separated), matching column names in the phenotype file
* --sampleIDColinphenoFile Column name of sample IDs in the phenotype file
* --traitType binary/quantitative
* --outputPrefix Path and prefix of the output files
* --IsOverwriteVarianceRatioFile Whether to overwrite the variance ratio file if the file already exists
* --nThreads number of CPUs to be used for Step 1. **Note:** the computation time linearly decreases as the nThreads increases

For more detailed parameter list. You may run

step1_fitNULLGLMM.R --help


The screen output ends with the following text if the job above has been run successfully  <br/>

**The values in the decimal might be different due to the rounding errors of different machines, e.g 0.9340962 instead of 0.9340965** <br/>
![screen output](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/ScreenShot_Step1_SAIGE_log.png)

Note for Quantitative traits, if not normally distributed, inverse normalization needs to be specified to be TRUE *--invNormalize=TRUE* and *--traitType=quantitative*

### Output files

1. model file containing the null model fitting results in an R list named modglmm (**input for step 2**) <br/>
./output/example_binary.rda

<!-- ```
#To check the results
#open R
R
```
```
#Following are R scripts
#load the model file in R
load("./output/example_binary.rda")
#check what items are in the modglmm
names(modglmm)
#check items by their names
modglmm$theta
q() #quit R
#Save workspace image? [y/n/c]
#no need to save the workspace
n
```

![2 steps in SAIGE-GENE](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/SAIGE-step1-output.png)
-->

2. variance ratio file(**input for step 2**) <br/>
./output/example_quantitative.varianceRatio.txt

<!--
```
less -S ./output/example_binary.varianceRatio.txt
```
-->

3. association result file for the subset of randomly selected markers for estimate the variance ratio (temp file, won't be used next) <br/>
./output/example_quantitative_30markers.SAIGE.results.txt


<!--
```
less -S ./output/example_binary_30markers.SAIGE.results.txt
```
-->



## Step 2: performing single-variant association tests
* For **binary traits**, saddlepoint approximation will used to account for case-control imbalance.
* File formats for dosages/genotypes of genetic variants to be tested can be used: VCF, [BGEN](https://bitbucket.org/gavinband/bgen/overview), [SAV](https://github.com/statgen/savvy)


### Input files
1. Dosage/genotype file containing dosages or gentoypes of markers to test <br/>
SAIGE supports different formats for dosages: VCF, BCF, [BGEN](http://www.well.ox.ac.uk/~gav/bgen_format/bgen_format_v1.2.html) and [SAV](https://github.com/statgen/savvy). We will use BGEN in the example today

<!--
* VCF containing dosages
```
zcat ./input/dosage_10markers.vcf.gz | less -S
./input/dosage_10markers.vcf.gz.csi
```
-->


* BGEN <br/>
./input/nfam_1000_n.index_1_MAF_0.01.bgen
./input/nfam_1000_n.index_1_MAF_0.01.bgen.bgi

<!--
* VCF containing genotypes
```
zcat ./input/genotype_10markers.vcf.gz | less -S
./input/genotype_10markers.vcf.gz.csi
```

* VCF containing dosages
```
zcat ./input/dosage_10markers.vcf.gz | less -S
./input/dosage_10markers.vcf.gz.csi
```

* SAV
```
./input/dosage_10markers.sav
./input/dosage_10markers.sav.s1r
```
-->

2. Sample file <br/>
This file contains one column for sample IDs corresponding to the sample order in the dosage file. **No header is included.**
The file is ONLY for BGEN input.
```
head ./input/samplefileforBgen.txt
```

3. Model file **from step 1**
./output/example_binary.rda


4. Variance ratio file **from step 1**
./output/example_binary.varianceRatio.txt


### Perform single-variant association tests
<!--
```
#VCF input with genotypes --vcfField=GT
step2_SPAtests.R	\
        --vcfFile=./input/genotype_10markers.missingness.vcf.gz \
        --vcfFileIndex=./input/genotype_10markers.missingness.vcf.gz.csi \
        --vcfField=GT \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=4 \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary.SAIGE.vcf.genotype.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
#VCF input with dosages (--vcfField=DS)
step2_SPAtests.R \
        --vcfFile=./input/dosage_10markers.vcf.gz \
        --vcfFileIndex=./input/dosage_10markers.vcf.gz.csi \
        --vcfField=DS \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=4 \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary.SAIGE.vcf.dosage.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
#BGEN input for dosages, --sampleFile is required for BGEN
step2_SPAtests.R \
        --bgenFile=./input/genotype_100markers.bgen \
        --bgenFileIndex=./input/genotype_100markers.bgen.bgi \
        --minMAF=0.0001 \
        --minMAC=4 \
        --chrom=1 \
        --sampleFile=./input/samplefileforbgen_10000samples.txt \
        --GMMATmodelFile=./output/example_binary.rda \
        --varianceRatioFile=./output/example_binary.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary.SAIGE.bgen.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
```
-->
```
step2_SPAtests.R \
  --bgenFile=./input/nfam_1000_n.index_1_MAF_0.01.bgen \
  --bgenFileIndex=./input/nfam_1000_n.index_1_MAF_0.01.bgen.bgi \
  --sampleFile=./input/samplefileforBgen.txt \
  --chrom=1 \
  --minMAF=0.0001 \
  --minMAC=20 \
  --GMMATmodelFile=./output/example_binary.rda \
  --varianceRatioFile=./output/example_binary.varianceRatio.txt \
  --SAIGEOutputFile=./output/example_binary.SAIGE.bgen.txt \
  --numLinesOutput=1000 \
  --IsOutputAFinCaseCtrl=TRUE
```
* --bgenFile Path to bgen file.
* --bgenFileIndex Path to the .bgi file (index of the bgen file)
* --sampleFile Path to the file that contains one column for IDs of samples in the dosage file
* --chrom chromosome of the markers in bgen. **Note** only one chromosome can be tested in each job.
* --minMAF Minimum minor allele frequency for markers to be tested
* --minMAC Minimum minor allele count for markers to be tested
* --GMMATmodelFile Path to the input file containing the glmm model, which is output from step 1
* --varianceRatioFile Path to the input file containing the variance ratio, which is output from the step 1
* --SAIGEOutputFile Path to the output file containing assoc test results
* --numLinesOutput Number of markers to be output to the file each time
* --IsOutputAFinCaseCtrl whether to output allele frequency in cases and controls for binary traits

For more detailed parameter list. You may run

step2_SPAtests.R --help


The screen output ends with the following text if the job above has been run successfully
**numPassMarker: 4950** indicates that 4950 markers that pass the filtering (--minMAF, --minMAC) have been tested  <br/>
![screen output](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/ScreenShot_Step2_SAIGE_log.png)


### Output file
A file with association test results
```
#To take a look at the file
head ./output/example_binary.SAIGE.bgen.txt
```
NOTE:
> Association results are with regard to Allele2.
> For binary traits, the header of the output file:

**CHR POS rsID SNPID Allele1 Allele2 AC_Allele2 AF_Allele2 imputationInfo N BETA SE Tstat p.value p.value.NA Is.SPA.converge varT varTstar**

* CHR: chromosome
* POS: genome position
* rsID: rs ID for variant (only output for bgen input)
* SNPID: variant ID
* Allele1: allele 1
* Allele2: allele 2
* AC_Allele2: allele count of allele 2
* AF_Allele2: allele frequency of allele 2
* imputationInfo: imputation info. If not in dosage/genotype input file, will output 1
* N: sample size
* BETA: effect size of allele 2
* SE: standard error of BETA
* Tstat: score statistic of allele 2
* p.value: p value (with SPA applied for binary traits)
* p.value.NA: p value when SPA is not applied (only for binary traits)
* Is.SPA.converge: whether SPA is converged or not (only for binary traits)
* varT: estimated variance of score statistic with sample relatedness incorporated
* varTstar: variance of score statistic without sample relatedness incorporated
* AF.Cases: allele frequency of allele 2 in cases (only for binary traits and if --IsOutputAFinCaseCtrl=TRUE)
* AF.Controls: allele frequency of allele 2 in controls (only for binary traits and if --IsOutputAFinCaseCtrl=TRUE)

## Generate QQ plots for association p-values
**We need to use R script for plotting, so please switch to the console in Rstutio**
![console_Rstudio](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/console_Rstudio.png)

The output results contain the p values with (p.value) and without (p.value.NA) SPA adjustment. Now, we generate QQ plots for Score tests with and without SPA. 

```
#Set the working directory in Rstudio console to the extdata folder. Please change the path if the extdata folder is not in your home directory on the cluster
setwd("~/extdata/") 
```

```

#read in the output file in the output folder in extdata
data = read.table("./output/example_binary.SAIGE.bgen.txt", header=T)

#function to generate a QQ plot
plot_qq<-function(pval,title)
{
	pval.ord<-pval[order(pval)]
	p.unif<-(1:length(pval))/length(pval)
	plot(-log10(p.unif),-log10(pval.ord),xlab="-log10(Expected p-values)",ylab="-log10(Observed p-values)",main=title,pch=16)
	abline(a=0,b=1)
}

par(mfrow=c(1,2))
plot_qq(data$p.value.NA,title="SAIGE without SPA")
plot_qq(data$p.value,title="SAIGE with SPA")
```

![QQ plot](https://github.com/weizhou0/ISGW_rare_SAIGE_hands_on/blob/main/img/output_SAIGE_plot.png)


<!--
Tstat_cond, p.value_cond, varT_cond, BETA_cond, SE_cond: summary stats for conditional analysis


### An example with a signal
* p.value in Step 2 for the marker is ~5.46 x 10^-7
```
##the phenotype has case-control ratio 1:9 for 1000 samples in 100 families.
step1_fitNULLGLMM.R     \
        --plinkFile=./input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.v2 \
        --phenoFile=./input/Prev_0.1_nfam_1000.pheno_positive_pheno.txt \
        --phenoCol=y \
        --covarColList=x1,x2 \
        --sampleIDColinphenoFile=IID \
        --traitType=binary        \
        --outputPrefix=./output/example_binary_positive_signal \
        --nThreads=1
step2_SPAtests.R        \
        --vcfFile=./input/nfam_1000_MAF0.2_nMarker1_nseed200.vcf.gz \
        --vcfFileIndex=./input/nfam_1000_MAF0.2_nMarker1_nseed200.vcf.gz.tbi \
        --vcfField=GT \
        --chrom=1 \
        --minMAF=0.0001 \
        --minMAC=1 \
        --GMMATmodelFile=./output/example_binary_positive_signal.rda \
        --varianceRatioFile=./output/example_binary_positive_signal.varianceRatio.txt \
        --SAIGEOutputFile=./output/example_binary_positive_signal.assoc.step2.txt \
        --numLinesOutput=2 \
        --IsOutputAFinCaseCtrl=TRUE
## take a look at the output association results
less -S ./output/example_binary_positive_signal.assoc.step2.txt
#p.value = 5.46 x 10^-7, p.value.NA = 1.98x 10^-7 (without SPA to account for unbalanced case-control ratio)
```
-->

### Other useful options and notes
* --condition = genetic marker ids (**chr:pos_ref/alt for vcf/sav or marker id for bgen**) separated by comma, e.g.chr3:101651171_C/T,chr3:101651186_G/A, for conditional analysis.
* --minMAC, --minMAF Minimum minor allele frequency and Minimum minor allele count for markers to be tested. The higher threshold between minMAC and minMAF will be used
* --minInfo Minimum imputation score for imputed markers to be tested
* Conditional analysis based summary stats can be performed (--condition) in Step 2 with dosage/genotype input file formats VCF, BGEN and SAV.
* To query and test a subset of markers
* * both variant IDs and range of chromosome positions can be specified for BGEN input (--idstoExcludeFile, --idstoIncludeFile, --rangestoExcludeFile, --rangestoIncludeFile)
* * range chromosome positions can be specified for VCF/SAV input (--chrom, --start, --end).
* For VCF/SAV input, --chrom MUST be specified and the string needs to be exactly the same as in the VCF/SAV, such as "01" or "chr1".  
* For VCF/SAV input, --vcfField=DS to test dosages and  --vcfField=GT to test genotypes
* To drop samples with missing genotypes/dosages, --IsDropMissingDosages=TRUE, if FALSE, missing genotypes/dosages will be mean imputed.
* sampleFile is used specify a file with sample IDs for BGEN file. Please **DO NOT** include a header in the file.
SAIGE versions >= 0.38 do not need sampleFile if VCF files are used
## Useful options specifically for binary phenotypes

* --IsOutputAFinCaseCtrl=TRUE can be specified to output allele frequencies in cases and controls
* --IsOutputNinCaseCtrl=TRUE can be specified to output sample sizes of cases and controls for each marker
* --IsOutputHetHomCountsinCaseCtrl=TRUE can be specified to output heterozygous and homozygous counts in cases and controls

