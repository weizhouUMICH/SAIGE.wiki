## Login to one of the four vultr servers

```command line

```

## SAIGE contains two steps
![2 steps in SAIGE](https://github.com/weizhouUMICH/img/blob/master/SAIGE2step.png)

## Examining SAIGE Input files

Go to the folder for input files
```command line
cd ~/SAIGE-hands-on/extdata/input
```
#### Step 1
1. Genotype file (for contructing the genetic relationship matrix)
You can use plinkFile to specify the genotype file.
SAIGE takes the PLINK binary file for the genotypes and assumes the file prefix is the same one for .bed, .bim. and .fam
```
plinkforGRM_1000samples_10kMarkers.bed
plinkforGRM_1000samples_10kMarkers.bim
plinkforGRM_1000samples_10kMarkers.fam
```
2. Phenotype file
We use phenoFile to specify the phenotype file, use phenoCol to specify the column name for the phentoype (e.g. y), use sampleIDColinphenoFile to specify the column name for the sample ids (e.g. IID), use covarColList to specify the column names for covariates (e.g. c("x1","x2"))
Note: Current version of SAIGE does not support categorical covariates that have more than two categories

```
less -S pheno_1000samples.txt
```
#### Step 2
1. Dosage file
SAIGE can take in several different formats for dosages: plain text (gzipped file is supported), VCF, BCF and [BGEN](http://www.well.ox.ac.uk/~gav/bgen_format/bgen_format_v1.2.html), and [SAV](https://github.com/statgen/savvy).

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

2 . Sample file
This file contains one column for sample IDs corresponding to the sample order in the dosage file. No header is included. 
The option was originally for BGEN file that does not contain sample information. We will remove this argument for VCF, BCF and SAV in a later version of SAIGE. 
```
less -S sampleIDindosage.txt
```

3. Model file from step 1
4. Variance ratio file from step 1
