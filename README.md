# Microbial-Output-and-Unified-Transcriptomic-HUMAnn-analysis

Pipeline to obtain a transcriptomic output from RNAseq metagenomic sequencing

# Installing

IMPORTANT: all the file routes in these instructions should be adapted to the ones in your computer. This pipeline has been installed and tested on Ubuntu 24.04.4 LTS, in a machine with 2 Intel Xeon Gold 6258R and 128 gb of DDR4 RAM. 

## Packages 

We are going to need some packages to perform the analyses. The following instructions should cover it. Of course, if you already have conda environments with the software needed, modify the code at your convenience so it matches your paths. 

```
conda install -c bioconda fastqc

conda create -n multiqc_env \
  install bioconda::multiqc \

conda create -n cutadapt_env \
  install bioconda::cutadapt

conda create -n kneaddata  -y \
  kneaddata \
  bowtie2 \
  trimmomatic \
  fastqc \
  pigz 

conda install bioconda::seqkit

conda create -n ribodetector python=3.10

conda create -n metaphlan_env \
  -c conda-forge -c bioconda \
  python=3.10 \
  metaphlan=4.1.1 \
  samtools \
  -y

conda create -n humann_env
conda activate humann_env
pip install humann 


```
These are the software versions used in this pipeline at the time of making it:

+ Kneaddata 0.12.3 https://github.com/biobakery/kneaddata
+ Ribodetector 0.3.3 https://github.com/hzi-bifo/RiboDetector
+ fastQC 0.12.1 https://github.com/s-andrews/fastqc
+ multiqc 1.28 https://github.com/multiqc/multiqc
+ cutadapt 2.6 https://github.com/marcelm/cutadapt/
+ bowtie2 2.5.5 https://github.com/benlangmead/bowtie2
+ trimmomatic 0.33 https://github.com/usadellab/trimmomatic
+ pigz 2.8 https://github.com/madler/pigz
+ MetaPlhAn 4.2.4 https://github.com/biobakery/metaphlan
+ HUMAnN 3.9 https://github.com/biobakery/humann

## Databases

### Kneaddata database

Kneaddata needs a database to align the sequences to. This is how to set it up:

```
conda activate kneaddata
kneaddata_database --download human_genome bowtie2 /home/alexarredondo/Documents/Software/KneadData/HumanDB
conda deactivate
```
The pipeline is set to work with that folder as reference for the database. Change it according to your needs. 

### MetaPlhAn database

The combined used of MetaPhlAn and HUMAnN requires for databases that are compatible between them. At the moment of preparing this pipeline, the latest version compatible is mpa_vJun23_CHOCOPhlAnSGB_202403

```
conda activate metaphlan_env
metaphlan --install \
  --db_dir /home/alexarredondo/Documents/Software/db_metaphlan_old \
  --index mpa_vJun23_CHOCOPhlAnSGB_202403
conda deactivate
```
As with the kneaddata's database, please use your own folder for the database and change the code accordingly. 

# Usage

Follow these instructions:

+ Place your .fastq and code.sh files in the same folder.
+ Make sure that the sample names do not contain any spaces or forbidden symbols (|, /, \, ?, !, ...).
+ Run the code.sh file.
+ Wait and enjoy the results.

FALTA ACABAR 

There are 3 main files you should look for after completing the task:

+ *_blastp_combined.tsv
+ *_phageRBP.tsv
+ *_hhpred_parsed.tsv

Other files are also generated in order to further explore the results of the analysis or to have a look at isolated data. 

The file "script_R.Rmd" can be used as a guide to analyze the results obtained from HUMAnN. 


