# Microbial-Output-and-Unified-Transcriptomic-HUMAnn-nalysis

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

conda create -n metaphlan_env
  

```
These are the software versions used in this pipeline at the time of making it:

+ Kneaddata XXXXX https://github.com/biobakery/kneaddata
+ Ribodetector XXXXX https://github.com/hzi-bifo/RiboDetector
+ fastQC XXXX
+ multiqc XXXXX
+ cutadapt XXXX
+ bowtie2 XXXX
+ trimmomatic XXXX
+ pigz XXXX
+ 

## Databases

### Kneaddata database

Kneaddata needs a database to align the sequences to. This is how to set it up:

```
conda activate kneaddata
kneaddata_database --download human_genome bowtie2 /home/alexarredondo/Documents/Software/KneadData/HumanDB
```
The pipeline is set to work with that folder as reference for the database. Change it according to your needs. 






Now let's do the same with the Uniprot database:

```
conda activate orf_annot
mkdir -p /media/ordinador2/MAGATZEM/db_phages/blast/uniprot_refprot_sprot/raw
cd /media/ordinador2/MAGATZEM/db_phages/blast/uniprot_refprot_sprot/raw
wget -c https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
gunzip -c uniprot_sprot.fasta.gz > uniprot_sprot.fasta

makeblastdb \
  -in uniprot_sprot.fasta \
  -dbtype prot \
  -parse_seqids \
  -out uniprot_sprot
conda deactivate
```

### HHpred databases

We will be working with 4 databases here: PHROG, ECOD_F70, pdb70 and UniprotViral. Let's go through them, starting with PHROG.
Note: the --no-check-certificate is needed to download the databases, check with your IT department if they are ok with it. 
```
conda activate hhpred_env
wget -c https://phrogs.lmge.uca.fr/downloads_from_website/MSA_phrogs.tar.gz --no-check-certificate
wget -c wget -c https://phrogs.lmge.uca.fr/downloads_from_website/phrog_annot_v2.tsv --no-check-certificate
tar -xvzf MSA_phrogs.tar.gz 
mkdir -p A3M
for f in MSA_Phrogs_M50_FASTA/*.fma; do
    base=$(basename "$f" .fma)
    echo "[A3M] $base"
    reformat.pl fas a3m "$f" "A3M/${base}.a3m"
done
ffindex_build -as PHROGs_v4_a3m.ffdata PHROGs_v4_a3m.ffindex A3M
ffindex_apply \
  PHROGs_v4_a3m.ffdata PHROGs_v4_a3m.ffindex \
  -i PHROGs_v4_hhm.ffindex \
  -d PHROGs_v4_hhm.ffdata \
  -- hhmake -i stdin -o stdout -v 0

CS219_LIB=$(find "$CONDA_PREFIX" -name cs219.lib | head -n 1)

cstranslate \
  -i PHROGs_v4_a3m \
  -A "$CS219_LIB" \
  -o PHROGs_v4_cs219 \
  -f \
  -I a3m
conda deactivate
```
Now we have to prepare a table that adds a biological meaning to the id's:

```
awk -F'\t' 'BEGIN{OFS="\t"} NR>1 {print $1,$3,$4}' \
/media/alexarredondo/MAGATZEM/db_phages/hhsuite/PHROG/phrog_annot_v2.tsv \
> /media/alexarredondo/MAGATZEM/db_phages/hhsuite/PHROG/phrog_id_to_desc.tsv
```

Let's continue with ECOD_F70:

```
conda activate hhpred_env
mkdir -p /media/alexarredondo/MAGATZEM/db_phages/hhsuite/ECOD
wget -c http://prodata.swmed.edu/ecod/distributions/ecod.latest.F70.fasta.txt
wget -c http://prodata.swmed.edu/ecod/distributions/ecod.latest.domains.txt
cp ecod.latest.F70.fasta.txt ECOD_F70.fasta

mkdir -p A3M

awk -v outdir="A3M" -v maxlen=20000 '
BEGIN {
    RS=">"
    ORS=""
    print "ecod_id\toriginal_header\tlength" > "ecod_id_mapping.tsv"
}
NR > 1 {
    n = split($0, lines, "\n")
    header = lines[1]

    seq = ""
    for (i = 2; i <= n; i++) {
        gsub(/[ \t\r]/, "", lines[i])
        seq = seq lines[i]
    }

    if (length(seq) == 0) {
        next
    }

    if (length(seq) > maxlen) {
        next
    }

    count++
    id = sprintf("ecod_%09d", count)

    file = outdir "/" id ".a3m"

    print ">" id "\n" seq "\n" > file
    close(file)

    gsub(/\t/, " ", header)
    gsub(/\r/, "", header)
    print id "\t" header "\t" length(seq) >> "ecod_id_mapping.tsv"
}
' ECOD_F70.fasta

ffindex_build -as ECOD_F70_20230309_a3m.ffdata ECOD_F70_20230309_a3m.ffindex A3M

rm -f ECOD_F70_20230309_hhm.ffdata
rm -f ECOD_F70_20230309_hhm.ffindex

ffindex_apply \
  ECOD_F70_20230309_a3m.ffdata ECOD_F70_20230309_a3m.ffindex \
  -i ECOD_F70_20230309_hhm.ffindex \
  -d ECOD_F70_20230309_hhm.ffdata \
  -- hhmake -i stdin -o stdout -v 0 \
  > ffindex_apply.stdout.log \
  2> failed_hhmake.log


CS219_LIB=$(find "$CONDA_PREFIX" -name cs219.lib | head -n 1)
echo "$CS219_LIB"

cstranslate \
  -i ECOD_F70_20230309_a3m \
  -A "$CS219_LIB" \
  -o ECOD_F70_20230309_cs219 \
  -f \
  -I a3m
conda deactivate
```
As before, let's prepare a table to translate the id's:

```
rm -f ecod_id_mapping.tsv
rm -f ecod_id_to_desc.tsv

awk '
BEGIN {
    OFS="\t"
    maxlen=20000
    print "ecod_id", "original_header", "length" > "ecod_id_mapping.tsv"
}

/^>/ {
    if (seq != "") {
        if (length(seq) <= maxlen) {
            count++
            id = sprintf("ecod_%09d", count)

            gsub(/\t/, " ", header)
            gsub(/\r/, "", header)

            print id, header, length(seq) >> "ecod_id_mapping.tsv"
        }
    }

    header = substr($0, 2)
    seq = ""
    next
}

{
    gsub(/[ \t\r]/, "", $0)
    seq = seq $0
}

END {
    if (seq != "") {
        if (length(seq) <= maxlen) {
            count++
            id = sprintf("ecod_%09d", count)

            gsub(/\t/, " ", header)
            gsub(/\r/, "", header)

            print id, header, length(seq) >> "ecod_id_mapping.tsv"
        }
    }
}
' ECOD_F70.fasta
``
```
```
cut -f1,2 ecod_id_mapping.tsv > ecod_id_to_desc.tsv
wget -c http://prodata.swmed.edu/ecod/distributions/ecod.latest.hierarchy.txt
awk -F'\t' '
BEGIN {
    OFS="\t"
    print "ecod_id","uid","domain_id","classification","range","length"
}
NR > 1 {
    split($2, a, "|")
    print $1, a[1], a[2], a[3], a[4], $3
}
' ecod_id_mapping.tsv > ecod_id_mapping.expanded.tsv

awk -F'\t' '
BEGIN {
    OFS="\t"
}

FNR == NR {
    level=$1
    hid=$2
    name=$3
    count=$5

    if (name == "") {
        name="NA"
    }

    hlevel[hid]=level
    hname[hid]=name
    hcount[hid]=count

    next
}

FNR == 1 {
    print "ecod_id","description"
    next
}

{
    ecod_id=$1
    uid=$2
    domain_id=$3
    class_id=$4
    range=$5
    len=$6

    n = split(class_id, p, ".")

    lineage=""
    prefix=""

    for (i=1; i<=n; i++) {
        if (i == 1) {
            prefix=p[i]
        } else {
            prefix=prefix "." p[i]
        }

        if (prefix in hname) {
            item=hlevel[prefix] ":" hname[prefix]
        } else {
            item="level" i ":NA"
        }

        lineage = lineage (lineage == "" ? item : " > " item)
    }

    full_level = (class_id in hlevel ? hlevel[class_id] : "NA")
    full_name  = (class_id in hname  ? hname[class_id]  : "NA")

    desc = "ECOD domain " domain_id \
           "; UID=" uid \
           "; class=" class_id \
           "; range=" range \
           "; length=" len \
           "; full_level=" full_level \
           "; full_name=" full_name \
           "; lineage=" lineage

    print ecod_id, desc
}
' ecod.latest.hierarchy.txt ecod_id_mapping.expanded.tsv \
> ecod_id_to_desc.tsv
```

Let's continue with UniprotViral:

```
conda activate hhpred_env
mkdir -p /media/alexarredondo/MAGATZEM/db_phages/hhsuite/UniProt_SwissProt_viral70
cd /media/alexarredondo/MAGATZEM/db_phages/hhsuite/UniProt_SwissProt_viral70

wget -O swissprot_viral.fasta.gz \
"https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28reviewed%3Atrue%29%20AND%20%28taxonomy_id%3A10239%29"
gunzip -f swissprot_viral.fasta.gz

mkdir -p tmp_mmseqs

mmseqs easy-cluster \
  swissprot_viral.fasta \
  swissprot_viral70 \
  tmp_mmseqs \
  --min-seq-id 0.7 \
  -c 0.8 \
  --threads 24

rm -rf A3M
mkdir -p A3M

rm -f swissprot_viral70_id_mapping.tsv

awk -v outdir="A3M" '
BEGIN {
    RS=">"
    ORS=""
    print "internal_id\toriginal_header\tlength" > "swissprot_viral70_id_mapping.tsv"
}
NR > 1 {
    n = split($0, lines, "\n")
    header = lines[1]

    seq = ""
    for (i = 2; i <= n; i++) {
        gsub(/[ \t\r]/, "", lines[i])
        seq = seq lines[i]
    }

    if (length(seq) == 0) {
        next
    }

    count++
    id = sprintf("spviral_%09d", count)

    file = outdir "/" id ".a3m"

    print ">" id "\n" seq "\n" > file
    close(file)

    gsub(/\t/, " ", header)
    gsub(/\r/, "", header)
    print id "\t" header "\t" length(seq) >> "swissprot_viral70_id_mapping.tsv"
}
' swissprot_viral70_rep_seq.fasta

ffindex_build -as \
  UniProt-SwissProt-viral70_3_Nov_2021_a3m.ffdata \
  UniProt-SwissProt-viral70_3_Nov_2021_a3m.ffindex \
  A3M

rm -f UniProt-SwissProt-viral70_3_Nov_2021_hhm.ffdata
rm -f UniProt-SwissProt-viral70_3_Nov_2021_hhm.ffindex

ffindex_apply \
  UniProt-SwissProt-viral70_3_Nov_2021_a3m.ffdata \
  UniProt-SwissProt-viral70_3_Nov_2021_a3m.ffindex \
  -i UniProt-SwissProt-viral70_3_Nov_2021_hhm.ffindex \
  -d UniProt-SwissProt-viral70_3_Nov_2021_hhm.ffdata \
  -- hhmake -i stdin -o stdout -v 0 \
  > ffindex_apply.stdout.log \
  2> failed_hhmake.log

rm -f UniProt-SwissProt-viral70_3_Nov_2021_cs219.ffdata
rm -f UniProt-SwissProt-viral70_3_Nov_2021_cs219.ffindex

CS219_LIB=$(find "$CONDA_PREFIX" -name cs219.lib | head -n 1)
echo "$CS219_LIB"

cstranslate \
  -i UniProt-SwissProt-viral70_3_Nov_2021_a3m \
  -A "$CS219_LIB" \
  -o UniProt-SwissProt-viral70_3_Nov_2021_cs219 \
  -f \
  -I a3m
conda deactivate
```
As before, prepare the id table:
```
cd /media/alexarredondo/MAGATZEM/db_phages/hhsuite/UniProt_SwissProt_viral70

rm -f swissprot_viral70_id_mapping.tsv
rm -f spviral_id_to_desc.tsv

awk '
BEGIN {
    OFS="\t"
    print "internal_id", "original_header", "length" > "swissprot_viral70_id_mapping.tsv"
}

/^>/ {
    if (seq != "") {
        count++
        id = sprintf("spviral_%09d", count)
        gsub(/\t/, " ", header)
        gsub(/\r/, "", header)
        print id, header, length(seq) >> "swissprot_viral70_id_mapping.tsv"
    }

    header = substr($0, 2)
    seq = ""
    next
}

{
    gsub(/[ \t\r]/, "", $0)
    seq = seq $0
}

END {
    if (seq != "") {
        count++
        id = sprintf("spviral_%09d", count)
        gsub(/\t/, " ", header)
        gsub(/\r/, "", header)
        print id, header, length(seq) >> "swissprot_viral70_id_mapping.tsv"
    }
}
' swissprot_viral70_rep_seq.fasta

cut -f1,2 swissprot_viral70_id_mapping.tsv > spviral_id_to_desc.tsv
```
Finally, let's prepare the pdb70 database:
```
wget https://wwwuser.gwdguser.de/~compbiol/data/hhsuite/databases/hhsuite_dbs/pdb70_from_mmcif_latest.tar.gz
tar -xvzf pdb70_from_mmcif_latest.tar.gz
```
Yes, this one was easy. 

# Usage

Follow these instructions:

+ Place your .faa files and the main_script.sh and parse_hhr_with_descriptions.sh files in the same folder.
+ Make sure that your headers do not contain any spaces or forbidden symbols (|, /, \, ?, !, ...).
+ Run the main_script.sh
+ Wait and enjoy the results

There are 3 main files you should look for after completing the task:

+ *_blastp_combined.tsv
+ *_phageRBP.tsv
+ *_hhpred_parsed.tsv

Other files are also generated in order to further explore the results of the analysis or to have a look at isolated data. 


