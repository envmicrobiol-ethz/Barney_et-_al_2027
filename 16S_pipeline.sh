#!/bin/bash
# This script processes raw 16S amplicon sequencing data, including quality control, merging, filtering, and taxonomic classification.

# Define project directories (defaults to current working directory if submitted from project root)
PROJECT_DIR="${SLURM_SUBMIT_DIR:-.}"
RAW_DIR="$PROJECT_DIR/1_raw"
PROC_DIR="$PROJECT_DIR/2_processed_updated"

# Databases & Reference paths
DB_DIR="/path/to/your/databases"
PHIX="$DB_DIR/ecoli_phix/phix"
TAX="$DB_DIR/silva_138_sintax/SILVA138_RESCRIPt.fasta"

# Software & Conda paths
CONDA_BASE="/path/to/miniconda3"

# Primers
primerF="GTGCCAGCMGCCGCGGTAA" 
primerR="GGACTACHVGGGTWTCTAAT"

# CPUs
T="8"

# Ensure output and log directories exist
mkdir -p "$PROC_DIR" logs
cd "$RAW_DIR"

# Clean and unpack raw data
parallel -j $T 'gunzip -k {}' ::: */*.fastq.gz
parallel -j $T "awk '{if (NR%4==1) {sub(\"_1.fastq\",\"\",FILENAME); sub(\"_2.fastq\",\"\",FILENAME); sub(\".*/\",\"\",FILENAME); print \$1 \";sample=\" FILENAME \";\"} else {print \$0}}' {} > {}.tmp; mv {}.tmp {}" ::: */*.fastq
cat */*_1.fastq > "$PROC_DIR/1.all.raw.R1.fastq"
cat */*_2.fastq > "$PROC_DIR/1.all.raw.R2.fastq"
rm */*.fastq
cd "$PROC_DIR"

# Quality control
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate fastqc_0.12.1
fastqc -t $T 1.all.raw.R1.fastq # QC on R1
fastqc -t $T 1.all.raw.R2.fastq # QC on R2
conda deactivate

module load stack/.2024-06-silent gcc/12.2.0 vsearch/2.22.1
vsearch --fastq_eestats 1.all.raw.R1.fastq --output 1.all.raw.R1.eestats.txt # quality stats R1
vsearch --fastq_eestats 1.all.raw.R2.fastq --output 1.all.raw.R2.eestats.txt # quality stats R2

#Filter and ASV (and OTU) delineation
module load stack/.2024-06-silent gcc/12.2.0 bowtie2/2.5.1-u2j3omo
bowtie2 -x $PHIX -1 1.all.raw.R1.fastq -2 1.all.raw.R2.fastq --un-conc all.nophix --fast -p $T > /dev/null # remove phix
mv all.1.nophix 2.all.nophix.R1.fastq & mv all.2.nophix 2.all.nophix.R2.fastq 

source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate cutadapt_4.9
cutadapt -j $T -g $primerF -G $primerR -e 0.15 -m 1 -o 3.all.trim.R1.fastq -p 3.all.trim.R2.fastq 2.all.nophix.R1.fastq 2.all.nophix.R2.fastq # trim primers
conda deactivate

module load stack/.2024-06-silent gcc/12.2.0 vsearch/2.22.1
vsearch --fastq_mergepairs 3.all.trim.R1.fastq --reverse 3.all.trim.R2.fastq --fastqout 4.all.merge.notrim.fastq --fastaout 4.all.merge.notrim.fasta --fastq_truncqual 5 --fastq_allowmergestagger --fastq_minovlen 20 --threads $T # merge PE reads (notrim)
vsearch --fastq_mergepairs 3.all.trim.R1.fastq --reverse 3.all.trim.R2.fastq --fastqout 4.all.merge.fastq --fastaout 4.all.merge.fasta --fastq_truncqual 5 --fastq_allowmergestagger --fastq_minovlen 20 --fastq_minmergelen 250 --threads $T # merge PE reads

vsearch --fastq_eestats 4.all.merge.notrim.fastq --output 4.all.merge.notrim.eestats.txt # quality stats
vsearch --fastq_eestats 4.all.merge.fastq --output 4.all.merge.eestats.txt # quality stats
vsearch --fastq_filter 4.all.merge.fastq --fastaout 5.all.eefilter.fasta --fastq_maxee 2 --threads $T # filtering
vsearch --derep_fulllength 5.all.eefilter.fasta --sizeout --relabel Uniq --output 6.all.uniq.fasta # dereplicate
vsearch --cluster_unoise 6.all.uniq.fasta --centroids 6.all.ASV.fasta --uc 6.all.ASV.uc --relabel ASV --sizeorder --sizein --sizeout --minsize 4 --threads $T # delineate ASVs
vsearch --uchime3_denovo 6.all.ASV.fasta --nonchimeras 7.all.ASV_nochim.fasta --uchimeout 7.all.ASV_nochim.txt --uchimealns 7.all.ASV_chimaln.txt --abskew 16 --sizein --sizeout # remove chimeras

#Metaxa and sorting
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate metaxa_2.2.3
metaxa2_x -i 7.all.ASV_nochim.fasta -o 8.all.ASV_metaxa --allow_reorder F --graphical F --truncate F --complement F --cpu $T # verify target
conda deactivate
awk -i inplace -F "|" '{print $1}' 8.all.ASV_metaxa.extraction.fasta # reformat metaxa file
module load stack/2024-06 gcc/12.2.0 seqkit/0.10.1
seqkit sort -N -w 80 8.all.ASV_metaxa.extraction.fasta -o 8.all.ASV_metaxa.fasta # re-sort sequences

# Clustering and mapping
module load stack/.2024-06-silent gcc/12.2.0 vsearch/2.22.1
vsearch --cluster_size 8.all.ASV_metaxa.fasta --centroids 8.all.OTU_metaxa.fasta --uc 8.all.OTU_metaxa.uc --id 0.97 --relabel OTU --sizeorder --sizein --sizeout --threads $T 

# Reformat files
awk -i inplace -F ";size" '{print $1}' 8.all.ASV_metaxa.fasta 
awk -i inplace -F ";size" '{print $1}' 8.all.OTU_metaxa.fasta 

# Mapping
vsearch --usearch_global 4.all.merge.fasta --db 8.all.ASV_metaxa.fasta --id 0.97 --maxhits 10 --maxaccepts 20 --maxrejects 0 --uc 9.all.ASV_map.uc --matched 9.all.ASV_map.fasta --otutabout 9.all.ASV_map.txt --threads $T 
vsearch --usearch_global 4.all.merge.fasta --db 8.all.OTU_metaxa.fasta --id 0.97 --maxhits 10 --maxaccepts 20 --maxrejects 0 --uc 9.all.OTU_map.uc --matched 9.all.OTU_map.fasta --otutabout 9.all.OTU_map.txt --threads $T 
sort -n -k1.4 -o 9.all.ASV_map.txt 9.all.ASV_map.txt 
sort -n -k1.4 -o 9.all.OTU_map.txt 9.all.OTU_map.txt 

# Taxomonic classification - remove downstream
module load stack/.2024-06-silent gcc/12.2.0 vsearch/2.22.1
vsearch --sintax 8.all.ASV_metaxa.fasta --db $TAX --tabbedout 9.all.ASV_tax.sintax.txt --sintax_cutoff 0.8 --strand plus --threads $T 
vsearch --sintax 8.all.OTU_metaxa.fasta --db $TAX --tabbedout 9.all.OTU_tax.sintax.txt --sintax_cutoff 0.8 --strand plus --threads $T 
cat 9.all.ASV_tax.sintax.txt | sort -n -k1.4 | awk '{print $1 "\t" $4}' | sed 's/,/\t/g' | sed '1 i\ASV\tdomain\tphylum\tclass\torder\tfamily\tgenus\tspecies' > 9.all.ASV_tax.sintax.rf.txt 
cat 9.all.OTU_tax.sintax.txt | sort -n -k1.4 | awk '{print $1 "\t" $4}' | sed 's/,/\t/g' | sed '1 i\OTU\tdomain\tphylum\tclass\torder\tfamily\tgenus\tspecies' > 9.all.OTU_tax.sintax.rf.txt 

vsearch --usearch_global 8.all.ASV_metaxa.fasta --db $TAX --id 0.97 --maxaccepts 20 --uc_allhits --uc 9.all.ASV_tax.lca.uc --lca_cutoff 0.9 --lcaout 9.all.ASV_tax.lca.txt --threads $T 
vsearch --usearch_global 8.all.OTU_metaxa.fasta --db $TAX --id 0.97 --maxaccepts 20 --uc_allhits --uc 9.all.OTU_tax.lca.uc --lca_cutoff 0.9 --lcaout 9.all.OTU_tax.lca.txt --threads $T 
cat 9.all.ASV_tax.lca.txt | sort -n -k1.4 | sed 's/,/\t/g' | sed '1 i\ASV\tdomain\tphylum\tclass\torder\tfamily\tgenus\tspecies' > 9.all.ASV_tax.lca.rf.txt 
cat 9.all.OTU_tax.lca.txt | sort -n -k1.4 | sed 's/,/\t/g' | sed '1 i\OTU\tdomain\tphylum\tclass\torder\tfamily\tgenus\tspecies' > 9.all.OTU_tax.lca.rf.txt 

#Final qc and clean up
module load stack/2024-06 gcc/12.2.0 seqkit/0.10.1
seqkit stats 8.all.ASV_metaxa.fasta 8.all.OTU_metaxa.fasta 