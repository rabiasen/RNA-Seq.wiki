
![image](https://github.com/rabiasen/RNA-Seq/assets/58332251/0b645d67-dcda-4047-97a8-3007fa3000ec)



## Quality control of fastq files:
cd $samples/rnaseqdata
fastqc *.fastq.gz

## TRIMMING
export FADAPTER="...."
export RADAPTER="...."
cutadapt -a $FADAPTER -A $RADAPTER -o R1.fastq.gz -p R2.fastq.gz 1.fq.gz 2.fq.gz  -j 8 -m 32  

Define environment variable named FADAPTER and RADAPTER
 Linked adapters (combined 5’ and 3’ adapter)
 paired end samples are named as: R1.fastq.gz and R2.fastq.gz
-a -j: number of avaible cores -m:minimum length for reads to be kept after trimming.

## Quality control after trimming
fastqc *.fastq.gz


Perform alignments with STAR to the genome and transcriptome. 
manual: https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf

making the output directory for our alignment results.
echo $RNA_ALIGN_DIR
mkdir -p $RNA_ALIGN_DIR
cd $RNA_ALIGN_DIR

## STAR Alignmet
To create indexed genome file;
STAR --runThreadN 8 --runMode genomeGenerate --genomeDir {genomeIndexDir} --genomeFastaFiles {fasta file} --sjdbGTFfile {reference gtf file} --sjdbOverhang 149

##Alignment of Trimmed Reads Using STAR:    
      STAR \
    --runMode alignReads \
    --genomeDir ${genomeIndexDir} \
    --runThreadN 8  \
    --readFilesIn ${fastq1File} ${fastq2File} \
    --outFileNamePrefix ${outputName} \
    --outSAMtype BAM SortedByCoordinate \     
    --outSAMmapqUnique 60 \
    --outSAMunmapped Within KeepPairs \
    --readFilesCommand zcat 

## Quantifying read counts and assessing gene or feature expression levels based on genomic annotation

featureCounts \
      -t exon \
      -g gene_id \
      --primary \
      -a references {gtfFile} \
      -o counts/ *.featureCounts \
       bam/ *.sorted.bam


