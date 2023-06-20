
![image](https://github.com/rabiasen/RNA-Seq/assets/58332251/0b645d67-dcda-4047-97a8-3007fa3000ec)



Quality control of fastq files:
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

#Quality control after trimming
fastqc *.fastq.gz