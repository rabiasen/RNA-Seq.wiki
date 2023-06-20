Perform alignments with STAR to the genome and transcriptome. 
manual: https://github.com/alexdobin/STAR/blob/master/doc/STARmanual.pdf

making the output directory for our alignment results.
echo $RNA_ALIGN_DIR
mkdir -p $RNA_ALIGN_DIR
cd $RNA_ALIGN_DIR

To create indexed genome file;
STAR --runThreadN 8 --runMode genomeGenerate --genomeDir {genomeIndexDir} --genomeFastaFiles {fasta file} --sjdbGTFfile {reference gtf file} --sjdbOverhang 149

# /home/bioinformatics/software/STAR/STAR-2.7.3a/bin/STAR \
    --runMode alignReads \
    --genomeDir ${genomeIndexDir} \
    --runThreadN 8  \
    --readFilesIn ${fastq1File} ${fastq2File} \
    --outFileNamePrefix ${outputName} \
    --outSAMtype BAM SortedByCoordinate \     
    --outSAMmapqUnique 60 \
    --outSAMunmapped Within KeepPairs \
    --readFilesCommand zcat 

Quantifying read counts and assessing gene or feature expression levels based on genomic annotation

featureCounts \
      -t exon \
      -g gene_id \
      --primary \
      -a references {gtfFile} \
      -o counts/ *.featureCounts \
       bam/ *.sorted.bam
