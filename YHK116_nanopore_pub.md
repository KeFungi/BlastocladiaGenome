# metadata
Genome list, accessions, file paths and sets: metadata/genome_machine.csv  
Mitogenome sources: metadata/mito_sources.csv
Nanopore data: 20231108_1805_MN42689_FAW09150_a44777db, 20231129_1440_MN42689_APK863_7c5e2bc3
Illumina data: 10539-YK
EFL references: metadata/efl_references.csv  
Marker definitions: metadata/marker_definitions_full.csv  
18S accession tables: metadata/mbio.01313-23-s0005.csv, metadata/porter2011_18S.acc  

# basecall
## basecall models for R10.4.1 flowcell + V14 chemistry
```bash
dorado download --model dna_r10.4.1_e8.2_400bps_sup@v4.2.0 #simplex model
```

### Sample
barcode13: YHK116 (Blastocladia pringsheimii)
barcode14: JEL0705 (Harpochytrium sp.)
### basecall
```bash
# basecall
mkdir 20231108_1805_MN42689_FAW09150_a44777db/basecall/
dorado basecaller dna_r10.4.1_e8.2_400bps_sup@v4.2.0 20231108_1805_MN42689_FAW09150_a44777db/pod5/ > 20231108_1805_MN42689_FAW09150_a44777db/basecall/simplex.bam # ~1GB/hr

dorado demux --kit-name SQK-NBD114-24 --output-dir 20231108_1805_MN42689_FAW09150_a44777db/basecall/ 20231108_1805_MN42689_FAW09150_a44777db/basecall/simplex.bam #very fast

# number of bp
samtools view -b 20231108_1805_MN42689_FAW09150_a44777db/basecall/SQK-NBD114-24_barcode13.bam | samtools fasta - | grep -v '>' | tr -d '\n' | wc -m
samtools view -b 20231108_1805_MN42689_FAW09150_a44777db/basecall/SQK-NBD114-24_barcode14.bam | samtools fasta - | grep -v '>' | tr -d '\n' | wc -m
samtools view -b 20231108_1805_MN42689_FAW09150_a44777db/basecall/unclassified.bam | samtools fasta - | grep -v '>' | tr -d '\n' | wc -m
```

    barcode13:    2,102,673,006 (blasto)
    barcode14:       34,216,336 (harpo)
    unclassified:   356,549,849


## Flongle + SQK-LSK114 (ligation sequencing kit)
### Sample
### basecall
```bash
# basecall
mkdir 20231129_1440_MN42689_APK863_7c5e2bc3/basecall/
dorado basecaller dna_r10.4.1_e8.2_400bps_sup@v4.2.0 20231129_1440_MN42689_APK863_7c5e2bc3/pod5/ > 20231129_1440_MN42689_APK863_7c5e2bc3/basecall/simplex.bam # 207MB in 13 mins

# number of bp
samtools view -b 20231129_1440_MN42689_APK863_7c5e2bc3/basecall/simplex.bam| samtools fasta - | grep -v '>' | tr -d '\n' | wc -m
```

[M::bam2fq_mainloop] discarded 0 singletons
[M::bam2fq_mainloop] processed 32004 reads
207,559,198


# assembly: canu
make sure to check md5 of data before processing
note flye is bad for this genome

```bash
#combine reads
mkdir -p busco assembly reads

samtools fastq 20231108_1805_MN42689_FAW09150_a44777db/basecall/SQK-NBD114-24_barcode13.bam > reads/simplex1.fastq
samtools fastq 20231129_1440_MN42689_APK863_7c5e2bc3/basecall/simplex.bam > reads/simplex2.fastq

canu -p YHK116 -d canu genomeSize=30m -nanopore reads/*.fastq cnsMemory=4 useGrid=false

cp canu/YHK116.contigs.fasta assembly/YHK116.canu.fasta

stats.sh assembly/YHK116.canu.fasta

busco --download fungi_odb12

busco -c 32 -l fungi_odb12 -m geno --out_path busco -i assembly/YHK116.canu.fasta -o YHK116.canu

```

```bash
mkdir flye_corrected
flye --nano-cor canu/YHK116.correctedReads.fasta.gz --out-dir flye_corrected --genome-size 30m --threads 16

cp flye_corrected/assembly.fasta assembly/YHK116.flye_corrected.fasta
```

# long-read polish
```bash
mkdir -p medaka
cat reads/simplex1.fastq reads/simplex2.fastq > medaka/simplexall.fastq
medaka_consensus -t 8 -i medaka/simplexall.fastq -d assembly/YHK116.canu.fasta -o medaka

cp medaka/consensus.fasta assembly/YHK116.medaka.fasta

busco -c 8 -i assembly/YHK116.medaka.fasta -l fungi_odb12 -o YHK116.medaka -m geno --out_path busco

```

# merge haplotigs
```bash
samtools faidx assembly/YHK116.medaka.fasta

mkdir -p purge_dups
minimap2 -t 4 -x map-ont assembly/YHK116.medaka.fasta medaka/simplexall.fastq > purge_dups/nano.gz
cd purge_dups/

split_fa ../assembly/YHK116.medaka.fasta > pri_asm.split
minimap2 -xasm5 -DP pri_asm.split pri_asm.split | gzip -c - > pri_asm.split.self.paf.gz

pbcstat nano.gz
calcuts PB.stat > cutoffs
hist_plot.py -c cutoffs PB.stat PB.cov.png
purge_dups -2 -T cutoffs -c PB.base.cov pri_asm.split.self.paf.gz > dups.bed

get_seqs -e dups.bed ../assembly/YHK116.medaka.fasta

cd ../

cp purge_dups/purged.fa assembly/YHK116.purge_dups.fasta

busco -c 8 -i assembly/YHK116.purge_dups.fasta -l fungi_odb12 -o YHK116.purge_dups -m geno --out_path busco

```

# illumina data
```bash
mkdir illumina
ls 10539-YK/fastqs_10539-YK/10539-YK-1_CCTAAGAC-CTATTAAG_* | xargs -I % cp % illumina/

cutadapt -j 8 -q 15 -m 50 -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT -o illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R1_001.trim.fastq.gz -p illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R2_001.trim.fastq.gz illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R1_001.fastq.gz illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R2_001.fastq.gz
```

# nextpolish
```bash
mkdir -p nextpolish
cp assembly/YHK116.purge_dups.fasta nextpolish
ls illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_*_001.trim.fastq.gz  | xargs -I % echo '../'% > nextpolish/sgs.fofn
echo -e "job_type = local\ntask = best\ngenome = YHK116.purge_dups.fasta\nsgs_fofn = sgs.fofn\nworkdir = ./rundir_genome" > nextpolish/run.cfg

nextPolish nextpolish/run.cfg

seqkit seq -u nextpolish/rundir_genome/genome.nextpolish.fasta > assembly/YHK116.nextpolish.fasta
busco -c 8 -i assembly/YHK116.nextpolish.fasta -l fungi_odb12 -o YHK116.nextpolish -m geno --out_path busco

```
    ***** Results: *****
    C:78.3%[S:12.1%,D:66.2%],F:4.5%,M:17.2%,n:758      
    594 Complete BUSCOs (C)            
    92  Complete and single-copy BUSCOs (S)    
    502 Complete and duplicated BUSCOs (D)     
    34  Fragmented BUSCOs (F)              
    130 Missing BUSCOs (M)             
    758 Total BUSCO groups searched


# contamination screen
```bash
# BlobToolKit on the nextpolish assembly; db/blobtoolkit holds taxdump, nt and reference_proteomes
mkdir -p blobtoolkit/np/hits blobtoolkit/np/plots
bwa index assembly/YHK116.nextpolish.fasta
bwa mem -t 32 assembly/YHK116.nextpolish.fasta illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R1_001.trim.fastq.gz illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R2_001.trim.fastq.gz | samtools sort -@ 4 -m 2G -o blobtoolkit/np/YHK116.bam -
samtools index -c blobtoolkit/np/YHK116.bam

diamond blastx --query assembly/YHK116.nextpolish.fasta --db db/blobtoolkit/uniprot/reference_proteomes.dmnd --outfmt 6 qseqid staxids bitscore qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore --sensitive --max-target-seqs 1 --evalue 1e-25 --threads 36 > blobtoolkit/np/hits/YHK116.diamond.blastx.out

export BLASTDB=db/blobtoolkit/nt_full
blastn -task megablast -query assembly/YHK116.nextpolish.fasta -db db/blobtoolkit/nt_full/nt -outfmt '6 qseqid staxids bitscore std' -max_target_seqs 10 -max_hsps 1 -evalue 1e-25 -num_threads 36 > blobtoolkit/np/hits/YHK116.blastn.nt.out

# 945684 is the Blastocladia pringsheimii taxid
blobtools create --fasta assembly/YHK116.nextpolish.fasta --taxid 945684 --taxdump db/blobtoolkit/taxdump --key assembly.prefix=YHK116 --key assembly.alias=Blastocladia_pringsheimii_YHK116 blobtoolkit/np/YHK116
blobtools add --hits blobtoolkit/np/hits/YHK116.blastn.nt.out --hits blobtoolkit/np/hits/YHK116.diamond.blastx.out --taxrule bestsumorder --taxdump db/blobtoolkit/taxdump blobtoolkit/np/YHK116
blobtools add --cov blobtoolkit/np/YHK116.bam --threads 8 blobtoolkit/np/YHK116
blobtools add --busco blobtoolkit/np/YHK116.busco_full_table.tsv blobtoolkit/np/YHK116
blobtools filter --table blobtoolkit/np/YHK116.blobtable.tsv --table-fields gc,length,YHK116_cov,bestsumorder_phylum,bestsumorder_superkingdom blobtoolkit/np/YHK116
for v in blob cumulative snail; do
    for f in png svg; do
        blobtools view --plot --view $v --format $f --out blobtoolkit/np/plots blobtoolkit/np/YHK116
    done
done

# snail plot of the final assembly (Figure S2), length and BUSCO only
blobtools create --fasta assembly/YHK116.final.fasta blobtoolkit/final_snail
blobtools add --busco busco/summary/YHK116.final.full_table.tsv blobtoolkit/final_snail
for f in png svg; do
    blobtools view --plot --view snail --format $f --out blobtoolkit/final_snail_plots blobtoolkit/final_snail
done

# drop the three contaminant contigs
seqkit grep -v -n -p "tig00000317_1_np1212 3336" -p "tig00000320_1_np1212 5176" -p "tig00000294_1_np1212 6703" \
  assembly/YHK116.nextpolish.fasta > assembly/YHK116.decont.fasta
```

# RNA-seq data
```bash
mkdir -p RNAseq/reads RNAseq/quant RNAseq/fastQC RNAseq/trim_log

for f in 9817-YK/fastqs_9817-YK/*
do cp $f RNAseq/reads; done

for seq in $(tail -n +2 metadata/rnaseq_samples.csv | cut -d, -f1); do
    cutadapt -q 15 -m 50 -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT -o RNAseq/reads/${seq}_R1_001.trim.fastq.gz -p RNAseq/reads/${seq}_R2_001.trim.fastq.gz RNAseq/reads/${seq}_R1_001.fastq.gz RNAseq/reads/${seq}_R2_001.fastq.gz
done

#fastQC
for f in RNAseq/reads/*.fastq.gz
do fastqc -o RNAseq/fastQC/ $f; done
```

# funannotate
```bash
mkdir -p funannotate_genome funannotate_genome/transcriptome

funannotate clean -i assembly/YHK116.decont.fasta -o funannotate_genome/assembly.clean.fasta # no change
funannotate sort -i funannotate_genome/assembly.clean.fasta -o funannotate_genome/assembly.clean.sort.fasta
funannotate mask -i funannotate_genome/assembly.clean.sort.fasta -o funannotate_genome/assembly.clean.sort.masked.fasta
cp funannotate_genome/assembly.clean.sort.masked.fasta assembly/YHK116.final.fasta
mv funannotate-mask.log funannotate_genome

busco -c 8 -i assembly/YHK116.final.fasta -l fungi_odb12 -o YHK116.final -m geno --out_path busco

# limit to 20M reads
for f in RNAseq/reads/*.trim.fastq.gz; do
    seqkit sample -n 20000000 -2 -s 11 -o funannotate_genome/transcriptome/part.${f#RNAseq/reads/} $f
done

tsl=$(ls funannotate_genome/transcriptome/part.*_R1_* | tr "\n" "\ ")
tsr=$(ls funannotate_genome/transcriptome/part.*_R2_* | tr "\n" "\ ")

funannotate train -i assembly/YHK116.final.fasta -o funannotate_genome/ --left $tsl --right $tsr --stranded no --jaccard_clip --species 'Blastocladia pringsheimii' --strain YHK116 --cpus 36 --memory 160G

funannotate predict -i assembly/YHK116.final.fasta -o funannotate_genome/ -s 'Blastocladia pringsheimii' --strain YHK116 --cpus 36 --optimize_augustus

funannotate update -i funannotate_genome/ --cpus 8


#Run InterProScan
funannotate iprscan -i funannotate_genome/ --cpus 4 -m local --iprscan_path interproscan.sh

funannotate annotate -i funannotate_genome/ --cpus 20 --iprscan funannotate_genome/annotate_misc/iprscan.xml

cp funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.proteins.fa data/ref_genomes/Blastocladia_pringsheimii_YHK116.proteins.fasta
cp funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.gff3 funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.gff
cp funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.cds-transcripts.fa data/ref_genomes/Blastocladia_pringsheimii_YHK116.cds.fasta

# transcriptome
mkdir -p RNAseq/quant/
cp funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.mrna-transcripts.fa RNAseq
salmon index -t RNAseq/Blastocladia_pringsheimii_YHK116.mrna-transcripts.fa -i RNAseq/Blastocladia_pringsheimii_YHK116.mrna-transcripts

for seq in $(tail -n +2 metadata/rnaseq_samples.csv | cut -d, -f1)
do
salmon quant -i RNAseq/Blastocladia_pringsheimii_YHK116.mrna-transcripts -l IU --gcBias\
         -1 RNAseq/reads/${seq}_R1_001.fastq.gz \
         -2 RNAseq/reads/${seq}_R2_001.fastq.gz \
         -p 8 --validateMappings -o RNAseq/quant/${seq}_quant
done 
```

# SNPs
```bash
mkdir -p haplotypecaller
bwa index assembly/YHK116.final.fasta
samtools faidx assembly/YHK116.final.fasta
gatk CreateSequenceDictionary -R assembly/YHK116.final.fasta -O assembly/YHK116.final.dict

bwa mem -t 16 assembly/YHK116.final.fasta illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R1_001.trim.fastq.gz illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R2_001.trim.fastq.gz > haplotypecaller/YHK116.final.sam

samtools view -F 4 -h haplotypecaller/YHK116.final.sam | samtools sort -O BAM -o haplotypecaller/YHK116.final.bam -
samtools index haplotypecaller/YHK116.final.bam

samtools depth -a haplotypecaller/YHK116.final.bam > haplotypecaller/YHK116.final.sitecov.txt
awk '{sum+=$3} END {print sum/NR}' haplotypecaller/YHK116.final.sitecov.txt > haplotypecaller/YHK116.final.cov.txt

# downsample to 100x
samtools view -h -s $(echo "scale=4; 100 / $(cat haplotypecaller/YHK116.final.cov.txt)" | bc) -O BAM haplotypecaller/YHK116.final.bam -o haplotypecaller/YHK116.final.part.bam
samtools index haplotypecaller/YHK116.final.part.bam

gatk AddOrReplaceReadGroups I=haplotypecaller/YHK116.final.part.bam O=haplotypecaller/YHK116.final.info.bam RGLB=lib1 RGPL=illumina RGPU=unit1 RGSM=YHK116
samtools index haplotypecaller/YHK116.final.info.bam

gatk --java-options '-Xmx16g' HaplotypeCaller -R assembly/YHK116.final.fasta -I haplotypecaller/YHK116.final.info.bam -O haplotypecaller/YHK116.final.info.gvcf -ploidy 2 -ERC GVCF

gatk GenotypeGVCFs -R assembly/YHK116.final.fasta -V haplotypecaller/YHK116.final.info.gvcf -O haplotypecaller/YHK116.final.info.raw.vcf

gatk VariantFiltration -R assembly/YHK116.final.fasta -V haplotypecaller/YHK116.final.info.raw.vcf -O haplotypecaller/YHK116.final.info.filtered.vcf  --filter-name hard_filters --filter-expression 'QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0'

mkdir -p haplotypecaller_final
gatk SelectVariants -R assembly/YHK116.final.fasta  -V haplotypecaller/YHK116.final.info.filtered.vcf -O haplotypecaller_final/YHK116.final.info.hardfiltered.vcf.gz --exclude-filtered --select-type-to-include SNP --restrict-alleles-to BIALLELIC

cp haplotypecaller/YHK116.final.cov.txt haplotypecaller/YHK116.final.sitecov.txt haplotypecaller_final

mkdir -p circos
vcftools --gzvcf haplotypecaller_final/YHK116.final.info.hardfiltered.vcf.gz --SNPdensity 10000 --out 'circos/YHK116.hardfiltered'

# genome mean depth and scaffold_15 depth track for the viral figures
mkdir -p coverage
awk -F'\t' '{s+=$3} END{printf "%.3f\n", s/NR}' haplotypecaller_final/YHK116.final.sitecov.txt > coverage/genome_mean.txt
awk -F'\t' '$1=="scaffold_15"' haplotypecaller_final/YHK116.final.sitecov.txt > coverage/scaffold_15.depth

# k-mer counts for GenomeScope, k=21
mkdir -p genomescope genomescope/kmc genomescope/tmp
ls illumina/*.trim.fastq.gz > FILES
kmc -k21 -t16 -m64 -ci1 -cs10000 @FILES genomescope/kmc/kmc_dump genomescope/tmp
rm FILES
kmc_tools transform genomescope/kmc/kmc_dump histogram genomescope/kmc/reads.histo -cx10000

# reads.histo -> GenomeScope 2.0 server (k=21, ploidy 2) -> plots/genomescope.png
# len 43,727,852 bp, uniq 39.3%, kcov 106, dup 13.9, err 0.622%

# run FastK to create a k-mer database
FastK -v -t16 -k31 -T16 -M64 illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R1_001.trim.fastq.gz illumina/10539-YK-1_CCTAAGAC-CTATTAAG_S21_R2_001.trim.fastq.gz -Ngenomescope/FastK_Table
# spectrum: error valley 61, 1n peak 153, 2n near 306; L 75, cov_max above 153
Histex -G -h1:3000 genomescope/FastK_Table > genomescope/FastK_Table.spectrum.tsv

smudgeplot hetmers -L 75 -t 7 -o genomescope/kmerpairs --verbose genomescope/FastK_Table
smudgeplot all -o genomescope/smudgeplot genomescope/kmerpairs.smu \
  -cov_min 50 -cov_max 300 -ylim 950 --format png
```

    1n = 161, err 0.12%, AB 0.84 of 3,629,006 pairs at A+B = 320, AAB 0.09 at 480.
    diploid. genomescope/smudgeplot.smudge_report.tsv

# GC
```bash
awk 'BEGIN {OFS="\t"} {print $1, 0, $2}' assembly/YHK116.final.fasta.fai > assembly/YHK116.final.fasta.bed
bedtools makewindows -b assembly/YHK116.final.fasta.bed -w 100000 | bedtools nuc -fi assembly/YHK116.final.fasta -bed - > circos/GC.100000windows.tsv
```

# gene density
```bash
python3 scripts/genomic_window_analysis.py \
  --gff funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.gff3 \
  --fai assembly/YHK116.final.fasta.fai \
  --feature_type gene \
  --window_size 100000 \
  --output circos/gene_100kb_windows.tsv

python3 scripts/genomic_window_analysis.py \
  --gff funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.gff3 \
  --fai assembly/YHK116.final.fasta.fai \
  --feature_type CDS \
  --window_size 100000 \
  --output circos/CDS_100kb_windows.tsv

python3 scripts/parse_busco_to_gff3.py \
  --busco_file busco/YHK116.final/run_fungi_odb12/full_table.tsv \
  --output busco/YHK116.final/run_fungi_odb12/busco.gff3

python3 scripts/genomic_window_analysis.py -g busco/YHK116.final/run_fungi_odb12/busco.gff3 -f assembly/YHK116.final.fasta.fai -t gene -w 100000 -o  circos/busco_complete_duplicated_100kb.tsv --filter_attribute status=Complete,Duplicated

# TE density, from the RepeatMasker gff of the batch repeatmodeler block below
python3 scripts/genomic_window_analysis.py -g repeatmodeler/YHK116.final.fasta.out.gff -f assembly/YHK116.final.fasta.fai -t dispersed_repeat -w 100000 -o circos/TE_100kb_windows.tsv
```

# get KO
```bash
mkdir -p RNAseq/kegg
python3 scripts/keg_hierarchy_parser.py   # RNAseq/kegg/KO.tsv
```

# DE and KEGG enrichment
```bash
mkdir -p plots
# DESeq2 -> goseq/topGO -> KEGG: kegg_enrichment, sample_distance, rnaseq_qc, go_enrichment
Rscript scripts/RNAseq.R
```
# reference genomes
```bash
# Genomeid is the GenBank accession for every genome but YHK116
accs=$(awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["set"]!="none"{print $c["Genomeid"]}' metadata/genome_machine.csv | grep '^GCA_' | tr '\n' ' ')

mkdir -p data/ref_genomes/raw
cd data/ref_genomes/raw
datasets download genome accession $accs \
    --include genome,protein,cds,gff3,seq-report --filename ncbi_dataset.zip
unzip -o ncbi_dataset.zip
md5sum ncbi_dataset/data/*/* > md5sum.txt
cd ../..

for d in data/ref_genomes/raw/ncbi_dataset/data/GCA_*; do
    a=$(basename $d)
    cp $d/protein.faa          data/ref_genomes/$a.proteins.fasta
    cp $d/cds_from_genomic.fna data/ref_genomes/$a.cds.fasta
    cp $d/genomic.gff          data/ref_genomes/$a.gff
    cp $d/${a}_*_genomic.fna   data/ref_genomes/$a.genomic.fasta
done

# YHK116 enters the same namespace from funannotate, under the species name
cp funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.proteins.fa data/ref_genomes/Blastocladia_pringsheimii_YHK116.proteins.fasta
cp funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.cds-transcripts.fa data/ref_genomes/Blastocladia_pringsheimii_YHK116.cds.fasta
cp funannotate_genome/annotate_results/Blastocladia_pringsheimii_YHK116.gff3 data/ref_genomes/Blastocladia_pringsheimii_YHK116.gff
cp assembly/YHK116.final.fasta data/ref_genomes/Blastocladia_pringsheimii_YHK116.genomic.fasta

for f in $(awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["ingroup"]=="yes"{print $c["fastapath"]}' metadata/genome_machine.csv); do
    o=$(basename $f | sed -e 's/\.genomic\.fasta$//' -e 's/\.fasta$//')
    busco -c 8 -l fungi_odb12 -m geno --out_path busco -f -i $f -o $o
done
```

# rDNA phylogeny
18S accessions from Seto et al. 2023 Table S3 and Porter et al. 2011 Table 1

```bash
mkdir -p rDNA_phylogeny

# list 1, the Seto table: a title line sits above the header and fields are quoted
python3 -c "
import csv, re
rows = list(csv.reader(open('metadata/mbio.01313-23-s0005.csv', encoding='utf-8-sig')))
h = rows[1]; d = [dict(zip(h, r)) for r in rows[2:] if any(r)]
acc = re.compile(r'^[A-Z]{1,2}_?[0-9]{5,8}([.][0-9]+)?\$')
keep = ('Ascomycota', 'Basidiomycota', 'Blastocladiomycota')
ssu = sorted({r['18S rDNA'].strip() for r in d
              if r['Affiliation'].strip() in keep and acc.match(r['18S rDNA'].strip())})
open('rDNA_phylogeny/18S_mbio.acc', 'w').write('\n'.join(ssu) + '\n')
"

# list 2, Porter et al. 2011 Table 1, read off the page images
sort -u metadata/porter2011_18S.acc > rDNA_phylogeny/18S_porter.acc

# merge, drop the version suffix so the two lists reconcile, keep unique
cat rDNA_phylogeny/18S_mbio.acc rDNA_phylogeny/18S_porter.acc | sed 's/\.[0-9]*$//' | sort -u > rDNA_phylogeny/18S.acc
wc -l rDNA_phylogeny/18S_mbio.acc rDNA_phylogeny/18S_porter.acc rDNA_phylogeny/18S.acc

# efetch in batches of 100, which is what the eutils URL length allows
for s in 18S; do
    : > rDNA_phylogeny/$s.fasta
    split -l 100 rDNA_phylogeny/$s.acc rDNA_phylogeny/$s.batch.
    for b in rDNA_phylogeny/$s.batch.*; do
        curl -sS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$(paste -sd, - < $b)&rettype=fasta&retmode=text" >> rDNA_phylogeny/$s.fasta
        sleep 1
    done
    rm -f rDNA_phylogeny/$s.batch.*
    echo "$s downloaded: $(grep -c '^>' rDNA_phylogeny/$s.fasta) of $(wc -l < rDNA_phylogeny/$s.acc)"
done

# the YHK116 amplicon sequenced for this study, blastoSSU1/NS6
cat data/rDNA/YHK116_blastoSSU1_NS6.fasta >> rDNA_phylogeny/18S.fasta

mafft --auto --thread 8 rDNA_phylogeny/18S.fasta > rDNA_phylogeny/18S.aln
```

18S_aligned.fasta: 18S.aln with flanks trimmed by hand, 62 sequences, 7315 columns

```bash
iqtree3 -s rDNA_phylogeny/18S_aligned.fasta -m MFP -B 1000 -T 8 --prefix rDNA_phylogeny/18S

# tables/rdna_18S_accessions.csv (Table S1)
python3 scripts/table_18S_accessions.py
```

# phylogeny
```bash
  mkdir -p orthofinder_data
  cp $(awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["phylogeny"]=="yes"{print $c["proteinpath"]}' metadata/genome_machine.csv) orthofinder_data

  orthofinder -f orthofinder_data -t 32 -a 8 -o orthofinder_out

  # stage everything the tree needs into ./Species_Tree
  mkdir -p Species_Tree
  cp orthofinder_out/Results_*/Species_Tree/*.txt Species_Tree/
  cp -r orthofinder_out/Results_*/Single_Copy_Orthologue_Sequences Species_Tree/
  cp orthofinder_out/Results_*/WorkingDirectory/SpeciesIDs.txt Species_Tree/

  # one MSA per orthogroup, in parallel
  mkdir -p IQTREE/aln
  ls Species_Tree/Single_Copy_Orthologue_Sequences/*.fa | xargs -P 32 -I{} sh -c 'mafft --auto --quiet "{}" > "IQTREE/aln/$(basename {})"'

  ls IQTREE/aln/*.fa | wc -l   # must equal ls Species_Tree/Single_Copy_Orthologue_Sequences/*.fa | wc -l

  awk -v SP=Species_Tree/SpeciesIDs.txt '
  BEGIN { while ((getline l < SP) > 0) { sub(/^[0-9]+: /,"",l); sub(/\.fasta$/,"",l); name[++n]=l }; close(SP) }
  FNR==1 { idx=0 }
  /^>/   { idx++; next }
         { seq[idx]=seq[idx] $0 }
  END    { for (i=1;i<=n;i++) printf ">%s\n%s\n", name[i], seq[i] }
  ' IQTREE/aln/*.fa > IQTREE/supermatrix.fasta

  OUTG=$(sed 's/^[0-9]*: //; s/\.fasta$//' Species_Tree/SpeciesIDs.txt \
         | grep -F -f <(awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["set"]=="outgroup"{print $c["Genomeid"]}' metadata/genome_machine.csv) | tr '\n' ',' | sed 's/,$//')

  iqtree2 -s IQTREE/supermatrix.fasta -B 1000 -T 32 -o $OUTG -pre IQTREE/tree
```

```bash
Rscript scripts/fig_species_tree.R     # species_tree (Figure S9) and rdna_18S_tree (Figure S8)
```
# busco
```bash
# keep only full_table and short_summary per run
mkdir -p busco/summary
for d in busco/*/run_*/; do
    [ -d "$d" ] || continue
    g=$(echo $d | cut -d/ -f2)
    cp $d/full_table.tsv busco/summary/$g.full_table.tsv
    cp busco/$g/short_summary.specific.*.txt busco/summary/$g.short_summary.txt
done

# busco/busco_summary.csv, busco_status_matrix.csv and busco_copy_matrix.csv
python3 scripts/busco_tables.py
```



```bash
Rscript scripts/busco_figures.R        # busco_permutation, busco_status, busco_shared_absences
```
# mitochondria assembly
```bash
mkdir -p mito mito/assembly mito/reads mito/trimreads

# full sequences (assembled)
efetch -id DQ287690.1 -db nuccore -format fasta > mito/assembly/DQ287690.1.fasta #Blastocladiella emersonii
efetch -id MN873040.1 -db nuccore -format fasta > mito/assembly/MN873040.1.fasta #Blastocladiella sp.
efetch -id U41288.1 -db nuccore -format fasta > mito/assembly/Allomyces_ATCC46923.mito.fasta #Allomyces macrogynus ATCC 46923
efetch -id JAVQLU010000068.1 -db nuccore -format fasta > mito/assembly/SormilCZEUM2018.mito.fasta #Sorochytrium milnesiophthora CZEUM2018

# our sample
efetch -id U41288.1 -db nuccore -format fasta_cds_aa > flye_corrected/Allomyces_ATCC46923.mito.aa.fasta 
blat -t=dnax -q=prot flye_corrected/assembly.fasta flye_corrected/Allomyces_ATCC46923.mito.aa.fasta flye_corrected/YHK116_mito.psl
seqkit grep -p 'contig_2134' flye_corrected/assembly.fasta | seqkit replace -p '.+' -r 'YHK116_mito' > mito/assembly/YHK116.mito.fasta

# reads-NCBI
fasterq-dump -O mito/reads SRR6447920 #Paraphysoderma sedebokerense JEL821
fasterq-dump -O mito/reads SRR5167031 #Blastocladiella britannica JEL711
fasterq-dump -O mito/reads SRR12507012 #Blastocladiella emersonii ATCC 22665
fasterq-dump -O mito/reads SRR12904458 #Coelomomyces lativittatus ClRM-AVA-1
fasterq-dump -O mito/reads SRR3927528 #Catenaria anguillulae PL171

# reads-JGI
read -p 'JGI login: ' user; read -s -p 'JGI password: ' pwd

curl 'https://signon.jgi.doe.gov/signon/create' \
    --data-urlencode "login=${user}" \
    --data-urlencode "password=${pwd}" \
    -c cookies

curl "https://genome-downloads.jgi.doe.gov/portal/ext-api/downloads/get_tape_file?blocking=true&url=/AlljavCaliforn12/download/_JAMO/5d4ae67dc479644ad1056b1f/13000.2.304215.AATGCCTC-GAGGCATT.fastq.gz" -b cookies > mito/reads/AlljavCaliforn12.fastq.gz #Allomyces javanicus California 12
curl "https://genome-downloads.jgi.doe.gov/portal/ext-api/downloads/get_tape_file?blocking=true&url=/AllarbBurma1F/download/_JAMO/5d4ae67bc479644ad1056b1e/13000.2.304215.TTCAGGAG-CTCCTGAA.fastq.gz" -b cookies > mito/reads/AllarbBurma1F.fastq.gz #Allomyces arbuscula Burma 1F

for jgi in AlljavCaliforn12 AllarbBurma1F; do
    reformat.sh in=mito/reads/${jgi}.fastq.gz out=mito/reads/${jgi}_1.fastq out2=mito/reads/${jgi}_2.fastq
done

# trim by AFFTF
for id in SRR6447920 SRR5167031 SRR12507012 SRR12904458 SRR3927528 AlljavCaliforn12 AllarbBurma1F; do
AAFTF trim --memory 8 -c 8 -o mito/trimreads/${id} -ml 50 -l mito/reads/${id}_1.fastq -r mito/reads/${id}_2.fastq
done

# assembly by AFFTF
for id in SRR6447920 SRR5167031 SRR12507012 SRR12904458 SRR3927528 AlljavCaliforn12 AllarbBurma1F; do
    AAFTF mito -s mito/assembly/Allomyces_ATCC46923.mito.fasta -o mito/assembly/${id}.ATCC46923.mito.fasta -l mito/trimreads/${id}_1P.fastq.gz -r mito/trimreads/${id}_2P.fastq.gz
done

mkdir -p mito/SRR12507012_assembly/
for id in SRR12507012; do
seqkit sample -2 -p 0.01 -s 11 mito/trimreads/${id}_1P.fastq.gz -o mito/trimreads/${id}_001_1P.fastq.gz
seqkit sample -2 -p 0.01 -s 11 mito/trimreads/${id}_2P.fastq.gz -o mito/trimreads/${id}_001_2P.fastq.gz
done
NOVOPlasty.pl -c mito/SRR12507012_assembly/SRR12507012.config
cp mito/SRR12507012_assembly/Circularized_assembly_1_SRR12507012_001.fasta mito/assembly/SRR12507012.001.MN873040.mito.fasta

mkdir mito/assembly_complete  mito/assembly_passed

for assembly in mito/assembly_passed/*.fasta; do
    nname=$(basename $assembly | sed -E 's/^([^\.]+).+/\1/')
    seqkit replace -p .+ -r ${nname}_mito ${assembly} > mito/assembly_complete/${nname}_mito.fasta
done
```

# mfannot
```bash
for f in mito/assembly_complete/*.fasta; do
    mfannot -g 1 -o ${f}.new ${f}
done

for f in mito/assembly_complete/*.fasta; do
    agat_convert_mfannot2gff.pl -m ${f}.new -o ${f%.fasta}.gff
done
```
rotate the start point in Geneious, YHK116_blastocladia/mito_rotate
upload to `mito/assembly_rotated`

```bash
cd mito/assembly_rotated/
for f in *.fasta; do
    mfannot -g 1 -o ${f}.1.new ${f}
    mf2sqn -d -m ${f}.1.new -a Generic
    mf2sqn -d -m ${f}.1.new -a Generic
    sed -i -E "s/^(LOCUS +)C_0/\1${f%.fasta}/" $f.1.new.gbf
    sed -i -E "s/(DEFINITION +).+/\1${f%_mito.fasta} translation table 1 mitochondrial DNA, complete sequence./" $f.1.new.gbf
done

for f in *.fasta; do
    mfannot -g 4 -o ${f}.4.new ${f}
    mf2sqn -d -m ${f}.4.new -a Generic
    mf2sqn -d -m ${f}.4.new -a Generic
    sed -i -E "s/^(LOCUS +)C_0/\1${f%.fasta}/" $f.4.new.gbf
    sed -i -E "s/(DEFINITION +).+/\1${f%_mito.fasta} translation table 4 mitochondrial DNA, complete sequence./" $f.4.new.gbf
done

for f in mito/assembly_rotated/*.fasta; do
    agat_convert_mfannot2gff.pl -m ${f}.1.new -o ${f%.fasta}.1.gff
    agat_convert_mfannot2gff.pl -m ${f}.4.new -o ${f%.fasta}.4.gff
done
```

# batch repeatmodeler
```bash
mkdir -p repeatmodeler

# one library modelled across the ingroup, then each assembly masked with it
BuildDatabase -name repeatmodeler/all_ref $(awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["ingroup"]=="yes"{print $c["fastapath"]}' metadata/genome_machine.csv)
RepeatModeler -database repeatmodeler/all_ref -threads 16 -LTRStruct

awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["ingroup"]=="yes"{print $c["Genomeid"], $c["fastapath"]}' metadata/genome_machine.csv |
while read id fna; do
  RepeatMasker -pa 16 -lib repeatmodeler/all_ref-families.fa -gff -dir repeatmodeler/ $fna
done

for id in $(awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["ingroup"]=="yes"{print $c["Genomeid"]}' metadata/genome_machine.csv); do
  sort -k1,1 -k4,4n repeatmodeler/${id}*.fasta.out.gff | bedtools merge -i - | awk '{sum += $3 - $2} END {print sum}' > repeatmodeler/$id.repeatmasker.len.txt
done
```

```bash
python3 scripts/fig_genome_landscape.py   # genome_landscape; pycirclize, pandas, matplotlib
```
# PAML
```bash
# spliced mito CDS from mito/gff and mito/gbk, checked under codes 4 and 1
mkdir -p mito/cds
for gb in mito/gbk/*_mito.gb; do
    id=$(basename $gb _mito.gb)
    python3 scripts/mito_cds_extract.py mito/gff/${id}_mito.gff $gb mito/cds/$id > mito/cds/$id.log
done

# taxon sets: genes intact in every mitogenome; all 14 OXPHOS genes in mitogenomes carrying all 14
GENES="atp6 atp8 atp9 cob cox1 cox2 cox3 nad1 nad2 nad3 nad4 nad4l nad5 nad6"
TAXA=$(ls -d mito/cds/*/ | xargs -n1 basename)
SHARED=$(for g in $GENES; do [ $(ls mito/cds/*/$g.fasta | wc -l) -eq $(echo $TAXA | wc -w) ] && echo $g; done)
FULL=$(for t in $TAXA; do n=0; for g in $GENES; do [ -s mito/cds/$t/$g.fasta ] && n=$((n+1)); done; [ $n -eq $(echo $GENES | wc -w) ] && echo $t; done)

# per set: trim start/stop, prank v.170427 codon alignment (alphabetical order), concatenate, aa tree, codeml inputs
paml_set () {
    out=$1; genes=$2; taxa=$3
    mkdir -p $out
    for g in $genes; do
        : > $out/$g.fasta
        for t in $taxa; do
            printf '>%s_mito - %s CDS\n' $t $g >> $out/$g.fasta
            grep -v '^>' mito/cds/$t/$g.fasta >> $out/$g.fasta
        done
    done
    cd $out
    for f in *.fasta; do
        seqkit replace -p ' -.+' -r '' $f | seqkit subseq -r '4:-4' > ${f%.fasta}.format.fasta
        prank -codon -d=${f%.fasta}.format.fasta -o=${f%.fasta}.format.ali
    done
    seqkit concat *.format.ali.best.fas > allgene.format.ali.best.fas
    seqkit translate allgene.format.ali.best.fas > allgene.format.ali.best.aa.fas
    iqtree3 -T 6 -m LG+R4+F -B 1000 -s allgene.format.ali.best.aa.fas --prefix boot -redo
    cp boot.contree allgene.format.ali.best.aa.fas.treefile
    cd ..
    Rscript scripts/paml_prepare.R $out
}
paml_set paml_11sp9gene  "$SHARED" "$TAXA"
paml_set paml_10sp14gene "$GENES"  "$FULL"

# codeml: M0, then two-ratio with Blastocladia foreground; omega starts at 0.05
for d in paml_11sp9gene paml_10sp14gene; do
    cd $d
    sed -e 's/{template}/allgene/' -e 's/omega = 1 /omega = 0.05 /' \
        ../paml_template/site_M0_F34_clean.template.ctl > M0.ctl
    { echo "  1"; grep 'YHK116_mito #1' branch.trees; } > YHK116.trees
    sed -e 's/treefile = M0.trees/treefile = YHK116.trees/' -e 's/model = 0/model = 2/' \
        -e 's/outfile = site_M0_F34_clean.allgene.out/outfile = branch_YHK116fg.allgene.out/' M0.ctl > YHK116fg.ctl
    codeml M0.ctl
    codeml YHK116fg.ctl
    cd ..
done
```

```bash
# tables/branch_w.csv: LRT per taxon set, one-sided for higher Blastocladia omega
Rscript scripts/mito_branch_w.R

# plots/mito_plot1, Figure 4: gene content and synteny on the tree of paml_11sp9gene
Rscript scripts/fig_mito_synteny.R
```
# CAZyme
```bash
run_dbcan database --db_dir db/dbcan

mkdir -p dbCAN3
awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["set"]=="ingroup"{sub(/\.final$/,"",$c["Genomeid"]); print $c["proteinpath"], $c["Genomeid"]}' metadata/genome_machine.csv |
while read faa id; do
    run_dbcan CAZyme_annotation --db_dir=db/dbcan --input_raw_data=$faa --mode=protein --output_dir=dbCAN3/$id --run_signalp --signalp_org euk --verbose
done
```

# InterProScan and eggNOG
```bash
mkdir -p eggnog
awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["set"]!="none"{print $c["proteinpath"], $c["eggnogid"]}' metadata/genome_machine.csv |
while read faa id; do
    interproscan.sh -cpu 8 -d data/ref_genomes -f TSV -i $faa
    emapper.py -i $faa --itype proteins -m diamond --data_dir db/eggnog --cpu 16 -o $id --output_dir eggnog --override
done
```

# score maker
## marker counts
```bash
# RquA: NCBIfam NF038261, not in InterProScan 5.60-92.0
mkdir -p rquA/hmm
curl -sS -o rquA/NF038261.HMM https://ftp.ncbi.nlm.nih.gov/hmm/current/hmm_PGAP.HMM/NF038261.1.HMM

for f in $(awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["set"]!="none"{print $c["proteinpath"]}' metadata/genome_machine.csv); do
  hmmsearch --cut_ga --tblout rquA/hmm/$(basename $f .proteins.fasta).tbl --noali rquA/NF038261.HMM $f > /dev/null
done
cat rquA/hmm/*.tbl | grep -vc "^#" 
```

```bash

# marker counts tables/marker_score_long.csv
Rscript scripts/score_markers.R
Rscript scripts/fig_central_metabolism.R   # central_metabolism, central_metabolism_genes
```

## ViralRecall
```bash
mkdir -p viralrecall
viralrecall_database -d viralrecall -n db

# defaults throughout: window 15 kb, minsize 10 kb, minscore 10, evalue 1e-10, minhit 4
awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["ingroup"]=="yes"{print $c["fastapath"]}' metadata/genome_machine.csv > viralrecall/genomes.txt
for g in $(cat viralrecall/genomes.txt); do
  viralrecall -i $g -o viralrecall/out -d viralrecall/db -c 4
done
```

macOS: define `if_tigtog = False` at import in viralrecall, or a hit raises NameError

# EFL versus canonical eEF1A
EFL vs eEF1A by tree placement; references in metadata/efl_references.csv

```bash
mkdir -p efl efl/db

# the references, relabelled because the fasta deflines carry only names
awk -F, 'NR>1{printf "%s%s", sep, $4; sep=","}' metadata/efl_references.csv |
  xargs -I{} curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id={}&rettype=fasta&retmode=text" \
  > efl/references.raw.faa
awk -F, 'NR>1{print $4"\t"$1}' metadata/efl_references.csv > efl/labels.tsv
awk 'NR==FNR{sub(/[.][0-9]+$/,"",$1); lab[$1]=$2; next} /^>/{for (k in lab) if (index($0,k)) {print ">"lab[k]; next}; print} !/^>/' \
  efl/labels.tsv efl/references.raw.faa > efl/references.faa
grep -c '^>' efl/references.faa

# every protein of every compared proteome against the reference set
makeblastdb -in efl/references.faa -dbtype prot -out efl/db/refs >/dev/null
: > efl/hits.tsv
awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["set"]!="none"{sub(/\.final$/,"",$c["Genomeid"]); print $c["proteinpath"], $c["Genomeid"]}' metadata/genome_machine.csv |
while read f g; do
    blastp -query $f -db efl/db/refs -evalue 1e-5 -num_threads 6 -max_target_seqs 15 \
           -outfmt "6 qseqid sseqid pident length evalue bitscore" \
      | awk -v G="$g" '{print G"\t"$0}' >> efl/hits.tsv
done
cut -f1,2 efl/hits.tsv | sort -u | wc -l

# two trees, with and without S. milnesiophthora (its EF1A models are twice the usual length)
SORO=$(awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["species"]=="Sorochytrium milnesiophthora"{print $c["Genomeid"]}' metadata/genome_machine.csv)
python3 scripts/efl_candidates.py efl/candidates.faa
python3 scripts/efl_candidates.py efl/candidates_base.faa $SORO
for s in candidates candidates_base; do
    mafft --auto --anysymbol --thread 6 efl/$s.faa > efl/$s.aln
    FastTree -lg efl/$s.aln > efl/$s.tree
done

# tables/efl_calls.csv
Rscript scripts/efl_call.R
```

# tRNA-Sec, local run
```bash
awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["ingroup"]=="yes"{sub(/\.final$/,"",$c["Genomeid"]); print $c["fastapath"], $c["Genomeid"]}' metadata/genome_machine.csv |
while read fna k; do
    mkdir -p Secmarker/$k
    Secmarker.py -cpu 4 -t $fna -o Secmarker/$k/
done
grep -c '^>' Secmarker/*/trnasec.fa 2>/dev/null
```


# Sec machinery, local run
```bash
# profiles and uniref50; -y is ignored, so the prompt is fed a newline
selenoprofiles -setup
printf '\n' | selenoprofiles -download

# -p machinery is the published set: SEPHS2, PSTK, SecS, eEFsec, SBP2, secp43
awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["ingroup"]=="yes"{sub(/\.final$/,"",$c["Genomeid"]); print $c["fastapath"], $c["Genomeid"]}' metadata/genome_machine.csv |
while read fna k; do
    selenoprofiles -o selenoprofiles/$k -t $fna -s $k -p machinery
done

# tables/sec_machinery.csv, one row per genome per component
python3 scripts/score_sec.py
```

# RNA virus screen
rnaviralSPAdes contigs and the genomes searched for RdRp with RdRpCATCH

## RNA-seq contigs

20% of the 251 M read pairs across the four libraries.

```bash
mkdir -p RNAvirus_screen/reads_subset

# same seed on both mates keeps pairs in register
for lib in $(tail -n +2 metadata/rnaseq_samples.csv | cut -d, -f1); do
  for m in R1 R2; do
    seqtk sample -s100 RNAseq/reads/${lib}_${m}_001.trim.fastq.gz 0.20 \
      | gzip -1 > RNAvirus_screen/reads_subset/${lib}_${m}.sub.fastq.gz &
  done
done; wait

# pairing holds only if the two mates of a library return the same count
for f in RNAvirus_screen/reads_subset/*.sub.fastq.gz; do
  echo -e "$(basename $f)\t$(( $(gzip -dc $f | wc -l) / 4 ))"
done

rnaviralspades.py -o RNAvirus_screen/spades -t 32 -m 175 \
  --pe1-1 RNAvirus_screen/reads_subset/9817-YK-1_S49_R1.sub.fastq.gz --pe1-2 RNAvirus_screen/reads_subset/9817-YK-1_S49_R2.sub.fastq.gz \
  --pe2-1 RNAvirus_screen/reads_subset/9817-YK-2_S50_R1.sub.fastq.gz --pe2-2 RNAvirus_screen/reads_subset/9817-YK-2_S50_R2.sub.fastq.gz \
  --pe3-1 RNAvirus_screen/reads_subset/9817-YK-3_S51_R1.sub.fastq.gz --pe3-2 RNAvirus_screen/reads_subset/9817-YK-3_S51_R2.sub.fastq.gz \
  --pe4-1 RNAvirus_screen/reads_subset/9817-YK-4_S52_R1.sub.fastq.gz --pe4-2 RNAvirus_screen/reads_subset/9817-YK-4_S52_R2.sub.fastq.gz

seqkit seq -m 500 RNAvirus_screen/spades/contigs.fasta > RNAvirus_screen/contigs.500.fasta
seqkit stats -a RNAvirus_screen/spades/contigs.fasta RNAvirus_screen/contigs.500.fasta

```

## RdRpCATCH

contigs as nucleotide under codes 1 and 4, genomes as ViralRecall proteins; a hit counts at >= 2 of 8 databases

```bash
mkdir -p RNAvirus_screen/rdrpcatch
rdrpcatch databases -dest RNAvirus_screen/rdrpcatch          # 3.4 GB from Zenodo 10.5281/zenodo.14358348

for code in 1 4; do
    rdrpcatch scan -i RNAvirus_screen/contigs.500.fasta -o RNAvirus_screen/rdrpcatch_code$code \
      -db-dir RNAvirus_screen/rdrpcatch/rdrpcatch_dbs -seq-type nuc -gen-code $code -dbs all -cpus 7
done

mkdir -p RNAvirus_screen/rdrpcatch_prot
for f in viralrecall/out/*.faa; do
    g=$(basename "$f" .faa)
    rdrpcatch scan -i "$f" -o RNAvirus_screen/rdrpcatch_prot/$g \
      -db-dir RNAvirus_screen/rdrpcatch/rdrpcatch_dbs -seq-type prot -dbs all -cpus 7
done

# genomes again under code 4 gene calls; not carried into the figure
mkdir -p RNAvirus_screen/pyrodigal_code4
awk -F, 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next} $c["ingroup"]=="yes"{sub(/\.final$/,"",$c["Genomeid"]); print $c["fastapath"], $c["Genomeid"]}' metadata/genome_machine.csv |
while read fa g; do
    pyrodigal -i "$fa" -a RNAvirus_screen/pyrodigal_code4/$g.faa -p meta -g 4 -j 7 -o /dev/null
done
grep -c '^>' RNAvirus_screen/pyrodigal_code4/*.faa

mkdir -p RNAvirus_screen/rdrpcatch_prot4
for f in RNAvirus_screen/pyrodigal_code4/*.faa; do
    g=$(basename "$f" .faa)
    rdrpcatch scan -i "$f" -o RNAvirus_screen/rdrpcatch_prot4/$g \
      -db-dir RNAvirus_screen/rdrpcatch/rdrpcatch_dbs -seq-type prot -dbs all -cpus 7
done

# tables/rdrpcatch_transcriptome.csv and tables/rdrpcatch_genomes.csv, hits at >= 2 databases
python3 scripts/rdrpcatch_tables.py
```

## RNA virus hit table
```bash
# tables/rnaseq_viral_hits.csv, the hit contigs with their sequences
python3 scripts/rdrpcatch_tables.py
```

## Viral protein fasta
```bash
# viralrecall/YHK116_viral_proteins.faa/.fna; run after scripts/fig_viral_elements.R
python3 scripts/viral_protein_fasta.py
```

## Mycodnaviridae reference
```bash
# Myers et al. 2026: five Mycodnaviridae genomes, GVOG7 alignment and tree (Deep Blue 10.7302/p5ay-ng61)
mkdir -p data/gvog7 mycodnaviridae/placement
for i in 2514nm25x:Mycodnaviridae_Readme.txt \
         3r074v60w:Allomyces_arbusculus_Burma_1F_mycodnavirus_1.fna \
         h415pb356:Allomyces_javanicus_California_12_mycodnavirus_1.fna \
         9g54xj42t:Blyttiomyces_helicus_mycodnavirus_1.fna \
         z603qz23h:Chytriomyces_hyalinus_JEL345_mycodnavirus_1.fna \
         zk51vh740:Synchytrium_microbalum_JEL0517_mycodnavirus_1.fna \
         1j92g813g:ncldv_GVOG7_reference.contree \
         mg74qm95r:ncldv_GVOG7_reference.mafft_trimmed; do
    curl -sL -o data/gvog7/"${i##*:}" "https://deepblue.lib.umich.edu/data/downloads/${i%%:*}"
done

# table 11 gene calls of the five genomes, used to locate the marker blocks
for f in data/gvog7/*_mycodnavirus_1.fna; do
    pyrodigal -i $f -a mycodnaviridae/$(basename ${f%.fna}).faa -p meta -g 11 -j 6 -o /dev/null
done
for f in mycodnaviridae/*_mycodnavirus_1.faa; do
    g=$(basename ${f%_mycodnavirus_1.faa})
    awk -v g="$g" '/^>/{sub(/^>/,">"g"|");print $1;next}{print}' $f
done > mycodnaviridae/mycodnaviridae.faa
```

## Placement on the published GVOG7 tree
```bash
# marker block boundaries of the GVOG7 supermatrix
python3 scripts/gvog7_partitions.py   # mycodnaviridae/gvog7_partitions.tsv

# one query row per YHK116 marker protein; mcp and D5 have no GVOG7 block
python3 scripts/gvog7_query_row.py    # mycodnaviridae/placement/query_rows.aln

# strip "?" and bootstrap labels, re-optimise on the published topology, place with EPA-ng
cd mycodnaviridae/placement
sed '/^>/!s/?/-/g' ../../data/gvog7/ncldv_GVOG7_reference.mafft_trimmed > ref.aln
sed -E 's/\)[0-9.]+:/):/g' ../../data/gvog7/ncldv_GVOG7_reference.contree > ref_nolabels.tre
raxml-ng --evaluate --msa ref.aln --tree ref_nolabels.tre --model LG+I+F+G4 --prefix info --threads 6 --redo
epa-ng --ref-msa ref.aln --tree info.raxml.bestTree --query query_rows.aln \
  --model info.raxml.bestModel --threads 6 --redo --outdir .
cd ../..
python3 scripts/parse_placement.py mycodnaviridae/placement/epa_result.jplace
```

    10 of 13 marker proteins in Mycodnaviridae at LWR 0.97-1.00; two degraded A32 and one SFII outside

```bash
# graft queries, restore published bootstrap labels
python3 scripts/graft_placements.py \
  mycodnaviridae/placement/epa_result.jplace \
  mycodnaviridae/placement/grafted.tre \
  mycodnaviridae/placement/placement_weights.tsv \
  data/gvog7/ncldv_GVOG7_reference.contree

# plots/placement_gvog7, the Mycodnaviridae clade and its sister group, Figure S13
Rscript scripts/fig_placement_tree.R
```

## Placement on the RVMT RdRp tree
```bash
# Neri et al. 2022 RiboV1.4: global RdRp alignment and Duplopiviricetes subtree
mkdir -p data/rvmt rdrp_placement
for f in Alignments/210822m.77510.09.rt.afa.gz Alignments/Readme.220918.txt \
         Pisuviricota/Duplopiviricetes/Duplopiviricetes_subtree.newick \
         Pisuviricota/Duplopiviricetes/Duplopiviricetes_Info.tsv; do
    curl -sL -o data/rvmt/$(basename $f) https://portal.nersc.gov/dna/microbial/prokpubs/Riboviria/RiboV1.4/$f
done

# subset to subtree tips, add YHK116 RdRp with mafft --keeplength
python3 scripts/rvmt_query_row.py

# re-optimise the ultrametric subtree with raxml-ng, place with EPA-ng
cd rdrp_placement
raxml-ng --evaluate --msa duplopiviricetes_ref.aln --tree ../data/rvmt/Duplopiviricetes_subtree.newick \
  --model LG+I+F+G4 --prefix info --threads 6 --redo
epa-ng --ref-msa duplopiviricetes_ref.aln --tree info.raxml.bestTree --query query_rows.aln \
  --model info.raxml.bestModel --threads 6 --redo --outdir .
cd ..
```

    RdRp at LWR 1.00 on the stem of a 30-tip Curvulaviridae clade; pendant 0.45 vs median terminal 0.17

```bash
# graft, then plots/placement_rvmt (Figure S14)
python3 scripts/graft_placements.py \
  rdrp_placement/epa_result.jplace \
  rdrp_placement/grafted.tre \
  rdrp_placement/placement_weights.tsv
Rscript scripts/fig_rdrp_placement.R
```

# alignments
```bash
# every alignment behind a tree or placement in the paper, with the tree inferred from it
mkdir -p alignments
cp rDNA_phylogeny/18S_aligned.fasta                  alignments/18S_rDNA.aln.fasta
cp rDNA_phylogeny/18S.treefile                       alignments/18S_rDNA.treefile
cp IQTREE/supermatrix.fasta                          alignments/species_tree_701_single_copy.supermatrix.fasta
cp IQTREE/tree.contree                               alignments/species_tree_701_single_copy.contree
for d in paml_11sp9gene paml_10sp14gene; do
    cp $d/allgene.format.ali.best.fas                alignments/mito_${d#paml_}.codon.aln.fasta
    cp $d/allgene.format.ali.best.aa.fas             alignments/mito_${d#paml_}.aa.aln.fasta
    cp $d/boot.contree                               alignments/mito_${d#paml_}.aa.contree
done
cp mycodnaviridae/placement/query_rows.aln           alignments/GVOG7_placement_query.aln.fasta
cp mycodnaviridae/placement/epa_result.jplace        alignments/GVOG7_placement.jplace
cp mycodnaviridae/placement/grafted.tre              alignments/GVOG7_placement_grafted.tre
cp rdrp_placement/duplopiviricetes_ref.aln           alignments/RVMT_Duplopiviricetes_reference.aln.fasta
cp rdrp_placement/query_rows.aln                     alignments/RVMT_placement_query.aln.fasta
cp rdrp_placement/epa_result.jplace                  alignments/RVMT_placement.jplace
cp rdrp_placement/grafted.tre                        alignments/RVMT_placement_grafted.tre
```

# GenBank submission
```bash
seqkit seq assembly/YHK116.final.fasta mito/assembly_rotated/YHK116_mito.fasta > assembly/YHK116.submission.fasta
cat data/ref_genomes/Blastocladia_pringsheimii_YHK116.gff  <(sed 's/\tGeneious\t/\tmfannot\t/' assembly/YHK116.submission.gff) > assembly/YHK116.submission.gff

table2asn -M n -Z -J -c w -t assembly/template.sbt -V b -i assembly/YHK116.submission.fasta -f assembly/YHK116.submission.gff -o assembly/YHK116.submission.sqn -locus-tag-prefix ADBO9I
```

# comparative figure
```bash
# genome_stats, cazyme_classes, repeat_classes, ancestral_traits
Rscript scripts/score_genome_stats.R

Rscript scripts/fig_combined.R         # comparative_genomics, energy_all_genomes
Rscript scripts/fig_viral_elements.R   # viral_elements
```

# submission files
```bash
# submission/: figures and tables under manuscript numbers, plus one workbook
python3 scripts/build_submission.py
```
