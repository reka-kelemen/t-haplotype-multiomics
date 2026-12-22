We used the following genomic sequencing samples from the study of Harr et al. 2016:

|Accession Number | Genotype | Source location |
| -------- | ------- | ------- |
| ERR1124330 | +/t | Czechia |
| ERR1124331 | +/t | Czechia |
| ERR1124332 | +/+ | Czechia |
| ERR1124333 | +/t | Czechia |
| ERR1124334 | +/+ | Czechia |
| ERR1124336 | +/+ | Czechia |
| ERR1124340 | +/t | Kazakhstan |
| ERR1124341 | +/+ | Kazakhstan |
| ERR1124342 | +/+ | Kazakhstan |
| ERR1124344 | +/t | Kazakhstan |
| ERR899393 | +/+ | Germany |
| ERR899397 | +/t | Germany |
| ERR899401 | +/+ | France |
| ERR899402 | +/t | France |
| ERR899403 | +/t | France |
| ERR899404 | +/t | France |
| ERR899405 | +/+ | France |
| ERR899406 | +/+ | France |
| SAMEA941304 | +/t | India |
| SAMEA941325 | +/t | India |
| SAMEA941333 | +/+ | India |
| SAMEA941347 | +/t | India |
| SAMEA941348 | +/+ | India |
| SAMEA941324 | +/+ | India |

For each of the 12 t-carrier and 12 non-carrier sample from the study of Harr et al. 2016 (https://www.nature.com/articles/sdata201675), we mapped the forward reads to the Ppp1r2 contig assembled from the reads extracted from t-haplotype-carrying haploid spermatids:

```
module load samtools
module load bwa-mem2

bwa-mem2 index -p Ppp1r2_contig_t_TRINITY_DN3902_c0_g1_i3_index Ppp1r2_contig_t_TRINITY_DN3902_c0_g1_i3.fa

for id in *.fastq
do
bwa-mem2 mem -t 20 Ppp1r2_contig_t_TRINITY_DN3902_c0_g1_i3_index $id | samtools view -b -o temp.bam
samtools sort --threads 10 -o temp_sorted.bam temp.bam
samtools rmdup --reference Ppp1r2_contig_t_TRINITY_DN3902_c0_g1_i3.fa temp_sorted.bam ${id%%_*}_Ppp1r2_contig_t_TRINITY_DN3902_c0_g1_i3.bam
samtools index ${id%%_*}_Ppp1r2_contig_t_TRINITY_DN3902_c0_g1_i3.bam
rm temp*bam
```
