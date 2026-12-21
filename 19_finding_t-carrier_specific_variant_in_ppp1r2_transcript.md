
For each of the 12 t-carrier and 12 non-carrier sample from the study of Harr et al. 2016, we mapped the forward reads to the Ppp1r2 contig assembled from the reads extracted from t-haplotype-carrying haploid spermatids:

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
