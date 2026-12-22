# Appending *t*-haplotype-specific sequences to the mouse reference genome

We created a pseudo-reference sequence for the *t*-haplotype by substituting *t*-haplotype-specific single nucleotide and INDEL variants, identified in [Kelemen and Vicoso 2018], into the *Mus musculus* reference genome (GRCm39).

    bcftools index ERR899402_Tcomplex_tHaplSubset_ConvertedToGRCm39.vcf.gz
    samtools faidx Mus_musculus.GRCm39.dna.primary_assembly.fa 17:5000000-40000000 >
     Mus_musculus.GRCm39.dna.primary_assembly_tcomplex.fa
    bcftools consensus -H 2 -f Mus_musculus.GRCm39.dna.primary_assembly_tcomplex.fa -o Pseudo-t-haplotype.fa
     ERR899402_Tcomplex_tHaplSubset_ConvertedToGRCm39.vcf.gz

We concatenated the GRCm39 reference genome with the above generated pseudo-*t*-haplotype sequence, and the trascript sequences of two *t*-haplotype-specific gene duplicates, *Ppp1cb<sup>t</sup>* and *Rnpepl1<sup>t</sup>*, identified in [Kelemen et al. 2022]. We also appended *t*-haplotype-specific *Smok<sup>Tcr</sup>* sequence identified by [Herrmann et al. 1999].

# Creating a GTF file for the pseudo-*t*-haplotype sequence

We looped through each exon of the reference chromosome 17 and used the tool BLAT to find the coordinates of the best hit on the pseudo-*t*-haplotype:

```
awk '$3=="exon"&&$1=="17"&&$4>5000000&&$5<40000000' Mus_musculus.GRCm39.110.filtered.gtf > Mus_musculus.GRCm39.110.filtered.exon.tcomplex.gtf

id=$(printf "%02d" $SLURM_ARRAY_TASK_ID)
istart=$(( SLURM_ARRAY_TASK_ID * 1000 + 1))
iend=$(( istart + 1000 - 1))
sed -n ${istart}','${iend}'p' Mus_musculus.GRCm39.110.filtered.exon.tcomplex.gtf > SubdividedGTFs/exon${id}.gtf

cd SubdividedGTFs

while read line
do
genename=$(echo $line | awk '{split($0,a,"gene_name \"");print a[2]}' | awk '{split($0,b,"\";");print b[1]}')
transcriptid=$(echo $line | awk '{split($0,a,"transcript_id \"");print a[2]}' | awk '{split($0,b,"\";");print b[1]}')
seqtype=$(echo $line | awk '{print $3}')
startCoord=$(echo $line | awk '{print $4}')
endCoord=$(echo $line | awk '{print $5}')
strand=$(echo $line | awk '{print $7}')
samtools faidx ../Mus_musculus.GRCm39.dna.primary_assembly.fa 17:$startCoord-$endCoord > temp${id}.fa
blat ../Pseudo-t-haplotype.fa temp${id}.fa -t=dna -q=dna -out=psl tempHit${id}.psl
sort -k 10 tempHit${id}.psl > tempHit${id}_sorted.psl
perl ../besthitblat.pl tempHit${id}_sorted.psl
TstartCoord=$(tail -n +2 tempHit${id}_sorted.psl.besthit | head -n1 | cut -f 16)
TendCoord=$(tail -n +2 tempHit${id}_sorted.psl.besthit | head -n1 | cut -f 17)
echo -e tHaplotype"\t"Kelemen2018"\t"$seqtype"\t"$TstartCoord"\t"$TendCoord"\t"."\t"$strand"\t"."\t"gene_name \"t-${genename}\"\; gene_id \"t-${genename}\"\; transcript_id \"t-$transcriptid\" >> exon${id}t.gtf
done < exon${id}.gtf
rm temp*

```
We also added entries for the t-Ppp1cb, t-Rnpepl1 and SmokTcr genes into this GTF file.
