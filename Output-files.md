TumGenomSim can output two different kinds of genomic data, (1) HTS data in the form of sequencing reads (SAM format) and (2) read counts at variant loci (VCF format). Each of these output data types is used at different stages of a genomic analysis pipeline. The detection of somatic variants, for instance, uses sequencing reads. Likewise, to estimate allele-specific copy number states, aligned sequencing reads are the typical input data. In contrast, clonal deconvolution most commonly uses read counts at variant loci as input data. This data type has the advantage that it requires much fewer resources to store and process in comparison to complete sequencing reads. Therefore, it may be advantageous to directly simulate read counts without going through the whole process of read mapping and variant detection.

# HTS sequencing reads (SAM)
Multiple tools have been developed to simulate sequencing reads based on a reference genome \citep{Escalona2016}. To generate sequencing reads output data, I integrated ART \citep{Huang2012} into the simulation workflow. However, ART is not able to include mutations at defined allele frequencies into the reads. To add this functionality, TumGenomSim spikes mutations into ART-generated reads. Further, ART is able to simulate sequencing reads at a defined, uniform coverage. To simulate sequencing reads at variable coverage, depending on the local copy number state, ART needs to be executed multiple times.

After simulation, TumGenomSim assigns each read pair to a clone and a segment copy that overlaps the location from which the read pair was sampled. Next, germline and somatic variants are spiked into the reads according to the clone’s mutation profile for that segment copy. An example of the final output SAM file is shown below. Output SAM files contain a read group for each clone, and individual read alignments are assigned the corresponding read group during variants spike-in.

Example output SAM file of sequencing reads:

    @RG     ID:C1   SM:C1   LB:R1   PL:Illumina     PU:HiSeq2500
    @RG     ID:C2   SM:C2   LB:R1   PL:Illumina     PU:HiSeq2500
    @RG     ID:C3   SM:C3   LB:R1   PL:Illumina     PU:HiSeq2500
    @RG     ID:C4   SM:C4   LB:R1   PL:Illumina     PU:HiSeq2500
    @RG     ID:C5   SM:C5   LB:R1   PL:Illumina     PU:HiSeq2500
    @RG     ID:C6   SM:C6   LB:R1   PL:Illumina     PU:HiSeq2500
    @RG     ID:N    SM:N    LB:R1   PL:Illumina     PU:HiSeq2500
    @SQ     SN:chr1 LN:3000000``
    chr1_0_3000000_0-341700 83      chr1    2311987 99      100=    =       2311585 -502    AATTATTTCATCATCATCCATTAGAAACGTAGGCAGTAGGCGTACTTGGAAGTGCCAGCTCTTCGTACATTTGTACAGCCTTTTGAAGAACTTCGCTCTC    DGGGGGD/GGGGGGGGGGGGDGFGGGGG<DGGGGDG/GGGGGG1GFGGEGGGGGGGFGGFGGGGGGGG>GGGGFBG<GGGGGGGGGGGGGGGGGG<CBCC    RG:Z:C1
    chr1_0_3000000_0-341700 163     chr1    2311585 99      100=    =       2311987 502     GAGTCCGAAGTTCGGCCTTAAGGATTCTAGAATCGAGATAGCGATTCTTTACCCGACTTCTAATGAATCACTGATTTAACTACCGATATGTGCTACAGGC    CCBCBGGGGG@@GG1GGGGG>GG@GGGGGGGGG>B=GG1EGBGFGGGG@GGFGEGB/GGGGGGGGGGGGGGGGGGGGGFG@BEGGGGG>GGGGF/=GGGD    RG:Z:C1

2.2.5.2 Read count data (VCF)
Generating read count data involves the simulation of total read depth and the number of reads carrying the alternative (ALT) allele. The expected total read depth is a function of the mean sequencing depth (a user parameter in TumGenomSim) and the copy number state at the given locus. Being count data, read depth values could be sampled from a Poisson distribution. However, in practice, it has been observed \citep{Bentley2008} that real sequencing data violate the Poisson attributes of equal mean and variance, an effect called overdispersion. A better fit distribution is the negative binomial (NB) distribution \citep{Miller2011} which explicitly allows for overdispersion. Thus, given the expected depth at an SNV, the actual depth is sampled by TumGenomSim from a negative binomial distribution. 

TumGenomSim determines the ALT read count for a given SNV in a sample using the cellular prevalence of the mutation and the allele-specific local copy number of the locus.

For each regional sample, TumGenomSim writes a separate read count VCF (Fig. 2.5). Read counts are reported in the FORMAT fields “DP” (total read depth) and “AD” (allelic depth). The AD field contains the read count for the REF allele plus all ALT alleles. Further, in the ID column, simulated germline and somatic variants are labeled with their variant ids (germline SNPs are prefixed with “g”, SNVs with “s”). Positions that do not correspond to any simulated variant, i.e., sequencing errors, have a “.” in the ID column.

Figure 2.5. Example output VCF file of read counts at variant loci.
##fileformat=VCFv4.1
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depth">
##contig=<ID=chr1,length=1000000>
##contig=<ID=chr10,length=1000000>
##contig=<ID=chr2,length=1000000>
##contig=<ID=chr3,length=1000000>
##contig=<ID=chr4,length=1000000>
##contig=<ID=chr5,length=1000000>
##contig=<ID=chr6,length=1000000>
##contig=<ID=chr7,length=1000000>
##contig=<ID=chr8,length=1000000>
##contig=<ID=chr9,length=1000000>
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  R1
chr1    165     g4000   C       A,G     .       PASS    .       DP:AD   32:25,6,1
chr1    1430    g5632   G       A       .       PASS    .       DP:AD   55:17,38
chr1    1461    .       A       T       .       PASS    .       DP:AD   36:33,3
chr1    1498    s195    G       A       .       PASS    .       DP:AD   47:40,7
chr1    1723    g8798   A       G       .       PASS    .       DP:AD   54:41,13

2.2.5.3 Germline mutations (VCF)
TumGenomSim stores the simulated germline variants in the single-sample VCF file “germline.vcf” (example output in Fig. 2.6). The sample column named “germline” contains the genotype (FORMAT field “GT”) “0/1” for heterozygous SNPs and “1/1” for homozygous ones. All germline variants are assigned the same PHRED genotype quality (GQ) of 60.

Figure 2.6. Example VCF output file of simulated germline variants.
##fileformat=VCFv4.1
##fileDate=2020-8-21
##source=TumGenomSim v1.2.0
##contig=<ID=chr1, length=1000000>
##contig=<ID=chr2, length=1000000>
##contig=<ID=chr3, length=1000000>
##contig=<ID=chr4, length=1000000>
##contig=<ID=chr5, length=1000000>
##contig=<ID=chr6, length=1000000>
##contig=<ID=chr7, length=1000000>
##contig=<ID=chr8, length=1000000>
##contig=<ID=chr9, length=1000000>
##contig=<ID=chr10, length=1000000>
##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples With Data">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  germline
chr1    165     g4000   C       A       .       PASS    NS=1    GT:GQ   0/1:60
chr1    1430    g5632   G       A       .       PASS    NS=1    GT:GQ   0/1:60
chr1    1723    g8798   A       G       .       PASS    NS=1    GT:GQ   0/1:60
chr1    1967    g6906   T       G       .       PASS    NS=1    GT:GQ   1/1:60
chr1    2869    g8760   C       T       .       PASS    NS=1    GT:GQ   0/1:60

2.2.5.4 Somatic mutations (VCF)
TumGenomSim stores the simulated somatic variants in the multi-sample VCF file “somatic.vcf” (example output in Fig. 2.7). In this case, each column after “FORMAT” represents a clone. The clone columns contain in the GT field “0/0” if the variant is not present in that clone, or “0/1” if the clone carries the variant. As with germline variants, all somatic genotypes are assigned the same GQ of 60.

Figure 2.7. Example VCF output file of simulated somatic variants.
##fileformat=VCFv4.1
##fileDate=2020-8-21
##source=CloniPhy v1.1.0
##contig=<ID=chr1, length=1000000>
##contig=<ID=chr2, length=1000000>
##contig=<ID=chr3, length=1000000>
##contig=<ID=chr4, length=1000000>
##contig=<ID=chr5, length=1000000>
##contig=<ID=chr6, length=1000000>
##contig=<ID=chr7, length=1000000>
##contig=<ID=chr8, length=1000000>
##contig=<ID=chr9, length=1000000>
##contig=<ID=chr10, length=1000000>
##INFO=<ID=NS,Number=1,Type=Integer,Description="Number of Samples With Data">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
#CHROM  POS     ID      REF     ALT     QUAL    FILTER  INFO    FORMAT  healthy clone_1 clone_2 clone_3 clone_4
chr1    1498    s195    G       A       .       PASS    NS=10   GT:GQ   0/0:60  0/1:60  0/1:60  0/1:60  0/1:60
chr1    2074    s1973   C       T       .       PASS    NS=10   GT:GQ   0/0:60  0/0:60  0/0:60  0/0:60  0/1:60
chr1    5007    s3105   G       A       .       PASS    NS=10   GT:GQ   0/0:60  0/0:60  0/0:60  0/0:60  0/0:60
chr1    5020    s3971   T       C       .       PASS    NS=10   GT:GQ   0/0:60  0/0:60  0/0:60  0/0:60  0/0:60
chr1    5041    s3794   G       A       .       PASS    NS=10   GT:GQ   0/0:60  0/0:60  0/0:60  0/0:60  0/0:60

2.2.5.5 Copy number variants (TSV)
Somatic copy number events are written to file “somatic.cnv.tsv”. An example is shown in Fig. 2.8. The columns reported in this file are:
id_cnv: numeric identifier of CNV event (in sequence with SNVs),
class: “DEL”: deletion (loss), “CPY”: copy (gain)
scope: CNV type (“tel”: telomeric, “foc”: focal, “chr”: chromosome, “WGS”: whole genome duplication
chr: chromosome affected
pos_start: start of affected region (1-based, inclusive)
pos_end: end of affected region (1-based, exclusive)
length: length of region that was deleted/copied
allele: which of the two original alleles was affected (“A”: paternal allele, “B” maternal allele)
direction: “-”: copied sequence inserted upstream; “+” copied sequence inserted downstream (only applies to copy events)

Importantly, the identifiers are in sequence, that is CNVs with lower ids happened before CNVs with higher ids. Also CNVs and SNVs share the same sequence, that is SNV “s163” happened after CNV “162”. 

Figure 2.8. Example output file of simulated somatic copy number variants.
id_cnv  class   scope   chr     pos_start       pos_end length  allele  direction
162     DEL     tel     chr9    998450  1000000 1550    A       +
187     CPY     tel     chr9    1       24468   24467   A       -
248     CPY     foc     chr4    359425  361214  1789    B       -
290     DEL     foc     chr9    805038  808452  3414    A       +
370     DEL     foc     chr8    8481    10925   2444    B       +
441     CPY     tel     chr3    998891  1000000 1109    A       -
451     DEL     tel     chr10   1       1131    1130    A       -

2.2.5.6 Copy number (BED)
The copy number (CN) state for each genomic region is documented separately for each clone and regional sample (which can contain mixtures of clones). The CN is recorded separately for the maternal (A) and paternal (B) allele. An example for the resulting BED files is shown in Fig. 2.9 and Fig. 2.10.

The columns of the BED files contain the following information:
chromosome
start position (1-based, inclusive)
end position (1-based, exclusive)
CN of A allele
CN of B allele

Figure 2.9. Example BED output file of local copy number state of a clone genome.
chr1    1       1000001 1.00    1.00
chr2    1       263103  1.00    1.00
chr2    263103  264219  0.00    1.00
chr2    264219  1000001 1.00    1.00
chr3    1       998891  1.00    1.00
chr3    998891  1000000 2.00    1.00
chr3    1000000 1000001 1.00    1.00
chr4    1       359425  1.00    1.00
chr4    359425  361214  1.00    2.00
chr4    361214  1000001 1.00    1.00

Figure 2.10. Example BED output file of local copy number state of a sample.
chr1    1046    3504    1.24    0.84
chr1    3504    124006  1.18    0.84
chr1    124006  127052  1.00    0.84
chr1    127052  145054  1.18    0.84
chr1    145054  146463  1.95    0.84
chr1    146463  559638  1.18    0.84
chr1    559638  561146  1.18    0.77
chr1    561146  1000001 1.18    0.84
chr2    1       1660    1.00    0.74
chr2    1660    203248  1.00    1.00
chr2    203248  213246  1.00    0.82
chr2    213246  263103  1.00    1.00
chr2    263103  264219  0.34    1.00
2.2.5.7 Clone tree (NEXUS)
TumGenomSim writes the clone tree to a NEXUS \citep{Maddison1997} file “clones.nex” which contains both the tree structure and the differential mutation genotypes.

The NEXUS file is divided into two blocks, 1) a “DATA” block which contains the incidence matrix and 2) a “TREES” block which contains the clone tree. The incidence matrix has a row for each clone and a column for each mutation (SNVs and CNVs) and contains a “1” if a mutation occurred first on the branch leading to that clone, and a “0” otherwise. The clone tree is reported in Newick format.

Figure 2.11. Example NEXUS output file of clone tree structure and mutation incidence matrix.
#NEXUS
BEGIN DATA;
  Dimensions ntax=10 nchar=5058;
  Format datatype=standard;
  Matrix
    ['1's indicate on which branch a mutation *first* occurred]
        I0      000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
        healthy 000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
        clone_1 111111111111111111111111111111111111111111111111111111111111111111111111111111111111...
        clone_2 000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
        clone_3 000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
        clone_4 000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
        clone_6 000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
        clone_7 000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
        clone_9 000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
        clone_5 000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
        clone_8 000000000000000000000000000000000000000000000000000000000000000000000000000000000000...
 
  ;
END;
BEGIN TREES;
  Tree clones = (healthy:0,(((clone_4:594,clone_6:551,clone_7:571,clone_9:555)clone_3:569,(clone_8:560)clone_5:570)clone_2:583)clone_1:505)I0:0;
END;

In the example shown in Fig. 2.11, the incidence matrix is truncated. Since clone_1 is the most ancestral clone in the tree, and the first 505 mutations happened on the branch leasing to clone_1, all of the first 84 mutations have a “1” in the “clone_1” row and a “0” for other clones.
2.2.5.8 Mutation matrix (CSV)
The mutation matrix “mm.csv” has a row for each clone and a column for each mutation SNVs and CNVs) and contains a “1” if that clone carries that mutation, and “0” otherwise. The first column contains the name of the clone. An example of a mutation matrix is shown in Fig. 2.12.

Figure 2.12. Example NEXUS output file of clone tree structure and mutation incidence matrix.
healthy,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,...
clone_1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,...
clone_2,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,...
clone_3,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,...
clone_4,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,...
clone_6,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,...
clone_7,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,...
clone_9,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,...
clone_5,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,...
clone_8,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,...

In Figure xxx, only the first 46 mutations are shown. Since the first -- that is, early --  mutations are shared by all clones, the mutation matrix contains only “1”s for all clones, and “0”s for the “healthy” clone.
2.2.5.9 Genomic segment copies
The genomic segment copies which clone genomes are made of are written to a tab-delimited file “segments.tsv”. This file contains the following columns:
chromosome id: segment is located on this chromosome
start position (1-based, inclusive)
end position (1-based, exclusive)
clone id: segment belongs to this clone’s genome
allele: “A” - maternal allele, “B” - paternal allele
segment copy id: unique identifier of segment copy
An example is shown in Fig. 2.13.

Figure 2.13. Example TSV output file of genomic segment copies.
chr1    1       1000001 clone_1 A       f3cbfeb6-020f-4688-b4be-b88d9d48a322
chr1    1       1000001 clone_1 B       f3bb1710-821b-4bff-b869-a5cb8aa10b49
chr2    1       263103  clone_1 A       48d34f90-a040-4ce2-9838-e026a1c34482
chr2    264219  1000001 clone_1 A       fc7d49a6-34a0-4ec1-87a2-95ab5fb1a97a
chr2    1       1000001 clone_1 B       1323b517-df3a-4fbf-bb76-3ad696e8a431
chr3    1       998891  clone_1 A       0e00032a-f79e-4862-bc5a-789b0b75ce5d
chr3    998891  1000000 clone_1 A       f31bcc3e-f32a-4ab7-be5f-b313d4068562
chr3    998891  1000001 clone_1 A       bb3c9e85-e179-43a4-9d2b-0e2c860bf302
chr3    1       1000001 clone_1 B       cf1c3a7d-5903-413e-898a-a9023626ed37
chr4    1       1000001 clone_1 A       5a1ff92a-8fff-4154-975a-ed3260094934
chr4    1       359425  clone_1 B       2503feae-ada9-4ec4-b098-ca62ea07eb9e
chr4    359425  361214  clone_1 B       fd67129f-a41c-4b53-b9f4-ccc030f5aa43
chr4    359425  1000001 clone_1 B       ec3c7d21-3a69-4654-b55d-15f61f610969


2.2.5.10 Variant-segment copy assignment
Information about which variants (only SNPs and SNVs) are located on which segment copies is recorded in a TSV file “segment_vars.tsv”. This file contains the following columns:
segment copy id
variant id
chromosome id
reference position in chromosome
REF allele
ALT allele

An example is shown in Fig. 2.14.

Figure 2.14. Example TSV output file of variant-to-segment mapping.
48d34f90-a040-4ce2-9838-e026a1c34482    g9725   chr2    8426    A       G
48d34f90-a040-4ce2-9838-e026a1c34482    g9731   chr2    62310   A       T
48d34f90-a040-4ce2-9838-e026a1c34482    g9862   chr2    200360  G       T
48d34f90-a040-4ce2-9838-e026a1c34482    g9985   chr2    2930    A       T
48d34f90-a040-4ce2-9838-e026a1c34482    g9986   chr2    212041  T       A
48d34f90-a040-4ce2-9838-e026a1c34482    s14     chr2    2694    T       A
48d34f90-a040-4ce2-9838-e026a1c34482    s75     chr2    23339   C       A
48d34f90-a040-4ce2-9838-e026a1c34482    s161    chr2    156100  C       T
48d34f90-a040-4ce2-9838-e026a1c34482    s172    chr2    89816   G       A
48d34f90-a040-4ce2-9838-e026a1c34482    s267    chr2    22360   T       C
