set -e

prepare() {
    wget -O REL606.fna.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/017/985/GCA_000017985.1_ASM1798v1/GCA_000017985.1_ASM1798v1_genomic.fna.gz"
    zcat REL606.fna.gz > REL606.fasta

    bwa index REL606.fasta

    mkdir -p data/rel606_db
    cp REL606.fasta data/rel606_db/sequences.fa
    wget -O REL606.gff.gz "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/017/985/GCA_000017985.1_ASM1798v1/GCA_000017985.1_ASM1798v1_genomic.gff.gz"
    zcat REL606.gff.gz > data/rel606_db/genes.gff
    snpEff build -gff3 -v rel606_db -noCheckCds -noCheckProtein
}

analyze() {
    case "$1" in
        SRR2584863)
            read1_url="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/003/SRR2584863/SRR2584863_1.fastq.gz"
            read2_url="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/003/SRR2584863/SRR2584863_2.fastq.gz"
            ;;
        SRR2584866)
            read1_url="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/006/SRR2584866/SRR2584866_1.fastq.gz"
            read2_url="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/006/SRR2584866/SRR2584866_2.fastq.gz"
            ;;
        SRR2589044)
            read1_url="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/004/SRR2589044/SRR2589044_1.fastq.gz"
            read2_url="https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR258/004/SRR2589044/SRR2589044_2.fastq.gz"
            ;;
        *)
            exit 1
            ;;
    esac

    read1="${1}_1.fastq.gz"
    clean_read1="clean_${1}_1.fastq.gz"

    read2="${1}_2.fastq.gz"
    clean_read2="clean_${1}_2.fastq.gz"

    mkdir -p "$1" "$1/fastqc_raw" "$1/fastqc_clean"
    cd "$1"

    wget -O "$read1" "${read1_url}"
    wget -O "$read2" "${read2_url}"
    
    fastqc "$read1" "$read2" --outdir fastqc_raw
    fastp -i "$read1" -I "$read2" -o "$clean_read1" -O "$clean_read2" \
        --detect_adapter_for_pe --qualified_quality_phred 20 --length_required 36 --json fastp.json --html fastp.html
    fastqc "$clean_read1" "$clean_read2" --outdir fastqc_clean
    multiqc . -o multiqc_report

    bwa mem -t 4 ../REL606.fasta "$clean_read1" "$clean_read2" > aln.sam
    samtools view -b aln.sam | samtools sort -o aln.sorted.bam -
    samtools index aln.sorted.bam

    samtools flagstat aln.sorted.bam
    samtools stats aln.sorted.bam | grep ^SN
    samtools depth -a aln.sorted.bam | awk '{sum+=$3} END {print "Mean depth:", sum/NR}'

    bcftools mpileup -f ../REL606.fasta aln.sorted.bam -Ou | bcftools call --ploidy 1 -mv -Oz -o variants.vcf.gz
    tabix -p vcf variants.vcf.gz

    bcftools view variants.vcf.gz | grep -v "^##"

    bcftools stats variants.vcf.gz

    bcftools filter -e 'QUAL<20 || DP<10' variants.vcf.gz -Oz -o variants.filtered.vcf.gz

    bcftools view -H variants.vcf.gz | wc -l
    bcftools view -H variants.filtered.vcf.gz | wc -l

    bcftools stats variants.filtered.vcf.gz

    snpEff -c ../snpEff.config -v rel606_db variants.filtered.vcf.gz > variants.annotated.vcf
    cat variants.annotated.vcf
    cd ..
}

prepare
analyze SRR2584863
analyze SRR2584866
analyze SRR2589044
