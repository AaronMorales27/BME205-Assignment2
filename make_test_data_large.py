import pysam
import os
import random

# ---------- Setup ----------
os.makedirs("data", exist_ok=True)

# ---------- 1️⃣ Create GFF ----------
gff_large = """##gff-version 3
chr1\tRefSeq\tgene\t100\t200\t.\t+\t.\tID=gene0001
chr1\tRefSeq\tgene\t300\t400\t.\t+\t.\tID=gene0002
chr1\tRefSeq\tgene\t500\t600\t.\t+\t.\tID=gene0003
chr1\tRefSeq\tgene\t700\t800\t.\t+\t.\tID=gene0004
chr1\tRefSeq\tgene\t900\t1000\t.\t+\t.\tID=gene0005
"""
with open("data/ecoli_genes_large.gff", "w") as f:
    f.write(gff_large)


# ---------- 2️⃣ Helper to create BAMs ----------
def create_test_bam(filename, n_reads_per_gene, upreg_gene=None, noise=0.1):
    """Create sorted BAM with optional upregulated gene and replicate noise."""
    unsorted_bam = filename.replace(".bam", "_unsorted.bam")
    header = {"HD": {"VN": "1.0"}, "SQ": [{"LN": 2000, "SN": "chr1"}]}

    with pysam.AlignmentFile(unsorted_bam, "wb", header=header) as outf:
        for i, (start, end) in enumerate([(100,200),(300,400),(500,600),(700,800),(900,1000)]):
            gene_id = f"gene000{i+1}"

            # base read count ± noise
            base = int(n_reads_per_gene * (1 + random.uniform(-noise, noise)))
            n_reads = base * (3 if upreg_gene == gene_id else 1)

            for j in range(n_reads):
                a = pysam.AlignedSegment()
                a.query_name = f"read_{gene_id}_{j}"
                a.query_sequence = "A" * 50
                a.flag = 0
                a.reference_id = 0
                a.reference_start = start + (j % 20)
                a.mapping_quality = 60
                a.cigar = ((0, 50),)
                a.query_qualities = pysam.qualitystring_to_array("I" * 50)
                outf.write(a)

    pysam.sort("-o", filename, unsorted_bam)
    os.remove(unsorted_bam)
    pysam.index(filename)


# ---------- 3️⃣ Generate 5 replicates per condition ----------
for i in range(1, 6):
    create_test_bam(f"data/control_rep{i}.sorted.bam", n_reads_per_gene=50)
    create_test_bam(f"data/treatment_rep{i}.sorted.bam", n_reads_per_gene=50, upreg_gene="gene0003")


# ---------- 4️⃣ Create sample info TSV ----------
samples_large = "bam_path\tsample_type\n"
for i in range(1, 6):
    samples_large += f"data/control_rep{i}.sorted.bam\tcontrol\n"
for i in range(1, 6):
    samples_large += f"data/treatment_rep{i}.sorted.bam\ttreatment\n"

with open("data/samples_large.tsv", "w") as f:
    f.write(samples_large)

print("✅ Large test dataset created in ./data/")
