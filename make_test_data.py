import pysam
import os

# Create directories
os.makedirs("data", exist_ok=True)

# ---------- 1️⃣ Create GFF files ----------
gff_small = """##gff-version 3
chr1\tRefSeq\tgene\t100\t200\t.\t+\t.\tID=gene0001
chr1\tRefSeq\tgene\t300\t400\t.\t+\t.\tID=gene0002
chr1\tRefSeq\tgene\t500\t600\t.\t+\t.\tID=gene0003
"""

gff_medium = """##gff-version 3
chr1\tRefSeq\tgene\t100\t200\t.\t+\t.\tID=gene0001
chr1\tRefSeq\tgene\t300\t400\t.\t+\t.\tID=gene0002
chr1\tRefSeq\tgene\t500\t600\t.\t+\t.\tID=gene0003
chr1\tRefSeq\tgene\t700\t800\t.\t+\t.\tID=gene0004
chr1\tRefSeq\tgene\t900\t1000\t.\t+\t.\tID=gene0005
"""

with open("data/ecoli_genes_small.gff", "w") as f:
    f.write(gff_small)
with open("data/ecoli_genes_medium.gff", "w") as f:
    f.write(gff_medium)

# ---------- 2️⃣ Helper to create BAMs ----------
def create_test_bam(filename, n_reads_per_gene, upreg_gene=None):
    """Create a small test BAM with reads aligned to gene regions and properly sorted."""
    unsorted_bam = filename.replace(".bam", "_unsorted.bam")
    header = {"HD": {"VN": "1.0"}, "SQ": [{"LN": 2000, "SN": "chr1"}]}

    with pysam.AlignmentFile(unsorted_bam, "wb", header=header) as outf:
        for i, (start, end) in enumerate([(100,200),(300,400),(500,600),(700,800),(900,1000)]):
            gene_id = f"gene000{i+1}"
            n_reads = n_reads_per_gene
            if upreg_gene == gene_id:
                n_reads *= 2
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

    # Sort and index
    pysam.sort("-o", filename, unsorted_bam)
    os.remove(unsorted_bam)
    pysam.index(filename)

# ---------- 3️⃣ Create minimal BAMs ----------
create_test_bam("data/control_small.sorted.bam", n_reads_per_gene=2)
create_test_bam("data/treatment_small.sorted.bam", n_reads_per_gene=2, upreg_gene="gene0002")

# ---------- 4️⃣ Create medium BAMs ----------
create_test_bam("data/control_medium.sorted.bam", n_reads_per_gene=50)
create_test_bam("data/treatment_medium.sorted.bam", n_reads_per_gene=50, upreg_gene="gene0003")

# ---------- 5️⃣ Create sample info TSVs ----------
samples_small = """bam_path\tsample_type
data/control_small.sorted.bam\tcontrol
data/treatment_small.sorted.bam\ttreatment
"""
samples_medium = """bam_path\tsample_type
data/control_medium.sorted.bam\tcontrol
data/treatment_medium.sorted.bam\ttreatment
"""

with open("data/samples_small.tsv", "w") as f:
    f.write(samples_small)
with open("data/samples_medium.tsv", "w") as f:
    f.write(samples_medium)

print("✅ Test files created in ./data/")
