import pysam
import argparse
import glob
import os
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu

# Assuming any pair of GFF and BAM files have matching contig names


def gff_gene_library(file_name=None):
    genes = {}
    if(file_name == None):
        return genes
    with open(file_name) as gff:
        for line in gff:
            # Skip comment lines
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            # Can add more lines to skip(incomplete lines?)

            # Instantiate variable names for each tsv type
            sequence_region, source, feature, start, end, score, strand, phase, attributes = fields

            # Extract the gene id from each gene type feature
            if feature == 'gene':
                gene_id = None
                # Find the gene id in annotations, typically at the front
                for attr in attributes.split(';'):
                    if attr.startswith('ID='):
                        gene_id = attr.split('=')[1]
                        break
                
                # Gene id != None (i.e we found one)
                # Create a library, keys in genes dictionary are dictionaries
                # Storing key-value pairs of seq region name, start, end
                if gene_id:
                    genes[gene_id] = {
                        'region': sequence_region,
                        'start': int(start),
                        'end': int(end)
                    }
    return genes

gene_dict = gff_gene_library('data/ecoli_genes.gff')
# print(gene_dict)
# Counting reads per gene in a given bam file
# Note requirements: read mapping quality >=10
# : gene features need to overlap by >= 50%, not just any
def count_reads_per_gene(gene_dict, bam_file):
    """
    Count reads overlapping each gene in a BAM file with these rules:
    - Only reads with mapping_quality >= 10
    - Only count reads overlapping >=50% of their length
    - For paired-end reads, count each fragment only once
    Returns a dict: {gene_id: read_count}
    """
    counts = {}

    bamfile = pysam.AlignmentFile(bam_file, "rb")  # rb = read BAM

    for gene_id, info in gene_dict.items():
        sequence_region, start, end = info["region"], info["start"], info["end"]
        read_count = 0
        counted_fragments = set() # store the unique double counted fragments?

        for read in bamfile.fetch(sequence_region, start, end):
            
            # filter out low quality and unmapped reads
            if read.is_unmapped and read.mapping_quality < 10: # REQ
                continue

            # Only count paired end fragments once, make a list of these unique reads
            fragment_id = read.query_name if read.is_paired else None # frag_id = frag. query name
            if fragment_id: # if its paired(all are)...
                if fragment_id in counted_fragments: # already counted this fragment
                    continue
                counted_fragments.add(fragment_id)

            # Computes the actual number of bases that overlap between the read and the gene.
            overlap_start = max(read.reference_start, start)
            overlap_end = min(read.reference_end, end)
            overlap_len = max(0, overlap_end - overlap_start)

            # Count only if overlap >= 50% of read length
            if overlap_len / read.query_length >= 0.5:
                read_count += 1

        counts[gene_id] = read_count
    bamfile.close()
    return counts

# We want a method that takes in a dataframe, filters(low pass), normalizes counts(TPM)
# Make a new df w/ cols (gene_id, mean_control, median_control, mean_treatment, median_treatment, log2_fold_change, p_val)
def process_gene_counts(df, min_reads=10):
    """
    Filter low-count genes and normalize to TPM.

    Parameters:
    -----------
    df : pd.DataFrame
        Raw counts with genes as rows and samples as columns.
    min_total : int
        Minimum sum across all samples to keep a gene.

    Returns:
    --------
    tpm_df : pd.DataFrame
        TPM-normalized counts, filtered.
    """
    # 1. New dataframe that only includes rows that have enough reads
    df = df[df.sum(axis=1) >= min_reads].copy()

    # 2. TPM normalization
    # TPM formula: tpm_i = (count_i / sum_counts) * 1e6 per sample
    # df.sum(axis=0) sums the total counts for a sample
    # axis=1: align Series index with columns of DataFrame
    # axis=0: align Series index with rows of DataFrame    
    scaled_df = df.div(df.sum(axis=0), axis=1) * 1e6
    # Above, sum down rows for df, makes a series, divide the dataframe by this series across its columns

    # Now extract statistical values

    

    # split control from treatment columns(2 new dfs)
    control_df = scaled_df.filter(like='control')
    treatment_df = scaled_df.filter(like='treatment')

    results = []

    for gene_id in scaled_df.index:
        control_vals = control_df.loc[gene_id].values # select row for each control gene id, 
        treatment_vals = treatment_df.loc[gene_id].values # select row for each treatment gene id
        # .values makes pandas series into numpy array(better for computation)

        # Compute mean & median for each condition(numpy)
        mean_control = np.mean(control_vals)
        mean_treatment = np.mean(treatment_vals)
        median_control = np.median(control_vals)
        median_treatment = np.median(treatment_vals)

        # Fold2 change between treatment and control means, log2 ratio of treatment/control
        # Avoid divide-by-zero using small pseudocount (SHOULDN"T NEED AS matrix has counts 10 or greater)
        log2fc = np.log2((mean_treatment) / (mean_control))

        # Mann-Whitney U test (nonparametric, robust for RNA-seq)
        try:
            _, p_value = mannwhitneyu(treatment_vals, control_vals, alternative="two-sided")
        except ValueError:
            p_value = np.nan  # happens if one group is all identical
        
        results.append({
            "gene_id": gene_id,
            "mean_control": mean_control,
            "median_control": median_control,
            "mean_treatment": mean_treatment,
            "median_treatment": median_treatment,
            "log2FC": log2fc,
            "p_value": p_value
        })

    # Combine all results into a DataFrame
    stats_df = pd.DataFrame(results).set_index("gene_id")
    return stats_df

def main():
    parser = argparse.ArgumentParser(
        description="Count reads per gene from BAM files using a GFF annotation and a sample info TSV."
    )
    parser.add_argument("sample_info", help="TSV file with columns: bam_path, condition")
    parser.add_argument("gff", help="GFF file with gene annotations")
    parser.add_argument("output_dir", help="Directory to write output gene_counts.tsv")
    
    args = parser.parse_args() # read command line input and store in 'args'

    # Create output directory if it doesn't exist
    os.makedirs(args.output_dir, exist_ok=True)

    # Load sample info
    samples_df = pd.read_csv(args.sample_info, sep="\t")

    # Ensure samples.tsv correct format
    if "bam_path" not in samples_df.columns or "sample_type" not in samples_df.columns:
        raise ValueError("Sample TSV must contain columns: bam_path, condition")

    # Expand wildcards in BAM paths
    bam_paths = [] # Store all the bam paths in sample df
    for path in samples_df["bam_path"]:
        bam_paths.extend(glob.glob(path))
    if not bam_paths:
        raise FileNotFoundError("No BAM files found with given pattern(s).")

    # Describe features of gene_dict(for our gff file)
    print(f"Parsing GFF: {args.gff}")
    gene_dict = gff_gene_library(args.gff)
    print(f"Found {len(gene_dict)} genes in annotation.")
    
    # Count reads for each BAM file passed to bam_paths
    # dictionary w/key-value pairs being
    # name of bam file, and a dictionary of the gene_id: counts
    all_counts = {}
    for bam in bam_paths:
        # extract the name of the file(remove .bam)
        sample = os.path.basename(bam).replace(".bam", "")
        print(f"Counting reads for {sample}...")

        counts = count_reads_per_gene(gene_dict, bam)
        all_counts[sample] = counts
    
    # Convert to matrix (genes × samples)
    df = pd.DataFrame(all_counts)
    df.index.name = "gene_id"

    # Creates statistical results df
    stats_df = process_gene_counts(df)


    # Create path for gene counts and write to file
    output_file = os.path.join(args.output_dir, "gene_counts.tsv")
    df.to_csv(output_file, sep="\t")
    
    # Define output path for stats file (same output directory), write to file
    stats_file = os.path.join(args.output_dir, "differential_expression.tsv")
    stats_df.to_csv(stats_file, sep="\t", index=True)  
    
    print(f"\nDone: Wrote gene count matrix to {output_file}")
    print(f"Done: Wrote differential expression  matrix to {stats_file}")
    



if __name__ == "__main__":
    main()


