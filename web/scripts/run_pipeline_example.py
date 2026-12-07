"""Run the A-site IP pipeline directly (no web app) on local files.

Usage, from the web/ directory:  python scripts/run_pipeline_example.py
Edit the paths below to point at your data.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "aipservice"))
from aip import run_offset, run_profile  # noqa: E402

folder = "../../../scratch"
bam_file = "../../../aip-files/input/default/Simulated_profiles_23_27_frames_0_1_offset_15.sam"
annotation_file = "../../../aip-files/input/default/Selected_50_genes_23_27_frames_0_1_offset_15.tab" 
fasta_file = "../../../aip-files/input/default/sacCer3_R64-2-1_genome.fa"
offset_file = "../../../aip-files/input/default/A-site_IP_offset_table_yeast.tab"
min_frag = 20 
max_frag = 35 
three_prime = False 
overlap = 0 
threshold_avg_reads = 1
threshold_gene_pct = 70
threshold_start_codon = 5
filter_file = ""
include = True
alignment_type = "genome"
get_profile = True
species = "yeast"

if __name__ == "__main__":
    run_offset(folder, species, bam_file, annotation_file, fasta_file, min_frag, max_frag, three_prime, overlap, threshold_avg_reads, threshold_gene_pct, threshold_start_codon, filter_file, include, alignment_type, get_profile)

    run_profile(folder, species, bam_file, annotation_file, fasta_file, offset_file, min_frag, max_frag, three_prime,  overlap,  alignment_type)