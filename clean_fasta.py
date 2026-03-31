import os
import glob

input_dir = "01_fasta"
output_dir = os.path.join(input_dir, "safe_for_clustering")
os.makedirs(output_dir, exist_ok=True)

# Find all fasta files in 01_fasta
fasta_files = glob.glob(os.path.join(input_dir, "*.fasta"))

if not fasta_files:
    print(f"No FASTA files found in {input_dir}")
else:
    for input_fasta in fasta_files:
        base_name = os.path.basename(input_fasta).replace("_aligned_ready.fasta", "")
        output_file = os.path.join(output_dir, f"{base_name}_clustering_safe.fasta")
        
        with open(input_fasta, 'r') as f_in, open(output_file, 'w') as f_out:
            for line in f_in:
                if line.startswith(">"):
                    # Extract Source ID before the first '|'
                    safe_header = line.split('|')[0].strip()
                    f_out.write(safe_header + '\n')
                else:
                    f_out.write(line)
        print(f"Processed: {os.path.basename(input_fasta)} -> {os.path.basename(output_file)}")

print(f"\nBatch processing complete. Safe files are in: {output_dir}")