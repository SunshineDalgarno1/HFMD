import os
import glob
from Bio import SeqIO

input_dir = "02_aligned"
output_dir = "01_fasta/safe_for_clustering"
os.makedirs(output_dir, exist_ok=True)

fasta_files = glob.glob(os.path.join(input_dir, "*_final_aligned.fasta"))

if not fasta_files:
    print(f"⚠️ No FASTA files found in {input_dir}")
else:
    for input_fasta in fasta_files:
        base_name = os.path.basename(input_fasta).replace("_final_aligned.fasta", "")
        output_file = os.path.join(output_dir, f"{base_name}_clustering_safe.fasta")
        
        valid_records = []
        for record in SeqIO.parse(input_fasta, "fasta"):
            # ลบ Gap (-) และ N
            clean_seq = str(record.seq).upper().replace("-", "").replace("N", "")
            
            # กรองความยาว >= 100 bp
            if len(clean_seq) >= 100:
                record.seq = record.seq.__class__(clean_seq)
                record.description = "" # ล้างขยะส่วนเกินท้าย Header ออกให้สะอาด
                valid_records.append(record)
                
        # ใช้ SeqIO.write เพื่อเขียนไฟล์ ซึ่งจะตัดขึ้นบรรทัดใหม่ทุก 60 ตัวอักษรตามมาตรฐาน FASTA
        SeqIO.write(valid_records, output_file, "fasta")
        print(f"✅ Processed {base_name}: {len(valid_records)} sequences ready.")

print(f"\n🎉 All files prepped for Virclust in: {output_dir} (Standard Wrapped format)")