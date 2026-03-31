import os
import sys
from Bio import SeqIO

def trim_fasta(input_fasta, output_fasta):
    print(f"⏳ Reading {input_fasta}...")
    records = list(SeqIO.parse(input_fasta, "fasta"))

    if not records:
        print("❌ No sequences found!")
        return

    # 1. หาจุดเริ่มต้น (min_start) และจุดสิ้นสุด (max_end) ของกลุ่ม PCH
    min_start = float('inf')
    max_end = 0

    for record in records:
        if record.id.startswith("PCH"):
            seq_str = str(record.seq)
            # หา index ตัวแรกที่ไม่ใช่ '-'
            start_idx = len(seq_str) - len(seq_str.lstrip('-'))
            # หา index ตัวสุดท้ายที่ไม่ใช่ '-'
            end_idx = len(seq_str.rstrip('-'))
            
            if start_idx < min_start: min_start = start_idx
            if end_idx > max_end: max_end = end_idx

    if min_start == float('inf'):
        print("❌ No PCH sequences found to define the trimming region.")
        return

    print(f"✂️ Found PCH region from column {min_start} to {max_end} (Length: {max_end - min_start} bp)")

    # 2. ตัด (Trim) ทุก sequence ให้เหลือแค่ช่วงนี้
    trimmed_records = []
    for record in records:
        trimmed_seq = record.seq[min_start:max_end]
        
        # เช็คว่าหลังจากตัดแล้ว Reference ตัวนั้นมีเบสตรงกับ PCH ไหม (ไม่เอาที่มีแต่ Gap)
        bases_only = str(trimmed_seq).replace('-', '').replace('N', '')
        if len(bases_only) > 50: # ต้องมีเบสอย่างน้อย 50 ตัวถึงจะเอาไว้ทำ Tree
            record.seq = trimmed_seq
            trimmed_records.append(record)
        else:
            print(f"⚠️ Dropped {record.id} (No overlapping region with PCH)")

    # 3. เขียนไฟล์ใหม่
    SeqIO.write(trimmed_records, output_fasta, "fasta")
    print(f"✅ Saved trimmed alignment to {output_fasta} with {len(trimmed_records)} sequences.")

if __name__ == "__main__":
    # เราจะรับค่า input/output จาก command line
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', required=True)
    parser.add_argument('-o', '--output', required=True)
    args = parser.parse_args()
    
    trim_fasta(args.input, args.output)