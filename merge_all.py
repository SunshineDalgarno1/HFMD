import argparse
import re
from Bio import SeqIO
from io import StringIO

def clean_and_fix_fasta(input_file, output_file):
    print(f"⏳ Reading and fixing {input_file}...")
    
    # 1. อ่านไฟล์เป็น Text ธรรมดาก่อน เพื่อแก้ปัญหา "cat" บรรทัดติดกัน
    with open(input_file, 'r', encoding='utf-8') as f:
        raw_text = f.read()
    
    # ใช้ Regex หาจุดที่ Sequence ติดกับ Header (ตัวอักษรติดกับเครื่องหมาย >) แล้วแทรกการขึ้นบรรทัดใหม่
    fixed_text = re.sub(r'([a-zA-Z\-])(>)', r'\1\n\2', raw_text)
    
    cleaned_records = []
    
    # 2. ให้ SeqIO อ่านจาก Text ที่แก้บรรทัดติดกันแล้ว
    for record in SeqIO.parse(StringIO(fixed_text), "fasta"):
        # ลบตัวอักษรประหลาด (เก็บไว้แค่ A, T, C, G, N, -)
        clean_seq = re.sub(r'[^AaTtCcGgNn-]', '', str(record.seq))
        record.seq = record.seq.__class__(clean_seq)
        record.description = "" # ล้างขยะท้าย Header
        cleaned_records.append(record)
        
    # 3. เซฟลงไฟล์ Output
    SeqIO.write(cleaned_records, output_file, "fasta")
    print(f"✅ Success! Cleaned {len(cleaned_records)} sequences and saved to: {output_file}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Fix fused FASTA headers and clean sequences.")
    parser.add_argument("-i", "--input", required=True, help="Input FASTA file (e.g., combined with refs)")
    parser.add_argument("-o", "--output", required=True, help="Output cleaned FASTA file")
    
    args = parser.parse_args()
    clean_and_fix_fasta(args.input, args.output)