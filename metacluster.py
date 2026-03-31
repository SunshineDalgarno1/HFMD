import argparse
import re
import os
from Bio import Phylo

# ฟังก์ชันแปลงชื่อให้เป็น Universal Key (ลบสัญลักษณ์และช่องว่างทั้งหมด)
def make_key(name):
    # 1. ตัดคำต่อท้ายที่โปรแกรม Cluster ชอบแถมมาให้
    clean_name = name.split(' at ')[0]
    clean_name = clean_name.replace('*', '').replace('...', '').strip()
    # 2. ลบสัญลักษณ์ทุกอย่าง (เหลือแค่ A-Z, a-z, 0-9)
    return re.sub(r'[^A-Za-z0-9]', '', clean_name)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input', required=True, help="Cluster file (.clstr)")
    parser.add_argument('-t', '--tree', required=True, help="Tree file (.contree)")
    args = parser.parse_args()

    # 1. อ่านชื่อใบไม้จากต้นไม้
    tree = Phylo.read(args.tree, "newick")
    leaf_names = [leaf.name for leaf in tree.get_terminals() if leaf.name]

    cluster_map = {}
    current_cluster = "Unclustered"

    # 2. อ่านไฟล์ Cluster และสร้าง Universal Key
    with open(args.input, 'r') as f:
        for line in f:
            line = line.strip()
            if line.startswith(">Cluster"):
                current_cluster = line.replace(">Cluster ", "C")
            elif ", >" in line: # จับบรรทัดที่มี Sequence
                # ตัวอย่าง: 0  270nt, >PCH23168_CV-A6_12/13/2023_MKH at +/94.81%
                raw_name = line.split(', >')[1] 
                key = make_key(raw_name)
                cluster_map[key] = current_cluster

    # 3. ชุดสีสำหรับ iTOL (เพิ่มสีให้รองรับหลาย Cluster)
    colors = ['#e41a1c', '#377eb8', '#4daf4a', '#984ea3', '#ff7f00', '#ffff33', 
              '#a65628', '#f781bf', '#66c2a5', '#fc8d62', '#8da0cb', '#e78ac3', 
              '#17becf', '#bcbd22', '#7f7f7f']
    
    unique_clusters = set(cluster_map.values()) - {"Unclustered"}
    # เรียงลำดับ C0, C1, C2... 
    unique_clusters = sorted(list(unique_clusters), key=lambda x: int(x.replace('C', '')) if x.replace('C', '').isdigit() else x)
    
    cluster_colors = {}
    for i, c in enumerate(unique_clusters):
        cluster_colors[c] = colors[i % len(colors)]
    cluster_colors["Unclustered"] = "#999999"

    # 4. สร้างไฟล์ iTOL
    out_name = f"itol_cluster_{os.path.basename(args.tree)}.txt"
    with open(out_name, 'w') as out:
        out.write("DATASET_COLORSTRIP\n")
        out.write("SEPARATOR COMMA\n")
        
        # ดึงชื่อไฟล์มาเป็น Label บนเว็บ
        label_name = os.path.basename(args.input).split('_')[0] + " Clusters"
        out.write(f"DATASET_LABEL,{label_name}\n")
        
        out.write("COLOR,#000000\n")
        out.write("STRIP_WIDTH,25\n")
        out.write("MARGIN,35\n")
        out.write("SHOW_INTERNAL,0\n")
        
        labels = unique_clusters + ["Unclustered"]
        c_list = [cluster_colors[c] for c in labels]
        s_list = ["1"] * len(labels)
        
        out.write("LEGEND_TITLE,Clusters\n")
        out.write(f"LEGEND_SHAPES,{','.join(s_list)}\n")
        out.write(f"LEGEND_COLORS,{','.join(c_list)}\n")
        out.write(f"LEGEND_LABELS,{','.join(labels)}\n")
        
        out.write("DATA\n")
        
        # 5. จับคู่ลงสีด้วย Universal Key
        match_count = 0
        for leaf in leaf_names:
            leaf_key = make_key(leaf) # แปลงชื่อในต้นไม้เป็น Key
            
            c_id = cluster_map.get(leaf_key, "Unclustered")
            color = cluster_colors.get(c_id, "#999999")
            
            if c_id != "Unclustered":
                match_count += 1
                
            out.write(f"{leaf},{color},{c_id}\n")
            
    print(f"✅ Success! Matched {match_count} out of {len(leaf_names)} sequences.")
    print(f"🎉 Generated iTOL dataset: {out_name}")

if __name__ == '__main__':
    main()